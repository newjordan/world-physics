//! The threads of the weather: a small pool of workers (std only, no dependencies) that runs one function on every thread at once, and the
//! helpers the weather's loops use to cut their columns into chunks, one chunk to a thread.
//!
//! The weather's columns are independent in the physics and the scalar and wind updates read only their neighbours' old values, so a step
//! cuts its loops by columns. The pool is made once (`pool()`): `ANGEL_WEATHER_THREADS` threads, else the machine's cores. A call (`run`) hands the
//! function to every worker, runs the first share on the calling thread, and returns when all are done, so the function may borrow what the call
//! borrows (the one `unsafe` here: its lifetime is erased for the workers and is kept by waiting). Workers spin a few microseconds
//! for the next call before they sleep, since a step makes a few dozen calls in a few milliseconds.
//!
//! Writes from several threads go through `Cells`, a pointer to a slice that threads write at indices they own (a column's own cells); the
//! loops that use it say which indices each chunk writes. Results are bit-for-bit those of one thread when every cell is written from the same
//! inputs whichever thread does it (the sums that cross columns are made per chunk and added in chunk order, so they change with the thread count
//! in the last digits only; `Atmos::threads` = 1 is the reference).

use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex, OnceLock};

type Job<'a> = &'a (dyn Fn(usize) + Sync + 'a);

struct Shared {
    /// The current call: its number in the high half, the threads it uses (the caller's among them) in the low half. One word, so a worker reads both together.
    state: AtomicU64,
    /// Workers that have finished the current call.
    done: AtomicUsize,
    /// How many workers sleep on `wake` (so a call knows whether to signal).
    sleepers: AtomicUsize,
    quit: AtomicU64,
    job: Mutex<Option<usize>>, // the address of the (lifetime-erased) fat pointer of the current job, in a box per call
    wake: Condvar,
    /// Where the workers a call does not use wait until a call uses them.
    idle_cv: Condvar,
    all_done: Mutex<()>,
    done_cv: Condvar,
    panicked: AtomicU64,
}

pub struct Pool {
    n: usize,
    shared: Arc<Shared>,
    /// One call at a time: several callers (the tests run side by side) take turns.
    dispatch: Mutex<()>,
}

static POOL: OnceLock<Pool> = OnceLock::new();

/// The pool: `ANGEL_WEATHER_THREADS` threads (the calling one among them), else the machine's cores.
pub fn pool() -> &'static Pool {
    POOL.get_or_init(|| {
        let want = std::env::var("ANGEL_WEATHER_THREADS").ok().and_then(|v| v.parse::<usize>().ok()).unwrap_or_else(|| std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1));
        Pool::new(want.clamp(1, 256))
    })
}

/// Number of threads the pool has.
pub fn max_threads() -> usize {
    pool().n
}

impl Pool {
    fn new(n: usize) -> Pool {
        let shared = Arc::new(Shared {
            state: AtomicU64::new(0),
            done: AtomicUsize::new(0),
            sleepers: AtomicUsize::new(0),
            quit: AtomicU64::new(0),
            job: Mutex::new(None),
            wake: Condvar::new(),
            idle_cv: Condvar::new(),
            all_done: Mutex::new(()),
            done_cv: Condvar::new(),
            panicked: AtomicU64::new(0),
        });
        for tid in 1..n {
            let sh = shared.clone();
            std::thread::Builder::new().name(format!("weather-{tid}")).spawn(move || worker(sh, tid)).expect("weather thread");
        }
        Pool { n, shared, dispatch: Mutex::new(()) }
    }

    /// Run `f(tid)` for every `tid` in `0..nt` (`nt` at most the pool's size; the calling thread takes tid 0).
    pub fn run(&self, nt: usize, f: Job) {
        let nt = nt.clamp(1, self.n);
        if nt == 1 || self.n == 1 {
            f(0);
            return;
        }
        let _turn = self.dispatch.lock().unwrap_or_else(|e| e.into_inner());
        let sh = &*self.shared;
        // the job: a pointer to a fat pointer on this stack frame, valid until every worker the call uses has finished (we wait for them below)
        let fat: *const (dyn Fn(usize) + Sync + '_) = f;
        let boxed: Box<(*const (dyn Fn(usize) + Sync + '_), usize)> = Box::new((fat, nt));
        let addr = Box::into_raw(boxed) as usize;
        sh.done.store(0, Ordering::SeqCst);
        let before = {
            let mut j = sh.job.lock().unwrap();
            *j = Some(addr);
            let old = sh.state.load(Ordering::SeqCst);
            sh.state.store((((old >> 32) + 1) << 32) | nt as u64, Ordering::SeqCst);
            (old & 0xffff_ffff) as usize
        };
        if nt > before {
            sh.idle_cv.notify_all();
        }
        if sh.sleepers.load(Ordering::SeqCst) > 0 {
            sh.wake.notify_all();
        }
        // (a panic on this thread must not unwind past the wait: the workers hold a pointer into this frame)
        let first = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| f(0)));
        // wait for the workers the call uses (the others do not touch it)
        let others = nt - 1;
        let mut spins = 0u32;
        while sh.done.load(Ordering::SeqCst) < others {
            spins += 1;
            if spins < 6_000 {
                std::hint::spin_loop();
            } else {
                let g = sh.all_done.lock().unwrap();
                if sh.done.load(Ordering::SeqCst) < others {
                    let _ = sh.done_cv.wait_timeout(g, std::time::Duration::from_micros(200)).unwrap();
                }
            }
        }
        {
            let mut j = sh.job.lock().unwrap();
            *j = None;
        }
        // SAFETY: the box was made above and every worker the call uses is done with it
        unsafe { drop(Box::from_raw(addr as *mut (*const (dyn Fn(usize) + Sync + '_), usize))) };
        if let Err(e) = first {
            std::panic::resume_unwind(e);
        }
        if sh.panicked.swap(0, Ordering::SeqCst) != 0 {
            panic!("a weather thread panicked");
        }
    }
}

fn worker(sh: Arc<Shared>, tid: usize) {
    let mut seen = 0u64;
    loop {
        // wait for a new call: spin a little, then sleep until a call wakes us (a call signals when anyone sleeps; the long timeout is only a net)
        let mut spins = 0u32;
        let st = loop {
            if sh.quit.load(Ordering::SeqCst) != 0 {
                return;
            }
            let st = sh.state.load(Ordering::SeqCst);
            if st >> 32 != seen {
                break st;
            }
            spins += 1;
            if spins < 6_000 {
                std::hint::spin_loop();
            } else {
                let g = sh.job.lock().unwrap();
                sh.sleepers.fetch_add(1, Ordering::SeqCst);
                if sh.state.load(Ordering::SeqCst) >> 32 == seen && sh.quit.load(Ordering::SeqCst) == 0 {
                    let _ = sh.wake.wait_timeout(g, std::time::Duration::from_secs(1)).unwrap();
                }
                sh.sleepers.fetch_sub(1, Ordering::SeqCst);
                // woken: look again at once; if there is still nothing, sleep again without spinning
                spins = 6_000;
            }
        };
        seen = st >> 32;
        let nt = (st & 0xffff_ffff) as usize;
        if tid >= nt {
            // this call does not use this worker, and does not wait for it: sleep until a call that does
            let mut g = sh.job.lock().unwrap();
            while ((sh.state.load(Ordering::SeqCst) & 0xffff_ffff) as usize) <= tid && sh.quit.load(Ordering::SeqCst) == 0 {
                g = sh.idle_cv.wait_timeout(g, std::time::Duration::from_secs(1)).unwrap().0;
            }
            continue;
        }
        // a call this worker takes part in: the job of this call is in the slot until every worker it uses has counted itself done
        let addr = *sh.job.lock().unwrap();
        if let Some(addr) = addr {
            // SAFETY: `run` keeps the box and what it points to alive until every worker it uses has counted itself done
            let (fat, _nt) = unsafe { *(addr as *const (*const (dyn Fn(usize) + Sync + '_), usize)) };
            let f: &(dyn Fn(usize) + Sync) = unsafe { &*fat };
            let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| f(tid)));
            if r.is_err() {
                sh.panicked.store(1, Ordering::SeqCst);
            }
        }
        sh.done.fetch_add(1, Ordering::SeqCst);
        let _g = sh.all_done.lock().unwrap();
        sh.done_cv.notify_all();
    }
}

/// Cut `0..n` into `nt` contiguous chunks and run `f(tid, lo, hi)` on each (empty chunks are skipped).
pub fn chunks(nt: usize, n: usize, f: impl Fn(usize, usize, usize) + Sync) {
    let nt = nt.clamp(1, max_threads()).min(n.max(1));
    if nt == 1 {
        f(0, 0, n);
        return;
    }
    let per = n.div_ceil(nt);
    pool().run(nt, &|tid| {
        let (lo, hi) = (tid * per, ((tid + 1) * per).min(n));
        if lo < hi {
            f(tid, lo, hi);
        }
    });
}

/// Like `chunks`, and returns what each chunk gave, in chunk order (to be added in that order).
pub fn chunks_map<R: Send>(nt: usize, n: usize, f: impl Fn(usize, usize, usize) -> R + Sync) -> Vec<R> {
    let nt = nt.clamp(1, max_threads()).min(n.max(1));
    let slots: Vec<Mutex<Option<R>>> = (0..nt).map(|_| Mutex::new(None)).collect();
    chunks(nt, n, |tid, lo, hi| {
        *slots[tid].lock().unwrap() = Some(f(tid, lo, hi));
    });
    slots.into_iter().filter_map(|m| m.into_inner().unwrap()).collect()
}

/// A slice that several threads write at the places they own. `set` and `at_mut` are `unsafe`: no two threads may touch one index in one call
/// of the pool, and nobody may read an index another thread writes in that call.
pub struct Cells<'a, T> {
    ptr: *mut T,
    len: usize,
    _m: std::marker::PhantomData<&'a mut [T]>,
}

unsafe impl<T: Send> Sync for Cells<'_, T> {}
unsafe impl<T: Send> Send for Cells<'_, T> {}

impl<'a, T> Cells<'a, T> {
    pub fn new(s: &'a mut [T]) -> Cells<'a, T> {
        Cells { ptr: s.as_mut_ptr(), len: s.len(), _m: std::marker::PhantomData }
    }

    /// # Safety
    /// `i` is written by this thread only in this call of the pool, and read by no other.
    #[inline]
    pub unsafe fn set(&self, i: usize, v: T) {
        debug_assert!(i < self.len);
        unsafe { *self.ptr.add(i) = v };
    }

    /// # Safety
    /// As `set`.
    #[inline]
    #[allow(clippy::mut_from_ref)]
    pub unsafe fn at_mut(&self, i: usize) -> &mut T {
        debug_assert!(i < self.len);
        unsafe { &mut *self.ptr.add(i) }
    }

    /// # Safety
    /// No other thread writes `i` in this call.
    #[inline]
    pub unsafe fn get(&self, i: usize) -> T
    where
        T: Copy,
    {
        debug_assert!(i < self.len);
        unsafe { *self.ptr.add(i) }
    }

    pub fn len(&self) -> usize {
        self.len
    }

    pub fn is_empty(&self) -> bool {
        self.len == 0
    }
}

/// A pointer to a value that threads each use for their own part of it (the weather's columns), for the stages that write many fields at once.
/// `get` is `unsafe`: the stage must touch only the columns of its chunk in every per-column array and read nothing another chunk writes in the same
/// call of the pool. (The stage functions say so where they use it.)
pub struct SelfPtr<T>(*mut T);

unsafe impl<T> Sync for SelfPtr<T> {}
unsafe impl<T> Send for SelfPtr<T> {}

impl<T> SelfPtr<T> {
    pub fn new(r: &mut T) -> SelfPtr<T> {
        SelfPtr(r as *mut T)
    }

    /// # Safety
    /// See the type's note.
    #[allow(clippy::mut_from_ref)]
    pub unsafe fn get(&self) -> &mut T {
        unsafe { &mut *self.0 }
    }
}

/// Sum of `f(lo, hi)` over `0..n` cut into blocks of a fixed size (`BLOCK`), the blocks dealt to the threads, the block sums added in block order: the
/// answer does not depend on how many threads there are.
pub const BLOCK: usize = 1024;

pub fn sum_blocks(nt: usize, n: usize, f: impl Fn(usize, usize) -> f64 + Sync) -> f64 {
    let nb = n.div_ceil(BLOCK).max(1);
    if nt <= 1 || nb <= 1 {
        return (0..nb).map(|b| f(b * BLOCK, ((b + 1) * BLOCK).min(n))).sum();
    }
    let mut sums = vec![0.0f64; nb];
    {
        let cells = Cells::new(&mut sums);
        chunks(nt, nb, |_, lo, hi| {
            for b in lo..hi {
                let v = f(b * BLOCK, ((b + 1) * BLOCK).min(n));
                // SAFETY: block b is written by the chunk that owns it only
                unsafe { cells.set(b, v) };
            }
        });
    }
    sums.iter().sum()
}

/// Like `sum_blocks` for `width` sums at once: `f(lo, hi, out)` adds the block's sums into `out` (`width` long, zeroed); the block results are added in
/// block order.
pub fn block_sums(nt: usize, n: usize, width: usize, f: impl Fn(usize, usize, &mut [f64]) + Sync) -> Vec<f64> {
    let nb = n.div_ceil(BLOCK).max(1);
    let mut parts = vec![0.0f64; nb * width];
    {
        let cells = Cells::new(&mut parts);
        chunks(if nb <= 1 { 1 } else { nt }, nb, |_, lo, hi| {
            let mut out = vec![0.0f64; width];
            for b in lo..hi {
                out.iter_mut().for_each(|v| *v = 0.0);
                f(b * BLOCK, ((b + 1) * BLOCK).min(n), &mut out);
                for (w, v) in out.iter().enumerate() {
                    // SAFETY: block b's results are written by the chunk that owns it
                    unsafe { cells.set(b * width + w, *v) };
                }
            }
        });
    }
    let mut tot = vec![0.0f64; width];
    for b in 0..nb {
        for w in 0..width {
            tot[w] += parts[b * width + w];
        }
    }
    tot
}
