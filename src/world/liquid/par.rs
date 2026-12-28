//! A small pool of worker threads for the liquids' passes: `run(n, f)` calls `f(i)` once for every `i < n`, spread over
//! the pool, and returns when all are done. Every pass of the simulation is written so that item `i` reads only the
//! state before the pass and writes only its own outputs, so the result never depends on how the items fall to the
//! threads (the same on every machine and every thread count).
//!
//! The pool is made once (the machine's cores, at most 32) and lives for the program. Spawning threads for every pass
//! would cost more than a pass over a quiet region.

use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Condvar, Mutex, OnceLock};

struct Job {
    /// The work, its lifetime erased: valid while `run` waits (it returns only after every worker has left the job).
    f: *const (dyn Fn(usize) + Sync),
    n: usize,
}

// SAFETY: the pointer is only dereferenced by workers between `run` publishing it and `run` seeing every worker leave.
unsafe impl Send for Job {}

struct Pool {
    state: Mutex<(u64, Option<Job>)>,
    wake: Condvar,
    next: AtomicUsize,
    done: AtomicUsize,
    inside: AtomicUsize,
    threads: usize,
    /// One job at a time (a pass inside a pass runs inline).
    busy: Mutex<()>,
}

fn pool() -> &'static Pool {
    static POOL: OnceLock<&'static Pool> = OnceLock::new();
    POOL.get_or_init(|| {
        let threads = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(4).clamp(1, 32);
        let p: &'static Pool = Box::leak(Box::new(Pool {
            state: Mutex::new((0, None)),
            wake: Condvar::new(),
            next: AtomicUsize::new(0),
            done: AtomicUsize::new(0),
            inside: AtomicUsize::new(0),
            threads,
            busy: Mutex::new(()),
        }));
        for _ in 1..threads {
            std::thread::Builder::new().name("liquid".into()).spawn(move || worker(p)).expect("liquid worker");
        }
        p
    })
}

fn worker(p: &'static Pool) {
    let mut seen = 0u64;
    loop {
        let (f, n) = {
            let mut g = p.state.lock().unwrap();
            while g.0 == seen || g.1.is_none() {
                if g.0 != seen && g.1.is_none() {
                    seen = g.0;
                }
                g = p.wake.wait(g).unwrap();
            }
            seen = g.0;
            let j = g.1.as_ref().unwrap();
            p.inside.fetch_add(1, Ordering::AcqRel);
            (j.f, j.n)
        };
        // SAFETY: see `Job`.
        let f = unsafe { &*f };
        loop {
            let i = p.next.fetch_add(1, Ordering::AcqRel);
            if i >= n {
                break;
            }
            f(i);
            p.done.fetch_add(1, Ordering::AcqRel);
        }
        p.inside.fetch_sub(1, Ordering::AcqRel);
    }
}

/// Call `f(i)` for every `i < n` on the pool; returns when every call has returned.
pub fn run(n: usize, f: &(dyn Fn(usize) + Sync)) {
    if n == 0 {
        return;
    }
    let p = pool();
    let Ok(_one) = p.busy.try_lock() else {
        // a pass from inside a pass (or from two threads at once): run it here
        (0..n).for_each(f);
        return;
    };
    if p.threads <= 1 || n == 1 {
        (0..n).for_each(f);
        return;
    }
    p.next.store(0, Ordering::Release);
    p.done.store(0, Ordering::Release);
    // SAFETY: the job's pointer outlives its use: this function does not return before `done == n` and `inside == 0`.
    let erased: *const (dyn Fn(usize) + Sync) = unsafe { std::mem::transmute::<&(dyn Fn(usize) + Sync), &'static (dyn Fn(usize) + Sync)>(f) };
    {
        let mut g = p.state.lock().unwrap();
        g.0 = g.0.wrapping_add(1);
        g.1 = Some(Job { f: erased, n });
        p.wake.notify_all();
    }
    loop {
        let i = p.next.fetch_add(1, Ordering::AcqRel);
        if i >= n {
            break;
        }
        f(i);
        p.done.fetch_add(1, Ordering::AcqRel);
    }
    while p.done.load(Ordering::Acquire) < n {
        std::hint::spin_loop();
    }
    {
        let mut g = p.state.lock().unwrap();
        g.1 = None;
    }
    while p.inside.load(Ordering::Acquire) > 0 {
        std::thread::yield_now();
    }
}

/// A slice that many items may write to at once, each item only at indices no other item writes (the caller's word).
pub struct Shared<'a, T> {
    ptr: *mut T,
    len: usize,
    _m: std::marker::PhantomData<&'a mut [T]>,
}

unsafe impl<T: Send> Sync for Shared<'_, T> {}
unsafe impl<T: Send> Send for Shared<'_, T> {}

impl<'a, T> Shared<'a, T> {
    pub fn new(s: &'a mut [T]) -> Self {
        Shared { ptr: s.as_mut_ptr(), len: s.len(), _m: std::marker::PhantomData }
    }
    /// SAFETY: no other item reads or writes index `i` during the pass.
    #[allow(clippy::mut_from_ref)]
    pub unsafe fn at(&self, i: usize) -> &mut T {
        debug_assert!(i < self.len);
        unsafe { &mut *self.ptr.add(i) }
    }
}
