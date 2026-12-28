//! CAVES v4: SPELEOGENESIS. The karst networks laid the way the water's chemistry grows them, in place of the generator's lattice
//! (`Voxels::with_caves(genesis::layout(..).passages)`, or the whole judged world `v4_world`; opt-in: without it the caves are the
//! generator's, byte for byte).
//!
//! **Where and when** a cave can form is the geology's record of the water table (`Settings::hollows`: every 10 m band of soluble rock
//! the base level stood in, and for how many thousand years, `geology::hollow`, the same record `Fluids::caves` makes its bands of):
//! each band is a STAND, the level a cave forms at ("caves form at and just below the table", Palmer 1991; the levels "record the
//! base-level history", `chem::caves`). A band is taken only where the makeup's rock at its middle is soluble (`rules::soluble_share`,
//! the chemistry's rock, not the geology's name). Bands of neighbouring cells that overlap in height are one SHEET (the stand's level
//! across the land); a sheet's stand lasts the median of its cells' dwell.
//!
//! **How it grows** (Palmer 1991 abstract, `karst-palmer-dreybrodt.md` 2.1: "Limestone caves form along ground-water paths of greatest
//! discharge and solutional aggressiveness. Flow routes that acquire increasing discharge accelerate in growth, while others languish";
//! "Sinkhole recharge forms branching caves with tributaries that join downstream as higher-order passages"; Dreybrodt, Gabrovsek &
//! Romanov 2005 p. 21, scenario A: "a water table cave migrates upstream into the aquifer"):
//! 1. The sheet is a lattice of fissure paths (`Opts::node_m` apart, 16 directions). Each path has an initial aperture: lognormal about the
//!    standard fissure (Palmer 2002 p. 45: well yields "require fissures that are roughly 0.1-0.5 mm wide", read as +-2 sigma,
//!    `Opts::sigma_ln_a`), wider along the region's two joint sets and along the beds' strike (Palmer 2002 p. 52: water-table passages
//!    "develop nearly along the strike of the beds"; the joints' gain is a judgment). Its laminar resistance goes as `len / a^3`.
//! 2. The water enters at INPUTS: (a) SINKS, where a stream off insoluble ground runs onto the soluble outcrop (Palmer 2002 p. 48: such
//!    water reaches the cave at "saturation ratios of about 0.1-0.5", `Opts::sink_saturation`); (b) DOLINES, the rain on the soluble
//!    outcrop itself (node by node: the outcrop's edge is the beds'), which comes through the soil with the realm's own soil water's Ca
//!    (`ColChem::soil_water`; Palmer 2002 p. 48: water through soil arrives at "0.75-0.95"); (c) DIFFUSE recharge through an insoluble
//!    cap, one input per capped node, with the soil water's Ca. Water that comes in over the switch concentration does not race
//!    (Dreybrodt 2005 pp. 44-45: "breakthrough no longer occurs"). It leaves at OUTLETS: the stand's base level, the cell's river where it
//!    drains at least 25 km2 (the geology's own `hollow` threshold) or the sea beside the cell.
//! 3. FIRST TO BREAKTHROUGH WINS. Each input's fissure path to the nearest drain (an outlet, or a conduit already open) has a capture
//!    time: the realm's own conduit (`chem::caves::Template`, Dreybrodt 2005's standard fracture run to capture at the realm's
//!    temperature and air) at the input's head over the drain (the solved water table, `GroundMaps::head_m`) and the path's length read
//!    as a standard fissure of the same resistance (judgment). Breakthrough progress adds as time over the capture time at the gradient
//!    that holds (judgment: Miner's sum); the input whose progress reaches one first captures: its path is a conduit, at its drain's
//!    head ("the water table drops to the conduit"), and every other input's path to the nearest drain is now shorter and steeper. So
//!    the network grows headward from its springs, each capture captures its neighbours, and the tributaries join downstream: branchwork.
//!    An input that has not captured when its stand ends leaves no passage (the dwell rule of `chem::caves`). DIFFUSE recharge also opens
//!    a captured node's other fissures to drains beside it at similar resistance (Palmer 1991: "Diffuse recharge also forms networks"):
//!    the maze's second ways, the only loops.
//! 4. SIZE from discharge and time since breakthrough: the wall retreats at the kinetic rate of the water's undersaturation (Dreybrodt's
//!    law, `karst::Kinetics`, turbulent: Palmer 1991's "maximum rate of wall retreat ... about 0.01-0.1 cm/yr ... nearly unaffected by
//!    further increase in discharge") until the water's own capacity (discharge x undersaturation x calcite's molar volume, spread over
//!    its path) binds; from capture to the stand's end. Capped at the realm's widest passage (`caves::Set::aperture_cap_cm`, Palmer
//!    2002's 5-10 m).
//! 5. KEYHOLES: when the table fell to the next stand the streams cut canyons in the tubes' floors at Palmer 2002 p. 54's "10-20 mm per
//!    thousand years" (`Opts::vadose_mm_kyr`) for the time the table has stood lower in that cell (the dwell of the lower stands), down
//!    at most to the next lower stand's band.
//! 6. WATER TODAY: each piece carries its network's outlet's base level today (`Seg::table`; Dreybrodt 2005 p. 21: "The increasing
//!    permeability causes the water table to drop until it reaches base level"), read by `rules::Opts::conduit_table`.
//! Then `cave_mature::rules` judges every piece (roofs, spans, junctions, the solved table) as it judges the generator's.

use std::collections::{BinaryHeap, HashMap};
use std::sync::Mutex;

use super::rules::soluble_share;
use super::Maturity;
use crate::world::chem::caves;
use crate::world::chem::karst;
use crate::world::fluids::Cave;
use crate::world::geology::{Water, H, W};
use crate::world::makeup::GroundMaps;
use crate::world::makeup::wet_of_column;
use crate::world::voxel::{self, Passages, Seg, Voxels, CANYON_SHARE, CELL_M, TUBE_ASPECT};

/// The switches and numbers of the speleogenesis.
#[derive(Clone, Debug)]
pub struct Opts {
    /// The fissure lattice's spacing, m.
    // judgment: 125 m (eight paths a kilometre; passages are drawn between its nodes with the generator's meander).
    pub node_m: f64,
    /// The spread of the initial apertures: sigma of ln(a / a0). Palmer 2002 p. 45: fissures "roughly 0.1-0.5 mm wide" read as +-2 sigma
    /// about the standard 0.2 mm: ln(5) / 4.
    pub sigma_ln_a: f64,
    /// The aperture gain of a fissure along a master joint, and along the beds' strike (at full alignment).
    // judgment: 2 (a joint's 0.4 mm against the standard 0.2 mm: the top of Palmer's 0.1-0.5 mm) and 1.5.
    pub joint_gain: f64,
    pub strike_gain: f64,
    /// The master joints' spacing, m, and how far off a set's direction a path is still along it, degrees.
    // judgment: 250 m (two lattice steps) and 12 degrees (half the lattice's 22.5-26.6 degree step between directions).
    pub joint_spacing_m: f64,
    pub joint_tol_deg: f64,
    /// The saturation ratio of a sinking stream's water where it enters the soluble rock (Palmer 2002 p. 48: "about 0.1-0.5"; the
    /// middle).
    pub sink_saturation: f64,
    /// Vadose entrenchment, mm per thousand years (Palmer 2002 p. 54: "as slow as 10-20 mm per thousand years"; the middle).
    pub vadose_mm_kyr: f64,
    /// The narrowest passage laid, m (the tube's equivalent diameter).
    // judgment: 0.5 m (narrower is a fissure the world's lattice does not resolve).
    pub min_d_m: f64,
    /// The realm's air: temperature (K) and the free air's CO2 (atm); None: the bake's sea record (`SeaRec::t_k`) and 252 ppm of the
    /// settings' air (the CAVES GEN karst question's numbers: a lifeless soil adds no CO2).
    pub t_k: Option<f64>,
    pub p_co2_atm: Option<f64>,
    /// Diffuse recharge through an insoluble cap as inputs (one a node).
    pub diffuse: bool,
    /// Worker threads (the sheets are independent; the answer does not depend on the number).
    pub threads: usize,
}

impl Default for Opts {
    fn default() -> Opts {
        Opts {
            node_m: 125.0,
            sigma_ln_a: 5.0f64.ln() / 4.0,
            joint_gain: 2.0,
            strike_gain: 1.5,
            joint_spacing_m: 250.0,
            joint_tol_deg: 12.0,
            sink_saturation: 0.3,
            vadose_mm_kyr: 15.0,
            min_d_m: 0.5,
            t_k: None,
            p_co2_atm: None,
            diffuse: true,
            threads: 8,
        }
    }
}

/// What the speleogenesis did.
#[derive(Clone, Debug, Default)]
pub struct Tally {
    pub bands: usize,
    pub bands_soluble: usize,
    pub sheets: usize,
    pub sheet_cells: usize,
    pub nodes: usize,
    pub outlets: usize,
    /// Inputs and those that captured within their stand: sinks, dolines, diffuse.
    pub inputs: [usize; 3],
    pub captured: [usize; 3],
    /// Inputs whose water comes in over the switch concentration (no breakthrough: Dreybrodt's switch-off).
    pub switch_off: [usize; 3],
    /// Conduit length opened (m) by the input kind that opened it; length laid (at least `min_d_m`).
    pub conduit_m: [f64; 3],
    pub laid_m: f64,
    /// Networks (one an outlet that took water) and the longest, m.
    pub networks: usize,
    pub longest_m: f64,
    /// The stands' durations (years): p10, p50, p90; the breakthrough times of the captures: p10, p50, p90.
    pub stand_yr: [f64; 3],
    pub capture_yr: [f64; 3],
    /// Equivalent diameters of the laid edges (m): p10, p50, p90, max; length-weighted mean.
    pub d_m: [f64; 4],
    pub d_mean_m: f64,
    /// Templates of the realm's conduit run, and the seconds.
    pub templates: usize,
    pub seconds: f64,
    pub notes: Vec<String>,
}

/// The standard fracture's saturation, mol/cm3 (Dreybrodt 2005 Table 3.1, `karst-palmer-dreybrodt.md` 3.5: "ceq = 2e-6 mol/cm3").
const CEQ_TABLE_3_1: f64 = 2.0e-6;

/// The geology's base-level river: one that drains at least 25 km2 (`geology::hollow`'s `RIVER_KM2`), cells of 1 km2.
const RIVER_KM2: u32 = 25;

/// The kinds of input.
pub const SINK: usize = 0;
pub const DOLINE: usize = 1;
pub const DIFFUSE: usize = 2;

/// A band of the stillstand record in soluble rock under one cell.
#[derive(Clone, Copy, Debug)]
struct Band {
    at: (i32, i32),
    top: f64,
    bot: f64,
    kyr: u32,
    cave: Cave,
}

impl Band {
    fn mid(&self) -> f64 {
        0.5 * (self.top + self.bot)
    }
}

/// The capture times of the realm's conduit, tabulated two points an octave in head and length (and by the inflow's saturation in
/// the key's 5 % bins) and read between them log-log (judgment, numerical).
struct Capture {
    set: caves::Set,
    cache: Mutex<caves::Cache>,
    t_k: f64,
    p: f64,
}

impl Capture {
    fn at(&self, head: f64, len: f64, sat: f64) -> f64 {
        let lh = 2.0 * head.max(caves::MIN_HEAD_M).log2();
        let ll = 2.0 * len.max(1.0).log2();
        let (h0, l0) = (lh.floor(), ll.floor());
        let (fh, fl) = (lh - h0, ll - l0);
        let get = |hi: f64, li: f64| -> f64 {
            let key = caves::key_of(self.t_k, self.p, 0.3, 2f64.powf(hi / 2.0), 2f64.powf(li / 2.0).round().max(1.0), 1.0e6, sat);
            let t = self.cache.lock().unwrap().get(&self.set, &key).map_or(f64::INFINITY, |t| t.t_cap_yr);
            t.max(1.0).log10()
        };
        let (a, b, c, d) = (get(h0, l0), get(h0 + 1.0, l0), get(h0, l0 + 1.0), get(h0 + 1.0, l0 + 1.0));
        if !(a.is_finite() && b.is_finite() && c.is_finite() && d.is_finite()) {
            // past the realm's longest run on some corner: the nearest corner's answer
            let n = match (fh >= 0.5, fl >= 0.5) {
                (false, false) => a,
                (true, false) => b,
                (false, true) => c,
                (true, true) => d,
            };
            return 10f64.powf(n);
        }
        10f64.powf((1.0 - fh) * (1.0 - fl) * a + fh * (1.0 - fl) * b + (1.0 - fh) * fl * c + fh * fl * d)
    }
}

/// A uniform number in (0, 1) and a standard normal one, from the world's hash (`ink::hash`).
fn unit(x: i32, y: i32, s: u32) -> f64 {
    (f64::from(crate::hash(x, y, s)) + 0.5) / 4_294_967_296.0
}
fn normal(x: i32, y: i32, s: u32) -> f64 {
    let (u1, u2) = (unit(x, y, s), unit(x, y, s ^ 0x9e37_79b9));
    (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
}

/// The 16 directions of the fissure lattice.
const DIRS: [(i32, i32); 16] = [(1, 0), (2, 1), (1, 1), (1, 2), (0, 1), (-1, 2), (-1, 1), (-2, 1), (-1, 0), (-2, -1), (-1, -1), (-1, -2), (0, -1), (1, -2), (1, -1), (2, -1)];

/// The solved table's head at a map point, m over the sea (`GroundMaps::head_m`, between the cells' middles; the sea's cells at 0).
pub fn head_at(maps: &GroundMaps, mx: f64, my: f64) -> f64 {
    let (fx, fy) = (mx / CELL_M - 0.5, my / CELL_M - 0.5);
    let (x0, y0) = (fx.floor() as i32, fy.floor() as i32);
    let (tx, ty) = (fx - f64::from(x0), fy - f64::from(y0));
    let at = |x: i32, y: i32| -> f64 {
        let (x, y) = (x.clamp(0, W - 1), y.clamp(0, H - 1));
        let i = (y * W + x) as usize;
        if i < maps.z_m.len() && maps.z_m[i] > 0 { f64::from(maps.head_m[i]) } else { 0.0 }
    };
    (1.0 - tx) * (1.0 - ty) * at(x0, y0) + tx * (1.0 - ty) * at(x0 + 1, y0) + (1.0 - tx) * ty * at(x0, y0 + 1) + tx * ty * at(x0 + 1, y0 + 1)
}

/// Is the makeup's rock at a point soluble (the rules' test)?
fn soluble(v: &Voxels, m: &Maturity, mx: f64, my: f64, z: f64, col: &voxel::Column) -> bool {
    let mat = voxel::rock_mat(v.rock_at(mx, my, z));
    let comp = m.mk.comp_in(mat, mx, my, z, col.ground - z, wet_of_column(col));
    soluble_share(m.mk.comp(comp)) >= 0.5
}

/// One input of a sheet.
#[derive(Clone, Copy, Debug)]
struct Input {
    node: u32,
    kind: usize,
    /// Its water, m3/yr, the saturation it comes in with (c / ceq), the table's head at it (m over the sea).
    q: f64,
    sat: f64,
    head: f64,
}

/// One conduit edge as laid, for the tests: the sheet, its two ends (map m), equivalent diameter (m), water (m3/yr), capture year.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Edge {
    pub sheet: u32,
    pub a: (f64, f64),
    pub b: (f64, f64),
    pub d: f64,
    pub q: f64,
    pub t_b: f64,
    /// The node it drains to is this sheet's edge's own `b`; the index of the edge downstream in `Genesis::edges` (u32::MAX: an outlet).
    pub down: u32,
    pub kind: usize,
    /// A maze's second way (diffuse recharge: the edges to the other drains beside a captured node whose fissures are as open as the
    /// one it took), not part of the tree.
    pub maze: bool,
}

/// The speleogenesis' answer.
pub struct Genesis {
    pub passages: Vec<Passages>,
    pub edges: Vec<Edge>,
    pub tally: Tally,
}

/// One sheet's answer.
struct SheetOut {
    passages: Vec<Passages>,
    edges: Vec<Edge>,
    inputs: [usize; 3],
    captured: [usize; 3],
    conduit_m: [f64; 3],
    outlets: usize,
    nodes: usize,
    captures: Vec<f64>,
    stand: f64,
    networks: Vec<f64>,
    switch_off: [usize; 3],
}

/// Lay the karst of the realm by its genesis. `v` holds the generated caves (the stillstand record's bands are their `cave`s);
/// returns the networks (one `Passages` a sheet and cell, each piece in the cell of its upstream end), the edges and the tally.
pub fn layout(v: &Voxels, m: &Maturity, o: &Opts) -> Genesis {
    let t0 = std::time::Instant::now();
    let s = &v.s;
    let mk = &m.mk;
    let mut tally = Tally::default();
    let Some(maps) = mk.chem.maps.as_ref() else {
        tally.notes.push("the bake has no ground water maps: no genesis".into());
        return Genesis { passages: Vec::new(), edges: Vec::new(), tally };
    };
    // the air the conduit dissolves with
    let t_k = o.t_k.unwrap_or_else(|| mk.chem.sea.as_ref().map_or(282.5684, |x| x.t_k));
    // (12-02 lead, from EROSION v3's audit: the realm's 252 "ppm" is already the CO2's partial pressure, 2.52e-4 bar —
    // `climate.rs` p_co2_ppm = p0_bar / P0_BAR * 320 with P0_BAR 3.2e-4 bar — so it is not multiplied by the air's total
    // pressure again; to atm by 1.01325 as the realm's `karst_epoch` does)
    let p = o.p_co2_atm.unwrap_or(252.0e-6 / 1.01325);
    let ceq = karst::ceq_closed(t_k, p).ceq;
    let cap = Capture { set: caves::Set::default(), cache: Mutex::new(caves::Cache::new()), t_k, p };
    tally.notes.push(format!("air {t_k:.2} K, pCO2 {p:.3e} atm, calcite saturation (closed) {:.4} mol/m3", ceq * 1e6));

    // THE STILLSTAND RECORD: each band of the generator's caves with its dwell (the hollow it was made of)
    let mut dwell: HashMap<((i32, i32), usize, i32), u32> = HashMap::new();
    for &(c, h) in &s.hollows {
        let (x, y) = (c as i32 % W, c as i32 / W);
        let beds = s.beds(x, y);
        let k = usize::from(h.bed);
        if k >= beds.len() {
            continue;
        }
        let top_k: i32 = beds[k + 1..].iter().map(|b| i32::from(b.thick)).sum();
        let level = top_k + i32::from(beds[k].thick) - i32::from(h.up);
        let e = dwell.entry(((x, y), k, (level - 5).max(0))).or_default();
        *e = e.saturating_add(h.kyr);
    }
    let mut bands: Vec<Band> = Vec::new();
    for p in &v.caves {
        tally.bands += 1;
        let c = p.cave;
        let (cx, cy) = ((f64::from(c.at.0) + 0.5) * CELL_M, (f64::from(c.at.1) + 0.5) * CELL_M);
        let col = v.column_raw(cx, cy, false);
        let mid = 0.5 * (p.top_m + p.bot_m);
        if !soluble(v, m, cx, cy, mid, &col) {
            continue;
        }
        let kyr = dwell.get(&(c.at, c.bed, c.depth)).copied().unwrap_or(0);
        if kyr == 0 {
            continue;
        }
        bands.push(Band { at: c.at, top: p.top_m, bot: p.bot_m, kyr, cave: c });
    }
    tally.bands_soluble = bands.len();
    // the time the table has stood lower than each band in its cell (the dwell of the cell's lower bands), years; the next lower
    // band's top (where a keyhole's canyon stops)
    let mut by_cell: HashMap<(i32, i32), Vec<usize>> = HashMap::new();
    for (i, b) in bands.iter().enumerate() {
        by_cell.entry(b.at).or_default().push(i);
    }
    let mut lower = vec![0.0f64; bands.len()];
    let mut next_below = vec![f64::NEG_INFINITY; bands.len()];
    for list in by_cell.values() {
        for &i in list {
            for &j in list {
                if bands[j].mid() < bands[i].mid() - 1e-6 {
                    lower[i] += f64::from(bands[j].kyr) * 1000.0;
                    next_below[i] = next_below[i].max(bands[j].top);
                }
            }
        }
    }

    // THE SHEETS: bands of neighbouring cells that overlap in height (the generator's own test of two levels joining)
    let mut parent: Vec<usize> = (0..bands.len()).collect();
    fn find(p: &mut [usize], i: usize) -> usize {
        let mut r = i;
        while p[r] != r {
            r = p[r];
        }
        let mut j = i;
        while p[j] != r {
            let n = p[j];
            p[j] = r;
            j = n;
        }
        r
    }
    let joins = |a: &Band, b: &Band| {
        let th = (a.top - a.bot).max(b.top - b.bot);
        b.bot <= a.top + th && b.top >= a.bot - th && (b.mid() - a.mid()).abs() < 2.0 * th.max(10.0)
    };
    for (i, b) in bands.iter().enumerate() {
        for dy in -1..=1 {
            for dx in -1..=1 {
                if (dx, dy) == (0, 0) {
                    continue;
                }
                if let Some(list) = by_cell.get(&(b.at.0 + dx, b.at.1 + dy)) {
                    // the neighbour's band nearest in height that joins
                    if let Some(&j) = list.iter().filter(|&&j| joins(b, &bands[j])).min_by(|&&j, &&k| (bands[j].mid() - b.mid()).abs().total_cmp(&(bands[k].mid() - b.mid()).abs()).then(j.cmp(&k))) {
                        let (ri, rj) = (find(&mut parent, i), find(&mut parent, j));
                        if ri != rj {
                            parent[ri.max(rj)] = ri.min(rj);
                        }
                    }
                }
            }
        }
    }
    let mut sheets: Vec<Vec<usize>> = Vec::new();
    let mut root_ix: HashMap<usize, usize> = HashMap::new();
    for i in 0..bands.len() {
        let r = find(&mut parent, i);
        let k = *root_ix.entry(r).or_insert_with(|| {
            sheets.push(Vec::new());
            sheets.len() - 1
        });
        // one band a cell in a sheet (of two overlapping bands of one cell, the first)
        if !sheets[k].iter().any(|&j| bands[j].at == bands[i].at) {
            sheets[k].push(i);
        }
    }
    tally.sheets = sheets.len();
    tally.sheet_cells = sheets.iter().map(|x| x.len()).sum();

    let area = voxel::drained(s);
    // the sheets, in parallel (each the same on any thread), largest first
    let mut order: Vec<usize> = (0..sheets.len()).collect();
    order.sort_by_key(|&k| (std::cmp::Reverse(sheets[k].len()), k));
    let threads = o.threads.max(1);
    let next = std::sync::atomic::AtomicUsize::new(0);
    let mut outs: Vec<(usize, SheetOut)> = std::thread::scope(|sc| {
        let hs: Vec<_> = (0..threads)
            .map(|_| {
                sc.spawn(|| {
                    let mut out = Vec::new();
                    loop {
                        let q = next.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                        if q >= order.len() {
                            break;
                        }
                        let k = order[q];
                        out.push((k, sheet(v, m, o, maps, &cap, ceq, &area, &bands, &lower, &next_below, &sheets[k], k as u32)));
                    }
                    out
                })
            })
            .collect();
        hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
    });
    outs.sort_by_key(|x| x.0);
    let mut passages = Vec::new();
    let mut edges: Vec<Edge> = Vec::new();
    let (mut caps, mut stands, mut nets) = (Vec::new(), Vec::new(), Vec::new());
    for (_, so) in outs {
        passages.extend(so.passages);
        let base = edges.len() as u32;
        edges.extend(so.edges.into_iter().map(|mut e| {
            if e.down != u32::MAX {
                e.down += base;
            }
            e
        }));
        for k in 0..3 {
            tally.inputs[k] += so.inputs[k];
            tally.captured[k] += so.captured[k];
            tally.switch_off[k] += so.switch_off[k];
            tally.conduit_m[k] += so.conduit_m[k];
        }
        tally.outlets += so.outlets;
        tally.nodes += so.nodes;
        caps.extend(so.captures);
        stands.push(so.stand);
        nets.extend(so.networks);
    }
    let q = |v: &mut Vec<f64>, p: f64| -> f64 {
        if v.is_empty() {
            return f64::NAN;
        }
        v.sort_by(f64::total_cmp);
        v[((v.len() - 1) as f64 * p) as usize]
    };
    tally.stand_yr = [q(&mut stands, 0.1), q(&mut stands, 0.5), q(&mut stands, 0.9)];
    tally.capture_yr = [q(&mut caps, 0.1), q(&mut caps, 0.5), q(&mut caps, 0.9)];
    let len = |e: &Edge| ((e.b.0 - e.a.0).powi(2) + (e.b.1 - e.a.1).powi(2)).sqrt();
    let mut ds: Vec<f64> = edges.iter().map(|e| e.d).collect();
    tally.d_m = [q(&mut ds, 0.1), q(&mut ds, 0.5), q(&mut ds, 0.9), q(&mut ds, 1.0)];
    let lsum: f64 = edges.iter().map(len).sum();
    tally.d_mean_m = edges.iter().map(|e| e.d * len(e)).sum::<f64>() / lsum.max(1e-9);
    tally.laid_m = lsum;
    tally.networks = nets.len();
    tally.longest_m = nets.iter().cloned().fold(0.0, f64::max);
    tally.templates = cap.cache.lock().unwrap().built;
    tally.seconds = t0.elapsed().as_secs_f64();
    Genesis { passages, edges, tally }
}

#[derive(PartialEq)]
struct Q(f64, u32);
impl Eq for Q {}
impl PartialOrd for Q {
    fn partial_cmp(&self, o: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(o))
    }
}
impl Ord for Q {
    fn cmp(&self, o: &Self) -> std::cmp::Ordering {
        o.0.total_cmp(&self.0).then(o.1.cmp(&self.1))
    }
}

/// The race's lattice state: the least resistance from every node to a drain, the length of that path, the next node on it, the
/// drain it ends at.
struct Paths {
    cost: Vec<f64>,
    plen: Vec<f64>,
    leq: Vec<f64>,
    via: Vec<u32>,
    src: Vec<u32>,
    changed: Vec<bool>,
}

impl Paths {
    /// Dijkstra from new drains, keeping every distance the new ones do not better.
    fn relax(&mut self, seeds: &[u32], adj: &[Vec<(u32, f64, f64, f64)>]) {
        let mut heap = BinaryHeap::new();
        for &sd in seeds {
            let i = sd as usize;
            self.cost[i] = 0.0;
            self.plen[i] = 0.0;
            self.leq[i] = 0.0;
            self.via[i] = u32::MAX;
            self.src[i] = sd;
            self.changed[i] = true;
            heap.push(Q(0.0, sd));
        }
        while let Some(Q(c, i)) = heap.pop() {
            let i = i as usize;
            if c > self.cost[i] {
                continue;
            }
            for &(j, len, w, le) in &adj[i] {
                let j = j as usize;
                let nc = c + w;
                if nc < self.cost[j] {
                    self.cost[j] = nc;
                    self.plen[j] = self.plen[i] + len;
                    self.leq[j] = self.leq[i] + le;
                    self.via[j] = i as u32;
                    self.src[j] = self.src[i];
                    self.changed[j] = true;
                    heap.push(Q(nc, j as u32));
                }
            }
        }
    }
}

/// One sheet: its fissure lattice, inputs and outlets, the capture race, the conduits' sizes, the pieces.
#[allow(clippy::too_many_arguments)]
fn sheet(v: &Voxels, m: &Maturity, o: &Opts, maps: &GroundMaps, cap: &Capture, ceq: f64, area: &[u32], bands: &[Band], lower: &[f64], next_below: &[f64], cells: &[usize], sid: u32) -> SheetOut {
    let s = &v.s;
    let n_per = (CELL_M / o.node_m).round() as i32;
    let nm = CELL_M / f64::from(n_per);
    let by_cell: HashMap<(i32, i32), usize> = cells.iter().map(|&b| (bands[b].at, b)).collect();
    // the stand: the median dwell of the sheet's cells
    let mut kyrs: Vec<u32> = cells.iter().map(|&b| bands[b].kyr).collect();
    kyrs.sort();
    let stand = f64::from(kyrs[kyrs.len() / 2]) * 1000.0;
    let mid_of = |c: (i32, i32)| by_cell.get(&c).map(|&b| bands[b].mid());
    // the beds' dip: each cell's gradient of its band's middle (m per m), from the neighbours in the sheet
    let grad = |c: (i32, i32)| -> (f64, f64) {
        let m0 = mid_of(c).unwrap_or(0.0);
        let side = |dx: i32, dy: i32| mid_of((c.0 + dx, c.1 + dy));
        let g = |p: Option<f64>, n: Option<f64>| match (p, n) {
            (Some(a), Some(b)) => (a - b) / (2.0 * CELL_M),
            (Some(a), None) => (a - m0) / CELL_M,
            (None, Some(b)) => (m0 - b) / CELL_M,
            _ => 0.0,
        };
        (g(side(1, 0), side(-1, 0)), g(side(0, 1), side(0, -1)))
    };
    // THE LATTICE: the nodes of the sheet's cells
    let mut nodes: Vec<(i32, i32)> = Vec::new();
    for &b in cells {
        let (x, y) = bands[b].at;
        for j in 0..n_per {
            for i in 0..n_per {
                nodes.push((x * n_per + i, y * n_per + j));
            }
        }
    }
    nodes.sort();
    let nn = nodes.len();
    let ix: HashMap<(i32, i32), u32> = nodes.iter().enumerate().map(|(i, &n)| (n, i as u32)).collect();
    let xy = |n: (i32, i32)| ((f64::from(n.0) + 0.5) * nm, (f64::from(n.1) + 0.5) * nm);
    let cell_of = |n: (i32, i32)| (n.0.div_euclid(n_per), n.1.div_euclid(n_per));
    // a node's height: the bands' middles laid between the cells' middles (a cell not in the sheet takes the node's own cell's)
    let zs: Vec<f64> = nodes
        .iter()
        .map(|&n| {
            let (mx, my) = xy(n);
            let (fx, fy) = (mx / CELL_M - 0.5, my / CELL_M - 0.5);
            let (x0, y0) = (fx.floor() as i32, fy.floor() as i32);
            let (tx, ty) = (fx - f64::from(x0), fy - f64::from(y0));
            let own = mid_of(cell_of(n)).unwrap_or(0.0);
            [(0, 0, (1.0 - tx) * (1.0 - ty)), (1, 0, tx * (1.0 - ty)), (0, 1, (1.0 - tx) * ty), (1, 1, tx * ty)].iter().map(|&(dx, dy, w)| w * mid_of((x0 + dx, y0 + dy)).unwrap_or(own)).sum()
        })
        .collect();
    let heads: Vec<f64> = nodes
        .iter()
        .map(|&n| {
            let (mx, my) = xy(n);
            head_at(maps, mx, my)
        })
        .collect();
    // the joint sets of the 8 km block a node lies in
    let joints = |n: (i32, i32)| -> [f64; 2] {
        let (bx, by) = ((f64::from(n.0) * nm / 8000.0).floor() as i32, (f64::from(n.1) * nm / 8000.0).floor() as i32);
        let t1 = unit(bx, by, 0x701e) * std::f64::consts::PI;
        // judgment: the second set at right angles to the first, +-15 degrees
        let t2 = t1 + std::f64::consts::FRAC_PI_2 + (unit(bx, by, 0x702e) - 0.5) * 30f64.to_radians();
        [t1, t2]
    };
    let tol = o.joint_tol_deg.to_radians();
    let pi = std::f64::consts::PI;
    // an edge's length, its laminar resistance (len / f^3, f its aperture over the standard fissure's; the same both ways: the path the
    // water takes) and its length as a standard fissure of the same breakthrough time: Dreybrodt 2005 Eq. 3.12, TB ~ L^(2n/(n-1))
    // a0^(-(2n+1)/(n-1)), n = 4 (`karst::N_NEAR`), so a fissure f times the standard's breaks through as one of length L f^(-9/8)
    let n4 = karst::N_NEAR;
    let tb_exp = ((2.0 * n4 + 1.0) / (n4 - 1.0)) / ((2.0 * n4) / (n4 - 1.0));
    let edge = |a: (i32, i32), b: (i32, i32)| -> (f64, f64, f64) {
        let (pa, pb) = (xy(a), xy(b));
        let (dx, dy) = (pb.0 - pa.0, pb.1 - pa.1);
        let len = (dx * dx + dy * dy).sqrt();
        let ang = dy.atan2(dx);
        let (lo, hi) = if a < b { (a, b) } else { (b, a) };
        let mut f = (normal(lo.0.wrapping_mul(7919).wrapping_add(hi.0), lo.1.wrapping_mul(104_729).wrapping_add(hi.1), 0xa9e7) * o.sigma_ln_a).exp();
        let mid = (0.5 * (pa.0 + pb.0), 0.5 * (pa.1 + pb.1));
        for th in joints(lo) {
            let d = ((ang - th).rem_euclid(pi) + pi / 2.0).rem_euclid(pi) - pi / 2.0;
            if d.abs() <= tol {
                // on one of the set's lines (along th, `joint_spacing_m` apart)
                let off = -th.sin() * mid.0 + th.cos() * mid.1;
                let r = off - (off / o.joint_spacing_m).round() * o.joint_spacing_m;
                if r.abs() <= 0.6 * nm {
                    f *= o.joint_gain;
                    break;
                }
            }
        }
        let (gx, gy) = grad(cell_of(lo));
        let g = (gx * gx + gy * gy).sqrt();
        if g > 1.0e-4 {
            // along the strike: across the dip
            let al = ((dx * -gy + dy * gx) / (len * g)).abs();
            f *= 1.0 + (o.strike_gain - 1.0) * al.powi(8);
        }
        (len, len / (f * f * f), len * f.powf(-tb_exp))
    };
    let adj: Vec<Vec<(u32, f64, f64, f64)>> = (0..nn)
        .map(|i| {
            let n = nodes[i];
            DIRS.iter()
                .filter_map(|&(dx, dy)| {
                    let b = (n.0 + dx, n.1 + dy);
                    ix.get(&b).map(|&j| {
                        let (len, cost, leq) = edge(n, b);
                        (j, len, cost, leq)
                    })
                })
                .collect()
        })
        .collect();

    // THE OUTLETS: the stand's base level was its river (the geology's `hollow`: the base level is a river's level where it drains at
    // least `RIVER_KM2`, else the sea): the band's cells that hold such a river (its node in the middle), or lie by the sea (the
    // node toward it). Ground cut lower since is not an outlet of the stand: the valley was cut after it.
    let mut outlet = vec![false; nn];
    // each outlet's base level today (its river's water, the cell's ground, cut down since the stand; the sea's 0): Dreybrodt 2005
    // p. 21 (scenario A): "The increasing permeability causes the water table to drop until it reaches base level": the network's
    // water stands at its outlet's level, the rock round it drained to it
    let mut base_now = vec![f64::NAN; nn];
    let node_toward = |c: (i32, i32), dx: i32, dy: i32| -> u32 {
        let i = if dx > 0 { n_per - 1 } else if dx < 0 { 0 } else { n_per / 2 };
        let j = if dy > 0 { n_per - 1 } else if dy < 0 { 0 } else { n_per / 2 };
        ix[&(c.0 * n_per + i, c.1 * n_per + j)]
    };
    for &b in cells {
        let bd = &bands[b];
        let (x, y) = bd.at;
        if area[(y * W + x) as usize] >= RIVER_KM2 {
            let i = node_toward(bd.at, 0, 0) as usize;
            outlet[i] = true;
            base_now[i] = f64::from(s.cell(x, y).height).max(0.0);
        }
        for dy in -1..=1 {
            for dx in -1..=1 {
                if (dx, dy) == (0, 0) || x + dx < 0 || y + dy < 0 || x + dx >= W || y + dy >= H {
                    continue;
                }
                if s.cell(x + dx, y + dy).water == Water::Sea {
                    let i = node_toward(bd.at, dx, dy) as usize;
                    outlet[i] = true;
                    base_now[i] = 0.0;
                }
            }
        }
    }
    if !outlet.iter().any(|&x| x) {
        // judgment: a sheet the ground cuts nowhere has its spring at its lowest head
        let i = (0..nn).min_by(|&a, &b| heads[a].total_cmp(&heads[b]).then(a.cmp(&b))).unwrap();
        outlet[i] = true;
        base_now[i] = heads[i];
    }
    // THE INPUTS
    let col_sat = |mx: f64, my: f64| -> f64 {
        // the realm's soil water: its Ca over its water (mol/cm3) against the conduit's saturation, at most 0.95 (the key's last bin)
        let sw = m.mk.column_of(mx, my).and_then(|ci| m.mk.chem.cols.get(ci as usize)).and_then(|c| c.soil_water);
        match sw {
            Some(w) if w.water_mol > 0.0 => (w.load[0] / (w.water_mol * 18.015) / ceq).clamp(0.0, 0.95),
            _ => 0.95,
        }
    };
    let mut inputs: Vec<Input> = Vec::new();
    for &b in cells {
        let bd = &bands[b];
        let (x, y) = bd.at;
        let (cx, cy) = ((f64::from(x) + 0.5) * CELL_M, (f64::from(y) + 0.5) * CELL_M);
        let col = v.column_raw(cx, cy, false);
        let i = (y * W + x) as usize;
        let rech = if i < maps.recharge_m_yr.len() { f64::from(maps.recharge_m_yr[i]).max(0.0) } else { 0.0 };
        // the soluble rock reaches the ground (under at most the soil) at each node: the karst outcrop, node by node (the rock between
        // the cells' middles is the voxels' own, so the outcrop's edge is the beds' and not the cells')
        let out_at: Vec<bool> = (0..n_per * n_per)
            .map(|k| {
                let (mx, my) = xy((x * n_per + k % n_per, y * n_per + k / n_per));
                let c = v.column_raw(mx, my, false);
                [1.0, 4.0].iter().all(|&d| soluble(v, m, mx, my, c.ground - d, &c))
            })
            .collect();
        let outcrop = out_at.iter().filter(|&&o| o).count() * 2 >= out_at.len();
        let _ = &col;
        if outcrop {
            // the streams off insoluble ground that run onto it sink: an input at the side they come from
            for dy in -1..=1 {
                for dx in -1..=1 {
                    let (ux, uy) = (x + dx, y + dy);
                    if (dx, dy) == (0, 0) || ux < 0 || uy < 0 || ux >= W || uy >= H || s.down(ux, uy) != Some((x, y)) {
                        continue;
                    }
                    let up = s.cell(ux, uy);
                    if up.water != Water::Land || up.river == 0 {
                        continue;
                    }
                    let (umx, umy) = ((f64::from(ux) + 0.5) * CELL_M, (f64::from(uy) + 0.5) * CELL_M);
                    let ucol = v.column_raw(umx, umy, false);
                    if soluble(v, m, umx, umy, ucol.ground - 1.0, &ucol) {
                        continue;
                    }
                    let node = node_toward(bd.at, dx, dy);
                    inputs.push(Input { node, kind: SINK, q: f64::from(up.river) * 1000.0, sat: o.sink_saturation, head: heads[node as usize] });
                }
            }
            // the rain on the outcrop: a doline at a node of the cell (judgment: the cell's dice pick the node)
            if rech > 0.0 {
                let r = crate::hash(x, y, 0xd011);
                let node = ix[&(x * n_per + (r % n_per as u32) as i32, y * n_per + ((r >> 8) % n_per as u32) as i32)];
                inputs.push(Input { node, kind: DOLINE, q: rech * CELL_M * CELL_M, sat: col_sat(cx, cy), head: heads[node as usize] });
            }
        }
        if o.diffuse && rech > 0.0 {
            // the nodes under an insoluble cap take the rain through it
            let sat = col_sat(cx, cy);
            for k in 0..n_per * n_per {
                if !out_at[k as usize] {
                    let node = ix[&(x * n_per + k % n_per, y * n_per + k / n_per)];
                    inputs.push(Input { node, kind: DIFFUSE, q: rech * nm * nm, sat, head: heads[node as usize] });
                }
            }
        }
    }
    // THE RACE
    let mut ps = Paths { cost: vec![f64::INFINITY; nn], plen: vec![0.0; nn], leq: vec![0.0; nn], via: vec![u32::MAX; nn], src: vec![u32::MAX; nn], changed: vec![false; nn] };
    let mut is_drain = vec![false; nn];
    let mut drain_head = vec![f64::NAN; nn];
    // the conduit tree: per node the node it drains to (u32::MAX: none, or an outlet), its water (m3/yr), the water's saturation
    // (times the water), its capture year, the capacity of the water through it (m2 of cross-section a year), the input kind
    let mut down = vec![u32::MAX; nn];
    let mut qn = vec![0.0f64; nn];
    let mut qsat = vec![0.0f64; nn];
    let mut t_b = vec![f64::INFINITY; nn];
    let mut mrate = vec![0.0f64; nn];
    let mut kind_of = vec![usize::MAX; nn];
    // the maze's second ways: (node, the drain beside it)
    let mut extra: Vec<(usize, usize)> = Vec::new();
    let outs: Vec<u32> = (0..nn as u32).filter(|&i| outlet[i as usize]).collect();
    for &i in &outs {
        is_drain[i as usize] = true;
        drain_head[i as usize] = heads[i as usize];
        t_b[i as usize] = 0.0;
    }
    ps.relax(&outs, &adj);
    // Dreybrodt 2005 pp. 44-45 (`karst-palmer-dreybrodt.md` 3.5): water that comes in above the switch concentration (`karst::SWITCH_C`
    // of saturation) has no breakthrough: "as c0 approaches ceq ... breakthrough no longer occurs ... the fracture widens uniformly":
    // such an input does not race (it is counted, it opens no conduit)
    let racing: Vec<bool> = inputs.iter().map(|inp| inp.sat < karst::SWITCH_C).collect();
    let mut switch_off = [0usize; 3];
    for (r, i) in racing.iter().zip(&inputs) {
        if !r {
            switch_off[i.kind] += 1;
        }
    }
    let mut tb: Vec<f64> = inputs.iter().map(|inp| cap.at(inp.head - drain_head[ps.src[inp.node as usize] as usize], ps.leq[inp.node as usize], inp.sat)).collect();
    let mut prog = vec![0.0f64; inputs.len()];
    let mut done = vec![false; inputs.len()];
    let mut t_now = 0.0f64;
    let mut so = SheetOut { passages: Vec::new(), edges: Vec::new(), inputs: [0; 3], captured: [0; 3], conduit_m: [0.0; 3], outlets: outs.len(), nodes: nn, captures: Vec::new(), stand, networks: Vec::new(), switch_off };
    for inp in &inputs {
        so.inputs[inp.kind] += 1;
    }
    // an input's water down the conduit from its node to the outlet, its dissolving capacity spread over that whole way
    let feed = |inp: &Input, down: &[u32], qn: &mut [f64], qsat: &mut [f64], mrate: &mut [f64]| {
        let mut way = 0.0;
        let mut j = inp.node as usize;
        while down[j] != u32::MAX {
            let d = down[j] as usize;
            let (pa, pb) = (xy(nodes[j]), xy(nodes[d]));
            way += ((pb.0 - pa.0).powi(2) + (pb.1 - pa.1).powi(2)).sqrt();
            j = d;
        }
        // m3/yr x mol/m3 x m3/mol over m: m2 of cross-section a year
        let cap_m2_yr = inp.q * ceq * 1.0e6 * (1.0 - inp.sat) * karst::V_CALCITE * 1.0e-6 / way.max(nm);
        let mut j = inp.node as usize;
        loop {
            qn[j] += inp.q;
            qsat[j] += inp.q * inp.sat;
            mrate[j] += cap_m2_yr;
            if down[j] == u32::MAX {
                break;
            }
            j = down[j] as usize;
        }
    };
    loop {
        // the next breakthrough
        let mut best: Option<(f64, usize)> = None;
        for (k, inp) in inputs.iter().enumerate() {
            if done[k] || !racing[k] || !tb[k].is_finite() || !ps.cost[inp.node as usize].is_finite() {
                continue;
            }
            let t = t_now + (1.0 - prog[k]).max(0.0) * tb[k];
            if best.is_none_or(|b| t < b.0) {
                best = Some((t, k));
            }
        }
        let Some((t, k)) = best else { break };
        if t > stand {
            break;
        }
        for j in 0..inputs.len() {
            if !done[j] && racing[j] && tb[j].is_finite() {
                prog[j] += (t - t_now) / tb[j];
            }
        }
        t_now = t;
        done[k] = true;
        let inp = inputs[k];
        so.captured[inp.kind] += 1;
        so.captures.push(t);
        // the path to the drain becomes conduit, at the drain's head
        let mut path = vec![inp.node];
        let mut i = inp.node as usize;
        while !is_drain[i] {
            i = ps.via[i] as usize;
            path.push(i as u32);
        }
        let dh = drain_head[i];
        let mut new_drains = Vec::new();
        for w in path.windows(2) {
            let (a, b) = (w[0] as usize, w[1] as usize);
            if !is_drain[a] {
                is_drain[a] = true;
                drain_head[a] = dh;
                down[a] = b as u32;
                t_b[a] = t;
                kind_of[a] = inp.kind;
                new_drains.push(a as u32);
                let (pa, pb) = (xy(nodes[a]), xy(nodes[b]));
                so.conduit_m[inp.kind] += ((pb.0 - pa.0).powi(2) + (pb.1 - pa.1).powi(2)).sqrt();
            }
        }
        feed(&inp, &down, &mut qn, &mut qsat, &mut mrate);
        // DIFFUSE recharge forms networks (Palmer 1991: "Maze caves form where ... discharge or renewal of undersaturation is uniform
        // along many alternate routes"; "Diffuse recharge also forms networks"): the node's other fissures to drains beside it whose
        // resistance is within twice its own way's open with it (judgment: "at similar rates" read as a factor two)
        if inp.kind == DIFFUSE && down[inp.node as usize] != u32::MAX {
            let n = inp.node as usize;
            let own = adj[n].iter().find(|e| e.0 as usize == down[n] as usize).map_or(f64::INFINITY, |e| e.2);
            for &(j, _, c, _) in &adj[n] {
                let j = j as usize;
                if j != down[n] as usize && is_drain[j] && down[j] as usize != n && c <= 2.0 * own {
                    extra.push((n, j));
                }
            }
        }
        if !new_drains.is_empty() {
            ps.changed.iter_mut().for_each(|c| *c = false);
            ps.relax(&new_drains, &adj);
            for (q, inp) in inputs.iter().enumerate() {
                if !done[q] && ps.changed[inp.node as usize] {
                    tb[q] = cap.at(inp.head - drain_head[ps.src[inp.node as usize] as usize], ps.leq[inp.node as usize], inp.sat);
                }
            }
        }
        // inputs the conduit now runs through take it at once (their water joins it)
        for q in 0..inputs.len() {
            if !done[q] && racing[q] && is_drain[inputs[q].node as usize] {
                done[q] = true;
                so.captured[inputs[q].kind] += 1;
                feed(&inputs[q], &down, &mut qn, &mut qsat, &mut mrate);
            }
        }
    }
    // THE SIZES: wall retreat at the kinetic rate of the water's undersaturation, the cross-section's growth then bound by the water's
    // capacity, from capture to the stand's end; at most the realm's widest passage
    // Dreybrodt 2005 Eq. 2.10-2.12: F = alpha (ceq - c), k1 = alpha ceq: the book's k1 (and kn, by continuity at the switch) are for its
    // standard water, ceq = 2e-6 mol/cm3 (Table 3.1); the realm's water's rates scale with its own ceq. Turbulent (no diffusion cap).
    let k0 = karst::Kinetics::dreybrodt();
    let sc = ceq / CEQ_TABLE_3_1;
    let kin = karst::Kinetics { d: None, k_far: k0.k_far * sc, k_near: k0.k_near * sc, ..k0 };
    let d_cap = caves::Set::default().aperture_cap_cm / 100.0;
    let mut d_node = vec![0.0f64; nn];
    for a in 0..nn {
        if down[a] == u32::MAX || qn[a] <= 0.0 {
            continue;
        }
        let tg = (stand - t_b[a]).max(0.0);
        let u = 1.0 - qsat[a] / qn[a];
        let sk = kin.retreat_cm_yr(u, 100.0, ceq) / 100.0;
        let mr = mrate[a].max(1e-30);
        let d = if sk <= 0.0 {
            0.0
        } else {
            let d1 = mr / (pi * sk);
            let t1 = d1 / (2.0 * sk);
            if tg <= t1 { 2.0 * sk * tg } else { (d1 * d1 + 4.0 / pi * mr * (tg - t1)).sqrt() }
        };
        d_node[a] = d.min(d_cap);
    }
    // THE PIECES: each conduit edge from its node to the node it drains to, meandering as the generator's do
    let mut edge_ix = vec![u32::MAX; nn];
    let mut k = 0u32;
    for a in 0..nn {
        if down[a] != u32::MAX && d_node[a] >= o.min_d_m {
            edge_ix[a] = k;
            k += 1;
        }
    }
    // each node's network's water today: its root outlet's base level
    let water_now = |a: usize| -> f64 {
        let mut j = a;
        while down[j] != u32::MAX {
            j = down[j] as usize;
        }
        if base_now[j].is_nan() { heads[j] } else { base_now[j] }
    };
    let mut segs_by_cell: HashMap<(i32, i32), Vec<Seg>> = HashMap::new();
    for a in 0..nn {
        if edge_ix[a] == u32::MAX {
            continue;
        }
        let table = water_now(a);
        let b = down[a] as usize;
        let d = d_node[a];
        let c = cell_of(nodes[a]);
        let bi = by_cell[&c];
        let band = &bands[bi];
        let w = d / TUBE_ASPECT.sqrt();
        let hgt = (d * TUBE_ASPECT.sqrt()).min(band.top - band.bot);
        // the keyhole: the time the table has stood lower in this cell, at Palmer's entrenchment, down to the next lower stand's top
        let room = (zs[a] - hgt / 2.0 - next_below[bi] - 1.0).max(0.0);
        let canyon = (o.vadose_mm_kyr * 1.0e-3 * lower[bi] / 1000.0).min(room);
        let (pa, pb) = (xy(nodes[a]), xy(nodes[b]));
        let (za, zb) = (zs[a], zs[b]);
        let (dx, dy) = (pb.0 - pa.0, pb.1 - pa.1);
        let len = (dx * dx + dy * dy).sqrt();
        let (ux, uy) = (dx / len, dy / len);
        let (px, py) = (-uy, ux);
        let amp = voxel::MEANDER_AMP * w;
        let wave = voxel::MEANDER_M * w;
        let phase = unit(nodes[a].0, nodes[a].1, 0x3e4d) * std::f64::consts::TAU;
        let at = |t: f64| -> [f64; 3] {
            let along = t * len;
            let off = amp * (pi * t).sin() * (along / wave * std::f64::consts::TAU + phase).sin();
            [pa.0 + ux * along + px * off, pa.1 + uy * along + py * off, za + (zb - za) * t]
        };
        let steps = ((len / 12.0).ceil() as usize).max(2);
        let list = segs_by_cell.entry(c).or_default();
        for q in 0..steps {
            let (t0, t1) = (q as f64 / steps as f64, (q + 1) as f64 / steps as f64);
            list.push(Seg { a: at(t0), b: at(t1), w, h: hgt, canyon, arch: 0.0, table });
        }
        so.edges.push(Edge { sheet: sid, a: pa, b: pb, d, q: qn[a], t_b: t_b[a], down: edge_ix[b], kind: kind_of[a], maze: false });
    }
    // the maze's second ways, as wide as the node's own passage (judgment), drawn straight between the two nodes
    extra.sort();
    extra.dedup_by(|x, y| (x.0.min(x.1), x.0.max(x.1)) == (y.0.min(y.1), y.0.max(y.1)));
    for &(a, b) in &extra {
        let d = d_node[a].min(d_node[b].max(d_node[a]));
        if d < o.min_d_m {
            continue;
        }
        let c = cell_of(nodes[a]);
        let band = &bands[by_cell[&c]];
        let w = d / TUBE_ASPECT.sqrt();
        let hgt = (d * TUBE_ASPECT.sqrt()).min(band.top - band.bot);
        let (pa, pb) = (xy(nodes[a]), xy(nodes[b]));
        let (za, zb) = (zs[a], zs[b]);
        let len = ((pb.0 - pa.0).powi(2) + (pb.1 - pa.1).powi(2)).sqrt();
        let steps = ((len / 12.0).ceil() as usize).max(2);
        let at = |t: f64| [pa.0 + (pb.0 - pa.0) * t, pa.1 + (pb.1 - pa.1) * t, za + (zb - za) * t];
        let list = segs_by_cell.entry(c).or_default();
        for q in 0..steps {
            let (t0, t1) = (q as f64 / steps as f64, (q + 1) as f64 / steps as f64);
            list.push(Seg { a: at(t0), b: at(t1), w, h: hgt, canyon: 0.0, arch: 0.0, table: water_now(a) });
        }
        so.edges.push(Edge { sheet: sid, a: pa, b: pb, d, q: qn[a], t_b: t_b[a], down: u32::MAX, kind: DIFFUSE, maze: true });
    }
    // the ways in: each sink that captured, its stream's shaft down to its conduit (one a cell)
    let mut mouth: HashMap<(i32, i32), (f64, f64, f64)> = HashMap::new();
    for (q, inp) in inputs.iter().enumerate() {
        let n = inp.node as usize;
        if inp.kind == SINK && done[q] && edge_ix[n] != u32::MAX {
            let (mx, my) = xy(nodes[n]);
            mouth.entry(cell_of(nodes[n])).or_insert((mx, my, d_node[n]));
        }
    }
    // the networks: each outlet's tree and its length
    {
        let mut len_of: HashMap<usize, f64> = HashMap::new();
        for a in 0..nn {
            if edge_ix[a] == u32::MAX {
                continue;
            }
            let mut j = a;
            while down[j] != u32::MAX {
                j = down[j] as usize;
            }
            let (pa, pb) = (xy(nodes[a]), xy(nodes[down[a] as usize]));
            *len_of.entry(j).or_default() += ((pb.0 - pa.0).powi(2) + (pb.1 - pa.1).powi(2)).sqrt();
        }
        let mut v: Vec<(usize, f64)> = len_of.into_iter().collect();
        v.sort_by_key(|x| x.0);
        so.networks = v.into_iter().map(|x| x.1).collect();
    }
    let mut keys: Vec<(i32, i32)> = segs_by_cell.keys().copied().collect();
    keys.sort();
    for c in keys {
        let segs = segs_by_cell.remove(&c).unwrap();
        let band = &bands[by_cell[&c]];
        let mut cave = band.cave;
        cave.flooded = false;
        let mo = mouth.get(&c).copied();
        cave.mouth = mo.is_some();
        let width = mo.map_or_else(|| segs.iter().map(|g| g.w).fold(0.0, f64::max), |x| x.2 / TUBE_ASPECT.sqrt());
        let height = segs.iter().map(|g| g.h).fold(0.0, f64::max);
        let void_m3 = segs.iter().map(|g| g.len_m() * (pi / 4.0 * g.w * g.h + 2.0 / 3.0 * CANYON_SHARE * g.w * g.canyon)).sum();
        let table_m = segs.iter().map(|g| g.table).fold(f64::INFINITY, f64::min);
        so.passages.push(Passages { cave, top_m: band.top, bot_m: band.bot, runs: Vec::new(), width, height, segs, standing_from: usize::MAX, void_m3, table_m, mouth_xy: mo.map(|x| (x.0, x.1)) });
    }
    so
}

/// Seed's caves the CAVES v4 way, judged: the karst networks `layout` grows (the mechanics' rules with the soluble host, the network's
/// own canyon and its water at its outlet's base level) and the other dry caves (`super::other`: the same rules without the soluble
/// host: none of them is dissolved), each set judged on its own voxels, then laid together. Junctions between a karst piece and
/// another cave are not judged (they are judged within each set).
pub struct V4 {
    pub voxels: Voxels,
    pub genesis: Genesis,
    pub other: super::other::OtherTally,
    pub karst_rules: voxel::RuleTally,
    pub other_rules: voxel::RuleTally,
}

/// The v4 caves on `s`'s voxels (`spec`), `m` the realm's maturity; `o.threads` workers throughout.
pub fn v4_world(s: &std::sync::Arc<crate::world::settings::Settings>, spec: voxel::Spec, m: &std::sync::Arc<Maturity>, o: &Opts) -> V4 {
    v4_world_on(|| Voxels::new(s.clone(), spec), m, o)
}

/// `v4_world` on whatever ground `make` gives (the fine eroded ground, say), so the sinks and mouths are the drawn surface's.
pub fn v4_world_on(make: impl Fn() -> Voxels, m: &std::sync::Arc<Maturity>, o: &Opts) -> V4 {
    use super::rules::{Opts as ROpts, Rules};
    let base = make();
    let mut g = layout(&base, m, o);
    let (others, other) = super::other::other_caves(&base, m, o.threads);
    let karst_opts = ROpts { keep_canyon: true, conduit_table: true, ..ROpts::default() };
    let kv = make().with_caves(std::mem::take(&mut g.passages)).with_cave_rules(&Rules::new(m.clone(), karst_opts), o.threads);
    let other_opts = ROpts { soluble_host: false, keep_canyon: true, ..ROpts::default() };
    let ov = make().with_caves(others).with_cave_rules(&Rules::new(m.clone(), other_opts), o.threads);
    let karst_rules = kv.rules.clone().unwrap_or_default();
    let other_rules = ov.rules.clone().unwrap_or_default();
    let mut all = kv.caves.clone();
    g.passages = kv.caves;
    all.extend(ov.caves);
    close_blind_mouths(&mut all);
    V4 { voxels: make().with_caves(all), genesis: g, other, karst_rules, other_rules }
}

/// A way in is one only where its shaft lands in a passage. The rules can take the piece under a sink away, which left a
/// pit from the ground down to nothing (12 of seed 22's 45 dry mouths, and 3 more stopped above their passage).
fn close_blind_mouths(caves: &mut [Passages]) -> usize {
    let shut: Vec<usize> = caves
        .iter()
        .enumerate()
        .filter(|(_, p)| p.cave.mouth && !p.cave.flooded)
        .filter_map(|(k, p)| {
            let (x, y) = p.mouth_xy?;
            let (r, foot) = (p.width.min(voxel::SHAFT_MAX_M) / 2.0, (p.top_m + p.bot_m) / 2.0);
            let lands = caves.iter().flat_map(|c| &c.segs).any(|s| {
                let (vx, vy) = (s.b[0] - s.a[0], s.b[1] - s.a[1]);
                let t = (((x - s.a[0]) * vx + (y - s.a[1]) * vy) / (vx * vx + vy * vy).max(1e-9)).clamp(0.0, 1.0);
                (x - s.a[0] - vx * t).hypot(y - s.a[1] - vy * t) <= r + s.w / 2.0 && s.a[2] + (s.b[2] - s.a[2]) * t + s.h / 2.0 >= foot - 0.5
            });
            (!lands).then_some(k)
        })
        .collect();
    for &k in &shut {
        caves[k].cave.mouth = false;
    }
    shut.len()
}

#[cfg(test)]
#[path = "../../../tests/world/blind_mouths__tests.rs"]
mod blind_mouths_tests;
