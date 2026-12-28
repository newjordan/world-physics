//! Cave levels at the realm's scale: where limestone stands above its base level, in the zone of the water table,
//! `karst`'s conduit grows a passage; when base level falls (the rock rises, the river or the sea drops) the
//! passage is left dry and decorates; the passages that stand at the water table, one stand after another, are the
//! cave levels that record the base-level history, as Mammoth Cave's do.
//!
//! Sources (read; `source notes: karst-realm.md`, and `karst-palmer-dreybrodt.md`, `speleothems.md` for the laws):
//!  * the conduit, its rate law, breakthrough and the dry cave's speleothems: `karst.rs` (Dreybrodt, Gabrovsek &
//!    Romanov 2005; Palmer 1991 and 2002; Dreybrodt & Romanov 2008).
//!  * cave levels (Palmer 2002 p. 50-51, 55): passages of one level form at the water table while the river pauses; "the
//!    development of each passage level required at least 10^5 years" at Mammoth Cave (Granger et al. 2001), "present
//!    diameters of about 5-10 m in the major passages"; the levels "decrease in age downward". Granger et al. 2001 (abstract):
//!    3.5 Myr of water-table history, Pleistocene incision "~30 m/m.y."; Palmer 2018 (abstract): levels at ~168 m and
//!    ~153 m, a 15 m drop at ~1.3 Ma.
//!  * marble (the realm's recrystallised carbonate): Faulkner 2006, 2007: caves exist in Caledonide marble, but no
//!    bedding-plane inception, systems shorter than 3.5 km and every passage within 50 m of the surface.
//!
//! What the model is.
//!  * THE SHEET. One column of the realm is `column_km2` of ground. The conduit of a level is the book's plane-parallel
//!    fracture (`karst::Conduit`, Table 3.1's a0 = 0.02 cm, 141 segments) of length L (`Set::flow_m`: the book's 1 km), and
//!    width b = area / L, so the sheet is the column's own footprint and the water that falls on the column is the water
//!    that reaches it: Q_rec = runoff x area.
//!  * THE DRIVE. The head is the column's relief above its base level (the valley floor of its window, or the sea),
//!    the water the fracture passes is the head's laminar flow (`Drive::Head`) until it equals what the column's rain
//!    supplies, Q_rec: from then on the fracture is the drain of the column ("capture": Dreybrodt 2005 p. 21, scenario A,
//!    the water table drops to the conduit) and carries Q_rec. Breakthrough in the book's sense (Q reaching 1e3 Q0, the linear
//!    branch reaching the exit) needs concentrated recharge from a catchment far bigger than the column's own strip
//!    (Palmer's sinkhole mode) and is not reached by the rain on the sheet alone, so the realm takes CAPTURE as the
//!    event. The water enters with the Ca the soil already gave it (`c_in`: the soil weathering's own load per water
//!    over the epoch), so the rock the soil dissolved is not dissolved twice.
//!  * WIDENING after capture is `Conduit::step` at the fixed discharge Q_rec, with the surface law alone (`d: None`: the
//!    water that has been captured runs through passages a metre wide at Re > 2000, Table 2.1's turbulent rows, so the laminar
//!    diffusion cap of a thin sheet does not apply); the passage's widest aperture is capped (`Set::aperture_cap_cm`) and
//!    stops at the table (a passage whose roof is at the table no longer widens), the dissolved moles go on (the walls beyond
//!    are taken as lateral and breakdown). The moles a level dissolves are Q_rec x ceq x (u_in - u_exit) over the years it is the
//!    drain: the template is run once per climate (`Cache`) and read at any age.
//!  * STANDS. The realm's epoch is 20 Myr and its ground is made at the epoch's ends only, so the water table's path is a
//!    straight line between them. A fall of `dy` metres is read as a staircase of `n` stands of `D = T/n` years, one level
//!    at each (spacing `set.stand_m`, Mammoth's 15 m and the passages' 5-10 m): a level forms only if the stand lasts
//!    longer than capture takes (the dwell rule: a base level that falls faster than `stand_m / t_capture` leaves no water-table
//!    cave, only incipient fractures that are left dry); a level is the drain while it is the lowest wet captured level of the
//!    column; a falling table leaves it dry; a table that rises floods it again.
//!  * DRY LEVELS decorate (`karst::dry_rates`): calcite from the host's own rock, dissolved and laid again, moves
//!    from the water back to the rock.
//!
//! Judgments, each at its field in `Set`. Not modelled, and why: vadose dissolution below the soil (no flow law in the
//! sources for a free-surface film in a shaft); the competition of several flooded levels for the drain (the lowest wet
//! one takes Q_rec); the turbulent flow's own law after capture (the surface law is used, no Reynolds number tracked); deep phreatic loops (a base level falling faster than the dwell rule
//! leaves no cave here, where in nature a deeper parting breaks through); stands inside an epoch are the model's, not the
//! record's; the passage's width beyond the sheet; collapse; fill by sediment.

use super::karst::{self, Air, Conduit, Drip, Drive, Hydro, Kinetics, Water};
use super::speleo;
use super::weather::YEAR_S;
use libm::{floor, log10, log2, pow};
use std::collections::BTreeMap;
use std::sync::Arc;

/// The settings of the cave levels; every field is a sourced number or a `judgment:`.
#[derive(Clone, Debug)]
pub struct Set {
    /// Whether the realm runs the caves.
    // judgment: on.
    pub on: bool,
    /// The conduit's initial aperture, cm: Table 3.1's standard fracture (book p. 36), "0.01-0.1 cm" in Palmer.
    pub a0_cm: f64,
    /// The length of the flow path of a conduit, m: the book's standard fracture (Table 3.1, 1e5 cm) and Palmer's example
    /// (2002 p. 47, "a fissure 1 kilometre long"). The breakthrough time goes as L^(2n/(n-1)) (Eq. 3.35; the capture here, with
    /// the column's own water as its end, measured 2.8 in the tests), so this is the number the caves' pace rests on: 5 km is
    /// about 100 times slower and no cave inside an epoch.
    // judgment: 1000 m.
    pub flow_m: f64,
    /// The spacing of the water table's stands, m, and the most stands an epoch's fall is cut into.
    // judgment: 10 m, between the passages' 5-10 m (Palmer 2002 p. 55) and the 15 m between the Mammoth levels (Palmer 2018);
    // at most 12 stands (the level record of an epoch; a fall beyond 120 m has wider treads).
    pub stand_m: f64,
    pub max_levels: usize,
    /// The depth of a level's floor under the table of its stand, m: the passage is flooded and widens until its roof meets
    /// the table (`Hydro::WaterTable`: no widening in `karst.rs`), so it is also the passage's largest height.
    // judgment: 5 m, the low end of Palmer 2002's "5-10 m in the major passages".
    pub phreatic_m: f64,
    /// The water table's height over the base level, m, at most half the relief.
    // judgment: 5 m, the island chain's (`island::Settings::water_table_above_sea_m`); Palmer 2018: passages at the water table
    // have "very low gradients".
    pub table_m: f64,
    /// The widest aperture a passage is allowed, cm.
    // judgment: 10 m, the top of "5-10 m" (Palmer 2002 p. 55).
    pub aperture_cap_cm: f64,
    /// A host must be at least this thick, m, to hold a level.
    // judgment: 2 m (a passage and a roof).
    pub host_min_m: f64,
    /// A host in which the calcite is less than this share of its carbonate (dolostone) is not karstified.
    // judgment: 0.5.
    pub calcite_share_min: f64,
    /// The drip: its saturation on arrival (Palmer 2002 p. 48-49: 0.75-0.95 by the time the water reaches a cave) and the drip
    /// sites per metre of passage; the drop (0.1 cm3) and the interval (30 s) are Dreybrodt & Romanov 2008's example (p. 178).
    // judgment: 0.85 and 0.1 a metre, the island chain's (`island::Settings`).
    pub drip_saturation: f64,
    pub drip_sites_per_m: f64,
    /// The pCO2 of the air the drip water left, atm: `None`, the soil's own (the realm's: the air's plus
    /// `Settings::soil_excess_atm`). A speleothem needs a drip supersaturated against the cave air, which has the free air's CO2,
    /// so a soil as lean in CO2 as the air (a world before life) gives bare dry caves; `Some(0.01)` is a living soil's
    /// (Palmer 2002 p. 48: 0.01-0.05 atm; Maher's 0.01, soil-co2.md), for the decoration only.
    // judgment: None.
    pub drip_p_soil_atm: Option<f64>,
    /// Marble (a carbonate bed burial recrystallised): on; flow path and depth under the surface, m (Faulkner 2006, 2007).
    // judgment: on (Faulkner: caves in marble exist); 3500 m and 50 m are Faulkner's.
    pub marble: bool,
    pub marble_flow_m: f64,
    pub marble_depth_m: f64,
    /// Groundwater frozen at or below this annual mean, K: no karst.
    // judgment: the freezing point of water, 273.15 K (`weather.rs`'s, the zones' warm share).
    pub freeze_k: f64,
    /// The longest a fracture is run to capture, years, before it is called not to capture.
    // judgment: 5e8.
    pub t_max_years: f64,
}

impl Default for Set {
    fn default() -> Set {
        Set {
            on: true,
            a0_cm: 0.02,
            flow_m: 1000.0,
            stand_m: 10.0,
            max_levels: 12,
            phreatic_m: 5.0,
            table_m: 5.0,
            aperture_cap_cm: 1000.0,
            host_min_m: 2.0,
            calcite_share_min: 0.5,
            drip_saturation: 0.85,
            drip_sites_per_m: 0.1,
            drip_p_soil_atm: None,
            marble: true,
            marble_flow_m: 3500.0,
            marble_depth_m: 50.0,
            freeze_k: 273.15,
            t_max_years: 5.0e8,
        }
    }
}

/// A passage: one cave level of a column.
#[derive(Clone, Debug, PartialEq)]
pub struct Level {
    /// The host bed: the epoch it was laid and its number among the carbonate beds of that epoch.
    pub host: (usize, u8),
    /// The floor's height over the host's bottom, m (the rock's frame: the stripping above does not move it), and its
    /// elevation over the sea at the last update, m.
    pub y_floor_m: f64,
    pub z_floor_m: f64,
    /// The epoch it captured in, and the year of the history (from its start) its stand began at: the table reached it then
    /// (the present window's clock reads the passage's age from this).
    pub born: usize,
    pub born_yr: f64,
    /// The widest aperture, cm.
    pub aperture_cm: f64,
    /// Years it has been the column's drain, and years it has stood dry.
    pub active_years: f64,
    pub dry_years: f64,
    /// Years since the history began at which the table last left it, and at which it first did (the age of drying is the
    /// history's length less this).
    pub dry_since_yr: Option<f64>,
    pub first_dry_yr: Option<f64>,
    /// Its state at the end of the last epoch.
    pub state: Hydro,
    /// Calcite it dissolved from its host and the speleothem it laid in it, whole moles (cumulative); the fractions carried.
    pub dissolved_mol: i128,
    pub deposited_mol: i128,
    carry_diss: f64,
    carry_dep: f64,
    /// Times the table has come back over it after it stood dry.
    pub reflooded: u32,
}

/// What a template is run for: the climate and the column's own numbers, quantised so that a column in the same
/// conditions reads the same run.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Key {
    /// Temperature, tenths of a K.
    pub t_dk: i32,
    /// log10 of the soil's pCO2 in atm, hundredths.
    pub p_log: i32,
    /// Runoff, mm/yr.
    pub runoff_mm: i32,
    /// Head (the relief over base level): eight steps an octave, 2^(head_log / 8) m.
    pub head_log: i32,
    /// Flow path, m, and the column's area, m2.
    pub flow_m: i32,
    pub area_m2: i64,
    /// The Ca the soil water brings in, percent of the water's saturation.
    pub cin_pct: i32,
}

/// One conduit's life: the run to capture and the widening after it.
#[derive(Clone, Debug)]
pub struct Template {
    pub ceq: f64,
    pub c_in: f64,
    /// What the column's rain gives the sheet, cm3/s.
    pub q_rec: f64,
    /// Years from the sheet's first flooding to its capture of the column's water, the widest aperture then, cm, and the
    /// calcite dissolved by then, mol.
    pub t_cap_yr: f64,
    pub a_cap_cm: f64,
    pub m_pre_mol: f64,
    /// (years since capture, widest aperture cm, calcite dissolved since capture mol), geometric in time.
    grid: Vec<(f64, f64, f64)>,
    /// u = 1 - c / ceq at the sheet's exit once it has captured.
    pub u_exit: f64,
}

impl Template {
    /// The widest aperture (cm) and the calcite dissolved (mol) `t` years after capture; linear between the grid's
    /// points, the last rate beyond it.
    pub fn post(&self, t: f64) -> (f64, f64) {
        let g = &self.grid;
        if t <= 0.0 {
            return (g[0].1, 0.0);
        }
        let k = g.partition_point(|p| p.0 <= t);
        if k >= g.len() {
            let (a, b) = (g[g.len() - 2], g[g.len() - 1]);
            let rate = (b.2 - a.2) / (b.0 - a.0);
            return (b.1, b.2 + rate * (t - b.0));
        }
        let (a, b) = (g[k - 1], g[k]);
        let f = (t - a.0) / (b.0 - a.0);
        (a.1 + f * (b.1 - a.1), a.2 + f * (b.2 - a.2))
    }
}

/// The templates run so far.
#[derive(Default)]
pub struct Cache {
    map: BTreeMap<Key, Option<Arc<Template>>>,
    /// Templates built and the seconds they took.
    pub built: usize,
    pub secs: f64,
}

impl Cache {
    pub fn new() -> Cache {
        Cache::default()
    }

    /// The template of a climate and a column (`None`: no flow, or no capture inside `Set::t_max_years`).
    pub fn get(&mut self, set: &Set, key: &Key) -> Option<Arc<Template>> {
        if let Some(t) = self.map.get(key) {
            return t.clone();
        }
        let t0 = std::time::Instant::now();
        let t = build(set, key).map(Arc::new);
        self.secs += t0.elapsed().as_secs_f64();
        self.built += 1;
        self.map.insert(key.clone(), t.clone());
        t
    }

    pub fn len(&self) -> usize {
        self.map.len()
    }

    pub fn is_empty(&self) -> bool {
        self.map.is_empty()
    }
}

/// The smallest head a column drives a conduit with, m: the relief over base level of the flattest karst plain.
// judgment: half a metre (the head's bins are logarithmic).
pub const MIN_HEAD_M: f64 = 0.5;

/// The key of a conduit: quantised. judgment (cache bins, so that the columns of an epoch share the runs): 0.1 K, 1 % of a
/// decade of pCO2, 1 mm/yr, the head in eighths of an octave, the c_in in 5 % of saturation.
pub fn key_of(t_k: f64, p_soil_atm: f64, runoff_m_yr: f64, head_m: f64, flow_m: f64, area_m2: f64, c_in_frac: f64) -> Key {
    Key {
        t_dk: (t_k * 10.0).round() as i32,
        p_log: (log10(p_soil_atm) * 100.0).round() as i32,
        runoff_mm: (runoff_m_yr * 1000.0).round().max(1.0) as i32,
        head_log: (8.0 * log2(head_m.max(MIN_HEAD_M))).round() as i32,
        flow_m: flow_m.round() as i32,
        area_m2: area_m2.round() as i64,
        cin_pct: ((c_in_frac * 20.0).round() * 5.0).clamp(0.0, 95.0) as i32,
    }
}

/// Run a sheet to capture and beyond (see the module doc).
fn build(set: &Set, key: &Key) -> Option<Template> {
    let t_k = f64::from(key.t_dk) / 10.0;
    let p_soil = pow(10.0, f64::from(key.p_log) / 100.0);
    let head_cm = pow(2.0, f64::from(key.head_log) / 8.0) * 100.0;
    let flow_cm = f64::from(key.flow_m) * 100.0;
    let area = key.area_m2 as f64;
    let ceq = karst::ceq_closed(t_k, p_soil).ceq;
    let c_in = f64::from(key.cin_pct) / 100.0 * ceq;
    let b_cm = area * 1.0e4 / flow_cm;
    let q_rec = f64::from(key.runoff_mm) * 1.0e-3 * area * 1.0e6 / YEAR_S;
    if !(ceq > 0.0 && head_cm > 0.0 && q_rec > 0.0 && b_cm > 0.0) {
        return None;
    }
    let kin = Kinetics::dreybrodt();
    let w = Water { ceq, c_in };
    // (the grid: 141 segments growing by 5 % from the entrance, the one `karst`'s tests hold to the book's results)
    let mut c = Conduit::new(flow_cm, set.a0_cm, b_cm, 141, 1.05);
    // after capture the column's water runs through the passages, which are turbulent (Re > 2000 in a passage a metre
    // wide at Q_rec; Table 2.1's turbulent rows: F = min(F_D, F_S) with F_D = D (ceq - c) / eps and eps = a / Sh, so the
    // surface law F_S rules and the laminar diffusion cap of a wide sheet does not apply): `d: None`
    let kin_post = Kinetics { d: None, ..kin };
    let amax = |c: &Conduit| c.a_cm.iter().cloned().fold(0.0, f64::max);
    // to capture: the head's laminar flow grows with the cube of the aperture until it is what the column's rain supplies
    // judgment (numerical, the step control): start at 10 yr, halve when a segment widens by more than 3 % of the widest
    // aperture in a step, grow by half when under 1 %, never over 2 Myr
    let (mut t, mut dt) = (0.0f64, 10.0f64);
    while c.flow(Drive::Head(head_cm)) < q_rec {
        if t > set.t_max_years {
            return None;
        }
        let st = c.step(&kin, &w, Drive::Head(head_cm), dt);
        t += dt;
        let a = amax(&c);
        if st.max_widen_cm > 0.03 * a {
            dt = (dt * 0.5).max(0.01);
        } else if st.max_widen_cm < 0.01 * a {
            dt = (dt * 1.5).min(2.0e6);
        }
    }
    let (t_cap, a_cap, m_pre) = (t, amax(&c), c.dissolved_mol);
    // after it: the column's whole water through the sheet, at geometric steps
    let m0 = c.dissolved_mol;
    let mut grid = vec![(0.0, a_cap, 0.0)];
    // judgment (numerical): steps of 100 yr growing by 30 % to 3e8 yr (57 steps)
    let (mut tt, mut d) = (0.0f64, 100.0f64);
    let mut u_exit = 1.0;
    while tt < 3.0e8 {
        let st = c.step(&kin_post, &w, Drive::Discharge(q_rec), d);
        tt += d;
        u_exit = st.u_exit;
        grid.push((tt, amax(&c), c.dissolved_mol - m0));
        d *= 1.3;
    }
    Some(Template { ceq, c_in, q_rec, t_cap_yr: t_cap, a_cap_cm: a_cap, m_pre_mol: m_pre, grid, u_exit })
}

/// The climate of an epoch, as the caves read it.
#[derive(Clone, Copy, Debug)]
pub struct Climate {
    /// Mean annual temperature of the ground, K.
    pub t_k: f64,
    /// Soil air's CO2 and the free air's, atm.
    pub p_soil_atm: f64,
    pub p_air_atm: f64,
    pub runoff_m_yr: f64,
    /// Ca of the water closed to the soil's CO2 at saturation, mol/cm3 (`karst::ceq_closed`).
    pub ceq: f64,
    /// Calcite one drip site lays in a dry year, mol, and the growth of a stalagmite, cm (`karst::dry_rates`, with the
    /// drip saturation on arrival).
    pub dep_mol_yr_site: f64,
    pub stalagmite_cm_yr: f64,
}

impl Climate {
    pub fn new(set: &Set, t_k: f64, p_soil_atm: f64, p_air_atm: f64, runoff_m_yr: f64) -> Climate {
        let ceq = karst::ceq_closed(t_k, p_soil_atm).ceq;
        let drip = Drip { ca: karst::drip_ca(t_k, set.drip_p_soil_atm.unwrap_or(p_soil_atm), false, set.drip_saturation), v_drop_cm3: 0.1, interval_s: 30.0, film_cm: karst::FILM_CM, sites: 1.0 };
        let (w, mol) = karst::dry_rates(&drip, &Air { t_k, p_co2_atm: p_air_atm });
        Climate { t_k, p_soil_atm, p_air_atm, runoff_m_yr, ceq, dep_mol_yr_site: mol, stalagmite_cm_yr: w }
    }

    /// The cave this climate drips into, for `speleo::grow` (the speleothems' kinds, minerals and compositions): the soil air the drip
    /// left (`Set::drip_p_soil_atm`, else the climate's), the cave's air, and the water through the column over `area_m2` with `sites`
    /// drip sites. The recharge is the climate's runoff (`runoff_m_yr`) until the ground-water module supplies a recharge: THAT is
    /// where it plugs in (`speleo::Cave::recharge_m_yr`). The calcite the realm books for a dry level (`dep_mol_yr_site`) is not changed
    /// by this: `speleo::grow` runs its own exact book over the column's layers.
    pub fn speleo_cave(&self, set: &Set, area_m2: f64, sites: f64) -> speleo::Cave {
        speleo::Cave::new(self.t_k, set.drip_p_soil_atm.unwrap_or(self.p_soil_atm), self.p_air_atm, self.runoff_m_yr, area_m2, sites)
    }
}

impl Level {
    /// The room a dry passage gives its speleothems (`speleo::Cave::height_cm` is the passage's widest aperture) and the years it has
    /// stood dry (what to hand `speleo::grow`).
    pub fn speleo_room(&self) -> (f64, f64) {
        (self.aperture_cm, self.dry_years)
    }
}

/// What a column is: its relief over base level (the head), its area, the Ca its soil water carries in (a share of the
/// saturation), whether it is land and warm enough.
#[derive(Clone, Copy, Debug)]
pub struct Site {
    pub head_m: f64,
    pub area_m2: f64,
    pub c_in_frac: f64,
    /// The water that reaches the water table through the column's rock, m/yr (the ground water's recharge: the rain that soaked in, what the sheet's
    /// conduit and the drip are fed by); `None`: the climate's runoff (`Climate::runoff_m_yr`), the realm before the ground water.
    pub recharge_m_yr: Option<f64>,
}

/// One host bed in one epoch, in the rock's frame.
#[derive(Clone, Copy, Debug)]
pub struct HostEp {
    pub id: (usize, u8),
    /// The elevation of its bottom at the end, m (to order floors across hosts), and of the column's surface.
    pub z_bot1_m: f64,
    pub surf1_m: f64,
    /// The water table's height over the host's bottom at the epoch's start and end, m.
    pub y0_m: f64,
    pub y1_m: f64,
    /// The host's thickness at the end, m.
    pub th1_m: f64,
    /// The flow path of its conduits, m; `Some(d)`: no passage deeper than `d` under the surface (marble).
    pub flow_m: f64,
    pub depth_cap_m: Option<f64>,
    /// The calcite it holds, whole moles: what its levels may dissolve and lay again.
    pub avail_mol: i64,
}

/// An epoch of the host's water: its length, when it began (years from the history's start).
#[derive(Clone, Copy, Debug)]
pub struct Epoch {
    pub years: f64,
    pub t0_yr: f64,
    pub index: usize,
}

/// What the epoch did to one host, whole moles, and the column's counts.
#[derive(Clone, Debug, Default)]
pub struct Outcome {
    /// Per host, in the order given: calcite dissolved by the conduits and speleothem laid.
    pub dissolved: Vec<i64>,
    pub deposited: Vec<i64>,
    pub new_levels: u32,
    /// Stands too short for a capture (an incipient fracture, left dry).
    pub failed_stands: u32,
    pub destroyed: u32,
    /// Years the column had a drain.
    pub drain_years: f64,
}

struct Piece {
    level: usize,
    a: f64,
    b: f64,
}

/// A level formed in this epoch: when it captures, when its stand ends, its host and the table at its stand.
struct Fresh {
    level: Level,
    cap_at: f64,
    ends: f64,
    table: f64,
}

/// The interval of [0, T] over which the straight water table `y0` -> `y1` is above `fl`.
fn wet_interval(y0: f64, y1: f64, fl: f64, t: f64) -> Option<(f64, f64)> {
    match (y0 > fl, y1 > fl) {
        (true, true) => Some((0.0, t)),
        (true, false) => Some((0.0, t * (y0 - fl) / (y0 - y1))),
        (false, true) => Some((t * (fl - y0) / (y1 - y0), t)),
        (false, false) => None,
    }
}

/// Where the water table stands against a passage whose floor is at `fl` and roof `fl + a_cm`.
pub fn hydro_of(y: f64, fl: f64, a_cm: f64) -> Hydro {
    if y >= fl + a_cm / 100.0 {
        Hydro::Flooded
    } else if y <= fl {
        Hydro::Dry
    } else {
        Hydro::WaterTable
    }
}

/// One epoch of a column's caves. `hosts` are its carbonate beds in the order given, `levels` the passages it has so
/// far (changed in place: new ones, the aperture, the state, the moles), `site` the column's head, area and the Ca of
/// its soil water. The calcite each host gives and takes is returned in whole moles, never more than its `avail_mol`.
pub fn advance(set: &Set, cache: &mut Cache, cl: &Climate, site: &Site, hosts: &[HostEp], levels: &mut Vec<Level>, ep: &Epoch) -> Outcome {
    let t = ep.years;
    let mut out = Outcome { dissolved: vec![0; hosts.len()], deposited: vec![0; hosts.len()], ..Outcome::default() };
    let host_of = |id: (usize, u8)| hosts.iter().position(|h| h.id == id);
    // the passages whose host is gone, or whose roof the stripping has reached, are gone
    levels.retain(|l| match host_of(l.host) {
        None => {
            out.destroyed += 1;
            false
        }
        Some(i) => {
            let keep = l.y_floor_m + l.aperture_cm / 100.0 <= hosts[i].th1_m + 1.0e-9;
            if !keep {
                out.destroyed += 1;
            }
            keep
        }
    });
    let frozen = cl.t_k <= set.freeze_k;
    // templates, one per host's flow path
    let tpls: Vec<Option<Arc<Template>>> = hosts
        .iter()
        .map(|h| {
            // (a head under `MIN_HEAD_M` is a column with no relief to drive a conduit)
            if frozen || !(site.head_m >= MIN_HEAD_M) || !(h.th1_m >= set.host_min_m) {
                None
            } else {
                let key = key_of(cl.t_k, cl.p_soil_atm, site.recharge_m_yr.unwrap_or(cl.runoff_m_yr), site.head_m, h.flow_m, site.area_m2, site.c_in_frac);
                cache.get(set, &key)
            }
        })
        .collect();
    let zf = |hi: usize, y: f64| hosts[hi].z_bot1_m + y;
    // --- the pieces of time each passage is wet and captured, existing and new ---
    let mut pieces: Vec<Piece> = Vec::new();
    // per level (existing first): the years it is wet in the epoch (dry the rest), the moment the table last left it, and
    // the table's height over it at the end
    let n_old = levels.len();
    let mut wet_len = vec![0.0f64; n_old];
    let mut left_at: Vec<Option<f64>> = vec![None; n_old];
    let mut y_end: Vec<f64> = vec![0.0; n_old];
    for (j, l) in levels.iter().enumerate() {
        let hi = host_of(l.host).expect("kept levels have hosts");
        let h = &hosts[hi];
        y_end[j] = h.y1_m;
        if let Some((a, b)) = wet_interval(h.y0_m, h.y1_m, l.y_floor_m, t) {
            wet_len[j] = b - a;
            if b < t {
                left_at[j] = Some(b);
            }
            if tpls[hi].is_some() && b > a {
                pieces.push(Piece { level: j, a, b });
            }
        }
    }
    // the new stands
    let mut fresh: Vec<Fresh> = Vec::new();
    for (hi, h) in hosts.iter().enumerate() {
        let Some(tp) = &tpls[hi] else { continue };
        let dy = h.y0_m - h.y1_m;
        // judgment: a table that rises by more than half a stand leaves no new level (it floods the old ones)
        if dy < -set.stand_m * 0.5 {
            continue;
        }
        let fall = dy.max(0.0);
        // the dwell rule: a table that falls a stand's height in less than a capture takes leaves no cave at that tread
        if fall > 0.0 && set.stand_m * t / fall <= tp.t_cap_yr {
            out.failed_stands += ((fall / set.stand_m).round() as u32).max(1);
            continue;
        }
        let n = ((fall / set.stand_m).round() as usize).clamp(1, set.max_levels);
        let d = t / n as f64;
        for k in 0..n {
            let (ta, tb) = (k as f64 * d, (k + 1) as f64 * d);
            let ys = h.y0_m - (k as f64 + 0.5) * fall / n as f64;
            // judgment: a level needs half a metre of host under its table, and a table no higher than a passage over the host's top
            if ys < 0.5 || ys > h.th1_m + set.phreatic_m {
                continue;
            }
            let dd = set.phreatic_m.min(ys);
            let floor_y = ys - dd;
            if floor_y + 0.5 > h.th1_m {
                continue;
            }
            if let Some(cap) = h.depth_cap_m {
                if h.surf1_m - zf(hi, floor_y) > cap {
                    continue;
                }
            }
            // an existing level of the host within half a tread (a stand at least) of this one is this stand's own, continued (judgment)
            let tread = fall / n as f64;
            let near = levels.iter().any(|l| l.host == h.id && (l.y_floor_m - floor_y).abs() < 0.5 * tread.max(set.stand_m));
            let near_new = fresh.iter().any(|f| f.level.host == h.id && (f.level.y_floor_m - floor_y).abs() < 0.5 * tread.max(set.stand_m));
            if near || near_new {
                continue;
            }
            if d <= tp.t_cap_yr {
                out.failed_stands += 1;
                continue;
            }
            let lv = Level {
                host: h.id,
                y_floor_m: floor_y,
                z_floor_m: zf(hi, floor_y),
                born: ep.index,
                born_yr: ep.t0_yr + ta,
                aperture_cm: tp.a_cap_cm,
                active_years: 0.0,
                dry_years: 0.0,
                dry_since_yr: None,
                first_dry_yr: None,
                state: Hydro::Flooded,
                dissolved_mol: 0,
                deposited_mol: 0,
                carry_diss: 0.0,
                carry_dep: 0.0,
                reflooded: 0,
            };
            fresh.push(Fresh { level: lv, cap_at: ta + tp.t_cap_yr, ends: tb.min(t), table: ys });
            out.new_levels += 1;
        }
    }
    for (k, f) in fresh.iter().enumerate() {
        pieces.push(Piece { level: n_old + k, a: f.cap_at, b: f.ends });
    }
    for f in &fresh {
        levels.push(f.level.clone());
    }
    let n_all = levels.len();
    let mut host_ix: Vec<usize> = Vec::with_capacity(n_all);
    for l in levels.iter() {
        host_ix.push(host_of(l.host).expect("every level has a host"));
    }
    // --- who drains when: the lowest wet captured level of the column ---
    let mut cuts: Vec<f64> = vec![0.0, t];
    for p in &pieces {
        cuts.push(p.a.clamp(0.0, t));
        cuts.push(p.b.clamp(0.0, t));
    }
    cuts.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    cuts.dedup();
    let mut active = vec![0.0f64; n_all];
    for w in cuts.windows(2) {
        let (a, b) = (w[0], w[1]);
        if !(b > a) {
            continue;
        }
        let mid = 0.5 * (a + b);
        let drain = pieces
            .iter()
            .filter(|p| p.a <= mid && mid <= p.b)
            .min_by(|p, q| {
                let (zp, zq) = (zf(host_ix[p.level], levels[p.level].y_floor_m), zf(host_ix[q.level], levels[q.level].y_floor_m));
                zp.partial_cmp(&zq).unwrap_or(std::cmp::Ordering::Equal)
            });
        if let Some(p) = drain {
            active[p.level] += b - a;
            out.drain_years += b - a;
        }
    }
    // --- moles: the drain's dissolution, the dry passages' decoration ---
    let sites = |hi: usize| set.drip_sites_per_m * hosts[hi].flow_m;
    let mut inc_diss = vec![0.0f64; n_all];
    let mut inc_dep = vec![0.0f64; n_all];
    for j in 0..n_all {
        let hi = host_ix[j];
        let Some(tp) = &tpls[hi] else { continue };
        let is_new = j >= n_old;
        let a0 = levels[j].active_years;
        if is_new {
            inc_diss[j] += tp.m_pre_mol;
        }
        if active[j] > 0.0 {
            let (_, m1) = tp.post(a0 + active[j]);
            let (_, m0) = tp.post(a0);
            inc_diss[j] += m1 - m0;
        }
        // dry years of the epoch: the rest of it, outside the wet interval (a new level: after its stand)
        let dry = if is_new {
            (t - fresh[j - n_old].ends).max(0.0)
        } else {
            (t - wet_len[j]).max(0.0)
        };
        levels[j].dry_years += dry;
        if dry > 0.0 && levels[j].aperture_cm >= 1.0 {
            inc_dep[j] += cl.dep_mol_yr_site * sites(hi) * dry;
        }
    }
    // the host's calcite caps what its passages dissolve and lay again
    let mut scale = vec![1.0f64; hosts.len()];
    for hi in 0..hosts.len() {
        let want: f64 = (0..n_all).filter(|&j| host_ix[j] == hi).map(|j| inc_diss[j] + inc_dep[j].max(0.0)).sum();
        if want > hosts[hi].avail_mol as f64 {
            scale[hi] = if want > 0.0 { hosts[hi].avail_mol as f64 / want } else { 0.0 };
        }
    }
    for j in 0..n_all {
        let hi = host_ix[j];
        let s = scale[hi];
        let l = &mut levels[j];
        // an undersaturated drip takes back only what was laid
        let dep = if inc_dep[j] < 0.0 { inc_dep[j].max(-((l.deposited_mol) as f64 + l.carry_dep)) } else { inc_dep[j] * s };
        l.carry_diss += inc_diss[j] * s;
        l.carry_dep += dep;
        let nd = floor(l.carry_diss).max(0.0);
        l.carry_diss -= nd;
        let np = if l.carry_dep >= 0.0 { floor(l.carry_dep) } else { -floor(-l.carry_dep) };
        l.carry_dep -= np;
        l.dissolved_mol += nd as i128;
        l.deposited_mol += np as i128;
        out.dissolved[hi] += nd as i64;
        out.deposited[hi] += np as i64;
        // the aperture and the clocks: the passage widens while the table stands over its roof (`karst::Cave::step`: a passage at
        // the table no longer widens), so no higher than the table reaches over its floor at the end of the epoch
        if let Some(tp) = &tpls[hi] {
            let (a, _) = tp.post(l.active_years + active[j]);
            let table = if j < n_old { y_end[j] } else { fresh[j - n_old].table };
            let room = ((table - l.y_floor_m) * 100.0).max(0.0);
            l.aperture_cm = l.aperture_cm.max(a.min(set.aperture_cap_cm).min(room));
        }
        l.active_years += active[j];
    }
    // --- the states at the end, the age of drying ---
    for j in 0..n_all {
        let hi = host_ix[j];
        let l = &mut levels[j];
        let (y_now, left) = if j < n_old {
            (y_end[j], left_at[j])
        } else {
            let f = &fresh[j - n_old];
            // a new level's stand ends at `ends`; the last stand runs to the epoch's end with the table at its tread
            if f.ends < t - 1.0e-9 {
                (hosts[hi].y1_m, Some(f.ends))
            } else {
                (f.table, None)
            }
        };
        let was = l.state;
        let hy = hydro_of(y_now, l.y_floor_m, l.aperture_cm);
        if let Some(at) = left {
            let when = ep.t0_yr + at;
            l.dry_since_yr = Some(when);
            if l.first_dry_yr.is_none() {
                l.first_dry_yr = Some(when);
            }
        } else if j < n_old && hy != Hydro::Dry && was == Hydro::Dry {
            l.reflooded += 1;
            l.dry_since_yr = None;
        } else if hy == Hydro::Dry && j < n_old && l.dry_since_yr.is_none() && was != Hydro::Dry {
            // the table was already below it at the start and stayed
            l.dry_since_yr = Some(ep.t0_yr);
            l.first_dry_yr.get_or_insert(ep.t0_yr);
        }
        l.state = hy;
        l.z_floor_m = zf(hi, l.y_floor_m);
    }
    out
}

/// The denudation a sheet's capture makes of its rock, m/Myr: Q_rec x ceq x (u_in - u_exit) a year over the column's
/// area at the calcite's molar volume. The mass balance of the water leaving the sheet, to print against the mm/ka of
/// the field.
pub fn denudation_m_myr(tp: &Template, area_m2: f64) -> f64 {
    let u_in = if tp.ceq > 0.0 { 1.0 - tp.c_in / tp.ceq } else { 0.0 };
    // mol/s through the sheet's whole water, cm3/s x mol/cm3
    let mol_s = tp.q_rec * tp.ceq * (u_in - tp.u_exit).max(0.0);
    mol_s * YEAR_S * karst::V_CALCITE * 1.0e-6 / area_m2 * 1.0e6
}

/// The spring's saturation: c_out over ceq.
pub fn exit_saturation(tp: &Template) -> f64 {
    1.0 - tp.u_exit
}

#[cfg(test)]
#[path = "../../../tests/world/chem/caves__tests.rs"]
mod tests;
