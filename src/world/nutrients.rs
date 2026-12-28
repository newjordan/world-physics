//! Phosphorus and fixed nitrogen, laid over a built `Makeup`: opt-in (`Makeup::with_nutrients`). Without the call the
//! makeup is the bake's alone, and the bake and its format are untouched either way. No life.
//!
//! Why a layer over the makeup: the realm's melting leaves P2O5 out (`chem::primary`, `chem::crust`), so no bed holds
//! phosphorus and no bake can. This puts it back from the seed's own mantle, composition by composition.
//!
//! PHOSPHORUS
//! - solved: the mantle's P (`mantle::silicate_oxides` of the seed's body); the melt's by batch partitioning; the cap a
//!   silicic melt can hold (apatite saturation at the bed's own silica); the sea's and rivers' ceiling (apatite and
//!   vivianite solubility with the world's own Ca, Fe, pH).
//! - prescribed: what sediments, soils and rivers keep (the judgments at each constant). P is not routed from a source
//!   rock to the sediment it became, so the realm's whole P budget is not closed: each composition's own balance is.
//!
//! FIXED NITROGEN
//! - solved: the air's CO2 (from the sea's carbon and pH) and water vapour (from the surface temperature), the
//!   lightning flux from them, rain and river concentrations
//!   (flux over runoff), the sea's steady state against its sinks.
//! - prescribed: the lightning's energy, the NO yield below the measured CO2 range, the sinks' constants.
//! - not here: accumulation in deserts, ammonium on clays, photochemical or impact fixation.
//!
//! BALANCE: apatite is hydroxylapatite, Ca5(PO4)3(OH). Its CaO comes out of the composition's own Ca minerals
//! (diopside leaves MgSiO3 + SiO2, wollastonite SiO2, anorthite Al2SiO5 + SiO2, and calcite, last, lets its CO2 go) or glass; only
//! P2O5 and its water are new mass, and minerals and elements are renormalised together. Where no Ca is to be had, the
//! P is carried as trace (held on iron and aluminium oxides: Walker & Syers' occluded P).

use std::collections::HashMap;

use super::chem::mantle;
use super::chem::oxide::Ox;
use super::chem::phase::{self, Phase};
use super::chem::realm::Kind;
use super::chem::sea;
use super::cosmos::{Cosmos, Disc};
use super::geology::ROCKS;
use super::makeup::{Comp, CompKey, Makeup, Mineral, Pores, REGOLITH_BED};
use super::matter::{El, N_EL};
use super::voxel::{self, FRESH, LOWER_MANTLE, MANTLE, REGOLITH, SAND, SEA, TRANSITION};

// ───────────── phosphorus: rock ─────────────

/// Bulk mantle/melt partition coefficient of P. Brunet & Chazot 2001 (Chem. Geol. 176:51): olivine 0.1, clinopyroxene
/// 0.05, orthopyroxene lower still. judgment: 0.07 for the bulk peridotite (olivine-rich).
pub const D_P: f64 = 0.07;
/// judgment: the melt fraction the crust's magmas left the mantle at (ridge basalts, about a tenth).
pub const MELT_F: f64 = 0.10;
/// judgment: the share of its parent liquid a cumulate traps between its crystals.
pub const TRAPPED: f64 = 0.10;
/// P2O5 in hydroxylapatite by weight (its formula).
pub const P2O5_APATITE: f64 = 0.4239;
/// judgment: P2O5 of a carbonate rock laid from a sea with no life, weight fraction.
pub const CARBONATE_P2O5: f64 = 2.0e-4;
/// judgment: the share of the parent's P a soil keeps through weathering; the rest goes to the water.
pub const SOIL_KEEPS: f64 = 0.8;
/// P of P2O5 by weight.
const P_OF_P2O5: f64 = 2.0 * 30.974 / 141.944;

/// Batch melting: the liquid's concentration over the source's.
pub fn melt_enrichment(d: f64, f: f64) -> f64 {
    1.0 / (d + f * (1.0 - d))
}

/// The most P2O5 (weight fraction) a melt of `sio2` (weight fraction) holds at `t_k` before apatite crystallises.
/// Harrison & Watson 1984 (Geochim. Cosmochim. Acta 48:1467): ln D = (8400 + (SiO2 - 0.5) 26400) / T - (3.1 + 12.4
/// (SiO2 - 0.5)), D = P2O5 in apatite over P2O5 in melt; fit for 45-75 % SiO2 (coefficients as quoted by later works).
pub fn apatite_saturation(sio2: f64, t_k: f64) -> f64 {
    let s = sio2.clamp(0.45, 0.75) - 0.5;
    P2O5_APATITE / ((8400.0 + s * 26400.0) / t_k - (3.1 + 12.4 * s)).exp()
}

/// judgment: the temperature a melt of this silica crystallises at: 1473 K for basalt (50 %), 1073 K for granite (72 %).
fn melt_t_k(sio2: f64) -> f64 {
    (1473.0 - (sio2 - 0.50) * 400.0 / 0.22).clamp(1023.0, 1573.0)
}

// ───────────── nitrogen ─────────────

/// NO made per joule of discharge at a CO2 mixing ratio of 0.025 and 0.65 in N2-CO2 air with no O2 (Navarro-Gonzalez,
/// McKay & Mvondo 2001, Nature 412:61, and the group's abstract giving these two figures; read as quoted).
pub const NO_PER_J_LO: (f64, f64) = (0.025, 1.1e14);
pub const NO_PER_J_HI: (f64, f64) = (0.65, 1.3e16);
/// Flashes per second over the Earth (Christian et al. 2003, J. Geophys. Res. 108:4005: 44 +/- 5).
pub const FLASHES_S: f64 = 44.0;
/// judgment: joules per flash (order of magnitude), and that this world flashes as the Earth does, evenly.
pub const FLASH_J: f64 = 1.0e9;
const EARTH_M2: f64 = 5.1e14;
const AVOGADRO: f64 = 6.022e23;
const YEAR_S: f64 = 3.156e7;
/// Sinks of nitrate in the sea (Ranjan et al. 2019, Geochem. Geophys. Geosyst., arXiv 1902.07740, Table 1 and text):
/// UV photolysis at half the surface rate (1.1-4.6e-8 /s) to 5 m x 2/3; destruction in hydrothermal vents
/// (8e-17 to 1e-14 /s); reduction by Fe2+ (0 to 9e-4 /M/s). judgment: the geometric middle of the first two, and none
/// for iron (its lower bound; the upper is reported beside it).
const K_UV: f64 = 2.25e-8;
const Z_UV_M: f64 = 5.0 * 2.0 / 3.0;
const K_VENT: f64 = 8.9e-16;
const K_FE_MAX: f64 = 9.0e-4;
/// The ocean's mean depth, m (as Ranjan et al.). judgment: this world's the same.
const OCEAN_M: f64 = 3800.0;
/// judgment: the water a soil above the table holds, by volume (its nitrate is that water's).
pub const SOIL_MOISTURE: f64 = 0.25;

/// judgment: the air's mean relative humidity.
const HUMIDITY: f64 = 0.7;

/// The water vapour's share of a bar of air at `t_k` (judgment: the textbook Magnus-Bolton saturation fit, not re-read).
fn vapour(t_k: f64) -> f64 {
    let c = t_k - 273.15;
    (HUMIDITY * 6.112 * (17.67 * c / (c + 243.5)).exp() / 1013.25).clamp(0.0, 0.5)
}

/// NO molecules per joule at a CO2 mixing ratio: the power law through the two measured points. judgment: carried below
/// 0.025 on the same slope (no measurement was read there).
pub fn no_per_joule(x_co2: f64) -> f64 {
    let n = (NO_PER_J_HI.1 / NO_PER_J_LO.1).ln() / (NO_PER_J_HI.0 / NO_PER_J_LO.0).ln();
    NO_PER_J_LO.1 * (x_co2.clamp(0.0, NO_PER_J_HI.0) / NO_PER_J_LO.0).powf(n)
}

// ───────────── phosphate in water ─────────────

/// Hydroxylapatite, a_Ca^5 a_PO4^3 a_OH at 25 C (McDowell, Gregory & Brown 1977, J. Res. NBS 81A:273).
const KSP_APATITE: f64 = 4.7e-59;
/// Vivianite, log10 of a_Fe^3 a_PO4^2 (Al-Borno & Tomson 1994, Geochim. Cosmochim. Acta 58:5373; as quoted).
const LOG_KSP_VIVIANITE: f64 = -35.767;

/// The most dissolved phosphate (mol/L) a water holds before apatite or vivianite takes it out. judgment: Davies'
/// activities, 25 C constants (phosphoric acid pK2 7.20, pK3 12.35), no ion pairs, and equilibrium reached (in sea
/// water Mg holds apatite back for months, Martens & Harriss 1970, Geochim. Cosmochim. Acta 34:621, and time overcomes
/// it, Gulbrandsen et al. 1984): so the sea's value is a floor.
pub fn phosphate_ceiling(ca_m: f64, fe_m: f64, ph: f64, ionic: f64) -> f64 {
    let g = |z: f64| 10f64.powf(-0.509 * z * z * (ionic.sqrt() / (1.0 + ionic.sqrt()) - 0.3 * ionic));
    let h = 10f64.powf(-ph);
    let mut po4 = f64::INFINITY;
    if ca_m > 0.0 {
        po4 = po4.min((KSP_APATITE / ((ca_m * g(2.0)).powi(5) * (1.0e-14 / h))).cbrt());
    }
    if fe_m > 0.0 {
        po4 = po4.min((10f64.powf(LOG_KSP_VIVIANITE) / (fe_m * g(2.0)).powi(3)).sqrt());
    }
    if !po4.is_finite() {
        return f64::INFINITY;
    }
    let hpo4 = po4 * h / 10f64.powf(-12.35);
    let h2po4 = hpo4 * h / 10f64.powf(-7.20);
    po4 / g(3.0) + hpo4 / g(2.0) + h2po4 / g(1.0)
}

// ───────────── what was found ─────────────

/// The numbers the layer worked from and came to.
#[derive(Clone, Debug, Default)]
pub struct Report {
    pub mantle_p_ppm: f64,
    pub melt_p_ppm: f64,
    /// The realm's igneous beds' mean, and its soils'.
    pub igneous_p_ppm: f64,
    pub soil_p_ppm: f64,
    /// Share of the P placed in rock and soil that had no Ca and is carried as trace.
    pub occluded: f64,
    pub river_p_um: f64,
    pub sea_p_um: f64,
    pub p_co2_atm: f64,
    pub x_h2o: f64,
    pub no_per_j: f64,
    /// Were CO2 the only oxygen the discharge could take.
    pub no_per_j_dry: f64,
    pub fix_g_m2_yr: f64,
    pub runoff_m_yr: f64,
    pub river_n_um: f64,
    pub sea_n_um: f64,
    /// The sea's, were Fe2+ to reduce nitrate at the fastest rate read.
    pub sea_n_um_fe: f64,
    pub sea_fe_um: f64,
}

impl Report {
    pub fn lines(&self) -> Vec<String> {
        vec![
            format!("Phosphorus: mantle {:.0} ppm (the seed's own) -> first melt {:.0} ppm (batch melting, D {D_P}, F {MELT_F}; Brunet & Chazot 2001)", self.mantle_p_ppm, self.melt_p_ppm),
            format!("  -> igneous beds {:.0} ppm as apatite (silicic ones capped at saturation, Harrison & Watson 1984) -> soils {:.0} ppm (keep {:.0}%, judgment).", self.igneous_p_ppm, self.soil_p_ppm, 100.0 * SOIL_KEEPS),
            format!("  River {:.2} umol/L (what weathering lets go); sea {:.4} umol/L (apatite / vivianite solubility: a floor, no ion pairs, Mg slows apatite).", self.river_p_um, self.sea_p_um),
            format!("  {:.0}% of the P is where no Ca mineral could give (clays, soils, granite): held on oxides, not apatite.", 100.0 * self.occluded),
            format!("Nitrogen: lightning in air with no O2, {:.1e} CO2 and {:.1e} water vapour, makes {:.1e} NO per J ({:.1e} from CO2 alone).", self.p_co2_atm, self.x_h2o, self.no_per_j, self.no_per_j_dry),
            "  (Navarro-Gonzalez 2001's CO2 yields carried below their range, water counted as half a CO2: both judgment.)".to_string(),
            format!("  {:.1e} g N per m2 a year (Earth's flash rate; {FLASH_J:.0e} J a flash is a judgment). Rivers and soil water {:.1e} umol/L (runoff {:.2} m/yr).", self.fix_g_m2_yr, self.river_n_um, self.runoff_m_yr),
            format!("  Sea {:.1e} umol/L: lost to UV light and hot vents (Ranjan et al. 2019); {}", self.sea_n_um, if self.sea_fe_um > 0.0 { format!("{:.1e} if its {:.2} umol/L Fe2+ reduces it at the fastest rate read.", self.sea_n_um_fe, self.sea_fe_um) } else { "this sea's book holds no Fe2+ to reduce it.".to_string() }),
            "Prescribed, not solved: sediments' and carbonate's P, what soil keeps, the lightning's energy. Desert nitrate and ammonium are not in.".to_string(),
        ]
    }
}

// ───────────── putting it into compositions ─────────────

fn aw(e: El) -> f64 {
    phase::atomic_weight(e).unwrap_or(0.0)
}

fn add_mineral(c: &mut Comp, m: Mineral, g: f64) {
    match c.minerals.iter_mut().find(|x| x.0 == m) {
        Some(x) => x.1 += g,
        None => c.minerals.push((m, g)),
    }
}

fn renormalise(c: &mut Comp) {
    c.minerals.retain(|m| m.1 > 1.0e-15);
    let t: f64 = c.minerals.iter().map(|m| m.1).sum();
    for m in c.minerals.iter_mut() {
        m.1 /= t;
    }
    c.minerals.sort_by(|a, b| b.1.total_cmp(&a.1));
    let t: f64 = c.el.iter().sum();
    for x in c.el.iter_mut() {
        *x /= t;
    }
}

/// Carry `g` grams of elements per gram of composition as trace (no formula).
fn add_trace(c: &mut Comp, g: &[(El, f64)]) {
    let had = c.mineral(Mineral::Trace);
    let mut t = c.trace_el.map(|f| f * had);
    let mut sum = 0.0;
    for &(e, x) in g {
        t[e as usize] += x;
        c.el[e as usize] += x;
        sum += x;
    }
    if sum <= 0.0 {
        return;
    }
    add_mineral(c, Mineral::Trace, sum);
    c.trace_el = t.map(|x| x / (had + sum));
}

/// Put `p` grams of phosphorus into one gram of `c`, as apatite where its Ca allows. Returns the grams left as trace.
pub fn put_phosphorus(c: &mut Comp, p: f64) -> f64 {
    if p <= 0.0 {
        return 0.0;
    }
    let mut ca_need = 5.0 * p / (3.0 * aw(El::P));
    let wanted = ca_need;
    // per Ca given: the donor's other parts, in formula units of the table (its enstatite is Mg2Si2O6)
    let donors: [(Phase, &[(Phase, f64)]); 5] = [
        (Phase::Diopside, &[(Phase::Enstatite, 0.5), (Phase::Quartz, 1.0)]),
        (Phase::Wollastonite, &[(Phase::Quartz, 1.0)]),
        (Phase::Anorthite, &[(Phase::Andalusite, 1.0), (Phase::Quartz, 1.0)]),
        (Phase::Calcite, &[]),
        (Phase::Aragonite, &[]),
    ];
    for (donor, left) in donors {
        let m = Mineral::Phase(donor);
        let mm = phase::molar_mass(donor);
        let take = (c.mineral(m) / mm).min(ca_need);
        if take <= 0.0 {
            continue;
        }
        ca_need -= take;
        add_mineral(c, m, -take * mm);
        for &(q, k) in left {
            add_mineral(c, Mineral::Phase(q), take * k * phase::molar_mass(q));
        }
        if left.is_empty() {
            c.el[El::C as usize] = (c.el[El::C as usize] - take * aw(El::C)).max(0.0);
            c.el[El::O as usize] -= take * 2.0 * aw(El::O);
        }
    }
    // the glass's Ca, with its oxygen
    let glass = c.mineral(Mineral::Glass);
    let take = (c.glass_el[El::Ca as usize] * glass / aw(El::Ca)).min(ca_need);
    if take > 0.0 {
        ca_need -= take;
        let mut g = c.glass_el.map(|f| f * glass);
        g[El::Ca as usize] = (g[El::Ca as usize] - take * aw(El::Ca)).max(0.0);
        g[El::O as usize] = (g[El::O as usize] - take * aw(El::O)).max(0.0);
        let t: f64 = g.iter().sum();
        add_mineral(c, Mineral::Glass, t - glass);
        c.glass_el = g.map(|x| if t > 0.0 { x / t } else { 0.0 });
    }
    // apatite: the CaO is the donors'; P2O5 and the water are new
    let n = (wanted - ca_need) / 5.0;
    if n > 0.0 {
        let new = [(El::P, 3.0), (El::O, 8.0), (El::H, 1.0)];
        for (e, k) in new {
            c.el[e as usize] += n * k * aw(e);
        }
        add_mineral(c, Mineral::Phase(Phase::Apatite), n * phase::molar_mass(Phase::Apatite));
    }
    let rest = (p - n * 3.0 * aw(El::P)).max(0.0);
    if rest > 1.0e-12 {
        add_trace(c, &[(El::P, rest)]);
    }
    renormalise(c);
    rest
}

/// Phosphate and nitrate dissolved in a solution: `el` its element mass fractions, `w_p` and `w_n` kg of P and N per kg,
/// `water` the share of the whole that the solution is.
fn dissolve(el: &mut [f64; N_EL], water: f64, w_p: f64, w_n: f64) {
    el[El::P as usize] += water * w_p;
    el[El::N as usize] += water * w_n;
    el[El::O as usize] += water * (w_p * 4.0 * aw(El::O) / aw(El::P) + w_n * 3.0 * aw(El::O) / aw(El::N));
    let t: f64 = el.iter().sum();
    for x in el.iter_mut() {
        *x /= t;
    }
}

fn solid_share(c: &Comp) -> f64 {
    (1.0 - c.mineral(Mineral::Water)).max(0.0)
}

impl Makeup {
    /// This makeup with the seed's phosphorus in its rocks, soils and waters, and lightning's nitrogen in its soils and
    /// waters (module docs). Ids, keys, names and densities are unchanged. Calling it twice changes nothing more.
    pub fn with_nutrients(mut self) -> Makeup {
        if self.nutrients.is_none() {
            let r = lay(&mut self);
            self.nutrients = Some(Box::new(r));
        }
        self
    }
}

fn lay(mk: &mut Makeup) -> Report {
    let mut rep = Report::default();
    let n = mk.comps.len();
    let keys: Vec<CompKey> = (0..n).map(|i| mk.key(i as u16)).collect();
    let col_of: HashMap<(i32, i32), usize> = mk.strata.cols.iter().enumerate().map(|(i, c)| (c.at, i)).collect();

    // ── the mantle and its first melt
    let cosmos = Cosmos::of_with(mk.strata.seed, Disc::Sossi2022);
    let body = cosmos.bodies[cosmos.home.index];
    let mantle_p = mantle::silicate_oxides(&body).0[Ox::P2O5 as usize] / 100.0 * P_OF_P2O5;
    let melt_p = mantle_p * melt_enrichment(D_P, MELT_F);
    rep.mantle_p_ppm = mantle_p * 1.0e6;
    rep.melt_p_ppm = melt_p * 1.0e6;

    // ── the beds: P of their solids (weight fraction)
    let bed_kind = |at: (i32, i32), bed: u16| col_of.get(&at).and_then(|&ci| mk.strata.cols[ci].beds.get(bed as usize)).map(|b| (b.kind, b.thick_m));
    let mut dry: HashMap<((i32, i32), u16), usize> = HashMap::new();
    for (i, k) in keys.iter().enumerate() {
        if let CompKey::Bed { at, bed, pores: Pores::Dry, .. } = *k {
            dry.insert((at, bed), i);
        }
    }
    let mut order: Vec<_> = dry.keys().copied().collect();
    order.sort_unstable();
    let quartz_of = |c: &Comp| c.mineral(Mineral::Phase(Phase::Quartz)) / solid_share(c).max(1.0e-9);
    let mut bed_p: HashMap<((i32, i32), u16), f64> = HashMap::new();
    // the igneous beds first: the sediments' source
    let (mut w_ig, mut p_ig, mut q_ig, mut na_ig) = (0.0, 0.0, 0.0, 0.0);
    for &k in &order {
        let c = &mk.comps[dry[&k]];
        let Some((kind, thick)) = bed_kind(k.0, k.1) else { continue };
        if !matches!(kind, Kind::Cumulate | Kind::Intrusive | Kind::Basement | Kind::Flow | Kind::Pillow | Kind::Hyaloclastite) {
            continue;
        }
        let solid = solid_share(c).max(1.0e-9);
        let sio2 = c.el[El::Si as usize] * 60.084 / 28.085 / solid;
        let liquid = (melt_p / P_OF_P2O5).min(apatite_saturation(sio2, melt_t_k(sio2)));
        let p = P_OF_P2O5 * if kind == Kind::Cumulate { liquid * (D_P + TRAPPED) } else { liquid };
        bed_p.insert(k, p);
        let w = thick * c.density;
        w_ig += w;
        p_ig += w * p;
        q_ig += w * quartz_of(c);
        na_ig += w * c.el[El::Na as usize] / solid;
    }
    let (p_src, q_src, na_src) = if w_ig > 0.0 { (p_ig / w_ig, q_ig / w_ig, na_ig / w_ig) } else { (melt_p, 0.1, 0.02) };
    rep.igneous_p_ppm = p_src * 1.0e6;
    for &k in &order {
        let Some((kind, _)) = bed_kind(k.0, k.1) else { continue };
        let p = match kind {
            // judgment: quartz carries none; the rest of a clastic rock carries what its source did (at most half as much again)
            Kind::Clastic => p_src * ((1.0 - quartz_of(&mk.comps[dry[&k]])) / (1.0 - q_src).max(0.1)).clamp(0.0, 1.5),
            Kind::Carbonate => CARBONATE_P2O5 * P_OF_P2O5,
            Kind::Evaporite => 0.0,
            _ => continue,
        };
        bed_p.insert(k, p);
    }

    // ── the soils: the parent's P, concentrated as aluminium (which stays) was, less what the water took
    let parent_of = |ci: usize| -> (f64, f64) {
        let col = &mk.strata.cols[ci];
        for bed in (0..col.beds.len()).rev() {
            let k = (col.at, bed as u16);
            if let (Some(&p), Some(&i)) = (bed_p.get(&k), dry.get(&k))
                && p > 0.0
                && mk.comps[i].mat != REGOLITH
            {
                return (p, mk.comps[i].el[El::Al as usize] / solid_share(&mk.comps[i]).max(1.0e-9));
            }
        }
        (p_src, 0.08)
    };
    let parents: Vec<(f64, f64)> = (0..mk.strata.cols.len()).map(parent_of).collect();
    let soil_p = |ci: usize, c: &Comp| -> f64 {
        let (p, al) = parents[ci];
        let al_here = c.el[El::Al as usize] / solid_share(c).max(1.0e-9);
        // judgment: the concentration factor held to a half..twice (a limestone's residue is nearly all newcomers)
        let f = if al > 0.0 { (al_here / al).clamp(0.5, 2.0) } else { 1.0 };
        p * f * SOIL_KEEPS
    };

    // ── the waters
    let chem_sea = mk.chem.sea.clone();
    let p_co2 = chem_sea.as_ref().map_or(2.35e-4, |s| {
        // the air the sea stands in balance with: CO2* = DIC h^2 / (h^2 + K1 h + K1 K2), over K0 (`chem::sea`)
        let k = sea::constants(s.t_k, s.salinity);
        let h = 10f64.powf(-s.ph);
        s.dic_mmol * 1.0e-3 * h * h / (h * h + k.k1 * h + k.k1 * k.k2) / k.k0
    });
    rep.p_co2_atm = p_co2;
    // judgment: a bar of air at the ground; a water molecule gives the discharge one O where CO2 gives two
    rep.x_h2o = vapour(chem_sea.as_ref().map_or(288.0, |s| s.t_k));
    rep.no_per_j = no_per_joule(p_co2 + 0.5 * rep.x_h2o);
    rep.no_per_j_dry = no_per_joule(p_co2);
    let flux = rep.no_per_j * FLASHES_S * FLASH_J / EARTH_M2 / AVOGADRO; // mol N /m2/s
    rep.fix_g_m2_yr = flux * YEAR_S * aw(El::N);
    // judgment: 0.3 m/yr where the bake kept no rivers
    let rivers = mk.chem.rivers.clone();
    rep.runoff_m_yr = rivers.as_ref().map_or(0.3, |r| r.runoff_m_yr).max(0.01);
    // mol per m3 = mmol per litre
    let river_n = flux * YEAR_S / rep.runoff_m_yr;
    rep.river_n_um = river_n * 1000.0;
    let fe_m = chem_sea.as_ref().map_or(0.0, |s| s.fe_umol * 1.0e-6);
    rep.sea_fe_um = fe_m * 1.0e6;
    let loss = 0.5 * K_UV * Z_UV_M + K_VENT * OCEAN_M; // m/s
    rep.sea_n_um = flux / loss * 1000.0;
    rep.sea_n_um_fe = flux / (loss + K_FE_MAX * fe_m * OCEAN_M) * 1000.0;

    let sea_p = chem_sea.as_ref().map_or(0.0, |s| phosphate_ceiling(s.ca_mmol * 1.0e-3, fe_m, s.ph, sea::ionic_strength(s.salinity)));
    rep.sea_p_um = sea_p * 1.0e6;
    // rivers: P let go with the sodium weathering let go, in the source rock's P/Na, less what soil keeps
    let river_p = rivers.as_ref().map_or(0.0, |r| {
        if r.water_mol <= 0.0 || na_src <= 0.0 {
            return 0.0;
        }
        let per_l = 55.51 / r.water_mol;
        let (ca, na, hco3) = (r.load[0] * per_l, r.load[2] * per_l, r.load[5] * per_l);
        let supply = na * (p_src / aw(El::P)) / (na_src / aw(El::Na)) * (1.0 - SOIL_KEEPS);
        // judgment: pure water's constants at 25 C (K0 0.034, K1 4.45e-7); no ionic strength
        let h = 4.45e-7 * 0.034 * p_co2 / hco3.max(1.0e-9);
        supply.min(phosphate_ceiling(ca, 0.0, -h.log10(), 0.0))
    });
    rep.river_p_um = river_p * 1.0e6;
    // kg per kg of water
    let sea_w = (sea_p * aw(El::P) * 1.0e-3, rep.sea_n_um * 1.0e-6 * aw(El::N) * 1.0e-3);
    let river_w = (river_p * aw(El::P) * 1.0e-3, rep.river_n_um * 1.0e-6 * aw(El::N) * 1.0e-3);
    // a column's soil water: the rivers', as its parent rock is richer or poorer in P
    let soil_w = |ci: usize| (river_w.0 * (parents[ci].0 / p_src.max(1.0e-12)).min(3.0), river_w.1);

    // ── means over the realm, for the compositions that are means
    let mut rock_sum = vec![(0.0f64, 0.0f64); ROCKS.len()];
    for &k in &order {
        let (c, Some(&p), Some((_, thick))) = (&mk.comps[dry[&k]], bed_p.get(&k), bed_kind(k.0, k.1)) else { continue };
        if let Some(ri) = ROCKS.iter().position(|&r| voxel::rock_mat(r) == c.mat) {
            rock_sum[ri].0 += thick * c.density * p;
            rock_sum[ri].1 += thick * c.density;
        }
    }
    let mean_of = |ri: usize| if rock_sum[ri].1 > 0.0 { rock_sum[ri].0 / rock_sum[ri].1 } else { p_src };
    let sandstone = mean_of(ROCKS.iter().position(|&r| r == super::geology::Rock::Sandstone).unwrap_or(0));

    // ── each composition: (P of its solids, is it soil, the water in it)
    let mut soil_acc = (0.0, 0.0);
    let plan: Vec<(f64, bool, (f64, f64))> = (0..n)
        .map(|i| {
            let c = &mk.comps[i];
            let water = |at: Option<(i32, i32)>, pores: Pores| {
                let ci = at.and_then(|a| col_of.get(&a).copied());
                let submerged = ci.and_then(|ci| mk.chem.cols.get(ci)).is_some_and(|c| c.submerged);
                match (pores, ci) {
                    (Pores::Sea, _) => sea_w,
                    (Pores::Dry, _) if submerged => sea_w,
                    (Pores::Fresh, Some(ci)) => soil_w(ci),
                    _ => river_w,
                }
            };
            let of_bed = |at: (i32, i32), bed: u16| -> (f64, bool) {
                match col_of.get(&at) {
                    Some(&ci) if bed == REGOLITH_BED || c.mat == REGOLITH => (soil_p(ci, c), true),
                    _ => (bed_p.get(&(at, bed)).copied().unwrap_or(0.0), false),
                }
            };
            match keys[i] {
                CompKey::Bed { at, bed, pores, .. } | CompKey::Banded { at, bed, pores, .. } => {
                    let (p, soil) = of_bed(at, bed);
                    (p, soil, water(Some(at), pores))
                }
                CompKey::Weathered { at, pores } => (col_of.get(&at).map_or(0.0, |&ci| soil_p(ci, c)), true, water(Some(at), pores)),
                CompKey::Salts { at, pores } => (0.0, false, water(Some(at), pores)),
                CompKey::Mean(rock) => (ROCKS.iter().position(|&r| r == rock).map_or(0.0, mean_of), false, river_w),
                CompKey::Fallback(mat, pores) => {
                    let p = if mat == SAND { sandstone } else { p_src * SOIL_KEEPS };
                    (p, mat == REGOLITH, water(None, pores))
                }
                CompKey::Fixed(mat) if mat == SEA => (0.0, false, sea_w),
                CompKey::Fixed(mat) if mat == FRESH => (0.0, false, river_w),
                CompKey::Fixed(mat) if mat == MANTLE || mat == TRANSITION || mat == LOWER_MANTLE => (mantle_p, false, (0.0, 0.0)),
                _ => (0.0, false, (0.0, 0.0)),
            }
        })
        .collect();

    let (mut placed, mut occluded) = (0.0, 0.0);
    for (i, &(p_solid, soil, w)) in plan.iter().enumerate() {
        let deep = matches!(keys[i], CompKey::Fixed(m) if m == MANTLE || m == TRANSITION || m == LOWER_MANTLE);
        let c = &mut mk.comps[i];
        let water = c.mineral(Mineral::Water);
        let p = p_solid * (1.0 - water).max(0.0);
        if deep {
            // in the mantle's own silicates, no apatite
            add_trace(c, &[(El::P, p)]);
            renormalise(c);
        } else if p > 0.0 {
            placed += p;
            occluded += put_phosphorus(c, p);
            if soil {
                soil_acc.0 += p_solid;
                soil_acc.1 += 1.0;
                // the nitrate of the soil's own moisture, where the pores are not already full of a water
                let moist = SOIL_MOISTURE * 1000.0 / c.density.max(1.0);
                if water < 0.05 {
                    let n = moist * w.1;
                    add_trace(c, &[(El::N, n), (El::O, n * 3.0 * aw(El::O) / aw(El::N))]);
                    renormalise(c);
                }
            }
        }
        if water > 0.0 {
            let water = c.mineral(Mineral::Water);
            dissolve(&mut c.el, water, w.0, w.1);
        }
    }
    rep.soil_p_ppm = if soil_acc.1 > 0.0 { soil_acc.0 / soil_acc.1 * 1.0e6 } else { 0.0 };
    rep.occluded = if placed > 0.0 { occluded / placed } else { 0.0 };

    // ── the waters themselves
    dissolve(&mut mk.fluids.sea.el, 1.0, sea_w.0, sea_w.1);
    dissolve(&mut mk.fluids.fresh.el, 1.0, river_w.0, river_w.1);
    for f in mk.fluids.brines.iter_mut() {
        // judgment: a closed basin's water holds at least what the rivers brought
        dissolve(&mut f.el, 1.0, river_w.0, river_w.1);
    }
    let soils: Vec<(f64, f64)> = (0..mk.fluids.soil.len()).map(|ci| if ci < parents.len() { soil_w(ci) } else { river_w }).collect();
    for (f, w) in mk.fluids.soil.iter_mut().zip(soils) {
        if let Some(f) = f {
            dissolve(&mut f.el, 1.0, w.0, w.1);
        }
    }
    rep
}

#[cfg(test)]
#[path = "../../tests/world/nutrients__tests.rs"]
mod tests;
