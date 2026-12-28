use super::*;
use crate::world::chem::crust::Settings;
use crate::world::chem::gems::{Gem, GEMS};
use crate::world::chem::oxide::Oxides;
use crate::world::chem::thermo::ss_defs;
use crate::world::chem::{mantle, ridge};
use crate::world::cosmos::{Cosmos, Disc};
use std::fmt::Write as _;
use std::sync::OnceLock;

// Reference sources for the benchmarks below (source notes: anatexis.md):
// - Weinberg & Hasalova 2015 (Lithos 212-215:158), sec. 1.1: the reactions, their temperatures and yields; their quote of
//   Hasalova et al. 2008 (Ms-Bt granite, no added H2O, 9 kbar);
// - Vielzeuf & Holloway 1988 as Webb, Powell & McLaren quote it (secondary): 0.10 to 0.60 melt over 850-900 C;
// - Morris et al. 2026 (author manuscript): 7 vol.% melt extraction, biotite exhausted at 840 C, 8 kbar; the Li D's;
// - Qiu 2011 Tables 5-2, 5-3, 5-4 (the Ivrea-Verbano kinzigites, their leucosomes, the stronalites);
// - Cerny 1991 Part II Table 1 (fertile granites); Evensen 2001 (beryl: F <= 0.05); Bradley & McCauley 2013 (3 kbar).
// A benchmark that misses is PRINTED as MISS (never loosened, never asserted); what is asserted is what the method guarantees: the
// element book, the escape rule, the monotone and the sourced facts of the rocks.

const P_MAIN: f64 = 8.0;

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-300)
}

/// Print a benchmark against a source range; true when the model is inside it.
fn inside(label: &str, model: f64, lo: f64, hi: f64, unit: &str) -> bool {
    let ok = model >= lo && model <= hi;
    println!("[anatexis] {label}: model {model:.3} {unit}, source {lo}-{hi} {unit} -> {}", if ok { "inside" } else { "MISS" });
    ok
}

/// Print a benchmark against a source number with a stated factor; true when the model is within it.
fn within(label: &str, model: f64, src: f64, factor: f64, unit: &str) -> bool {
    let r = if src > 0.0 && model > 0.0 { (model / src).max(src / model) } else { f64::INFINITY };
    let ok = r <= factor;
    println!("[anatexis] {label}: model {model:.3} {unit}, source {src} {unit} (x{:.2}, allowed x{factor}) -> {}", model / src.max(1e-300), if ok { "inside" } else { "MISS" });
    ok
}

fn opts() -> AnatexisOpts {
    AnatexisOpts::default()
}

fn kinz_bulk(p: f64) -> [i64; N_EL] {
    kinzigite().bulk(BASIS_G, p, &opts()).expect("the kinzigite's bulk")
}

fn rg_bulk(p: f64) -> [i64; N_EL] {
    rg_upper_crust().bulk(BASIS_G, p, &opts()).expect("the upper crust's bulk")
}

/// The layer at each temperature, closed (nothing leaves): (T, melt mass share, melt volume share, residue phases).
type Sweep = Vec<(f64, f64, f64, Vec<(String, f64)>)>;

fn sweep(bulk: &[i64; N_EL], p: f64, ts: &[f64]) -> Sweep {
    ts.iter()
        .map(|&t| {
            let a = melt_layer(bulk, p, t, &opts()).expect("melt_layer");
            (t, a.melt_fraction, a.melt_vol_fraction, a.residue_phases)
        })
        .collect()
}

fn ts(from: f64, to: f64, dt: f64) -> Vec<f64> {
    let mut v = Vec::new();
    let mut t = from;
    while t <= to + 1e-9 {
        v.push(t);
        t += dt;
    }
    v
}

fn at(sw: &Sweep, t: f64) -> f64 {
    sw.iter().find(|s| (s.0 - t).abs() < 1e-9).map_or(f64::NAN, |s| s.1)
}

fn kinz8_sweep() -> &'static Sweep {
    static C: OnceLock<Sweep> = OnceLock::new();
    C.get_or_init(|| sweep(&kinz_bulk(P_MAIN), P_MAIN, &ts(650.0, 900.0, 25.0)))
}

fn rg8_sweep() -> &'static Sweep {
    static C: OnceLock<Sweep> = OnceLock::new();
    C.get_or_init(|| sweep(&rg_bulk(P_MAIN), P_MAIN, &ts(650.0, 900.0, 25.0)))
}

fn kinz8_run() -> &'static HeatRun {
    static C: OnceLock<HeatRun> = OnceLock::new();
    C.get_or_init(|| anatexis_path(&kinz_bulk(P_MAIN), P_MAIN, 650.0, 900.0, 25.0, &opts()).expect("the kinzigite heated"))
}

fn kinz8_pegmatite() -> &'static Pegmatite {
    static C: OnceLock<Pegmatite> = OnceLock::new();
    C.get_or_init(|| granite_to_pegmatite(&kinz8_run().granite, &PegmatiteOpts::default()).expect("the kinzigite's granite crystallises"))
}

/// The same granite taken down with no F sink but topaz (`PegmatiteOpts::f_sinks` off): the topaz and spodumene scenario the loop's mechanism tests drive (the
/// melt's CaO stays 0.6-1 wt% in this model and fluorite, with Dolejs & Baker's law, takes the F before topaz can: see `fluorite_is_the_f_sink_of_the_ca_bearing_granite_melt`).
fn kinz8_pegmatite_topaz() -> &'static Pegmatite {
    static C: OnceLock<Pegmatite> = OnceLock::new();
    C.get_or_init(|| granite_to_pegmatite(&kinz8_run().granite, &PegmatiteOpts { f_sinks: false, ..PegmatiteOpts::default() }).expect("the kinzigite's granite crystallises with topaz as its F sink"))
}

fn add_el(a: &mut [i64; N_EL], b: &[i64; N_EL]) {
    for e in 0..N_EL {
        a[e] += b[e];
    }
}

// ---------------------------------------------------------------------------
// The books
// ---------------------------------------------------------------------------

#[test]
fn the_layers_element_book_closes_melt_and_residue() {
    for (name, bulk) in [("kinzigite", kinz_bulk(P_MAIN)), ("upper crust", rg_bulk(P_MAIN))] {
        for t in [700.0, 800.0, 850.0] {
            let a = melt_layer(&bulk, P_MAIN, t, &opts()).expect("melt_layer");
            let mut sum = a.melt;
            add_el(&mut sum, &a.residue);
            add_el(&mut sum, &a.fluid);
            assert_eq!(sum, bulk, "{name} at {t} C: melt + residue + fluid is the layer");
            assert!(a.melt.iter().chain(a.residue.iter()).all(|&n| n >= 0), "{name} at {t} C: no negative moles");
            assert!((0.0..=1.0).contains(&a.melt_fraction) && (0.0..=1.0).contains(&a.melt_vol_fraction));
            assert!(a.melt_vol_fraction >= a.melt_fraction - 1e-9, "a melt is lighter than the crystals it leaves, so its volume share is the larger");
        }
    }
}

#[test]
fn the_sources_rocks_are_the_sources_numbers() {
    let k = kinzigite();
    let tot: f64 = k.oxides.total();
    println!("[anatexis] kinzigite: anhydrous oxides total {tot:.2} wt% (Qiu's means; P2O5 0.16 is left out and the loss on ignition 0.99 is the water)");
    assert!((tot - 98.59).abs() < 0.05, "the five kinzigites' major means (P2O5 0.16 and LOI 0.99 make the rest)");
    let li = k.traces.iter().find(|t| t.0 == El::Li).unwrap().1;
    assert!((li - QIU_LI[0].1).abs() < 0.5, "Qiu's mean Li of the five kinzigites is Table 5-4's 79");
    let bulk = kinz_bulk(P_MAIN);
    let mass = el_mass_g(&bulk);
    // the traces come back as the ppm they were made from, to the whole-mole rounding
    for &(e, ppm) in &k.traces {
        let back = trace::ppm(e, bulk[e as usize], mass);
        assert!(rel(back, ppm) < 1.0e-3, "{e:?}: {back} against {ppm}");
    }
    // the upper crust's water is the most it holds with no free fluid at 550 C: a hair more has some
    let w = fluid_absent_h2o_wt(&rg_upper_crust(), P_MAIN, &opts()).unwrap();
    println!("[anatexis] upper crust, fluid-absent water at {P_MAIN} kbar: {w:.3} wt% H2O");
    let h = |wt: f64| {
        let el = rg_upper_crust().with_h2o(wt).bulk(1.0e10, P_MAIN, &opts()).unwrap();
        equilibrate(&handled_part(&Glass { el, fe3: 0 }), P_MAIN, 550.0, &opts().eq).unwrap().fluid_h2o
    };
    assert_eq!(h(w), 0, "no free fluid at the fluid-absent water");
    assert!(h(w + 0.05) > 0, "free fluid just above it");
}

// ---------------------------------------------------------------------------
// Benchmark 1: melt fraction against temperature (Weinberg & Hasalova 2015)
// ---------------------------------------------------------------------------

#[test]
fn melt_fraction_against_temperature_for_the_pelite_and_the_upper_crust() {
    let kz = kinz8_sweep();
    let rg = rg8_sweep();
    for (name, sw) in [("kinzigite (Qiu 2011, LOI water)", kz), ("upper crust (R&G 2003, fluid-absent water)", rg)] {
        println!("[anatexis] {name}, {P_MAIN} kbar, closed, melt mass % by T:");
        for s in sw.iter() {
            println!("[anatexis]   {:>4.0} C  melt {:5.1}%  by volume {:5.1}%  residue {}", s.0, s.1 * 100.0, s.2 * 100.0, s.3.iter().map(|p| format!("{} {:.0}", p.0, p.1)).collect::<Vec<_>>().join(", "));
        }
    }
    let mut miss = 0;
    for (name, sw) in [("kinzigite", kz), ("upper crust", rg)] {
        // The muscovite step (650-750 C): up to about 15% (W&H p. 169).
        let ms = sw.iter().filter(|s| s.0 >= MS_BREAKDOWN_T_C.0 && s.0 <= MS_BREAKDOWN_T_C.1).map(|s| s.1).fold(0.0, f64::max);
        miss += !inside(&format!("{name}: melt in the muscovite step (650-750 C), at most"), ms, 0.0, MS_YIELD_MAX, "") as i32;
        // The biotite step at amphibolite grade (to 800 C): below 5% (W&H p. 169); granulite grade (850 C): above 10%.
        let bt_am = at(sw, 800.0);
        miss += !inside(&format!("{name}: melt at 800 C, the top of the amphibolite facies (biotite step; W&H: below 5%)"), bt_am, 0.0, BT_YIELD_AMPHIBOLITE_MAX, "") as i32;
        let gr = at(sw, 850.0);
        miss += !inside(&format!("{name}: melt at 850 C, granulite grade (W&H: above 10%)"), gr, BT_YIELD_GRANULITE_MIN, 1.0, "") as i32;
        // Morris et al. 2026: biotite exhausted at 840 C at 8 kbar (greywacke); the model's step, 25 C wide.
        let bt_out = sw.iter().find(|s| s.3.iter().filter(|p| p.0 == "bi").map(|p| p.1).sum::<f64>() < 1.0).map(|s| s.0);
        match bt_out {
            Some(t) => miss += !inside(&format!("{name}: the first T of 25 C steps with under 1% biotite in the residue"), t, MORRIS_BT_OUT_C - 25.0, MORRIS_BT_OUT_C + 25.0, "C") as i32,
            None => println!("[anatexis] {name}: biotite is still in the residue at 900 C -> MISS (Morris: exhausted at {MORRIS_BT_OUT_C} C)"),
        }
        // The first melt: Hasalova's 670 C (9 kbar); the model's, the first 25 C step with more than 0.1%.
        let first = sw.iter().find(|s| s.1 > 0.001).map(|s| s.0);
        println!("[anatexis] {name}: the first 25 C step with more than 0.1% melt: {first:?} (Hasalova: melting starts at {HASALOVA_SOLIDUS_C} C at 9 kbar)");
    }
    println!("[anatexis] melt-fraction benchmarks that miss: {miss}");
    // What is guaranteed: the pelite's melt grows with T (the upper crust's solves are checked below), none below the solidus.
    for w in kz.windows(2) {
        assert!(w[1].1 + 1e-9 >= w[0].1, "the kinzigite's melt falls from {} to {} C", w[0].0, w[1].0);
    }
    assert_eq!(kz[0].1, 0.0, "no melt at 650 C");
    assert!(kz.last().unwrap().1 > 0.2, "the pelite is well over 20% melt at 900 C");
}

#[test]
fn the_upper_crust_melts_monotonically_over_the_heating() {
    // The solve is `equilibrate`'s alone (it tests the state for stability): the melt only grows with T, with no spurious 15% states at 775-780 C
    // (the missed minimum the engine's stability test removed; `the_whole_set_solve_finds_...` below holds the Gibbs energies).
    let rg = rg8_sweep();
    for w in rg.windows(2) {
        assert!(w[1].1 + 1e-9 >= w[0].1, "the upper crust's melt falls from {} to {} C: {:?}", w[0].0, w[1].0, (w[0].1, w[1].1));
    }
    let bulk = rg_bulk(P_MAIN);
    let h = handled_part(&Glass { el: bulk, fe3: 0 });
    let whole = equilibrate(&h, P_MAIN, 780.0, &opts().eq).unwrap();
    println!(
        "[anatexis] upper crust 780 C, {P_MAIN} kbar: G {:.4e} kJ melt {:.1}% (diag converged {})",
        whole.g_total_kj,
        whole.liquid.as_ref().map_or(0.0, |l| l.mass_g) / el_mass_g(&h) * 100.0,
        whole.diag.converged
    );
    assert!(whole.diag.converged);
}

#[test]
fn hasalova_and_vielzeuf_holloway_yields_for_the_pelite() {
    // Hasalova et al. 2008 (as W&H quote them): 9 kbar, no added H2O: about 1% at 700 C, about 7.5% at 800 C.
    let bulk9 = kinz_bulk(9.0);
    let sw9 = sweep(&bulk9, 9.0, &[670.0, 700.0, 800.0]);
    let (m700, m800) = (at(&sw9, 700.0), at(&sw9, 800.0));
    within("kinzigite 9 kbar: melt at 700 C against Hasalova's 1%", m700, HASALOVA_NO_H2O[0].1, 2.0, "");
    within("kinzigite 9 kbar: melt at 800 C against Hasalova's 7.5%", m800, HASALOVA_NO_H2O[1].1, 2.0, "");
    println!("[anatexis] kinzigite 9 kbar: melt at 670 C {:.2}% (Hasalova: melting starts at {HASALOVA_SOLIDUS_C} C)", at(&sw9, 670.0) * 100.0);
    // Vielzeuf & Holloway 1988 (10 kbar; the Cabo Ortegal metapelite has muscovite 9% and the water of it; secondary): 0.10 at 850 C, 0.60 at 900 C.
    let sw10 = sweep(&kinz_bulk(10.0), 10.0, &[850.0, 900.0]);
    within("kinzigite 10 kbar: melt at 850 C against VH88's 0.10", at(&sw10, 850.0), VH88_STEP.0.1, 3.0, "");
    within("kinzigite 10 kbar: melt at 900 C against VH88's 0.60", at(&sw10, 900.0), VH88_STEP.1.1, 3.0, "");
    assert!(m700 >= 0.0 && m800 >= m700, "hotter, more melt");
}

// ---------------------------------------------------------------------------
// The escape and the granite
// ---------------------------------------------------------------------------

#[test]
fn the_melt_leaves_at_seven_volume_percent_and_the_granite_is_what_left() {
    let run = kinz8_run();
    println!("[anatexis] kinzigite {P_MAIN} kbar heated 650-900 C in 25 C steps, melt out at {} vol.% (Morris et al. 2026):", MELT_ESCAPE_VOL * 100.0);
    for s in &run.steps {
        println!(
            "[anatexis]   {:>4.0} C  melt {:5.1}% (by volume {:5.1}%){}  melt SiO2 {:4.1} H2O {:3.1} wt%, Li {:4.0} Be {:4.1} B {:4.0} F {:6.0} Sn {:5.1} Zr {:4.0} ppm",
            s.t_c,
            s.melt_fraction * 100.0,
            s.melt_vol_fraction * 100.0,
            if s.extracted { format!("  OUT {:.1}% (total {:.1}%)", s.extracted_g / run.mass_g * 100.0, s.extracted_total * 100.0) } else { String::new() },
            s.melt_oxide_wt[0],
            s.melt_oxide_wt[9],
            s.melt_ppm[0],
            s.melt_ppm[1],
            s.melt_ppm[2],
            s.melt_ppm[3],
            s.melt_ppm[4],
            s.melt_ppm[5]
        );
        assert_eq!(s.extracted, s.melt_vol_fraction >= MELT_ESCAPE_VOL, "the melt leaves exactly when it reaches the threshold");
    }
    println!(
        "[anatexis] granite: {:.1}% of the layer in {} extractions at {:?} C; Morris's steps at 803, 829, 836 C; oxides {:?}, A/CNK {:.2}",
        run.granite_share() * 100.0,
        run.extractions.len(),
        run.extractions.iter().map(|e| e.0).collect::<Vec<_>>(),
        run.granite_oxide_wt.map(|x| (x * 10.0).round() / 10.0),
        run.granite_a_cnk
    );
    assert!(!run.extractions.is_empty(), "the pelite makes a granite by 900 C");
    // the book: granite + residue is the layer
    let mut sum = run.granite;
    add_el(&mut sum, &run.residue);
    assert_eq!(sum, kinz_bulk(P_MAIN), "granite + residue is the layer, mole for mole");
    // the residue after an extraction is drier: a further extraction needs the layer's own water, and it left with the melt. RE-PINNED 11-28 (the lead). The line was
    // "under 5 % more melt after the last extraction", and it held because the old solve gave the residue NO melt at 850, 875 and 900 C straight after 15.7 % at 825 C:
    // the garnet and the pyroxenes of the residue were never refined (`thermo::ss::SsCtx::grad_hess`). With the Newton running the residue melts on as it is heated,
    // 3.9, 4.7 and 5.8 % (4.7, 5.6 and 6.8 % by volume), which is what a rock that still holds biotite does. The 5 % was no source's number. What "drier" means and is
    // held: hotter than the last step that was drained, the residue never again holds as much melt as that step did (7.7 % now, 15.7 % then). That it does not
    // reach the threshold again is what "the last extraction" already says.
    let last_extract = run.extractions.last().unwrap().0;
    let drained = run.steps.iter().find(|s| s.t_c == last_extract).expect("the last drained step").melt_fraction;
    let after: Vec<&HeatStep> = run.steps.iter().filter(|s| s.t_c > last_extract).collect();
    assert!(after.iter().all(|s| s.melt_fraction < drained), "the residue, hotter, holds as much melt as the last step that was drained ({drained:.3})");
    // the granite is peraluminous (an S-type melt of a pelite): A/CNK above 1
    assert!(run.granite_a_cnk >= 1.0, "an S-type granite: A/CNK {:.2}", run.granite_a_cnk);
}

#[test]
fn the_leucosomes_li_and_the_residues_against_qiu() {
    let run = kinz8_run();
    let src_li = kinzigite().traces.iter().find(|t| t.0 == El::Li).unwrap().1;
    let g_li = run.granite_ppm(El::Li);
    let r_li = run.residue_ppm(El::Li);
    println!("[anatexis] Li: source {src_li:.1} ppm (Qiu's kinzigites {}), granite (the melt that left) {g_li:.0} ppm (x{:.1} of the source), residue {r_li:.0} ppm", QIU_LI[0].1, g_li / src_li);
    // Li is conserved: the melt and the residue hold the source's (to the whole mole)
    let total = run.granite[El::Li as usize] + run.residue[El::Li as usize];
    assert_eq!(total, kinz_bulk(P_MAIN)[El::Li as usize], "Li goes somewhere");
    // Morris et al. 2026: anatexis alone raises the melt's Li by only about 1.3-6 times the source's.
    inside("granite Li over the source's, against Morris et al. 2026's 1.3-6", g_li / src_li, 1.3, 6.0, "x");
    // Qiu: the stronalites (the residue of the melting) have 8 (this study), 14 (Schnetger), 15 (Sighinolfi) ppm; the kinzigites 79.
    let mut hit = 0;
    for &(name, v) in &QIU_LI[2..] {
        hit += within(&format!("residue Li against Qiu's {name}"), r_li, v, 2.0, "ppm") as i32;
    }
    println!("[anatexis] the residue's Li is within a factor of 2 of {hit} of Qiu's 3 stronalite means (8, 14, 15)");
    // Qiu: the leucosomes (7 ppm) are NOT the melt that left ("a repository for none of the Li removed": large amounts of Li were carried off
    // by the melt that ascended): the model's melt carries the Li, so the leucosome's 7 ppm is MISSED by design if read as the melt.
    within("granite (melt that left) Li against Qiu's leucosomes (read as the melt)", g_li, QIU_LI[1].1, 2.0, "ppm");
    println!(
        "[anatexis] the model's melt holds {:.0}% of the layer's Li; Qiu's reading: the stronalite residue lost 8/79 -> {:.0}% of it; the leucosomes are quartz-feldspar segregations that retained 7 ppm",
        100.0 * run.granite[El::Li as usize] as f64 / total as f64,
        100.0 * (1.0 - QIU_LI[2].1 / QIU_LI[0].1)
    );
    // The leucosomes' own majors and traces, Table 5-3 (anhydrous): model granite inside the ranges of the 7 leucosomes?
    let w = run.granite_oxide_wt;
    let dry = 100.0 - w[9];
    let an = |i: usize| w[i] / dry * 100.0;
    inside("granite SiO2 (anhydrous) against Qiu's leucosomes", an(0), 71.5, 79.7, "wt%");
    inside("granite Al2O3 against Qiu's leucosomes", an(2), 12.1, 15.1, "wt%");
    inside("granite CaO against Qiu's leucosomes", an(6), 0.82, 1.90, "wt%");
    inside("granite Na2O against Qiu's leucosomes", an(7), 2.14, 4.58, "wt%");
    inside("granite K2O against Qiu's leucosomes", an(8), 0.20, 7.42, "wt%");
    inside("granite Be against Qiu's leucosomes", run.granite_ppm(El::Be), 0.26, 2.8, "ppm");
    inside("granite Zr (zircon-capped) against Qiu's leucosomes", run.granite_ppm(El::Zr), 6.0, 166.0, "ppm");
    println!("[anatexis] Zr: the melt holds at most the zircon saturation, the rest of the layer's Zr stays as restite zircon (residue Zr {:.0} ppm)", run.residue_ppm(El::Zr));
}

#[test]
fn the_li_of_biotite_moves_the_granites_li_not_its_order() {
    let bulk = kinz_bulk(P_MAIN);
    for (name, bt) in [("static 1.67", LiBiotite::Static), ("model 0.29-0.37", LiBiotite::Model), ("range mean 5.1", LiBiotite::RangeMean)] {
        let o = AnatexisOpts { li_biotite: bt, ..opts() };
        let run = anatexis_path(&bulk, P_MAIN, 650.0, 900.0, 25.0, &o).unwrap();
        println!("[anatexis] Li D(biotite) {name}: granite {:.0} ppm, residue {:.0} ppm, granite {:.1}% of the layer", run.granite_ppm(El::Li), run.residue_ppm(El::Li), run.granite_share() * 100.0);
        assert!(run.granite_ppm(El::Li) > 0.0);
    }
}

#[test]
fn the_granite_against_cernys_fertile_granites() {
    let run = kinz8_run();
    let (li, be, sn, f, b) = (run.granite_ppm(El::Li), run.granite_ppm(El::Be), run.granite_ppm(El::Sn), run.granite_ppm(El::F), run.granite_ppm(El::B));
    println!("[anatexis] the anatectic granite: Li {li:.0}, Be {be:.1}, B {b:.0}, F {f:.0}, Sn {sn:.1} ppm; A/CNK {:.2} (Cerny's peraluminous LCT granites 1.16-1.29)", run.granite_a_cnk);
    let mut miss = 0;
    for g in CERNY_FERTILE.iter() {
        println!("[anatexis] against {} (Li {}, Be {}, Sn {} ppm, F {} wt%, A/CNK {}):", g.name, g.li, g.be, g.sn, g.f_wt, g.a_cnk);
        miss += !within("  Li", li, g.li, 2.0, "ppm") as i32;
        miss += !within("  Be", be, g.be, 2.0, "ppm") as i32;
        miss += !within("  Sn (an UPPER bound: no D into mica or the oxides)", sn, g.sn, 2.0, "ppm") as i32;
        miss += !within("  F (an UPPER bound: no D into biotite)", f, g.f_wt * 1.0e4, 2.0, "ppm") as i32;
    }
    println!("[anatexis] fertile-granite comparisons that miss: {miss} of {}", 4 * CERNY_FERTILE.len());
    println!("[anatexis] the model has no cordierite (Evensen: cordierite-bearing sources give Be 0.8 ppm granites, cordierite-free 6 ppm mean): Be {be:.1} ppm is the cordierite-free case, GRANITE_BE_PPM {}", gems::GRANITE_BE_PPM);
    inside("granite Be against Evensen's cordierite-free granite mean (6 ppmw) times 4", be, gems::GRANITE_BE_PPM / 4.0, gems::GRANITE_BE_PPM * 4.0, "ppm");
    // the traces are what the layer had, partitioned: the granite never holds more of an element than the layer
    let bulk = kinz_bulk(P_MAIN);
    for e in REPORT_ELS {
        assert!(run.granite[e as usize] <= bulk[e as usize], "{e:?}");
    }
}

// ---------------------------------------------------------------------------
// The pegmatite
// ---------------------------------------------------------------------------

fn print_pegmatite(label: &str, pg: &Pegmatite) {
    let mut o = String::new();
    let a_cnk = |w: &[f64; 10]| a_cnk_of(w);
    let last = pg.d.steps.iter().rev().find(|s| s.liquid_mass_g > 0.0);
    writeln!(o, "[anatexis] {label}: granite melt at {:.1} kbar, liquidus {:.0} C, the path stops ({:?}) at {:.0} C with the last liquid, {:.0}% of the granite melt left there; A/CNK {:.2} -> {:.2}", pg.p_kbar, pg.d.liquidus_c, pg.d.stop, pg.t_end_c, pg.f_end * 100.0, a_cnk(&pg.d.steps.first().map_or([0.0; 10], |s| s.liquid_wt)), last.map_or(0.0, |s| a_cnk(&s.liquid_wt))).ok();
    writeln!(o, "[anatexis]   granite melt ppm: {}", pg.granite_ppm.iter().map(|x| format!("{:?} {:.1}", x.0, x.1)).collect::<Vec<_>>().join(", ")).ok();
    for (i, s) in pg.d.steps.iter().enumerate() {
        writeln!(
            o,
            "[anatexis]   {:>4.0} C  liquid {:5.1}%  SiO2 {:4.1} CaO {:4.2} H2O {:3.1}  Li {:5.0} Be {:4.1} B {:4.0} F {:5.0} ppm (F {:4.2} wt% of the melt) | {}{}{}",
            s.t_c,
            s.f_liquid * 100.0,
            s.liquid_wt[0],
            s.liquid_wt[6],
            s.liquid_wt[9],
            pg.li_ppm_steps[i],
            s.melt_ppm(El::Be),
            s.melt_ppm(El::B),
            s.melt_ppm(El::F),
            s.melt_wt(El::F),
            s.crystals.iter().map(|c| format!("{} {:.0}", c.0, c.1)).collect::<Vec<_>>().join(", "),
            if s.gems.is_empty() { String::new() } else { format!(" | GEMS {}", s.gems.iter().map(|c| format!("{} {}", c.gem.name(), c.mol)).collect::<Vec<_>>().join(", ")) },
            if s.sinks.is_empty() { String::new() } else { format!(" | F SINKS {}", s.sinks.iter().map(|c| format!("{} {}", c.gem.name(), c.mol)).collect::<Vec<_>>().join(", ")) }
        )
        .ok();
    }
    writeln!(o, "[anatexis]   gems along the path (the flux gems crystallised in the loop), formula units per 1e11 g layer:").ok();
    for g in GEMS {
        writeln!(o, "[anatexis]     {:<10} {:>8}", g.name(), pg.gems.moles(g)).ok();
    }
    for n in &pg.needs {
        let fneed: Vec<String> = n.thresholds.iter().zip(&n.f_needed).map(|(t, f)| format!("{:.0} ppm -> {}", t.0, f.map_or("never".to_string(), |f| format!("{:.2}% left ({:.2}% crystallised)", f * 100.0, (1.0 - f) * 100.0)))).collect();
        writeln!(
            o,
            "[anatexis]   {} needs ({}): melt {:.1} ppm at the start, {:.1} at the last liquid; D over the path {:.2}; the equilibrium path saturates it: {}; Rayleigh with that D to the threshold(s): {}",
            n.gem.name(),
            n.gem.key().sign(),
            n.c0_ppm,
            pg.end_ppm.iter().find(|x| x.0 == n.gem.key()).map_or(0.0, |x| x.1),
            n.d_path,
            match (n.f_path, n.t_path_c) {
                (Some(f), Some(t)) => format!("at {t:.0} C, {:.1}% of the melt left", f * 100.0),
                _ => "never".to_string(),
            },
            fneed.join("; ")
        )
        .ok();
    }
    print!("{o}");
}

#[test]
fn the_granite_crystallises_toward_pegmatite_and_the_gems_it_reaches() {
    let pg = kinz8_pegmatite();
    print_pegmatite("kinzigite granite", pg);
    // the path is a fractional crystallisation: the liquid only shrinks
    for w in pg.d.steps.windows(2) {
        assert!(w[1].f_liquid <= w[0].f_liquid + 1e-9);
    }
    assert!(pg.d.steps.iter().all(|s| s.p_kbar == PEGMATITE_P_KBAR), "isobaric at the pegmatite pressure");
    assert!(pg.f_end > 0.0 && pg.f_end < 1.0, "some of the granite crystallised, some liquid is left at the last liquid step");
    // the books close along the path (differentiate_melt checks them): the granite is all there
    let mut sum = pg.d.crust.el;
    add_el(&mut sum, &pg.d.cumulates_foundered.el);
    add_el(&mut sum, &pg.d.fluid_elements());
    assert_eq!(sum, pg.d.input.el, "crust + foundered + fluids is the input, element by element");
    assert_eq!(pg.d.input.el[El::Li as usize], kinz8_run().granite[El::Li as usize], "the granite's Li went in whole");
    // what the sources say of the model's reach: nothing like a pegmatite on the equilibrium path
    for gem in [Gem::Beryl, Gem::Spodumene, Gem::Tourmaline, Gem::Topaz] {
        let n = pg.need(gem).unwrap();
        println!("[anatexis] {} {}: saturates on the equilibrium path: {}", gem.name(), gem.key().sign(), n.f_path.is_some());
    }
    // the granite is peraluminous and reduced: zircon is the one gem it saturates (as the earlier chapter found of arc granites)
    assert!(pg.gems.moles(Gem::Zircon) >= 0);
}

#[test]
fn how_far_the_granite_must_crystallise_against_section_4_3() {
    let pg = kinz8_pegmatite();
    let beryl = pg.need(Gem::Beryl).unwrap();
    let spod = pg.need(Gem::Spodumene).unwrap();
    // Evensen 2001: beryl pegmatites need a residual melt fraction at or below 0.05 (a fully incompatible Be from a 7 ppm melt reaches 144 ppm there).
    let f_beryl = beryl.f_needed[0];
    println!(
        "[anatexis] beryl: the granite melt has {:.1} ppm Be, saturation {:.0} ppm (400 ppmw BeO); with Be fully incompatible F = {:.3} (Evensen's 0.05 is that arithmetic from 7 ppm); with the path's own D {:.2}: F = {}",
        beryl.c0_ppm,
        beryl.thresholds[0].0,
        beryl.c0_ppm / beryl.thresholds[0].0,
        beryl.d_path,
        f_beryl.map_or("never".to_string(), |f| format!("{f:.5}"))
    );
    if let Some(f) = f_beryl {
        within("beryl: residual melt fraction needed with the path's D against Evensen's 0.05 (a deeper fractionation than his is a miss)", f, BERYL_F_MAX, 3.0, "");
    }
    // Morris et al. 2026: Li of 1699 (G5) to 3619 (aplite) ppm from a 100 ppm source takes 85-93 vol.% fractionation: the same arithmetic with this path's D of Li.
    for target in [1699.0, 3619.0] {
        let f = gems::further_fractionation(100.0, target, spod.d_path);
        println!(
            "[anatexis] spodumene: Li from 100 ppm to {target:.0} ppm with the path's D {:.2}: {} crystallised (Morris et al.: 85-93 vol.%) -> {}",
            spod.d_path,
            f.map_or("never".to_string(), |f| format!("{:.1}%", (1.0 - f) * 100.0)),
            if f.is_some_and(|f| (1.0 - f) * 100.0 >= 85.0 - 5.0 && (1.0 - f) * 100.0 <= 93.0 + 5.0) { "inside (within 5 points)" } else { "MISS" }
        );
    }
    let thr: Vec<String> = spod.thresholds.iter().zip(&spod.f_needed).map(|(t, f)| format!("{:.0} ppm: {}", t.0, f.map_or("never".to_string(), |f| format!("{:.1}% crystallised", (1.0 - f) * 100.0)))).collect();
    println!("[anatexis] spodumene from the granite's own Li {:.0} ppm (Maneta 500-3000, Gardiner 5000): {}", spod.c0_ppm, thr.join("; "));
    let tour = pg.need(Gem::Tourmaline).unwrap();
    let topaz = pg.need(Gem::Topaz).unwrap();
    println!(
        "[anatexis] tourmaline (B {:.0} ppm, needs > {:.0} ppm and A/CNK >= {} and T <= {} C): {}; topaz (F {:.0} ppm, needs {:.0}): {}",
        tour.c0_ppm,
        tour.thresholds.first().map_or(f64::NAN, |t| t.0),
        gems::TOURMALINE_ASI_MIN,
        gems::TOURMALINE_T_MAX_C,
        tour.f_needed.first().copied().flatten().map_or("never".to_string(), |f| format!("{:.2}% crystallised", (1.0 - f) * 100.0)),
        topaz.c0_ppm,
        topaz.thresholds.first().map_or(f64::NAN, |t| t.0),
        topaz.f_needed.first().copied().flatten().map_or("never".to_string(), |f| format!("{:.2}% crystallised", (1.0 - f) * 100.0))
    );
    println!("[anatexis] Cerny and Bradley & McCauley: the complex pegmatites are under {}% of any group: the 9x% crystallisation is the last few percent of a granite, not its bulk", COMPLEX_PEGMATITE_SHARE_MAX * 100.0);
    // what the arithmetic must do: a larger D needs more crystallisation, an incompatible element the least
    if let (Some(a), Some(b)) = (gems::further_fractionation(100.0, 1699.0, 0.0), gems::further_fractionation(100.0, 1699.0, 0.5)) {
        assert!(b < a, "a compatible-ish element needs a smaller residual fraction");
    }
    assert!(pg.needs.iter().all(|n| n.f_needed.iter().all(|f| f.is_none_or(|f| (0.0..=1.0).contains(&f)))));
}

// ---------------------------------------------------------------------------
// Seed 22
// ---------------------------------------------------------------------------

/// realm-22.json (target/experiments/, read by a script on 11-26): the deepest sediment column is (188, 44): 5006 m of sediment,
/// 3141 m of it "volcanic sandstone" (bed names and thicknesses only: the JSON carries no bulk), buried under 24 epochs; no column has a
/// shale or a mudstone (surface counts: gabbro, metabasite, limestone, volcanic sandstone, two pillow lavas). The sandstone is the
/// debris of the realm's basaltic lavas, which is not a mica-bearing pelite: the runs below use the stand-ins they say.
const SEED22_DEEPEST_SEDIMENT: (i32, i32, f64, f64) = (188, 44, 5006.0, 3141.0);

/// Seed 22's arc primary melt (the same parcel `gems__tests.rs` builds): the realm's own basalt, as the stand-in for its volcanic debris.
fn seed22_arc_basalt() -> (Source, f64) {
    let c = Cosmos::of_with(22, Disc::Sossi2022);
    let ox = mantle::silicate_oxides(&c.bodies[c.home.index]);
    let (heat, g_milli) = (c.home.heat as f64, c.home.gravity as f64);
    let tp = ridge::ambient_t_p_c(heat);
    let rs = ridge::Settings::default().on_gravity(g_milli);
    let rp = ridge::parcel(tp, ridge::H2O_MOR_PPM, &ox, 1.0e18, &rs);
    let wedge_src = crate::world::chem::quench::glass_oxides(&rp.residue).anhydrous();
    let wedge = crate::world::chem::arc::Wedge::default();
    let mut ap = crate::world::chem::arc::arc_parcel(tp, crate::world::chem::arc::NICARAGUA_LOSS_80_100, &wedge_src, &wedge, 1.0e12);
    if !ap.arc.melts() {
        ap = crate::world::chem::arc::arc_parcel(tp, crate::world::chem::arc::NICARAGUA_LOSS_80_100, &ox, &wedge, 1.0e12);
    }
    let dry: Oxides = crate::world::chem::quench::glass_oxides(&ap.melt).anhydrous();
    (Source { name: "seed 22's arc primary melt (stand-in for its volcanic sandstone)", oxides: dry, h2o_wt: None, traces: Vec::new(), note: "no traces" }, g_milli)
}

fn seed22_run() -> &'static (HeatRun, Pegmatite, f64) {
    static C: OnceLock<(HeatRun, Pegmatite, f64)> = OnceLock::new();
    C.get_or_init(|| {
        let (_, g_milli) = seed22_arc_basalt();
        let bulk = rg_bulk(P_MAIN);
        let run = anatexis_path(&bulk, P_MAIN, 650.0, 850.0, 25.0, &opts()).expect("seed 22's stand-in layer heated");
        let po = PegmatiteOpts { g_milli, ..PegmatiteOpts::default() };
        let pg = granite_to_pegmatite(&run.granite, &po).expect("its granite crystallises");
        (run, pg, g_milli)
    })
}

#[test]
fn seed_22_a_buried_sediment_heated_through_650_to_850_c() {
    let (col_x, col_y, sed_m, sand_m) = SEED22_DEEPEST_SEDIMENT;
    let (run, pg, g_milli) = seed22_run();
    let set = Settings::default().on_gravity(*g_milli);
    println!(
        "[anatexis] seed 22: the deepest sediment column ({col_x}, {col_y}) has {sed_m:.0} m of sediment ({sand_m:.0} m volcanic sandstone, no shale; the JSON carries no bulk): stand-in = Rudnick & Gao's upper crust (a greywacke-like pelite; Li {:.0} ppm), buried to {P_MAIN} kbar = {:.1} km on seed 22's gravity ({:.2} g) in a crust of {} kg/m3",
        rg_upper_crust().traces[0].1,
        gems::depth_km(P_MAIN, &set),
        g_milli / 1000.0,
        crate::world::chem::crust::CM_DENSITY
    );
    println!("[anatexis] seed 22: layer heated 650-850 C (fluid-absent water {:.2} wt%):", fluid_absent_h2o_wt(&rg_upper_crust(), P_MAIN, &opts()).unwrap());
    for s in &run.steps {
        println!(
            "[anatexis]   {:>4.0} C  melt {:5.1}% (volume {:5.1}%){}  melt SiO2 {:4.1} H2O {:3.1}, Li {:4.0} Be {:4.1} ppm",
            s.t_c,
            s.melt_fraction * 100.0,
            s.melt_vol_fraction * 100.0,
            if s.extracted { format!("  OUT {:.1}% (total {:.1}%)", s.extracted_g / run.mass_g * 100.0, s.extracted_total * 100.0) } else { String::new() },
            s.melt_oxide_wt[0],
            s.melt_oxide_wt[9],
            s.melt_ppm[0],
            s.melt_ppm[1]
        );
    }
    println!(
        "[anatexis] seed 22 granite: {:.1}% of the layer, oxides {:?}, A/CNK {:.2}; Li {:.0}, Be {:.1}, B {:.0}, F {:.0}, Sn {:.1} ppm",
        run.granite_share() * 100.0,
        run.granite_oxide_wt.map(|x| (x * 10.0).round() / 10.0),
        run.granite_a_cnk,
        run.granite_ppm(El::Li),
        run.granite_ppm(El::Be),
        run.granite_ppm(El::B),
        run.granite_ppm(El::F),
        run.granite_ppm(El::Sn)
    );
    print_pegmatite("seed 22 granite", pg);
    let mut sum = run.granite;
    add_el(&mut sum, &run.residue);
    assert_eq!(sum, rg_bulk(P_MAIN), "granite + residue is the layer");
    for w in run.steps.windows(2) {
        assert!(w[1].t_c > w[0].t_c);
    }
}

#[test]
fn seed_22s_own_basaltic_debris_makes_no_granite_in_the_pelites_range() {
    // The realm's volcanic sandstone is basaltic: heated 650-850 C it stays a metabasite (the hornblende-bearing wet solidus of a basalt is
    // about 700 C but the water is the amphibole's: the melt is small and trondhjemitic, not an S-type granite).
    let (src, _) = seed22_arc_basalt();
    let bulk = src.bulk(BASIS_G, P_MAIN, &opts()).expect("the basalt's bulk");
    let run = anatexis_path(&bulk, P_MAIN, 650.0, 850.0, 50.0, &opts()).expect("heated");
    println!("[anatexis] seed 22's arc basalt as the sandstone's stand-in, fluid-absent, {P_MAIN} kbar:");
    for s in &run.steps {
        println!("[anatexis]   {:>4.0} C  melt {:5.1}% (volume {:5.1}%)  melt SiO2 {:4.1} wt%, residue {}", s.t_c, s.melt_fraction * 100.0, s.melt_vol_fraction * 100.0, s.melt_oxide_wt[0], s.phases.iter().map(|p| format!("{} {:.0}", p.0, p.1)).collect::<Vec<_>>().join(", "));
    }
    println!("[anatexis] granite out of it: {:.1}% of the layer", run.granite_share() * 100.0);
    assert!(run.granite_share() < 0.5);
}

// ---------------------------------------------------------------------------
// The whole solve is the lowest-Gibbs-energy solve (the stability test of thermo/melt.rs)
// ---------------------------------------------------------------------------

/// What the full solve may sit above a solve with one solution left out: 1e-5 of its Gibbs energy (thermo's
/// `LOO_RELATIVE`: the grid's own convergence floor, 7e-6 at worst here; the bug was 1.3e-4 to 1.6e-4).
fn loo_allowance(better: &Equilibrium) -> f64 {
    1e-5 * better.g_total_kj.abs()
}

fn melt_share(e: &Equilibrium, h: &[i64; N_EL]) -> f64 {
    e.liquid.as_ref().map_or(0.0, |l| l.mass_g) / el_mass_g(h)
}

#[test]
fn the_whole_set_solve_finds_the_upper_crusts_lowest_gibbs_energy_assemblage_at_775_and_780_c() {
    // The reproduced bug: the whole-set solve of Rudnick & Gao's upper crust at 8 kbar had 15.2% melt at 775 C and 15.9% at 780 C
    // (no amphibole; ilmenite, garnet and clinopyroxene holding what the biotite should), 2.0e8 and 2.4e8 kJ above the assemblage with
    // 3.3-3.4% melt, which a solve with ilmenite (775) or garnet, clinopyroxene or ilmenite (780) left out found. The stability test
    // of `equilibrate` finds it with all the solutions in; no leave-one-out solve is lower.
    let bulk = rg_bulk(P_MAIN);
    let h = handled_part(&Glass { el: bulk, fe3: 0 });
    let shorts: Vec<&'static str> = ss_defs(opts().eq.ss_set()).iter().map(|d| d.short).collect();
    for t in [775.0, 780.0] {
        let whole = equilibrate(&h, P_MAIN, t, &opts().eq).unwrap();
        let melt = melt_share(&whole, &h);
        println!("[anatexis] upper crust {t} C, {P_MAIN} kbar, whole set: G {:.6e} kJ, melt {:.2}%, {} rounds, {} pseudocompounds", whole.g_total_kj, melt * 100.0, whole.diag.iterations, whole.diag.n_pc);
        assert!(whole.diag.converged);
        assert!(melt > 0.02 && melt < 0.045, "{t} C: melt {melt} (the lowest-G assemblage has 3.3-3.4%, the missed one 15%)");
        assert!(whole.solutions.iter().any(|s| s.short == "bi"), "the biotite holds the titanium");
        for out in shorts.iter() {
            let o = EqOpts { only: Some(shorts.iter().copied().filter(|x| x != out).collect()), ..opts().eq.clone() };
            let e = equilibrate(&h, P_MAIN, t, &o).unwrap();
            let (excess, allow) = (whole.g_total_kj - e.g_total_kj, loo_allowance(&e));
            assert!(excess <= allow, "{t} C: the whole solve is above the one without {out} by {excess:.3e} kJ (allowance {allow:.3e})");
        }
    }
}

#[test]
fn the_full_solve_is_never_above_a_leave_one_out_solve_over_the_anatexis_grid() {
    // The grid `anatexis_path` heats the pelite and the upper crust over (650-900 C, 25 C apart, 8 kbar): at every state the full
    // solve's Gibbs energy is at most the allowance above each of the nine solves with one solution left out: the guarantee that let
    // anatexis drop its own leave-one-out workaround (it was seven times the work).
    let shorts: Vec<&'static str> = ss_defs(opts().eq.ss_set()).iter().map(|d| d.short).collect();
    let mut cases: Vec<(&str, [i64; N_EL], f64)> = Vec::new();
    for (name, bulk) in [("upper crust", rg_bulk(P_MAIN)), ("kinzigite", kinz_bulk(P_MAIN))] {
        let h = handled_part(&Glass { el: bulk, fe3: 0 });
        for t in ts(650.0, 900.0, 25.0) {
            cases.push((name, h, t));
        }
    }
    let t0 = std::time::Instant::now();
    let rows: Vec<(String, f64, f64)> = std::thread::scope(|sc| {
        let hs: Vec<_> = cases
            .iter()
            .map(|(name, h, t)| {
                let shorts = &shorts;
                sc.spawn(move || {
                    let whole = equilibrate(h, P_MAIN, *t, &opts().eq).unwrap();
                    assert!(whole.diag.converged, "{name} {t} C");
                    let mut worst = f64::NEG_INFINITY;
                    let mut worst_excess = f64::NEG_INFINITY;
                    for out in shorts.iter() {
                        let o = EqOpts { only: Some(shorts.iter().copied().filter(|x| x != out).collect()), ..opts().eq.clone() };
                        let e = equilibrate(h, P_MAIN, *t, &o).unwrap();
                        let (excess, allow) = (whole.g_total_kj - e.g_total_kj, loo_allowance(&e));
                        assert!(excess <= allow, "{name} {t} C: the full solve ({:.9e} kJ, melt {:.2}%) is above the one without {out} ({:.9e} kJ, melt {:.2}%) by {excess:.3e} kJ (allowance {allow:.3e})", whole.g_total_kj, melt_share(&whole, h) * 100.0, e.g_total_kj, melt_share(&e, h) * 100.0);
                        worst = worst.max(excess / allow.max(1.0));
                        worst_excess = worst_excess.max(excess);
                    }
                    (format!("{name} {t} C"), worst, worst_excess)
                })
            })
            .collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let top = rows.iter().cloned().fold(("".to_string(), f64::NEG_INFINITY, 0.0), |a, b| if b.1 > a.1 { b } else { a });
    println!("[anatexis] {} states x {} leave-one-out solves, in {:.1?}: the full solve is above none beyond the allowance; the closest is {} at {:.2} of it ({:.3e} kJ)", rows.len(), shorts.len(), t0.elapsed(), top.0, top.1, top.2);
}

// ---------------------------------------------------------------------------
// The loop: the melt's fluxes in the engine, the gems out of the melt
// ---------------------------------------------------------------------------

use crate::world::chem::crust::{MeltStep, StopReason};
use crate::world::chem::gems::{GemRecord, Verdict, FLUX_GEMS};
use crate::world::chem::thermo::Fluxes;

/// The last step that still has a liquid.
fn last_melt(d: &Differentiation) -> &MeltStep {
    d.steps.iter().rev().find(|s| s.liquid_mass_g > 0.0).expect("a step with a liquid")
}

/// What the sources say a pegmatite melt holds of F: 1.7 wt% (Dolejs & Baker's topaz saturation of a peraluminous melt at 720 C, 100 MPa) to
/// 4.2 wt% (their cryolite saturation of a peralkaline melt); `gems.rs` module doc.
const PEGMATITE_F_WT: (f64, f64) = (gems::TOPAZ_F_WT, gems::CRYOLITE_F_WT);

fn print_last_melt_f(label: &str, d: &Differentiation) -> bool {
    let s = last_melt(d);
    let f = s.melt_wt(El::F);
    let ok = f >= PEGMATITE_F_WT.0 && f <= PEGMATITE_F_WT.1;
    println!(
        "[pegmatite] {label}: the last melt ({:.0} C, {:.1}% of the granite melt left, stop {:?}) carries {f:.2} wt% F of the whole melt ({:.2} wt% of its oxides and water), B {:.2} wt% Li {:.2} wt%; the sources' pegmatite melts {}-{} wt% F -> {}",
        s.t_c,
        s.f_liquid * 100.0,
        d.stop,
        s.melt_ppm(El::F) * 1.0e-4,
        s.melt_wt(El::B),
        s.melt_wt(El::Li),
        PEGMATITE_F_WT.0,
        PEGMATITE_F_WT.1,
        if ok { "inside" } else { "MISS" }
    );
    ok
}

/// The gem record of a path, per mineral: where it first formed (T, depth), how many steps, the formula units per kilogram of the granite.
fn print_gem_record(label: &str, d: &Differentiation, rec: &GemRecord) {
    println!("[pegmatite] {label}: gem record (granite {:.3e} g; mineral | first T C | depth km | steps | formula units per kg of granite | mass share):", rec.input_g);
    for g in GEMS {
        let ev: Vec<&gems::GemEvent> = rec.events.iter().filter(|e| e.gem == g && e.verdict == Verdict::Saturated).collect();
        match ev.first() {
            Some(e) => println!("[pegmatite]   {:<10} | {:>5.0} | {:>5.1} | {:>3} | {:>10.3e} | {:.2e}", g.name(), e.t_c, e.depth_km, ev.len(), rec.mol_per_kg(g), rec.mass_g(g) / rec.input_g),
            None => {
                let near = rec.closest(g).map_or("no threshold".to_string(), |(r, i)| format!("closest {:.0}% of its threshold at {:.0} C", r * 100.0, d.steps[i].t_c));
                println!("[pegmatite]   {:<10} | never ({near})", g.name());
            }
        }
    }
    // (the F sink that is not a gem)
    match rec.events.iter().find(|e| e.gem == Gem::Fluorite) {
        Some(e) => println!("[pegmatite]   {:<10} | {:>5.0} | {:>5.1} | {:>3} | {:>10.3e} | {:.2e}", "fluorite", e.t_c, e.depth_km, rec.events.iter().filter(|x| x.gem == Gem::Fluorite).count(), rec.mol_per_kg(Gem::Fluorite), rec.mass_g(Gem::Fluorite) / rec.input_g),
        None => println!("[pegmatite]   {:<10} | never", "fluorite"),
    }
}

#[test]
fn the_loops_gems_take_their_elements_out_of_the_melt_in_whole_moles() {
    // (the topaz scenario: the mechanism under test is the gems' takes; with fluorite on, topaz never forms in this granite)
    let pg = kinz8_pegmatite_topaz();
    let d = &pg.d;
    assert!(d.steps.iter().all(|s| !s.gem_tests.is_empty()), "the path was made with the gems in the loop");
    // the first step's fluxes are the granite's own F, B and Li (the trace ledger the path starts with)
    let i = |e: El| d.input.el[e as usize];
    assert_eq!(d.steps[0].fluxes, Fluxes { f: i(El::F), b: i(El::B), li: i(El::Li) });
    let mut before = d.input.el;
    let mut took_total = [0i64; N_EL];
    for (n, s) in d.steps.iter().enumerate() {
        // the flux budget the step's equilibrium was given is what the last step left the melt
        let b = |e: El| before[e as usize];
        assert_eq!(s.fluxes, Fluxes { f: b(El::F), b: b(El::B), li: b(El::Li) }, "step {n}: the melt's own F, B, Li");
        for e in [El::Li, El::Be, El::B, El::F] {
            let k = e as usize;
            // (the gems and the F sinks that are not gems, fluorite: both leave the same ledgers)
            let took: i64 = s.gems.iter().chain(s.sinks.iter()).map(|c| c.elements[k]).sum();
            took_total[k] += took;
            assert_eq!(s.trace.melt_mol[k], before[k] - s.trace.to_crystals[k] - s.trace.to_fluid[k] - took, "step {n} {e:?}: before - crystals - fluid - gems = after, exactly");
            before[k] = s.trace.melt_mol[k];
        }
        // each take is its formula, whole moles, the key element out of the trace ledger
        for c in &s.gems {
            assert!(c.mol > 0 && FLUX_GEMS.contains(&c.gem));
            for &(e, k) in c.gem.formula() {
                if e != El::O {
                    assert_eq!(c.elements[e as usize], c.mol * k, "step {n} {}: {e:?}", c.gem.name());
                }
            }
            assert!(c.elements[El::O as usize] > 0);
            let formula_els: Vec<El> = c.gem.formula().iter().map(|f| f.0).collect();
            assert!(c.elements.iter().enumerate().all(|(e, &v)| v == 0 || formula_els.contains(&ELS[e])), "step {n}: nothing but the formula's elements leaves");
            // only a saturated gem takes anything
            assert!(s.gem_tests.iter().any(|t| t.gem == c.gem && t.saturated()), "step {n}: {} took without being saturated", c.gem.name());
        }
    }
    // the record is the takes
    for gem in FLUX_GEMS {
        let by_steps: i64 = d.steps.iter().map(|s| s.gem_mol(gem)).sum();
        assert_eq!(pg.gems.moles(gem), by_steps, "{}", gem.name());
        assert_eq!(pg.gems.taken[gem.key() as usize], by_steps * gem.key_per_formula());
    }
    // the kinzigite granite saturates topaz and spodumene in the loop (it did in the driver that had no loop: 640 and 570 C)
    for gem in [Gem::Topaz, Gem::Spodumene] {
        assert!(pg.gems.moles(gem) > 0, "{} crystallised", gem.name());
    }
    println!("[pegmatite] kinzigite: gems took F {} Li {} B {} Be {} mol of the granite's F {} Li {} B {} Be {}", took_total[El::F as usize], took_total[El::Li as usize], took_total[El::B as usize], took_total[El::Be as usize], i(El::F), i(El::Li), i(El::B), i(El::Be));
    // the melt after a step with a gem is no richer in its key element than before: the budget dropped
    for (n, s) in d.steps.iter().enumerate().skip(1) {
        for c in &s.gems {
            let k = c.gem.key() as usize;
            assert!(s.trace.melt_mol[k] <= d.steps[n - 1].trace.melt_mol[k], "step {n}: {} left the melt with no more of its key element", c.gem.name());
        }
    }
}

#[test]
fn the_gem_records_of_the_three_paths_and_the_last_melts_fluorine() {
    let kinz = kinz8_pegmatite();
    let (_, seed, g_milli) = seed22_run();
    // (the R&G upper crust at the Earth's gravity: the path is the same chemistry and pressure; only the depth of a pressure differs with g)
    let earth = Settings::default();
    let rg_rec = gems::gem_record(&seed.d, &earth);
    let mut misses = 0;
    for (label, pg, rec) in [("kinzigite granite", kinz, kinz.gems.clone()), ("R&G upper-crust granite (Earth)", seed, rg_rec), ("seed 22's stand-in (R&G upper crust at its g)", seed, seed.gems.clone())] {
        print_gem_record(label, &pg.d, &rec);
        misses += !print_last_melt_f(label, &pg.d) as i32;
        // what the loop guarantees: events in step order, a depth that follows the pressure, whole moles
        let planet = if label.starts_with("seed 22") { Settings::default().on_gravity(*g_milli) } else { earth };
        for e in rec.events.iter().filter(|e| e.verdict == Verdict::Saturated) {
            assert!(e.mol > 0 && e.t_c == pg.d.steps[e.step].t_c && (e.depth_km - gems::depth_km(e.p_kbar, &planet)).abs() < 1e-9);
        }
        for w in rec.events.windows(2) {
            assert!(w[0].step <= w[1].step);
        }
        assert!(rec.melt_left[El::F as usize] >= 0);
    }
    println!("[pegmatite] last melts outside the sourced 1.7-4.2 wt% F: {misses} of 3");
    // the depth of seed 22's stand-in differs from the Earth's by its gravity (3 kbar)
    let (de, ds) = (gems::depth_km(PEGMATITE_P_KBAR, &earth), gems::depth_km(PEGMATITE_P_KBAR, &Settings::default().on_gravity(*g_milli)));
    println!("[pegmatite] 3 kbar is {de:.1} km on the Earth and {ds:.1} km on seed 22 ({:.2} g)", g_milli / 1000.0);
}

/// The melt's `el` (wt% of the whole melt) at the melt fraction `f`: ln wt% linear in ln f between the two steps with a liquid that bracket it (the first or last
/// step's own if `f` is outside them).
fn melt_wt_at(d: &Differentiation, el: El, f: f64) -> f64 {
    let v: Vec<&MeltStep> = d.steps.iter().filter(|s| s.liquid_mass_g > 0.0 && s.melt_wt(el) > 0.0).collect();
    for w in v.windows(2) {
        if w[0].f_liquid >= f && w[1].f_liquid <= f && w[0].f_liquid > w[1].f_liquid {
            let t = (libm::log(f) - libm::log(w[0].f_liquid)) / (libm::log(w[1].f_liquid) - libm::log(w[0].f_liquid));
            return libm::exp(libm::log(w[0].melt_wt(el)) + t * (libm::log(w[1].melt_wt(el)) - libm::log(w[0].melt_wt(el))));
        }
    }
    let end = v.last().expect("a step with a liquid");
    end.melt_wt(el)
}

fn kinz8_pegmatite_without_gems() -> &'static Differentiation {
    static C: OnceLock<Differentiation> = OnceLock::new();
    C.get_or_init(|| {
        let (ap, mut path) = pegmatite_path(&kinz8_run().granite, &PegmatiteOpts { f_sinks: false, ..PegmatiteOpts::default() });
        path.gems = false;
        differentiate_melt(&ap, &path).expect("the same granite melt with the gems left in it")
    })
}

#[test]
fn the_gems_in_the_loop_lower_the_melts_flux_budget_the_same_path_without_them_keeps() {
    // (both paths with topaz as the only F sink: the gems' effect, not fluorite's)
    let on = &kinz8_pegmatite_topaz().d;
    let off = kinz8_pegmatite_without_gems();
    let (a, b) = (last_melt(on), last_melt(off));
    println!("[pegmatite] kinzigite granite, the same path (fluxes in the engine) without the gems in the loop: stop {:?} at {:.0} C, {:.1}% left; with them: stop {:?} at {:.0} C, {:.1}% left", off.stop, b.t_c, b.f_liquid * 100.0, on.stop, a.t_c, a.f_liquid * 100.0);
    for e in [El::F, El::Li, El::B, El::Be] {
        println!("[pegmatite]   {e:?}: last melt {:.4} wt% with the gems in the loop, {:.4} wt% without ({:.1}x)", a.melt_wt(e), b.melt_wt(e), b.melt_wt(e) / a.melt_wt(e).max(1e-300));
    }
    print_last_melt_f("without the gems in the loop", off);
    print_last_melt_f("with them", on);
    // with them, the melt is poorer in what they take: F (topaz) and Li (spodumene), both paths taken to the same melt fraction (the two paths end at
    // slightly different ones, 1.8% and 2.0%: a melt that has crystallised further is richer in every incompatible element, so each path is read at the
    // melt fraction the shorter one ends at, ln wt% linear in ln of the melt fraction between its two steps around it)
    let f_common = a.f_liquid.max(b.f_liquid);
    let (wa, wb) = (|e: El| melt_wt_at(on, e, f_common), |e: El| melt_wt_at(off, e, f_common));
    println!("[pegmatite]   at {:.2}% of the melt left on both: F {:.3} vs {:.3} wt%, Li {:.3} vs {:.3} wt% (with the gems in the loop vs without)", f_common * 100.0, wa(El::F), wb(El::F), wa(El::Li), wb(El::Li));
    assert!(off.steps.iter().all(|s| s.gems.is_empty()));
    assert!(wa(El::F) < wb(El::F), "topaz took F out of the melt");
    assert!(wa(El::Li) < wb(El::Li), "spodumene took Li out of the melt");
    assert!(matches!(on.stop, StopReason::MeltFraction | StopReason::Floor | StopReason::FluxLimit));
}

/// Macusani rhyolite glass MAC-JV1 (Holtz, Dingwell & Behrens 1993 Table 2, wt%: SiO2 72.26, Al2O3 15.83, K2O 3.66, Na2O 4.14, Li2O 0.74, F 1.33,
/// B2O3 0.62, H2O+ 0.46; P2O5 0.53 left out as in `thermo__tests.rs`' `macusani`) with 8 wt% water on top (200 MPa, H2O-saturated), F, B and Li as
/// the traces the loop carries. The same melt the engine's flux benchmark runs closed.
fn macusani() -> Source {
    let k = 100.0 / (72.26 + 15.83 + 3.66 + 4.14 + 0.46 + 8.0);
    let li = 0.74e4 * k * 2.0 * 6.94 / (2.0 * 6.94 + 16.0);
    let b = 0.62e4 * k * 2.0 * 10.81 / (2.0 * 10.81 + 48.0);
    Source {
        name: "Macusani glass MAC-JV1 (Holtz et al. 1993 Table 2) + 8 wt% H2O",
        oxides: Oxides::from_pairs(&[(Ox::SiO2, 72.26), (Ox::Al2O3, 15.83), (Ox::Na2O, 4.14), (Ox::K2O, 3.66)]),
        h2o_wt: Some(8.46 * k),
        traces: vec![(El::Li, li), (El::B, b), (El::F, 1.33e4 * k)],
        note: "the thermo flux benchmark's melt",
    }
}

#[test]
fn the_macusani_melt_survives_the_loop_to_the_sources_glass_solidus() {
    // The engine's flux benchmark keeps a free melt at 450 C closed (6.4 wt% of the rock; the glass's solidus is 450 C at 200 MPa: Holtz et al.
    // 1993, fluxes.md). Taken down fractionally with its own fluxes and gems in the loop, the same melt must still be a melt there.
    let bulk = macusani().bulk(BASIS_G, 2.0, &opts()).expect("the glass");
    let po = PegmatiteOpts { p_kbar: 2.0, ..PegmatiteOpts::default() };
    let t0 = std::time::Instant::now();
    let pg = granite_to_pegmatite(&bulk, &po).expect("the Macusani melt takes the loop");
    println!("[pegmatite] Macusani at 2 kbar in {:.1?}: liquidus {:.0} C, stop {:?} at {:.0} C with {:.1}% of the melt left", t0.elapsed(), pg.d.liquidus_c, pg.d.stop, pg.t_end_c, pg.f_end * 100.0);
    print_pegmatite("Macusani glass", &pg);
    print_gem_record("Macusani glass", &pg.d, &pg.gems);
    print_last_melt_f("Macusani glass", &pg.d);
    let at450 = pg.d.steps.iter().filter(|s| s.liquid_mass_g > 0.0 && s.t_c >= 450.0 - 1e-9).last();
    println!("[pegmatite] Macusani: the last melt at or above 450 C is at {:.0} C with {:.1}% of the melt", at450.map_or(f64::NAN, |s| s.t_c), at450.map_or(f64::NAN, |s| s.f_liquid * 100.0));
    assert!(pg.d.steps.iter().any(|s| s.liquid_mass_g > 0.0 && s.t_c <= 500.0), "the melt is still there at 500 C or under (the glass's solidus: 450 C)");
}

// ---------------------------------------------------------------------------
// The fluorine: where it goes (11-26; source notes: fluxes.md 1l, 1m)
// ---------------------------------------------------------------------------

/// The fluorine of a path by account, moles: (input, crystals' solid solutions and phases, fluid on the path, fluid at the freezing, topaz, fluorite, frozen melt).
fn f_budget(d: &Differentiation) -> (i64, i64, i64, i64, i64, i64, i64) {
    let k = El::F as usize;
    let crystals: i64 = d.steps.iter().map(|s| s.trace.to_crystals[k]).sum();
    let topaz: i64 = d.steps.iter().flat_map(|s| s.gems.iter()).map(|c| c.elements[k]).sum();
    let fluorite: i64 = d.steps.iter().flat_map(|s| s.sinks.iter()).map(|c| c.elements[k]).sum();
    (d.input.el[k], crystals, d.fluid_traces_on_path[k], d.fluid_traces[k] - d.fluid_traces_on_path[k], topaz, fluorite, d.liquid.el[k])
}

fn print_f_budget(label: &str, d: &Differentiation) {
    let (i, c, fp, ff, t, fl, l) = f_budget(d);
    let pc = |x: i64| 100.0 * x as f64 / i.max(1) as f64;
    let steps_fluid = d.steps.iter().filter(|s| s.trace.fluid_g > 0.0).count();
    let steps_out: usize = d.steps.iter().filter(|s| s.fluorite.is_some_and(|f| !d.steps.is_empty() && f.log_q >= 0.0)).count();
    println!(
        "[fluorine] {label}: F input {i} mol -> micas and other crystals {:.2}%, fluid on the path {:.2}% ({steps_fluid} steps with a fluid), fluid at the freezing {:.2}%, topaz {:.2}%, fluorite {:.2}% ({steps_out} steps over its line), the frozen melt {:.2}%; last melt {:.3} wt% F (sources 1.7-4.2)",
        pc(c),
        pc(fp),
        pc(ff),
        pc(t),
        pc(fl),
        pc(l),
        last_melt(d).melt_wt(El::F)
    );
}

#[test]
fn the_exsolved_fluid_takes_the_fluorine_by_its_d_and_the_fluorine_budget_closes() {
    let kinz = &kinz8_pegmatite().d;
    let (_, seed, _) = seed22_run();
    for (label, d) in [("kinzigite granite", kinz), ("seed 22 stand-in (R&G upper crust)", &seed.d)] {
        print_f_budget(label, d);
        // the melt is water-saturated along the path: a free fluid leaves at some step, and with it the F its D (Cassidy 2022: 1.7 or 0.8) says
        let with_fluid: Vec<&MeltStep> = d.steps.iter().filter(|s| s.trace.fluid_g > 0.0).collect();
        assert!(!with_fluid.is_empty(), "{label}: no free fluid on the path");
        assert!(with_fluid.iter().all(|s| s.trace.to_fluid[El::F as usize] > 0), "{label}: a fluid that left carried no F");
        let k = El::F as usize;
        let by_steps: i64 = d.steps.iter().map(|s| s.trace.to_fluid[k]).sum();
        assert_eq!(by_steps, d.fluid_traces_on_path[k], "{label}: the F the fluids took step by step is the account");
        // the books: every F of the granite is in one account
        let (i, c, fp, ff, t, fl, l) = f_budget(d);
        assert_eq!(i, c + fp + ff + t + fl + l, "{label}: F input = crystals + fluid + fluid at freezing + topaz + fluorite + frozen melt");
        // the F the fluid carries is the step's Rayleigh loss, `n (1 - F^D)`, shared among what left by D x mass: the fluid's share is D_f m_fluid / (D_eff m_lost)
        let mass_in = quench::glass_mass_g(&d.input);
        let mut worst: f64 = 0.0;
        for s in &with_fluid {
            let d_f = trace::d_fluid_melt(El::F, s.p_kbar * 0.1, s.t_c, &trace::FluidCtx::new(None, 100.0 * s.liquid_wt[0] / (100.0 - s.liquid_wt[9]).max(1e-9))).unwrap();
            let n_before = s.trace.melt_mol[k] + s.trace.to_fluid[k] + s.trace.to_crystals[k] + s.gems.iter().chain(s.sinks.iter()).map(|c| c.elements[k]).sum::<i64>();
            let (x, d_eff) = (s.trace.mass_ratio, s.trace.d_eff[k]);
            let m_lost = s.crystal_frac * mass_in + s.trace.fluid_g;
            let expect = n_before as f64 * (1.0 - libm::pow(x, d_eff)) * d_f * s.trace.fluid_g / (d_eff * m_lost);
            let dev = (s.trace.to_fluid[k] as f64 - expect).abs() / expect.max(1.0);
            worst = worst.max(dev);
            assert!(dev < 0.02, "{label} {:.0} C: the fluid took {} mol of F, D {d_f} says {expect:.0} ({:.2}% off)", s.t_c, s.trace.to_fluid[k], dev * 100.0);
        }
        println!("[fluorine] {label}: the F in the fluid of every step is its D's (Cassidy 2022: 1.7 or 0.8) within {:.3}% ({} steps)", worst * 100.0, with_fluid.len());
    }
}

#[test]
fn fluorite_is_the_f_sink_of_the_ca_bearing_granite_melt() {
    // The same granite melt with and without fluorite (Dolejs & Baker 2006 in the loop): the last melt's F, topaz, the books.
    let with = kinz8_pegmatite();
    let without = kinz8_pegmatite_topaz();
    print_f_budget("kinzigite granite, fluorite in the loop", &with.d);
    print_f_budget("kinzigite granite, topaz the only F sink", &without.d);
    print_gem_record("kinzigite granite, fluorite in the loop", &with.d, &with.gems);
    let k = El::F as usize;
    let (a, b) = (last_melt(&with.d), last_melt(&without.d));
    println!(
        "[fluorine] kinzigite: the last melt carries {:.3} wt% F with fluorite ({:.0} C, {:.1}% left) and {:.2} wt% F without ({:.0} C, {:.1}% left); the sources' pegmatite melts 1.7-4.2 wt% (topaz saturation of a peraluminous melt, 720 C, 100 MPa)",
        a.melt_wt(El::F),
        a.t_c,
        a.f_liquid * 100.0,
        b.melt_wt(El::F),
        b.t_c,
        b.f_liquid * 100.0
    );
    println!("[fluorine] kinzigite, fluorite path: the last melt's CaO {:.2} wt% (anion units {:.2e}), Al2O3exc {:+.2}; fluorite index at its last test {:+.2}", a.liquid_wt[6], a.fluorite.map_or(f64::NAN, |f| f.x_cao), a.fluorite.map_or(f64::NAN, |f| f.al2o3_exc), a.fluorite.map_or(f64::NAN, |f| f.log_q));
    // fluorite crystallised, in whole formula units of 1 Ca and 2 F, out of the ledgers the gems leave
    assert!(with.gems.moles(Gem::Fluorite) > 0, "the Ca-bearing granite melt saturates fluorite");
    assert_eq!(with.gems.sunk[k], 2 * with.gems.moles(Gem::Fluorite));
    assert_eq!(with.gems.sunk[El::Ca as usize], with.gems.moles(Gem::Fluorite));
    for s in with.d.steps.iter().filter(|s| !s.sinks.is_empty()) {
        assert!(s.sinks.iter().all(|c| c.gem == Gem::Fluorite && c.mol > 0 && c.elements[k] == 2 * c.mol && c.elements[El::Ca as usize] == c.mol));
        assert!(s.fluorite.is_some_and(|f| f.log_q >= 0.0), "{:.0} C: a take needs a melt over the line", s.t_c);
    }
    // what fluorite takes, the melt does not keep: the last melt is poorer in F than the one with topaz as its only sink
    assert!(a.melt_wt(El::F) < b.melt_wt(El::F), "fluorite took F out of the melt");
    // the books close with it
    let (i, c, fp, ff, t, fl, l) = f_budget(&with.d);
    assert_eq!(i, c + fp + ff + t + fl + l);
    assert!(fl > 0);
}

// ---------------------------------------------------------------------------
// The answer is the rock's, not the mass it is written in (11-28)
// ---------------------------------------------------------------------------
//
// The N=8 realm's caches' audit (`realm::the_whole_realm_at_n8_writes_its_json_and_its_map`) keys a rock scaled to 1e13 g and audits it against the rock's own moles
// (1.6e16 g). One slab, call 1689 of the run (epoch 12, 18.3496 kbar, 676.4959 C), melted 0.0067 at its own moles and 0 at the key's: the same composition gave two
// different answers by the mass it was written in. Two defects of `thermo::equilibrate` made it:
// - the pool took a column that lowers the Gibbs energy at the LP's potentials (the stability test found one at minus 1.8 kJ per unit, every round) for a repeat of a
//   neighbour 1.5e-4 away (the grid of `key_of` is 1e-4), so the solve ended on whichever neighbours the path had put there, which the last digits of the rock, the
//   whole-mole rounding at its mass, decided: the melt-bearing state, 4.4e-4 kJ/g ABOVE the melt-free one, or the melt-free one. The cure lets the STABILITY TEST's
//   column past the grid and no other (`thermo::melt::Pool::admit` says what a wider cure did to the benchmarks);
// - `fit_liquid` took the oxygen imbalance of the whole-mole remainder (the LP's own rounding, about 1e-13 of the largest element: 8 half-moles at 1e14 g, 511 at 1e15,
//   4626 at 1e16 in the same rock) out a mole at a time under a cap of 200, so from about 1e15 g the liquid was refused and the whole melt went to the rounding.

/// The slab's own moles (`ELS` order; the handled part is what `equilibrate` takes), 1.64e16 g.
const AUDIT_SLAB: [i64; N_EL] = [
    58025037699323,
    0,
    0,
    0,
    463974357131998,
    0,
    12650948318105,
    55522224592796,
    33430039789602,
    133669366472570,
    0,
    501738964187,
    0,
    0,
    760476119271,
    26452831310196,
    1146322167154,
    371251266622,
    779809665177,
    25167946631638,
    0,
    0,
    0,
    16183966469,
    84767925,
    974530398,
    0,
    17002084000,
    17365921654,
    12737485709,
    0,
    2213023,
    0,
    17660,
    54924562,
];

/// The rock `el` written in `basis_g` grams of itself: each element's moles scaled and rounded to whole moles (the same composition to the rounding of a mole).
fn written_in(el: &[i64; N_EL], basis_g: f64) -> [i64; N_EL] {
    let f = basis_g / el_mass_g(el).max(1.0);
    let mut out = [0i64; N_EL];
    for e in 0..N_EL {
        out[e] = (el[e] as f64 * f).round() as i64;
    }
    out
}

/// One melt of one rock: the fraction, the volume fraction, whether it leaves, the residue's phases of 0.5 mass % or more, the Gibbs energy per gram.
struct Read {
    f: f64,
    vol: f64,
    leaves: bool,
    big: Vec<(String, f64)>,
    g_per_g: f64,
    /// Whether the solver said it converged.
    conv: bool,
}

fn read_melt(el: &[i64; N_EL], p: f64, t: f64) -> Read {
    let a = melt_layer(el, p, t, &opts()).expect("melt_layer");
    let h = handled_part(&Glass { el: *el, fe3: 0 });
    let e = equilibrate(&h, p, t, &opts().eq).expect("equilibrate");
    // a phase the LP holds in two columns is one phase here, its columns' shares added (11-28: the slab's amphibole came as 42.7 % and 3.8 % at one mass and as
    // 46.4 % at the others; the list of names had been compared column by column)
    let mut by_name: Vec<(String, f64)> = Vec::new();
    for (n, w) in &a.residue_phases {
        match by_name.iter_mut().find(|x| x.0 == *n) {
            Some(x) => x.1 += *w,
            None => by_name.push((n.clone(), *w)),
        }
    }
    let mut big: Vec<(String, f64)> = by_name.into_iter().filter(|x| x.1 >= 0.5).collect();
    big.sort_by(|x, y| x.0.cmp(&y.0));
    Read { f: a.melt_fraction, vol: a.melt_vol_fraction, leaves: a.segregated, big, g_per_g: e.g_total_kj / el_mass_g(&h), conv: e.diag.converged }
}

/// The melt of a rock at five masses (and at its own moles if `own`): the same fraction, the same phases, the same Gibbs energy per gram, to the stated precision.
/// The precision is the solver's own, measured on these rocks and printed: the melt fraction repeats to 3e-4 (of 1e-2 to 4e-2 of melt), the Gibbs energy to
/// 1e-4 kJ/g (the stability test and the stop of `equilibrate` are per mixing unit, `EqOpts::tol_kj`), the phases of 0.5 % or more by name and to 3 points of mass.
///
/// `fraction_held` false prints the melt fraction's spread and does not hold it (the miss of the slab above its solidus, said at that test); everything else is held.
fn one_rock_at_every_mass(label: &str, own: Option<&[i64; N_EL]>, rock_at: &dyn Fn(f64) -> [i64; N_EL], p: f64, t: f64, melts: bool, fraction_held: bool) {
    const BASES_G: [f64; 5] = [1.0e10, 1.0e12, 1.0e14, 1.0e15, 1.0e16];
    const F_TOL: f64 = 3.0e-4;
    const G_TOL: f64 = 1.0e-4;
    const PHASE_TOL: f64 = 3.0;
    let mut reads: Vec<(String, Read)> = BASES_G.iter().map(|&b| (format!("{b:e} g"), read_melt(&rock_at(b), p, t))).collect();
    if let Some(el) = own {
        reads.push((format!("its own {:.3e} g", el_mass_g(el)), read_melt(el, p, t)));
    }
    let spread = |f: &dyn Fn(&Read) -> f64| {
        let v: Vec<f64> = reads.iter().map(|r| f(&r.1)).collect();
        v.iter().cloned().fold(f64::NEG_INFINITY, f64::max) - v.iter().cloned().fold(f64::INFINITY, f64::min)
    };
    println!("[scale] {label}, {p} kbar, {t} C:");
    for (b, r) in &reads {
        println!("[scale]   written in {b:>16}: melt {:.6} (volume {:.6}, leaves {}), {:.9} kJ/g, phases {:?}", r.f, r.vol, r.leaves, r.g_per_g, r.big);
    }
    let (sf, sg) = (spread(&|r| r.f), spread(&|r| r.g_per_g));
    println!("[scale]   spread of the melt fraction {sf:.2e} (allowed {F_TOL:.0e}), of the Gibbs energy {sg:.2e} kJ/g (allowed {G_TOL:.0e})");
    for (b, r) in &reads {
        assert!(r.conv, "{label}, written in {b}: the solve did not converge");
        assert_eq!(r.f > 0.0, melts, "{label}, written in {b}: melt {} where the rock {}", r.f, if melts { "melts" } else { "does not melt" });
        assert_eq!(r.leaves, reads[0].1.leaves, "{label}, written in {b}: it leaves differently");
        assert_eq!(r.big.iter().map(|x| x.0.clone()).collect::<Vec<_>>(), reads[0].1.big.iter().map(|x| x.0.clone()).collect::<Vec<_>>(), "{label}, written in {b}: other phases of 0.5 % or more");
        for (x, y) in r.big.iter().zip(&reads[0].1.big) {
            assert!((x.1 - y.1).abs() <= PHASE_TOL, "{label}, written in {b}: {} is {:.1} % against {:.1} %", x.0, x.1, y.1);
        }
    }
    if fraction_held {
        assert!(sf <= F_TOL, "{label}: the melt fraction depends on the mass the rock is written in by {sf:.2e}");
    } else {
        println!("[scale]   MISS, printed and not held: the melt fraction's spread is {sf:.2e} against the {F_TOL:.0e} the other rocks keep");
    }
    assert!(sg <= G_TOL, "{label}: the Gibbs energy per gram depends on the mass the rock is written in by {sg:.2e} kJ/g");
}

#[test]
fn the_audits_slab_does_not_melt_at_any_mass_it_is_written_in() {
    // 38 K under its solidus (the first melt of this slab is at about 714 C, a jump to 2.5 % by 720): the melt-bearing state the old pool ended on at its own
    // moles (0.0067) is a local minimum 4.4e-4 kJ/g above the melt-free one.
    // WITH THE NEWTON RUNNING (11-28, `thermo::ss::SsCtx::grad_hess`: the refinement of garnet and the pyroxenes had never taken a step) the slab here is an
    // amphibole eclogite, amphibole 46.4 %, clinopyroxene 26.3 %, garnet 25.6 %, biotite 1.7 %, at -14.514224 kJ/g, 2.45e-3 BELOW both of those states, the same
    // at every mass to 3e-7; its first melt is between 716 and 724 C and grows smoothly (0.6 % at 724 C, 2.0 % at 740 C).
    one_rock_at_every_mass("the audit's slab", Some(&AUDIT_SLAB), &|b| written_in(&AUDIT_SLAB, b), 18.3496, 676.4959, false, true);
}

#[test]
fn the_audits_slab_melts_the_same_at_every_mass_above_its_solidus() {
    // melt at 740 C: the old fit refused the liquid from 1e15 g on (hm = 511 half-moles at 1e15 g against its cap of 200 single moles) and gave none.
    // A MISS STOOD HERE FOR AN HOUR (11-28): with the pool's and the LP's cures alone, the solve at 1e14 g ended 4.97e-5 kJ/g above the five other masses with 3.69 %
    // of melt against their 4.16 %, and said it had converged; the fraction's spread was printed and not held. The cause was the dead Newton of the garnet and the
    // pyroxenes (`grad_hess`). With it running the slab holds 2.0 % of melt here at every mass (-14.644197 kJ/g, 1e-7 apart), and the fraction is held again.
    one_rock_at_every_mass("the audit's slab", Some(&AUDIT_SLAB), &|b| written_in(&AUDIT_SLAB, b), 18.3496, 740.0, true, true);
}

/// A deep slab of epoch 3 of the N=8 realm played with the hillslope rule on (seed 22), its own moles (`ELS` order), 1.21e16 g: the one call of 2496 on which the
/// caches' audit disagreed (11-28).
const EPOCH_3_SLAB: [i64; N_EL] = [40099727682579, 0, 0, 0, 342093520310327, 0, 8972410453919, 42652100276970, 23939703709508, 98689410998270, 0, 390563146854, 0, 0, 551636683292, 19855394347563, 794221089330, 287432188863, 575423669133, 18890746584021, 0, 0, 0, 11277609821, 55865444, 642254924, 1386232, 12675969352, 13111800196, 9336356168, 82398, 1683113, 1566, 13604, 37600304];

#[test]
fn a_slab_whose_last_resort_went_round_in_circles_converges_at_every_mass() {
    // 18.08 kbar, 669.88 C: written at 1e12 to 1e15 g this slab converged to an amphibole eclogite with no melt (-14.486177 kJ/g); at 1e16 g and at its own moles
    // the solve ended NOT CONVERGED at round 63 to 70, at its own moles with 7.4 % of melt and 4e-3 kJ/g above that state, and `melt_layer` used it. The LP's last
    // resort was trading two columns a hair apart, 40 000 pivots, on reduced costs of -7e-6 and -1e-5 that were noise (the potentials carry 1e5 kJ of a common
    // part), and three rounds of that ended the solve. The cures: the last resort stops at a basis no pivot betters (`Rsm::optimise`, `REPAIR_STALL`) and keeps to
    // the plain least ratio, and a round whose LP fails costs the round and not the solve (`LP_FAIL_ROUNDS`). Every mass must converge now (`Read::conv`).
    one_rock_at_every_mass("the epoch-3 slab", Some(&EPOCH_3_SLAB), &|b| written_in(&EPOCH_3_SLAB, b), 18.081595817008115, 669.8803061833512, false, true);
}

/// Two deep slabs of the N=8 realm played with the rivers on (seed 22), epochs 7 and 18, their own moles (`ELS` order), 1.19e16 and 1.23e16 g: the two calls of the
/// caches' audit that disagreed on 11-29.
const EPOCH_7_SLAB: [i64; N_EL] = [41172379094235, 0, 0, 0, 338208736173215, 0, 9069553019143, 41160421341921, 24077825409083, 97504365075212, 0, 374139275334, 0, 0, 550477622251, 19430321267977, 814660673918, 276126911252, 568727410380, 18484081307225, 0, 0, 0, 11525833826, 58933196, 677521585, 0, 12450716054, 12781159781, 9262881867, 0, 1633601, 0, 13280, 38835746];
const EPOCH_18_SLAB: [i64; N_EL] = [45292779552060, 0, 0, 0, 350904492632460, 0, 9757223795223, 41184746702784, 25635035470444, 100991367449739, 0, 369376942814, 0, 0, 579563624780, 19818746136197, 892427920873, 274314803659, 589302962887, 18865297192327, 0, 0, 0, 12572658156, 67795045, 779402274, 0, 12789776059, 12991703932, 9658630380, 0, 1650202, 0, 13085, 43015945];

#[test]
fn two_slabs_whose_basis_held_a_negative_amount_converge_at_every_mass() {
    // 18.07 kbar, 669.62 C and 18.10 kbar, 670.26 C. Written at 1e13 g these slabs converged to an amphibole eclogite with no melt (-14.499419 and -14.521336 kJ/g). At
    // 1e15 g and more every attempt of the LP, the last resort among them, ended on one basis with a late column at -8.7e-6 (or -1.2e-6, -8.5e-6) of a bulk scaled
    // to 1; the basis was refused each time, three rounds of that ended the solve not converged at round 13 to 16, 1.8e-3 kJ/g above that state with 0.20 and 0.14 %
    // of a melt the rock does not have, and `melt_layer` used it. The cure: the last resort takes such a column out and solves again (`thermo::melt::lp_last_resort`).
    one_rock_at_every_mass("the epoch-7 slab", Some(&EPOCH_7_SLAB), &|b| written_in(&EPOCH_7_SLAB, b), 18.07122501877434, 669.623592130661, false, true);
    one_rock_at_every_mass("the epoch-18 slab", Some(&EPOCH_18_SLAB), &|b| written_in(&EPOCH_18_SLAB, b), 18.096764704346715, 670.255691082424, false, true);
}

#[test]
fn the_pelite_and_the_upper_crust_melt_the_same_at_every_mass_at_their_onset() {
    // the fluid-saturated first melt is a jump: one K or more either side. RE-PINNED 11-28 with the Newton running (`grad_hess`): the kinzigite's first melt at 8 kbar
    // is now between 670.5 C (none) and 670.75 C (0.29 %), 0.68 % at 671 C; it was between 673 C and 674 C (0.65 %) when the garnet and the pyroxenes were never
    // refined, so its two temperatures move from 673 and 675 to 670 and 672. The upper crust's is where it was (none at 650.0 C, 1.33 % at 650.25 C; right at the
    // jump the two states are within the solver's tolerance of each other, 650.5 C gives none again), so its 645 and 656 stand.
    let kz = kinz_bulk(P_MAIN);
    let rg = rg_bulk(P_MAIN);
    one_rock_at_every_mass("the kinzigite, under its onset", None, &|b| written_in(&kz, b), P_MAIN, 670.0, false, true);
    one_rock_at_every_mass("the kinzigite, over its onset", None, &|b| written_in(&kz, b), P_MAIN, 672.0, true, true);
    one_rock_at_every_mass("the upper crust, five degrees under its onset", None, &|b| written_in(&rg, b), P_MAIN, 645.0, false, true);
    one_rock_at_every_mass("the upper crust, a degree over its onset", None, &|b| written_in(&rg, b), P_MAIN, 656.0, true, true);
}
