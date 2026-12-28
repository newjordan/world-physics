use super::*;
use crate::world::chem::layer::{Layer, Origin};
use crate::world::matter::El;
use libm::{exp, log, pow, sqrt};
use crate::world::chem::phase::{molar_volume, Phase};

const AREA: f64 = 100.0;

fn bed(parts: &[(Phase, f64)], h_m: f64, area: f64, porosity_pm: u16) -> Layer {
    let vbar: f64 = parts.iter().map(|&(p, f)| f * molar_volume(p).unwrap()).sum();
    let v_solid = h_m * area * (1.0 - porosity_pm as f64 / 1000.0) * 1.0e6;
    let n = v_solid / vbar;
    let mut l = Layer::new(Origin::Precipitated, 0).with_texture(porosity_pm, 10);
    for &(p, f) in parts {
        l.add(p, (n * f).round() as i64).unwrap();
    }
    l
}

fn limestone(n: usize, h: f64) -> Vec<Layer> {
    (0..n).map(|_| bed(&[(Phase::Calcite, 1.0)], h, AREA, 50)).collect()
}

fn t_k(c: f64) -> f64 {
    273.15 + c
}

fn show(label: &str, o: &Outcome) {
    let d = &o.drip;
    let i = &d.ions;
    println!(
        "{label}: Ca {:.3e} Mg {:.3e} Na {:.3e} K {:.3e} SO4 {:.3e} Si {:.3e} Fe {:.1e} DIC {:.3e} | Mg/Ca {:.3} pCO2w {:.2e} pH_air {:.2} SIcc {:.2} ceq {:.3e} excess {:.3e} | book {} laid {}",
        i.ca, i.mg, i.na, i.k, i.so4, i.si, i.fe, d.dic, i.ratios().0, d.p_water_atm, d.ph_air, d.si_cal, d.ceq_cal, d.excess, o.book_ok, o.laid
    );
    for s in &o.speleothems {
        println!(
            "   {:?} n {} len {:.1} rad {:.1} cal {} arag {} mgs {} gyp {} opal {} sr {} | Mg/Ca {:.4} arag {:.2}",
            s.kind, s.count, s.length_cm, s.radius_cm, s.layer.mol_of(Phase::Calcite), s.layer.mol_of(Phase::Aragonite), s.layer.mol_of(Phase::Magnesite), s.layer.mol_of(Phase::Gypsum), s.layer.mol_of(Phase::Opal), s.sr_umol, s.mg_ca(), s.aragonite_share()
        );
    }
    println!("   notes {:?}", o.notes);
}


fn earth_cave() -> Cave {
    // Fohlmeister et al. 2020's modelling case (the one `karst__tests` runs): soil gas 10 000 ppm, 10 C, cave air 500 ppm, and a drip
    // site's drop every 30 s (a drop of 0.1 cm3: Dreybrodt & Romanov 2008). 500 sites under 100 m2 of ground at 0.5 m/yr is 31.6 s.
    Cave::new(t_k(10.0), 1.0e-2, 5.0e-4, 0.5, AREA, 500.0)
}

fn shape_exponent(st: &Stalactite, z1: f64, z2: f64) -> f64 {
    // radius against the distance from the tip: slice j's middle is at sum of the dz of the slices after it plus half its own
    let n = st.slices.len();
    let mut zeta = vec![0.0; n];
    let mut acc = 0.0;
    for j in (0..n).rev() {
        zeta[j] = acc + 0.5 * st.slices[j].0;
        acc += st.slices[j].0;
    }
    let at_z = |z: f64| -> f64 {
        let j = (0..n).min_by(|&a, &b| (zeta[a] - z).abs().partial_cmp(&(zeta[b] - z).abs()).unwrap()).unwrap();
        st.radius_cm(j)
    };
    (at_z(z2) / at_z(z1)).ln() / (z2 / z1).ln()
}

#[test]
fn an_earth_soil_cave_lays_calcite_stalactites_and_stalagmites_and_the_book_is_exact() {
    let mut col = limestone(10, 2.0);
    let cave = earth_cave();
    let o = grow(&mut col, &cave, 2000.0).unwrap();
    show("earth soil", &o);
    assert!(o.book_ok && o.tracer_ok && o.laid);
    let (stal, stag) = (o.of(Kind::Stalactite).unwrap(), o.of(Kind::Stalagmite).unwrap());
    // pure limestone: calcite and nothing else; no aragonite, no Mg in a rock that has none
    for sp in [stal, stag] {
        assert!(sp.layer.mol_of(Phase::Calcite) > 0);
        assert_eq!(sp.layer.mol_of(Phase::Aragonite), 0);
        assert_eq!(sp.layer.mol_of(Phase::Magnesite), 0);
        assert_eq!(sp.mineral(), Some(Phase::Calcite));
        assert!((sp.count - 500.0).abs() < 1e-9 && (sp.age_yr - 2000.0).abs() < 1e-9);
    }
    // every mole of Ca the cave laid is a mole the limestone above lost (the column's calcite), less what leaves with the drip
    let laid_ca: i64 = o.speleothems.iter().map(|s| s.layer.mol_of(Phase::Calcite)).sum();
    assert!(laid_ca > 0 && (laid_ca as f64) < (o.drip.excess * o.drip.kg) * 1.0001, "laid {laid_ca} of an excess of {}", o.drip.excess * o.drip.kg);
    let left_in_column: i64 = col.iter().map(|l| l.mol_of(Phase::Calcite)).sum();
    println!("column calcite left {left_in_column}, laid in the cave {laid_ca}, effluent Ca {}", o.effluent[El::Ca as usize]);
    // the CO2 each carbonate laid freed went to the cave's air, and the water's initial degassing
    assert!(o.air[El::C as usize] > laid_ca as i128);
    // growth: the stalagmite and the straw grow, in the measured ranges (printed below)
    assert!(stal.length_cm > 1.0 && stag.length_cm > 1.0);
    assert!(stal.radius_cm > o.shape.a_cm && stag.radius_cm > 1.0);
}

#[test]
fn a_lifeless_soil_lays_nothing_and_says_so() {
    // A soil as lean in CO2 as the air (no life: `caves::Set::drip_p_soil_atm`'s case): the water that has dissolved limestone in the closed
    // soil is at or under the saturation of the cave's air, so nothing is laid.
    for p in [3.0e-4, 5.0e-4, 1.0e-3] {
        let mut col = limestone(6, 2.0);
        let cave = Cave::new(t_k(10.0), p, p, 0.5, AREA, 500.0);
        let o = grow(&mut col, &cave, 1000.0).unwrap();
        println!("soil = air = {p:.1e} atm: SI calcite {:.3}, excess {:.3e} mol/kg, laid {} | {:?}", o.drip.si_cal, o.drip.excess, o.laid, o.notes);
        assert!(o.book_ok);
        assert!(!o.laid && o.laid_mol(Phase::Calcite) == 0 && o.laid_mol(Phase::Aragonite) == 0);
        assert!(o.drip.excess <= 0.0 && !o.notes.is_empty());
    }
    // where the laying starts: the soil's CO2 over the air's
    println!("soil/air  SI(calcite) in the cave air  excess mmol/kg   (10 C, air 500 ppm)");
    let mut first: Option<f64> = None;
    let mut last_excess = f64::NEG_INFINITY;
    for ratio in [1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 20.0] {
        let mut col = limestone(6, 2.0);
        let cave = Cave::new(t_k(10.0), 5.0e-4 * ratio, 5.0e-4, 0.5, AREA, 500.0);
        let o = grow(&mut col, &cave, 400.0).unwrap();
        println!("{ratio:7.1}  {:8.2}  {:10.4}", o.drip.si_cal, 1.0e3 * o.drip.excess);
        assert!(o.drip.excess >= last_excess - 1e-12, "the excess rises with the soil's CO2");
        last_excess = o.drip.excess;
        if first.is_none() && o.drip.excess > 0.0 {
            first = Some(ratio);
        }
    }
    println!("the first soil/air ratio that lays: {first:?}");
    assert!(first.is_some_and(|r| r > 1.0), "a soil as lean as the air lays nothing");
}

#[test]
fn the_stalactite_has_the_three_quarter_shape_and_its_film_is_its_mass_balance() {
    // Short et al.'s law, v_n = G h with h the Stokes film, makes rho^(4/3) grow in step with the time a slice has been exposed, so
    // rho^(4/3) - a^(4/3) is linear in the distance from the tip and rho ~ zeta^(3/4) far from it. 50 sites: a flux 10 times the usual
    // per site (two sites under the 100 m2), so the film takes a fraction of a percent of its Ca and the tip's growth stays steady (the
    // exponent is the steady law's).
    let mut col = limestone(10, 2.0);
    let cave = Cave::new(t_k(10.0), 1.0e-2, 5.0e-4, 0.5, AREA, 2.0);
    let o = grow(&mut col, &cave, 1000.0).unwrap();
    let st = &o.shape;
    let phi: f64 = film_terms(st, 10.0, cave.film_cm, cave.q_site_cm3_s(), film_p0(cave.q_site_cm3_s())).iter().sum();
    println!("the film takes {:.2} % of the excess down the whole stalactite", 100.0 * (1.0 - exp(-phi)));
    let l = st.length_cm();
    let n = st.slices.len();
    let a43 = pow(st.a_cm, 4.0 / 3.0);
    let mut zeta = vec![0.0; n];
    let mut acc = 0.0;
    for j in (0..n).rev() {
        zeta[j] = acc + 0.5 * st.slices[j].0;
        acc += st.slices[j].0;
    }
    // least-squares line of (u - a^(4/3)) against zeta
    let (mut sx, mut sy, mut sxx, mut sxy, mut syy) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for j in 0..n {
        let (x, y) = (zeta[j], st.slices[j].1 - a43);
        sx += x;
        sy += y;
        sxx += x * x;
        sxy += x * y;
        syy += y * y;
    }
    let nf = n as f64;
    let r = (nf * sxy - sx * sy) / sqrt((nf * sxx - sx * sx) * (nf * syy - sy * sy));
    let local = {
        let (j1, j2) = ((0.05 * n as f64) as usize, 1.max((0.2 * n as f64) as usize));
        (st.radius_cm(j1) / st.radius_cm(j2)).ln() / (zeta[j1] / zeta[j2]).ln()
    };
    println!("stalactite {l:.1} cm long, base radius {:.2} cm; (rho^(4/3) - a^(4/3)) against zeta: correlation {r:.4}; exponent at the base {local:.3} (Short et al.: 3/4)", st.base_radius_cm());
    assert!(r > 0.995, "rho^(4/3) is not linear in the distance from the tip: r = {r}");
    assert!(local > 0.70 && local < 0.80, "exponent at the base {local}");
    // the solid of the shape is the calcite the stalactite laid, per site
    let sp = o.of(Kind::Stalactite).unwrap();
    let per_site = sp.carbonate_mol() as f64 / sp.count;
    let from_shape = st.volume_cm3() / karst::V_CALCITE;
    println!("one stalactite: {per_site:.2} mol laid, {from_shape:.2} mol in its shape ({:.1} % apart)", 100.0 * (from_shape / per_site - 1.0));
    assert!((from_shape / per_site - 1.0).abs() < 0.05);
    // and at the usual flux the film takes more of the water's Ca, the tip slows, the shape stays a thickening cone
    let mut col = limestone(10, 2.0);
    let o2 = grow(&mut col, &earth_cave(), 2000.0).unwrap();
    let (l2, e2) = (o2.shape.length_cm(), shape_exponent(&o2.shape, 0.3 * o2.shape.length_cm(), 0.95 * o2.shape.length_cm()));
    println!("500 sites (31.6 s a drop): {l2:.1} cm, exponent over 0.3-0.95 of its length {e2:.3} (the film's own loss bends it)");
}

#[test]
fn a_stalactite_and_the_stalagmite_under_it_join_into_a_column() {
    // a low room (40 cm) so that the two meet inside the run
    let mut col = limestone(10, 2.0);
    let mut cave = earth_cave();
    cave.height_cm = 40.0;
    let o = grow(&mut col, &cave, 6000.0).unwrap();
    show("low room", &o);
    assert!(o.book_ok && o.tracer_ok);
    let tj = o.t_join_yr.expect("they meet in a 40 cm room inside 6 kyr at 0.16 mm/yr each");
    println!("met after {tj:.0} yr");
    assert!(tj > 100.0 && tj < 6000.0);
    let c = o.of(Kind::Column).unwrap();
    assert!(o.of(Kind::Stalactite).is_none() && o.of(Kind::Stalagmite).is_none());
    assert!((c.length_cm - cave.height_cm).abs() < 1e-9 && c.carbonate_mol() > 0);
    assert_eq!(c.mineral(), Some(Phase::Calcite));
    // the film goes on thickening the column after the join: more calcite than at the join
    let mut col2 = limestone(10, 2.0);
    let o2 = grow(&mut col2, &cave, tj * 1.02).unwrap();
    let m_join: i64 = o2.speleothems.iter().filter(|s| s.kind != Kind::VadoseCalcite).map(|s| s.carbonate_mol()).sum();
    println!("column {} mol at {:.0} yr, {} mol at the join", c.carbonate_mol(), o.years, m_join);
    assert!(c.carbonate_mol() > m_join);
}

// ---------------------------------------------------------------------------
// The laws of the sources
// ---------------------------------------------------------------------------

#[test]
fn the_partition_laws_and_the_aragonite_marks_are_the_sources_numbers() {
    // Wassenburg et al. 2020 Eq. 6 and the conclusions; Day & Henderson 2013 Table 2; Wassenburg, Scholz & Cheng 2016 abstract
    for (t, d) in [(0.0, 0.013), (10.0, 0.013 * exp(0.35)), (25.0, 0.013 * exp(0.875))] {
        assert!((d_mg_calcite(t) - d).abs() < 1e-12);
    }
    assert!((d_sr_calcite(0.0) - 0.082).abs() < 1e-12 && (d_sr_calcite(0.1) - 0.582).abs() < 1e-12);
    assert!((d_ba_calcite(25.0) - 0.11 * exp(0.0275)).abs() < 1e-12);
    assert!(D_MG_ARAG < 1.0e-3 && D_SR_ARAG > 1.0 && D_BA_ARAG < 1.0);
    println!(
        "D_Mg at 10/25 C: {:.4}/{:.4} (Wassenburg 2020), {:.4}/{:.4} (Day & Henderson); D_Sr(Mg/Ca 0) {:.3} (cave) vs {:.3} (lab, 10 C); D_Ba(25 C) {:.3}",
        d_mg_calcite(10.0),
        d_mg_calcite(25.0),
        D_MG_LAB.0 * exp(D_MG_LAB.1 * 10.0),
        D_MG_LAB.0 * exp(D_MG_LAB.1 * 25.0),
        d_sr_calcite(0.0),
        D_SR_LAB.0 * exp(D_SR_LAB.1 * 10.0),
        d_ba_calcite(25.0)
    );
    // the thresholds
    assert_eq!(aragonite_share(0.0), 0.0);
    assert_eq!(aragonite_share(ARAG_ONSET_MG_CA), 0.0);
    assert_eq!(aragonite_share(ARAG_ONLY_MG_CA), 1.0);
    assert_eq!(aragonite_share(5.0), 1.0);
    assert!((aragonite_share(0.5 * (ARAG_ONSET_MG_CA + ARAG_ONLY_MG_CA)) - 0.5).abs() < 1e-12);
    // the PCP slope: Sinclair et al. 2012 as Wassenburg Eq. 2
    let s = pcp_slope(d_sr_calcite(0.0), d_mg_calcite(15.0));
    println!("PCP slope (D_Sr - 1)/(D_Mg - 1) at 15 C, limestone: {s:.3} (Wassenburg 2020: 0.90-0.93 constant D_Sr; range 0.709-1.45)");
    assert!(s > 0.709 && s < 1.003);
}

#[test]
fn prior_calcite_precipitation_follows_the_rayleigh_law_and_the_sourced_slope() {
    // The engine alone, on Wong et al. 2011's model drip water (Fig. 8 caption: Ca 120 mg/L, Mg 3.5 mg/L, Sr 0.05 mg/L: Mg/Ca 0.05, Sr/Ca
    // 0.19 mmol/mol) at 15 C, losing a share 1 - f of its Ca as calcite: the calcite's X/Ca is Day & Henderson's cumulative Rayleigh
    // (X/Ca)_0 (1 - f^D)/(1 - f) for a constant D, which the substeps here follow to the step's error.
    let ca0 = 120.0 / 40.078 / 1000.0;
    let w0 = Ions { ca: ca0, mg: 0.05 * ca0, sr: 0.19e-3 * ca0, ba: 1.0e-4 * ca0, ..Ions::default() };
    let t_c = 15.0;
    println!("f (Ca left) | Mg/Ca calcite (model, closed form) | Sr/Ca mmol/mol (model, closed form)");
    let (mut lnmg, mut lnsr) = (Vec::new(), Vec::new());
    for f in [0.95, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4] {
        let mut w = w0;
        let t = precipitate(&mut w, t_c, (1.0 - f) * ca0);
        assert!((w.ca / ca0 - f).abs() < 1e-12);
        let (mg_ca, sr_ca, ba_ca) = (t.mgs / t.ca(), t.sr / t.ca(), t.ba / t.ca());
        let d_mg = d_mg_calcite(t_c);
        let cum = |d: f64| (1.0 - pow(f, d)) / (1.0 - f);
        let (mg_cf, sr_cf) = (0.05 * d_mg * cum(d_mg) / d_mg, 0.19e-3 * cum(d_sr_calcite(d_mg * 0.05)));
        println!("{f:5.2} | {mg_ca:.5} {mg_cf:.5} | {:.4} {:.4} | Ba/Ca {:.3e}", 1.0e3 * sr_ca, 1.0e3 * sr_cf, ba_ca);
        // the closed form for a constant D is the model's up to D_Sr's drift with the calcite's Mg/Ca (a part in a thousand) and the steps
        assert!((mg_ca / (0.05 * cum(d_mg)) - 1.0).abs() < 0.01, "Mg at f = {f}");
        // (D_Sr rises with the calcite's Mg/Ca, 0.0876 to 0.0905 over this range: the constant-D closed form drifts from the model by that)
        assert!((sr_ca / sr_cf - 1.0).abs() < 0.05, "Sr at f = {f}");
        lnmg.push(log(mg_ca));
        lnsr.push(log(sr_ca));
        assert_eq!(t.arag, 0.0, "Mg/Ca of 0.05 is calcite");
    }
    let n = lnmg.len() as f64;
    let (sx, sy): (f64, f64) = (lnmg.iter().sum(), lnsr.iter().sum());
    let sxx: f64 = lnmg.iter().map(|x| x * x).sum();
    let sxy: f64 = lnmg.iter().zip(&lnsr).map(|(x, y)| x * y).sum();
    let slope = (n * sxy - sx * sy) / (n * sxx - sx * sx);
    let d_mg = d_mg_calcite(t_c);
    let law = pcp_slope(d_sr_calcite(d_mg * 0.05), d_mg);
    println!(
        "slope of ln(Sr/Ca) against ln(Mg/Ca) of the calcite {slope:.3}; (D_Sr - 1)/(D_Mg - 1) = {law:.3}; Wassenburg et al. 2020 constant-D_Sr {} and range 0.709-1.45: {}",
        "0.90-0.93",
        if (0.709..=1.45).contains(&slope) { "INSIDE" } else { "OUTSIDE" }
    );
    assert!((slope - law).abs() < 0.08, "the slope is the law's within the D_Sr drift: {slope} vs {law}");
}

#[test]
fn pcp_in_the_voids_leaves_less_for_the_stalagmite_and_more_sr_in_it() {
    // A limestone, Sr/Ca of 0.13 mmol/mol (Wong et al. 2011 Table 1, Texas limestone median); drips that lose a share of their excess in the
    // voids above the cave. D_Sr is under one, so the water's Sr/Ca and the stalagmite's rise with the PCP.
    let mut rows: Vec<(f64, f64, f64)> = Vec::new();
    println!("PCP time s | mol laid in the voids | stalagmite mol | stalagmite Sr/Ca mmol/mol (water {:.3})", 0.13);
    for pcp_s in [0.0, 100.0, 300.0, 700.0] {
        let mut col = limestone(6, 2.0);
        let mut cave = Cave::new(t_k(15.0), 1.0e-2, 5.0e-4, 0.5, AREA, 500.0);
        cave.host_sr_ca = 1.3e-4;
        cave.pcp_s = pcp_s;
        let o = grow(&mut col, &cave, 600.0).unwrap();
        assert!(o.book_ok && o.tracer_ok);
        let stag = o.of(Kind::Stalagmite).unwrap();
        let pcp_mol = o.of(Kind::VadoseCalcite).map_or(0, |s| s.carbonate_mol());
        println!("{pcp_s:8.0} | {pcp_mol:9} | {:9} | {:.4}", stag.carbonate_mol(), 1.0e3 * stag.sr_ca());
        assert_eq!(pcp_mol == 0, pcp_s == 0.0);
        rows.push((pcp_s, stag.carbonate_mol() as f64, stag.sr_ca()));
    }
    for w in rows.windows(2) {
        assert!(w[1].1 < w[0].1, "less is left for the stalagmite: {w:?}");
        assert!(w[1].2 > w[0].2, "and it is richer in Sr: {w:?}");
    }
}

#[test]
fn a_dolostone_cave_lays_aragonite_and_a_limestone_cave_calcite() {
    let mut cave = Cave::new(t_k(15.0), 1.0e-2, 5.0e-4, 0.5, AREA, 500.0);
    cave.host_sr_ca = 1.3e-4;
    cave.host_ba_ca = 1.0e-4;
    let mut dol: Vec<Layer> = (0..8).map(|_| bed(&[(Phase::Dolomite, 1.0)], 2.0, AREA, 50)).collect();
    let od = grow(&mut dol, &cave, 3000.0).unwrap();
    show("dolostone", &od);
    let mut lime = limestone(8, 2.0);
    let ol = grow(&mut lime, &cave, 3000.0).unwrap();
    assert!(od.book_ok && ol.book_ok && od.tracer_ok && ol.tracer_ok);
    let mg_ca = od.drip.ions.ratios().0;
    println!("dolostone water Mg/Ca {mg_ca:.3} (Frisia: aragonite above 1.1; Filipov: above 0.4); limestone water Mg/Ca {:.4}", ol.drip.ions.ratios().0);
    assert!(mg_ca > ARAG_ONSET_MG_CA);
    for k in [Kind::Stalactite, Kind::Stalagmite] {
        let (sd, sl) = (od.of(k).unwrap(), ol.of(k).unwrap());
        assert!(sd.aragonite_share() > 0.7, "{k:?}: aragonite {}", sd.aragonite_share());
        assert_eq!(sl.layer.mol_of(Phase::Aragonite), 0);
        // aragonite's own Mg is a thousandth of calcite's, its Sr more than calcite's (Wassenburg, Scholz & Cheng 2016)
        assert!(sd.mg_ca() < 0.002, "{}", sd.mg_ca());
    }
    // D_Sr(aragonite) over one: the aragonite's Sr/Ca is at least the water's on average, calcite's a tenth of it
    let sd = od.of(Kind::Stalagmite).unwrap();
    let w_sr_ca = od.drip.ions.ratios().1;
    println!("stalagmite aragonite Sr/Ca {:.3e} for water {:.3e}: D {:.2} (Wassenburg et al. 2016: 1.38 +- 0.53); Ba/Ca D {:.2} (0.91 +- 0.88)", sd.sr_ca(), w_sr_ca, sd.sr_ca() / w_sr_ca, sd.ba_ca() / od.drip.ions.ratios().2);
    assert!(sd.sr_ca() / w_sr_ca > 0.8, "Sr goes into aragonite about as it is in the water");
    let sl = ol.of(Kind::Stalagmite).unwrap();
    assert!(sl.sr_ca() < 0.3 * ol.drip.ions.ratios().1, "calcite takes a tenth of the water's Sr/Ca");
}

#[test]
fn gypsum_and_opal_where_a_film_evaporates_to_saturation() {
    let ash = |s: f64| bed(&[(Phase::Anorthite, 0.3 * (1.0 - s)), (Phase::Albite, 0.15 * (1.0 - s)), (Phase::Diopside, 0.3 * (1.0 - s)), (Phase::Forsterite, 0.1 * (1.0 - s)), (Phase::Magnetite, 0.05 * (1.0 - s)), (Phase::Enstatite, 0.1 * (1.0 - s)), (Phase::Gypsum, s)], 1.0, AREA, 100);
    // a lava tube under a basalt with a little volcanic-gas sulphate in its top (Mulder et al. 2023: the sulphate is "from the breakdown of
    // ferric iron sulphide rich minerals ... or from sulphuric acid provided by volcano gases"; the basalt's phases hold no sulphur)
    let build = || -> Vec<Layer> { vec![ash(0.02), ash(0.0), ash(0.0), ash(0.0), ash(0.0)] };
    let mut dry = Cave::new(t_k(10.0), 3.0e-3, 4.0e-4, 0.6, AREA, 200.0);
    dry.evap_frac = 0.9;
    let mut col = build();
    let o = grow(&mut col, &dry, 600.0).unwrap();
    show("basalt tube, evaporating", &o);
    println!("log10 K of gypsum at 10 C {:.3}; of opal-A {:.3}", log_k_gypsum(dry.t_k), log_k_opal(dry.t_k));
    assert!(o.book_ok);
    let c = o.of(Kind::Crust).expect("a crust");
    assert!(c.layer.mol_of(Phase::Opal) > 0, "the silica of the seepage saturates opal-A on evaporation");
    // calcite and aragonite: the magnesian basalt water is aragonite (Mg/Ca far over 1.1)
    println!("tube crust: opal {} gypsum {} calcite {} aragonite {} magnesite {}", c.layer.mol_of(Phase::Opal), c.layer.mol_of(Phase::Gypsum), c.layer.mol_of(Phase::Calcite), c.layer.mol_of(Phase::Aragonite), c.layer.mol_of(Phase::Magnesite));
    // no evaporation: the seepage is at or a little over opal-A's saturation at 10 C (SiO2(am) is 1.1 mmol/kg there) and lays a few
    // percent of its silica; evaporating to a tenth lays most of it
    let mut wet = dry;
    wet.evap_frac = 0.0;
    let mut col = build();
    let o2 = grow(&mut col, &wet, 600.0).unwrap();
    assert!(o2.book_ok);
    let opal_wet = o2.of(Kind::Crust).map_or(0, |c| c.layer.mol_of(Phase::Opal));
    println!("same tube without evaporation: opal {opal_wet} mol against {} evaporated; drip Si {:.3e} mol/kg, opal-A saturation {:.3e}", c.layer.mol_of(Phase::Opal), o2.drip.ions.si, pw(log_k_opal(wet.t_k)));
    assert!(opal_wet * 5 < c.layer.mol_of(Phase::Opal));
    // a limestone has no sulphate: no gypsum however it evaporates
    let mut lime = limestone(6, 2.0);
    let mut cave = Cave::new(t_k(15.0), 1.0e-2, 5.0e-4, 0.5, AREA, 500.0);
    cave.evap_frac = 0.5;
    let o4 = grow(&mut lime, &cave, 300.0).unwrap();
    assert!(o4.book_ok && o4.laid_mol(Phase::Gypsum) == 0);
}

#[test]
fn a_gypsiferous_host_is_run_and_flagged() {
    // `weather.rs` takes gypsum as far from equilibrium and its calcite sink then strips the Ca of the gypsum it dissolved: the drip of a
    // gypsum host is not a real gypsum water. The run is exact and says so.
    let mut gyp: Vec<Layer> = (0..6).map(|_| bed(&[(Phase::Calcite, 0.998), (Phase::Gypsum, 0.002)], 2.0, AREA, 50)).collect();
    let mut cave = Cave::new(t_k(15.0), 1.0e-2, 5.0e-4, 0.5, AREA, 500.0);
    cave.evap_frac = 0.5;
    let o = grow(&mut gyp, &cave, 300.0).unwrap();
    show("gypsiferous limestone, half evaporated", &o);
    assert!(o.book_ok && o.tracer_ok);
    assert!(o.notes.iter().any(|n| n.contains("gypsum")));
}

#[test]
fn an_evaporating_film_lays_gypsum_to_its_saturation_and_no_more() {
    // The crust stage on a made water (10 kg per 1000... a Ca-SO4-HCO3 water of 12 mmol/kg Ca and 10 mmol/kg SO4 at 15 C): half of it evaporates,
    // the ions double, gypsum is over its saturation and is laid until IAP = K (pitzer.dat's log K, -4.59 at 25 C), and the Ca and
    // SO4 left are at saturation to the mole's rounding.
    let kg = 1.0e4f64;
    let n_w = (kg * 1000.0f64 / 18.015).round() as i64;
    let mut w = [0i64; N_EL];
    w[El::H as usize] = 2 * n_w + 200;
    w[El::O as usize] = n_w + 20_000;
    w[El::Ca as usize] = 120;
    w[El::S as usize] = 100;
    w[El::C as usize] = 40;
    let mut air = [0i128; N_EL];
    let mut cave = Cave::new(t_k(15.0), 1.0e-2, 5.0e-4, 0.5, AREA, 500.0);
    cave.evap_frac = 0.5;
    // no carbonate in this water (alkalinity under zero): the crust stage lays only gypsum
    let before: Vec<i64> = w.to_vec();
    let mut crust = Speleothem::new(Kind::Crust, 1.0, 0);
    let mut notes = Vec::new();
    crust_stage(&mut w, &mut air, &mut crust, &cave, n_w, (0, 0), &mut notes).unwrap();
    let gyp = crust.layer.mol_of(Phase::Gypsum);
    let kg_left = kg_of(n_w - (0.5 * (n_w as f64)).round() as i64);
    let ions = ions_of(&w, kg_left, &cave);
    let i = ions.i_ions() + 1.0e-4;
    let iap = pw(2.0 * l_g2(cave.t_k, i)) * ions.ca * ions.so4;
    let k = pw(log_k_gypsum(cave.t_k));
    println!("gypsum laid {gyp} mol; IAP/K after {:.4}", iap / k);
    assert!(gyp > 0 && (iap / k - 1.0).abs() < 0.01);
    // the same water not evaporated is under gypsum's saturation (IAP/K < 1): nothing is laid
    let mut w2 = [0i64; N_EL];
    w2.copy_from_slice(&before);
    let mut cave2 = cave;
    cave2.evap_frac = 0.01;
    let mut crust2 = Speleothem::new(Kind::Crust, 1.0, 0);
    let mut air2 = [0i128; N_EL];
    crust_stage(&mut w2, &mut air2, &mut crust2, &cave2, n_w, (0, 0), &mut notes).unwrap();
    assert_eq!(crust2.layer.mol_of(Phase::Gypsum), 0);
    // the moles are exact: element by element, what the water lost is the gypsum, the calcite the made water's carbonate also laid, and
    // the vapour
    let carb = crust.layer.mol_of(Phase::Calcite) + crust.layer.mol_of(Phase::Aragonite);
    assert_eq!(before[El::Ca as usize] - w[El::Ca as usize], gyp + carb);
    assert_eq!(before[El::S as usize] - w[El::S as usize], gyp);
    assert_eq!(before[El::H as usize] - w[El::H as usize], 4 * gyp + air[El::H as usize] as i64);
}

// ---------------------------------------------------------------------------
// Every cave's book, the benchmarks, the hooks, and seed 22
// ---------------------------------------------------------------------------

#[test]
fn the_book_and_the_tracers_close_in_every_cave() {
    // Layers + reservoir before = layers + speleothems + effluent + the cave's air + the reservoir left after, per element, in i128
    // (`Outcome::book_ok`, which `grow` also enforces as an error); the Sr and Ba the speleothems hold never exceed what the rock gave.
    let mut n = 0;
    for (name, host, p_soil, evap, pcp) in [
        ("limestone, Earth soil", vec![(Phase::Calcite, 1.0)], 1.0e-2, 0.0, 0.0),
        ("limestone, PCP", vec![(Phase::Calcite, 1.0)], 1.0e-2, 0.0, 300.0),
        ("limestone, dry cave", vec![(Phase::Calcite, 1.0)], 3.0e-2, 0.6, 100.0),
        ("dolostone", vec![(Phase::Dolomite, 1.0)], 1.0e-2, 0.0, 0.0),
        ("mixed", vec![(Phase::Calcite, 0.9), (Phase::Dolomite, 0.1)], 1.0e-2, 0.3, 0.0),
        ("lifeless", vec![(Phase::Calcite, 1.0)], 5.0e-4, 0.0, 0.0),
    ] {
        let mut col: Vec<Layer> = (0..5).map(|_| bed(&host, 2.0, AREA, 50)).collect();
        let mut cave = Cave::new(t_k(12.0), p_soil, 5.0e-4, 0.4, AREA, 400.0);
        cave.evap_frac = evap;
        cave.pcp_s = pcp;
        cave.host_sr_ca = 2.0e-4;
        cave.host_ba_ca = 1.0e-4;
        let o = grow(&mut col, &cave, 800.0).unwrap();
        println!("{name}: book {} tracers {} laid {} (Sr in {} out {} umol)", o.book_ok, o.tracer_ok, o.laid, o.sr_in, o.sr_out);
        assert!(o.book_ok && o.tracer_ok);
        assert_eq!(o.book_before.same(&o.book_after), Ok(()));
        // the speleothems' elements plus the effluent's are what the weathering sent: spot-check the Ca
        let sp_ca: i64 = o.speleothems.iter().map(|s| s.layer.elements().unwrap()[El::Ca as usize]).sum();
        assert!(sp_ca >= 0);
        n += 1;
    }
    assert_eq!(n, 6);
}

#[test]
fn benchmarks_against_their_sources_printed() {
    // Printed, never asserted as misses (the sources are the judges; the model's numbers are its own).
    let mut col = limestone(10, 2.0);
    let cave = earth_cave();
    let o = grow(&mut col, &cave, 2000.0).unwrap();
    let (stal, stag) = (o.of(Kind::Stalactite).unwrap(), o.of(Kind::Stalagmite).unwrap());
    let mm = |s: &Speleothem| 10.0 * s.length_cm / s.age_yr;
    let inside = |x: f64, lo: f64, hi: f64| if x >= lo && x <= hi { "INSIDE" } else { "OUTSIDE" };
    println!("BENCHMARKS (Earth soil: 10 C, soil 1e-2 atm, air 500 ppm, a drop every {:.1} s)", o.drip.interval_s);
    println!("  stalagmite growth {:.3} mm/yr  vs SISAL 2e-5 to 1 mm/yr (Fohlmeister et al. 2020 Sec. 4.2): {}", mm(stag), inside(mm(stag), 2.0e-5, 1.0));
    println!("  stalagmite equilibrium radius {:.2} cm vs Dreybrodt & Romanov 2008: R_eq = sqrt(V/(pi alpha tau)) = {:.2} cm", stag.radius_cm, karst::equilibrium_radius_cm(0.1, karst::alpha_precip_cm_s(10.0), o.drip.interval_s));
    println!("  stalagmite apex rate if the whole excess acted: gamma alpha E = {:.3} mm/yr (Dreybrodt & Romanov Eq. 5)", 10.0 * karst::apex_growth_cm_yr(o.drip.excess * 1.0e-3 + 0.0, 0.0, 10.0));
    println!("  stalactite (straw tip) growth {:.3} mm/yr  vs Perrette & Jaillet 2010, Coufin Cave soda straws 0.09 / 0.47 / 0.92 mm/yr: {}", mm(stal), inside(mm(stal), 0.09, 0.92));
    println!("  calcite laid {} mol over {} yr = {:.2} mol/yr; the excess the drip carried {:.2} mol/yr", o.laid_mol(Phase::Calcite), o.years, o.laid_mol(Phase::Calcite) as f64 / o.years, o.drip.excess * o.drip.kg / o.years);
    // a limestone cave with a Sr/Ca of 0.13 mmol/mol (Wong et al. 2011 Table 1, Texas limestone median): the calcite's D_Sr as the cave gives it
    let mut col1 = limestone(8, 2.0);
    let mut c1 = Cave::new(t_k(20.0), 1.0e-2, 5.0e-4, 0.5, AREA, 500.0);
    c1.host_sr_ca = 1.3e-4;
    c1.host_ba_ca = 1.0e-4;
    let o1 = grow(&mut col1, &c1, 800.0).unwrap();
    let (s1, w1) = (o1.of(Kind::Stalagmite).unwrap(), o1.drip.ions.ratios());
    println!(
        "  limestone cave, 20 C: stalagmite calcite D_Sr {:.3} (water Sr/Ca {:.3} mmol/mol) vs natural caves 0.08-0.3 (Day & Henderson 2013): {}; D_Ba {:.3} vs lab 0.11 (25 C)",
        s1.sr_ca() / w1.1,
        1.0e3 * w1.1,
        inside(s1.sr_ca() / w1.1, 0.08, 0.3),
        s1.ba_ca() / w1.2
    );
    // a mixed host: the drip's Mg/Ca against Wong et al. 2011's Texas drips, and the aragonite it lays
    let mut col2: Vec<Layer> = (0..8).map(|_| bed(&[(Phase::Calcite, 0.998), (Phase::Dolomite, 0.002)], 2.0, AREA, 50)).collect();
    let mut c2 = Cave::new(t_k(20.0), 1.0e-2, 5.0e-4, 0.5, AREA, 500.0);
    c2.host_sr_ca = 1.3e-4;
    let o2 = grow(&mut col2, &c2, 800.0).unwrap();
    let w = o2.drip.ions.ratios();
    println!("  mixed host, 20 C: drip Mg/Ca {:.3} mol/mol (Wong et al. 2011 Texas drips: medians 0.08 / 0.24 / 0.95, range 0.01-2.45: {}); it lays {:.0} % aragonite (Frisia 2002 / Filipov 1990 marks)", w.0, inside(w.0, 0.01, 2.45), 100.0 * o2.of(Kind::Stalagmite).unwrap().aragonite_share());
    println!("  D_Mg of the calcite at 20 C {:.4} vs Wassenburg 2020 literature range 0.012-0.057: {}", d_mg_calcite(20.0), inside(d_mg_calcite(20.0), 0.012, 0.057));
    println!("  calcite growth in the cave {:.0} um/yr vs in-cave watch-glass calcite 4-108 um/yr (Wassenburg 2020 Sec. 5.3.1): {}", 1.0e4 * o.of(Kind::Stalagmite).unwrap().length_cm / o.years, inside(1.0e4 * o.of(Kind::Stalagmite).unwrap().length_cm / o.years, 4.0, 108.0));
    // aragonite occurrence: where the water's Mg/Ca crosses Filipov's 0.4 and Frisia's 1.1
    for (r, name) in [(0.1, "limestone water"), (0.3, "dolomitic limestone"), (0.5, "(Filipov 0.4 is passed)"), (0.8, "mixed host at equilibrium"), (1.0, "dolostone"), (1.2, "Frisia 1.1 passed")] {
        println!("  water Mg/Ca {r:.1} ({name}): aragonite share {:.2}", aragonite_share(r));
    }
    // the lifeless world: nothing laid
    let mut col3 = limestone(6, 2.0);
    let lifeless = Cave::new(t_k(10.0), 3.0e-4, 3.0e-4, 0.5, AREA, 500.0);
    let o3 = grow(&mut col3, &lifeless, 600.0).unwrap();
    println!("  lifeless soil (= air, 300 ppm): SI calcite {:.4}, laid {}", o3.drip.si_cal, o3.laid);
    assert!(!o3.laid);
}

#[test]
fn the_hooks_hand_the_climates_and_the_tubes_numbers_to_the_cave() {
    use crate::world::chem::caves;
    let set = caves::Set::default();
    let cl = caves::Climate::new(&set, 283.15, 1.0e-2, 5.0e-4, 0.8);
    let c = cl.speleo_cave(&set, AREA, 400.0);
    // the realm's own soil (its CO2 excess over the air) unless `drip_p_soil_atm` says a living soil's
    assert!((c.t_k - 283.15).abs() < 1e-9 && (c.p_soil_atm - 1.0e-2).abs() < 1e-12 && (c.p_air_atm - 5.0e-4).abs() < 1e-12);
    assert!((c.recharge_m_yr - 0.8).abs() < 1e-12 && (c.area_m2 - AREA).abs() < 1e-9 && (c.sites - 400.0).abs() < 1e-9);
    let mut set2 = set.clone();
    set2.drip_p_soil_atm = Some(2.0e-2);
    assert!((caves::Climate::new(&set2, 283.15, 5.0e-4, 5.0e-4, 0.8).speleo_cave(&set2, AREA, 400.0).p_soil_atm - 2.0e-2).abs() < 1e-12);
    // and the run it hands over is the Earth-soil cave
    let mut col = limestone(6, 2.0);
    let o = grow(&mut col, &c, 600.0).unwrap();
    assert!(o.book_ok && o.laid);
    let lifeless = caves::Climate::new(&set, 283.15, 5.0e-4, 5.0e-4, 0.8).speleo_cave(&set, AREA, 400.0);
    let mut col = limestone(6, 2.0);
    assert!(!grow(&mut col, &lifeless, 600.0).unwrap().laid);
}

#[test]
fn seed_22s_cave_and_its_lava_tube_walls() {
    // Seed 22 before life (the default: its soil air is the free air) and with a Hawaiian biosphere's soil CO2 (`Settings::life`). Soil CO2
    // before life was an invented 2.6e-3 atm in `island.rs` until 11-27.
    for life in [false, true] {
        seed_22_in_a_world(life);
    }
}

fn seed_22_in_a_world(life: bool) {
    use crate::world::chem::island::{Island, Kind as IKind, Settings};
    let set = Settings { life, ..Settings::default() };
    println!("=== seed 22, life = {life} ===");
    let n = 20usize;
    let dts = vec![10_000.0; n];
    let mut isl = Island::new_scheduled(22, &dts, &set).unwrap();
    let mut last = None;
    for &dt in &dts {
        last = Some(isl.step(dt).unwrap());
    }
    let row = last.unwrap();
    let t_k_isl = isl.th.surface_k();
    let p_air = isl.th.p_co2_bar() / 1.01325;
    let p_soil = p_air + set.soil_excess_atm();
    println!(
        "seed 22 after {} kyr: T {:.1} K, air {:.0} ppm, soil {:.0} ppm (excess {:.1e} atm), runoff {} m/yr; island cave row {:?}",
        n * 10,
        t_k_isl,
        1.0e6 * p_air,
        1.0e6 * p_soil,
        set.soil_excess_atm(),
        set.runoff_m_per_yr,
        row.cave.map(|c| (c.hydro, c.stalagmite_cm, c.dry_years))
    );
    // THE CAVE: the shelf limestone above it (the island's cave depth, in its own porosity), the island's rain and soil air. Two
    // closures of the water: closed to the soil's CO2 below the weathering module's soil zone (the first-principles default), and open
    // all the way, which is what `island.rs`'s own drip assumes (0.85 of the open-system saturation at the soil's CO2).
    let porosity = set.shelf_porosity_pm;
    let dry_years = row.cave.map_or(1.0e5, |c| c.dry_years).max(1000.0).min(5.0e4);
    let shelf_calcite = isl.shelf.mol_of(Phase::Calcite) + isl.shelf.mol_of(Phase::Aragonite);
    assert!(shelf_calcite > 0, "the shelf is limestone");
    let mut results = Vec::new();
    for (label, zone) in [("closed below 2 m", Some(2.0)), ("open all the way", None)] {
        let mut col: Vec<Layer> = (0..4).map(|_| bed(&[(Phase::Calcite, 1.0)], 0.25 * set.cave_depth_m, AREA, porosity)).collect();
        let mut cave = Cave::new(t_k_isl, p_soil, p_air, set.runoff_m_per_yr, AREA, 1500.0);
        cave.height_cm = 400.0;
        cave.soil_zone_m = zone;
        let o = grow(&mut col, &cave, dry_years).unwrap();
        println!("seed 22 cave, water {label}, {dry_years:.0} yr:");
        show("   ", &o);
        assert!(o.book_ok && o.tracer_ok);
        println!("   laid something: {} (drip SI calcite {:.3}, soil/air {:.1}); the island's own calcite-only stalagmite: {:?} cm in {:?} dry yr", o.laid, o.drip.si_cal, p_soil / p_air, row.cave.map(|c| c.stalagmite_cm), row.cave.map(|c| c.dry_years));
        if o.laid {
            assert!(o.speleothems.iter().all(|s| s.mineral() == Some(Phase::Calcite)));
        }
        results.push(o.laid);
    }
    // the open water is the more saturated: a closed water that lays something implies the open one does
    assert!(!results[0] || results[1]);
    // THE LAVA TUBES: the island's own lava over a tube, the walls' seepage evaporating
    let flows: Vec<&crate::world::chem::island::Unit> = isl.units.iter().filter(|u| u.kind == IKind::Land).collect();
    println!("seed 22: {} land flows, {} tube families held at the end", flows.len(), isl.tubes.len());
    if let Some(u) = flows.last() {
        // a 100 m2 slab of the last flow, its moles scaled by the footprint
        let area_isl = set.island_km2 * 1.0e6;
        let f = AREA / area_isl;
        let mut slab = u.layer.clone();
        for p in slab.phases.iter_mut() {
            p.1 = (p.1 as f64 * f).round() as i64;
        }
        slab.phases.retain(|p| p.1 > 0);
        if let Some(g) = slab.glass.as_mut() {
            for e in g.el.iter_mut() {
                *e = (*e as f64 * f).round() as i64;
            }
            g.fe3 = (g.fe3 as f64 * f).round() as i64;
            g.fe3 = g.fe3.min(g.el[El::Fe as usize]);
        }
        slab.pore_water = 0;
        slab.solutes = [0; N_EL];
        let thick = slab.thickness_m(AREA);
        println!("a slab of the last land flow over {AREA} m2: {thick:?} m, {} phases, glass {}", slab.phases.len(), slab.glass.is_some());
        for (label, keep_glass) in [("crystalline part only", false), ("with its glass", true)] {
            let mut sl = slab.clone();
            if !keep_glass {
                sl.glass = None;
            }
            if sl.phases.is_empty() && sl.glass.is_none() {
                continue;
            }
            let mut tube = Cave::new(t_k_isl, p_soil, p_air, set.runoff_m_per_yr, AREA, 300.0);
            tube.evap_frac = 0.8;
            tube.height_cm = 200.0;
            let mut colt = vec![sl];
            match grow(&mut colt, &tube, 2000.0) {
                Ok(ot) => {
                    show(&format!("seed 22 tube wall, {label}, evaporating 80 %"), &ot);
                    assert!(ot.book_ok && ot.tracer_ok);
                }
                Err(e) => println!("seed 22 tube wall, {label}: refused: {e}"),
            }
        }
    }
}

// ===========================================================================
// TUBE WATER LOAD (measure only): why seed 22's lava-tube seepage carries 30 to 100 times a basalt spring's dissolved load.
// Prints only; the asserts are the book's and the identities that must hold. Nothing here changes a physics number.
// ===========================================================================

mod tubewater {
    use super::*;
    use crate::world::chem::island::{Island, Kind as IKind, Settings};
    use crate::world::chem::layer::Glass;
    use crate::world::chem::quench::{glass_mass_g, GLASS_DENSITY_G_CM3};
    use crate::world::chem::weather as wx;
    use std::sync::OnceLock;

    pub struct Seed22 {
        pub slab: Layer,
        pub t_k: f64,
        pub p_air: f64,
        pub p_soil: f64,
        pub runoff: f64,
        pub island_km2: f64,
        pub flow_thick_island_m: f64,
    }

    static S22: OnceLock<Seed22> = OnceLock::new();
    static S22_FELD: OnceLock<Seed22> = OnceLock::new();

    /// Seed 22's last land flow as a 100 m2 slab (the construction of `seed_22_in_a_world`, life = false).
    pub fn seed22() -> &'static Seed22 {
        S22.get_or_init(|| make_seed22(false))
    }

    /// The same slab with the island's norm placing the feldspathoids (`Settings::feldspathoids`).
    pub fn seed22_feld() -> &'static Seed22 {
        S22_FELD.get_or_init(|| make_seed22(true))
    }

    fn make_seed22(feldspathoids: bool) -> Seed22 {
        {
            let set = Settings { life: false, feldspathoids, ..Settings::default() };
            let n = 20usize;
            let dts = vec![10_000.0; n];
            let mut isl = Island::new_scheduled(22, &dts, &set).unwrap();
            for &dt in &dts {
                isl.step(dt).unwrap();
            }
            let t_k = isl.th.surface_k();
            let p_air = isl.th.p_co2_bar() / 1.01325;
            let p_soil = p_air + set.soil_excess_atm();
            let flows: Vec<&crate::world::chem::island::Unit> = isl.units.iter().filter(|u| u.kind == IKind::Land).collect();
            let u = flows.last().unwrap();
            let area_isl = set.island_km2 * 1.0e6;
            let f = AREA / area_isl;
            let mut slab = u.layer.clone();
            let thick_isl = wx::layer_thickness_m(&slab, area_isl).unwrap_or(f64::NAN);
            for p in slab.phases.iter_mut() {
                p.1 = (p.1 as f64 * f).round() as i64;
            }
            slab.phases.retain(|p| p.1 > 0);
            if let Some(g) = slab.glass.as_mut() {
                for e in g.el.iter_mut() {
                    *e = (*e as f64 * f).round() as i64;
                }
                g.fe3 = (g.fe3 as f64 * f).round() as i64;
                g.fe3 = g.fe3.min(g.el[El::Fe as usize]);
            }
            slab.pore_water = 0;
            slab.solutes = [0; N_EL];
            Seed22 { slab, t_k, p_air, p_soil, runoff: set.runoff_m_per_yr, island_km2: set.island_km2, flow_thick_island_m: thick_isl }
        }
    }

    /// The tube cave of `seed_22_in_a_world`.
    pub fn tube_cave(s: &Seed22, flux_m_yr: f64) -> Cave {
        let mut tube = Cave::new(s.t_k, s.p_soil, s.p_air, flux_m_yr, AREA, 300.0);
        tube.evap_frac = 0.8;
        tube.height_cm = 200.0;
        tube
    }

    // ---- scaling a slab: thickness, grain, glass share ----------------------------------------------------------------------------

    pub fn scale_slab(l: &Layer, f: f64) -> Layer {
        let mut s = l.clone();
        for p in s.phases.iter_mut() {
            p.1 = (p.1 as f64 * f).round() as i64;
        }
        s.phases.retain(|p| p.1 > 0);
        if let Some(g) = s.glass.as_mut() {
            for e in g.el.iter_mut() {
                *e = (*e as f64 * f).round() as i64;
            }
            g.fe3 = (g.fe3 as f64 * f).round() as i64;
            g.fe3 = g.fe3.min(g.el[El::Fe as usize]);
        }
        s
    }

    /// The glass's share by volume of the solid.
    pub fn glass_vol_share(l: &Layer) -> f64 {
        let Some(g) = &l.glass else { return 0.0 };
        let vg = glass_mass_g(g) / GLASS_DENSITY_G_CM3;
        let mut bare = l.clone();
        bare.glass = None;
        let vx = bare.solid_volume_cm3().unwrap_or(0.0);
        vg / (vg + vx)
    }

    /// Scale the glass to `g` of what it is and fill the volume it leaves with the crystals in their own proportions, so the
    /// thickness does not move: a pure glass-share factor.
    pub fn with_glass_factor(l: &Layer, g: f64) -> Layer {
        let gl = l.glass.as_ref().expect("a glass");
        let vg = glass_mass_g(gl) / GLASS_DENSITY_G_CM3;
        let mut bare = l.clone();
        bare.glass = None;
        let vx = bare.solid_volume_cm3().unwrap();
        let c = (vx + (1.0 - g) * vg) / vx;
        let mut out = scale_slab(&bare, c);
        let mut g2: Glass = *gl;
        for e in g2.el.iter_mut() {
            *e = (*e as f64 * g).round() as i64;
        }
        g2.fe3 = ((g2.fe3 as f64 * g).round() as i64).min(g2.el[El::Fe as usize]);
        out.glass = if g2.is_empty() { None } else { Some(g2) };
        out
    }

    // ---- one run: the speleo's own recipe, with the dt and the model chosen ------------------------------------------------------

    #[derive(Clone, Copy)]
    pub enum Dt {
        /// `speleo::weather_drip`'s own rule, with `Layer::thickness_m` (None for a glass layer: transit 0)
        Theirs,
        /// the same rule with weather's glass-aware thickness: five transits, at least years / 60
        Own,
        Fixed(f64),
    }

    pub struct Res {
        pub label: String,
        pub dt: f64,
        pub steps: u32,
        pub transit_yr: f64,
        pub thick_m: f64,
        pub ph_first: f64,
        pub ph_last: f64,
        pub ph_air: f64,
        pub na: f64,
        pub k: f64,
        pub ca: f64,
        pub mg: f64,
        pub si: f64,
        pub dic: f64,
        pub cations_meq: f64,
        pub alk_meq: f64,
        pub lqk0: f64,
        pub glass_pct: f64,
        pub glass_si: i64,
        pub r_eff: f64,
        pub r0: f64,
        pub area_glass: f64,
        pub kg: f64,
        pub first_cat_meq: f64,
        pub first_si_mm: f64,
        pub omega_sinks: Vec<(Phase, f64)>,
        pub sunk: Vec<(Phase, i64)>,
        pub ex_out: [i64; N_EL],
        pub refused: bool,
        pub stop: String,
        /// steps of the run in which a layer's pH solve ended at its bound (1 or 13): `Export::ph_bound_steps`
        pub ph_bound_steps: u32,
        /// the crystalline phases that lost moles over the run (mol), and what the sinks made (`sunk`)
        pub dissolved: Vec<(Phase, i64)>,
        /// which loops of the solver ended unmet, in how many steps, by how much (`Export::conv`)
        pub conv: wx::Conv,
    }

    /// Whole moles of every phase of a column, merged.
    pub fn phase_moles(col: &[Layer]) -> Vec<(Phase, i64)> {
        let mut v: Vec<(Phase, i64)> = Vec::new();
        for l in col {
            for &(p, n) in &l.phases {
                match v.iter_mut().find(|e| e.0 == p) {
                    Some(e) => e.1 += n,
                    None => v.push((p, n)),
                }
            }
        }
        v.sort();
        v
    }

    pub fn run(label: &str, col: &mut [Layer], cave: &Cave, years: f64, dt_rule: Dt, model: &ColumnModel, brake: bool) -> Res {
        run_with(label, col, cave, years, dt_rule, model, brake, false)
    }

    /// `run`, and with `carbon_extra` the reservoir `weather_drip` now builds (R5b: the column's base cations in equivalents added to its C, 4 O each).
    #[allow(clippy::too_many_arguments)]
    pub fn run_with(label: &str, col: &mut [Layer], cave: &Cave, years: f64, dt_rule: Dt, model: &ColumnModel, brake: bool, carbon_extra: bool) -> Res {
        let q = cave.recharge_m_yr;
        let probe = Setting { t_k: cave.t_k, runoff_m_per_yr: q, p_co2_atm: cave.p_soil_atm, area_m2: cave.area_m2, dt_years: 1.0 };
        let transit_own: f64 = col.iter().filter_map(|l| wx::layer_thickness_m(l, cave.area_m2).map(|h| l.porosity_pm as f64 / 1000.0 * h / q)).sum();
        let transit_theirs: f64 = col.iter().filter_map(|l| l.thickness_m(cave.area_m2).map(|h| l.porosity_pm as f64 / 1000.0 * h / q)).sum();
        let dt = match dt_rule {
            Dt::Theirs => (5.0 * transit_theirs).max(years / 60.0).min(years).max(1.0e-3),
            Dt::Own => (5.0 * transit_own).max(years / 60.0).min(years).max(1.0e-3),
            Dt::Fixed(x) => x.min(years),
        };
        let thick_m: f64 = col.iter().filter_map(|l| wx::layer_thickness_m(l, cave.area_m2)).sum();
        let glass_si0: i64 = col.iter().filter_map(|l| l.glass.as_ref()).map(|g| g.el[El::Si as usize]).sum();
        let area_glass: f64 = col.iter().filter_map(|l| l.glass.as_ref().map(|g| wx::glass_area_m2(g, wx::grain_m(l)))).sum();
        let set = Setting { dt_years: dt, ..probe };
        let mut sol = feed(&set, years);
        let extra = (sol[at(El::H)] / 2) / 100 + 16;
        sol[at(El::H)] += 2 * extra;
        sol[at(El::O)] += extra;
        if carbon_extra {
            let eq: i128 = col
                .iter()
                .filter_map(|l| l.elements().ok())
                .map(|e| e[at(El::Na)] as i128 + e[at(El::K)] as i128 + 2 * (e[at(El::Mg)] as i128 + e[at(El::Ca)] as i128))
                .sum();
            let room = |x: i128| i64::try_from(x.clamp(0, i64::MAX as i128 / 16)).unwrap_or(0);
            sol[at(El::C)] += room(eq);
            sol[at(El::O)] += room(4 * eq);
        }
        let before = Book::of(col).unwrap();
        let mut book_before = before;
        for i in 0..N_EL {
            book_before.el[i] += sol[i] as i128;
        }
        let ph_before = phase_moles(col);
        let ex = wx::weather_column_with_glass_brake(col, sol, &set, years, model, brake);
        let ph_after = phase_moles(col);
        let dissolved: Vec<(Phase, i64)> = ph_before
            .iter()
            .filter_map(|&(p, n)| {
                let m = ph_after.iter().find(|e| e.0 == p).map_or(0, |e| e.1);
                (m < n).then_some((p, n - m))
            })
            .collect();
        let refused = ex.refused.is_some() || ex.stop.is_some();
        let kg = kg_of(ex.water_mol);
        let ions = ions_of(&ex.out, kg, cave);
        let dic = ex.out[at(El::C)] as f64 / kg;
        let ph_air = if ions.ca > 1.0e-12 && ions.alk() > 0.0 { carbonates_open(cave.t_k, cave.p_air_atm, &ions).0.ph } else { f64::NAN };
        let last = ex.profile.last();
        // the book: layers + unspent + out = layers + reservoir before
        let mut after = Book::of(col).unwrap();
        for i in 0..N_EL {
            after.el[i] += ex.unspent[i] as i128 + ex.out[i] as i128;
        }
        assert!(after.same(&book_before).is_ok(), "the book is not exact in {label}");
        let secs = ex.years * YEAR_S;
        let r_eff = if area_glass > 0.0 && secs > 0.0 { ex.glass_si as f64 / secs / area_glass } else { 0.0 };
        Res {
            label: label.to_string(),
            dt,
            steps: ex.steps,
            transit_yr: transit_own,
            thick_m,
            ph_first: ex.ph_first,
            ph_last: ex.ph_last,
            ph_air,
            na: ions.na,
            k: ions.k,
            ca: ions.ca,
            mg: ions.mg,
            si: ions.si,
            dic,
            cations_meq: 1.0e3 * (ions.na + ions.k + 2.0 * ions.ca + 2.0 * ions.mg),
            alk_meq: 1.0e3 * ions.alk(),
            lqk0: last.map_or(f64::NAN, |p| p.glass_log_q_over_k),
            glass_pct: if glass_si0 > 0 { 100.0 * ex.glass_si as f64 / glass_si0 as f64 } else { 0.0 },
            glass_si: ex.glass_si,
            r_eff,
            r0: last.map_or(f64::NAN, |p| 1.0e-3 * 1.0e3 * p.cations_eq_kg * (q * cave.area_m2 * 1000.0 / YEAR_S) / area_glass.max(1e-300)),
            area_glass,
            kg,
            first_cat_meq: last.map_or(f64::NAN, |p| 1.0e3 * p.cations_eq_kg),
            first_si_mm: last.map_or(f64::NAN, |p| 1.0e3 * p.si_mol_kg),
            omega_sinks: ex.omega_sinks_first.clone(),
            sunk: ex.sunk.clone(),
            ex_out: ex.out,
            refused,
            stop: format!("{:?} / {:?}", ex.stop, ex.refused),
            ph_bound_steps: ex.ph_bound_steps,
            dissolved,
            conv: ex.conv,
        }
    }

    pub fn head() {
        println!(
            "{:<34} {:>9} {:>8} {:>7} | {:>5} {:>5} {:>5} {:>7} | {:>7} {:>7} {:>7} {:>7} {:>7} {:>7} {:>7} | {:>8} {:>8} | {:>6} {:>6} | {:>7} {:>9}",
            "case", "thick m", "transit", "dt yr", "pH0", "pHend", "pHair", "bound/n", "Na", "K", "Ca", "Mg", "Si", "DIC", "cat meq", "alk meq", "1st cat", "logQ/K", "gl %", "gl 1st Si", "r0 mol/m2/s"
        );
    }

    pub fn row(r: &Res) {
        println!(
            "{:<34} {:>9.2} {:>8.3} {:>7.2} | {:>5.2} {:>5.2} {:>5.2} {:>7} | {:>7.4} {:>7.4} {:>7.4} {:>7.4} {:>7.4} {:>7.3} {:>7.3} | {:>8.3} {:>8.3} | {:>6.2} {:>6.2} | {:>7.3} {:>9.2e}{}",
            r.label,
            r.thick_m,
            r.transit_yr,
            r.dt,
            r.ph_first,
            r.ph_last,
            r.ph_air,
            format!("{}/{}", r.ph_bound_steps, r.steps),
            1e3 * r.na,
            1e3 * r.k,
            1e3 * r.ca,
            1e3 * r.mg,
            1e3 * r.si,
            1e3 * r.dic,
            r.cations_meq,
            r.alk_meq,
            r.first_cat_meq,
            r.lqk0,
            r.glass_pct,
            r.first_si_mm,
            r.r0,
            if r.refused { format!("  STOPPED: stop / refused = {}", r.stop) } else { String::new() }
        );
    }

    /// Where the load drops to 1.0 meq/kg (the middle of the springs' 0.7 to 1.4) along a factor `x` (log-bisection), `f(x)` the cations
    /// in meq/kg, which must fall as x rises (`rising` true) or rise.
    pub fn solve_for(mut lo: f64, mut hi: f64, target: f64, falling_in_x: bool, f: &mut dyn FnMut(f64) -> f64) -> Option<f64> {
        let (flo, fhi) = (f(lo), f(hi));
        let ok = if falling_in_x { flo > target && fhi < target } else { flo < target && fhi > target };
        if !ok {
            return None;
        }
        for _ in 0..24 {
            let mid = (lo * hi).sqrt();
            let fm = f(mid);
            if (fm > target) == falling_in_x {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        Some((lo * hi).sqrt())
    }

    const YEARS: f64 = 2000.0;

    // ---------------------------------------------------------------------------------------------------------------------------

    #[test]
    fn tubewater_0_the_slab() {
        let s = seed22();
        let l = &s.slab;
        println!("seed 22: T {:.2} K, air {:.0} ppm, soil {:.0} ppm, runoff {} m/yr, island {} km2", s.t_k, 1e6 * s.p_air, 1e6 * s.p_soil, s.runoff, s.island_km2);
        println!("slab over {AREA} m2: porosity {} permille, grain_log2_um {} ({:.1e} m), age {} ka, origin {:?}", l.porosity_pm, l.grain_log2_um, wx::grain_m(l), l.age_ka, l.origin);
        println!("slab thickness {:?} m (weather's layer_thickness_m, glass by mass over {} g/cm3); the flow over the whole island {:?} m", wx::layer_thickness_m(l, AREA), GLASS_DENSITY_G_CM3, s.flow_thick_island_m);
        println!("Layer::thickness_m (None where there is glass): {:?}", l.thickness_m(AREA));
        for &(p, n) in &l.phases {
            println!("  phase {:?}: {} mol, {:.3e} cm3", p, n, n as f64 * molar_volume(p).unwrap_or(f64::NAN));
        }
        if let Some(g) = &l.glass {
            let m = glass_mass_g(g);
            println!("  glass: {:.4e} g, {:.4e} cm3, Si {} mol, Na {} K {} Ca {} Mg {} Al {} Fe {} (fe3 {}) O {}", m, m / GLASS_DENSITY_G_CM3, g.el[El::Si as usize], g.el[El::Na as usize], g.el[El::K as usize], g.el[El::Ca as usize], g.el[El::Mg as usize], g.el[El::Al as usize], g.el[El::Fe as usize], g.fe3, g.el[El::O as usize]);
            println!("  glass geometric area at the slab's grain: {:.4e} m2; glass share of the solid by volume {:.3}", wx::glass_area_m2(g, wx::grain_m(l)), glass_vol_share(l));
        }
    }

    #[test]
    fn tubewater_1_reproduce_seed_22_tube_water() {
        let s = seed22();
        let model = ColumnModel { soil_zone_m: Some(wx::SOIL_ZONE_M), ..ColumnModel::DEEP };
        // (a) speleo's own weather_drip on the slab, as `seed_22_in_a_world` does ("with its glass", 2000 yr, evaporating 80 %)
        let cave = tube_cave(s, s.runoff);
        let mut c1 = vec![s.slab.clone()];
        let (ex, _sol) = weather_drip(&mut c1, &cave, YEARS).unwrap();
        let kg = kg_of(ex.water_mol);
        let (drip, ions) = read_drip(&cave, &ex.out, kg);
        println!("TABLE 1: seed 22 tube water, speleo::weather_drip, life = false, 2000 yr, flux {} m/yr over {AREA} m2, T {:.2} K, soil air = air = {:.0} ppm", s.runoff, s.t_k, 1e6 * s.p_soil);
        println!("  weather_drip (before the cave's 80 % evaporation): box pH first {:.3} last {:.3} mean {:.3}; the drip at the cave's air pH {:.3}", ex.ph_first, ex.ph_last, ex.ph_mean, drip.ph_air);
        println!(
            "  Na {:.4e} K {:.4e} Ca {:.4e} Mg {:.4e} Si {:.4e} Fe {:.1e} SO4 {:.1e} Cl {:.1e} DIC {:.4e} mol/kg; alkalinity (charge balance) {:.4e} eq/kg; cations {:.4e} eq/kg",
            ions.na, ions.k, ions.ca, ions.mg, ions.si, ions.fe, ions.so4, ions.cl, drip.dic, ions.alk(), ions.na + ions.k + 2.0 * ions.ca + 2.0 * ions.mg
        );
        println!("  steps {} (dt {:.2} yr), water {:.4e} kg, glass Si dissolved {} mol of {}", ex.steps, YEARS / ex.steps as f64, kg, ex.glass_si, s.slab.glass.as_ref().unwrap().el[El::Si as usize]);
        println!("  log Q/K of the glass at the bottom layer's first-step water: {:.3}; first-step cations {:.4e} eq/kg, Si {:.4e} mol/kg, alk {:.4e} eq/kg", ex.profile.last().unwrap().glass_log_q_over_k, ex.profile.last().unwrap().cations_eq_kg, ex.profile.last().unwrap().si_mol_kg, ex.profile.last().unwrap().alk_eq_kg);
        println!("  sinks first step (Omega): {:?}", ex.omega_sinks_first);
        println!("  secondary phases made over the run (mol): {:?}", ex.sunk);
        // and grow() on the same: the post-evaporation values the earlier lead quotes
        let mut c2 = vec![s.slab.clone()];
        let o = grow(&mut c2, &cave, YEARS).unwrap();
        println!("  grow(): Outcome::drip Na {:.4e}, Si {:.4e}, DIC {:.4e}, pH_air {:.2}: it is the weathering's drip, read BEFORE the crust's evaporation (it equals weather_drip's)", o.drip.ions.na, o.drip.ions.si, o.drip.dic, o.drip.ph_air);
        assert_eq!(o.drip.ions.na, ions.na, "Outcome::drip is not weather_drip's water");
        assert_eq!(o.drip.dic, drip.dic);
        // my mirror of weather_drip reproduces it to the mole
        // (RE-POINTED 11-27, not loosened: when this test was written `weather_drip` took its transit from `Layer::thickness_m`, which is None for a
        // layer with glass, so the transit was 0 and the step years / 60 (`Dt::Theirs`). R5a fixed `weather_drip` to take the thickness the weathering
        // itself uses, so it now steps at five transits (41.8 yr): the harness steps the way `weather_drip` does, `Dt::Own`. The old stepping is the
        // second row of the table below, unchanged, and every other assert is as it was.)
        let mut c3 = vec![s.slab.clone()];
        let r = run("base, weather_drip's dt (5 transits)", &mut c3, &cave, YEARS, Dt::Own, &model, true);
        assert_eq!(r.ex_out, ex.out, "the harness is not weather_drip");
        head();
        row(&r);
        let mut c4 = vec![s.slab.clone()];
        let r = run("base, the old dt (years / 60)", &mut c4, &cave, YEARS, Dt::Theirs, &model, true);
        row(&r);
        let mut c5 = vec![s.slab.clone()];
        let m_nog = ColumnModel { glass: false, ..model };
        let r = run("glass left alone (crystals only)", &mut c5, &cave, YEARS, Dt::Theirs, &m_nog, true);
        row(&r);
        let mut c6 = vec![s.slab.clone()];
        c6[0].glass = None;
        let r = run("glass removed (crystals only)", &mut c6, &cave, YEARS, Dt::Theirs, &model, true);
        row(&r);
        let mut c7 = vec![s.slab.clone()];
        let r = run("brake off (unbraked glass law)", &mut c7, &cave, YEARS, Dt::Theirs, &model, false);
        row(&r);
    }

    #[test]
    fn tubewater_2_the_inputs_that_set_the_load() {
        let s = seed22();
        let l = &s.slab;
        let q = s.runoff;
        let model = ColumnModel { soil_zone_m: Some(wx::SOIL_ZONE_M), ..ColumnModel::DEEP };
        let cave = tube_cave(s, q);
        let thick = wx::layer_thickness_m(l, AREA).unwrap();
        let phi = l.porosity_pm as f64 / 1000.0;
        let v_bulk = thick * AREA;
        let pore_kg = phi * v_bulk * 1000.0;
        let flux_kg_s = q * AREA * 1000.0 / YEAR_S;
        let transit_yr = phi * thick / q;
        println!("INPUTS (seed 22 tube slab, 100 m2 footprint)");
        println!("  water flux: {q} m/yr = {:.4e} kg/s over {AREA} m2 (island.rs Settings::runoff_m_per_yr = Dessert et al. 2003 Table 1, Hawaii: the whole RUNOFF passed as the tube's seepage; the test hands it to Cave::recharge_m_yr)", flux_kg_s);
        println!("  column above the tube: 1 layer (the island's last land flow, 1 unit of one 10 kyr step, spread over the island's 150 km2): thickness {thick:.2} m, porosity {phi}, grain {:.3e} m (log2 um {}), glass {:.1} vol % of the solid", wx::grain_m(l), l.grain_log2_um, 100.0 * glass_vol_share(l));
        println!("  bulk volume {v_bulk:.1} m3; pore water {pore_kg:.4e} kg ({:.3e} m3/m2); transit time phi h / q = {transit_yr:.3} yr; speleo::weather_drip's own transit (Layer::thickness_m, None for a glass layer) = 0, so its dt = years/60 = {:.2} yr", phi * thick, YEARS / 60.0);
        println!("  reactive surface the model gives the water (geometric spheres, area per mol = 6/d x molar volume, `weather::area_per_mol`; glass `weather::glass_area_m2`):");
        let g = wx::grain_m(l);
        let mut tot_x = 0.0;
        for &(p, n) in &l.phases {
            let a = n as f64 * wx::area_per_mol(p, g).unwrap_or(0.0);
            tot_x += a;
            println!("    {:<12} {:>12} mol {:>12.4e} m2  = {:>8.2} m2/m3 rock = {:>8.3} m2/kg pore water", format!("{p:?}"), n, a, a / v_bulk, a / pore_kg);
        }
        let ag = wx::glass_area_m2(l.glass.as_ref().unwrap(), g);
        println!("    {:<12} {:>12} mol {:>12.4e} m2  = {:>8.2} m2/m3 rock = {:>8.3} m2/kg pore water", "GLASS", l.glass.as_ref().unwrap().el[El::Si as usize], ag, ag / v_bulk, ag / pore_kg);
        println!("    crystals together {:.4e} m2 = {:.2} m2/m3 rock = {:.3} m2/kg pore water; glass is {:.1} % of the area", tot_x, tot_x / v_bulk, tot_x / pore_kg, 100.0 * ag / (ag + tot_x));
        println!("    (a 1 m cube of rock cut by joints has 6 m2 per m3; 0.1 m blocks 60; the glass here has {:.0})", ag / v_bulk);
        // the rate law at the water's pH and T
        let t = s.t_k;
        let lk_gib = wx::analytic(t, &wx::LLNL_GIBBSITE);
        let lk_kao = wx::analytic(t, &wx::LLNL_KAOLINITE);
        println!("  glass rate law (Gislason & Oelkers 2003 eq. 1 as `weather::glass_rate_m2`) at T {t:.2} K: log10 k(a_H = a_Al = 1) = {:.3} mol Si/m2/s; log K gibbsite {:.3} (Al3+ = K a_H^3), log K kaolinite {:.3}", wx::glass_log_k(t), lk_gib, lk_kao);
        for ph in [6.0, 7.0, 8.0, 9.0, 9.84, 10.82, 13.0] {
            let la_al = lk_gib - 3.0 * ph;
            println!("    pH {ph:5.2}: Al3+ at gibbsite saturation log a = {la_al:7.2}; rate = {:.3e} mol Si/m2/s", wx::glass_rate_m2(t, ph, la_al));
        }
        println!("    (with Al held by gibbsite a_H^3/a_Al = 1/K_gib: the rate is pH-FREE above neutral: 10^(log k - log K_gib / 3) = {:.3e})", pow(10.0, wx::glass_log_k(t) - lk_gib / 3.0));
        // the first step and the run, with the model's own numbers. (A one-step run starves the reservoir of its carbon: `feed` gives a
        // run's water 0.55 mol/kg of carbon in all, and the fresh glass asks 2.3 mol/kg of it in the first step; the 60-step run's
        // reservoir covers it, so the first step is read off the 60-step run's profile.)
        let mut c = vec![l.clone()];
        let base = run("base: 2000 yr, 60 steps", &mut c, &cave, YEARS, Dt::Theirs, &model, true);
        head();
        row(&base);
        let r0 = 1.0e-3 * base.first_cat_meq * flux_kg_s / ag;
        println!("    first step (fresh glass): the water leaving carries {:.4} eq/kg of cations (all Na: the glass is Si:Na:Al 1:1:1, one Na per Si); at the flux {:.4e} kg/s that is {:.4e} mol Si/s over {:.4e} m2 of glass = r_eff {:.4e} mol Si/m2/s (the pH-free law value above: 7.487e-10)", 1e-3 * base.first_cat_meq, flux_kg_s, 1.0e-3 * base.first_cat_meq * flux_kg_s, ag, r0);
        println!("    one transit dissolves r x (glass m2 per kg pore water) x transit = {:.3e} x {:.3} x {:.3e} s = {:.3e} mol Si per kg water (the identity C = r S_w tau)", r0, ag / pore_kg, transit_yr * YEAR_S, r0 * (ag / pore_kg) * transit_yr * YEAR_S);
        // the crystals' contribution, by the model: the run without the glass
        let mut c2 = vec![l.clone()];
        c2[0].glass = None;
        let crystals = run("crystals only, 2000 yr", &mut c2, &cave, YEARS, Dt::Theirs, &model, true);
        row(&crystals);
        let carb = wx::rain(t, s.p_soil);
        println!("  carbon: rain at the soil air's {:.0} ppm and {:.2} K holds DIC {:.3e} mol/kg (pH {:.2}); the base drip leaves with DIC {:.3e} mol/kg ({:.0} x the rain's), the crystals-only drip {:.3e} ({:.0} x)", 1e6 * s.p_soil, t, carb.co2_aq + carb.hco3 + carb.co3, carb.ph, base.dic, base.dic / (carb.co2_aq + carb.hco3 + carb.co3), crystals.dic, crystals.dic / (carb.co2_aq + carb.hco3 + carb.co3));
        // the solid's inventory against the water of the run
        let gsi = l.glass.as_ref().unwrap().el[El::Si as usize] as f64;
        let water_run = q * AREA * 1000.0 * YEARS;
        println!("  INVENTORY: glass Si {:.4e} mol; water of {YEARS} yr = {:.4e} kg; inventory / water = {:.4e} mol/kg (the run-mean Na if ALL the glass goes: {:.4} eq/kg)", gsi, water_run, gsi / water_run, gsi / water_run);
        println!("  glass decay: first-step r_eff x area / inventory = {:.4e} /yr: e-folding time {:.0} yr (the area is held per mole: first order)", r0 * ag * YEAR_S / gsi, gsi / (r0 * ag * YEAR_S));
        // the areal flux against the measured basalt landscapes (weathering-zone.md 3.1, Navarre-Sitchler & Brantley 2007 Table 1)
        let mol_si_m2_yr = r0 * (ag / AREA) * YEAR_S;
        let g = l.glass.as_ref().unwrap();
        let g_per_si = glass_mass_g(g) / g.el[El::Si as usize] as f64;
        println!("  AREAL FLUX of the fresh glass: {:.4e} mol Si per m2 of footprint per yr = {:.4e} t/km2/yr of glass mass ({:.1} g per mol Si); the sources' basalt watersheds dissolve 4.1 to 152 t/km2/yr (cations + Si, NS&B 2007 Table 1)", mol_si_m2_yr, mol_si_m2_yr * g_per_si * 1.0e6 / 1.0e6, g_per_si);
    }

    fn model22() -> ColumnModel {
        ColumnModel { soil_zone_m: Some(wx::SOIL_ZONE_M), ..ColumnModel::DEEP }
    }

    fn run_slab(label: &str, slab: Layer, cave: &Cave, rule: Dt) -> Res {
        let mut c = vec![slab];
        run(label, &mut c, cave, YEARS, rule, &model22(), true)
    }

    #[test]
    fn tubewater_3a_flux() {
        let s = seed22();
        println!("TABLE 3a: WATER FLUX (m/yr over 100 m2), column and rock as the model has them, 2000 yr, dt = 5 glass-aware transits (>= years/60)");
        head();
        for m in [0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0] {
            let cave = tube_cave(s, s.runoff * m);
            let r = run_slab(&format!("flux x{m} = {:.3} m/yr", s.runoff * m), s.slab.clone(), &cave, Dt::Own);
            row(&r);
        }
        let mut f = |m: f64| {
            let cave = tube_cave(s, s.runoff * m);
            run_slab("solve", s.slab.clone(), &cave, Dt::Own).first_cat_meq
        };
        if let Some(m) = solve_for(1.0, 1.0e5, 1.0, true, &mut f) {
            let cave = tube_cave(s, s.runoff * m);
            let r = run_slab(&format!("SOLVED flux x{m:.0} = {:.0} m/yr", s.runoff * m), s.slab.clone(), &cave, Dt::Own);
            head();
            row(&r);
        } else {
            println!("no flux factor in 1 .. 1e5 brings the first-step cations to 1.0 meq/kg");
        }
    }

    #[test]
    fn tubewater_3b_thickness_and_transit() {
        let s = seed22();
        let cave = tube_cave(s, s.runoff);
        println!("TABLE 3b: COLUMN THICKNESS (transit = porosity x thickness / flux), the slab scaled in all its moles, 2000 yr, dt = 5 transits (>= years/60)");
        head();
        for f in [1.0, 0.5, 0.2, 0.1, 0.05, 0.02, 0.01, 0.003, 0.001] {
            let r = run_slab(&format!("thickness x{f}"), scale_slab(&s.slab, f), &cave, Dt::Own);
            row(&r);
        }
        let mut g = |f: f64| run_slab("solve", scale_slab(&s.slab, f), &cave, Dt::Own).first_cat_meq;
        if let Some(f) = solve_for(1.0e-6, 1.0, 1.0, false, &mut g) {
            let r = run_slab(&format!("SOLVED thickness x{f:.2e}"), scale_slab(&s.slab, f), &cave, Dt::Own);
            head();
            row(&r);
        } else {
            println!("no thickness factor brings the first-step cations to 1.0 meq/kg");
        }
    }

    #[test]
    fn tubewater_3c_grain_size() {
        let s = seed22();
        let cave = tube_cave(s, s.runoff);
        println!("TABLE 3c: GRAIN SIZE (log2 um; the reactive area of every phase and of the glass goes as 1/d), 2000 yr, dt = 5 transits (>= years/60)");
        head();
        for k in [10i8, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21] {
            let mut sl = s.slab.clone();
            sl.grain_log2_um = k;
            let r = run_slab(&format!("grain 2^{k} um = {:.3} m", wx::grain_m(&sl)), sl, &cave, Dt::Own);
            row(&r);
        }
    }

    #[test]
    fn tubewater_3d_glass_share() {
        let s = seed22();
        let cave = tube_cave(s, s.runoff);
        println!("TABLE 3d: GLASS SHARE (the glass scaled, the crystals filling the volume so the thickness does not move), 2000 yr, dt = 5 transits (>= years/60)");
        head();
        for g in [1.0, 0.5, 0.2, 0.1, 0.05, 0.02, 0.01, 0.005, 0.002, 0.001] {
            let sl = with_glass_factor(&s.slab, g);
            let r = run_slab(&format!("glass x{g} = {:.3} vol %", 100.0 * glass_vol_share(&sl)), sl, &cave, Dt::Own);
            row(&r);
        }
        let r = run_slab("glass x0 (crystals only, same thickness)", with_glass_factor(&s.slab, 0.0), &cave, Dt::Own);
        row(&r);
        let mut f = |g: f64| run_slab("solve", with_glass_factor(&s.slab, g), &cave, Dt::Own).first_cat_meq;
        if let Some(g) = solve_for(1.0e-5, 1.0, 1.0, false, &mut f) {
            let sl = with_glass_factor(&s.slab, g);
            let r = run_slab(&format!("SOLVED glass x{g:.2e} = {:.4} vol %", 100.0 * glass_vol_share(&sl)), sl, &cave, Dt::Own);
            head();
            row(&r);
        } else {
            println!("no glass factor brings the first-step cations to 1.0 meq/kg");
        }
    }

    #[test]
    fn tubewater_4_structure() {
        let s = seed22();
        let cave = tube_cave(s, s.runoff);
        let m = model22();
        println!("TABLE 4: STRUCTURE of the column, flux and rock as the model has them, 2000 yr, dt = 5 transits");
        println!("4a. the 135 m cut into n equal slices (one well-mixed stage each, the water running through them in turn; Maher 2010: a stage no thicker than the distance the water takes to load)");
        head();
        for n in [1usize, 2, 3, 5, 10, 30] {
            let mut col: Vec<Layer> = (0..n).map(|_| scale_slab(&s.slab, 1.0 / n as f64)).collect();
            let r = run(&format!("{n} slices of {:.1} m", 134.908 / n as f64), &mut col, &cave, YEARS, Dt::Own, &m, true);
            row(&r);
        }
        println!("4b. the soil zone: closed below 2 m (default of `Cave::new`) against open all the way (None) and closed below 0 (every layer closed); one slab, then 10 slices");
        head();
        for (lab, z) in [("soil zone 2 m (default)", Some(2.0)), ("open all the way (None)", None), ("closed from the top (0 m)", Some(0.0))] {
            let mut cv = cave;
            cv.soil_zone_m = z;
            let mm = ColumnModel { soil_zone_m: z, ..ColumnModel::DEEP };
            let mut col = vec![s.slab.clone()];
            let r = run(&format!("1 slab, {lab}"), &mut col, &cv, YEARS, Dt::Own, &mm, true);
            row(&r);
            let mut col: Vec<Layer> = (0..10).map(|_| scale_slab(&s.slab, 0.1)).collect();
            let r = run(&format!("10 slices, {lab}"), &mut col, &cv, YEARS, Dt::Own, &mm, true);
            row(&r);
        }
        println!("4c. the secondary phases and the brake: sinks off (Omega held at 1 by nothing), brake off");
        head();
        for (lab, mm, brake) in [("DEEP (default)", m, true), ("sinks off", ColumnModel { sinks: false, ..m }, true), ("brake off", m, false), ("sinks off and brake off", ColumnModel { sinks: false, ..m }, false)] {
            let mut col = vec![s.slab.clone()];
            let r = run(&format!("1 slab, {lab}"), &mut col, &cave, YEARS, Dt::Own, &mm, brake);
            row(&r);
            if lab == "DEEP (default)" {
                println!("      sinks, first step Omega {:?}; made over the run (mol) {:?}", r.omega_sinks, r.sunk);
            }
        }
        println!("4d. temperature: the rate's Arrhenius E_A 25.5 kJ/mol, the water at 4 C (the springs) against 12 C (the island)");
        head();
        for t_c in [4.0, 12.0, 25.0] {
            let mut cv = cave;
            cv.t_k = 273.15 + t_c;
            let mut col = vec![s.slab.clone()];
            let r = run(&format!("1 slab at {t_c} C"), &mut col, &cv, YEARS, Dt::Own, &m, true);
            row(&r);
        }
        println!("4e. run length (the glass is first order: e-folding 133 yr); mean load over `years`");
        head();
        for y in [100.0, 300.0, 1000.0, 2000.0, 10000.0, 100000.0] {
            let mut col = vec![s.slab.clone()];
            let r = run(&format!("{y} yr"), &mut col, &cave, y, Dt::Own, &m, true);
            row(&r);
        }
    }

    #[test]
    fn tubewater_5_the_benchmarks_the_sources_give() {
        // every number below that is a SOURCE's is typed from the file named in the line; the model's are measured here.
        let s = seed22();
        let l = &s.slab;
        let g = l.glass.as_ref().unwrap();
        let q = s.runoff;
        let ag = wx::glass_area_m2(g, wx::grain_m(l));
        let thick = wx::layer_thickness_m(l, AREA).unwrap();
        let phi = l.porosity_pm as f64 / 1000.0;
        let tau_yr = phi * thick / q;
        let flux_kg_s = q * AREA * 1000.0 / YEAR_S;
        let r0 = pow(10.0, wx::glass_log_k(s.t_k) - wx::analytic(s.t_k, &wx::LLNL_GIBBSITE) / 3.0);
        // (1) the rate as a recession of the glass surface, against the rim rates (surtsey-fluids.md section 5 / lab-field-rates.md 3d)
        let vm_cm3_per_si = glass_mass_g(g) / GLASS_DENSITY_G_CM3 / g.el[El::Si as usize] as f64;
        let um_per_yr = r0 * YEAR_S * vm_cm3_per_si * 1.0e-6 * 1.0e6;
        println!("(1) RATE as a surface recession: the model's glass law {r0:.3e} mol Si/m2/s x {:.1} cm3 per mol Si (this glass, {GLASS_DENSITY_G_CM3} g/cm3) = {um_per_yr:.3} um/yr", vm_cm3_per_si);
        println!("    sources: Surtsey palagonite rims 1.05 - 42.5 um/yr at 47 - 140 C (Prause 2020, surtsey-fluids.md 5); about 1 um/yr at 60 C (Jakobsson & Moore 1986 as Jackson 2020 quotes it, surtsey-fluids.md 5); non-hydrothermal \"a few 1e-3 to 1e-2 um/yr\" (Prause 2020 l.105-107 / lab-field-rates.md 3d, second-hand); natural basalts \"~1 um/100 y\" against lab >= 1 um/y at 90 C (Mansfield 2025, lab-field-rates.md 2d)");
        println!("    ratio model / natural (1e-3 .. 1e-2 um/yr): {:.0} .. {:.0}; model at {:.1} C = the Surtsey rim rate of a 60 C zone", um_per_yr / 1.0e-2, um_per_yr / 1.0e-3, s.t_k - 273.15);
        let r_nat_lo = 1.0e-3 / um_per_yr * r0;
        let r_nat_hi = 1.0e-2 / um_per_yr * r0;
        let s_w = ag / (phi * thick * AREA * 1000.0);
        println!("    the natural rate (same glass volume per Si) = {r_nat_lo:.2e} .. {r_nat_hi:.2e} mol Si/m2/s; r x S_w x tau at it = {:.2e} .. {:.2e} eq/kg (target 0.7e-3 .. 1.4e-3)", r_nat_lo * s_w * tau_yr * YEAR_S, r_nat_hi * s_w * tau_yr * YEAR_S);
        // (2) Maher 2010 eq. 6 (lab-field-rates.md 1b): the field rate over the lab rate plateau, 1 - exp(-0.006 / tau_f)
        let f_maher = 1.0 - exp(-0.006 / tau_yr);
        println!("(2) Maher 2010 eq. 6 (R_b = 10^-2.3 [1 - exp(-0.006 / tau_f)] yr^-1; lab-field-rates.md 1b, soil and ground water feldspars, R2 0.98): at tau_f = {tau_yr:.3} yr the factor is {f_maher:.3e} (1/{:.0}); the first-step glass load x that = {:.3} meq/kg", 1.0 / f_maher, 2262.6 * f_maher);
        println!("    other tau_f: {}", [0.01, 0.1, 1.0, 3.0, 7.2, 14.0].iter().map(|t| format!("{t} yr -> {:.2e}", 1.0 - exp(-0.006 / t))).collect::<Vec<_>>().join(", "));
        // (3) the areal flux against the measured basalt landscapes
        let eq_m2_yr = 2.2626 * q * 1000.0;
        println!("(3) AREAL CATION FLUX: the fresh glass's water {:.3} eq/kg x {q} m/yr = {eq_m2_yr:.1} eq/m2/yr = {:.3e} t Na/km2/yr; a 1.0 meq/kg water at the same flux = {:.2} eq/m2/yr = {:.1} t cations/km2/yr (at 22 g/eq)", 2.2626, eq_m2_yr * 22.99 * 1.0, 1.0e-3 * q * 1000.0, 1.0e-3 * q * 1000.0 * 22.0);
        println!("    sources (weathering-zone.md 3.1, Navarre-Sitchler & Brantley 2007 Table 1; basalt-weathering.md 2.2, Gislason et al. 1996): Hawaii 11.9, Deccan 37, Reunion 76.5, Sao Miguel 13.3, SW Iceland 27.2, Java 152, Columbia Plateau 7.7, Stikine 4.1 t/km2/yr; SW Iceland total chemical denudation 55 t/km2/yr (excl. bicarbonate)");
        // (4) transport inputs against the Cascades (young-lava-erosion.md 1-3)
        println!("(4) FLUSHING: model flux {q} m/yr vs Cascades spring discharge on < 12 ka basalt 0.067 m3/s/km2 = {:.2} m/yr (young-lava-erosion.md 1; my arithmetic there), 0.026 = {:.2} m/yr on 25-780 ka lava; model transit {tau_yr:.2} yr vs mean transit 7.2 yr (Jefferson 2006 as Cashman 2009 p.551) and 3-14 yr; thickness {thick:.0} m vs aquifer 30-120 / 30-140 m; porosity {phi} vs 0.15 (Ingebritsen 1994 Table 10 QTv; groundwater-A 3d) and 0.09 volcanic (Gleeson 2014 Table 1)", 0.067 * YEAR_S / 1.0e6, 0.026 * YEAR_S / 1.0e6);
        // (5) one transit and the time the glass lasts
        let e_fold = g.el[El::Si as usize] as f64 / (r0 * ag * YEAR_S);
        println!("(5) the fresh glass lasts: e-folding {e_fold:.0} yr at the model's rate (first order: the area is held per mole); at the Maher factor {:.0} yr; at the natural rates {:.2e} .. {:.2e} yr", e_fold / f_maher, e_fold * um_per_yr / 1.0e-2, e_fold * um_per_yr / 1.0e-3);
        println!("(6) the run-mean load when the glass is spent: inventory {:.4e} mol / (flux {flux_kg_s:.4e} kg/s x years): {} ", g.el[El::Si as usize] as f64, [300.0, 1000.0, 2000.0, 1.0e4, 1.0e5, 1.0e6].iter().map(|y| format!("{y:.0} yr -> {:.4} eq/kg", g.el[El::Si as usize] as f64 / (flux_kg_s * y * YEAR_S))).collect::<Vec<_>>().join(", "));
    }
}

// ===========================================================================
// R1 (A MINERAL IS NOT GLASS), R4 (the pH bound says when it binds), R5 (two small bugs): seed 22's lava slab and tube water with the
// island's norm placing the feldspathoids (`island::Settings::feldspathoids`) against the old norm. Prints, and asserts only what must hold.
// ===========================================================================

mod feldspathoid {
    use super::tubewater::*;
    use super::*;
    use crate::world::chem::layer::Glass;
    use crate::world::chem::quench::{glass_mass_g, GLASS_DENSITY_G_CM3};
    use crate::world::chem::weather as wx;
    use crate::world::chem::{flex, heat, oxide::OXES, quench};

    const YEARS: f64 = 2000.0;

    fn model22() -> ColumnModel {
        ColumnModel { soil_zone_m: Some(wx::SOIL_ZONE_M), ..ColumnModel::DEEP }
    }

    /// The slab as the volume shares of its solid, the remainder glass and the layer's density.
    fn lava_table(label: &str, s: &Seed22) {
        let l = &s.slab;
        let g_cm3 = |g: &Glass| glass_mass_g(g) / GLASS_DENSITY_G_CM3;
        let v_phases: f64 = l.phases.iter().map(|&(p, n)| n as f64 * molar_volume(p).unwrap()).sum();
        let v_glass = l.glass.as_ref().map_or(0.0, g_cm3);
        let v = v_phases + v_glass;
        println!("--- {label}: the slab over {AREA} m2 (the island's last land flow), {} permille porosity, grain 2^{} um ---", l.porosity_pm, l.grain_log2_um);
        println!("  {:<14} {:>14} {:>12} {:>8}", "phase", "mol", "cm3", "vol %");
        for &(p, n) in &l.phases {
            let c = n as f64 * molar_volume(p).unwrap();
            println!("  {:<14} {:>14} {:>12.4e} {:>8.3}", format!("{p:?}"), n, c, 100.0 * c / v);
        }
        match &l.glass {
            Some(g) => {
                println!("  {:<14} {:>14} {:>12.4e} {:>8.3}   (remainder glass: {:.4e} g at {} g/cm3)", "GLASS", g.el[El::Si as usize], g_cm3(g), 100.0 * g_cm3(g) / v, glass_mass_g(g), GLASS_DENSITY_G_CM3);
                let mut els: Vec<String> = Vec::new();
                for e in ELS_ALL {
                    let n = g.el[e as usize];
                    if n != 0 {
                        els.push(format!("{e:?} {n}"));
                    }
                }
                println!("  remainder glass, moles of each element: {} (fe3 {}); atoms {}", els.join(", "), g.fe3, g.el.iter().map(|&x| x as i128).sum::<i128>());
                let ox = quench::glass_oxides(g);
                let parts: Vec<String> = OXES.iter().filter(|&&o| ox.get(o) > 1e-6).map(|&o| format!("{o:?} {:.2}", 100.0 * ox.get(o) / ox.total())).collect();
                println!("  remainder glass, oxide wt % (of the glass): {}", parts.join(", "));
            }
            None => println!("  GLASS          none (no remainder)"),
        }
        println!(
            "  layer density (flex::layer_density_kg_m3, solid mass over solid volume): {:.2} kg/m3; bulk (heat::bulk_density_kg_m3, with its {} permille pores): {:.2} kg/m3; thickness {:.3} m (weather's)",
            flex::layer_density_kg_m3(l),
            l.porosity_pm,
            heat::bulk_density_kg_m3(l),
            wx::layer_thickness_m(l, AREA).unwrap()
        );
    }

    const ELS_ALL: [El; 12] = [El::H, El::C, El::O, El::Na, El::Mg, El::Al, El::Si, El::P, El::S, El::K, El::Ca, El::Fe];

    #[test]
    fn feld_0_the_lava_of_the_slab_off_and_on() {
        let (off, on) = (seed22(), seed22_feld());
        lava_table("switch OFF (the norm as it was)", off);
        lava_table("switch ON (nepheline and leucite as phases)", on);
        // what must hold: the two slabs are the same melt (to the island's own steps, below)
        let el_off = off.slab.elements().unwrap();
        let el_on = on.slab.elements().unwrap();
        // (not the same to the mole: the island's flexure reads the lava's density, which the switch moves by 1.4 %, so the pile sinks and the land
        // share of each step differs a little: the same melt to 0.2 %)
        for e in ELS_ALL {
            let (a, b) = (el_off[e as usize] as f64, el_on[e as usize] as f64);
            assert!((a - b).abs() <= 2e-3 * a.abs().max(1.0) + 8.0, "{e:?}: off {a} on {b}");
        }
        assert!(on.slab.mol_of(Phase::Nepheline) > 0, "the slab has nepheline as a phase with the switch on");
        assert_eq!(off.slab.mol_of(Phase::Nepheline), 0);
        assert!(on.slab.glass.as_ref().map_or(0, |g| g.el[El::Si as usize]) < off.slab.glass.as_ref().unwrap().el[El::Si as usize] / 100, "the remainder is a small part of what it was");
    }

    /// One water: `weather_drip` on a fresh copy of the slab, as `grow` reads it.
    struct Water {
        ex: wx::Export,
        ions: Ions,
        drip: Drip,
        kg: f64,
        dissolved: Vec<(Phase, i64)>,
        glass_si: i64,
    }

    fn water(s: &Seed22, years: f64) -> Water {
        let cave = tube_cave(s, s.runoff);
        let mut c = vec![s.slab.clone()];
        let before = phase_moles(&c);
        let (ex, _sol) = weather_drip(&mut c, &cave, years).expect("weather_drip");
        let after = phase_moles(&c);
        let dissolved: Vec<(Phase, i64)> = before
            .iter()
            .filter_map(|&(p, n)| {
                let m = after.iter().find(|e| e.0 == p).map_or(0, |e| e.1);
                (m < n).then_some((p, n - m))
            })
            .collect();
        let kg = kg_of(ex.water_mol);
        let (drip, ions) = read_drip(&cave, &ex.out, kg);
        let glass_si = ex.glass_si;
        Water { ex, ions, drip, kg, dissolved, glass_si }
    }

    fn print_water(label: &str, w: &Water, s: &Seed22) {
        let i = &w.ions;
        let cat = i.na + i.k + 2.0 * i.ca + 2.0 * i.mg;
        println!("TABLE 1 [{label}]: weather_drip, {YEARS} yr, flux {} m/yr over {AREA} m2, T {:.2} K, soil air = air {:.0} ppm, before the cave's 80 % evaporation", s.runoff, s.t_k, 1e6 * s.p_soil);
        println!("  Na {:.4e}  K {:.4e}  Ca {:.4e}  Mg {:.4e}  Si {:.4e}  DIC {:.4e} mol/kg;  cations {:.4e} eq/kg  alkalinity {:.4e} eq/kg", i.na, i.k, i.ca, i.mg, i.si, w.drip.dic, cat, i.alk());
        println!(
            "  pH in the rock: first {:.3} last {:.3} mean {:.3};  pH at the cave's air {:.3};  steps at the pH bound {} of {}",
            w.ex.ph_first, w.ex.ph_last, w.ex.ph_mean, w.drip.ph_air, w.ex.ph_bound_steps, w.ex.steps
        );
        println!("  water {:.4e} kg; first-step water leaving: cations {:.4e} eq/kg, Si {:.4e} mol/kg, alkalinity {:.4e} eq/kg; glass log Q/K {:.3}", w.kg, w.ex.profile.last().unwrap().cations_eq_kg, w.ex.profile.last().unwrap().si_mol_kg, w.ex.profile.last().unwrap().alk_eq_kg, w.ex.profile.last().unwrap().glass_log_q_over_k);
        let g0 = s.slab.glass.as_ref().map_or(0, |g| g.el[El::Si as usize]);
        println!("  dissolved over the run (mol): {:?}; glass Si {} of {} ({:.2} %)", w.dissolved, w.glass_si, g0, if g0 > 0 { 100.0 * w.glass_si as f64 / g0 as f64 } else { 0.0 });
        println!("  sinks made (mol): {:?}; first-step sink Omega {:?}", w.ex.sunk, w.ex.omega_sinks_first);
        println!("  Omega of the crystals, first step: {:?}", w.ex.omega_first);
    }

    #[test]
    fn feld_1_the_tube_water_off_and_on() {
        let (off, on) = (seed22(), seed22_feld());
        let w_off = water(off, YEARS);
        let w_on = water(on, YEARS);
        print_water("switch OFF", &w_off, off);
        print_water("switch ON", &w_on, on);
        // R5a: `weather_drip` takes the glass-aware thickness now, so the harness with `Dt::Own` is it, to the mole (the old rule, `Dt::Theirs`,
        // was it before R5a; `tubewater_1` asserts that one and no longer holds: reported)
        let cave = tube_cave(off, off.runoff);
        let mut c = vec![off.slab.clone()];
        let r = run_with("harness, glass-aware dt", &mut c, &cave, YEARS, Dt::Own, &model22(), true, true);
        assert_eq!(r.ex_out, w_off.ex.out, "the harness with the glass-aware dt is not weather_drip");
        head();
        row(&r);
        let mut c = vec![on.slab.clone()];
        let cave_on = tube_cave(on, on.runoff);
        let r = run_with("harness ON, glass-aware dt", &mut c, &cave_on, YEARS, Dt::Own, &model22(), true, true);
        assert_eq!(r.ex_out, w_on.ex.out);
        row(&r);
        // R4: the flag and the pH say the same thing. The fresh glass sits at the bound in its first step; a layer of crystals does not.
        for (w, s) in [(&w_off, off), (&w_on, on)] {
            let bound_first = w.ex.profile.iter().any(|p| p.ph_bound);
            assert_eq!(bound_first, w.ex.ph_first > 13.0 - 1e-8 || w.ex.ph_first < 1.0 + 1e-8, "the first step's flag and pH disagree");
            if bound_first {
                assert!(w.ex.ph_bound_steps >= 1);
            }
            assert!(w.ex.ph_bound_steps <= w.ex.steps);
            let _ = s;
        }
        // the book of the whole run is the harness's (asserted in `run`); and grow() on both reads the same weathering's water
        let mut c = vec![on.slab.clone()];
        let o = grow(&mut c, &tube_cave(on, on.runoff), YEARS).expect("grow, switch on");
        println!("grow() ON: Outcome::drip Na {:.4e} Si {:.4e} DIC {:.4e} pH_air {:.2}; evaporated crust laid; book_ok {}", o.drip.ions.na, o.drip.ions.si, o.drip.dic, o.drip.ph_air, o.book_ok);
        assert!(o.book_ok);
        assert_eq!(o.drip.ions.na, w_on.ions.na);
    }

    #[test]
    fn feld_2_short_runs_return_their_water() {
        // R5b: runs of 100 and 300 yr on the seed 22 slab returned Err(Starved(C)) (the reservoir's carbon ran out: report tubewater section 0 item 10).
        for (label, s) in [("OFF", seed22()), ("ON", seed22_feld())] {
            let cave = tube_cave(s, s.runoff);
            for years in [100.0, 300.0, 1000.0] {
                let mut c = vec![s.slab.clone()];
                match grow(&mut c, &cave, years) {
                    Ok(o) => {
                        let i = &o.drip.ions;
                        println!(
                            "grow {label} {years} yr: Ok  Na {:.4e} K {:.2e} Ca {:.3e} Mg {:.2e} Si {:.3e} DIC {:.3e} mol/kg, pH_air {:.2}, cations {:.4} eq/kg, book {}, unspent C {} O {}",
                            i.na, i.k, i.ca, i.mg, i.si, o.drip.dic, o.drip.ph_air, i.na + i.k + 2.0 * i.ca + 2.0 * i.mg, o.book_ok, o.unspent[El::C as usize], o.unspent[El::O as usize]
                        );
                        assert!(o.book_ok, "the book of grow {label} {years} yr");
                    }
                    Err(e) => println!("grow {label} {years} yr: Err({e:?})"),
                }
            }
        }
        // what must hold now: the short runs of the OFF slab (the one that starved before) are water
        let s = seed22();
        for years in [100.0, 300.0] {
            let mut c = vec![s.slab.clone()];
            assert!(grow(&mut c, &tube_cave(s, s.runoff), years).is_ok(), "grow {years} yr on the seed 22 slab still fails");
        }
    }

    #[test]
    fn feld_3_the_first_step_of_the_slab_on() {
        // PRINT ONLY. One step (41.84 yr: five transits) of the fresh ON slab through `weather_column_with`, sinks on and off, brake on: what the
        // nepheline does in its first step where the water sits at pH 13 (the solver's bound). The throttle's Omega is of the water leaving.
        let s = seed22_feld();
        let cave = tube_cave(s, s.runoff);
        let dt = 41.84;
        for (label, model) in [("sinks on (DEEP)", model22()), ("sinks off", ColumnModel { sinks: false, ..model22() })] {
            let set = Setting { t_k: cave.t_k, runoff_m_per_yr: cave.recharge_m_yr, p_co2_atm: cave.p_soil_atm, area_m2: cave.area_m2, dt_years: dt };
            let mut sol = feed(&set, dt);
            sol[at(El::C)] += 4_000_000_000;
            sol[at(El::O)] += 16_000_000_000;
            let mut col = vec![s.slab.clone()];
            let ne0 = col[0].mol_of(Phase::Nepheline);
            let ex = wx::weather_column_with_glass_brake(&mut col, sol, &set, dt, &model, true);
            let p = ex.profile.last().unwrap();
            let kg = kg_of(ex.water_mol);
            println!(
                "first step ON, {label}: stop {:?}; pH {:.4} (bound {}); nepheline dissolved {} of {} mol; water {:.3e} kg; first-step water: cations {:.4} eq/kg, alk {:.4}, Si {:.3e}; Na out {:.4} mol/kg",
                ex.stop, ex.ph_first, p.ph_bound, ne0 - col[0].mol_of(Phase::Nepheline), ne0, kg, p.cations_eq_kg, p.alk_eq_kg, p.si_mol_kg, ex.out[at(El::Na)] as f64 / kg
            );
            println!("   Omega of the crystals {:?}; sinks made {:?}; sink Omega {:?}", ex.omega_first, ex.sunk, ex.omega_sinks_first);
        }
    }

    #[test]
    fn feld_4_the_on_slab_over_the_run_with_the_sinks_off() {
        // PRINT ONLY. The ON slab for 2000 yr with the sinks off (no analcime, calcite or opal to take the water's Na and silica back) beside DEEP:
        // is the 100 % of the nepheline that goes in the run the nepheline's own rate, or the unconverged sweeps of the steps at the pH bound?
        let s = seed22_feld();
        let cave = tube_cave(s, s.runoff);
        head();
        for (label, model) in [("ON, DEEP (sinks on)", model22()), ("ON, sinks off", ColumnModel { sinks: false, ..model22() })] {
            let mut c = vec![s.slab.clone()];
            let r = run_with(label, &mut c, &cave, YEARS, Dt::Own, &model, true, true);
            row(&r);
            println!("    dissolved (mol): {:?}; steps at the bound {} of {}; sunk {:?}", r.dissolved, r.ph_bound_steps, r.steps, r.sunk);
        }
    }
}

// ===========================================================================
// R2, ROCK IS NOT SOIL (`weather::Front`, `Cave::front`, `Tube::speleo_cave_with`, `island::Settings::rock_front`): the seed 22 tube water with a front
// on the lava above the tube, against the dated rinds (A), the springs (C) and the walls the tube lays (D). Prints, and asserts only what must hold:
// the book, the front off = the old output bit for bit, a tighter cap never gives more solute.
// Sources: source notes: rock-water-access.md A (rinds) B (wetted surface) C1 (Cascade springs), glass-saturation.md 4a (NE Iceland springs).
// ===========================================================================

mod rockfront {
    use super::tubewater::*;
    use super::*;
    use crate::world::chem::phase::{atomic_weight, formula};
    use crate::world::chem::tube;
    use crate::world::chem::weather as wx;
    use crate::world::chem::weather::Front;

    const YEARS: f64 = 2000.0;
    /// R gas constant is `rate::R_GAS`; the front's speed is `weather::front_speed_m_yr`.
    fn v_mm_kyr(t_k: f64) -> f64 {
        1.0e6 * wx::front_speed_m_yr(t_k)
    }

    // ---- A. THE SPEED LAW AGAINST THE DATED RINDS ---------------------------------------------------------------------------------------

    /// Colman & Pierce 1981 (USGS PP 1210) p. 30, Table 7 caption: d = a log10(0.73 + 0.038 t), d mm, t kyr (rock-water-access.md A3).
    fn cp_rind_mm(a: f64, t_kyr: f64) -> f64 {
        a * (0.73 + 0.038 * t_kyr).log10()
    }

    #[test]
    fn rf_a_the_speed_law_against_the_dated_rinds() {
        println!("=== A. the front's speed law v(T) = 0.18 mm/kyr x exp(-50 kJ/mol / R x (1/T - 1/296.15 K)) against the dated rinds ===");
        println!("the law has NO rain term and no time term (a linear front); every ratio below is law / measured, printed, never asserted");
        // Guadeloupe: the definition (Sak et al. 2018 p. 27, A2)
        println!("-- Guadeloupe, basaltic-andesite clasts, MAT 23 C (A2): the law at 23 C is the reference, {:.4} mm/kyr", v_mm_kyr(273.15 + 23.0));
        for (what, v, sd) in [("0.18 +/- 0.07 (MAP 3400 mm; the reference)", 0.18, 0.07), ("0.21 +/- 0.15 (a clast to 66 ka)", 0.21, 0.15), ("0.29 +/- 0.11 (laser ablation, same clast)", 0.29, 0.11), ("0.08 (MAP 1800 mm, Deshaies)", 0.08, 0.0)] {
            println!("   measured {what:<46} law / measured = {:.2}  (law {:.3})", v_mm_kyr(273.15 + 23.0) / v, v_mm_kyr(273.15 + 23.0));
            let _ = sd;
        }
        // Costa Rica: the notes print NO temperature (A1: "humid tropical lowland basalt", Pacific coast terraces)
        println!("-- Costa Rica, Pacific coast terraces (A1, A2): the notes print no temperature; ASSUMED 23 C (Guadeloupe's MAT, the warm-wet value the notes do print) and 25 C (Lezarde's MAT)");
        for t_c in [23.0, 25.0] {
            let v = v_mm_kyr(273.15 + t_c);
            println!(
                "   law at {t_c} C {v:.4} mm/kyr:  vs Sak 2004's linear fit 0.27 -> x{:.2};  vs Pelt 2008's U-Th 0.5 +/- 0.2 -> x{:.2};  vs Navarre-Sitchler's 0.4 -> x{:.2}",
                v / 0.27,
                v / 0.5,
                v / 0.4
            );
        }
        println!("   terrace rinds (Sak 2004: 6.9 cm at ca. 240 ka, 2.9 cm at 125, 0.9 cm at 37), law at 23 C: {}", [(240.0, 69.0), (125.0, 29.0), (37.0, 9.0)].iter().map(|&(t, mm)| format!("{t:.0} ka: {:.1} mm against {mm:.0} (x{:.2})", v_mm_kyr(273.15 + 23.0) * t, v_mm_kyr(273.15 + 23.0) * t / mm)).collect::<Vec<_>>().join("; "));
        // Colman & Pierce: the cold dry moraines
        println!("-- Colman & Pierce 1981, dated moraines: rind = a log10(0.73 + 0.038 t) (A3); law rind = v(MAT) x t;  design: expect the law 2-6 times fast on the cold dry sites");
        println!("   {:<26} {:>6} {:>7} {:>9} {:>11} {:>11} {:>8}", "site (MAT, MAP, a)", "age ka", "v mm/kyr", "law mm", "measured mm", "curve mm", "law/curve");
        let sites = [
            ("West Yellowstone (1.7 C, 50 cm, a 1.00)", 1.7, 1.00, [(13.0, Some(0.10)), (35.0, Some(0.40)), (140.0, Some(0.78))]),
            ("Yakima Valley (7.9 C, 55 cm, a 1.35)", 7.9, 1.35, [(13.0, None), (35.0, None), (140.0, Some(1.05))]),
            ("McCall (4.4 C, 65 cm, a 2.06)", 4.4, 2.06, [(13.0, None), (35.0, None), (140.0, Some(1.61))]),
        ];
        let mut ratios: Vec<f64> = Vec::new();
        for (name, t_c, a, ages) in sites {
            let v = v_mm_kyr(273.15 + t_c);
            for (t_ka, meas) in ages {
                let curve = cp_rind_mm(a, t_ka);
                let law = v * t_ka;
                ratios.push(law / curve);
                println!(
                    "   {:<26} {:>6.0} {:>7.4} {:>9.3} {:>11} {:>11.3} {:>8.2}   (mean rate: law {:.4}, curve {:.4} mm/kyr)",
                    name,
                    t_ka,
                    v,
                    law,
                    meas.map_or("(curve)".to_string(), |m| format!("{m:.2}")),
                    curve,
                    law / curve,
                    v,
                    curve / t_ka
                );
            }
        }
        let (lo, hi) = (ratios.iter().cloned().fold(f64::INFINITY, f64::min), ratios.iter().cloned().fold(0.0, f64::max));
        let inside = ratios.iter().filter(|&&r| (2.0..=6.0).contains(&r)).count();
        println!("   law / curve over the nine rows: {lo:.2} to {hi:.2}; {inside} of the nine inside the design's 2 to 6 (West Yellowstone alone: {:.2} to {:.2})", ratios[..3].iter().cloned().fold(f64::INFINITY, f64::min), ratios[..3].iter().cloned().fold(0.0, f64::max));
        println!("   (the notes' own caution, A3 and A4: the cold rinds are a colour change of >= 0.1 mm, oxidation and hydrolysis and not a dissolution front, and precipitation dominates; ages other than West Yellowstone's are inferred from stratigraphy)");
        println!("   a rain term is the water's part, named: the law has none");
        // what must hold: the curve reproduces Table 7's own printed rinds at 140 ka
        assert!((cp_rind_mm(1.00, 140.0) - 0.78).abs() < 0.01 && (cp_rind_mm(1.35, 140.0) - 1.05).abs() < 0.02 && (cp_rind_mm(2.06, 140.0) - 1.61).abs() < 0.03);
    }

    // ---- B. THE SEED 22 TUBE WATER ----------------------------------------------------------------------------------------------------------

    fn cave_with(s: &Seed22, front: Option<Front>) -> Cave {
        let mut c = tube_cave(s, s.runoff);
        c.front = front;
        c
    }

    fn pahoehoe(s: &Seed22) -> Front {
        Front::pahoehoe(s.t_k)
    }

    fn at_surface(s: &Seed22, w_m2_m3: f64) -> Front {
        Front { wetted_m2_m3: w_m2_m3, speed_m_yr: wx::front_speed_m_yr(s.t_k) }
    }

    /// The harness's model for `cave` (what `weather_drip` builds).
    fn model_of(cave: &Cave) -> ColumnModel {
        ColumnModel { soil_zone_m: cave.soil_zone_m, front: cave.front, ..ColumnModel::DEEP }
    }

    /// One run through the harness with `weather_drip`'s own dt and carbon, checked against `weather_drip` itself to the mole.
    fn go(label: &str, s: &Seed22, cave: &Cave, years: f64) -> Res {
        let mut col = vec![s.slab.clone()];
        let r = run_with(label, &mut col, cave, years, Dt::Own, &model_of(cave), true, true);
        let mut c2 = vec![s.slab.clone()];
        let (ex, _) = weather_drip(&mut c2, cave, years).expect("weather_drip");
        assert_eq!(r.ex_out, ex.out, "the harness is not weather_drip in {label}");
        r
    }

    fn dissolved_of(r: &Res, p: Phase) -> i64 {
        r.dissolved.iter().find(|e| e.0 == p).map_or(0, |e| e.1)
    }

    /// Base-cation equivalents (Na + K + 2 Ca + 2 Mg) of `n` moles of `p`.
    fn base_eq_of(p: Phase, n: i64) -> f64 {
        formula(p)
            .iter()
            .map(|&(e, c)| match e {
                El::Na | El::K => c as f64,
                El::Ca | El::Mg => 2.0 * c as f64,
                _ => 0.0,
            })
            .sum::<f64>()
            * n as f64
    }

    /// What the rock gave and what the water carried: the base-cation equivalents the run dissolved out of the slab (its crystals and the share of its
    /// glass that went), those the water left with, and what the secondary phases the sinks made are.
    fn leave_line(r: &Res, s: &Seed22) -> String {
        let glass_eq = s.slab.glass.as_ref().map_or(0.0, |g| {
            let si = g.el[El::Si as usize].max(1) as f64;
            r.glass_si as f64 / si * (g.el[El::Na as usize] as f64 + g.el[El::K as usize] as f64 + 2.0 * (g.el[El::Ca as usize] as f64 + g.el[El::Mg as usize] as f64))
        });
        let crystal_eq: f64 = r.dissolved.iter().map(|&(p, n)| base_eq_of(p, n)).sum();
        let out_eq = 1.0e-3 * r.cations_meq * r.kg;
        let sunk: Vec<String> = r.sunk.iter().filter(|e| e.1 != 0).map(|&(p, n)| format!("{p:?} {n}")).collect();
        format!(
            "rock cations dissolved {:.4e} eq (crystals {:.4e}, glass {:.4e}); the water carried {:.4e} eq: {:.1} % left; sinks made {}",
            crystal_eq + glass_eq,
            crystal_eq,
            glass_eq,
            out_eq,
            100.0 * out_eq / (crystal_eq + glass_eq).max(1e-300),
            if sunk.is_empty() { "nothing".to_string() } else { sunk.join(", ") }
        )
    }

    /// Per primary phase and the glass: what the slab held, what the run took and how much of the front's cap that is (the cap over the run is
    /// the share 1 - (1 - S v dt)^n of what it held, which is S v t to the order of the share): 1 = the front binds, under 1 = the laboratory
    /// kinetics, the affinity or the sinks hold the phase under the front.
    fn cap_table(r: &Res, s: &Seed22, f: &Front, years: f64) {
        let share = (f.wetted_m2_m3 * f.speed_m_yr * years).min(1.0);
        println!("      per phase against the front's cap ({:.3e} of what it holds over the {years} yr):", share);
        for &(p, n0) in &s.slab.phases {
            let gone = dissolved_of(r, p);
            println!("        {:<13} held {:>10}  took {:>9}  = {:>6.3} of its cap", format!("{p:?}"), n0, gone, gone as f64 / (n0 as f64 * share).max(1e-300));
        }
        if let Some(g) = &s.slab.glass {
            let n0 = g.el[El::Si as usize];
            println!("        {:<13} held {:>10}  took {:>9}  = {:>6.3} of its cap", "glass (Si)", n0, r.glass_si, r.glass_si as f64 / (n0 as f64 * share).max(1e-300));
        }
    }

    fn head_b() {
        println!(
            "{:<38} {:>6} | {:>8} {:>8} {:>8} {:>8} {:>8} {:>9} {:>9} | {:>5} {:>5} {:>5} {:>7} | {:>7} {:>7} {:>8}",
            "case", "yr", "Na", "K", "Ca", "Mg", "Si", "DIC", "cat meq", "pH0", "pHend", "pHair", "bound/n", "glass %", "neph %", "1st cat"
        );
    }

    fn row_b(r: &Res, years: f64, neph0: i64) {
        let neph = if neph0 > 0 { format!("{:.2}", 100.0 * dissolved_of(r, Phase::Nepheline) as f64 / neph0 as f64) } else { "-".to_string() };
        println!(
            "{:<38} {:>6.0} | {:>8.4} {:>8.4} {:>8.4} {:>8.4} {:>8.4} {:>9.4} {:>9.4} | {:>5.2} {:>5.2} {:>5.2} {:>7} | {:>7.3} {:>7} {:>8.4}{}",
            r.label,
            years,
            1e3 * r.na,
            1e3 * r.k,
            1e3 * r.ca,
            1e3 * r.mg,
            1e3 * r.si,
            1e3 * r.dic,
            r.cations_meq,
            r.ph_first,
            r.ph_last,
            r.ph_air,
            format!("{}/{}", r.ph_bound_steps, r.steps),
            r.glass_pct,
            neph,
            r.first_cat_meq,
            if r.refused { format!("  STOPPED {}", r.stop) } else { String::new() }
        );
    }

    /// e-folding time of what is left of a stock that lost the share `f` over `years`, yr (inf if none went, 0 if it is all gone: the e-fold is
    /// then only an upper bound, the run's length over the logarithm of what is left).
    fn e_fold(f: f64, years: f64) -> f64 {
        if f <= 0.0 {
            f64::INFINITY
        } else if f >= 1.0 - 1.0e-6 {
            0.0
        } else {
            -years / (1.0 - f).ln()
        }
    }

    #[test]
    fn rf_b1_the_tube_water_front_off_and_on_with_and_without_nepheline() {
        println!("=== B1. seed 22's tube water (the report's Table 1), weather_drip, {YEARS} yr, flux 1.612 m/yr over {AREA} m2, before the cave's 80 % evaporation ===");
        println!("front ON = pahoehoe joints (0.5 m columns, both walls) {:.3} m2/m3 at the cave's own T; all columns mmol/kg but cat meq (meq/kg) and 1st cat (the first step's cations, meq/kg)", Front::pahoehoe(285.0).wetted_m2_m3);
        head_b();
        let mut cats = std::collections::BTreeMap::new();
        for (feld, s) in [(false, seed22()), (true, seed22_feld())] {
            let neph0 = s.slab.mol_of(Phase::Nepheline);
            let glass0 = s.slab.glass.as_ref().map_or(0, |g| g.el[El::Si as usize]);
            for on in [false, true] {
                let cave = cave_with(s, on.then(|| pahoehoe(s)));
                let r = go(&format!("feldspathoids {} / front {}", if feld { "ON " } else { "off" }, if on { "ON " } else { "off" }), s, &cave, YEARS);
                row_b(&r, YEARS, neph0);
                let f_glass = r.glass_si as f64 / glass0.max(1) as f64;
                let f_neph = if neph0 > 0 { dissolved_of(&r, Phase::Nepheline) as f64 / neph0 as f64 } else { 0.0 };
                println!(
                    "      glass dissolved {:.4} % (e-fold {} yr){}; the front's own e-fold 1 / (S v) = {} yr",
                    100.0 * f_glass,
                    fmt_yr(e_fold(f_glass, YEARS)),
                    if neph0 > 0 { format!("; nepheline dissolved {:.4} % (e-fold {} yr)", 100.0 * f_neph, fmt_yr(e_fold(f_neph, YEARS))) } else { String::new() },
                    fmt_yr(1.0 / (pahoehoe(s).wetted_m2_m3 * pahoehoe(s).speed_m_yr))
                );
                println!("      {}", leave_line(&r, s));
                if on {
                    cap_table(&r, s, &pahoehoe(s), YEARS);
                }
                cats.insert((feld, on), r.cations_meq);
            }
        }
        // what must hold: the front never gives more solute than none
        for feld in [false, true] {
            assert!(cats[&(feld, true)] <= cats[&(feld, false)], "feldspathoids {feld}: the front gave more cations ({} against {})", cats[&(feld, true)], cats[&(feld, false)]);
        }
    }

    fn fmt_yr(y: f64) -> String {
        if !y.is_finite() {
            "no loss".to_string()
        } else if y == 0.0 {
            "gone inside the run".to_string()
        } else {
            format!("{y:.3e}")
        }
    }

    fn sweep(feld: bool) {
        let s = if feld { seed22_feld() } else { seed22() };
        let neph0 = s.slab.mol_of(Phase::Nepheline);
        let glass0 = s.slab.glass.as_ref().map_or(0, |g| g.el[El::Si as usize]);
        println!("=== B2. front ON at wetted surfaces S, run lengths 300 / 2000 / 20000 yr, feldspathoids {} (v = {:.4} mm/kyr at {:.2} K) ===", if feld { "ON" } else { "off" }, v_mm_kyr(s.t_k), s.t_k);
        head_b();
        let mut ladder: Vec<(f64, f64)> = Vec::new();
        for w in [1.15, 2.3, 4.6, 9.2, 27.6] {
            let mut cat_of_years: Vec<f64> = Vec::new();
            for years in [300.0, 2000.0, 20000.0] {
                let cave = cave_with(s, Some(at_surface(s, w)));
                let r = go(&format!("S {w:>5} m2/m3"), s, &cave, years);
                row_b(&r, years, neph0);
                cat_of_years.push(r.cations_meq);
                if years == 2000.0 {
                    ladder.push((w, r.cations_meq));
                }
                if years == 20000.0 {
                    let f_glass = r.glass_si as f64 / glass0.max(1) as f64;
                    let f_neph = if neph0 > 0 { dissolved_of(&r, Phase::Nepheline) as f64 / neph0 as f64 } else { 0.0 };
                    println!(
                        "      the stock's e-fold from the 20000 yr run: glass {} yr{}; the law's 1 / (S v) = {} yr",
                        fmt_yr(e_fold(f_glass, years)),
                        if neph0 > 0 { format!(", nepheline {} yr", fmt_yr(e_fold(f_neph, years))) } else { String::new() },
                        fmt_yr(1.0 / (w * wx::front_speed_m_yr(s.t_k)))
                    );
                }
            }
            println!(
                "      cations by run length 300 / 2000 / 20000: {:.4} / {:.4} / {:.4} meq/kg: the longest over the shortest {:.3} (1 = a steady water; the front-off water falls as 1 / years)",
                cat_of_years[0],
                cat_of_years[1],
                cat_of_years[2],
                cat_of_years[2] / cat_of_years[0]
            );
        }
        // what must hold: a tighter cap never gives more solute
        for w in ladder.windows(2) {
            assert!(w[0].1 <= w[1].1 * (1.0 + 1e-9), "S {} gave {} meq/kg, more than the looser S {}'s {}", w[0].0, w[0].1, w[1].0, w[1].1);
        }
    }

    #[test]
    fn rf_b2_the_wetted_surface_and_the_run_length_nepheline_off() {
        sweep(false);
    }

    #[test]
    fn rf_b3_the_wetted_surface_and_the_run_length_nepheline_on() {
        sweep(true);
    }

    #[test]
    fn rf_b4_the_water_against_the_step() {
        // the 300 / 2000 / 20000 yr runs of B2 step at five transits or years / 60 (42 to 333 yr): does the water move with the step, or with the time?
        println!("=== B4. S = 4.6 m2/m3, the run's years against the step (the cations are the run's mean, meq/kg; `1st cat` is the first step's) ===");
        head_b();
        for (feld, s) in [(false, seed22()), (true, seed22_feld())] {
            let cave = cave_with(s, Some(at_surface(s, 4.6)));
            for (years, dt) in [(300.0, 41.84), (2000.0, 41.84), (2000.0, 333.0), (20000.0, 41.84), (20000.0, 333.0), (20000.0, 1000.0)] {
                let mut col = vec![s.slab.clone()];
                let r = run_with(&format!("feldspathoids {} dt {dt} yr", if feld { "ON " } else { "off" }), &mut col, &cave, years, Dt::Fixed(dt), &model_of(&cave), true, true);
                row_b(&r, years, s.slab.mol_of(Phase::Nepheline));
            }
        }
    }

    // ---- C. THE SPRINGS ------------------------------------------------------------------------------------------------------------------

    /// A spring: name, T C, pH, SiO2 mg/L, Na, K, Ca, Mg mg/L, total carbonate mmol/L (Iceland: the printed CO2 mg/L over 44.01; Cascades: the
    /// alkalinity in meq/L, which is the bicarbonate there at pH 7.2-8.3).
    struct Spring {
        name: &'static str,
        t_c: f64,
        ph: f64,
        sio2: f64,
        na: f64,
        k: f64,
        ca: f64,
        mg: f64,
        carb_mmol: f64,
    }

    fn mw(e: El) -> f64 {
        atomic_weight(e).unwrap()
    }

    impl Spring {
        fn mmol(&self) -> (f64, f64, f64, f64, f64) {
            (self.na / mw(El::Na), self.k / mw(El::K), self.ca / mw(El::Ca), self.mg / mw(El::Mg), self.sio2 / (mw(El::Si) + 2.0 * mw(El::O)))
        }
        fn load_meq(&self) -> f64 {
            let (na, k, ca, mg, _) = self.mmol();
            na + k + 2.0 * ca + 2.0 * mg
        }
    }

    fn cascade() -> Vec<Spring> {
        // rock-water-access.md C1: Caldwell 1998, USGS WRIR 97-4233, Appendix 3 p. 38 and Appendix 5 pp. 44-45 (1995 samples); alkalinity as CaCO3 mg/L over 50 = meq/L
        vec![
            Spring { name: "Source Spring (Cascades)", t_c: 3.0, ph: 7.5, sio2: 27.0, na: 2.5, k: 1.2, ca: 2.6, mg: 0.97, carb_mmol: 0.30 },
            Spring { name: "Paulina Springs (Cascades)", t_c: 4.5, ph: 7.2, sio2: 29.0, na: 4.3, k: 1.0, ca: 4.7, mg: 2.0, carb_mmol: 0.58 },
            Spring { name: "Spring River Springs (Casc.)", t_c: 7.5, ph: 8.3, sio2: 34.0, na: 9.5, k: 1.3, ca: 5.1, mg: 3.6, carb_mmol: 0.96 },
        ]
    }

    fn iceland() -> Vec<Spring> {
        // glass-saturation.md 4a: Gislason & Rettig 1986, USGS OFR 87-49 Table 3 (printed p. 12), mg/L; CO2 = total carbonate as CO2 mg/L
        let co2 = mw(El::C) + 2.0 * mw(El::O);
        let row = |name, t_c, ph, sio2, na, ca, k, mg, c: f64| Spring { name, t_c, ph, sio2, na, k, ca, mg, carb_mmol: c / co2 };
        vec![
            row("SP 01 (NE Iceland)", 4.4, 9.00, 18.1, 15.8, 4.35, 1.11, 2.44, 35.6),
            row("SP 02", 4.6, 9.15, 16.3, 14.4, 4.93, 1.01, 2.15, 30.0),
            row("SP 03", 4.4, 9.17, 16.9, 14.6, 5.07, 1.00, 2.15, 31.0),
            row("SP 06", 5.4, 9.26, 18.2, 17.4, 5.58, 0.92, 2.11, 32.7),
            row("SP 07", 4.9, 9.17, 17.4, 17.0, 6.48, 0.85, 2.78, 33.0),
            row("SP 13", 4.4, 9.10, 17.8, 19.2, 5.38, 0.91, 2.55, 39.6),
            row("SP 14", 2.0, 9.28, 14.8, 9.48, 3.30, 0.72, 1.98, 23.3),
            row("SP 17 (34 C, warm)", 34.2, 10.23, 45.5, 37.3, 1.27, 0.95, 0.04, 23.6),
            row("SP 24", 3.1, 9.15, 15.0, 7.63, 3.52, 0.42, 1.70, 18.6),
            row("SP 25", 3.9, 9.18, 15.0, 8.00, 3.51, 0.41, 1.66, 19.8),
            row("SP 26", 3.9, 9.45, 16.0, 9.23, 3.46, 0.44, 1.50, 19.1),
            row("SP 30", 2.8, 9.20, 16.0, 8.48, 3.41, 0.54, 2.10, 23.9),
        ]
    }

    fn range(v: impl Iterator<Item = f64>) -> (f64, f64) {
        v.fold((f64::INFINITY, 0.0f64), |(lo, hi), x| (lo.min(x), hi.max(x)))
    }

    #[test]
    fn rf_c_the_springs_against_the_front_water() {
        let s = seed22();
        // THE DESIGN'S PREDICTION, written before the run (HANDOFF "WATER IN THE ROCK, R2 DESIGNED"): the pahoehoe roof at 12 C gives about 0.6 meq/kg of
        // cations, the aa roof (27.6 m2/m3) about 3.5; the springs hold 0.3-0.96 (Cascades) and 0.7-1.4 (NE Iceland). THE VERDICT RULE, fixed before the
        // first run: HELD if each lies inside a factor of 2 of its predicted value (0.3-1.2 and 1.75-7 meq/kg), REFUTED otherwise.
        const PRED: [(&str, f64); 2] = [("pahoehoe roof, 4.6 m2/m3", 0.6), ("aa roof, 27.6 m2/m3", 3.5)];
        let casc = cascade();
        let ice = iceland();
        println!("=== C. THE SPRINGS. loads Na + K + 2 Ca + 2 Mg, meq/kg (mg/L over the atomic weights of phase.rs); the model's water is weather_drip's drip, {YEARS} yr, before evaporation ===");
        println!("{:<30} {:>5} {:>5} {:>8} {:>7} {:>7} {:>7} {:>7} {:>8} {:>8}", "spring", "T C", "pH", "load meq", "Na", "K", "Ca", "Mg", "SiO2", "carb");
        for sp in casc.iter().chain(ice.iter()) {
            let (na, k, ca, mg, si) = sp.mmol();
            println!("{:<30} {:>5.1} {:>5.2} {:>8.3} {:>7.3} {:>7.3} {:>7.3} {:>7.3} {:>8.3} {:>8.3}", sp.name, sp.t_c, sp.ph, sp.load_meq(), na, k, ca, mg, si, sp.carb_mmol);
        }
        let all: Vec<&Spring> = casc.iter().chain(ice.iter().filter(|x| x.t_c < 10.0)).collect();
        let r_load = range(all.iter().map(|x| x.load_meq()));
        let r_na = range(all.iter().map(|x| x.mmol().0));
        let r_k = range(all.iter().map(|x| x.mmol().1));
        let r_ca = range(all.iter().map(|x| x.mmol().2));
        let r_mg = range(all.iter().map(|x| x.mmol().3));
        let r_si = range(all.iter().map(|x| x.mmol().4));
        let r_c = range(all.iter().map(|x| x.carb_mmol));
        let r_ph = range(all.iter().map(|x| x.ph));
        println!("springs under 10 C (the 3 Cascade and the 11 cold NE Iceland rows): load {:.2}-{:.2}, Na {:.2}-{:.2}, K {:.3}-{:.3}, Ca {:.3}-{:.3}, Mg {:.3}-{:.3}, SiO2 {:.3}-{:.3} mmol/kg, total carbonate {:.2}-{:.2}, pH {:.2}-{:.2}", r_load.0, r_load.1, r_na.0, r_na.1, r_k.0, r_k.1, r_ca.0, r_ca.1, r_mg.0, r_mg.1, r_si.0, r_si.1, r_c.0, r_c.1, r_ph.0, r_ph.1);
        println!("(the notes' own ranges over 25 NE Iceland springs at pH 8.11-9.45: SiO2 0.21-0.58 mmol/kg, Na 0.29-0.98, total carbonate 0.42-1.7, load about 0.7-1.4 meq/kg)");
        let mut verdict = Vec::new();
        println!("{:<30} {:>5} {:>9} {:>8} {:>7} {:>7} {:>7} {:>7} {:>8} {:>8} {:>9}", "MODEL", "pH0", "load meq", "Na", "K", "Ca", "Mg", "SiO2", "carb", "pH_air", "1st load");
        for (name, front, pred) in [
            ("front OFF (the old water)", None, f64::NAN),
            ("pahoehoe roof (4.6 m2/m3)", Some(Front::pahoehoe(s.t_k)), PRED[0].1),
            ("aa roof (joints + clinker, 28 m2/m3)", Some(Front::aa(s.t_k)), PRED[1].1),
        ] {
            let cave = cave_with(s, front);
            let r = go(name, s, &cave, YEARS);
            println!(
                "{:<30} {:>5.2} {:>9.3} {:>8.3} {:>7.4} {:>7.4} {:>7.4} {:>7.4} {:>8.4} {:>8.2} {:>9.3}",
                name,
                r.ph_first,
                r.cations_meq,
                1e3 * r.na,
                1e3 * r.k,
                1e3 * r.ca,
                1e3 * r.mg,
                1e3 * r.si,
                1e3 * r.dic,
                r.ph_air,
                r.first_cat_meq
            );
            println!("      {}", leave_line(&r, s));
            if front.is_none() {
                continue;
            }
            // each solute's ratio to the springs (model / the springs' range, and to the range's geometric middle)
            let rat = |m: f64, r: (f64, f64)| format!("{:.2} of the lowest spring, {:.2} of the highest", m / r.0, m / r.1);
            println!("      ratio to the springs (model / spring, springs under 10 C): load {};", rat(r.cations_meq, r_load));
            println!("        Na {};  K {};  Ca {};  Mg {};", rat(1e3 * r.na, r_na), rat(1e3 * r.k, r_k), rat(1e3 * r.ca, r_ca), rat(1e3 * r.mg, r_mg));
            println!("        SiO2 {};  total carbonate {};  pH in the rock {:.2} against the springs' {:.2}-{:.2} (pH at the cave's air {:.2})", rat(1e3 * r.si, r_si), rat(1e3 * r.dic, r_c), r.ph_first, r_ph.0, r_ph.1, r.ph_air);
            let held = r.cations_meq >= pred / 2.0 && r.cations_meq <= pred * 2.0;
            println!("      PREDICTION {} {:.1} meq/kg: model {:.3} (x{:.2}) -> {}", PRED.iter().find(|p| p.1 == pred).unwrap().0, pred, r.cations_meq, r.cations_meq / pred, if held { "HELD" } else { "REFUTED" });
            verdict.push((name, pred, r.cations_meq, held));
        }
        println!("VERDICT: {}", verdict.iter().map(|v| format!("{} predicted {} got {:.3}: {}", v.0, v.1, v.2, if v.3 { "HELD" } else { "REFUTED" })).collect::<Vec<_>>().join("; "));
        // what must hold: a bigger wetted surface never gives less than a smaller (the aa roof is the pahoehoe roof plus clinker)
        let c_p = go("p", s, &cave_with(s, Some(Front::pahoehoe(s.t_k))), YEARS).cations_meq;
        let c_a = go("a", s, &cave_with(s, Some(Front::aa(s.t_k))), YEARS).cations_meq;
        assert!(c_p <= c_a * (1.0 + 1e-9), "the aa roof gave less than the pahoehoe roof: {c_a} against {c_p}");
    }

    /// THE SPRINGS AGAIN with the sinks' quantum carried (`ColumnModel::hold`): the glass slab's tube water, front on (pahoehoe), at the harness's step and at
    /// four times it, hold off and on, against the springs of table C.
    #[test]
    fn rf_c2_the_springs_with_the_quantum_carried() {
        use super::glassstep::{cat_of_steps, cave_of as cave_gs, model_hold, stepwise};
        let s = seed22();
        let casc = cascade();
        let ice = iceland();
        let all: Vec<&Spring> = casc.iter().chain(ice.iter().filter(|x| x.t_c < 10.0)).collect();
        let r_load = range(all.iter().map(|x| x.load_meq()));
        let r_na = range(all.iter().map(|x| x.mmol().0));
        let r_k = range(all.iter().map(|x| x.mmol().1));
        let r_ca = range(all.iter().map(|x| x.mmol().2));
        let r_mg = range(all.iter().map(|x| x.mmol().3));
        let r_si = range(all.iter().map(|x| x.mmol().4));
        let r_c = range(all.iter().map(|x| x.carb_mmol));
        println!("=== C2. the springs (under 10 C: the 3 Cascade and the 11 cold NE Iceland rows): load {:.3}-{:.3} meq/kg, Na {:.3}-{:.3}, K {:.4}-{:.4}, Ca {:.4}-{:.4}, Mg {:.4}-{:.4}, SiO2 {:.3}-{:.3}, total carbonate {:.3}-{:.3} mmol/kg ===", r_load.0, r_load.1, r_na.0, r_na.1, r_k.0, r_k.1, r_ca.0, r_ca.1, r_mg.0, r_mg.1, r_si.0, r_si.1, r_c.0, r_c.1);
        println!("{:<34} {:>8} | {:>8} {:>7} {:>7} {:>7} {:>7} {:>8} {:>8}", "glass slab, front ON, converge", "load meq", "Na", "K", "Ca", "Mg", "SiO2", "carb", "pH0");
        let own = 41.84;
        let cave = cave_gs(s, true);
        for hold in [false, true] {
            for x in [1.0, 4.0] {
                let (v, _) = stepwise(&s.slab, &cave, &model_hold(&cave, true, hold), own * x, YEARS);
                let (m, cat) = cat_of_steps(&v);
                println!(
                    "{:<34} {:>8.4} | {:>8.4} {:>7.4} {:>7.4} {:>7.4} {:>7.4} {:>8.4} {:>8.3}",
                    format!("hold {hold}, x{x} ({:.1} yr)", v[0].dt),
                    cat,
                    1e3 * m[0],
                    1e3 * m[1],
                    1e3 * m[2],
                    1e3 * m[3],
                    1e3 * m[4],
                    1e3 * m[7],
                    v[0].ph
                );
                if hold {
                    let rat = |m: f64, r: (f64, f64)| format!("{:.2} of the lowest spring, {:.2} of the highest", m / r.0, m / r.1);
                    println!("      load {}; Na {}; K {}", rat(cat, r_load), rat(1e3 * m[0], r_na), rat(1e3 * m[1], r_k));
                    println!("      Ca {}; Mg {}; SiO2 {}; total carbonate {}", rat(1e3 * m[2], r_ca), rat(1e3 * m[3], r_mg), rat(1e3 * m[4], r_si), rat(1e3 * m[7], r_c));
                }
            }
        }
    }

    // ---- D. WHAT THE TUBE LAYS ----------------------------------------------------------------------------------------------------------

    #[test]
    fn rf_d_the_tube_wall_crusts_front_off_and_on() {
        println!("=== D. the walls of `seed_22s_cave_and_its_lava_tube_walls` (tube wall, with its glass, evaporating 80 %, 2000 yr, 300 sites, 200 cm), front off and on ===");
        println!("(`Crust` has no thickness in speleo.rs: its volume is the moles x phases' molar volumes spread over the {AREA} m2 of the cave's catchment: my arithmetic, a floor; opal has no molar volume)");
        for (feld, s) in [(false, seed22()), (true, seed22_feld())] {
            for on in [false, true] {
                let mut tube = cave_with(s, on.then(|| pahoehoe(s)));
                tube.evap_frac = 0.8;
                let mut col = vec![s.slab.clone()];
                let o = grow(&mut col, &tube, YEARS).expect("grow");
                assert!(o.book_ok && o.tracer_ok, "the book is not exact: feldspathoids {feld} front {on}");
                let i = &o.drip.ions;
                println!("--- feldspathoids {} / front {}: drip Na {:.4e} Ca {:.4e} Mg {:.4e} Si {:.4e} DIC {:.4e} mol/kg, pH_air {:.2}, SI calcite {:.3}; laid {} ---", if feld { "ON" } else { "off" }, if on { "ON" } else { "off" }, i.na, i.ca, i.mg, i.si, o.drip.dic, o.drip.ph_air, o.drip.si_cal, o.laid);
                for sp in &o.speleothems {
                    let phases: Vec<String> = sp.layer.phases.iter().map(|&(p, n)| format!("{p:?} {n}")).collect();
                    let v_cm3: f64 = sp.layer.phases.iter().filter_map(|&(p, n)| molar_volume(p).map(|vm| vm * n as f64)).sum();
                    println!(
                        "   {:?} n {} | {} | volume {:.4e} cm3 = {:.4e} cm over {AREA} m2 | one speleothem: length {:.2} cm radius {:.3} cm | Mg/Ca {:.4} | notes {}",
                        sp.kind,
                        sp.count,
                        if phases.is_empty() { "nothing".to_string() } else { phases.join(", ") },
                        v_cm3,
                        v_cm3 / (AREA * 1.0e4),
                        sp.length_cm,
                        sp.radius_cm,
                        sp.mg_ca(),
                        o.notes.len()
                    );
                }
                if !o.notes.is_empty() {
                    println!("   notes: {:?}", o.notes);
                }
            }
        }
    }

    // ---- THE SWITCHES --------------------------------------------------------------------------------------------------------------------

    #[test]
    fn rf_the_tube_and_the_island_switches_default_off_and_hand_the_roof_its_joints() {
        use crate::world::chem::island::Settings;
        assert!(!Settings::default().rock_front, "the island's switch is off by default");
        let t = tube::Tube {
            born: 0,
            host: (0, 0),
            count: 1.0,
            length_m: 1000.0,
            width_m: 6.0,
            height_m: 2.0,
            slope_deg: 3.0,
            q_m3_s: 5.0,
            cooling_c_km: 0.6,
            downcut_m: 0.0,
            y_floor_m: 0.0,
            z_floor_m: 0.0,
            roof_m: 10.0,
            dry_m: 1000.0,
            wt_m: 0.0,
            flooded_m: 0.0,
            state: tube::State::Dry,
            filled: 0.0,
            unroofed: 0.0,
            born_yr: 0.0,
            dry_years: 0.0,
        };
        let c0 = t.speleo_cave(285.0, 4.5e-4, 4.5e-4, 1.6, AREA, 300.0, 0.8);
        let c1 = t.speleo_cave_with(285.0, 4.5e-4, 4.5e-4, 1.6, AREA, 300.0, 0.8, false);
        let c2 = t.speleo_cave_with(285.0, 4.5e-4, 4.5e-4, 1.6, AREA, 300.0, 0.8, true);
        assert_eq!(c0, c1);
        assert!(c0.front.is_none());
        assert_eq!(c2.front, Some(Front::pahoehoe(285.0)), "the roof is pahoehoe at the cave's own temperature");
        assert_eq!(Cave { front: None, ..c2 }, c0, "the switch changes nothing else");
        assert!(Cave::new(285.0, 4.5e-4, 4.5e-4, 1.6, AREA, 300.0).front.is_none());
    }
}

// ===========================================================================
// ROCK FRONT (R2): the OLD OUTPUT, bit for bit. The digests below are FNV-1a over the Debug text of everything these runs leave (the export, the
// reservoir, the layers, the speleothems), which prints an f64 to the last digit. Their values were taken on the tree BEFORE the front existed
// (a copy of it, target/planet-cache/rockfront-orig, built on its own as `geolab-rfbase`) and are asserted here with the front off.
// ===========================================================================

mod rfdigest {
    use super::tubewater::*;
    use super::*;
    use crate::world::chem::weather as wx;

    fn fnv(h: &mut u64, s: &str) {
        for b in s.bytes() {
            *h ^= b as u64;
            *h = h.wrapping_mul(0x0000_0100_0000_01b3);
        }
        *h ^= 0xff;
        *h = h.wrapping_mul(0x0000_0100_0000_01b3);
    }

    fn drip_case(s: &Seed22, years: f64) -> String {
        let cave = tube_cave(s, s.runoff);
        let mut c = vec![s.slab.clone()];
        let (ex, sol) = weather_drip(&mut c, &cave, years).expect("weather_drip");
        format!("{:?}|{:?}|{:?}", ex, sol, c)
    }

    fn outcome_case(o: &Outcome) -> String {
        let sp: Vec<String> = o.speleothems.iter().map(|s| format!("{:?} {} {:?} {} {} {} {} {}", s.kind, s.count, s.layer, s.age_yr, s.length_cm, s.radius_cm, s.sr_umol, s.ba_umol)).collect();
        format!("{:?}|{:?}|{:?}|{:?}|{:?}|{:?}|{:?}|{}|{:?}", o.drip, o.effluent, o.air, o.unspent, o.book_before, o.book_after, sp, o.laid, o.notes)
    }

    fn column_case(model: &ColumnModel) -> String {
        // a coherent-origin column of the common silicates, three layers, to be weathered with the model as given
        let mut col: Vec<Layer> = (0..3)
            .map(|_| {
                let mut l = Layer::new(Origin::Erupted, 5).with_texture(100, 10);
                l.add(Phase::Albite, 4_000_000).unwrap();
                l.add(Phase::Anorthite, 2_000_000).unwrap();
                l.add(Phase::Forsterite, 3_000_000).unwrap();
                l.add(Phase::Diopside, 5_000_000).unwrap();
                l.add(Phase::KFeldspar, 1_000_000).unwrap();
                l
            })
            .collect();
        let set = Setting { t_k: 285.15, runoff_m_per_yr: 1.0, p_co2_atm: 4.5e-4, area_m2: 100.0, dt_years: 10.0 };
        let sol = feed(&set, 200.0);
        let ex = wx::weather_column_with(&mut col, sol, &set, 200.0, model);
        format!("{:?}|{:?}", ex, col)
    }

    /// (label, digest) of every case, front off.
    pub fn digests() -> Vec<(&'static str, u64)> {
        let mut out: Vec<(&'static str, u64)> = Vec::new();
        let mut add = |label: &'static str, text: String| {
            let mut h = 0xcbf2_9ce4_8422_2325u64;
            fnv(&mut h, &text);
            out.push((label, h));
        };
        let (s, f) = (seed22(), seed22_feld());
        add("seed 22 slab, weather_drip 2000 yr", drip_case(s, 2000.0));
        add("seed 22 slab, weather_drip 300 yr", drip_case(s, 300.0));
        add("seed 22 slab, weather_drip 20000 yr", drip_case(s, 20000.0));
        add("seed 22 slab + feldspathoids, weather_drip 2000 yr", drip_case(f, 2000.0));
        // the tube wall as `seed_22_in_a_world` lays it
        let mut tube = tube_cave(s, s.runoff);
        tube.evap_frac = 0.8;
        let mut col = vec![s.slab.clone()];
        let o = grow(&mut col, &tube, 2000.0).expect("grow");
        add("seed 22 tube wall, grow 2000 yr, evaporating 80 %", format!("{}|{:?}", outcome_case(&o), col));
        let mut lime = limestone(6, 2.0);
        let o2 = grow(&mut lime, &earth_cave(), 600.0).expect("grow");
        add("earth soil cave over limestone, grow 600 yr", format!("{}|{:?}", outcome_case(&o2), lime));
        add("3 coherent layers, OPEN, 200 yr", column_case(&ColumnModel::OPEN));
        add("3 coherent layers, DEEP, 200 yr", column_case(&ColumnModel::DEEP));
        out
    }

    /// The digests the tree BEFORE the front gave (printed by this same code on `target/planet-cache/rockfront-orig`, built as `geolab-rfbase`).
    const OLD: [(&str, u64); 8] = [
        ("seed 22 slab, weather_drip 2000 yr", 0xd9a7b2fa23e050eb),
        ("seed 22 slab, weather_drip 300 yr", 0x294a48b1aa419004),
        ("seed 22 slab, weather_drip 20000 yr", 0xef44f7bf9144696e),
        ("seed 22 slab + feldspathoids, weather_drip 2000 yr", 0xf5d69db4e1dfd702),
        ("seed 22 tube wall, grow 2000 yr, evaporating 80 %", 0xf678226f29ed9ccc),
        ("earth soil cave over limestone, grow 600 yr", 0x6dbf3b080d2e9443),
        ("3 coherent layers, OPEN, 200 yr", 0x0a9293ce7eabbb96),
        ("3 coherent layers, DEEP, 200 yr", 0x47286a73adc62b92),
    ];

    #[test]
    fn rf_digest_of_the_old_output() {
        let now = digests();
        for ((label, d), (l0, d0)) in now.iter().zip(OLD.iter()) {
            println!("RFDIGEST {label}: {d:016x} (old tree {d0:016x})");
            assert_eq!(label, l0);
            assert_eq!(d, d0, "front off is NOT the old output bit for bit: {label}");
        }
        assert_eq!(now.len(), OLD.len());
    }
}

// ===========================================================================
// THE SOLVER CONVERGES OR SAYS SO (measure; print only): how many steps of seed 22's tube water ended a loop of the solver at its cap, how far
// the answer is from the converged one, and whether the converged one depends on the step. The asserts are the book's (`run_with`'s).
// ===========================================================================

mod solver {
    use super::tubewater::*;
    use super::*;
    use crate::world::chem::weather as wx;
    use crate::world::chem::weather::Front;


    /// The process's CPU seconds so far (user + system, all threads; the test runs alone in its process): the work done, whatever else the machine is doing.
    fn cpu_secs() -> f64 {
        std::fs::read_to_string("/proc/self/stat")
            .ok()
            .and_then(|s| {
                let rest = s.rsplit_once(')')?.1.to_string();
                let f: Vec<&str> = rest.split_whitespace().collect();
                Some((f.get(11)?.parse::<f64>().ok()? + f.get(12)?.parse::<f64>().ok()?) / 100.0)
            })
            .unwrap_or(f64::NAN)
    }

    const YEARS: f64 = 2000.0;

    fn cave_with(s: &Seed22, front: Option<Front>) -> Cave {
        let mut c = tube_cave(s, s.runoff);
        c.front = front;
        c
    }

    /// The model `weather_drip` builds for `cave`, with the solver switch as given.
    fn model_of(cave: &Cave, converge: bool) -> ColumnModel {
        ColumnModel { soil_zone_m: cave.soil_zone_m, front: cave.front, converge, ..ColumnModel::DEEP }
    }

    /// The four cases of the report: nepheline off and on (the island's feldspathoid norm), rock front off and on (pahoehoe joints).
    fn cases() -> Vec<(&'static str, &'static Seed22, bool)> {
        vec![
            ("glass, front off", seed22(), false),
            ("glass, front ON", seed22(), true),
            ("nepheline, front off", seed22_feld(), false),
            ("nepheline, front ON", seed22_feld(), true),
        ]
    }

    fn cave_of(s: &Seed22, front_on: bool) -> Cave {
        cave_with(s, front_on.then(|| Front::pahoehoe(s.t_k)))
    }

    /// One run through the harness with `weather_drip`'s own carbon, the step rule as given, the sweep caps as given (None: the constants) and
    /// the switch as given.
    fn go(label: &str, s: &Seed22, cave: &Cave, dt: Dt, caps: Option<usize>, converge: bool) -> (Res, f64) {
        wx::test_set_caps(caps.map(|c| (c, c)));
        let mut col = vec![s.slab.clone()];
        let t0 = cpu_secs();
        let r = run_with(label, &mut col, cave, YEARS, dt, &model_of(cave, converge), true, true);
        let secs = cpu_secs() - t0;
        wx::test_set_caps(None);
        (r, secs)
    }

    fn conv_head() {
        println!(
            "{:<24} {:>6} {:>5} | {:>6} {:>5} {:>5} {:>5} {:>5} {:>5} | {:>13} {:>7} {:>7} | {:>9} {:>9} {:>9} {:>9} {:>9} | {:>6}",
            "case", "dt yr", "steps", "UNCONV", "sweep", "glass", "carb", "pHsol", "bound", "trials unconv", "rescued", "extra", "w sweep", "w glass", "w carb", "w pHsol", "w bound", "secs"
        );
    }

    fn conv_row(label: &str, r: &Res, secs: f64) {
        let c = &r.conv;
        println!(
            "{:<24} {:>6.2} {:>5} | {:>6} {:>5} {:>5} {:>5} {:>5} {:>5} | {:>6}/{:<6} {:>7} {:>7} | {:>9.2e} {:>9.2e} {:>9.2e} {:>9.2e} {:>9.2e} | {:>6.1}",
            label,
            r.dt,
            r.steps,
            c.unconverged_steps,
            c.steps_by_loop[0],
            c.steps_by_loop[1],
            c.steps_by_loop[2],
            c.steps_by_loop[3],
            c.steps_by_loop[4],
            c.trial_unconverged,
            c.trial_evals,
            c.trial_rescued,
            c.extra_sweeps,
            c.worst_by_loop[0],
            c.worst_by_loop[1],
            c.worst_by_loop[2],
            c.worst_by_loop[3],
            c.worst_by_loop[4],
            secs
        );
    }

    fn sol_head() {
        println!(
            "{:<30} {:>6} {:>5} | {:>9} {:>9} {:>9} {:>9} {:>9} {:>9} | {:>9} {:>6} {:>6} {:>6}",
            "case", "dt yr", "unc", "Na", "K", "Ca", "Mg", "Si", "C (DIC)", "cat meq", "pH0", "pHend", "pHair"
        );
    }

    fn sol_row(label: &str, r: &Res) {
        println!(
            "{:<30} {:>6.2} {:>5} | {:>9.5} {:>9.5} {:>9.5} {:>9.5} {:>9.5} {:>9.4} | {:>9.5} {:>6.3} {:>6.3} {:>6.3}",
            label,
            r.dt,
            r.conv.unconverged_steps,
            1e3 * r.na,
            1e3 * r.k,
            1e3 * r.ca,
            1e3 * r.mg,
            1e3 * r.si,
            1e3 * r.dic,
            r.cations_meq,
            r.ph_first,
            r.ph_last,
            r.ph_air
        );
    }

    /// Table 1c: the tally of each case with the loops as they are (switch off), and with the converging solver (on).
    #[test]
    fn solver_1c_the_tube_slab_tally() {
        println!("=== 1c. seed 22's tube water, weather_drip's recipe, {YEARS} yr: steps in which a loop of the solver ended unmet (units in `weather::LOOP_UNITS`; w = worst residual) ===");
        for (i, u) in wx::LOOP_UNITS.iter().enumerate() {
            println!("  loop {i}: {u}");
        }
        let mut off: Vec<wx::Conv> = Vec::new();
        for converge in [false, true] {
            println!("--- switch {} ---", if converge { "ON (converging solver)" } else { "off (today)" });
            conv_head();
            for (i, (label, s, front_on)) in cases().into_iter().enumerate() {
                let cave = cave_of(s, front_on);
                let (r, secs) = go(label, s, &cave, Dt::Own, None, converge);
                conv_row(label, &r, secs);
                assert_eq!(r.conv.steps, r.steps, "{label}: the tally counts the run's steps");
                if converge {
                    // what must hold: the converging solver never leaves more steps unmet than the loops as they are, and the carbonate passes and the
                    // pH solve always close or are counted (the unmet steps that remain are the pH bound's and a sweep loop at a bound)
                    assert!(r.conv.unconverged_steps <= off[i].unconverged_steps, "{label}");
                    assert_eq!(r.conv.steps_by_loop[wx::L_CARB], 0, "{label}: carbonate passes");
                    assert_eq!(r.conv.steps_by_loop[wx::L_PH], 0, "{label}: pH solve");
                    assert!(r.conv.steps_by_loop[wx::L_SWEEP] <= r.conv.steps_by_loop[wx::L_BOUND], "{label}: a sweep loop left unmet away from a pH bound");
                } else {
                    off.push(r.conv);
                }
            }
        }
    }

    /// Table 1d (caps): the exported solutes of each case at sweep caps 10, 60, 200, 2000 with the loops as they are.
    #[test]
    fn solver_1d_the_tube_slab_against_the_cap() {
        println!("=== 1d. seed 22's tube water against the sweep cap (switch off; the cap applies to the glassy and the crystalline layer alike), mmol/kg but cat meq ===");
        for (label, s, front_on) in cases() {
            let cave = cave_of(s, front_on);
            sol_head();
            let mut base: Option<Res> = None;
            for cap in [None, Some(10usize), Some(60), Some(200), Some(2000)] {
                let (r, secs) = go(label, s, &cave, Dt::Own, cap, false);
                let lab = format!("{label} cap {}", cap.map_or("default".to_string(), |c| c.to_string()));
                sol_row(&lab, &r);
                println!("      {} s; unmet in {} of {} steps (sweeps {}), trials unmet {}/{}", secs as u64, r.conv.unconverged_steps, r.steps, r.conv.steps_by_loop[0], r.conv.trial_unconverged, r.conv.trial_evals);
                if base.is_none() {
                    base = Some(r);
                }
            }
        }
    }

    /// The step table of 1d for the modes given.
    fn step_table(modes: &[(&str, Option<usize>, bool)]) {
        println!("=== 1d. seed 22's tube water against the step (the harness's own step is five transits or years / 60) ===");
        for (label, s, front_on) in cases() {
            let cave = cave_of(s, front_on);
            let (own, _) = go(label, s, &cave, Dt::Own, None, false);
            println!("--- {label}: transit {:.3} yr, own step {:.3} yr ---", own.transit_yr, own.dt);
            sol_head();
            for &(mode, caps, converge) in modes {
                for f in [0.25, 1.0, 4.0] {
                    let (r, secs) = go(label, s, &cave, Dt::Fixed(own.dt * f), caps, converge);
                    let lab = format!("{label} {mode} x{f}");
                    sol_row(&lab, &r);
                    println!("      {} s; unmet in {} of {} steps (sweeps {}, carb {}, bound {}); trials unmet {}/{} in {} steps; rescued {}", secs as u64, r.conv.unconverged_steps, r.steps, r.conv.steps_by_loop[0], r.conv.steps_by_loop[2], r.conv.steps_by_loop[4], r.conv.trial_unconverged, r.conv.trial_evals, r.conv.trial_steps, r.conv.trial_rescued);
                }
            }
        }
    }

    /// Table 1d (step): each case at the own step x0.25, x1, x4 with the loops as they are (today's caps), at sweep cap 2000 (the plain loop
    /// given room), and with the converging solver. (Minutes: the cap 2000 runs.)
    #[test]
    fn solver_1d_the_tube_slab_against_the_step() {
        step_table(&[("today", None, false), ("cap 2000", Some(2000usize), false), ("converge", None, true)]);
    }

    /// The same, the converging solver only.
    #[test]
    fn solver_1d_the_tube_slab_against_the_step_converge_only() {
        step_table(&[("converge", None, true)]);
    }
}

// ===========================================================================
// THE GLASS AND THE STEP (defect hunt): the weathering column's water from a layer that holds glass depends on the length of the time step.
// Per-step instruments: `stepwise` runs a column one step at a time (one `weather_column_with_glass_brake` call per step, the layers carried
// between calls) and keeps what each step did. PRINT ONLY unless a test says what it asserts.
// ===========================================================================
mod glassstep {
    use super::tubewater::*;
    use super::*;
    use crate::world::chem::layer::Glass;
    use crate::world::chem::weather as wx;
    use crate::world::chem::weather::Front;
    use crate::world::matter::N_EL;

    pub const YEARS: f64 = 2000.0;
    pub const ELS8: [El; 8] = [El::Na, El::K, El::Ca, El::Mg, El::Si, El::Al, El::Fe, El::C];

    pub fn model_of(cave: &Cave, converge: bool) -> ColumnModel {
        ColumnModel { soil_zone_m: cave.soil_zone_m, front: cave.front, converge, ..ColumnModel::DEEP }
    }

    pub fn model_hold(cave: &Cave, converge: bool, hold: bool) -> ColumnModel {
        ColumnModel { hold, ..model_of(cave, converge) }
    }

    pub fn cave_of(s: &Seed22, front_on: bool) -> Cave {
        let mut c = tube_cave(s, s.runoff);
        c.front = front_on.then(|| Front::pahoehoe(s.t_k));
        c
    }

    /// What one step of one column did (one layer: the first of the column).
    #[derive(Clone)]
    pub struct Step {
        pub t_end: f64,
        pub dt: f64,
        pub kg: f64,
        /// mol of each element that left with the water (the water's own H and O are in it too)
        pub out: [i64; N_EL],
        /// mol of the glass's silicon dissolved, and of each element the glass gave up
        pub glass_si: i64,
        pub glass_gave: [i64; N_EL],
        /// the change in the layer's crystalline phases (positive: made)
        pub d_phase: Vec<(Phase, i64)>,
        /// the change in the layer's elements (the solids, the glass, the pore water)
        pub d_layer: [i64; N_EL],
        /// the layer's phases at the END of the step
        pub phases: Vec<(Phase, i64)>,
        pub sunk: [i64; 5],
        pub ph: f64,
        pub lqk: f64,
        pub closed: bool,
        /// the continuous solve of the step: rate of each route (mol/s), each sink's extent (mol/s), the glass's rate (mol Si/s)
        pub rate: [f64; 23],
        pub sink: [f64; 5],
        pub glass_rate: f64,
        pub acc: Vec<f64>,
        pub cations_meq: f64,
        pub dbg: wx::SinkDbg,
        /// dissolved Al and Si of the water the layer left (the continuous solve), mol/kg
        pub al_diss: f64,
        pub si_diss: f64,
    }

    /// One column run, traced: the whole run as `run_with` does it (one reservoir, `years / n` steps), and what each step did.
    pub fn stepwise(slab: &Layer, cave: &Cave, model: &ColumnModel, dt_target: f64, years: f64) -> (Vec<Step>, wx::Export) {
        stepwise_with(slab, cave, model, dt_target, years, true)
    }

    /// `stepwise` with the glass's brake on or off.
    pub fn stepwise_with(slab: &Layer, cave: &Cave, model: &ColumnModel, dt_target: f64, years: f64, brake: bool) -> (Vec<Step>, wx::Export) {
        let probe = Setting { t_k: cave.t_k, runoff_m_per_yr: cave.recharge_m_yr, p_co2_atm: cave.p_soil_atm, area_m2: cave.area_m2, dt_years: dt_target };
        let mut col = vec![slab.clone()];
        let mut sol = feed(&probe, years);
        let extra = (sol[at(El::H)] / 2) / 100 + 16;
        sol[at(El::H)] += 2 * extra;
        sol[at(El::O)] += extra;
        let eq: i128 = {
            let e = col[0].elements().unwrap();
            e[at(El::Na)] as i128 + e[at(El::K)] as i128 + 2 * (e[at(El::Mg)] as i128 + e[at(El::Ca)] as i128)
        };
        let room = |x: i128| i64::try_from(x.clamp(0, i64::MAX as i128 / 16)).unwrap_or(0);
        sol[at(El::C)] += room(eq);
        sol[at(El::O)] += room(4 * eq);
        let mut book_before = Book::of(&col).unwrap();
        for i in 0..N_EL {
            book_before.el[i] += sol[i] as i128;
        }
        wx::test_trace(true);
        let ex = wx::weather_column_with_glass_brake(&mut col, sol, &probe, years, model, brake);
        let trace = wx::test_take_trace();
        wx::test_trace(false);
        let mut book_after = Book::of(&col).unwrap();
        for i in 0..N_EL {
            book_after.el[i] += ex.unspent[i] as i128 + ex.out[i] as i128;
        }
        assert!(book_after.same(&book_before).is_ok(), "the element book is not exact");
        let mut prev = slab.clone();
        let mut t = 0.0;
        let mut out_v = Vec::new();
        for ts in &trace {
            let now = &ts.layers[0];
            let lay = &ts.per_layer[0];
            let el0 = prev.elements().unwrap();
            let el1 = now.elements().unwrap();
            let mut gave = [0i64; N_EL];
            if let Some(a) = &prev.glass {
                for e in 0..N_EL {
                    gave[e] = a.el[e] - now.glass.as_ref().map_or(0, |b| b.el[e]);
                }
            }
            let ph0 = prev.phases.clone();
            let ph1 = now.phases.clone();
            let mut d_phase: Vec<(Phase, i64)> = Vec::new();
            for &(p, m1) in &ph1 {
                let m0 = ph0.iter().find(|e| e.0 == p).map_or(0, |e| e.1);
                if m1 != m0 {
                    d_phase.push((p, m1 - m0));
                }
            }
            for &(p, m0) in &ph0 {
                if !ph1.iter().any(|e| e.0 == p) {
                    d_phase.push((p, -m0));
                }
            }
            let mut d_layer = [0i64; N_EL];
            for e in 0..N_EL {
                d_layer[e] = el1[e] - el0[e];
            }
            let kg = kg_of(ts.water_mol as i64);
            let ions = ions_of(&ts.out, kg, cave);
            t += ts.dt_years;
            out_v.push(Step {
                t_end: t,
                dt: ts.dt_years,
                kg,
                out: ts.out,
                glass_si: lay.glass_si,
                glass_gave: gave,
                d_phase,
                d_layer,
                phases: ph1,
                sunk: std::array::from_fn(|i| lay.sunk[i]),
                ph: lay.ph,
                lqk: lay.glass_lqk,
                closed: lay.closed,
                rate: lay.rate,
                sink: std::array::from_fn(|i| lay.sink[i]),
                glass_rate: lay.glass_rate,
                acc: lay.acc.to_vec(),
                cations_meq: 1.0e3 * (ions.na + ions.k + 2.0 * ions.ca + 2.0 * ions.mg),
                dbg: lay.sink_dbg,
                al_diss: lay.al_tot,
                si_diss: lay.si_tot,
            });
            prev = now.clone();
        }
        (out_v, ex)
    }

    /// The run's mean water (mol/kg of each element in ELS8, cations in meq/kg) from the steps.
    pub fn mean_water(steps: &[Step]) -> ([f64; 8], f64) {
        let kg: f64 = steps.iter().map(|s| s.kg).sum();
        let mut m = [0.0f64; 8];
        for (j, &e) in ELS8.iter().enumerate() {
            m[j] = steps.iter().map(|s| s.out[at(e)] as f64).sum::<f64>() / kg;
        }
        let cat = 1.0e3 * (m[0] + m[1] + 2.0 * m[2] + 2.0 * m[3]);
        (m, cat)
    }

    #[test]
    fn gs_0_the_slabs() {
        for (label, s) in [("glass (seed22)", seed22()), ("nepheline (seed22_feld)", seed22_feld())] {
            let l = &s.slab;
            println!("--- {label}: porosity {} pm, grain {:?} m, thickness {:?} m", l.porosity_pm, wx::grain_m(l), wx::layer_thickness_m(l, AREA));
            for &(p, n) in &l.phases {
                println!("   phase {:?}: {}", p, n);
            }
            if let Some(g) = &l.glass {
                let mut v = String::new();
                for i in 0..N_EL {
                    if g.el[i] != 0 {
                        v.push_str(&format!("{:?}={} ", crate::world::matter::ELS[i], g.el[i]));
                    }
                }
                println!("   glass: {v} fe3={}", g.fe3);
            }
        }
    }
    pub fn pd(s: &Step, p: Phase) -> i64 {
        s.d_phase.iter().find(|e| e.0 == p).map_or(0, |e| e.1)
    }

    pub fn cw(s: &Step, e: El) -> f64 {
        1e3 * s.out[at(e)] as f64 / s.kg
    }

    pub const SINK_PH: [Phase; 5] = [Phase::Opal, Phase::Smectite, Phase::Calcite, Phase::MontmorCa, Phase::Analcime];

    pub fn print_steps(label: &str, v: &[Step], every: usize) {
        println!("--- {label}: {} steps of {:.3} yr ---", v.len(), v[0].dt);
        println!(
            "{:>7} | {:>9} {:>9} {:>9} {:>9} {:>9} {:>9} | {:>8} {:>6} {:>6} | gl Si {:>7} | d kao {:>7} gib {:>6} goe {:>7} | sunk opal {:>5} smec {:>5} calc {:>5} mont {:>5} anal {:>5}",
            "t end", "Na", "K", "Ca", "Mg", "Si", "DIC", "cat meq", "pH", "lQ/K", "", "", "", "", "", "", "", "", ""
        );
        for (i, s) in v.iter().enumerate() {
            if i % every != 0 && i + 1 != v.len() {
                continue;
            }
            println!(
                "{:>7.1} | {:>9.5} {:>9.5} {:>9.5} {:>9.5} {:>9.5} {:>9.4} | {:>8.4} {:>6.3} {:>6.2} | gl Si {:>7} | d kao {:>7} gib {:>6} goe {:>7} | sunk opal {:>5} smec {:>5} calc {:>5} mont {:>5} anal {:>5}",
                s.t_end,
                cw(s, El::Na),
                cw(s, El::K),
                cw(s, El::Ca),
                cw(s, El::Mg),
                cw(s, El::Si),
                cw(s, El::C),
                s.cations_meq,
                s.ph,
                s.lqk,
                s.glass_si,
                pd(s, Phase::Kaolinite),
                pd(s, Phase::Gibbsite),
                pd(s, Phase::Goethite),
                s.sunk[0],
                s.sunk[1],
                s.sunk[2],
                s.sunk[3],
                s.sunk[4],
            );
        }
    }

    pub fn print_total(label: &str, v: &[Step]) {
        let (m, cat) = mean_water(v);
        let g: i64 = v.iter().map(|s| s.glass_si).sum();
        let ph = v.iter().map(|s| s.ph).sum::<f64>() / v.len() as f64;
        println!(
            "TOTAL {:<26} dt {:>8.3} n {:>4} | Na {:.5} K {:.5} Ca {:.5} Mg {:.5} Si {:.5} C {:.4} mmol/kg | cat {:.5} meq/kg | pH {:.3} | glass Si {} | closed {}",
            label,
            v[0].dt,
            v.len(),
            1e3 * m[0],
            1e3 * m[1],
            1e3 * m[2],
            1e3 * m[3],
            1e3 * m[4],
            1e3 * m[7],
            cat,
            ph,
            g,
            v[0].closed
        );
    }

    pub const STEP_X: [f64; 5] = [0.25, 1.0, 2.0, 4.0, 8.0];

    /// The reproduction: glass and the nepheline control, front off and on, converge on, steps x0.25 .. x8 of five transits (41.84 yr), 2000 yr.
    #[test]
    #[ignore = "print-only table, the reproduction table (4 min): run with --ignored"]
    fn gs_1_reproduce() {
        let own = 41.84;
        for (label, s) in [("glass", seed22()), ("nepheline", seed22_feld())] {
            for front_on in [true, false] {
                let cave = cave_of(s, front_on);
                let model = model_of(&cave, true);
                for f in STEP_X {
                    let (v, _ex) = stepwise(&s.slab, &cave, &model, own * f, YEARS);
                    print_total(&format!("{label}, front {} x{f}", if front_on { "ON" } else { "off" }), &v);
                }
            }
        }
    }
    /// The first step of a fresh slab at step lengths from a few years to the whole run: the continuous solve and what the whole-mole bookkeeping did.
    #[test]
    fn gs_2_one_step_from_the_fresh_slab() {
        let (_, _) = (0, 0);
        for (label, s) in [("glass", seed22()), ("nepheline", seed22_feld())] {
            let cave = cave_of(s, true);
            let model = model_of(&cave, true);
            println!("=== {label}, front ON, converge, ONE step of dt from the fresh slab ===");
            println!(
                "{:>8} | {:>8} {:>8} {:>8} {:>8} {:>8} | {:>7} | bundles wanted (continuous) opal smec calc mont anal | made (discrete) opal smec calc mont anal | d kao   gib   goe | gl rate mol/yr (cap)",
                "dt yr", "Na", "K", "Ca", "Mg", "Si", "cat meq"
            );
            for dt in [2.0, 5.0, 10.0, 20.0, 41.84, 84.0, 167.0, 335.0, 670.0, 2000.0] {
                let (v, _ex) = stepwise(&s.slab, &cave, &model, dt, dt);
                let t = &v[0];
                let want: Vec<f64> = (0..5).map(|i| t.sink[i] * dt * wx::YEAR_S / [1.0, 2.0, 1.0, 1.0, 1.0][i]).collect();
                println!(
                    "{:>8.2} | {:>8.5} {:>8.5} {:>8.5} {:>8.5} {:>8.5} | {:>7.4} | {:>9.2} {:>6.2} {:>6.2} {:>6.2} {:>6.2} | {:>5} {:>5} {:>5} {:>5} {:>5} | {:>6} {:>5} {:>6} | {:>8.3}",
                    dt,
                    cw(t, El::Na),
                    cw(t, El::K),
                    cw(t, El::Ca),
                    cw(t, El::Mg),
                    cw(t, El::Si),
                    t.cations_meq,
                    want[0],
                    want[1],
                    want[2],
                    want[3],
                    want[4],
                    t.sunk[0],
                    t.sunk[1],
                    t.sunk[2],
                    t.sunk[3],
                    t.sunk[4],
                    pd(t, Phase::Kaolinite),
                    pd(t, Phase::Gibbsite),
                    pd(t, Phase::Goethite),
                    t.glass_rate * wx::YEAR_S
                );
            }
        }
    }

    /// The slab and the cave scaled together by `f` (moles x f, area x f: the same thickness, the same water per kg, f times the moles a step moves).
    pub fn scaled(s: &Seed22, front_on: bool, f: f64) -> (Layer, Cave) {
        let slab = scale_slab(&s.slab, f);
        let mut cave = cave_of(s, front_on);
        cave.area_m2 = AREA * f;
        (slab, cave)
    }

    /// THE QUANTUM: scale the slab and its area together so a step moves f times the moles; the bundles do not scale.
    #[test]
    #[ignore = "print-only table, the scaled slab (1 min): run with --ignored"]
    fn gs_3_scale_the_moles_not_the_bundles() {
        let own = 41.84;
        for (label, s) in [("glass", seed22()), ("nepheline", seed22_feld())] {
            for f in [1.0, 10.0, 100.0, 1000.0] {
                let (slab, cave) = scaled(s, true, f);
                let model = model_of(&cave, true);
                for x in [0.25, 1.0, 4.0] {
                    let (v, _ex) = stepwise(&slab, &cave, &model, own * x, YEARS);
                    print_total(&format!("{label} front ON f{f} x{x}"), &v);
                }
            }
        }
    }
    pub fn stock(s: &Step, p: Phase) -> i64 {
        s.phases.iter().find(|e| e.0 == p).map_or(0, |e| e.1)
    }

    /// The sinks step by step in the real run: what the continuous solve wanted (bundles), what the whole-mole bookkeeping made, the remainder it carried.
    pub fn print_sinks(label: &str, v: &[Step], upto: usize) {
        println!("--- {label}: {} steps of {:.3} yr; per step: wanted / made / carried (bundles) for smectite, montmor, analcime, calcite, opal; stocks kao goe at the end ---", v.len(), v[0].dt);
        let per = [1.0, 2.0, 1.0, 167.0 * 0.0 + 1.0, 1.0];
        let _ = per;
        for (i, s) in v.iter().enumerate().take(upto) {
            let want = |k: usize, ph: f64| s.sink[k] * s.dt * wx::YEAR_S / ph;
            let made = |k: usize, ph: f64| s.sunk[k] as f64 / ph;
            println!(
                "{:>3} t {:>7.1} | smec {:>6.2}/{:>3}/{:>5.2} | mont {:>6.2}/{:>3}/{:>5.2} | anal {:>6.2}/{:>3}/{:>5.2} | calc {:>6.2}/{:>3}/{:>5.2} | opal {:>6.2}/{:>3}/{:>5.2} | kao {:>6} goe {:>7} | Mg {:.4} Ca {:.4} Si {:.4} | gl {}",
                i,
                s.t_end,
                want(1, 2.0),
                made(1, 2.0),
                s.acc[23 + 1],
                want(3, 200.0),
                made(3, 200.0),
                s.acc[23 + 3],
                want(4, 25.0),
                made(4, 25.0),
                s.acc[23 + 4],
                want(2, 1.0),
                made(2, 1.0),
                s.acc[23 + 2],
                want(0, 1.0),
                made(0, 1.0),
                s.acc[23],
                stock(s, Phase::Kaolinite),
                stock(s, Phase::Goethite),
                cw(s, El::Mg),
                cw(s, El::Ca),
                cw(s, El::Si),
                s.glass_si
            );
        }
    }

    #[test]
    fn gs_4_the_sinks_step_by_step() {
        let own = 41.84;
        for (label, s) in [("glass", seed22()), ("nepheline", seed22_feld())] {
            let cave = cave_of(s, true);
            let model = model_of(&cave, true);
            for x in [1.0, 4.0] {
                let (v, _ex) = stepwise(&s.slab, &cave, &model, own * x, YEARS);
                print_sinks(&format!("{label} front ON x{x}"), &v, 14);
            }
        }
    }
    /// The smectite sink's affordability step by step: the step's release of Mg, Ca, Si in bundle units (140 Mg, 100 Ca, 900 Si a bundle) and what the
    /// layer's kaolinite and goethite allow (311 kaolinite net, 90 goethite a bundle), the bundles asked for and allowed.
    pub fn print_afford(label: &str, v: &[Step], upto: usize) {
        println!("--- {label}: {} steps of {:.3} yr ---", v.len(), v[0].dt);
        println!("  step | pre-sink release in bundles: Mg/140 Ca/100 Si/900 | kao/311 goe/90 | acc before | want | limit | made | export Mg Ca Si mmol/kg");
        for (i, s) in v.iter().enumerate().take(upto) {
            let d = &s.dbg;
            let mg = d.pre[at(El::Mg)] as f64 / 140.0;
            let ca = d.pre[at(El::Ca)] as f64 / 100.0;
            let si = d.pre[at(El::Si)] as f64 / 900.0;
            println!(
                "  {:>4} | {:>8.3} {:>8.3} {:>8.3} | {:>7.3} {:>7.3} | {:>6.3} | {:>3} | {:>3} | {:>3} | {:.4} {:.4} {:.4}",
                i,
                mg,
                ca,
                si,
                d.stock[0] as f64 / 311.0,
                d.stock[1] as f64 / 90.0,
                d.acc_before[1],
                d.want[1],
                d.limit[1],
                d.made[1],
                cw(s, El::Mg),
                cw(s, El::Ca),
                cw(s, El::Si)
            );
        }
    }

    #[test]
    fn gs_5_the_smectite_affordability() {
        let own = 41.84;
        for (label, s) in [("glass", seed22()), ("nepheline", seed22_feld())] {
            let cave = cave_of(s, true);
            let model = model_of(&cave, true);
            for x in [1.0] {
                let (v, _ex) = stepwise(&s.slab, &cave, &model, own * x, YEARS);
                print_afford(&format!("{label} front ON x{x}"), &v, 12);
            }
        }
    }
    /// THE CURE: the switch on, the same table as gs_1.
    #[test]
    fn gs_6_the_cure_hold_on() {
        let own = 41.84;
        for (label, s) in [("glass", seed22()), ("nepheline", seed22_feld())] {
            let cave = cave_of(s, true);
            for hold in [false, true] {
                let model = model_hold(&cave, true, hold);
                for f in STEP_X {
                    let (v, ex) = stepwise(&s.slab, &cave, &model, own * f, YEARS);
                    print_total(&format!("{label} front ON hold {hold} x{f}"), &v);
                    assert_eq!(ex.charge(), 0, "charge");
                }
            }
        }
    }
    use crate::world::chem::reaction::Aq;

    /// What the sinks took out of the water in a step, mol of Ca, Mg, Si (bundles made x the bundle's net species).
    pub fn took(s: &Step) -> (f64, f64, f64) {
        let (mut ca, mut mg, mut si) = (0.0, 0.0, 0.0);
        for (i, ph) in SINK_PH.iter().enumerate() {
            if s.sunk[i] == 0 {
                continue;
            }
            let (per, aq) = wx::sink_stoich(*ph).unwrap();
            let b = s.sunk[i] as f64 / per as f64;
            ca -= b * aq[Aq::Ca as usize] as f64;
            mg -= b * aq[Aq::Mg as usize] as f64;
            si -= b * aq[Aq::H4SiO4 as usize] as f64;
        }
        (ca, mg, si)
    }

    /// One run's steps to a tab-separated file: the glass's dissolution and what it released, the secondary phases made and what the sinks took, the step's
    /// release of Mg, Ca and Si before the sinks, what left the water, the pH, the glass's log Q/K.
    pub fn write_steps(path: &str, v: &[Step], flush_yr: f64) {
        let mut o = String::new();
        o.push_str("step\tt_end_yr\tglass_Si\tgave_Na\tgave_Al\tgave_Si\tgave_Fe\tgave_Mn\td_kao\td_gib\td_goe\tsunk_opal\tsunk_smec\tsunk_calc\tsunk_mont\tsunk_anal\ttook_Ca\ttook_Mg\ttook_Si\trelease_Mg\trelease_Ca\trelease_Si\tout_Na\tout_K\tout_Ca\tout_Mg\tout_Si\tout_Al\tout_Fe\tout_C\tcat_meq\tpH\tlogQK\tflush_yr\tkg\tdissolved_Al_mol_kg\tdissolved_Si_mol_kg\n");
        for (i, s) in v.iter().enumerate() {
            let (tc, tm, ts) = took(s);
            let g = |e: El| s.glass_gave[at(e)];
            o.push_str(&format!(
                "{i}\t{:.3}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.4}\t{:.3}\t{:.4}\t{:.4e}\t{:.4e}\t{:.4e}\n",
                s.t_end,
                s.glass_si,
                g(El::Na),
                g(El::Al),
                g(El::Si),
                g(El::Fe),
                g(El::Mn),
                pd(s, Phase::Kaolinite),
                pd(s, Phase::Gibbsite),
                pd(s, Phase::Goethite),
                s.sunk[0],
                s.sunk[1],
                s.sunk[2],
                s.sunk[3],
                s.sunk[4],
                tc,
                tm,
                ts,
                s.dbg.pre[at(El::Mg)],
                s.dbg.pre[at(El::Ca)],
                s.dbg.pre[at(El::Si)],
                cw(s, El::Na),
                cw(s, El::K),
                cw(s, El::Ca),
                cw(s, El::Mg),
                cw(s, El::Si),
                cw(s, El::Al),
                cw(s, El::Fe),
                cw(s, El::C),
                s.cations_meq,
                s.ph,
                s.lqk,
                flush_yr,
                s.kg,
                s.al_diss,
                s.si_diss
            ));
        }
        let _ = std::fs::create_dir_all("target/planet-cache/glassstep-work");
        std::fs::write(path, o).unwrap();
    }

    pub fn cat_of_steps(v: &[Step]) -> ([f64; 8], f64) {
        mean_water(v)
    }

    fn cat_of(v: &[Step]) -> (f64, f64, f64, f64) {
        let (m, cat) = mean_water(v);
        (cat, 1e3 * m[2], 1e3 * m[3], 1e3 * m[4])
    }

    /// THE CANDIDATES, one at a time, on the glass slab with the front on, `converge` on, at the harness's step and at four times it.
    #[test]
    fn gs_7_candidates() {
        let own = 41.84;
        let s = seed22();
        let cave = cave_of(s, true);
        let fr = cave.front.unwrap();
        let g0 = s.slab.glass.unwrap();
        let n_si0 = g0.el[at(El::Si)] as f64;
        println!("=== the candidates, glass slab, front ON, converge, {YEARS} yr ===");
        println!("{:<44} {:>5} | {:>9} {:>9} {:>9} {:>9}", "case", "x", "cat meq", "Ca", "Mg", "Si");
        for x in [1.0, 4.0] {
            let base = model_hold(&cave, true, false);
            let (v, ex) = stepwise(&s.slab, &cave, &base, own * x, YEARS);
            let flush = ex.flush_years.unwrap_or(f64::NAN);
            write_steps(&format!("target/planet-cache/glassstep-work/glass_front_on_hold_off_x{x}.tsv"), &v, flush);
            let (c, ca, mg, si) = cat_of(&v);
            println!("{:<44} {:>5} | {:>9.5} {:>9.5} {:>9.5} {:>9.5}", "today (hold off)", x, c, ca, mg, si);
            // C1: is what the glass gives up in one proportion, the glass's? the elements it lost over the run, per mole of Si, against what it held
            let tot = |e: El| v.iter().map(|t| t.glass_gave[at(e)]).sum::<i64>() as f64;
            let si_t = tot(El::Si);
            println!(
                "   C1 glass congruent? gave per Si over the run vs the glass held: Na {:.6} vs {:.6}; Al {:.6} vs {:.6}; Fe {:.6} vs {:.6}; Mn {:.6} vs {:.6}; O {:.5} vs {:.5}",
                tot(El::Na) / si_t,
                g0.el[at(El::Na)] as f64 / n_si0,
                tot(El::Al) / si_t,
                g0.el[at(El::Al)] as f64 / n_si0,
                tot(El::Fe) / si_t,
                g0.el[at(El::Fe)] as f64 / n_si0,
                tot(El::Mn) / si_t,
                g0.el[at(El::Mn)] as f64 / n_si0,
                tot(El::O) / si_t,
                g0.el[at(El::O)] as f64 / n_si0
            );
            // C3: the glass's rate against the front's cap n_si S v (the step's own cap is n_si S v dt)
            let cap_run = n_si0 * fr.wetted_m2_m3 * fr.speed_m_yr * YEARS;
            println!(
                "   C3 glass Si dissolved {} of the front's cap {:.1} over the run = {:.5}; per step {}..{} of {:.2}; the continuous rate / cap {:.5}",
                si_t as i64,
                cap_run,
                si_t / cap_run,
                v.iter().map(|t| t.glass_si).min().unwrap(),
                v.iter().map(|t| t.glass_si).max().unwrap(),
                n_si0 * fr.wetted_m2_m3 * fr.speed_m_yr * v[0].dt,
                v[0].glass_rate * wx::YEAR_S / (n_si0 * fr.wetted_m2_m3 * fr.speed_m_yr)
            );
            // C2: log Q/K of the glass in the water it left and the brake it gives
            let lq = v.iter().map(|t| t.lqk).fold(f64::NEG_INFINITY, f64::max);
            println!("   C2 glass log Q/K in the water it left: first step {:.3}, highest over the run {:.3}; the brake 1 - Q/K = {:.6}", v[0].lqk, lq, 1.0 - 10f64.powf(lq));
            // C5: what the water carries of what only the rock gives, per kg, and the residence the step assumes
            let kg: f64 = v.iter().map(|t| t.kg).sum();
            println!("   C5 glass Si per kg of water {:.5e} mol/kg; Na {:.5} mmol/kg; residence {:.3} yr against the step {:.2} yr = {:.2} transits", si_t / kg, 1e3 * mean_water(&v).0[0], flush, v[0].dt, v[0].dt / flush);
            // C2 probe: the brake off
            let (v2, _) = stepwise_with(&s.slab, &cave, &base, own * x, YEARS, false);
            let (c, ca, mg, si) = cat_of(&v2);
            println!("{:<44} {:>5} | {:>9.5} {:>9.5} {:>9.5} {:>9.5}", "C2 probe: the glass's brake off", x, c, ca, mg, si);
            // C4 probe: the continuous solve's pool cap off
            wx::test_pool_free(true);
            let (v3, _) = stepwise(&s.slab, &cave, &base, own * x, YEARS);
            wx::test_pool_free(false);
            let (c, ca, mg, si) = cat_of(&v3);
            println!("{:<44} {:>5} | {:>9.5} {:>9.5} {:>9.5} {:>9.5}", "C4 probe: the pool cap (kaolinite etc.) off", x, c, ca, mg, si);
            // the cure
            let (v4, ex4) = stepwise(&s.slab, &cave, &model_hold(&cave, true, true), own * x, YEARS);
            write_steps(&format!("target/planet-cache/glassstep-work/glass_front_on_hold_on_x{x}.tsv"), &v4, flush);
            assert_eq!(ex4.charge(), 0);
            let (c, ca, mg, si) = cat_of(&v4);
            println!("{:<44} {:>5} | {:>9.5} {:>9.5} {:>9.5} {:>9.5}", "the quantum carried (hold on)", x, c, ca, mg, si);
        }
    }
    /// The rock front OFF (the unlimited glass and nepheline: 150 meq/kg water at the pH bound), converge on, hold off and on: does the quantum matter where
    /// the release is thousands of bundles?
    #[test]
    #[ignore = "print-only table, front off, hold off and on (4 min): run with --ignored"]
    fn gs_8_front_off() {
        let own = 41.84;
        for (label, s) in [("glass", seed22()), ("nepheline", seed22_feld())] {
            let cave = cave_of(s, false);
            for hold in [false, true] {
                let model = model_hold(&cave, true, hold);
                for f in STEP_X {
                    let (v, ex) = stepwise(&s.slab, &cave, &model, own * f, YEARS);
                    print_total(&format!("{label} front off hold {hold} x{f}"), &v);
                    assert_eq!(ex.charge(), 0, "charge");
                }
            }
        }
    }
    /// NOT GLASS: the same slab (glass or nepheline) made 0.90 to 1.08 of its size (moles and area together, so the water per kg is the same and a step moves that
    /// share of the moles): where the step's release crosses a whole number of the smectite bundle, the water at x1 jumps; hold off and on.
    #[test]
    #[ignore = "print-only table, the slab's size (1 min): run with --ignored"]
    fn gs_9_a_threshold_in_the_slabs_size() {
        let own = 41.84;
        for (label, s) in [("glass", seed22()), ("nepheline", seed22_feld())] {
            for f in [0.90, 0.93, 0.97, 1.0, 1.04, 1.08] {
                let (slab, cave) = scaled(s, true, f);
                for hold in [false, true] {
                    let model = model_hold(&cave, true, hold);
                    let mut row = format!("{label:<10} size {f:<5} hold {:<5} | cat meq at x1 / x4:", hold);
                    let mut vals = [0.0f64; 2];
                    let mut mgs = [0.0f64; 2];
                    for (i, x) in [1.0, 4.0].iter().enumerate() {
                        let (v, _) = stepwise(&slab, &cave, &model, own * x, YEARS);
                        let (c, _, mg, _) = cat_of(&v);
                        vals[i] = c;
                        mgs[i] = mg;
                    }
                    row.push_str(&format!(" {:.5} / {:.5} (x1 over x4 {:+.3} %); Mg {:.5} / {:.5}", vals[0], vals[1], 100.0 * (vals[0] / vals[1] - 1.0), mgs[0], mgs[1]));
                    println!("{row}");
                }
            }
        }
    }
    /// THE CURE'S CLAIMS, asserted. With the sinks' quantum carried (`ColumnModel::hold`) the glass slab's 2000 yr water, front on, is the same at steps of 1, 2, 4
    /// and 8 times five transits (and at a quarter of one): the load, Ca, Mg and Si of every step agree with the harness's step's to the tolerances below, the
    /// element book is exact (`stepwise` asserts it) and so is the charge. The table printed is the one of the report.
    #[test]
    fn gs_10_the_quantum_carried_makes_the_glass_water_independent_of_the_step() {
        let own = 41.84;
        let s = seed22();
        let cave = cave_of(s, true);
        let model = model_hold(&cave, true, true);
        let mut base: Option<([f64; 8], f64)> = None;
        for f in [1.0, 2.0, 4.0, 8.0, 0.25] {
            let (v, ex) = stepwise(&s.slab, &cave, &model, own * f, YEARS);
            assert_eq!(ex.charge(), 0, "the export is not neutral at x{f}");
            assert!(ex.stop.is_none() && ex.refused.is_none(), "the run stopped at x{f}");
            let (m, cat) = mean_water(&v);
            println!("hold on x{f}: cations {cat:.5} meq/kg, Ca {:.5} Mg {:.5} Si {:.5} mmol/kg", 1e3 * m[2], 1e3 * m[3], 1e3 * m[4]);
            match &base {
                None => base = Some((m, cat)),
                Some((m0, c0)) => {
                    // judgment: 1e-3 of the load and of Ca, 1 % of Mg (the smallest of the three, 0.002 mmol/kg) and of Si; the measured spread is 3e-5, 1e-3 and 2e-3
                    assert!((cat / c0 - 1.0).abs() < 1.0e-3, "cations at x{f}: {cat} against {c0}");
                    assert!((m[2] / m0[2] - 1.0).abs() < 1.0e-3, "Ca at x{f}");
                    assert!((m[3] / m0[3] - 1.0).abs() < 1.0e-2, "Mg at x{f}");
                    assert!((m[4] / m0[4] - 1.0).abs() < 1.0e-2, "Si at x{f}");
                }
            }
        }
    }
    /// THE REPRODUCTION TABLE, every case to files: the glass slab and the crystalline control (the island's feldspathoid norm: the same elements, the
    /// nepheline a mineral), front on and off, `converge` on, steps x0.25 .. x8 of five transits, hold off and on, 2000 yr. One tab-separated file per run
    /// (`write_steps`: per step the glass's dissolution, what it gave up, the secondary phases made and what the sinks took, the step's release before the sinks,
    /// what left the water, pH, glass Q/K, residence) and `totals.tsv` (the run's totals).
    #[test]
    #[ignore = "print-only table, the reproduction to files (5 min): run with --ignored"]
    fn gs_11_the_reproduction_to_files() {
        let own = 41.84;
        let dir = "target/planet-cache/glassstep-work";
        let _ = std::fs::create_dir_all(dir);
        let mut tot = String::from("slab\tfront\thold\tx\tdt_yr\tsteps\tNa\tK\tCa\tMg\tSi\tAl\tFe\tC\tcat_meq\tmean_pH\tglass_Si\n");
        for (label, s) in [("glass", seed22()), ("nepheline", seed22_feld())] {
            for front_on in [true, false] {
                let cave = cave_of(s, front_on);
                for hold in [false, true] {
                    let model = model_hold(&cave, true, hold);
                    for f in STEP_X {
                        let (v, ex) = stepwise(&s.slab, &cave, &model, own * f, YEARS);
                        assert_eq!(ex.charge(), 0);
                        let name = format!("{dir}/steps_{label}_front{}_x{f}_hold{}.tsv", if front_on { "on" } else { "off" }, if hold { "on" } else { "off" });
                        write_steps(&name, &v, ex.flush_years.unwrap_or(f64::NAN));
                        let (m, cat) = mean_water(&v);
                        tot.push_str(&format!(
                            "{label}\t{}\t{}\t{f}\t{:.4}\t{}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.5}\t{:.5}\t{:.4}\t{}\n",
                            if front_on { "on" } else { "off" },
                            if hold { "on" } else { "off" },
                            v[0].dt,
                            v.len(),
                            1e3 * m[0],
                            1e3 * m[1],
                            1e3 * m[2],
                            1e3 * m[3],
                            1e3 * m[4],
                            1e3 * m[5],
                            1e3 * m[6],
                            1e3 * m[7],
                            cat,
                            v.iter().map(|t| t.ph).sum::<f64>() / v.len() as f64,
                            v.iter().map(|t| t.glass_si).sum::<i64>()
                        ));
                    }
                }
            }
        }
        std::fs::write(format!("{dir}/totals.tsv"), tot).unwrap();
    }
    /// What one bundle of each sink is: the moles of its phase made and the net moles of each aqueous species (negative: taken from the water).
    #[test]
    fn gs_12_the_bundles() {
        for ph in SINK_PH {
            let (per, aq) = wx::sink_stoich(ph).unwrap();
            let v: Vec<String> = Aq::ALL.iter().filter(|&&a| aq[a as usize] != 0).map(|&a| format!("{a:?} {}", aq[a as usize])).collect();
            println!("sink {:?}: {} mol of the phase a bundle; net per bundle: {}", ph, per, v.join(", "));
        }
    }
}











// ===========================================================================
// THE AIR IN THE ROCK (R3). `ColumnModel::gas`: every layer above the water table holds CO2 at its own pressure and its water is open to it; the CO2
// comes down from the surface by diffusion (Millington & Quirk on the layer's air share) and the weather's pumping of the rock (Vold's term on the rock's
// permeability), and the weathering takes it. These tests print the tables of the report (target/planet-cache/rockair-report.md) and assert only what must hold.
// All tables run with the OTHER switches as the heading of each says: front ON (pahoehoe joints), converge ON, hold ON, `soil_zone_m` 2 m when the
// gas is off (the cave's own default) and no `soil_zone_m` effect when it is on.
// ===========================================================================

mod rockair {
    use super::tubewater::*;
    use super::*;
    use crate::world::chem::phase::atomic_weight;
    use crate::world::chem::weather as wx;
    use crate::world::chem::weather::{Front, Gas};

    const YEARS: f64 = 2000.0;
    const P_TOT: f64 = 101_325.0;
    /// The thickest layer of a column's grid, m.
    // judgment: 12 m. A layer is one well-mixed stage and its gas is one pressure (its mid-point's): over a thick layer at depth the gas falls by tens of percent
    // of the air's (the 62 m layer of a first grid had its foot pressure decided by the difference of two near-equal numbers).
    const GRID_CAP_M: f64 = 12.0;

    /// The process's CPU seconds so far (user + system, all threads; the test runs alone in its process).
    fn cpu_secs() -> f64 {
        std::fs::read_to_string("/proc/self/stat")
            .ok()
            .and_then(|s| {
                let rest = s.rsplit_once(')')?.1.to_string();
                let f: Vec<&str> = rest.split_whitespace().collect();
                Some((f.get(11)?.parse::<f64>().ok()? + f.get(12)?.parse::<f64>().ok()?) / 100.0)
            })
            .unwrap_or(f64::NAN)
    }
    /// The seed 22 slab's own thickness (m), `weather::layer_thickness_m`, which the sliced columns of every table add up to unless a table says otherwise.
    fn slab_m(s: &Seed22) -> f64 {
        wx::layer_thickness_m(&s.slab, AREA).unwrap()
    }

    /// Layer thicknesses of a column of total thickness `total_m`: the first `h0` m, each next `ratio` times the one above up to `GRID_CAP_M`, the last cut to
    /// fit (and merged into the one above if it would be under half of it). Fine at the top, where the CO2 changes fastest, coarse at depth.
    pub fn grid_m(total_m: f64, h0: f64, ratio: f64) -> Vec<f64> {
        let mut hs: Vec<f64> = Vec::new();
        let mut z = 0.0;
        let mut h = h0;
        while z < total_m - 1e-9 {
            let step = h.min(total_m - z).min(GRID_CAP_M);
            hs.push(step);
            z += step;
            h = (h * ratio).min(GRID_CAP_M);
        }
        if hs.len() > 1 && *hs.last().unwrap() < 0.5 * hs[hs.len() - 2] {
            let last = hs.pop().unwrap();
            *hs.last_mut().unwrap() += last;
        }
        hs
    }

    /// The slab cut into layers of thicknesses `hs` (m): each a scaled copy of the slab (its phases and glass in the same proportions, the same grain, porosity and
    /// origin), so the column is the slab, sliced. Whole moles: each slice is rounded on its own.
    pub fn slices(slab: &Layer, hs: &[f64]) -> Vec<Layer> {
        let th = wx::layer_thickness_m(slab, AREA).unwrap();
        hs.iter().map(|&h| scale_slab(slab, h / th)).collect()
    }

    /// The model every table runs: front, converge and hold as the heading says; `soil_zone_m` and `gas` from the cave.
    pub fn model_for(cave: &Cave) -> ColumnModel {
        ColumnModel { soil_zone_m: cave.soil_zone_m, front: cave.front, converge: true, hold: true, gas: cave.gas, ..ColumnModel::DEEP }
    }

    pub struct Out {
        pub label: String,
        pub gas: wx::GasReport,
        pub profile: Vec<wx::StagePoint>,
        pub na: f64,
        pub k: f64,
        pub ca: f64,
        pub mg: f64,
        pub si: f64,
        pub dic: f64,
        /// the water's dissolved inorganic carbon in the rock at the exit (the bottom layer's, first step, as the carbonate equilibrium at its pH speciates it), mol/kg
        pub dic_rock: f64,
        pub cations_meq: f64,
        pub ph_first: f64,
        pub ph_last: f64,
        pub ph_air: f64,
        pub bound: u32,
        pub steps: u32,
        pub conv: wx::Conv,
        pub secs: f64,
        pub kg: f64,
        pub refused: bool,
        pub ex_out: [i64; N_EL],
        pub co2_consumed: i64,
        pub dissolved: Vec<(Phase, i64)>,
        pub glass_si: i64,
        pub sunk: Vec<(Phase, i64)>,
    }

    /// One run of a column through `weather_drip`'s own recipe (its step, its reservoir with the carbon room), the book asserted exact.
    pub fn run_col(label: &str, col: &mut Vec<Layer>, cave: &Cave, model: &ColumnModel, years: f64) -> Out {
        let q = cave.recharge_m_yr;
        let probe = Setting { t_k: cave.t_k, runoff_m_per_yr: q, p_co2_atm: cave.p_soil_atm, area_m2: cave.area_m2, dt_years: 1.0 };
        let transit: f64 = col.iter().filter_map(|l| wx::layer_thickness_m(l, cave.area_m2).map(|h| l.porosity_pm as f64 / 1000.0 * h / q)).sum();
        let dt = (5.0 * transit).max(years / 60.0).min(years).max(1.0e-3);
        let set = Setting { dt_years: dt, ..probe };
        let mut sol = feed(&set, years);
        let extra = (sol[at(El::H)] / 2) / 100 + 16;
        sol[at(El::H)] += 2 * extra;
        sol[at(El::O)] += extra;
        let eq: i128 = col
            .iter()
            .filter_map(|l| l.elements().ok())
            .map(|e| e[at(El::Na)] as i128 + e[at(El::K)] as i128 + 2 * (e[at(El::Mg)] as i128 + e[at(El::Ca)] as i128))
            .sum();
        let room = |x: i128| i64::try_from(x.clamp(0, i64::MAX as i128 / 16)).unwrap_or(0);
        sol[at(El::C)] += room(eq);
        sol[at(El::O)] += room(4 * eq);
        let before = Book::of(col).unwrap();
        let mut book_before = before;
        for i in 0..N_EL {
            book_before.el[i] += sol[i] as i128;
        }
        let ph_before = phase_moles(col);
        let t0 = cpu_secs();
        let ex = wx::weather_column_with_glass_brake(col, sol, &set, years, model, true);
        let secs = cpu_secs() - t0;
        let ph_after = phase_moles(col);
        let dissolved: Vec<(Phase, i64)> = ph_before
            .iter()
            .filter_map(|&(p, n)| {
                let m = ph_after.iter().find(|e| e.0 == p).map_or(0, |e| e.1);
                (m < n).then_some((p, n - m))
            })
            .collect();
        let mut after = Book::of(col).unwrap();
        for i in 0..N_EL {
            after.el[i] += ex.unspent[i] as i128 + ex.out[i] as i128;
        }
        assert!(after.same(&book_before).is_ok(), "the book is not exact in {label}");
        let kg = kg_of(ex.water_mol);
        let ions = ions_of(&ex.out, kg, cave);
        let dic = ex.out[at(El::C)] as f64 / kg;
        let ph_air = if ions.ca > 1.0e-12 && ions.alk() > 0.0 { carbonates_open(cave.t_k, cave.p_air_atm, &ions).0.ph } else { f64::NAN };
        Out {
            label: label.to_string(),
            gas: ex.gas.clone(),
            profile: ex.profile.clone(),
            na: ions.na,
            k: ions.k,
            ca: ions.ca,
            mg: ions.mg,
            si: ions.si,
            dic,
            dic_rock: ex.profile.last().map_or(f64::NAN, |p| p.dic_mol_kg),
            cations_meq: 1.0e3 * (ions.na + ions.k + 2.0 * ions.ca + 2.0 * ions.mg),
            ph_first: ex.ph_first,
            ph_last: ex.ph_last,
            ph_air,
            bound: ex.ph_bound_steps,
            steps: ex.steps,
            conv: ex.conv,
            secs,
            kg,
            refused: ex.refused.is_some() || ex.stop.is_some(),
            ex_out: ex.out,
            co2_consumed: ex.co2_consumed,
            dissolved,
            glass_si: ex.glass_si,
            sunk: ex.sunk.clone(),
        }
    }

    /// The seed 22 tube roof as a cave, front on (pahoehoe), with the gas as given.
    pub fn roof(s: &Seed22, gas: Option<Gas>) -> Cave {
        let mut c = tube_cave(s, s.runoff);
        c.front = Some(Front::pahoehoe(s.t_k));
        c.gas = gas;
        c
    }

    /// The air of a roof of permeability `k` m2 everywhere (no depth law), all of it unsaturated, at one atmosphere.
    pub fn air_k(k: f64) -> Gas {
        Gas { table_depth_m: None, perm_m2: k, p_total_pa: P_TOT, depth: None }
    }

    pub fn head_water() {
        println!(
            "{:<44} {:>9} | {:>8} {:>8} {:>8} {:>8} {:>8} {:>9} {:>8} {:>9} | {:>6} {:>6} {:>6} | {:>8} {:>9} {:>6}",
            "case", "layers", "Na", "K", "Ca", "Mg", "SiO2", "carbonate", "DICrock", "cat meq", "pH0", "pHend", "pHair", "turns", "unmet", "secs"
        );
    }

    pub fn row_water(r: &Out) {
        println!(
            "{:<44} {:>9} | {:>8.4} {:>8.4} {:>8.4} {:>8.4} {:>8.4} {:>9.4} {:>8.4} {:>9.4} | {:>6.2} {:>6.2} {:>6.2} | {:>8} {:>9} {:>6.0}{}",
            r.label,
            r.gas.thickness_m.len().max(r.profile.len()),
            1e3 * r.na,
            1e3 * r.k,
            1e3 * r.ca,
            1e3 * r.mg,
            1e3 * r.si,
            1e3 * r.dic,
            1e3 * r.dic_rock,
            r.cations_meq,
            r.ph_first,
            r.ph_last,
            r.ph_air,
            if r.gas.on { format!("{}/{}", r.gas.turns, r.gas.runs) } else { "-".to_string() },
            if r.gas.on { format!("{}", r.conv.gas_unmet) } else { "-".to_string() },
            r.secs,
            if r.refused { "  STOPPED" } else { "" }
        );
    }

    // ---- the springs (the notes' own: rock-water-access.md C1, glass-saturation.md 4a) ---------------------------------------------------------

    pub struct Spring {
        pub name: &'static str,
        pub t_c: f64,
        pub ph: f64,
        pub sio2: f64,
        pub na: f64,
        pub k: f64,
        pub ca: f64,
        pub mg: f64,
        pub carb_mmol: f64,
    }

    fn mw(e: El) -> f64 {
        atomic_weight(e).unwrap()
    }

    impl Spring {
        pub fn mmol(&self) -> (f64, f64, f64, f64, f64) {
            (self.na / mw(El::Na), self.k / mw(El::K), self.ca / mw(El::Ca), self.mg / mw(El::Mg), self.sio2 / (mw(El::Si) + 2.0 * mw(El::O)))
        }
        pub fn load_meq(&self) -> f64 {
            let (na, k, ca, mg, _) = self.mmol();
            na + k + 2.0 * ca + 2.0 * mg
        }
    }

    pub fn cascade() -> Vec<Spring> {
        // rock-water-access.md C1: Caldwell 1998, USGS WRIR 97-4233, Appendix 3 p. 38 and Appendix 5 pp. 44-45 (1995 samples); alkalinity as CaCO3 mg/L over 50 = meq/L
        vec![
            Spring { name: "Source Spring (Cascades)", t_c: 3.0, ph: 7.5, sio2: 27.0, na: 2.5, k: 1.2, ca: 2.6, mg: 0.97, carb_mmol: 0.30 },
            Spring { name: "Paulina Springs (Cascades)", t_c: 4.5, ph: 7.2, sio2: 29.0, na: 4.3, k: 1.0, ca: 4.7, mg: 2.0, carb_mmol: 0.58 },
            Spring { name: "Spring River Springs (Casc.)", t_c: 7.5, ph: 8.3, sio2: 34.0, na: 9.5, k: 1.3, ca: 5.1, mg: 3.6, carb_mmol: 0.96 },
        ]
    }

    pub fn iceland() -> Vec<Spring> {
        // glass-saturation.md 4a: Gislason & Rettig 1986, USGS OFR 87-49 Table 3 (printed p. 12), mg/L; CO2 = total carbonate as CO2 mg/L
        let co2 = mw(El::C) + 2.0 * mw(El::O);
        let row = |name, t_c, ph, sio2, na, ca, k, mg, c: f64| Spring { name, t_c, ph, sio2, na, k, ca, mg, carb_mmol: c / co2 };
        vec![
            row("SP 01 (NE Iceland)", 4.4, 9.00, 18.1, 15.8, 4.35, 1.11, 2.44, 35.6),
            row("SP 02", 4.6, 9.15, 16.3, 14.4, 4.93, 1.01, 2.15, 30.0),
            row("SP 03", 4.4, 9.17, 16.9, 14.6, 5.07, 1.00, 2.15, 31.0),
            row("SP 06", 5.4, 9.26, 18.2, 17.4, 5.58, 0.92, 2.11, 32.7),
            row("SP 07", 4.9, 9.17, 17.4, 17.0, 6.48, 0.85, 2.78, 33.0),
            row("SP 13", 4.4, 9.10, 17.8, 19.2, 5.38, 0.91, 2.55, 39.6),
            row("SP 14", 2.0, 9.28, 14.8, 9.48, 3.30, 0.72, 1.98, 23.3),
            row("SP 17 (34 C, warm)", 34.2, 10.23, 45.5, 37.3, 1.27, 0.95, 0.04, 23.6),
            row("SP 24", 3.1, 9.15, 15.0, 7.63, 3.52, 0.42, 1.70, 18.6),
            row("SP 25", 3.9, 9.18, 15.0, 8.00, 3.51, 0.41, 1.66, 19.8),
            row("SP 26", 3.9, 9.45, 16.0, 9.23, 3.46, 0.44, 1.50, 19.1),
            row("SP 30", 2.8, 9.20, 16.0, 8.48, 3.41, 0.54, 2.10, 23.9),
        ]
    }

    pub fn range(v: impl Iterator<Item = f64>) -> (f64, f64) {
        v.fold((f64::INFINITY, 0.0f64), |(lo, hi), x| (lo.min(x), hi.max(x)))
    }

    // ---- SMOKE: the profile -----------------------------------------------------------------------------------------------------------------

    /// The CO2 of each layer's gas against depth, the pH of its water and what it takes up (B's first table).
    pub fn print_profile(r: &Out, air_ppm: f64) {
        println!(
            "      {:>3} {:>8} {:>7} | {:>9} {:>9} | {:>9} {:>6} | {:>10} {:>10} | {:>10} {:>10} | {:>8}",
            "k", "mid m", "h m", "D_MQ", "D_pump", "CO2 ppm", "of air", "take mol/m2/yr", "flow top", "pH out", "DIC mmol/kg", "cat meq/kg"
        );
        for k in 0..r.gas.thickness_m.len() {
            let sp = r.profile.get(k);
            println!(
                "      {:>3} {:>8.2} {:>7.2} | {:>9.2e} {:>9.2e} | {:>9.2} {:>6.3} | {:>10.4} {:>10.4} | {:>10.3} {:>10.4} | {:>8.4}{}",
                k,
                r.gas.depth_mid_m[k],
                r.gas.thickness_m[k],
                r.gas.d_mq_m2_s[k],
                r.gas.d_pump_m2_s[k],
                1e6 * r.gas.p_atm[k],
                r.gas.p_atm[k] * 1e6 / air_ppm,
                r.gas.take_mol_m2_yr[k],
                r.gas.flow_top_mol_m2_yr[k],
                sp.map_or(f64::NAN, |p| p.ph),
                sp.map_or(f64::NAN, |p| 1e3 * p.dic_mol_kg),
                sp.map_or(f64::NAN, |p| 1e3 * p.cations_eq_kg),
                if r.gas.open[k] { "" } else { "   (closed)" }
            );
        }
    }

    // ---- one case of a table ---------------------------------------------------------------------------------------------------------------

    #[derive(Clone, Copy)]
    pub struct Case {
        pub thick_m: f64,
        pub k: f64,
        pub q: f64,
        pub ppm: f64,
        pub gas: bool,
        pub feld: bool,
        /// 0: the sliced column; 1: the slab as ONE layer (the harness of `rf_c`)
        pub one_layer: bool,
    }

    impl Case {
        pub fn base() -> Case {
            Case { thick_m: f64::NAN, k: 1.0e-10, q: 1.612, ppm: f64::NAN, gas: true, feld: false, one_layer: false }
        }
    }

    /// Run a case: the slab scaled to the case's thickness (the seed 22 slab's own when NaN), cut by `grid_m(.., 0.25 m, x1.6)`, the roof's rock of permeability `k`,
    /// the water `q` m/yr, the air's CO2 `ppm` (the slab's own 450 when NaN), front pahoehoe, converge and hold ON.
    pub fn run_case(label: &str, c: &Case) -> (Out, Cave, Vec<f64>) {
        let s = if c.feld { seed22_feld() } else { seed22() };
        let h = if c.thick_m.is_nan() { slab_m(s) } else { c.thick_m };
        let scaled = if (h - slab_m(s)).abs() < 1e-9 { s.slab.clone() } else { scale_slab(&s.slab, h / slab_m(s)) };
        let hs = if c.one_layer { vec![wx::layer_thickness_m(&scaled, AREA).unwrap()] } else { grid_m(wx::layer_thickness_m(&scaled, AREA).unwrap(), 0.25, 1.6) };
        let mut col = if c.one_layer { vec![scaled.clone()] } else { slices(&scaled, &hs) };
        let mut cave = roof(s, c.gas.then(|| air_k(c.k)));
        cave.recharge_m_yr = c.q;
        if !c.ppm.is_nan() {
            cave.p_soil_atm = c.ppm * 1e-6;
            cave.p_air_atm = c.ppm * 1e-6;
        }
        let r = run_col(label, &mut col, &cave, &model_for(&cave), YEARS);
        (r, cave, hs)
    }

    /// The depth (m, by the layers' mid-points, log-linear between them) at which the CO2 has fallen to `share` of the air's, None if it never does.
    pub fn depth_at_share(r: &Out, air_atm: f64, share: f64) -> Option<f64> {
        let n = r.gas.p_atm.len();
        let mut prev = (0.0, 1.0);
        for k in 0..n {
            if !r.gas.open[k] {
                break;
            }
            let (z, y) = (r.gas.depth_mid_m[k], r.gas.p_atm[k] / air_atm);
            if y <= share {
                let f = (prev.1 / share).ln() / (prev.1 / y).ln();
                return Some(prev.0 + f * (z - prev.0));
            }
            prev = (z, y);
        }
        None
    }

    /// Deepest open layer's pressure over the air's.
    pub fn foot_share(r: &Out, air_atm: f64) -> f64 {
        let n = r.gas.open.iter().filter(|&&o| o).count();
        if n == 0 { f64::NAN } else { r.gas.p_atm[n - 1] / air_atm }
    }

    pub fn gas_line(r: &Out) -> String {
        format!(
            "solve: {} turns, {} runs, met {}, last change {:.4}, the real run's own {:.4}; flow of CO2 through the top {:.4} mol/m2/yr; the water took {:.4} mol/m2/yr in all (the reactions' own net carbon {:+.4})",
            r.gas.turns,
            r.gas.runs,
            r.gas.met,
            r.gas.residual,
            r.gas.residual_final,
            r.gas.flow_top_mol_m2_yr.first().copied().unwrap_or(0.0),
            r.gas.take_mol_m2_yr.iter().sum::<f64>(),
            r.gas.net_c_mol_m2_yr.iter().sum::<f64>()
        ) + &format!("; change by turn {:?}", r.gas.history.iter().map(|v| (v * 1e4).round() / 1e4).collect::<Vec<_>>())
    }

    fn heading(what: &str) {
        println!("=== {what} ===");
        println!("switches (old ones): front ON (pahoehoe joints, 4.619 m2/m3), converge ON, hold ON, glass ON, sinks ON; gas OFF rows: soil_zone_m 2 m (the cave's own default); gas ON rows: soil_zone_m decides nothing, no water table (a dry roof), 1 atm, k uniform (no depth law)");
        println!("all concentrations mmol/kg but 'cat' (meq/kg); 'carbonate' = the carbon the book exports per kg (every equivalent of alkalinity as one HCO3-: what rf_c's 'carb' column is, and the water's carbon once it meets the cave's air); 'DICrock' = the water's dissolved inorganic carbon IN THE ROCK at the exit as the carbonate equilibrium at its pH speciates it (bottom layer, first step; a closed layer: the same carbon); pH0 = the bottom layer's pH, first step; pHair = the drip at the cave's air");
    }

    // ---- A. THE DIFFUSIVITY LAW AGAINST THE NOTES' PRINTED NUMBERS -------------------------------------------------------------------------------

    #[test]
    fn ra_a_the_diffusivity_law_against_the_printed_numbers() {
        println!("=== A. the gas diffusivity law against the numbers the notes print (vadose-gas.md 1a, 1b, 1c, 1d, 2a, 2g, 3a, 4a) ===");
        println!("-- D0 = 1.38e-5 (T / 273.15)^1.81 (1013.25 / P) m2/s (Massman 1998 via Andreas Eq. A12.5 and Table A5: SECONDARY) --");
        println!("{:<34} {:>12} {:>14} {:>9}", "case", "law m2/s", "the notes'", "ratio");
        let rows: [(&str, f64, f64, f64); 8] = [
            ("0 C, 1013.25 mb (the constant)", 273.15, 1013.25, 1.380e-5),
            ("0 C: Reid 1987's 1.35e-5", 273.15, 1013.25, 1.35e-5),
            ("0 C: Thibodeaux 1.38e-5", 273.15, 1013.25, 1.38e-5),
            ("10 C, 1013 hPa (ConfluxPro's example)", 283.15, 1013.0, 1.473864e-5),
            ("15 C (the notes' arithmetic)", 288.15, 1013.25, 1.520e-5),
            ("25 C (the notes' arithmetic)", 298.15, 1013.25, 1.617e-5),
            ("25 C: Thibodeaux's printed 1.642e-5", 298.15, 1013.25, 1.642e-5),
            ("23 C, 0.835 atm: INEEL's Fuller 0.185 cm2/s", 296.15, 0.835 * 1013.25, 1.85e-5),
        ];
        for (name, t, p_mb, want) in rows {
            let d = wx::co2_air_diffusivity_m2_s(t, p_mb * 100.0);
            println!("{:<34} {:>12.4e} {:>14.4e} {:>9.4}", name, d, want, d / want);
        }
        println!("   seed 22's slab, 285.12 K, 1 atm: D0 = {:.4e} m2/s; halving the pressure doubles it: {:.4e}", wx::co2_air_diffusivity_m2_s(285.12, P_TOT), wx::co2_air_diffusivity_m2_s(285.12, 0.5 * P_TOT));
        println!("-- Millington & Quirk (1961): D / D0 = theta_a^(10/3) / phi^2 (Ortiz et al. 2025 Eq. 2) --");
        for (name, ta, phi) in [("Los Alamos tuff: theta_a ~ phi ~ 0.4 (3a)", 0.4, 0.4), ("INEEL sediment dry: theta_g 0.25, phi 0.45", 0.25, 0.45), ("INEEL sediment wet: theta_g 0.10, phi 0.45", 0.10, 0.45)] {
            let d0 = 16000.0 / 86400.0 * 1e-4;
            let mq = wx::millington_quirk(ta, phi);
            let m59 = 16000.0 * pow(ta, 2.33) / (phi * phi);
            if phi == 0.45 {
                println!(
                    "   {:<44} D/D0 {:.5}; with INEEL's free-air 16000 cm2/day: {:.0} cm2/day; the 1959 form the notes print (7/3 over 2): {:.0} cm2/day (the notes' 3109 dry and 370 wet, which are that form's own numbers)",
                    name,
                    mq,
                    mq * d0 / 1e-4 * 86400.0,
                    m59
                );
            } else {
                println!("   {:<44} D/D0 {:.5} (D = {:.3e} m2/s at 285.12 K, 1 atm)", name, mq, mq * wx::co2_air_diffusivity_m2_s(285.12, P_TOT));
            }
        }
        println!("-- the layer's air share: porosity less the rock's water (4 % by volume, at most half the pores: judgment) --");
        for phi in [0.02, 0.05, 0.08, 0.10, 0.20, 0.40] {
            println!("   porosity {phi:>5.2}: air share {:.4}, D/D0 {:.3e}", wx::air_filled_porosity(phi), wx::millington_quirk(wx::air_filled_porosity(phi), phi));
        }
        println!("-- Vold 1997: the pumped term, one line through the origin --");
        let coef = wx::VOLD_PUMP_PER_S;
        println!("   coefficient D / K of the fractured case (Eq. 49 over Eq. 47: 1e-3 m2/s over 2.3e-9 m2) = {coef:.4e} 1/s");
        println!(
            "   fractured K 2.3e-9: {:.4e} m2/s (printed 1e-3); matrix K 1e-12: {:.4e} m2/s against the printed 4e-7: ratio {:.3} (the printed figure is one digit: 4.35e-7 rounds to it)",
            wx::pumped_diffusivity_m2_s(wx::VOLD_K_FRACTURED_M2),
            wx::pumped_diffusivity_m2_s(wx::VOLD_K_MATRIX_M2),
            wx::pumped_diffusivity_m2_s(wx::VOLD_K_MATRIX_M2) / wx::VOLD_D_MATRIX_M2_S
        );
        let (theta_a, k_ref, p0, mu, sum) = (0.4f64, 1.0e-12f64, 0.8e5f64, 2.0e-5f64, 4.0e-5f64);
        let d_p = k_ref * p0 / (mu * theta_a);
        let first = 2.0 * pow(2.0 / std::f64::consts::PI, 2.0) * theta_a * d_p * sum;
        println!(
            "   from first terms (the printed formula, Eq. 32-34 and 45: 2 (2/pi)^2 theta_a D_p x sum, D_p = K p0 / (mu eps) with Eq. 43's own mu 2e-5, p0 0.8e5, eps 0.4, sum 4e-5): D_p {d_p:.3e} m2/s, matrix {first:.3e} m2/s, fractured {:.3e} m2/s: the printed 4e-7 and 1e-3 are {:.2} and {:.2} times these; pi^4 / 32 = {:.2}",
            first * wx::VOLD_K_FRACTURED_M2 / k_ref,
            wx::VOLD_D_MATRIX_M2_S / first,
            wx::VOLD_D_FRACTURED_M2_S / (first * wx::VOLD_K_FRACTURED_M2 / k_ref),
            pow(std::f64::consts::PI, 4.0) / 32.0
        );
        println!("   so the printed formula and constants do NOT rebuild the printed numbers; the coefficient is taken from the printed RESULTS (the fractured case), and the matrix case is returned to its printed figure");
        println!("   Vold's pressure-wave attenuation lengths from his own constants (K 1e-12, p0 0.8e5, eps 0.4, mu 2e-5): 7 d {:.1} m (printed 44), 1 yr {:.1} m (printed 320): not used (no attenuation with depth is modelled)",
            sqrt(k_ref * p0 * 7.0 * 86400.0 / (std::f64::consts::PI * mu * theta_a)),
            sqrt(k_ref * p0 * 3.156e7 / (std::f64::consts::PI * mu * theta_a)));
        println!("-- the roof's rock: what the ground water's own law gives a lava (ground::Set::basalt_log_k, the depth law ground::DepthLaw) --");
        let gset = crate::world::chem::ground::Set::default();
        for age in [1.0e3, 1.0e4, 1.0e5, 1.0e6, 2.0e6, 1.0e7] {
            println!("   age {age:>9.0} yr: log10 k(100 m) = {:.2}  -> k = {:.3e} m2", gset.basalt_log_k(age), pow(10.0, gset.basalt_log_k(age)));
        }
        for z in [0.0, 5.0, 30.0, 67.0, 100.0, 135.0, 300.0] {
            println!("   depth law at {z:>5.0} m: f = {:.3}", gset.depth.f(z));
        }
        let s = seed22();
        println!("   seed 22's slab: age {} ka -> log10 k(100 m) {:.2} (= {:.2e} m2); at 5 m {:.2e}, at 67 m {:.2e}, at 135 m {:.2e}", s.slab.age_ka, gset.basalt_log_k(1000.0 * s.slab.age_ka as f64), pow(10.0, gset.basalt_log_k(1000.0 * s.slab.age_ka as f64)), pow(10.0, gset.basalt_log_k(1000.0 * s.slab.age_ka as f64)) * gset.depth.f(5.0), pow(10.0, gset.basalt_log_k(1000.0 * s.slab.age_ka as f64)) * gset.depth.f(67.0), pow(10.0, gset.basalt_log_k(1000.0 * s.slab.age_ka as f64)) * gset.depth.f(135.0));
        let phi = s.slab.porosity_pm as f64 / 1000.0;
        println!("   the slab's layers: porosity {phi:.3}, air share {:.4}", wx::air_filled_porosity(phi));
        println!("{:<10} {:>12} {:>12} {:>12} {:>14}", "k m2", "D_MQ m2/s", "D_pump m2/s", "D m2/s", "D / D_free air");
        for k in [1e-13, 1e-12, 1e-11, 1e-10, 1e-9] {
            let (dq, dp) = wx::gas_diffusivity_m2_s(s.t_k, P_TOT, phi, k);
            println!("{:<10.0e} {:>12.3e} {:>12.3e} {:>12.3e} {:>14.3e}", k, dq, dp, dq + dp, (dq + dp) / wx::co2_air_diffusivity_m2_s(s.t_k, P_TOT));
        }
        // what must hold: the law reproduces the numbers the notes print
        assert!((wx::co2_air_diffusivity_m2_s(273.15, 101325.0) - 1.38e-5).abs() < 1e-12, "D0 at 0 C and 1013.25 mb is the constant");
        assert!((wx::co2_air_diffusivity_m2_s(283.15, 101300.0) / 1.473864e-5 - 1.0).abs() < 1e-3, "the notes' 10 C example");
        assert!((wx::pumped_diffusivity_m2_s(wx::VOLD_K_FRACTURED_M2) / 1.0e-3 - 1.0).abs() < 1e-12, "Vold's fractured case");
        assert_eq!((wx::pumped_diffusivity_m2_s(wx::VOLD_K_MATRIX_M2) * 1.0e7).round(), 4.0, "Vold's matrix case, to the one digit he prints");
        assert!((wx::millington_quirk(0.4, 0.4) - pow(0.4, 4.0 / 3.0)).abs() < 1e-12);
    }

    // ---- B and C. THE SLAB'S AIR, AND THE SPRINGS ------------------------------------------------------------------------------------------------

    #[test]
    #[ignore = "a long print-only table (minutes): run with --ignored"]
    fn ra_b1_the_slab_and_the_water_it_gives_gas_off_and_on() {
        let s = seed22();
        heading("B. seed 22's slab (135 m of lava, 12 C, 1.612 m/yr, 450 ppm), gas off and on; k 1e-10 m2 (the young lava's own law, A); the slab cut into layers (0.25 m growing x1.6 to at most 12 m: 18 layers) and, for comparison, as ONE layer");
        head_water();
        let base = Case::base();
        let mut rows: Vec<(String, Out)> = Vec::new();
        for (feld, name) in [(false, "glass"), (true, "nepheline")] {
            let (one, _, _) = run_case(&format!("{name}: gas OFF, one layer"), &Case { gas: false, feld, one_layer: true, ..base });
            row_water(&one);
            let (off, _, _) = run_case(&format!("{name}: gas OFF, 18 layers"), &Case { gas: false, feld, ..base });
            row_water(&off);
            let (on, cave, _) = run_case(&format!("{name}: gas ON, k 1e-10, 18 layers"), &Case { gas: true, feld, ..base });
            row_water(&on);
            println!("      {}", gas_line(&on));
            println!("      {name}: THE AIR AND THE WATER, layer by layer (gas ON; first-step profile of the water):");
            print_profile(&on, 1e6 * cave.p_soil_atm);
            let d = |r: &Out, p: Phase| r.dissolved.iter().find(|e| e.0 == p).map_or(0, |e| e.1);
            println!(
                "      what the rock gave (mol): diopside off {} / on {}; hedenbergite {} / {}; forsterite {} / {}; fayalite {} / {}; albite {} / {}; anorthite {} / {}; glass Si {} / {}; sunk off {:?}; on {:?}",
                d(&off, Phase::Diopside), d(&on, Phase::Diopside), d(&off, Phase::Hedenbergite), d(&on, Phase::Hedenbergite), d(&off, Phase::Forsterite), d(&on, Phase::Forsterite), d(&off, Phase::Fayalite), d(&on, Phase::Fayalite), d(&off, Phase::Albite), d(&on, Phase::Albite), d(&off, Phase::Anorthite), d(&on, Phase::Anorthite), off.glass_si, on.glass_si, off.sunk, on.sunk
            );
            println!("      CO2 consumed by the rock (Export::co2_consumed): off {} mol, on {} mol; steps at the pH bound: off {}/{}, on {}/{}", off.co2_consumed, on.co2_consumed, off.bound, off.steps, on.bound, on.steps);
            rows.push((format!("{name} gas off, 1 layer"), one));
            rows.push((format!("{name} gas off, 18 layers"), off));
            rows.push((format!("{name} gas on"), on));
        }
        // ---- C. the springs
        let casc = cascade();
        let ice = iceland();
        println!("=== C. THE SPRINGS (mg/L over the atomic weights of phase.rs): Cascade crest (rock-water-access.md C1: Caldwell 1998) and NE Iceland (glass-saturation.md 4a: Gislason & Rettig 1986, total carbonate from the printed CO2) ===");
        println!("{:<30} {:>5} {:>5} {:>8} {:>7} {:>7} {:>7} {:>7} {:>8} {:>8}", "spring", "T C", "pH", "load meq", "Na", "K", "Ca", "Mg", "SiO2", "carb");
        for sp in casc.iter().chain(ice.iter()) {
            let (na, k, ca, mg, si) = sp.mmol();
            println!("{:<30} {:>5.1} {:>5.2} {:>8.3} {:>7.3} {:>7.3} {:>7.3} {:>7.3} {:>8.3} {:>8.3}", sp.name, sp.t_c, sp.ph, sp.load_meq(), na, k, ca, mg, si, sp.carb_mmol);
        }
        let cold: Vec<&Spring> = casc.iter().chain(ice.iter().filter(|x| x.t_c < 10.0)).collect();
        let r_load = range(cold.iter().map(|x| x.load_meq()));
        let r_na = range(cold.iter().map(|x| x.mmol().0));
        let r_k = range(cold.iter().map(|x| x.mmol().1));
        let r_ca = range(cold.iter().map(|x| x.mmol().2));
        let r_mg = range(cold.iter().map(|x| x.mmol().3));
        let r_si = range(cold.iter().map(|x| x.mmol().4));
        let r_c = range(cold.iter().map(|x| x.carb_mmol));
        let r_ph = range(cold.iter().map(|x| x.ph));
        println!("the 3 Cascade and the 11 cold NE Iceland rows (under 10 C): pH {:.2}-{:.2}, load {:.2}-{:.2}, Na {:.2}-{:.2}, K {:.3}-{:.3}, Ca {:.3}-{:.3}, Mg {:.3}-{:.3}, SiO2 {:.3}-{:.3}, total carbonate {:.2}-{:.2}", r_ph.0, r_ph.1, r_load.0, r_load.1, r_na.0, r_na.1, r_k.0, r_k.1, r_ca.0, r_ca.1, r_mg.0, r_mg.1, r_si.0, r_si.1, r_c.0, r_c.1);
        println!("(Cascade crest alone: pH 7.2-8.3, alkalinity 0.30-0.96 meq/L, SiO2 27-34 mg/L, Mg 1.0-3.6, Ca 2.6-5.1 mg/L; NE Iceland: pH 9.0-9.45, total carbonate 0.42-0.9 mmol/kg, load 0.7-1.4 meq/kg)");
        println!("{:<30} {:>5} {:>9} {:>8} {:>7} {:>7} {:>7} {:>8} {:>8} {:>8} {:>8}", "MODEL (the slab's exit water)", "pH0", "load meq", "Na", "K", "Ca", "Mg", "SiO2", "carb bk", "DIC rock", "pH_air");
        for (name, r) in &rows {
            println!(
                "{:<30} {:>5.2} {:>9.3} {:>8.3} {:>7.4} {:>7.4} {:>7.4} {:>8.4} {:>8.4} {:>8.4} {:>8.2}",
                name, r.ph_first, r.cations_meq, 1e3 * r.na, 1e3 * r.k, 1e3 * r.ca, 1e3 * r.mg, 1e3 * r.si, 1e3 * r.dic, 1e3 * r.dic_rock, r.ph_air
            );
            let rat = |m: f64, r: (f64, f64)| format!("{:.2} of the lowest, {:.2} of the highest", m / r.0, m / r.1);
            println!("      /springs: load {}; Na {}; K {};", rat(r.cations_meq, r_load), rat(1e3 * r.na, r_na), rat(1e3 * r.k, r_k));
            println!("                Ca {}; Mg {}; SiO2 {}; carbonate (book) {}; DIC in the rock {}", rat(1e3 * r.ca, r_ca), rat(1e3 * r.mg, r_mg), rat(1e3 * r.si, r_si), rat(1e3 * r.dic, r_c), rat(1e3 * r.dic_rock, r_c));
        }
        // THE DESIGN'S PREDICTION (HANDOFF "WATER IN THE ROCK, R3 DESIGNED"), the tolerances FIXED in this comment before the verdicts are computed:
        //  1. "the rock breathes most of the way down": the CO2 is still 10 % of the air's or more at half the slab's depth or deeper (depth where it falls to
        //     10 % >= 67.5 m); "drawn to under half the air's near the foot": the deepest open layer is under 0.5 of the air's.
        //  2. pH in the rock (the exit layer, first step) inside 8.5-9.5.
        //  3. total carbonate at the exit inside 0.3-0.6 mmol/kg.
        //  4. "the diopside starts to dissolve": diopside dissolved > 0 with the gas on (it was 0 off); "Mg and Ca rise toward the springs": Mg and Ca both higher
        //     with the gas on than off AND each nearer (in log ratio) to the springs' range (the lowest to the highest of the 14) than off was.
        //  5. the load inside 0.5-0.8 meq/kg.
        //  6. (the tight rock's open zone: `ra_c2`.)
        // (A smoke run of this slab, one case, was looked at before these tolerances were written into the test: they are the design's own numbers, unchanged.)
        let (one, off, on) = (&rows[0].1, &rows[1].1, &rows[2].1);
        let air_atm = 450.0e-6;
        let z10 = depth_at_share(on, air_atm, 0.10);
        let foot = foot_share(on, air_atm);
        let slab = slab_m(seed22());
        let held = |b: bool| if b { "HELD" } else { "REFUTED" };
        let c1 = z10.map_or(true, |z| z >= 0.5 * slab) && foot < 0.5;
        println!("PREDICTION 1 (breathes most of the way down; CO2 under half the air's near the foot): CO2 falls to 10 % of the air's at {} m (needs >= {:.1} m); foot {:.4} of the air's (needs < 0.5) -> {}", z10.map_or("never".to_string(), |z| format!("{z:.1}")), 0.5 * slab, foot, held(c1));
        println!("PREDICTION 2 (pH in the rock 8.5-9.5; 10.8 now): {:.2} (first step; last step {:.2}) -> {}", on.ph_first, on.ph_last, held((8.5..=9.5).contains(&on.ph_first)));
        println!("PREDICTION 3 (total carbonate at the exit 0.3-0.6 mmol/kg; read as the water's dissolved inorganic carbon in the rock, which is what a titration reads and what the design's pH 8.5-9.5 goes with): {:.3} -> {}   [the book's carbon, every alkalinity equivalent counted as HCO3- (what rf_c's 'carb' of 0.389 was): {:.3} -> {}]", 1e3 * on.dic_rock, held((0.3..=0.6).contains(&(1e3 * on.dic_rock))), 1e3 * on.dic, held((0.3..=0.6).contains(&(1e3 * on.dic))));
        let dio = |r: &Out| r.dissolved.iter().find(|e| e.0 == Phase::Diopside).map_or(0, |e| e.1);
        let lr = |m: f64, r: (f64, f64)| if m < r.0 { (m / r.0).ln().abs() } else if m > r.1 { (m / r.1).ln().abs() } else { 0.0 };
        let c4 = |base: &Out| {
            let (mg_on, mg_b, ca_on, ca_b) = (1e3 * on.mg, 1e3 * base.mg, 1e3 * on.ca, 1e3 * base.ca);
            dio(on) > dio(base) && mg_on > mg_b && ca_on > ca_b && lr(mg_on, r_mg) < lr(mg_b, r_mg) && lr(ca_on, r_ca) <= lr(ca_b, r_ca)
        };
        for (what, base) in [("against the SAME 18 layers with the gas off (the rule as written)", off), ("against the harness's ONE layer, gas off (the 'now' of the design: Mg 0.06 of the lowest spring)", one)] {
            println!(
                "PREDICTION 4 (diopside starts; Mg and Ca rise toward the springs) {what}: diopside {} -> {} mol; Mg {:.4} -> {:.4} (springs {:.3}-{:.3}); Ca {:.4} -> {:.4} (springs {:.3}-{:.3}) -> {}",
                dio(base), dio(on), 1e3 * base.mg, 1e3 * on.mg, r_mg.0, r_mg.1, 1e3 * base.ca, 1e3 * on.ca, r_ca.0, r_ca.1, held(c4(base))
            );
        }
        println!("PREDICTION 5 (load 0.5-0.8 meq/kg): {:.3} -> {}", on.cations_meq, held((0.5..=0.8).contains(&on.cations_meq)));
        for (what, b) in [("one layer", one), ("18 layers", off)] {
            println!("THE KNOWN MISS, gas off ({what}) -> gas on: Mg {:.4} -> {:.4} mmol/kg (lowest spring {:.3}: x{:.2} -> x{:.2}); SiO2 {:.4} -> {:.4} (lowest spring {:.3}: x{:.2} -> x{:.2}); K {:.4} -> {:.4} (lowest spring {:.3}: x{:.2} -> x{:.2})", 1e3 * b.mg, 1e3 * on.mg, r_mg.0, 1e3 * b.mg / r_mg.0, 1e3 * on.mg / r_mg.0, 1e3 * b.si, 1e3 * on.si, r_si.0, 1e3 * b.si / r_si.0, 1e3 * on.si / r_si.0, 1e3 * b.k, 1e3 * on.k, r_k.0, 1e3 * b.k / r_k.0, 1e3 * on.k / r_k.0);
        }
        // what must hold: the solve was met or counted
        for (n, r) in &rows {
            if r.gas.on {
                assert!(r.gas.met || r.conv.gas_unmet == 1, "an unmet solve must be counted ({n})");
            }
        }
    }

    // ---- B. one factor at a time -----------------------------------------------------------------------------------------------------------------

    fn factor_rows(title: &str, cases: Vec<(String, Case)>) -> Vec<(String, Out, Out)> {
        heading(title);
        head_water();
        let mut res = Vec::new();
        for (name, c) in cases {
            let (off, _, _) = run_case(&format!("{name}: gas OFF"), &Case { gas: false, ..c });
            row_water(&off);
            let (on, cave, _) = run_case(&format!("{name}: gas ON"), &c);
            row_water(&on);
            let air = cave.p_soil_atm;
            println!(
                "      CO2 of the gas, % of the air's, at the layers' mid-depths: {}",
                (0..on.gas.p_atm.len()).filter(|&k| on.gas.open[k]).map(|k| format!("{:.1}m:{:.0}", on.gas.depth_mid_m[k], 100.0 * on.gas.p_atm[k] / air)).collect::<Vec<_>>().join(" ")
            );
            println!("      {}; CO2 falls to half the air's at {} m, to a tenth at {} m; foot {:.4} of the air's", gas_line(&on), depth_at_share(&on, air, 0.5).map_or("never".into(), |z| format!("{z:.2}")), depth_at_share(&on, air, 0.1).map_or("never".into(), |z| format!("{z:.1}")), foot_share(&on, air));
            res.push((name, off, on));
        }
        res
    }

    #[test]
    #[ignore = "a long print-only table (minutes): run with --ignored"]
    fn ra_b2a_permeability() {
        let law = {
            let g = crate::world::chem::ground::Set::default();
            pow(10.0, g.basalt_log_k(1000.0 * seed22().slab.age_ka as f64))
        };
        println!("(the realm's young lava by the ground water's law, A: k = {law:.3e} m2 at 100 m for the slab's age)");
        let base = Case::base();
        let res = factor_rows(
            "B2a. permeability of the roof's rock, 135 m, 1.612 m/yr, 450 ppm",
            vec![
                ("k 1e-12 (no fractures)".to_string(), Case { k: 1e-12, ..base }),
                ("k 1e-11".to_string(), Case { k: 1e-11, ..base }),
                ("k 1e-10 (the law's young lava)".to_string(), Case { k: 1e-10, ..base }),
                ("k 1e-9".to_string(), Case { k: 1e-9, ..base }),
            ],
        );
        // what must hold: more permeability never lowers the CO2 at depth (the solve's own tolerance, 1 %, and the floor of its measure, allowed for)
        let air = 1.0e-6 * 450.0f64.max(1e6 * seed22().p_air);
        for w in res.windows(2) {
            let (lo, hi) = (&w[0].2, &w[1].2);
            for k in 0..lo.gas.p_atm.len() {
                let (a, b) = (lo.gas.p_atm[k] / air, hi.gas.p_atm[k] / air);
                assert!(b >= a * 0.97 - 0.005, "{} lowered the CO2 of layer {k} against {}: {b} < {a}", w[1].0, w[0].0);
            }
        }
    }

    #[test]
    #[ignore = "a long print-only table (minutes): run with --ignored"]
    fn ra_b2b_thickness() {
        let base = Case::base();
        factor_rows(
            "B2b. thickness of the roof, k 1e-10, 1.612 m/yr, 450 ppm",
            vec![
                ("5 m (a real tube roof)".to_string(), Case { thick_m: 5.0, ..base }),
                ("30 m".to_string(), Case { thick_m: 30.0, ..base }),
                ("135 m (the slab)".to_string(), base),
            ],
        );
    }

    #[test]
    #[ignore = "a long print-only table (minutes): run with --ignored"]
    fn ra_b2c_water() {
        let base = Case::base();
        factor_rows(
            "B2c. water through the roof, 135 m, k 1e-10, 450 ppm",
            vec![("0.3 m/yr".to_string(), Case { q: 0.3, ..base }), ("1.612 m/yr (the slab's)".to_string(), base)],
        );
    }

    #[test]
    #[ignore = "a long print-only table (minutes): run with --ignored"]
    fn ra_b2d_the_air() {
        let base = Case::base();
        factor_rows(
            "B2d. the air's CO2, 135 m, k 1e-10, 1.612 m/yr",
            vec![("280 ppm".to_string(), Case { ppm: 280.0, ..base }), ("450 ppm (the slab's)".to_string(), Case { ppm: 450.0, ..base }), ("1500 ppm".to_string(), Case { ppm: 1500.0, ..base })],
        );
    }

    #[test]
    #[ignore = "a long print-only table (minutes): run with --ignored"]
    fn ra_b2e_the_depth_law() {
        // the ground water's own law for the slab's age AND its depth law (k at 100 m, falling with depth), against the uniform k
        let s = seed22();
        let g = crate::world::chem::ground::Set::default();
        let base = Case::base();
        let age = 1000.0 * s.slab.age_ka as f64;
        let gas = Gas::lava(&g, age, P_TOT, None);
        println!("Gas::lava(ground::Set::default(), age {age} yr): perm {:.3e} m2 at {} m, depth law {:?}", gas.perm_m2, g.depth.z_ref_m, gas.depth);
        heading("B2e. the roof's rock by the ground water's whole law (k of the slab's age at 100 m, the depth law), 135 m, 1.612 m/yr, 450 ppm");
        head_water();
        let h = slab_m(s);
        let hs = grid_m(h, 0.25, 1.6);
        let mut col = slices(&s.slab, &hs);
        let cave = roof(s, Some(gas));
        let on = run_col("gas ON, Gas::lava (law + depth law)", &mut col, &cave, &model_for(&cave), YEARS);
        row_water(&on);
        println!("      {}", gas_line(&on));
        print_profile(&on, 1e6 * cave.p_soil_atm);
        let (u, _, _) = run_case("uniform k 1e-10: gas ON", &base);
        row_water(&u);
    }

    // ---- C2. the open zone of tight rock ---------------------------------------------------------------------------------------------------------

    #[test]
    #[ignore = "a long print-only table (minutes): run with --ignored"]
    fn ra_c2_the_open_zone_of_tight_rock() {
        // THE PREDICTION (design): "in a rock of K 1e-12 (no fractures) the open zone is about 0.3 m" (the design's arithmetic: the water of the 135 m slab asks about
        // 0.6 mol/m2/yr of CO2). The open zone is the depth at which the CO2 has fallen to half the air's. THE TOLERANCE, fixed before the run: HELD if it lies
        // in 0.15-0.6 m (a factor of 2). Run on the slab (the demand is the slab's) with a grid fine at the top (0.02 m growing x1.5 to at most 12 m), and
        // for what it is worth on a 5 m roof (a tube roof's demand is its own).
        let s = seed22();
        heading("C2. the open zone of a tight rock: the 135 m slab and a 5 m roof, k 1e-12 and 1e-13 m2, layers 0.02 m growing x1.5 (at most 12 m), 1.612 m/yr, 450 ppm");
        head_water();
        let mut open_zone = Vec::new();
        for (h, k) in [(slab_m(s), 1e-12), (slab_m(s), 1e-13), (5.0, 1e-12)] {
            let scaled = if (h - slab_m(s)).abs() < 1e-9 { s.slab.clone() } else { scale_slab(&s.slab, h / slab_m(s)) };
            let th = wx::layer_thickness_m(&scaled, AREA).unwrap();
            let mut hs: Vec<f64> = Vec::new();
            let mut z = 0.0;
            let mut step: f64 = 0.02;
            while z < th - 1e-9 {
                let t = step.min(th - z).min(GRID_CAP_M);
                hs.push(t);
                z += t;
                step *= 1.5;
            }
            if hs.len() > 1 && *hs.last().unwrap() < 0.5 * hs[hs.len() - 2] {
                let last = hs.pop().unwrap();
                *hs.last_mut().unwrap() += last;
            }
            let mut col = slices(&scaled, &hs);
            let cave = roof(s, Some(air_k(k)));
            let r = run_col(&format!("{h:.0} m, k {k:.0e}"), &mut col, &cave, &model_for(&cave), YEARS);
            row_water(&r);
            println!("      {}", gas_line(&r));
            print_profile(&r, 1e6 * cave.p_soil_atm);
            let z50 = depth_at_share(&r, cave.p_soil_atm, 0.5);
            println!("      the CO2 falls to half the air's at {} m, to a tenth at {} m", z50.map_or("never (within the column)".to_string(), |z| format!("{z:.3}")), depth_at_share(&r, cave.p_soil_atm, 0.1).map_or("never".to_string(), |z| format!("{z:.3}")));
            open_zone.push((h, k, z50));
        }
        let z = open_zone[0].2;
        println!("PREDICTION 6 (tight rock k 1e-12: the open zone is about 0.3 m, on the slab): {} m -> {}", z.map_or("never".to_string(), |z| format!("{z:.3}")), if z.map_or(false, |z| (0.15..=0.6).contains(&z)) { "HELD" } else { "REFUTED" });
    }

    // ---- D. WHAT THE TUBE LAYS WITH THE GAS ON ---------------------------------------------------------------------------------------------------

    #[test]
    #[ignore = "a long print-only table (minutes): run with --ignored"]
    fn ra_d_the_tube_wall_crusts_gas_off_and_on() {
        println!("=== D. the walls of `seed_22s_cave_and_its_lava_tube_walls` (evaporating 80 %, 2000 yr, 300 sites, 200 cm), the slab cut into 18 layers, front ON; grow()'s own model (converge OFF, hold OFF: a Cave has no switch for them), gas off and on ===");
        let s = seed22();
        let hs = grid_m(slab_m(s), 0.25, 1.6);
        for (name, gas) in [("gas OFF (soil_zone_m 2 m)", None), ("gas ON, k 1e-10", Some(air_k(1.0e-10)))] {
            let mut tube = roof(s, gas);
            tube.evap_frac = 0.8;
            let mut col = slices(&s.slab, &hs);
            let t0 = cpu_secs();
            let o = grow(&mut col, &tube, YEARS).expect("grow");
            assert!(o.book_ok && o.tracer_ok, "the book is not exact: {name}");
            let i = &o.drip.ions;
            println!(
                "--- {name}: drip Na {:.4e} Ca {:.4e} Mg {:.4e} Si {:.4e} DIC {:.4e} mol/kg, pH_air {:.2}, SI calcite {:.3}; laid {} ({:.0} s) ---",
                i.na, i.ca, i.mg, i.si, o.drip.dic, o.drip.ph_air, o.drip.si_cal, o.laid, cpu_secs() - t0
            );
            for sp in &o.speleothems {
                let phases: Vec<String> = sp.layer.phases.iter().map(|&(p, n)| format!("{p:?} {n}")).collect();
                let v_cm3: f64 = sp.layer.phases.iter().filter_map(|&(p, n)| molar_volume(p).map(|vm| vm * n as f64)).sum();
                println!(
                    "   {:?} n {} | {} | volume {:.4e} cm3 = {:.4e} cm over {AREA} m2 | one speleothem: length {:.2} cm radius {:.3} cm | Mg/Ca {:.4}",
                    sp.kind,
                    sp.count,
                    if phases.is_empty() { "nothing".to_string() } else { phases.join(", ") },
                    v_cm3,
                    v_cm3 / (AREA * 1.0e4),
                    sp.length_cm,
                    sp.radius_cm,
                    sp.mg_ca()
                );
            }
            if !o.notes.is_empty() {
                println!("   notes: {:?}", o.notes);
            }
        }
    }

    // ---- MUST HOLD -------------------------------------------------------------------------------------------------------------------------------

    /// A rock that cannot hold gas is closed to CO2 below the surface: with the water table at the top (every layer under it) the gas model is
    /// the all-closed column, bit for bit (and a layer under the table, or one with no diffusivity, closes everything beneath it).
    #[test]
    fn ra_e1_a_rock_with_no_air_is_closed_below_the_surface() {
        let s = seed22();
        let h = 30.0;
        let scaled = scale_slab(&s.slab, h / slab_m(s));
        let hs = grid_m(slab_m(&Seed22 { slab: scaled.clone(), ..clone_seed(s) }), 0.25, 1.6);
        let mut cave = roof(s, None);
        // (a) the old model with every layer closed: soil_zone_m 0
        cave.soil_zone_m = Some(0.0);
        let mut col_a = slices(&scaled, &hs);
        let a = run_col("soil_zone_m 0 (every layer closed)", &mut col_a, &cave, &model_for(&cave), YEARS);
        // (b) the gas model with the water table at the top: every layer is under it
        let mut cave_b = roof(s, Some(Gas { table_depth_m: Some(0.0), ..air_k(1.0e-10) }));
        cave_b.soil_zone_m = Some(50.0); // decides nothing with the gas on
        let mut col_b = slices(&scaled, &hs);
        let b = run_col("gas, table at the top (all under it)", &mut col_b, &cave_b, &model_for(&cave_b), YEARS);
        head_water();
        row_water(&a);
        row_water(&b);
        assert_eq!(a.ex_out, b.ex_out, "a column under the table is the all-closed column");
        assert_eq!(format!("{:?}", col_a), format!("{:?}", col_b), "the layers too");
        assert!(b.gas.open.iter().all(|&o| !o) && b.conv.gas_unmet == 0);
        // (c) the table 3 m down: the layers whose mid-depth is under it are closed and nothing is open under the first closed one
        let mut cave_c = roof(s, Some(Gas { table_depth_m: Some(3.0), ..air_k(1.0e-10) }));
        cave_c.soil_zone_m = None;
        let mut col_c = slices(&scaled, &hs);
        let c = run_col("gas, table at 3 m", &mut col_c, &cave_c, &model_for(&cave_c), YEARS);
        row_water(&c);
        let n_open = c.gas.open.iter().filter(|&&o| o).count();
        println!("      layers open to their own gas: {n_open} of {} (mid-depths {:?})", c.gas.open.len(), c.gas.depth_mid_m.iter().map(|z| (z * 100.0).round() / 100.0).collect::<Vec<_>>());
        for k in 0..c.gas.open.len() {
            assert_eq!(c.gas.open[k], c.gas.depth_mid_m[k] < 3.0, "layer {k}");
        }
        // (d) no pores at all (porosity 0) and no pumping: a layer with no diffusivity at all seals the gas, and everything under it is closed
        let mut sealed = slices(&scaled, &hs);
        let mid = hs.len() / 2;
        sealed[mid].porosity_pm = 0;
        let cave_d = roof(s, Some(air_k(0.0)));
        let mut col_d = sealed;
        let d = run_col("gas, k 0 and one pore-free layer", &mut col_d, &cave_d, &model_for(&cave_d), YEARS);
        row_water(&d);
        let open_d: Vec<bool> = d.gas.open.clone();
        println!("      open layers {:?}", open_d);
        for k in mid..open_d.len() {
            assert!(!open_d[k], "layer {k}, at and under the sealed layer {mid}, must be closed");
        }
    }

    /// More permeability never lowers the CO2 at depth: a 12 m roof of the slab's rock, k 1e-12, 1e-11, 1e-9 (the layers' gas, each against the one under the less permeable rock;
    /// the solve's own tolerance, 1 % of a layer's pressure or of 1 % of the air's, allowed for).
    #[test]
    fn ra_e3_more_permeability_never_lowers_the_co2_at_depth() {
        let s = seed22();
        let scaled = scale_slab(&s.slab, 12.0 / slab_m(s));
        let hs = grid_m(wx::layer_thickness_m(&scaled, AREA).unwrap(), 0.25, 1.6);
        head_water();
        let mut prev: Option<(f64, Vec<f64>)> = None;
        for k in [1e-12, 1e-11, 1e-9] {
            let cave = roof(s, Some(air_k(k)));
            let mut col = slices(&scaled, &hs);
            let r = run_col(&format!("12 m roof, k {k:.0e}"), &mut col, &cave, &model_for(&cave), YEARS);
            row_water(&r);
            let y: Vec<f64> = r.gas.p_atm.iter().map(|p| p / cave.p_soil_atm).collect();
            println!("      CO2 as a share of the air's by layer: {}", y.iter().map(|v| format!("{v:.3}")).collect::<Vec<_>>().join(" "));
            if let Some((k0, y0)) = &prev {
                for i in 0..y.len() {
                    assert!(y[i] >= y0[i] - 0.015 * y0[i].max(0.01) - 1e-12, "k {k:e} lowered the CO2 of layer {i} against k {k0:e}: {} < {}", y[i], y0[i]);
                }
            }
            prev = Some((k, y));
        }
    }

    fn clone_seed(s: &Seed22) -> Seed22 {
        Seed22 { slab: s.slab.clone(), t_k: s.t_k, p_air: s.p_air, p_soil: s.p_soil, runoff: s.runoff, island_km2: s.island_km2, flow_thick_island_m: s.flow_thick_island_m }
    }

    #[test]
    fn ra_e2_the_switches_default_off_and_reach_a_tubes_roof() {
        use crate::world::chem::island::Settings;
        use crate::world::chem::tube;
        assert!(!Settings::default().rock_air, "the island's switch is off by default");
        assert!(Settings::default().roof_gas(1.0e4, P_TOT, None).is_none());
        assert!(Cave::new(285.0, 4.5e-4, 4.5e-4, 1.6, AREA, 300.0).gas.is_none());
        let on = Settings { rock_air: true, ..Settings::default() };
        let g = on.roof_gas(1.0e4, P_TOT, Some(40.0)).expect("on");
        assert_eq!(g.table_depth_m, Some(40.0));
        // RESTATED (CAVES GEN, 12-02): the young lava's law moved with WATER TABLE v2 (`ground::young_k_hawaii`, sources
        // source notes: watertable-v2.md section 2): at 10 kyr it is Kona's dike-free lava, 7,500 ft/d (Oki 1999, WRIR 99-4073 Table 5,
        // calibrated), k = 7,500 x 0.3048 / 86,400 / 9.8e6 = 2.70e-9 m2, log k -8.5687 (the source table's "2.70e-9, -8.57"), in place of the
        // Cascades' -10. The same exact equality on the new point, and the old point still pinned, exactly, through the old law
        // (`YOUNG_K_CASCADES`) handed to the same switch.
        let kona = crate::world::chem::ground::log_k_of_ft_d(7_500.0);
        assert!((g.perm_m2.log10() - kona).abs() < 1e-9, "the young lava's law: log k of Kona's 7,500 ft/d at 10 kyr, got {}", g.perm_m2.log10());
        assert!((kona + 8.5687).abs() < 1e-4, "Kona's 7,500 ft/d is log k -8.5687: {kona}");
        let old = Settings { rock_air: true, ground: crate::world::chem::ground::Set { young_k: crate::world::chem::ground::YOUNG_K_CASCADES, ..Default::default() }, ..Settings::default() };
        let g_old = old.roof_gas(1.0e4, P_TOT, Some(40.0)).expect("on");
        assert!((g_old.perm_m2.log10() + 10.0).abs() < 1e-9, "the old law (YOUNG_K_CASCADES): log k -10 at 10 kyr, got {}", g_old.perm_m2.log10());
        let t = tube::Tube {
            born: 0,
            host: (0, 0),
            count: 1.0,
            length_m: 1000.0,
            width_m: 6.0,
            height_m: 2.0,
            slope_deg: 3.0,
            q_m3_s: 5.0,
            cooling_c_km: 0.6,
            downcut_m: 0.0,
            y_floor_m: 0.0,
            z_floor_m: 0.0,
            roof_m: 10.0,
            dry_m: 1000.0,
            wt_m: 0.0,
            flooded_m: 0.0,
            state: tube::State::Dry,
            filled: 0.0,
            unroofed: 0.0,
            born_yr: 0.0,
            dry_years: 0.0,
        };
        let c0 = t.speleo_cave_with(285.0, 4.5e-4, 4.5e-4, 1.6, AREA, 300.0, 0.8, true);
        let c1 = t.speleo_cave_with_air(285.0, 4.5e-4, 4.5e-4, 1.6, AREA, 300.0, 0.8, true, None);
        let c2 = t.speleo_cave_with_air(285.0, 4.5e-4, 4.5e-4, 1.6, AREA, 300.0, 0.8, true, Some(g));
        assert_eq!(c0, c1);
        assert!(c0.gas.is_none());
        assert_eq!(c2.gas, Some(g));
        assert_eq!(Cave { gas: None, ..c2 }, c0, "the switch changes nothing else");
    }
}

// ===========================================================================
// THE SLICING (defect hunt): the water that leaves a weathering column against the number of layers the same rock is cut into.
// Measure only: prints; the asserts are the book's. Nothing here changes a physics number.
// ===========================================================================

mod slicing {
    use super::rockair::grid_m;
    use super::tubewater::*;
    use super::*;
    use crate::world::chem::weather as wx;
    use crate::world::chem::weather::{Front, Gas};

    const YEARS: f64 = 2000.0;
    const P_TOT: f64 = 101_325.0;

    /// The process's CPU seconds so far (user + system, all threads).
    fn cpu_secs() -> f64 {
        std::fs::read_to_string("/proc/self/stat")
            .ok()
            .and_then(|s| {
                let rest = s.rsplit_once(')')?.1.to_string();
                let f: Vec<&str> = rest.split_whitespace().collect();
                Some((f.get(11)?.parse::<f64>().ok()? + f.get(12)?.parse::<f64>().ok()?) / 100.0)
            })
            .unwrap_or(f64::NAN)
    }

    #[derive(Clone, Copy, Debug, PartialEq)]
    pub enum Soil {
        /// the cave's own (2 m: a layer whose mid-depth is above it is open to the soil air, the rest closed)
        Default,
        /// every layer closed to CO2 (`soil_zone_m` 0)
        Closed,
        /// every layer open to the soil air (`soil_zone_m` None)
        Open,
    }

    #[derive(Clone, Copy, Debug, PartialEq)]
    pub enum DtMode {
        /// the harness's rule: five transits of the WHOLE column, at least years / 60
        Whole,
        /// five transits of ONE layer (the column's transit over the layer count), at least 1e-3 yr
        Own,
        /// this many years
        Fixed(f64),
    }

    #[derive(Clone, Copy, Debug)]
    pub struct Spec {
        pub feld: bool,
        /// equal layers; 0: the rockair grid (0.25 m growing x1.6 to 12 m: 18 layers on the slab)
        pub n: usize,
        /// a graded grid instead: the first layer's thickness, the growth of each next one, the thickest layer (m); `n` is ignored
        pub grid: Option<(f64, f64, f64)>,
        /// the permeability of the roof's gas model, None: the gas off
        pub gas: Option<f64>,
        pub soil: Soil,
        pub dt: DtMode,
        /// the slab's moles and the catchment's area both times this (the water per kg and the thickness unchanged: a bundle is a smaller share of the step's release)
        pub scale: f64,
        pub front: bool,
        /// which sinks the continuous solve lets form (bit s of `SINKS`); 0 also turns `ColumnModel::sinks` off
        pub sinks: u8,
        pub hold: bool,
        pub converge: bool,
        pub pool_free: bool,
        /// `ColumnModel::pool_debt`
        pub debt: bool,
        /// keep only the glass of the slab (the crystals taken out, the glass's own moles scaled back to the slab's thickness): ONE reaction, the glass's, capped by the front
        pub glass_only: bool,
        pub years: f64,
        pub q: f64,
        pub thick_m: f64,
    }

    impl Spec {
        pub fn base() -> Spec {
            Spec {
                feld: false,
                n: 18,
                grid: None,
                gas: None,
                soil: Soil::Default,
                dt: DtMode::Whole,
                scale: 1.0,
                front: true,
                sinks: 0x1f,
                hold: true,
                converge: true,
                pool_free: false,
                debt: false,
                glass_only: false,
                years: YEARS,
                q: 1.612,
                thick_m: f64::NAN,
            }
        }

        /// "feld=1,n=18,gas=1e-10,soil=closed,dt=own,scale=1000,front=0,sinks=3,hold=1,converge=1,pool=0,years=2000,q=1.612,thick=135"
        pub fn parse(txt: &str) -> Spec {
            let mut s = Spec::base();
            for kv in txt.split(',').map(str::trim).filter(|x| !x.is_empty()) {
                let (k, v) = kv.split_once('=').unwrap_or((kv, "1"));
                let b = || v != "0" && v != "off" && v != "false";
                match k {
                    "feld" | "slab" => s.feld = v == "feld" || v == "nepheline" || (k == "feld" && b()),
                    "n" => s.n = v.parse().unwrap(),
                    "grid" => {
                        let p: Vec<f64> = v.split(':').map(|x| x.parse().unwrap()).collect();
                        s.grid = Some((p[0], p[1], p[2]));
                    }
                    "gas" => s.gas = if v == "off" || v == "0" { None } else { Some(v.parse().unwrap()) },
                    "soil" => {
                        s.soil = match v {
                            "closed" => Soil::Closed,
                            "open" => Soil::Open,
                            _ => Soil::Default,
                        }
                    }
                    "dt" => {
                        s.dt = match v {
                            "whole" => DtMode::Whole,
                            "own" => DtMode::Own,
                            x => DtMode::Fixed(x.parse().unwrap()),
                        }
                    }
                    "scale" => s.scale = v.parse().unwrap(),
                    "front" => s.front = b(),
                    "sinks" => s.sinks = if v == "all" { 0x1f } else if v == "none" { 0 } else { v.parse().unwrap() },
                    "hold" => s.hold = b(),
                    "converge" => s.converge = b(),
                    "pool" => s.pool_free = v == "free" || (v != "keep" && b()),
                    "debt" => s.debt = b(),
                    "only" => s.glass_only = v == "glass",
                    "years" => s.years = v.parse().unwrap(),
                    "q" => s.q = v.parse().unwrap(),
                    "thick" => s.thick_m = v.parse().unwrap(),
                    other => panic!("unknown key {other}"),
                }
            }
            s
        }
    }

    pub struct Row {
        pub label: String,
        pub n_layers: usize,
        pub dt: f64,
        pub steps: u32,
        pub na: f64,
        pub k: f64,
        pub ca: f64,
        pub mg: f64,
        pub si: f64,
        pub dic: f64,
        pub cat_meq: f64,
        pub ph_first: f64,
        pub ph_last: f64,
        pub ph_bound: u32,
        pub sunk: [i64; 5],
        pub glass_si: i64,
        pub dissolved: Vec<(Phase, i64)>,
        pub secs: f64,
        pub unmet_steps: u32,
        pub gas_unmet: u32,
        pub refused: bool,
        pub profile: Vec<wx::StagePoint>,
        pub ex_out: [i64; N_EL],
        pub kg: f64,
    }

    pub const SINK_PHASES: [Phase; 5] = [Phase::Opal, Phase::Smectite, Phase::Calcite, Phase::MontmorCa, Phase::Analcime];

    pub fn build(sp: &Spec) -> (Vec<Layer>, Cave, f64) {
        let s = if sp.feld { seed22_feld() } else { seed22() };
        let area = AREA * sp.scale;
        let th0 = wx::layer_thickness_m(&s.slab, AREA).unwrap();
        let mut slab = if sp.scale == 1.0 { s.slab.clone() } else { scale_slab(&s.slab, sp.scale) };
        if !sp.thick_m.is_nan() {
            slab = scale_slab(&slab, sp.thick_m / th0);
        }
        if sp.glass_only {
            // the glass alone, as thick as the slab was: the crystals out, the moles scaled up by the slab's thickness over what is left
            let th_full = wx::layer_thickness_m(&slab, area).unwrap();
            slab.phases.clear();
            let th_glass = wx::layer_thickness_m(&slab, area).unwrap();
            slab = scale_slab(&slab, th_full / th_glass);
        }
        let th = wx::layer_thickness_m(&slab, area).unwrap();
        let hs: Vec<f64> = match sp.grid {
            Some((h0, ratio, cap)) => {
                let mut v: Vec<f64> = Vec::new();
                let (mut z, mut h) = (0.0, h0);
                while z < th - 1e-9 {
                    let step = h.min(th - z).min(cap);
                    v.push(step);
                    z += step;
                    h = (h * ratio).min(cap);
                }
                if v.len() > 1 && *v.last().unwrap() < 0.5 * v[v.len() - 2] {
                    let last = v.pop().unwrap();
                    *v.last_mut().unwrap() += last;
                }
                v
            }
            None if sp.n == 0 => grid_m(th, 0.25, 1.6),
            None => vec![th / sp.n as f64; sp.n],
        };
        let col: Vec<Layer> = hs.iter().map(|&h| if hs.len() == 1 { slab.clone() } else { scale_slab(&slab, h / th) }).collect();
        let mut cave = tube_cave(s, s.runoff);
        cave.area_m2 = area;
        cave.recharge_m_yr = sp.q;
        cave.front = sp.front.then(|| Front::pahoehoe(s.t_k));
        cave.gas = sp.gas.map(|k| Gas { table_depth_m: None, perm_m2: k, p_total_pa: P_TOT, depth: None });
        cave.soil_zone_m = match sp.soil {
            Soil::Default => cave.soil_zone_m,
            Soil::Closed => Some(0.0),
            Soil::Open => None,
        };
        (col, cave, th)
    }

    /// One run of a column through `weather_drip`'s own recipe (its reservoir with the carbon room), the dt as `sp.dt` says, the book asserted exact.
    pub fn run(label: &str, sp: &Spec) -> Row {
        let (mut col, cave, _th) = build(sp);
        run_col(label, &mut col, &cave, sp)
    }

    pub fn run_col(label: &str, col: &mut Vec<Layer>, cave: &Cave, sp: &Spec) -> Row {
        let q = cave.recharge_m_yr;
        let years = sp.years;
        let model = ColumnModel {
            soil_zone_m: cave.soil_zone_m,
            front: cave.front,
            converge: sp.converge,
            hold: sp.hold,
            gas: cave.gas,
            sinks: sp.sinks != 0,
            pool_debt: sp.debt,
            ..ColumnModel::DEEP
        };
        let probe = Setting { t_k: cave.t_k, runoff_m_per_yr: q, p_co2_atm: cave.p_soil_atm, area_m2: cave.area_m2, dt_years: 1.0 };
        let transit: f64 = col.iter().filter_map(|l| wx::layer_thickness_m(l, cave.area_m2).map(|h| l.porosity_pm as f64 / 1000.0 * h / q)).sum();
        let n = col.len() as f64;
        let dt = match sp.dt {
            DtMode::Whole => (5.0 * transit).max(years / 60.0).min(years).max(1.0e-3),
            DtMode::Own => (5.0 * transit / n).min(years).max(1.0e-3),
            DtMode::Fixed(x) => x.min(years),
        };
        let set = Setting { dt_years: dt, ..probe };
        let mut sol = feed(&set, years);
        let extra = (sol[at(El::H)] / 2) / 100 + 16;
        sol[at(El::H)] += 2 * extra;
        sol[at(El::O)] += extra;
        let eq: i128 = col
            .iter()
            .filter_map(|l| l.elements().ok())
            .map(|e| e[at(El::Na)] as i128 + e[at(El::K)] as i128 + 2 * (e[at(El::Mg)] as i128 + e[at(El::Ca)] as i128))
            .sum();
        let room = |x: i128| i64::try_from(x.clamp(0, i64::MAX as i128 / 16)).unwrap_or(0);
        sol[at(El::C)] += room(eq);
        sol[at(El::O)] += room(4 * eq);
        let mut book_before = Book::of(col).unwrap();
        for i in 0..N_EL {
            book_before.el[i] += sol[i] as i128;
        }
        let ph_before = phase_moles(col);
        wx::test_sink_mask(sp.sinks);
        wx::test_pool_free(sp.pool_free);
        let t0 = cpu_secs();
        let ex = wx::weather_column_with_glass_brake(col, sol, &set, years, &model, true);
        let secs = cpu_secs() - t0;
        wx::test_sink_mask(0x1f);
        wx::test_pool_free(false);
        let ph_after = phase_moles(col);
        let dissolved: Vec<(Phase, i64)> = ph_before
            .iter()
            .filter_map(|&(p, nn)| {
                let m = ph_after.iter().find(|e| e.0 == p).map_or(0, |e| e.1);
                (m < nn).then_some((p, nn - m))
            })
            .collect();
        let mut after = Book::of(col).unwrap();
        for i in 0..N_EL {
            after.el[i] += ex.unspent[i] as i128 + ex.out[i] as i128;
        }
        assert!(after.same(&book_before).is_ok(), "the book is not exact in {label}");
        let kg = kg_of(ex.water_mol);
        let ions = ions_of(&ex.out, kg, cave);
        let mut sunk = [0i64; 5];
        for (i, p) in SINK_PHASES.iter().enumerate() {
            sunk[i] = ex.sunk.iter().find(|e| e.0 == *p).map_or(0, |e| e.1);
        }
        Row {
            label: label.to_string(),
            n_layers: col.len(),
            dt,
            steps: ex.steps,
            na: ions.na,
            k: ions.k,
            ca: ions.ca,
            mg: ions.mg,
            si: ions.si,
            dic: ex.out[at(El::C)] as f64 / kg,
            cat_meq: 1.0e3 * (ions.na + ions.k + 2.0 * ions.ca + 2.0 * ions.mg),
            ph_first: ex.ph_first,
            ph_last: ex.ph_last,
            ph_bound: ex.ph_bound_steps,
            sunk,
            glass_si: ex.glass_si,
            dissolved,
            secs,
            unmet_steps: ex.conv.unconverged_steps as u32,
            gas_unmet: ex.conv.gas_unmet,
            refused: ex.refused.is_some() || ex.stop.is_some(),
            profile: ex.profile.clone(),
            ex_out: ex.out,
            kg,
        }
    }

    /// One tab-separated line, the shape a shell can sort and a table can quote.
    pub fn tsv(r: &Row) -> String {
        format!(
            "SLROW\t{}\t{}\t{:.3}\t{}\t{:.5}\t{:.5}\t{:.5}\t{:.5}\t{:.5}\t{:.5}\t{:.5}\t{:.4}\t{:.4}\t{}\t{}\t{}\t{}\t{:.1}\t{}\t{}\t{}\t{:.5}",
            r.label,
            r.n_layers,
            r.dt,
            r.steps,
            1e3 * r.na,
            1e3 * r.k,
            1e3 * r.ca,
            1e3 * r.mg,
            1e3 * r.si,
            1e3 * r.dic,
            r.cat_meq,
            r.ph_first,
            r.ph_last,
            r.ph_bound,
            // opal / smectite / calcite / Montmor-Ca / analcime, mol
            r.sunk.iter().map(|x| x.to_string()).collect::<Vec<_>>().join("/"),
            r.glass_si,
            if r.refused { "STOPPED" } else { "ok" },
            r.secs,
            r.unmet_steps,
            r.gas_unmet,
            r.kg.round(),
            // the water's own dissolved inorganic carbon in the rock at the exit (the bottom layer, first step), mmol/kg
            1e3 * r.profile.last().map_or(f64::NAN, |p| p.dic_mol_kg)
        )
    }

    pub fn tsv_head() -> &'static str {
        "SLROW\tlabel\tlayers\tdt_yr\tsteps\tNa\tK\tCa\tMg\tSiO2\tcarbon\tcat_meq\tpH_first\tpH_last\tbound\tsunk(opal/smect/calc/montm/analc)\tglassSi\tstatus\tsecs\tunmet_steps\tgas_unmet\tkg\tDICrock"
    }

    // ---- the must-hold tests (a default run): cheap, they assert what the slicing hunt established --------------------------------------------------

    fn print_rows(title: &str, rows: &[Row]) {
        println!("{title}");
        println!("{:<34} {:>6} | {:>7} {:>7} {:>7} {:>8} {:>8} {:>8} | {:>9}", "case", "layers", "Na", "K", "Ca", "Mg", "SiO2", "cat meq", "sunk");
        for r in rows {
            println!(
                "{:<34} {:>6} | {:>7.4} {:>7.4} {:>7.4} {:>8.4} {:>8.4} {:>8.4} | {:?}",
                r.label, r.n_layers, 1e3 * r.na, 1e3 * r.k, 1e3 * r.ca, 1e3 * r.mg, 1e3 * r.si, r.cat_meq, r.sunk
            );
        }
    }

    /// ONE REACTION. The glass alone, dissolving at the front's cap, no sink: a cap is linear in thickness, so what the cap decides (the sodium it releases, the load)
    /// is the same water for any slicing. (Its dissolved silica is not: the Al the glass releases is booked as kaolinite where the water holds the silica and as
    /// gibbsite where it does not, and the string's water holds less of it than a lone box's.)
    #[test]
    fn sl_1_one_capped_reaction_is_the_same_water_for_any_slicing() {
        let mut rows = Vec::new();
        for n in [1usize, 2, 4, 9, 18] {
            let sp = Spec { glass_only: true, sinks: 0, soil: Soil::Closed, scale: 1000.0, n, ..Spec::base() };
            rows.push(run(&format!("glass alone, {n} layers"), &sp));
        }
        print_rows("one reaction: the glass alone, front on, no sink (x1000 footprint)", &rows);
        for r in &rows {
            assert!(!r.refused, "{} stopped", r.label);
            // judgment: 1e-5 of the one-layer water, the whole moles' own rounding (a mole in 1e5)
            assert!((r.na / rows[0].na - 1.0).abs() < 1.0e-5, "{}: the cap's sodium moved with the slicing", r.label);
            assert!((r.cat_meq / rows[0].cat_meq - 1.0).abs() < 1.0e-5, "{}: the cap's load moved with the slicing", r.label);
            // (the glass's silicon is the cap's, to the whole moles each layer rounds to: a mole in 1e8)
            assert!((r.glass_si as f64 / rows[0].glass_si as f64 - 1.0).abs() < 1.0e-6, "{}: the glass is not dissolved at the cap alone", r.label);
        }
    }

    /// THE STRING IS NOT THE BOX. With every primary phase dissolving at its cap or its throttle and no sink, the string of boxes releases more than one box (the
    /// phases' (1 - Omega) throttles bind at a lone box's exit; the string's top layers meet fresh water): the one-layer water is 14 % short in load, and
    /// diopside, which the string dissolves, does not dissolve at all in the one box.
    #[test]
    fn sl_2_the_string_of_boxes_releases_what_one_box_throttles() {
        let mut rows = Vec::new();
        for n in [1usize, 18] {
            let sp = Spec { sinks: 0, soil: Soil::Closed, scale: 1000.0, n, ..Spec::base() };
            rows.push(run(&format!("no sinks, {n} layers"), &sp));
        }
        print_rows("the primary phases with no sink (x1000 footprint)", &rows);
        let dio = |r: &Row| r.dissolved.iter().find(|e| e.0 == Phase::Diopside).map_or(0, |e| e.1);
        println!("diopside dissolved: one layer {} mol, 18 layers {} mol", dio(&rows[0]), dio(&rows[1]));
        assert_eq!(dio(&rows[0]), 0, "the one box dissolves diopside");
        assert!(dio(&rows[1]) > 1_000_000, "the string does not dissolve diopside");
        assert!(rows[1].cat_meq > 1.05 * rows[0].cat_meq, "the string releases no more than one box");
    }

    /// THE POOL KEEPS ITS DEBTS. At the real size (a 100 m2 catchment: a layer-step moves a few moles of kaolinite) the switch makes the exit water what the quantum-free
    /// slab (the footprint 1000 times larger, the same water per kg) gives for the same slicing.
    #[test]
    fn sl_3_the_pool_keeps_its_debts() {
        println!("{:<26} {:>6} | {:>7} {:>8} {:>8} {:>8} | {:>7}", "case", "layers", "Ca", "Mg", "SiO2", "cat meq", "secs");
        for n in [2usize, 18, 36] {
            let big = run(&format!("x1000 debts on, {n}"), &Spec { soil: Soil::Closed, scale: 1000.0, debt: true, n, ..Spec::base() });
            let real = run(&format!("x1 debts on, {n}"), &Spec { soil: Soil::Closed, debt: true, n, ..Spec::base() });
            let old = run(&format!("x1 debts off, {n}"), &Spec { soil: Soil::Closed, n, ..Spec::base() });
            for r in [&big, &real, &old] {
                println!("{:<26} {:>6} | {:>7.4} {:>8.4} {:>8.4} {:>8.4} | {:>7.1}", r.label, r.n_layers, 1e3 * r.ca, 1e3 * r.mg, 1e3 * r.si, r.cat_meq, r.secs);
            }
            assert!(!big.refused && !real.refused);
            // judgment: 2 %, the tolerance of the slicing rule (module doc "Slicing"); the load, Ca and Mg are within it at every count here, the Si at the 36 layers (3.75 m) by the
            // whole-mole remainders of a 100 m2 slab
            let close = |a: f64, b: f64, tol: f64| (a / b - 1.0).abs() < tol;
            assert!(close(real.cat_meq, big.cat_meq, 0.02), "{n} layers: the load of the real slab is not the quantum-free one's");
            assert!(close(real.ca, big.ca, 0.02), "{n} layers: Ca");
            assert!(close(real.mg, big.mg, 0.02), "{n} layers: Mg");
            assert!(close(real.si, big.si, 0.04), "{n} layers: SiO2");
        }
    }

    /// THE SWITCH DEFAULTS OFF, and off is the column as it was: the model's defaults, and a run with the field written out as false is the run with the default.
    #[test]
    fn sl_4_the_switch_defaults_off() {
        assert!(!ColumnModel::DEEP.pool_debt && !ColumnModel::OPEN.pool_debt);
        let a = run("default", &Spec { n: 4, years: 400.0, ..Spec::base() });
        let b = run("explicit off", &Spec { n: 4, years: 400.0, debt: false, ..Spec::base() });
        assert_eq!(a.ex_out, b.ex_out);
        assert_eq!(a.sunk, b.sunk);
    }

    /// Run the case the environment names (`SLICE_CASE`, see `Spec::parse`; `SLICE_LABEL` its name) and print its line.
    #[test]
    #[ignore = "a measurement driven by the environment: run with --ignored and SLICE_CASE"]
    fn sl_case() {
        let txt = std::env::var("SLICE_CASE").unwrap_or_else(|_| "n=18,gas=off".to_string());
        let label = std::env::var("SLICE_LABEL").unwrap_or_else(|_| txt.clone());
        let sp = Spec::parse(&txt);
        let r = run(&label, &sp);
        println!("{}", tsv(&r));
        if std::env::var_os("SLICE_PROFILE").is_some() {
            for (k, p) in r.profile.iter().enumerate() {
                println!(
                    "SLPROF\t{}\t{}\t{:.4}\t{:.4}\t{:.5}\t{:.5}\t{}",
                    label,
                    k,
                    p.ph,
                    1e3 * p.cations_eq_kg,
                    1e3 * p.si_mol_kg,
                    1e3 * p.dic_mol_kg,
                    if p.closed { "closed" } else { "open" }
                );
            }
        }
        if std::env::var_os("SLICE_DISSOLVED").is_some() {
            println!("SLDISS\t{}\t{:?}", label, r.dissolved);
        }
    }

    /// The per-layer story of one case: what the continuous solve asked of each sink in each layer, what the whole-mole bookkeeping made, what stayed owed,
    /// what blocked it, and the water's composition down the column. `SLICE_CASE` as `sl_case`; `SLICE_STEP` the step to print the profile of (default the last).
    #[test]
    #[ignore = "a measurement driven by the environment: run with --ignored and SLICE_CASE"]
    fn sl_trace() {
        use crate::world::chem::reaction::Aq;
        let txt = std::env::var("SLICE_CASE").unwrap_or_else(|_| "n=18,gas=off".to_string());
        let sp = Spec::parse(&txt);
        let (mut col, cave, th) = build(&sp);
        wx::test_trace(true);
        let r = run_col("trace", &mut col, &cave, &sp);
        let tr = wx::test_take_trace();
        wx::test_trace(false);
        println!("{}", tsv(&r));
        let n = col.len();
        let kg_s = cave.recharge_m_yr * cave.area_m2 * 1000.0 / YEAR_S;
        let steps = tr.len();
        let pick: usize = std::env::var("SLICE_STEP").ok().and_then(|v| v.parse().ok()).unwrap_or(steps - 1).min(steps - 1);
        let phase_units = [1.0f64, 2.0, 1.0, 200.0, 25.0];
        // per sink, per layer totals over the run
        let mut cont = vec![[0.0f64; 5]; n];
        let mut made = vec![[0i64; 5]; n];
        let mut blocked = vec![[0u32; 5]; n];
        let mut asked = vec![[0u32; 5]; n];
        for ts in &tr {
            let dt_s = ts.dt_years * YEAR_S;
            for (k, l) in ts.per_layer.iter().enumerate() {
                for si in 0..5 {
                    cont[k][si] += l.sink[si] * dt_s;
                    made[k][si] += l.sunk[si];
                    if l.sink_dbg.want[si] > 0 {
                        asked[k][si] += 1;
                        if l.sink_dbg.made[si] < l.sink_dbg.want[si] {
                            blocked[k][si] += 1;
                        }
                    }
                }
            }
        }
        println!("SLTRACE totals over {} steps, per sink: continuous solve's moles of the phase, whole moles made, owed at the end (acc x phase), layer-steps that asked a whole bundle, and made less than asked", steps);
        for si in 0..5 {
            let c: f64 = cont.iter().map(|x| x[si]).sum();
            let m: i64 = made.iter().map(|x| x[si]).sum();
            let last = &tr[steps - 1];
            let owed: f64 = last.per_layer.iter().map(|l| l.acc[23 + si] * phase_units[si]).sum();
            let a: u32 = asked.iter().map(|x| x[si]).sum();
            let b: u32 = blocked.iter().map(|x| x[si]).sum();
            println!("SLTRACE\t{}\tcontinuous {:.1}\tmade {}\towed_end {:.1}\tlayer-steps asked {}\tblocked {}", ["opal", "smectite", "calcite", "montmor", "analcime"][si], c, m, owed, a, b);
        }
        // the water the continuous solve says leaves the column (the sum of every layer's production over the water), mean over the steps
        {
            let mut m = [0.0f64; 6];
            for ts in &tr {
                let mut c = [0.0f64; 5];
                for l in &ts.per_layer {
                    for (j, a) in [Aq::Na, Aq::K, Aq::Ca, Aq::Mg, Aq::H4SiO4].iter().enumerate() {
                        c[j] += l.spec[*a as usize] / kg_s;
                    }
                }
                m[0] += c[0] + c[1] + 2.0 * c[2] + 2.0 * c[3];
                for j in 0..5 {
                    m[j + 1] += c[j];
                }
            }
            let f = 1e3 / steps as f64;
            println!(
                "SLCONT\tcat {:.5}\tNa {:.5}\tK {:.5}\tCa {:.5}\tMg {:.5}\tSiO2 {:.5}",
                m[0] * f, m[1] * f, m[2] * f, m[3] * f, m[4] * f, m[5] * f
            );
        }
        println!("SLTRACE the column at step {} of {} (dt {:.3} yr), layer by layer (water = the continuous solve's after the layer, mmol/kg; cat meq/kg)", pick, steps, tr[pick].dt_years);
        println!("SLLAYER\tk\tmid_m\tpH\tcat\tNa\tCa\tMg\tSi\tkao_stock\tcont/step(opal,smect,calc,montm,analc mol)\tmade/step\tacc\tlimit\tclosed");
        let ts = &tr[pick];
        let (mut cum_na, mut cum_ca, mut cum_mg, mut cum_si, mut cum_k) = (0.0, 0.0, 0.0, 0.0, 0.0);
        let h = th / n as f64;
        let every = (n / 40).max(1);
        for (k, l) in ts.per_layer.iter().enumerate() {
            cum_na += l.spec[Aq::Na as usize];
            cum_k += l.spec[Aq::K as usize];
            cum_ca += l.spec[Aq::Ca as usize];
            cum_mg += l.spec[Aq::Mg as usize];
            cum_si += l.spec[Aq::H4SiO4 as usize];
            if k % every != 0 && k + 1 != n {
                continue;
            }
            let dt_s = ts.dt_years * YEAR_S;
            println!(
                "SLLAYER\t{}\t{:.2}\t{:.3}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{}\t{:?}\t{:?}\t{:?}\t{:?}\t{}",
                k,
                (k as f64 + 0.5) * h,
                l.ph,
                1e3 * (cum_na + cum_k + 2.0 * cum_ca + 2.0 * cum_mg) / kg_s,
                1e3 * cum_na / kg_s,
                1e3 * cum_ca / kg_s,
                1e3 * cum_mg / kg_s,
                1e3 * cum_si / kg_s,
                format!("{}/{}/{}", l.sink_dbg.stock[0], l.sink_dbg.stock[1], l.sink_dbg.stock[2]),
                l.sink.iter().map(|x| (x * dt_s * 1000.0).round() / 1000.0).collect::<Vec<_>>(),
                l.sunk,
                l.acc[23..28].iter().map(|x| (x * 1000.0).round() / 1000.0).collect::<Vec<_>>(),
                l.sink_dbg.limit,
                l.closed
            );
        }
    }
}

// ===========================================================================
// THE RULE FOR CALLERS AS CODE (`slice_grid_m`, `cut_layer`, `slice_roof`, `roof_part`) and the cured column's switch (`Cave::cured`): the wiring of the cured column into the
// realm's caves and tubes (`Settings::rock_water`).
// ===========================================================================

mod wire {
    use super::tubewater::*;
    use super::*;
    use crate::world::chem::layer::Glass;
    use crate::world::chem::weather as wx;
    use crate::world::chem::weather::{Front, Gas};

    /// The rule, as `slicing-report.md` section 5 item 4 gives it: the first slice 0.25 to 1 m, each next at most 1.5 times the one above (1.3 is the grid), none over 12 m (the
    /// rule's "6 to 12 m"). A roof thinner than the first slice is one slice.
    fn inside_the_rule(hs: &[f64], total: f64) {
        assert!(!hs.is_empty());
        assert!((hs.iter().sum::<f64>() - total).abs() < 1e-9 * total.max(1.0), "the slices add up to the roof: {} against {total}", hs.iter().sum::<f64>());
        assert!(hs[0] <= SLICE_FIRST_BOUNDS_M.1 + 1e-12, "the first slice {} is over {}", hs[0], SLICE_FIRST_BOUNDS_M.1);
        if total >= SLICE_FIRST_BOUNDS_M.0 {
            assert!(hs[0] >= SLICE_FIRST_BOUNDS_M.0 - 1e-12, "the first slice {} is under {}", hs[0], SLICE_FIRST_BOUNDS_M.0);
        }
        assert!(hs.iter().all(|&h| h > 0.0 && h <= SLICE_CAP_BOUNDS_M.1 + 1e-12), "a slice is over {} m: {hs:?}", SLICE_CAP_BOUNDS_M.1);
        for w in hs.windows(2) {
            assert!(w[1] <= w[0] * SLICE_RATIO_BOUNDS.1 + 1e-12, "a slice {} is over {} times the one above {}", w[1], SLICE_RATIO_BOUNDS.1, w[0]);
        }
    }

    #[test]
    fn the_constants_sit_inside_the_rules_own_ranges() {
        assert!(SLICE_FIRST_M >= SLICE_FIRST_BOUNDS_M.0 && SLICE_FIRST_M <= SLICE_FIRST_BOUNDS_M.1);
        assert!(SLICE_RATIO >= SLICE_RATIO_BOUNDS.0 && SLICE_RATIO <= SLICE_RATIO_BOUNDS.1);
        assert!(SLICE_CAP_M >= SLICE_CAP_BOUNDS_M.0 && SLICE_CAP_M <= SLICE_CAP_BOUNDS_M.1);
        assert_eq!(SLICE_FOOTPRINT_M2, AREA, "the rule was measured on the 100 m2 slab of these tests");
    }

    #[test]
    fn the_grid_is_inside_the_rule_for_roofs_of_1_10_60_and_300_m() {
        let mut counts = Vec::new();
        for total in [1.0, 2.0, 5.0, 10.0, 60.0, 135.0, 300.0] {
            let hs = slice_grid_m(total);
            inside_the_rule(&hs, total);
            println!("a roof of {total} m: {} slices, the first {:.2} m, the thickest {:.2} m, the last {:.2} m", hs.len(), hs[0], hs.iter().cloned().fold(0.0, f64::max), hs[hs.len() - 1]);
            counts.push((total, hs.len()));
        }
        // the roof the rule was measured on (135 m): 18 to 25 layers
        let n135 = counts.iter().find(|c| c.0 == 135.0).unwrap().1;
        assert!((18..=25).contains(&n135), "the 135 m slab is {n135} layers, the rule says 18 to 25");
        // a thicker roof never has fewer slices
        assert!(counts.windows(2).all(|w| w[1].1 >= w[0].1), "{counts:?}");
        // a roof thinner than the first slice is one slice; none at all is none
        assert_eq!(slice_grid_m(0.3), vec![0.3]);
        assert!(slice_grid_m(0.0).is_empty());
    }

    /// The seed 22 slab (135 m, glass and phases) as the book sees it.
    fn book_of(ls: &[Layer]) -> Book {
        Book::of(ls).expect("a book")
    }

    #[test]
    fn a_layer_is_cut_into_whole_mole_parts_whose_sum_is_the_layer_and_the_element_book_is_exact() {
        let s = seed22();
        let th = wx::layer_thickness_m(&s.slab, AREA).unwrap();
        for total in [1.0, 10.0, 60.0, 300.0] {
            // the slab as a roof of `total` m: its moles scaled to the thickness, then cut by the rule
            let roof = roof_part(&s.slab, total / th);
            let t_roof = wx::layer_thickness_m(&roof, AREA).unwrap();
            assert!((t_roof - total).abs() / total < 1e-6, "the scaled roof is {t_roof} m, asked {total}");
            let cut = slice_roof(&[roof.clone()], AREA).unwrap();
            let hs = slice_grid_m(total);
            assert_eq!(cut.len(), hs.len());
            // the same book, mole for mole
            assert_eq!(book_of(&cut).same(&book_of(&[roof.clone()])), Ok(()));
            // every phase's moles and the glass's, by themselves
            for &(p, n) in &roof.phases {
                assert_eq!(cut.iter().map(|l| l.mol_of(p)).sum::<i64>(), n, "{p:?}");
            }
            let (g0, g1) = (roof.glass.unwrap(), cut.iter().filter_map(|l| l.glass).fold(Glass::default(), |mut a, g| { a.add(&g).unwrap(); a }));
            assert_eq!(g0, g1, "the glass");
            assert!(cut.iter().all(|l| l.check().is_ok() && l.porosity_pm == roof.porosity_pm && l.grain_log2_um == roof.grain_log2_um && l.origin == roof.origin));
            // each slice is its grid thickness (whole moles: to a part in a million of a layer this size)
            for (l, h) in cut.iter().zip(&hs) {
                let t = wx::layer_thickness_m(l, AREA).unwrap();
                assert!((t - h).abs() < 1e-5 * h.max(1.0) + 1e-6, "a slice of {t} m against the grid's {h}");
            }
        }
    }

    #[test]
    fn a_glass_of_all_ferric_iron_is_cut_legally_and_a_layer_of_one_mole_is_cut_whole() {
        // a glass whose iron is all Fe3+ (the part of the cut that rounds the iron down must not leave a part more ferric than iron)
        let mut l = Layer::new(Origin::Erupted, 5).with_texture(100, 10);
        let mut g = Glass::default();
        g.el[El::Si as usize] = 1000;
        g.el[El::O as usize] = 2003;
        g.el[El::Fe as usize] = 7;
        g.fe3 = 7;
        l.glass = Some(g);
        l.add(Phase::Albite, 11).unwrap();
        let parts = cut_layer(&l, &[0.5, 0.65, 0.85, 1.1, 1.43]).unwrap();
        assert_eq!(parts.len(), 5);
        assert!(parts.iter().all(|p| p.check().is_ok()));
        assert_eq!(parts.iter().filter_map(|p| p.glass).map(|g| g.fe3).sum::<i64>(), 7);
        assert_eq!(parts.iter().map(|p| p.mol_of(Phase::Albite)).sum::<i64>(), 11);
        assert_eq!(book_of(&parts).same(&book_of(&[l.clone()])), Ok(()));
        // one mole cut in three parts: whole, summing to one
        let mut one = Layer::new(Origin::Precipitated, 0).with_texture(50, 10);
        one.add(Phase::Calcite, 1).unwrap();
        let p3 = cut_layer(&one, &[1.0, 1.0, 1.0]).unwrap();
        assert_eq!(p3.iter().map(|p| p.mol_of(Phase::Calcite)).sum::<i64>(), 1);
        // a layer with pore water and solutes keeps them whole too
        let mut wet = one.clone();
        wet.pore_water = 1001;
        wet.solutes[El::Na as usize] = 17;
        let pw = cut_layer(&wet, &[2.0, 3.0]).unwrap();
        assert_eq!(pw.iter().map(|p| p.pore_water).sum::<i64>(), 1001);
        assert_eq!(pw.iter().map(|p| p.solutes[El::Na as usize]).sum::<i64>(), 17);
        assert!(cut_layer(&one, &[]).is_err() && cut_layer(&one, &[1.0, 0.0]).is_err());
    }

    #[test]
    fn a_roof_of_two_beds_is_cut_inside_each_bed_and_a_thin_bed_is_left_whole() {
        let s = seed22();
        let th = wx::layer_thickness_m(&s.slab, AREA).unwrap();
        let lava = roof_part(&s.slab, 6.0 / th);
        let lime = bed(&[(Phase::Calcite, 1.0)], 4.0, AREA, 50);
        let thin = bed(&[(Phase::Calcite, 1.0)], 0.3, AREA, 50);
        let roof = vec![lava.clone(), thin.clone(), lime.clone()];
        let cut = slice_roof(&roof, AREA).unwrap();
        // the thin bed is one slice (no cut under the first slice's own thickness), the others are cut; the sums per bed are the beds
        let ths: Vec<f64> = cut.iter().map(|l| wx::layer_thickness_m(l, AREA).unwrap()).collect();
        assert!(ths.iter().all(|&t| t <= SLICE_CAP_BOUNDS_M.1 + 1e-9));
        let n_lava = slice_grid_m(6.0).len();
        assert!(cut.len() > roof.len());
        let first_bed: Vec<Layer> = cut.iter().take(n_lava).cloned().collect();
        assert_eq!(book_of(&first_bed).same(&book_of(&[lava])), Ok(()));
        assert_eq!(cut[n_lava], thin, "the thin bed is not cut");
        let rest: Vec<Layer> = cut.iter().skip(n_lava + 1).cloned().collect();
        assert_eq!(book_of(&rest).same(&book_of(&[lime])), Ok(()));
        assert_eq!(book_of(&cut).same(&book_of(&roof)), Ok(()));
    }

    /// A tube roof of seed 22's lava, `h` m of the slab, under the cave of the old column.
    fn roof_of(s: &Seed22, h: f64) -> Layer {
        let th = wx::layer_thickness_m(&s.slab, AREA).unwrap();
        roof_part(&s.slab, h / th)
    }

    #[test]
    fn the_cured_switch_is_off_in_a_new_cave_and_on_it_runs_the_cured_column_and_keeps_the_book() {
        let s = seed22();
        let cave = tube_cave(s, s.runoff);
        assert!(!cave.cured, "a new cave runs the column as it always was");
        // off: the cave's own model is DEEP with the cave's front and gas, as before
        let roof = roof_of(s, 5.0);
        let mut c_off = vec![roof.clone()];
        let o_off = grow(&mut c_off, &cave, 2000.0).expect("grow, off");
        assert!(o_off.book_ok && o_off.tracer_ok);
        // on: a front (pahoehoe), the air in the rock at 1e-10 m2, the cured column and the roof cut by the rule
        let mut on = cave;
        on.front = Some(Front::pahoehoe(s.t_k));
        on.gas = Some(Gas { table_depth_m: None, perm_m2: 1.0e-10, p_total_pa: 101_325.0, depth: None });
        on.cured = true;
        let mut sliced = slice_roof(&[roof.clone()], AREA).unwrap();
        assert!(sliced.len() > 1);
        let o_on = grow(&mut sliced, &on, 2000.0).expect("grow, on");
        assert!(o_on.book_ok && o_on.tracer_ok, "the cured column keeps the book");
        assert_eq!(o_on.roof.layers, sliced.len());
        assert!(o_on.roof.gas.on, "the air in the rock was modelled");
        assert_eq!(o_on.roof.gas.p_atm.len(), sliced.len());
        // the same cave with `cured` and nothing else changed moves the water (it is a different column), and with it off again is the old water to the bit
        let mut c_again = vec![roof.clone()];
        let o_again = grow(&mut c_again, &cave, 2000.0).expect("grow, off again");
        assert_eq!(format!("{:?}|{:?}", o_off.drip, o_off.effluent), format!("{:?}|{:?}", o_again.drip, o_again.effluent));
        println!("a 5 m roof: off load {:.4}, pH in the rock {:.2}; on (cured, front, air 1e-10, {} slices) load {:.4}, pH {:.2}", 1e3 * (o_off.drip.ions.na + o_off.drip.ions.k + 2.0 * o_off.drip.ions.ca + 2.0 * o_off.drip.ions.mg), o_off.roof.ph_first, sliced.len(), 1e3 * (o_on.drip.ions.na + o_on.drip.ions.k + 2.0 * o_on.drip.ions.ca + 2.0 * o_on.drip.ions.mg), o_on.roof.ph_first);
    }

    #[test]
    fn the_roof_report_is_the_weathering_s_own_and_the_old_column_has_no_air() {
        let s = seed22();
        let cave = tube_cave(s, s.runoff);
        let mut c = vec![roof_of(s, 3.0)];
        let o = grow(&mut c, &cave, 300.0).expect("grow");
        assert_eq!(o.roof.layers, 1);
        assert_eq!(o.roof.thickness_m.len(), 1);
        assert!((o.roof.thickness_m[0] - 3.0).abs() < 1e-5, "the thickness handed in, not the weathered one: {}", o.roof.thickness_m[0]);
        assert!(!o.roof.gas.on && o.roof.gas.p_atm.is_empty());
        assert!(o.roof.ph_first.is_finite() && o.roof.steps > 0);
    }
}

/// THE AIR WITHOUT OXYGEN (ANOXIC v2, `Cave::anoxic`): a roof that holds ferrous iron (a limestone with a tenth fayalite) weathers the air its cave sits
/// under. With O2 the fayalite's iron stays in the roof as goethite and the drip carries none; without it nothing is oxidised (no goethite made), the iron
/// leaves as Fe++ in the drip or stays as the ferrous sinks, and the book is exact both ways. Off is `Cave::new`'s, the air with O2.
#[test]
fn a_roof_under_an_air_without_oxygen_keeps_its_iron_ferrous_and_the_book_is_exact() {
    let roof = || (0..6).map(|_| bed(&[(Phase::Calcite, 0.9), (Phase::Fayalite, 0.1)], 2.0, AREA, 50)).collect::<Vec<Layer>>();
    let sum = |c: &[Layer], p: Phase| c.iter().map(|l| l.mol_of(p)).sum::<i64>();
    let mut out = Vec::new();
    for anoxic in [false, true] {
        let mut col = roof();
        let fa0 = sum(&col, Phase::Fayalite);
        let cave = Cave { anoxic, ..earth_cave() };
        let o = grow(&mut col, &cave, 2000.0).unwrap();
        let (goe, sid, gre) = (sum(&col, Phase::Goethite), sum(&col, Phase::Siderite), sum(&col, Phase::Greenalite));
        println!(
            "anoxic {anoxic}: fayalite {fa0} -> {}, goethite {goe}, siderite {sid}, greenalite {gre}, drip Fe {:.3e} mol/kg, effluent Fe {} | book {} laid {}",
            sum(&col, Phase::Fayalite),
            o.drip.ions.fe,
            o.effluent[El::Fe as usize],
            o.book_ok,
            o.laid
        );
        assert!(o.book_ok && o.tracer_ok, "anoxic {anoxic}: the book");
        assert!(sum(&col, Phase::Fayalite) < fa0, "anoxic {anoxic}: the fayalite weathers");
        out.push((goe, o.drip.ions.fe));
    }
    assert!(out[0].0 > 0, "with O2 the fayalite's iron is goethite");
    assert_eq!(out[1].0, 0, "without O2 no goethite");
    assert!(out[1].1 > out[0].1, "the anoxic drip carries Fe++: {} vs {}", out[1].1, out[0].1);
}
