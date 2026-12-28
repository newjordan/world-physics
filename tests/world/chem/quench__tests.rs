use super::*;
use crate::world::chem::layer::Book;
use crate::world::chem::oxide::{aw, Ox};
use crate::world::chem::rate::{log_k_basalt_glass, log_q_basalt_glass, GLASS_NU_H, GLASS_NU_H_PRINTED};
use crate::world::chem::sea;

// Sources: source notes: palagonite.md (Prause et al. 2022 Tables 2, 3, 4;
// Prause et al. 2020 rates; the UBC hyaloclastite and pillow definitions).

/// Prause's 100 g of initial sideromelane, in grams, scaled up so whole-mole
/// rounding is a part in 1e8. The glass below is the 98.46 g of every 100 that
/// Table 2 analyses; the other 1.54 g is not in the model.
const PRAUSE_BASIS_G: f64 = 1.0e9;

/// Prause 2022 Table 2, SE-01 sideromelane (n = 102), wt%: the ten oxides it
/// prints. They sum to 98.46; the rest is not analysed.
const SDML_SE01: [(Ox, f64); 10] = [
    (Ox::SiO2, 46.66),
    (Ox::TiO2, 2.61),
    (Ox::Al2O3, 16.32),
    (Ox::FeO, 12.33),
    (Ox::MnO, 0.21),
    (Ox::MgO, 5.79),
    (Ox::CaO, 9.59),
    (Ox::Na2O, 3.86),
    (Ox::K2O, 0.71),
    (Ox::P2O5, 0.37),
];

/// Table 2, SE-01 gel palagonite "PG I" (n = 47), wt%; the sum is 84.83.
const PG1_SE01: [(Ox, f64); 10] = [
    (Ox::SiO2, 36.86),
    (Ox::TiO2, 3.86),
    (Ox::Al2O3, 10.62),
    (Ox::FeO, 17.37),
    (Ox::MnO, 0.27),
    (Ox::MgO, 4.58),
    (Ox::CaO, 9.24),
    (Ox::Na2O, 1.15),
    (Ox::K2O, 0.34),
    (Ox::P2O5, 0.53),
];

/// Table 2, SE-02b "PG I" (n = 14), wt%; the sum is 87.54.
const PG1_SE02B: [(Ox, f64); 10] = [
    (Ox::SiO2, 36.64),
    (Ox::TiO2, 4.18),
    (Ox::Al2O3, 10.90),
    (Ox::FeO, 19.31),
    (Ox::MnO, 0.34),
    (Ox::MgO, 5.34),
    (Ox::CaO, 8.89),
    (Ox::Na2O, 1.03),
    (Ox::K2O, 0.35),
    (Ox::P2O5, 0.56),
];

/// Table 2's relative standard deviation (%) of the SE-01 palagonitised glass
/// (PG, n = 122) where printed. MnO and P2O5 print none.
fn rsd_pg(ox: Ox) -> Option<f64> {
    Some(match ox {
        Ox::SiO2 => 7.7,
        Ox::TiO2 => 22.2,
        Ox::Al2O3 => 14.6,
        Ox::FeO => 14.1,
        Ox::MgO => 38.0,
        Ox::CaO => 22.6,
        Ox::Na2O => 65.4,
        Ox::K2O => 34.9,
        _ => return None,
    })
}

/// Table 4, step 1 ("this study"), g of oxide per 100 g of initial sideromelane.
const TABLE4_STEP1_G: [(Ox, f64); 9] = [
    (Ox::SiO2, -22.6),
    (Ox::TiO2, 0.2),
    (Ox::Al2O3, -9.1),
    (Ox::FeO, 0.8),
    (Ox::MnO, 0.01),
    (Ox::MgO, -3.1),
    (Ox::CaO, -3.2),
    (Ox::Na2O, -3.0),
    (Ox::K2O, -0.5),
];

/// Prause 2020 abstract: "Alteration rates range between 1.05 - 42.5 um/yr for
/// palagonitization of glass ... over a temperature interval of 47 - 140 C."
const RATE_UM_YR: (f64, f64) = (1.05, 42.5);
const T_RANGE_C: (f64, f64) = (47.0, 140.0);

/// Table 3, SE-02b pore fluids: (depth m, T C, pH, Al ppm as the extract
/// prints it, normalised to seawater Cl).
const TABLE3: [(u32, f64, f64, f64); 13] = [
    (56, 81.0, 6.95, 393.0),
    (66, 108.0, 7.27, 122.0),
    (77, 108.0, 7.27, 503.0),
    (93, 118.0, 7.24, 150.0),
    (102, 118.0, 7.24, 230.0),
    (121, 122.0, 7.6, 53.0),
    (128, 122.0, 7.6, 326.0),
    (139, 99.0, 7.45, 680.0),
    (148, 99.0, 7.45, 15.0),
    (157, 82.0, 7.57, 64.0),
    (166, 82.0, 7.57, 429.0),
    (175, 82.0, 7.23, 130.0),
    (181, 82.0, 7.23, 742.0),
];

const K0: f64 = 273.15;

fn at(e: El) -> usize {
    e as usize
}

/// Whole moles of `grams` of an analysis (wt%, used as printed, not rescaled).
/// Each oxide's cations are rounded to whole moles and its oxygen follows
/// from the rounded cations (as `primary::element_moles` does). Iron is all
/// FeO.
fn glass_of(analysis: &[(Ox, f64)], grams: f64) -> Glass {
    let mut g = Glass::default();
    for &(ox, wt) in analysis {
        let (cat, oxy) = ox.cations_oxygens();
        let el = match ox {
            Ox::SiO2 => El::Si,
            Ox::TiO2 => El::Ti,
            Ox::Al2O3 => El::Al,
            Ox::FeO => El::Fe,
            Ox::MnO => El::Mn,
            Ox::MgO => El::Mg,
            Ox::CaO => El::Ca,
            Ox::Na2O => El::Na,
            Ox::K2O => El::K,
            Ox::P2O5 => El::P,
            _ => unreachable!("not an oxide of the tables"),
        };
        let cations = (grams * wt / 100.0 / ox.molar_mass() * cat as f64).round() as i64;
        g.el[at(el)] += cations;
        g.el[at(El::O)] += (cations * oxy as i64 + cat as i64 / 2) / cat as i64;
    }
    g
}

fn sdml() -> Glass {
    glass_of(&SDML_SE01, PRAUSE_BASIS_G)
}

/// The sea as an element vector: `kg` of Reference-Composition seawater at
/// practical salinity 35 (`sea::composition`). Species the element set cannot
/// hold (Sr, Br, F, and the B of the borates) are left out; their H and O are
/// kept. The water is the rest of the mass.
fn seawater(kg: f64) -> [i64; N_EL] {
    use sea::Sol;
    let n = sea::composition(35.0);
    let mut v = [0.0f64; N_EL];
    let mut add = |e: El, x: f64| v[at(e)] += x * kg;
    add(El::Na, n[Sol::Na as usize]);
    add(El::Mg, n[Sol::Mg as usize]);
    add(El::Ca, n[Sol::Ca as usize]);
    add(El::K, n[Sol::K as usize]);
    add(El::Cl, n[Sol::Cl as usize]);
    // SO4 2-: S + 4 O.
    add(El::S, n[Sol::SO4 as usize]);
    add(El::O, 4.0 * n[Sol::SO4 as usize]);
    // HCO3-: H C 3 O. CO3 2-: C 3 O. CO2: C 2 O.
    add(El::H, n[Sol::HCO3 as usize]);
    add(El::C, n[Sol::HCO3 as usize] + n[Sol::CO3 as usize] + n[Sol::CO2 as usize]);
    add(El::O, 3.0 * n[Sol::HCO3 as usize] + 3.0 * n[Sol::CO3 as usize] + 2.0 * n[Sol::CO2 as usize]);
    // B(OH)4- (H4 O4), B(OH)3 (H3 O3), OH- (H O).
    add(El::H, 4.0 * n[Sol::BOH4 as usize] + 3.0 * n[Sol::BOH3 as usize] + n[Sol::OH as usize]);
    add(El::O, 4.0 * n[Sol::BOH4 as usize] + 3.0 * n[Sol::BOH3 as usize] + n[Sol::OH as usize]);
    // 1 kg of seawater is S_R g of salt and the rest water.
    let water_mol = (1000.0 - sea::reference_salinity(35.0)) / (2.0 * aw::H + aw::O);
    add(El::H, 2.0 * water_mol);
    add(El::O, water_mol);
    v.map(|x| x.round() as i64)
}

/// The SE-02b pore fluid at 121 m (Table 3: T 122 C, pH 7.6) as an element
/// vector for `kg` of fluid: Na 5138, K 1356, Mg 182, Fe 230, Al 53, SO4 1361,
/// SiO2 1925, Ca 11748 mg/kg, and Cl 19400 (the seawater value they
/// normalise to). No Mn: Table 3 prints none.
fn pore_fluid_121m(kg: f64) -> [i64; N_EL] {
    let mut v = [0.0f64; N_EL];
    let mut add = |e: El, mg_per_kg: f64, molar: f64| v[at(e)] += mg_per_kg * kg / 1000.0 / molar;
    add(El::Na, 5138.0, aw::NA);
    add(El::K, 1356.0, aw::K);
    add(El::Mg, 182.0, aw::MG);
    add(El::Fe, 230.0, aw::FE);
    add(El::Al, 53.0, aw::AL);
    add(El::Ca, 11748.0, aw::CA);
    add(El::Cl, 19400.0, aw::CL);
    add(El::Si, 1925.0, Ox::SiO2.molar_mass());
    let so4 = aw::S + 4.0 * aw::O;
    add(El::S, 1361.0, so4);
    add(El::O, 4.0 * 1361.0, so4);
    let dissolved_g = (5138.0 + 1356.0 + 182.0 + 230.0 + 53.0 + 11748.0 + 19400.0 + 1925.0 + 1361.0) / 1000.0;
    let water_mol = (1000.0 - dissolved_g) * kg / 1000.0 / (2.0 * aw::H + aw::O);
    v[at(El::H)] += 2.0 * water_mol;
    v[at(El::O)] += water_mol;
    v.map(|x| x.round() as i64)
}

/// Book of a layer plus a sea vector: the whole system the exchange moves
/// elements within.
fn whole_book(l: &Layer, sea: &[i64; N_EL]) -> Book {
    let mut b = Book::of(std::slice::from_ref(l)).unwrap();
    for i in 0..N_EL {
        b.el[i] += sea[i] as i128;
    }
    b
}

fn frag() -> Layer {
    quench(&sdml(), Contact::Fragmenting, 0)
}

/// A fluid for the exact-arithmetic tests (their numbers do not depend on it).
const FLUID: Fluid = Fluid { ph: 7.6, a_al3: 1.0e-4 };

fn rel_pct(model: f64, source: f64) -> f64 {
    (model - source) / source * 100.0
}

/// Run to the end of step 1: every fresh mole converted.
fn full_step1(layer: &mut Layer, rind: &mut Rind, sea: &mut [i64; N_EL]) -> Exchange {
    palagonitize(layer, rind, sea, 373.15, 1.0e12, &FLUID).unwrap()
}

fn oxide_g(g: &Glass, ox: Ox) -> f64 {
    glass_oxides(g).get(ox) / 100.0 * glass_mass_g(g)
}

// ---- quench ---------------------------------------------------------------

#[test]
fn quench_keeps_the_melt_whole() {
    let mut melt = sdml();
    melt.fe3 = 1_234_567; // ferric iron is carried too
    for how in [Contact::Effusive, Contact::Fragmenting] {
        let l = quench(&melt, how, 7);
        assert_eq!(l.origin, Origin::Quenched);
        assert_eq!(l.age_ka, 7);
        assert_eq!(l.glass, Some(melt), "sideromelane is the melt, element for element");
        assert!(l.phases.is_empty());
        assert_eq!(l.pore_water, 0);
        assert_eq!(l.solutes, [0; N_EL]);
        // Nothing gained or lost: the layer's elements are the melt's.
        assert_eq!(l.elements().unwrap(), melt.el);
        assert_eq!(Book::of(std::slice::from_ref(&l)).unwrap().el, melt.el.map(|x| x as i128));
        l.check().unwrap();
    }
}

#[test]
fn quench_texture_follows_the_definitions() {
    // palagonite.md E: hyaloclastite forms by "quench fragmentation or through
    // phreatomagmatic eruption (explosive magma-water interaction)" and its
    // clasts are "most commonly mm to cm across"; pillows "form through
    // effusive subaqueous or submarine eruption" and are "a few centimeters to
    // more than a meter in diameter".
    assert_eq!(Contact::Fragmenting.texture(), Texture::Hyaloclastite);
    assert_eq!(Contact::Effusive.texture(), Texture::Pillow);
    let h = quench(&sdml(), Contact::Fragmenting, 0);
    let p = quench(&sdml(), Contact::Effusive, 0);
    assert_eq!(texture(&h), Some(Texture::Hyaloclastite));
    assert_eq!(texture(&p), Some(Texture::Pillow));
    let dh = grain_m(&h);
    let dp = grain_m(&p);
    println!("hyaloclastite grain {:.2} mm, pillow {:.1} cm", dh * 1e3, dp * 1e2);
    assert!((1.0e-3..=1.0e-2).contains(&dh), "mm to cm: {dh} m");
    assert!((0.03..=1.0).contains(&dp), "a few cm to a metre: {dp} m");
    // Only a quench layer has a texture.
    let mut other = h.clone();
    other.origin = Origin::Erupted;
    assert_eq!(texture(&other), None);
}

#[test]
#[should_panic(expected = "invalid melt")]
fn quench_refuses_an_invalid_melt() {
    let mut g = sdml();
    g.fe3 = g.el[at(El::Fe)] + 1;
    quench(&g, Contact::Fragmenting, 0);
}

// ---- the book -------------------------------------------------------------

#[test]
fn book_is_exact_before_and_after() {
    let mut layer = frag();
    let mut rind = Rind::default();
    let mut sea = seawater(5.0e9);
    let before = whole_book(&layer, &sea);
    // Pieces of a changing history: cool and short, hot and long.
    for (t_c, years) in [(20.0, 3.0), (60.0, 0.5), (100.0, 40.0), (120.0, 10.0)] {
        let ex = palagonitize(&mut layer, &mut rind, &mut sea, K0 + t_c, years, &FLUID).unwrap();
        assert!((0.0..=1.0).contains(&ex.fraction));
        assert_eq!(whole_book(&layer, &sea).same(&before), Ok(()), "after {t_c} C for {years} yr");
        layer.check().unwrap();
    }
    let fresh = rind.fresh(&layer).unwrap();
    println!("fresh Si left after the history: {} of {}", fresh.el[at(El::Si)], sdml().el[at(El::Si)]);
    mature(&mut layer, &mut rind, &mut sea, 0.6).unwrap();
    assert_eq!(whole_book(&layer, &sea).same(&before), Ok(()), "after maturing");
    // The rind is a part of the layer's glass, never more.
    let fresh = rind.fresh(&layer).unwrap();
    fresh.check().unwrap();
    let g = layer.glass.unwrap();
    for i in 0..N_EL {
        assert_eq!(fresh.el[i] + rind.gel.el[i] + rind.mature.el[i], g.el[i]);
    }
    // A hand-broken book is caught (the check can fail).
    let mut broken = sea;
    broken[at(El::Mg)] -= 1;
    assert!(whole_book(&layer, &broken).same(&before).is_err());
}

#[test]
fn the_exchange_is_the_sea_giving_what_the_glass_takes() {
    let mut layer = frag();
    let g0 = layer.glass.unwrap();
    let mut rind = Rind::default();
    let mut sea = seawater(5.0e9);
    let s0 = sea;
    let ex = full_step1(&mut layer, &mut rind, &mut sea);
    let g1 = layer.glass.unwrap();
    for i in 0..N_EL {
        assert_eq!(g1.el[i] - g0.el[i], ex.from_sea[i], "{:?}: glass moved by what the sea gave", ELS[i]);
        assert_eq!(s0[i] - sea[i], ex.from_sea[i], "{:?}: the sea gave it", ELS[i]);
    }
}

#[test]
fn a_refusal_changes_nothing() {
    let layer0 = frag();
    let sea0 = seawater(5.0e9);
    let r0 = Rind::default();
    let cases: [(&str, f64, f64, Fluid); 5] = [
        ("negative years", 373.15, -1.0, FLUID),
        ("nan years", 373.15, f64::NAN, FLUID),
        ("zero kelvin", 0.0, 1.0, FLUID),
        ("no aluminium activity", 373.15, 1.0, Fluid { ph: 7.0, a_al3: 0.0 }),
        ("nan ph", 373.15, 1.0, Fluid { ph: f64::NAN, a_al3: 1e-6 }),
    ];
    for (what, t, y, f) in cases {
        let (mut l, mut r, mut s) = (layer0.clone(), r0, sea0);
        assert!(matches!(palagonitize(&mut l, &mut r, &mut s, t, y, &f), Err(QuenchError::Input(_))), "{what}");
        assert_eq!((l, r, s), (layer0.clone(), r0, sea0), "{what}");
    }
    // No glass.
    let (mut l, mut r, mut s) = (Layer::new(Origin::Quenched, 0), r0, sea0);
    assert_eq!(palagonitize(&mut l, &mut r, &mut s, 373.15, 1.0, &FLUID), Err(QuenchError::NoGlass));
    assert_eq!(mature(&mut l, &mut r, &mut s, 0.5), Err(QuenchError::NoGlass));
    // A sea with no water to give the gel.
    let (mut l, mut r, mut s) = (layer0.clone(), r0, [0i64; N_EL]);
    assert_eq!(palagonitize(&mut l, &mut r, &mut s, 373.15, 1.0e12, &FLUID), Err(QuenchError::ShortSea(El::H)));
    assert_eq!((l, r, s), (layer0.clone(), r0, [0i64; N_EL]));
    // A rind that claims more than the glass.
    let (mut l, mut r, mut s) = (layer0.clone(), r0, sea0);
    r.gel = l.glass.unwrap();
    r.mature = l.glass.unwrap();
    let bad = r;
    assert!(matches!(palagonitize(&mut l, &mut r, &mut s, 373.15, 1.0, &FLUID), Err(QuenchError::Inconsistent(_))));
    assert_eq!((l, r, s), (layer0.clone(), bad, sea0));
    // A glass with no silicon cannot set a rate.
    let mut nosi = layer0.clone();
    let mut g = nosi.glass.unwrap();
    g.el[at(El::Si)] = 0;
    nosi.glass = Some(g);
    let (mut r, mut s) = (r0, sea0);
    assert_eq!(palagonitize(&mut nosi, &mut r, &mut s, 373.15, 1.0, &FLUID), Err(QuenchError::NoSilicon));
    // Maturing a fraction outside 0..=1.
    let (mut l, mut r, mut s) = (layer0.clone(), r0, sea0);
    assert!(matches!(mature(&mut l, &mut r, &mut s, 1.5), Err(QuenchError::Input(_))));
}

/// A fluid fast enough that a few years convert a good part of the sample:
/// pH 7.6 water at 100 C with its free Al3+ at gibbsite saturation. (This was
/// a stated Al3+ of 1e-6, which made a ~1e6 boost under the old a_Al^-1 law;
/// under the sourced -1/3 order the physical activity does the job.)
fn fast() -> Fluid {
    Fluid::at_gibbsite_saturation(7.6, 373.15)
}

#[test]
fn pieces_of_time_add_up() {
    // Two runs of t and one of 2t convert the same glass (to whole-mole
    // rounding): the first-order law composes.
    let t = 373.15;
    let fast = fast();
    let (mut a, mut ra, mut sa) = (frag(), Rind::default(), seawater(5.0e9));
    let (mut b, mut rb, mut sb) = (frag(), Rind::default(), seawater(5.0e9));
    let f1 = palagonitize(&mut a, &mut ra, &mut sa, t, 1.0, &fast).unwrap().fraction;
    palagonitize(&mut a, &mut ra, &mut sa, t, 1.0, &fast).unwrap();
    let f2 = palagonitize(&mut b, &mut rb, &mut sb, t, 2.0, &fast).unwrap().fraction;
    let two = ra.fresh(&a).unwrap().el[at(El::Si)] as f64;
    let one = rb.fresh(&b).unwrap().el[at(El::Si)] as f64;
    println!("1 yr converts {f1:.3}, 2 yr {f2:.3}; fresh Si after 1+1 yr {two:.0}, after 2 yr {one:.0}");
    assert!(f1 > 0.2 && f2 < 0.95, "the test fluid should convert a good part of the sample");
    assert!(((one - two) / one).abs() < 1e-5);
    // Hotter or longer converts more; zero years converts nothing.
    let f = |t_c: f64, y: f64| {
        let (mut l, mut r, mut s) = (frag(), Rind::default(), seawater(5.0e9));
        palagonitize(&mut l, &mut r, &mut s, K0 + t_c, y, &fast).unwrap().fraction
    };
    assert!(f(100.0, 1.0) > f(50.0, 1.0));
    assert!(f(100.0, 2.0) > f(100.0, 1.0));
    assert_eq!(f(100.0, 0.0), 0.0);
}

#[test]
fn the_surface_comes_from_the_grain() {
    // Same glass, same water: a pillow (13 cm) has 1/32 of the surface per
    // mole of a hyaloclastite (4.1 mm), so converts 1/32 as fast while the
    // conversion is small (f = 1 - exp(-6 v t / d) = 6 v t / d).
    let slow = Fluid { ph: 7.6, a_al3: 1.0e-2 };
    let conv = |how: Contact| {
        let (mut l, mut r, mut s) = (quench(&sdml(), how, 0), Rind::default(), seawater(5.0e9));
        palagonitize(&mut l, &mut r, &mut s, 373.15, 1.0, &slow).unwrap().fraction
    };
    let (h, p) = (conv(Contact::Fragmenting), conv(Contact::Effusive));
    let want = libm::exp2((grain_log2_um(Texture::Hyaloclastite) - grain_log2_um(Texture::Pillow)) as f64);
    println!("hyaloclastite converts {h:.3e} of its glass in a year, a pillow {p:.3e}: ratio {:.4} (grain ratio {want:.4})", p / h);
    assert!(h < 1e-3, "small-f regime");
    assert!(((p / h - want) / want).abs() < 1e-3);
}

// ---- step 1 against Prause's Table 2 and Table 4 --------------------------

#[test]
fn step_one_reaches_prauses_gel_palagonite() {
    let mut layer = frag();
    let mut rind = Rind::default();
    let mut sea = seawater(5.0e9);
    let before = whole_book(&layer, &sea);
    let g0 = layer.glass.unwrap();
    full_step1(&mut layer, &mut rind, &mut sea);
    assert_eq!(whole_book(&layer, &sea).same(&before), Ok(()));
    // Run to the end of step 1: no fresh glass left, all of it gel.
    assert_eq!(rind.fresh(&layer).unwrap(), Glass::default());
    assert_eq!(rind.gel, layer.glass.unwrap());
    assert_eq!(rind.mature, Glass::default());

    let gel = glass_oxides(&rind.gel);
    let model_ten: f64 = PG1_SE01.iter().map(|&(ox, _)| gel.get(ox)).sum();
    let source_ten: f64 = PG1_SE01.iter().map(|&(_, w)| w).sum();
    println!("--- step 1: model gel vs Prause 2022 Table 2 PG I SE-01 / SE-02b (wt% of the whole; H is H2O) ---");
    println!(
        "{:6} {:>6} {:>7} {:>7} {:>6} {:>6} | {:>7} {:>6} | {:>5} | {:>13}",
        "oxide", "sdml", "model", "SE-01", "d%", "RSD%", "SE-02b", "d%", "", "normalised d%"
    );
    let mut worst = (0.0f64, Ox::SiO2);
    for (i, &(ox, pg)) in PG1_SE01.iter().enumerate() {
        let model = gel.get(ox);
        let d1 = rel_pct(model, pg);
        let d2 = rel_pct(model, PG1_SE02B[i].1);
        // The same on the ten oxides' own sum, which takes the water out of it.
        let dn = rel_pct(model / model_ten, pg / source_ten);
        let rsd = rsd_pg(ox);
        println!(
            "{:6} {:6.2} {:7.2} {:7.2} {:+6.1} {:>6} | {:7.2} {:+6.1} | {:>5} | {:+13.1}",
            ox.name(),
            SDML_SE01[i].1,
            model,
            pg,
            d1,
            rsd.map_or("-".into(), |r| format!("{r:.1}")),
            PG1_SE02B[i].1,
            d2,
            "",
            dn
        );
        if let Some(r) = rsd {
            assert!(d1.abs() <= r, "{}: model {model:.2} vs PG I {pg:.2} is {d1:+.1} %, RSD {r} %", ox.name());
            assert!(dn.abs() <= r, "{} normalised: {dn:+.1} %, RSD {r} %", ox.name());
            if d1.abs() / r > worst.0 {
                worst = (d1.abs() / r, ox);
            }
        }
    }
    println!("closest to its RSD: {} at {:.0} % of it", worst.1.name(), worst.0 * 100.0);
    println!(
        "gel H2O {:.2} wt%; the ten oxides sum to {model_ten:.2} (PG I SE-01: {source_ten:.2}, so {:.1} wt% is water and unanalysed)",
        gel.get(Ox::H2O),
        100.0 - source_ten
    );

    // Grams per 100 g of Prause's initial sideromelane against Table 4's own
    // Delta C column (the sample's 98.46 g is the analysed part of those 100 g).
    println!("--- step 1, g per 100 g initial: model vs Table 4 (Ti, Fe, Mn are immobile in the model) ---");
    for &(ox, want) in &TABLE4_STEP1_G {
        let model = (oxide_g(&rind.gel, ox) - oxide_g(&g0, ox)) / PRAUSE_BASIS_G * 100.0;
        println!("{:6} model {:+7.2}   Table 4 {:+7.2}", ox.name(), model, want);
        if !matches!(ox, Ox::TiO2 | Ox::FeO | Ox::MnO) {
            // Table 4 prints one decimal, so half a unit of it plus the
            // sample's 98.46 g basis.
            assert!((model - want).abs() <= 0.06, "{}: {model:.3} vs {want}", ox.name());
        } else {
            assert!(model.abs() < 1e-6, "{} is immobile in the model: {model}", ox.name());
        }
    }
    // Mass: "sideromelane loses up to 35% of its initial mass during the
    // formation of type I palagonitized glass". Table 4's own rows give
    // -40.5 g oxides + 5-6 g water; holding Ti, Fe and Mn immobile removes the
    // +1.0 g of their printed gains, so the model sits 1.0 point lower.
    let dm = (glass_mass_g(&rind.gel) - glass_mass_g(&g0)) / PRAUSE_BASIS_G * 100.0;
    println!("mass change {dm:+.2} % of the initial (source: up to -35 %)");
    assert!((dm + 35.0).abs() <= 2.0, "{dm}");
    // Water: "about 5-6 g H2O is taken up during palagonitization of 100 g
    // sideromelane".
    let h = (rind.gel.el[at(El::H)] - g0.el[at(El::H)]) as f64;
    let water_g = h / 2.0 * (2.0 * aw::H + aw::O) / glass_mass_g(&g0) * 100.0;
    println!("water taken up {water_g:.2} g per 100 g of glass (source: 5-6)");
    assert!((5.0..=6.0).contains(&water_g));
}

#[test]
fn immobile_elements_stay_in_the_gel() {
    let mut layer = frag();
    // Some of the iron is ferric; it rides along through both steps.
    let mut g = layer.glass.unwrap();
    g.fe3 = g.el[at(El::Fe)] / 5;
    layer.glass = Some(g);
    let g0 = g;
    let mut rind = Rind::default();
    let mut sea = seawater(5.0e9);
    let s0 = sea;
    full_step1(&mut layer, &mut rind, &mut sea);
    for e in [El::Ti, El::Fe, El::Mn, El::P] {
        assert_eq!(rind.gel.el[at(e)], g0.el[at(e)], "{e:?} stays in the gel");
        assert_eq!(sea[at(e)], s0[at(e)], "{e:?} never reaches the sea");
    }
    assert_eq!(rind.gel.fe3, g0.fe3);
    let mut fluid = pore_fluid_121m(1.0e9);
    mature(&mut layer, &mut rind, &mut fluid, 1.0).unwrap();
    assert_eq!(rind.mature.fe3, g0.fe3);
    assert_eq!(layer.glass.unwrap().fe3, g0.fe3);
    layer.check().unwrap();
}

// ---- seawater direction ---------------------------------------------------

fn sign(x: i64) -> i32 {
    x.signum() as i32
}

#[test]
fn step_one_directions_match_table_4() {
    // Table 4 step 1 Delta C, this study (g per 100 g): SiO2 -22.6, Al2O3 -9.1,
    // MgO -3.1, CaO -3.2, Na2O -3.0, K2O -0.5: all lost. A loss from the glass
    // is the glass taking a negative amount from the sea.
    let source: [(El, i32); 6] =
        [(El::Si, -1), (El::Al, -1), (El::Mg, -1), (El::Ca, -1), (El::Na, -1), (El::K, -1)];
    let mut layer = frag();
    let mut rind = Rind::default();
    let mut sea = seawater(5.0e9);
    let s0 = sea;
    let ex = full_step1(&mut layer, &mut rind, &mut sea);
    println!("--- step 1: moles the glass took from the sea (negative: gave to it) ---");
    for &(e, s) in &source {
        println!("{:3} {:+14}   source sign {:+}", e.name(), ex.from_sea[at(e)], s);
        assert_eq!(sign(ex.from_sea[at(e)]), s, "{e:?}");
        // The sea's own stock of it rose by the loss.
        assert!(sea[at(e)] > s0[at(e)] || s0[at(e)] == 0 && sea[at(e)] > 0, "{e:?}");
    }
    // Mg and K, the pair of the brief, leave the glass.
    assert!(ex.from_sea[at(El::Mg)] < 0 && ex.from_sea[at(El::K)] < 0);
    // The gel takes up water.
    assert!(ex.from_sea[at(El::H)] > 0);
    // Nothing is short in step 1: the sea gives only water.
    assert_eq!(ex.short, [0; N_EL]);
}

#[test]
fn step_two_directions_match_table_4() {
    // Table 4 step 2 Delta C, this study (g per 100 g): SiO2 +13.4, Al2O3 +8.3,
    // FeO +7.3, MnO +0.2, MgO +8.8, K2O +0.3 gained; Na2O -0.2 lost; CaO 0.0
    // and TiO2 0.0 (printed +0.3 % and -0.5 %, no change at their precision).
    let mut layer = frag();
    let mut rind = Rind::default();
    let mut sea = seawater(5.0e9);
    full_step1(&mut layer, &mut rind, &mut sea);
    // The pore fluid the type III sample sat in (SE-02b, 120.8 m).
    let mut fluid = pore_fluid_121m(1.0e9);
    let before = whole_book(&layer, &fluid);
    let gel0 = rind.gel;
    let ex = mature(&mut layer, &mut rind, &mut fluid, 1.0).unwrap();
    assert_eq!(whole_book(&layer, &fluid).same(&before), Ok(()));
    assert_eq!(rind.gel, Glass::default(), "all the gel matured");
    println!("--- step 2: moles the glass took from the 121 m pore fluid (negative: gave to it) ---");
    let gains = [El::Si, El::Al, El::Fe, El::Mg, El::K];
    for e in gains {
        println!("{:3} {:+14}   short {}", e.name(), ex.from_sea[at(e)], ex.short[at(e)]);
        assert!(ex.from_sea[at(e)] > 0, "{e:?} is gained in step 2");
        assert_eq!(ex.short[at(e)], 0);
    }
    assert!(ex.from_sea[at(El::Na)] < 0, "Na is lost in step 2");
    assert!(ex.from_sea[at(El::Ti)] <= 0 && ex.from_sea[at(El::Ca)] >= 0);
    // Magnesium: +196.8 % of the gel's MgO.
    let mg = ex.from_sea[at(El::Mg)] as f64 / gel0.el[at(El::Mg)] as f64;
    println!("Mg gained {:.1} % of the gel's (Table 4: +196.8 %)", mg * 100.0);
    assert!((mg - 1.968).abs() < 1e-4);
    // Table 3 has no manganese, so the gel could not take its +66.5 %.
    println!("Mn short {} of {} wanted", ex.short[at(El::Mn)], (gel0.el[at(El::Mn)] as f64 * 0.665).round());
    assert!(ex.short[at(El::Mn)] > 0 && ex.from_sea[at(El::Mn)] == 0);
    // The type III glass: compare with Table 2's SE-02b PG III (n = 98).
    let m = glass_oxides(&rind.mature);
    println!("type III model SiO2 {:.1} Al2O3 {:.1} FeO {:.1} MgO {:.1} (Table 2 SE-02b PG III: 34.7, 12.8, 18.4, 7.9)",
        m.get(Ox::SiO2), m.get(Ox::Al2O3), m.get(Ox::FeO), m.get(Ox::MgO));
}

#[test]
fn a_scarce_sea_limits_the_gain_not_the_book() {
    // Step 2 with a sea that holds only a little Mg: the gel takes all of it
    // and no more, the rest is reported short, the book still closes.
    let mut layer = frag();
    let mut rind = Rind::default();
    let mut sea = seawater(5.0e9);
    full_step1(&mut layer, &mut rind, &mut sea);
    let mut fluid = pore_fluid_121m(1.0e9);
    fluid[at(El::Mg)] = 1000;
    let before = whole_book(&layer, &fluid);
    let ex = mature(&mut layer, &mut rind, &mut fluid, 0.5).unwrap();
    assert_eq!(whole_book(&layer, &fluid).same(&before), Ok(()));
    assert_eq!(fluid[at(El::Mg)], 0);
    assert_eq!(ex.from_sea[at(El::Mg)], 1000);
    assert!(ex.short[at(El::Mg)] > 0);
    // No oxygen came for the magnesium that did not: the gain is whole oxides.
    rind.mature.check().unwrap();
}

// ---- the time scale -------------------------------------------------------

/// Retreat speed of the sample's glass, um/yr.
fn front_um_yr(t_c: f64, ph: f64, a_al3: f64) -> f64 {
    front_m_per_s(&sdml(), K0 + t_c, &Fluid { ph, a_al3 }).unwrap() * YEAR_S * 1.0e6
}

fn al_mol_per_kg(ppm: f64) -> f64 {
    ppm / 1000.0 / aw::AL
}

#[test]
fn the_free_al3_is_gibbsite_saturation_from_the_llnl_log_k() {
    // The constants are weather.rs's LLNL_GIBBSITE (private there), the line
    // of phreeqc3_master_llnl.dat that prints log_k 7.756 at 25 C and
    // -delta_H -102.788 kJ/mol. The fit is within the file's own residual of
    // the printed log_k (weather.rs: "differs from log_k by up to about 0.1").
    let k25 = log_k_gibbsite(298.15);
    println!("gibbsite log K: 25 C {k25:.4} (printed 7.756)");
    assert!((k25 - 7.756).abs() < 0.1);
    // Van't Hoff against the printed enthalpy, 25 -> 100 C: printed only, the
    // analytic fit carries heat-capacity terms the single-enthalpy line lacks.
    let vh = 102788.0 / (crate::world::chem::rate::R_GAS * libm::log(10.0)) * (1.0 / 373.15 - 1.0 / 298.15);
    println!("  25 -> 100 C: fit {:+.3}, van't Hoff from -delta_H {vh:+.3}", log_k_gibbsite(373.15) - k25);
    // a_Al+++ = K a_H^3: exactly -3 per pH unit, and the value at pH 7.5, 25 C.
    let (a8, a7) = (log_a_al3_gibbsite(8.0, 298.15), log_a_al3_gibbsite(7.0, 298.15));
    assert!((a7 - a8 - 3.0).abs() < 1e-12);
    assert!((log_a_al3_gibbsite(7.5, 298.15) - (k25 - 22.5)).abs() < 1e-12);
    let f = Fluid::at_gibbsite_saturation(7.5, 298.15);
    println!("pH 7.5, 25 C: gibbsite-saturated free Al3+ {:.2e} (1e-4 was the old judgment)", f.a_al3);
    assert_eq!(f.ph, 7.5);
    assert!((libm::log10(f.a_al3) - (k25 - 22.5)).abs() < 1e-9);
    assert!(f.check().is_ok());
    // A fluid with no usable pH or temperature is refused like any other.
    assert!(Fluid::at_gibbsite_saturation(f64::NAN, 298.15).check().is_err());
    assert!(Fluid::at_gibbsite_saturation(7.5, 0.0).check().is_err());
    // Hotter water holds less Al3+ at saturation (gibbsite dissolves
    // exothermically) and so dissolves the glass faster at the same pH.
    assert!(Fluid::at_gibbsite_saturation(7.5, 373.15).a_al3 < f.a_al3);
}

#[test]
fn surtsey_rows_at_gibbsite_saturation_against_the_rate_band() {
    // The direct check. Each Table 3 row's own (T, pH) with the free Al3+ the
    // water holds at gibbsite saturation (no number from the Al column, whose
    // unit is doubtful), the model's rind speed against Prause 2020's
    // 1.05-42.5 um/yr. Printed row by row; the band is not a fit target and
    // nothing here is tuned to it.
    println!("--- Surtsey rows, free Al3+ at gibbsite saturation: model rind speed vs {}-{} um/yr ---", RATE_UM_YR.0, RATE_UM_YR.1);
    println!("depth  T C    pH  log a_Al3 | v um/yr   | vs band");
    let (mut below, mut inside, mut above) = (0, 0, 0);
    let mut sum = 0.0f64;
    for &(depth, t_c, ph, al) in &TABLE3 {
        let fluid = Fluid::at_gibbsite_saturation(ph, K0 + t_c);
        let v = front_m_per_s(&sdml(), K0 + t_c, &fluid).unwrap() * YEAR_S * 1.0e6;
        let where_ = if v < RATE_UM_YR.0 {
            below += 1;
            "below"
        } else if v > RATE_UM_YR.1 {
            above += 1;
            "ABOVE"
        } else {
            inside += 1;
            "in"
        };
        sum += libm::log(v);
        println!("{depth:5} {t_c:5.0} {ph:5.2} {:9.2} | {v:9.3e} | {where_}  ({:.1}x the band's top)", libm::log10(fluid.a_al3), v / RATE_UM_YR.1);
        assert!(v.is_finite() && v > 0.0);
        // rate.rs floors a_Al3 at 1e-20; a saturated Al3+ below it would be
        // silently clipped, and the row's speed would not be the model's.
        assert!(fluid.a_al3 > 1.0e-20, "depth {depth}: a_Al3 {:.2e} is under rate.rs's floor", fluid.a_al3);
        // Free Al3+ cannot exceed the row's total Al (even read as ppb).
        assert!(fluid.a_al3 < al_mol_per_kg(al) / 1000.0, "depth {depth}: free Al3+ above total Al");
    }
    let gm = libm::exp(sum / TABLE3.len() as f64);
    println!("rows: {inside} in band, {below} below, {above} above (of {}); geometric mean {gm:.3e} um/yr, band mid {:.2}", TABLE3.len(), libm::sqrt(RATE_UM_YR.0 * RATE_UM_YR.1));
}

#[test]
fn time_scale_against_surtsey() {
    // The model's speed is the Gislason & Oelkers rate times the glass's mass
    // per mole of Si over its density. The source's: Prause 2020, "1.05 - 42.5
    // um/yr for palagonitization of glass ... over a temperature interval of 47
    // - 140 C". The same rind thickness takes the model (v_source / v_model)
    // times the source's time, whatever the thickness is.
    //
    // The free Al3+ activity the law needs is not in any source. Table 3 prints
    // total Al per row, labelled ppm in the extract (0.5-27 mmol/kg, a lot for
    // a pH 7-7.6 fluid, so the unit is doubtful; the original may be ppb), and
    // total Al is only an upper bound for free Al3+. Both readings are run.
    // (The direct check, each row's own free Al3+ at gibbsite saturation, is
    // `surtsey_rows_at_gibbsite_saturation_against_the_rate_band`; Surtsey's own
    // in-situ borehole water, Kleine 2020 Table 1 with the pH brought to the
    // borehole's T and the free Al3+ from the measured Al, is
    // `surtsey_in_situ_borehole_water_against_the_rate_band`.) The bracket
    // asserts below are the ones the test always had; they are tested after
    // everything else here has run, so one failing row hides no other check.
    let mut outside: Vec<String> = Vec::new();
    println!("--- Surtsey: model rind speed vs Prause 2020's {}-{} um/yr over {}-{} C ---", RATE_UM_YR.0, RATE_UM_YR.1, T_RANGE_C.0, T_RANGE_C.1);
    println!("depth  T C    pH   Al   | v um/yr, Al as ppm | Al as ppb | a_Al3 that gives {} .. {} um/yr", RATE_UM_YR.1, RATE_UM_YR.0);
    let (mut sum_ppm, mut sum_ppb) = (0.0f64, 0.0f64);
    for &(depth, t_c, ph, al) in &TABLE3 {
        let a = al_mol_per_kg(al);
        let v_ppm = front_um_yr(t_c, ph, a);
        let v_ppb = front_um_yr(t_c, ph, a / 1000.0);
        sum_ppm += libm::log(v_ppm);
        sum_ppb += libm::log(v_ppb);
        // The speed goes as a_Al3^(-1/3) (rate.rs, Gislason & Oelkers 2003 as
        // Aradottir 2013 eq. 1), so the activity that gives a source rate is a
        // cube: v(a') = v(a) (a / a')^(1/3), a' = a (v(a) / v_source)^3.
        let a_fast = a * libm::pow(v_ppm / RATE_UM_YR.1, 3.0);
        let a_slow = a * libm::pow(v_ppm / RATE_UM_YR.0, 3.0);
        println!("{depth:5} {t_c:5.0} {ph:5.2} {al:5.0} | {v_ppm:12.3e}       | {v_ppb:9.3e} | {a_fast:.2e} .. {a_slow:.2e}");
        // The source's whole band is reachable with an Al3+ activity inside
        // the bracket the two readings of the row give (total Al as ppm is the
        // top of it, as ppb the bottom).
        if !(a_fast <= a && a_slow >= a / 1000.0) {
            outside.push(format!("depth {depth}: implied {a_fast:.2e}..{a_slow:.2e} vs {:.2e}..{a:.2e}", a / 1000.0));
        }
    }
    let n = TABLE3.len() as f64;
    let mid = libm::sqrt(RATE_UM_YR.0 * RATE_UM_YR.1);
    let (g_ppm, g_ppb) = (libm::exp(sum_ppm / n), libm::exp(sum_ppb / n));
    println!("geometric mean over the rows: Al as ppm {g_ppm:.3e} um/yr, as ppb {g_ppb:.3e}; the source's band mid {mid:.2} um/yr");
    println!(
        "factor (model rind speed / source mid-band): {:.3} with Al as ppm, {:.1} with Al as ppb; the model's time for the same rind is its inverse",
        g_ppm / mid,
        g_ppb / mid
    );
    // What the source's band supports: the two readings of its own Al column
    // straddle its rate band.
    let straddles = g_ppm < mid && mid < g_ppb;

    // A grain's conversion time at one row (100 C, pH 7.45), against the ages.
    let d = grain_m(&frag());
    for (label, a) in [("Al as ppm", al_mol_per_kg(680.0)), ("Al as ppb", al_mol_per_kg(680.0) / 1000.0)] {
        let v = front_um_yr(99.0, 7.45, a) * 1e-6; // m/yr
        let k = 6.0 * v / d; // per year
        println!(
            "{label}: a {:.1} mm hyaloclastite grain at 99 C, pH 7.45: 63 % converted in {:.3e} yr, 99 % in {:.3e} yr",
            d * 1e3,
            1.0 / k,
            libm::log(100.0) / k
        );
    }

    // Temperature alone, at one fluid: the Arrhenius ratio of 25.5 kJ/mol.
    let (lo, hi) = T_RANGE_C;
    let ratio = front_um_yr(hi, 7.4, 1e-4) / front_um_yr(lo, 7.4, 1e-4);
    println!("model speed ratio {hi} C / {lo} C = {ratio:.2}; the source's whole spread 42.5 / 1.05 = {:.1}", RATE_UM_YR.1 / RATE_UM_YR.0);
    let want = libm::exp(25.5e3 / crate::world::chem::rate::R_GAS * (1.0 / (K0 + lo) - 1.0 / (K0 + hi)));
    assert!(((ratio - want) / want).abs() < 1e-9);
    // The source says rates "rise with temperature" and spans 40x with
    // porosity, water-rock ratio and fluid chemistry mixed in; the model's own
    // temperature effect rises and fits inside that spread.
    assert!(ratio > 1.0 && ratio <= RATE_UM_YR.1 / RATE_UM_YR.0);

    // Ages: SE-01 drilled 1979, SE-02b 2017; the tephra erupted 1963-1967.
    for (core, year) in [("SE-01", 1979), ("SE-02b", 2017)] {
        let (young, old) = (year - 1967, year - 1963);
        println!(
            "{core}: {young}-{old} yr after the eruption; the source's rate range grows a rind of {:.0}-{:.0} um by then",
            RATE_UM_YR.0 * young as f64,
            RATE_UM_YR.1 * old as f64
        );
    }

    // The bracket: the source's whole band is reachable with a free Al3+ inside
    // the two readings of the row's total Al, and the two readings straddle the
    // band. These two asserts are the test's own, not loosened for the -1/3
    // order; the implied activities above are what they test.
    assert!(outside.is_empty(), "rows whose implied Al3+ misses the readings' bracket:\n{}", outside.join("\n"));
    assert!(straddles, "the two readings' geometric means do not straddle the band's middle");
}

// ---- the near-equilibrium factor (1 - Q/K), Aradottir et al. 2012a/2013 ----

/// Prause et al. 2022 Table 3, SE-02b pore fluids in full (palagonite.md B):
/// (depth m, T C, pH, Na, K, Mg, Fe, Al, SO4, SiO2, Ca), mg/kg, normalised to
/// seawater Cl (19,400). The fluid is a GRIND leachate of the ground core (20 ml
/// ultrapure water to 2 g rock, filtered, acidified) scaled to seawater Cl; the
/// paper itself says "high Ca and SiO2 concentration values are likely to be
/// affected by precipitation, dissolution and ion-exchange reactions during
/// sample processing and should thus be treated with caution". Whether the pH is
/// the in-situ or the laboratory one is not stated.
const TABLE3_FULL: [(u32, f64, f64, [f64; 8]); 13] = [
    (56, 81.0, 6.95, [5660.0, 942.0, 335.0, 695.0, 393.0, 3655.0, 3520.0, 15666.0]),
    (66, 108.0, 7.27, [6592.0, 1319.0, 180.0, 243.0, 122.0, 640.0, 2456.0, 10243.0]),
    (77, 108.0, 7.27, [19788.0, 4420.0, 1025.0, 1625.0, 503.0, 4433.0, 13711.0, 27317.0]),
    (93, 118.0, 7.24, [5414.0, 974.0, 125.0, 235.0, 150.0, 789.0, 2914.0, 11011.0]),
    (102, 118.0, 7.24, [8345.0, 1519.0, 289.0, 491.0, 230.0, 1663.0, 5454.0, 14159.0]),
    (121, 122.0, 7.6, [5138.0, 1356.0, 182.0, 230.0, 53.0, 1361.0, 1925.0, 11748.0]),
    (128, 122.0, 7.6, [11421.0, 2419.0, 466.0, 811.0, 326.0, 6375.0, 8438.0, 19066.0]),
    (139, 99.0, 7.45, [15483.0, 1961.0, 722.0, 1479.0, 680.0, 5063.0, 11632.0, 18985.0]),
    (148, 99.0, 7.45, [15557.0, 1161.0, 381.0, 29.0, 15.0, 2309.0, 2754.0, 14974.0]),
    (157, 82.0, 7.57, [8591.0, 2294.0, 324.0, 493.0, 64.0, 1839.0, 3025.0, 13893.0]),
    (166, 82.0, 7.57, [8317.0, 2353.0, 486.0, 1043.0, 429.0, 2042.0, 6577.0, 15087.0]),
    (175, 82.0, 7.23, [10871.0, 2516.0, 516.0, 1337.0, 130.0, 3205.0, 7030.0, 14318.0]),
    (181, 82.0, 7.23, [23630.0, 1581.0, 855.0, 1648.0, 742.0, 9535.0, 7851.0, 14609.0]),
];

/// The glass solutes of a Table 3 row, as activities: mg/kg to mol/kg, Davies
/// coefficients at the row's own ionic strength (weather.rs, which holds the
/// temperature at 100 C past 100 C), Fe read as Fe2+ (Table 3 does not say),
/// Al read as Al(OH)4- (the pH is 7 to 7.6) and in the unit the extract prints
/// (ppm, doubtful: `al_scale` divides it for the ppb reading), SiO2 neutral.
/// Returns the solutes and the ionic strength.
fn table3_solutes(t_c: f64, c: &[f64; 8], al_scale: f64) -> (GlassSolutes, f64) {
    let m = |ppm: f64, molar: f64| ppm / 1000.0 / molar;
    let (na, k, mg, fe) = (m(c[0], aw::NA), m(c[1], aw::K), m(c[2], aw::MG), m(c[3], aw::FE));
    let al = m(c[4], aw::AL) / al_scale;
    let (so4, si, ca) = (m(c[5], aw::S + 4.0 * aw::O), m(c[6], Ox::SiO2.molar_mass()), m(c[7], aw::CA));
    let cl = m(19400.0, aw::CL);
    let i = 0.5 * (na + k + 4.0 * (mg + fe + ca) + al + cl + 4.0 * so4);
    let a = dh_a(K0 + t_c);
    let act = |mol: f64, z: f64| mol * libm::exp10(log_gamma_davies(z, i, a));
    let s = GlassSolutes {
        a_sio2: si * libm::exp10(crate::world::chem::weather::log_gamma_neutral(i)),
        a_aloh4: act(al, 1.0),
        a_fe2: act(fe, 2.0),
        a_mg: act(mg, 2.0),
        a_ca: act(ca, 2.0),
        a_na: act(na, 1.0),
        a_k: act(k, 1.0),
    };
    (s, i)
}

#[test]
fn surtsey_rows_with_the_measured_fluid_against_the_rate_band() {
    // The check the gibbsite-saturation test could not make: each row's Q from
    // its OWN Table 3 fluid (Na, K, Mg, Fe, Al, SiO2, Ca, with pH and T), K from
    // Aradottir et al. 2012a Table 7, the rate the far-from-equilibrium law at
    // the row's pH and its gibbsite-saturated free Al3+ (as that test) times
    // (1 - Q/K), never below zero. Printed row by row; the band is not a fit
    // target, nothing is tuned to it, and the only asserts are invariants.
    // Q > K means the glass is supersaturated in the water: the front does not
    // advance (rate 0, which is "below" the band).
    println!("--- Surtsey rows, measured Table 3 fluid: model rind speed vs {}-{} um/yr ---", RATE_UM_YR.0, RATE_UM_YR.1);
    println!("depth  T C    pH     I | log Q  log K  log Q/K | v_far um/yr | v um/yr   | vs band | pH at Q = K | Q/K that puts v at band top .. bottom");
    let (mut below, mut inside, mut above, mut undersat) = (0, 0, 0, 0);
    let (mut undersat_hplus, mut undersat_al_ppb) = (0, 0);
    for &(depth, t_c, ph, ref c) in &TABLE3_FULL {
        let t_k = K0 + t_c;
        let (s, ionic) = table3_solutes(t_c, c, 1.0);
        let fluid = Fluid::at_gibbsite_saturation(ph, t_k);
        let lq = log_q_basalt_glass(ph, &s);
        let lk = log_k_basalt_glass(t_k).unwrap();
        let lqk = glass_log_q_over_k(t_k, &fluid, &s).unwrap();
        assert!(lq.is_finite() && (lqk - (lq - lk)).abs() < 1e-12, "depth {depth}");
        let v_far = front_m_per_s(&sdml(), t_k, &fluid).unwrap() * YEAR_S * 1.0e6;
        let v = front_m_per_s_at(&sdml(), t_k, &fluid, Some(lqk)).unwrap() * YEAR_S * 1.0e6;
        assert!(v >= 0.0 && v <= v_far * (1.0 + 1e-12), "depth {depth}: {v} vs far {v_far}");
        let where_ = if v < RATE_UM_YR.0 {
            below += 1;
            "below"
        } else if v > RATE_UM_YR.1 {
            above += 1;
            "ABOVE"
        } else {
            inside += 1;
            "in"
        };
        if lqk < 0.0 {
            undersat += 1;
        }
        // Two readings the source leaves open: the H+ coefficient as Table 3 prints it
        // (1.15, not the balanced 1.188) and the Al column as ppb.
        if lqk + (GLASS_NU_H_PRINTED - GLASS_NU_H) * ph < 0.0 {
            undersat_hplus += 1;
        }
        let (s_ppb, _) = table3_solutes(t_c, c, 1000.0);
        if glass_log_q_over_k(t_k, &fluid, &s_ppb).unwrap() < 0.0 {
            undersat_al_ppb += 1;
        }
        // The pH at which this fluid would be at the glass's saturation, and the
        // Q/K at which the model would sit at the band's top and bottom.
        let ph_eq = ph - lqk / GLASS_NU_H;
        let (qk_top, qk_bot) = (1.0 - RATE_UM_YR.1 / v_far, 1.0 - RATE_UM_YR.0 / v_far);
        println!(
            "{depth:5} {t_c:5.0} {ph:5.2} {ionic:5.2} | {lq:6.2} {lk:6.2} {lqk:7.2} | {v_far:11.3e} | {v:9.3e} | {where_:5} | {ph_eq:6.2}      | {qk_top:.4} .. {qk_bot:.4}"
        );
    }
    let n = TABLE3_FULL.len();
    println!("rows: {inside} in band, {below} below, {above} above (of {n}); rows with Q < K: {undersat}");
    println!("sensitivity, rows with Q < K: H+ as printed (1.15) {undersat_hplus}; Al column as ppb {undersat_al_ppb}");
    assert_eq!(inside + below + above, n);
}

#[test]
fn the_cold_ph_8_sea_is_far_below_the_glass_saturation_so_the_factor_changes_nothing() {
    // The island's case: 7 C, pH 8.1, the sea as the element vector of
    // `seawater` with `sea_glass_solutes`' opal-saturated Si, gibbsite-saturated
    // Al(OH)4- and Turekian's Fe floor.
    let (t_k, ph) = (280.0, 8.1);
    let sea = seawater(1.0e12);
    let s = sea_glass_solutes(&sea, ph, t_k).unwrap();
    let fluid = Fluid::at_gibbsite_saturation(ph, t_k);
    let lqk = glass_log_q_over_k(t_k, &fluid, &s).unwrap();
    let factor = 1.0 - libm::exp10(lqk);
    println!("island sea, 7 C pH 8.1: log Q {:.2}, log K {:.2}, log Q/K {lqk:.2}, factor {factor:.6}", log_q_basalt_glass(ph, &s), log_k_basalt_glass(t_k).unwrap());
    assert!(lqk < -3.0 && factor > 0.999);
    // The judgments: Si at opal saturation is about 10 times the open ocean's
    // 6 mg/kg SiO2 (1.0e-4 mol/kg) at 280 K; Fe is Turekian's floor (not zero).
    let open_ocean_si = 6.0 / 1000.0 / Ox::SiO2.molar_mass();
    let ratio = s.a_sio2 / open_ocean_si;
    println!("opal-saturated a(SiO2) {:.2e}, {ratio:.1}x the open ocean's", s.a_sio2);
    assert!(ratio > 9.0 && ratio < 12.0);
    assert!(s.a_fe2 > 0.0 && s.a_aloh4 > 0.0);
    // Activities are below the molalities (Davies, z = 1 and 2).
    let per = |e: El| sea[at(e)] as f64 / crate::world::chem::deposit::mass_kg(&sea);
    assert!(s.a_na < per(El::Na) && s.a_mg < per(El::Mg) && s.a_ca < per(El::Ca) && s.a_k < per(El::K));
    // So the exchange is the same with and without the factor.
    let run = |sol: Option<&GlassSolutes>| {
        let (mut layer, mut rind, mut sea) = (frag(), Rind::default(), seawater(5.0e9));
        let before = whole_book(&layer, &sea);
        let ex = palagonitize_in(&mut layer, &mut rind, &mut sea, t_k, 10.0, &fluid, sol).unwrap();
        assert_eq!(whole_book(&layer, &sea).same(&before), Ok(()));
        ex.fraction
    };
    let (far, near) = (run(None), run(Some(&s)));
    println!("fraction converted in 10 yr: far-from-equilibrium {far:.6e}, with (1 - Q/K) {near:.6e}");
    assert!(far > 0.0 && far < 1.0, "the comparison needs a partial conversion");
    assert!(((near - far) / far).abs() < 1e-3);
    // No chlorine, no sea; a temperature off the table is refused, not guessed.
    assert!(sea_glass_solutes(&[0i64; N_EL], ph, t_k).is_none());
    let (mut l, mut r, mut sv) = (frag(), Rind::default(), seawater(5.0e9));
    assert!(matches!(palagonitize_in(&mut l, &mut r, &mut sv, 600.0, 1.0, &fluid, Some(&s)), Err(QuenchError::Input(_))));
    // And None is exactly `palagonitize`.
    let (mut l2, mut r2, mut s2) = (frag(), Rind::default(), seawater(5.0e9));
    let (mut l3, mut r3, mut s3) = (frag(), Rind::default(), seawater(5.0e9));
    let a = palagonitize(&mut l2, &mut r2, &mut s2, t_k, 10.0, &fluid).unwrap();
    let b = palagonitize_in(&mut l3, &mut r3, &mut s3, t_k, 10.0, &fluid, None).unwrap();
    assert_eq!(a, b);
}

#[test]
fn a_supersaturated_water_does_not_advance_the_front_and_a_saturated_one_slows_it() {
    let (t_k, ph) = (373.15, 7.4);
    let fluid = Fluid::at_gibbsite_saturation(ph, t_k);
    let far = dissolution_rate_at(t_k, &fluid, None);
    assert_eq!(far, dissolution_rate(t_k, &fluid));
    assert_eq!(dissolution_rate_at(t_k, &fluid, Some(f64::NEG_INFINITY)), far);
    let half = dissolution_rate_at(t_k, &fluid, Some(libm::log10(0.5)));
    assert!(((half - 0.5 * far) / far).abs() < 1e-12);
    assert_eq!(dissolution_rate_at(t_k, &fluid, Some(2.0)), 0.0);
    assert_eq!(front_m_per_s_at(&sdml(), t_k, &fluid, Some(2.0)), Some(0.0));
    // A supersaturated water converts nothing and the book is untouched.
    let (mut layer, mut rind, mut sea) = (frag(), Rind::default(), seawater(5.0e9));
    let s = GlassSolutes { a_sio2: 1.0, a_aloh4: 1.0, a_fe2: 1.0, a_mg: 1.0, a_ca: 1.0, a_na: 1.0, a_k: 1.0 };
    let ex = palagonitize_in(&mut layer, &mut rind, &mut sea, t_k, 1.0e3, &fluid, Some(&s)).unwrap();
    assert!(glass_log_q_over_k(t_k, &fluid, &s).unwrap() > 0.0);
    assert_eq!(ex.fraction, 0.0);
    assert_eq!(rind, Rind::default());
}

// ---- Surtsey's own borehole water, Kleine et al. 2020 Table 1 ------------------

/// (sample, depth m, borehole T C, lab pH, T the pH was measured at C, [SiO2, B,
/// Na, K, Ca, Mg, Fe, Al, F, Cl, DIC, SO4] mmol/kg). Kleine B.I. et al. 2020,
/// Chem. Geol. 550, 119702, Table 1 (pre-print pp. 36-37), transcribed in
/// source notes: surtsey-fluids.md: bailer samples closed at depth, cations
/// 0.2 um filtered and acidified, pH measured in the lab at 21 to 23 C,
/// precision 0.1, major elements 5 %. No source gives the in-situ pH.
type KleineRow = (&'static str, u32, f64, f64, f64, [f64; 12]);

/// SE-3, the firmly capped hole, 20 July 2018: Kleine's preferred water for
/// water-rock interaction.
const KLEINE_SE3: [KleineRow; 15] = [
    ("18-SURT-3-1", 59, 44.0, 7.05, 21.0, [0.085, 0.345, 466.0, 10.3, 9.3, 38.0, 0.207, 0.005, 0.073, 557.0, 0.919, 16.0]),
    ("18-SURT-3-2", 76, 96.0, 6.58, 21.0, [0.081, 0.348, 471.0, 10.4, 9.2, 38.2, 0.094, 0.003, 0.070, 546.0, 0.989, 16.0]),
    ("18-SURT-3-3", 92, 116.0, 6.48, 21.0, [0.112, 0.347, 469.0, 10.5, 11.1, 37.2, 0.088, 0.009, 0.068, 546.0, 0.858, 15.3]),
    ("18-SURT-3-4", 108, 130.0, 6.22, 21.0, [0.133, 0.355, 482.0, 10.6, 9.5, 39.1, 0.069, 0.016, 0.069, 557.0, 0.686, 16.1]),
    ("18-SURT-3-5", 125, 138.0, 6.44, 21.0, [0.094, 0.352, 471.0, 10.3, 9.2, 38.5, 0.055, 0.002, 0.069, 545.0, 0.925, 15.9]),
    ("18-SURT-3-6", 141, 134.0, 6.55, 21.0, [0.097, 0.351, 462.0, 10.2, 9.8, 36.3, 0.072, 0.002, 0.061, 545.0, 0.833, 14.8]),
    ("18-SURT-3-7", 158, 120.0, 6.90, 21.0, [0.095, 0.348, 473.0, 10.4, 11.9, 36.5, 0.033, 0.005, 0.058, 553.0, 1.03, 16.6]),
    ("18-SURT-3-8", 174, 102.0, 6.49, 21.0, [0.142, 0.354, 477.0, 10.5, 9.5, 38.3, 0.034, 0.004, 0.070, 549.0, 0.857, 16.3]),
    ("18-SURT-3-9", 190, 81.0, 6.60, 21.0, [0.174, 0.358, 477.0, 10.5, 9.6, 38.6, 0.071, 0.004, 0.070, 556.0, 0.711, 16.4]),
    ("18-SURT-3-10", 207, 67.0, 7.22, 21.0, [0.088, 0.284, 474.0, 10.3, 13.1, 39.9, 0.028, 0.025, 0.061, 556.0, 0.800, 20.4]),
    ("18-SURT-3-11", 223, 61.0, 6.49, 21.0, [0.227, 0.348, 476.0, 10.5, 10.2, 38.7, 0.049, 0.045, 0.071, 552.0, 0.990, 17.2]),
    ("18-SURT-3-12", 240, 60.0, 7.34, 21.0, [0.095, 0.270, 468.0, 10.2, 11.7, 39.3, 0.030, 0.026, 0.055, 540.0, 0.489, 18.7]),
    ("18-SURT-3-13", 256, 58.0, 8.01, 21.0, [0.177, 0.299, 468.0, 10.3, 11.3, 39.2, 0.041, 0.045, 0.059, 544.0, 0.635, 18.0]),
    ("18-SURT-3-14", 272, 57.0, 7.11, 21.0, [0.112, 0.295, 489.0, 10.7, 12.8, 39.9, 0.023, 0.023, 0.046, 567.0, 0.637, 21.3]),
    ("18-SURT-3-15", 289, 57.0, 7.37, 21.0, [0.148, 0.312, 487.0, 10.7, 11.5, 38.2, 0.016, 0.025, 0.058, 558.0, 0.952, 19.0]),
];

/// SE-1, the 1979 hole with a loose lid for 40 years: Kleine judges its
/// isotopes and chemistry "not representative of water-rock interaction"
/// (evaporation, pH and Cl falling together, Fe up to 0.42 mmol/kg). Printed
/// apart from SE-3.
const KLEINE_SE1: [KleineRow; 14] = [
    ("16-SURT-1-1", 70, 110.0, 5.07, 23.0, [0.276, 0.347, 469.0, 11.0, 12.6, 17.7, 0.418, 0.004, 0.037, 527.0, 0.950, 10.9]),
    ("16-SURT-1-2", 90, 122.0, 6.83, 22.0, [0.315, 0.336, 473.0, 11.2, 13.8, 18.0, 0.021, 0.003, 0.040, 530.0, 1.56, 11.3]),
    ("16-SURT-1-3", 100, 125.0, 5.09, 22.0, [0.361, 0.345, 469.0, 11.3, 12.9, 17.4, 0.278, 0.019, 0.039, 522.0, 0.911, 10.8]),
    ("16-SURT-1-4", 110, 122.0, 5.67, 22.0, [0.374, 0.381, 476.0, 10.9, 14.6, 24.9, 0.246, 0.074, 0.034, 557.0, 0.778, 11.4]),
    ("16-SURT-1-5", 120, 115.0, 5.81, 22.0, [0.316, 0.383, 480.0, 11.1, 15.3, 25.8, 0.197, 0.063, 0.030, 560.0, 0.436, 11.5]),
    ("16-SURT-1-6", 162, 58.0, 6.54, 23.0, [0.186, 0.364, 480.0, 11.1, 15.3, 23.3, 0.282, 0.003, 0.031, 554.0, 0.831, 12.0]),
    ("16-SURT-1-7", 160, 60.0, 6.92, 22.0, [0.351, 0.335, 470.0, 11.2, 13.9, 18.1, 0.024, 0.010, 0.039, 531.0, 2.10, 11.5]),
    ("16-SURT-1-8", 166, 54.0, 5.36, 23.0, [0.218, 0.350, 483.0, 11.1, 16.0, 22.4, 0.332, 0.007, 0.031, 551.0, 0.640, 13.0]),
    ("17-SURT-1-1", 60, 90.0, 6.11, 21.0, [0.244, 0.332, 480.0, 11.4, 15.6, 18.6, 0.174, 0.014, 0.040, 541.0, 1.10, 11.2]),
    ("17-SURT-1-2", 80, 115.0, 5.98, 21.0, [0.159, 0.343, 481.0, 11.3, 15.2, 19.0, 0.277, 0.013, 0.036, 544.0, 0.834, 11.0]),
    ("17-SURT-1-3", 90, 122.0, 6.18, 21.0, [0.192, 0.365, 487.0, 11.4, 16.1, 23.3, 0.217, 0.028, 0.038, 567.0, 0.636, 11.9]),
    ("17-SURT-1-4", 100, 125.0, 6.11, 21.0, [0.132, 0.368, 493.0, 11.5, 17.9, 25.2, 0.102, 0.011, 0.032, 581.0, 0.975, 13.2]),
    ("17-SURT-1-5", 110, 122.0, 6.27, 21.0, [0.096, 0.329, 512.0, 11.6, 24.4, 27.8, 0.051, 0.014, 0.030, 611.0, 0.772, 17.3]),
    ("17-SURT-1-6", 120, 113.0, 7.06, 21.0, [0.112, 0.321, 514.0, 11.6, 24.7, 26.9, 0.046, 0.012, 0.028, 607.0, 0.818, 19.4]),
];

fn bore_water(row: &KleineRow) -> BoreWater {
    let (_, _, t_c, ph, t_lab_c, c) = *row;
    let m = |i: usize| c[i] / 1000.0;
    BoreWater {
        t_k: K0 + t_c,
        ph_lab: ph,
        t_lab_k: K0 + t_lab_c,
        si: m(0),
        b: m(1),
        na: m(2),
        k: m(3),
        ca: m(4),
        mg: m(5),
        fe: m(6),
        al: m(7),
        cl: m(9),
        so4: m(11),
        dic: m(10),
    }
}

/// In / below / above Prause's band, and the factor to its nearest edge.
fn band_class(v: f64) -> (&'static str, f64) {
    if v < RATE_UM_YR.0 {
        ("below", if v > 0.0 { RATE_UM_YR.0 / v } else { f64::INFINITY })
    } else if v > RATE_UM_YR.1 {
        ("ABOVE", v / RATE_UM_YR.1)
    } else {
        ("in", 1.0)
    }
}

/// One borehole sample run through the model.
struct Borehole {
    ph_lab: f64,
    ph: f64,
    /// log10 of the free Al3+ from the measured Al, and of gibbsite's
    /// saturation value at the same pH and T (so the difference is log Omega).
    log_a_al3: f64,
    log_a_al3_gib: f64,
    log_a_sio2: f64,
    log_qk: f64,
    v_far: f64,
    v: f64,
    /// The same with the lab pH left uncorrected.
    v_lab: f64,
}

fn run_borehole(row: &KleineRow) -> Borehole {
    let w = bore_water(row);
    let ph = w.in_situ_ph().expect("an in-situ pH");
    let rate = |ph: f64| {
        let (fluid, s) = w.glass_fluid(ph).expect("a fluid");
        let lqk = glass_log_q_over_k(w.t_k, &fluid, &s.solutes).expect("T in range");
        let v_far = front_m_per_s(&sdml(), w.t_k, &fluid).unwrap() * YEAR_S * 1.0e6;
        let v = front_m_per_s_at(&sdml(), w.t_k, &fluid, Some(lqk)).unwrap() * YEAR_S * 1.0e6;
        (fluid, s, lqk, v_far, v)
    };
    let (fluid, s, log_qk, v_far, v) = rate(ph);
    let (_, _, _, _, v_lab) = rate(w.ph_lab);
    Borehole {
        ph_lab: w.ph_lab,
        ph,
        log_a_al3: libm::log10(fluid.a_al3),
        log_a_al3_gib: log_a_al3_gibbsite(ph, w.t_k),
        log_a_sio2: libm::log10(s.solutes.a_sio2),
        log_qk,
        v_far,
        v,
        v_lab,
    }
}

/// The in-situ pH a second way, for the report: sea.rs's seawater carbonate
/// system (Dickson et al. 2007 / Lueker et al. 2000 constants on the total
/// scale, borate and fluoride and sulfate from the salinity), read from the
/// DIC and the total alkalinity the lab pH implies at the lab temperature.
/// Its constants are fitted to 0-35 C (K1, K2) and 0-45 C (KB): at the
/// borehole's 44-138 C they are an extrapolation, so this is a cross-check,
/// not the model's value.
fn sea_rs_in_situ_ph(row: &KleineRow) -> Option<f64> {
    let w = bore_water(row);
    let s = 35.0 * w.cl / sea::composition(35.0)[sea::Sol::Cl as usize];
    let (mut lo, mut hi) = (0.0f64, 0.02f64);
    for _ in 0..80 {
        let ta = 0.5 * (lo + hi);
        match sea::speciate(w.dic, ta, w.t_lab_k, s) {
            Some(c) if c.ph < w.ph_lab => lo = ta,
            _ => hi = ta,
        }
    }
    Some(sea::speciate(w.dic, 0.5 * (lo + hi), w.t_k, s)?.ph)
}

fn print_borehole(label: &str, rows: &[KleineRow]) -> (usize, usize, usize) {
    println!("--- {label}: measured water at the borehole T vs Prause 2020's {}-{} um/yr ({}-{} C) ---", RATE_UM_YR.0, RATE_UM_YR.1, T_RANGE_C.0, T_RANGE_C.1);
    println!("sample          T C | pH lab -> in-situ (sea.rs) | log a_Al3  gib sat  | log a_Si  log Q/K | v_far um/yr | v um/yr   | vs band | v at lab pH");
    let (mut below, mut inside, mut above) = (0, 0, 0);
    let mut sum = 0.0f64;
    for row in rows {
        let b = run_borehole(row);
        let (where_, factor) = band_class(b.v);
        match where_ {
            "below" => below += 1,
            "in" => inside += 1,
            _ => above += 1,
        }
        sum += libm::log(b.v.max(1e-300));
        let sea_ph = sea_rs_in_situ_ph(row).unwrap_or(f64::NAN);
        println!(
            "{:13} {:5.0} | {:5.2} -> {:5.2} ({:5.2})       | {:8.2} {:8.2}   | {:6.2} {:8.2} | {:11.3e} | {:9.3e} | {where_:5} {factor:5.1}x | {:9.3e}",
            row.0, row.2, b.ph_lab, b.ph, sea_ph, b.log_a_al3, b.log_a_al3_gib, b.log_a_sio2, b.log_qk, b.v_far, b.v, b.v_lab
        );
    }
    let gm = libm::exp(sum / rows.len() as f64);
    println!("{label}: {inside} in band, {below} below, {above} above (of {}); geometric mean {gm:.3e} um/yr, band mid {:.2}", rows.len(), libm::sqrt(RATE_UM_YR.0 * RATE_UM_YR.1));
    (inside, below, above)
}

#[test]
fn the_borehole_water_constants_hold_their_llnl_25_c_values() {
    // The numbers copied here from the LLNL file print these log K at 25 C;
    // each analytic fit is within the file's own residual (about 0.1).
    let t = 298.15;
    for (name, got, printed) in [
        ("B(OH)3 = BO2- + H+", log_k_boric(t), -9.2449),
        ("H4SiO4 = H3SiO4- + H+", log_k_silicic(t), -9.9525),
        ("Al+3 -> AlOH++", log_k_al_hydrolysis(1, t), -4.9571),
        ("Al+3 -> Al(OH)2+", log_k_al_hydrolysis(2, t), -10.5945),
        ("Al+3 -> HAlO2", log_k_al_hydrolysis(3, t), -16.4329),
        ("Al+3 -> AlO2-", log_k_al_hydrolysis(4, t), -22.8833),
    ] {
        println!("{name}: 25 C fit {got:.4}, printed {printed}");
        assert!((got - printed).abs() < 0.1, "{name}");
    }
    // The aluminate is the one `sea_glass_solutes` already uses.
    assert!((log_k_al_hydrolysis(4, 280.0) - log_k_aluminate(280.0)).abs() < 1e-12);
}

#[test]
fn the_in_situ_ph_keeps_the_lab_alkalinity_and_the_al_split_keeps_the_total() {
    for row in KLEINE_SE3.iter().chain(KLEINE_SE1.iter()) {
        let w = bore_water(row);
        let lab = w.speciate(w.ph_lab, w.t_lab_k).unwrap();
        let ph = w.in_situ_ph().unwrap();
        let hot = w.speciate(ph, w.t_k).unwrap();
        // The invariant: alkalinity at the borehole's T and in-situ pH is the lab's.
        assert!((hot.alk - lab.alk).abs() < 1e-12, "{}: {:.3e} vs {:.3e}", row.0, hot.alk, lab.alk);
        // The Al hydroxides and Al3+ sum to the measured total Al.
        let sum: f64 = hot.m_al.iter().sum();
        assert!(((sum - w.al) / w.al).abs() < 1e-12, "{}: Al split {sum:.3e} vs {:.3e}", row.0, w.al);
        // Al(OH)4- feeds Q from the same split.
        assert!(hot.solutes.a_aloh4 > 0.0 && hot.a_al3 > 0.0);
        // rate.rs floors a_Al3 at 1e-20: a smaller one would be silently clipped.
        assert!(hot.a_al3 > 1.0e-20, "{}: a_Al3 {:.2e} is under rate.rs's floor", row.0, hot.a_al3);
    }
}

#[test]
fn surtsey_in_situ_borehole_water_against_the_rate_band() {
    // The check the Table 3 leachates could not make (they are ground-core
    // leachates, not pore water). Each sample's own T and measured totals, the
    // pH brought to the borehole's T through the water's own weak acids, the
    // free Al3+ from the measured Al by hydroxide speciation, Q from the measured
    // solutes, the rate the far-from-equilibrium law times (1 - Q/K), the rind
    // speed in um/yr as `front_um_yr` computes it. Printed sample by sample;
    // nothing is tuned to the band, and the only asserts are invariants.
    let (in3, below3, above3) = print_borehole("SE-3 (Kleine's preferred hole)", &KLEINE_SE3);
    let (in1, below1, above1) = print_borehole("SE-1 (judged unrepresentative)", &KLEINE_SE1);
    println!("(SE-3-1 is 44 C, 3 C under the band's 47-140 C range)");
    assert_eq!(in3 + below3 + above3, KLEINE_SE3.len());
    assert_eq!(in1 + below1 + above1, KLEINE_SE1.len());
}

// ---- the rind limit (Moore 1966): the slower of two speeds -------------------

#[test]
fn the_rind_limit_is_the_slower_of_the_surface_and_the_diffusion_speed() {
    let (v, c) = (10.0, 1000.0); // um/yr; um^2/ky = 1 um^2/yr
    let c_yr = c / 1000.0;
    let s_star = c_yr / (2.0 * v);
    let t_star = s_star / v;
    // Short times: the surface is the slower, the rind is v t.
    assert!((rind_grown_um(v, c, 0.0, 0.5 * t_star) - 0.5 * v * t_star).abs() < 1e-15);
    // Long times: S^2 = C (t - t*/2), Moore's parabola shifted by the linear start.
    for t in [1.0, 12.0, 50.0, 1.0e4] {
        let s = rind_grown_um(v, c, 0.0, t);
        assert!(((s * s - c_yr * (t - 0.5 * t_star)) / (c_yr * t)).abs() < 1e-12, "t {t}");
        // Never above either limit: v t (surface) and sqrt(C t) (Moore's S).
        assert!(s <= v * t * (1.0 + 1e-12) && s <= libm::sqrt(c_yr * t) * (1.0 + 1e-12));
    }
    // The two limits meet at S*: the surface speed there is the diffusion speed.
    assert!((c_yr / (2.0 * s_star) - v).abs() < 1e-12);
    // A rind already past S* grows as sqrt(s0^2 + C t); a huge C or a tiny v is
    // the surface law alone.
    let s0 = 3.0 * s_star;
    assert!((rind_grown_um(v, c, s0, 7.0) - libm::sqrt(s0 * s0 + c_yr * 7.0)).abs() < 1e-12);
    assert!((rind_grown_um(v, 1.0e15, 0.0, 50.0) - v * 50.0).abs() < 1e-9);
    assert!((rind_grown_um(1.0e-9, c, 0.0, 50.0) - 1.0e-9 * 50.0).abs() < 1e-15);
    // Growth composes: 20 yr then 30 yr is 50 yr.
    let a = rind_grown_um(v, c, 0.0, 20.0);
    assert!((rind_grown_um(v, c, a, 30.0) - rind_grown_um(v, c, 0.0, 50.0)).abs() < 1e-9);
    // The mean speed is at most the surface speed and at most sqrt(C / t).
    for c in [MOORE_C_UM2_PER_KY.0, MOORE_C_UM2_PER_KY.1] {
        for years in [12.0, 50.0] {
            let m = rind_limited_speed_um_yr(1.0e4, &RindLimit { c_um2_per_ky: c, s0_um: 0.0 }, years);
            assert!(m <= 1.0e4 && m <= libm::sqrt(c / 1000.0 / years) * (1.0 + 1e-12));
        }
    }
    // Refused input leaves the rind where it was.
    assert_eq!(rind_grown_um(0.0, c, 2.0, 50.0), 2.0);
    assert_eq!(rind_grown_um(v, c, 2.0, -1.0), 2.0);
    assert_eq!(rind_grown_um(v, f64::NAN, 2.0, 50.0), 2.0);
}

#[test]
fn palagonitize_rind_without_a_limit_is_palagonitize_pores_and_with_one_converts_less() {
    let t = 373.15;
    // A hot acid-ish water with little Al: the surface speed is hundreds of
    // um/yr, so the rind (not the surface) is what limits it over 50 yr.
    let fluid = Fluid { ph: 6.5, a_al3: 1.0e-14 };
    let run = |limit: Option<&RindLimit>| {
        let (mut l, mut r, mut s) = (frag(), Rind::default(), seawater(1.0e6));
        let before = whole_book(&l, &s);
        let ex = palagonitize_rind(&mut l, &mut r, &mut s, t, 50.0, &fluid, None, None, limit).unwrap();
        assert_eq!(whole_book(&l, &s).same(&before), Ok(()), "the book stays exact");
        (ex.fraction, l, r, s)
    };
    let (f_none, l0, r0, s0) = run(None);
    let (mut l, mut r, mut s) = (frag(), Rind::default(), seawater(1.0e6));
    palagonitize_pores(&mut l, &mut r, &mut s, t, 50.0, &fluid, None, None).unwrap();
    assert_eq!((l, r, s), (l0, r0, s0), "no limit is palagonitize_pores exactly");
    // A limit with a huge C is the surface law; Moore's C slows it.
    let huge = RindLimit { c_um2_per_ky: 1.0e15, s0_um: 0.0 };
    assert!((run(Some(&huge)).0 - f_none).abs() < 1e-12);
    let moore = RindLimit { c_um2_per_ky: MOORE_C_UM2_PER_KY.1, s0_um: 0.0 };
    let (f_moore, ..) = run(Some(&moore));
    println!("100 C, 50 yr, a 4 mm grain: fraction converted {f_none:.3e} without the rind limit, {f_moore:.3e} with Moore's top C");
    assert!(f_none > 0.5 && f_moore < 0.05, "the surface law converts the grain, the rind limit leaves it nearly whole");
    assert!(f_moore < f_none);
    // A bad limit is refused and changes nothing.
    let (mut l, mut r, mut s) = (frag(), Rind::default(), seawater(1.0e6));
    for bad in [RindLimit { c_um2_per_ky: 0.0, s0_um: 0.0 }, RindLimit { c_um2_per_ky: 1.0, s0_um: -1.0 }, RindLimit { c_um2_per_ky: f64::NAN, s0_um: 0.0 }] {
        assert!(matches!(palagonitize_rind(&mut l, &mut r, &mut s, t, 1.0, &FLUID, None, None, Some(&bad)), Err(QuenchError::Input(_))));
    }
    assert_eq!(l, frag());
}

#[test]
fn surtsey_rind_limit_against_the_rate_band() {
    // Moore 1966's diffusion-limited rind on the SE-3 borehole rows. Each row's
    // surface speed is the one `surtsey_in_situ_borehole_water_against_the_rate_
    // band` prints (in-situ pH, free Al3+, (1 - Q/K)), held at the row's T for
    // the core's whole age (a flagged simplification: the hole has cooled from
    // about 150 C, Prause's own caveat). The rind grows at the slower of that
    // speed and C / (2 S); its time-averaged speed S / t is compared with
    // Prause 2020's 1.05-42.5 um/yr, rind limit on (Moore's C at both ends of
    // its 480-2000 um^2/ky range) and off. Ages: SE-02b is 2017, 50 yr after
    // the 1967 end of the eruption; SE-01 is 1979, 12 yr (Prause 2020's own
    // definition of the rates). Nothing is tuned and the band is not moved.
    let (c_lo, c_hi) = MOORE_C_UM2_PER_KY;
    println!("--- SE-3 rows: time-averaged rind speed, rind limit off vs on (Moore C {c_lo}-{c_hi} um^2/ky) vs {}-{} um/yr ---", RATE_UM_YR.0, RATE_UM_YR.1);
    println!("G&O 2003 is calibrated at 6-50 C: rows above 50 C are outside the law's data (marked OUT)");
    println!("sample          T C cal | off um/yr  class     | 50 yr: C lo um/yr class | C hi um/yr class | 12 yr: C lo  class | C hi  class");
    let class = |v: f64| band_class(v).0;
    // [off, 50 yr lo, 50 yr hi, 12 yr lo, 12 yr hi] x [in, below, above]
    let mut tally = [[0usize; 3]; 5];
    let mut outside = 0;
    let mut hot = [[0usize; 3]; 5];
    let mut n_hot = 0;
    for row in KLEINE_SE3.iter() {
        let b = run_borehole(row);
        let t_c = row.2;
        let calibrated = (6.0..=50.0).contains(&t_c);
        if !calibrated {
            outside += 1;
        }
        let speeds = [
            b.v,
            rind_limited_speed_um_yr(b.v, &RindLimit { c_um2_per_ky: c_lo, s0_um: 0.0 }, 50.0),
            rind_limited_speed_um_yr(b.v, &RindLimit { c_um2_per_ky: c_hi, s0_um: 0.0 }, 50.0),
            rind_limited_speed_um_yr(b.v, &RindLimit { c_um2_per_ky: c_lo, s0_um: 0.0 }, 12.0),
            rind_limited_speed_um_yr(b.v, &RindLimit { c_um2_per_ky: c_hi, s0_um: 0.0 }, 12.0),
        ];
        let idx = |v: f64| match class(v) {
            "in" => 0,
            "below" => 1,
            _ => 2,
        };
        if !calibrated {
            n_hot += 1;
        }
        for (k, &v) in speeds.iter().enumerate() {
            tally[k][idx(v)] += 1;
            if !calibrated {
                hot[k][idx(v)] += 1;
            }
        }
        println!(
            "{:13} {:5.0} {:4} | {:9.3e} {:6} | {:9.3e} {:6} | {:9.3e} {:6} | {:9.3e} {:6} | {:9.3e} {:6}",
            row.0,
            t_c,
            if calibrated { "ok" } else { "OUT" },
            speeds[0],
            class(speeds[0]),
            speeds[1],
            class(speeds[1]),
            speeds[2],
            class(speeds[2]),
            speeds[3],
            class(speeds[3]),
            speeds[4],
            class(speeds[4])
        );
        // The limit only ever slows the front, and the rind cannot outrun sqrt(C t).
        assert!(speeds[1] <= b.v && speeds[2] <= b.v && speeds[3] <= b.v && speeds[4] <= b.v);
        assert!(speeds[1] <= libm::sqrt(c_lo / 1000.0 / 50.0) * (1.0 + 1e-12) && speeds[2] <= libm::sqrt(c_hi / 1000.0 / 50.0) * (1.0 + 1e-12));
        assert!(speeds[3] <= libm::sqrt(c_lo / 1000.0 / 12.0) * (1.0 + 1e-12) && speeds[4] <= libm::sqrt(c_hi / 1000.0 / 12.0) * (1.0 + 1e-12));
    }
    let names = ["off", "C lo, 50 yr", "C hi, 50 yr", "C lo, 12 yr", "C hi, 12 yr"];
    for k in 0..5 {
        println!("{:12}: {} in, {} below, {} above (of {}); rows outside 6-50 C: {} in, {} below, {} above (of {n_hot})", names[k], tally[k][0], tally[k][1], tally[k][2], KLEINE_SE3.len(), hot[k][0], hot[k][1], hot[k][2]);
    }
    println!("{outside} of {} rows lie outside Gislason & Oelkers' 6-50 C calibration", KLEINE_SE3.len());
    // What the band would take: the rind a row must have grown, and the C that
    // gives it (S = sqrt(C t), short linear start ignored), against Moore's top.
    for years in [12.0, 50.0] {
        let c_floor = RATE_UM_YR.0 * RATE_UM_YR.0 * years; // um^2/yr: (1.05 t)^2 / t
        println!("{years} yr: the band's floor needs C = {:.3e} um^2/ky, {:.1}x Moore's top, {:.0}x its bottom", c_floor * 1000.0, c_floor * 1000.0 / c_hi, c_floor * 1000.0 / c_lo);
        // The finding the limit's default rests on: Moore's whole C range puts
        // the rind's mean speed under the band's floor, whatever the surface
        // speed is, so no row can be in band with the limit on.
        assert!(libm::sqrt(c_hi / 1000.0 / years) < RATE_UM_YR.0, "Moore's top C reaches the band at {years} yr: the rind limit would have to be reconsidered");
    }
    for k in 1..5 {
        assert_eq!(tally[k][0], 0, "{}: a row in band with the rind limit on", names[k]);
    }
    assert_eq!(tally[0].iter().sum::<usize>(), KLEINE_SE3.len());
}

// ---- pore precipitation -----------------------------------------------------

/// The element moles the whole step 1 of `sdml()` releases to the sea (what the
/// pore reactor is given), and the sea they were released into.
fn released() -> ([i64; N_EL], [i64; N_EL]) {
    let (mut layer, mut rind) = (frag(), Rind::default());
    let mut sea = seawater(1.0e6);
    let ex = full_step1(&mut layer, &mut rind, &mut sea);
    let mut leach = [0i64; N_EL];
    for i in 0..N_EL {
        leach[i] = (-ex.from_sea[i]).max(0);
    }
    (leach, seawater(1.0e6))
}

/// A sea big enough that the quarter-of-its-mass cap on the pore water does
/// not bind: 1e9 kg for the 1e9 g of glass.
fn big_sea() -> [i64; N_EL] {
    seawater(1.0e9)
}

/// The phase's position in `PORE_PHASES`.
fn pk(p: Phase) -> usize {
    PORE_PHASES.iter().position(|&q| q == p).unwrap()
}

#[test]
fn the_pore_water_is_at_the_saturation_minimum() {
    // The released solutes of Prause's 1e9 g of sideromelane (Table 4), in
    // 0.1 to 100 kg of sea water per kg of glass, at the pH of Surtsey's
    // leachates (7.0), the open sea (8.1) and an alkalinised pore (9.0): every
    // phase that is laid is at Omega 1 and none that is not is over it; no
    // dissolved amount is below nothing; the elements laid come out of what was
    // released and the water.
    let (leach, _) = released();
    let sea = big_sea();
    for ph in [7.0, 8.1, 9.0] {
        for w in [1.0e5, 1.0e6, 1.0e7, 1.0e8] {
            let eq = pore_reactor(&leach, &sea, 280.0, ph, w).unwrap();
            let (xi, ok) = eq.solve();
            assert!(ok, "pH {ph} W {w}");
            let n = eq.dissolved(&xi);
            assert!(n.iter().all(|&x| x >= 0.0), "{n:?}");
            let lo = eq.ln_omega(&n);
            for k in 0..N_PORE {
                if !eq.on[k] {
                    continue;
                }
                if xi[k] > 0.0 {
                    assert!(lo[k].abs() < 1.0e-3, "pH {ph} W {w}: {:?} is laid at ln Omega {}", PORE_PHASES[k], lo[k]);
                } else {
                    assert!(lo[k] < 1.0e-3, "pH {ph} W {w}: {:?} is over its saturation, ln Omega {}", PORE_PHASES[k], lo[k]);
                }
            }
            let r = pore_equilibrium(&leach, &sea, 280.0, ph, &Pores { free_m3: 1.0e12, water_kg: w });
            assert!(r.converged && !r.pore_limited);
            for (i, e) in SP_EL.iter().enumerate() {
                assert!(r.used[at(*e)] as f64 <= eq.n0[i] + 1.0, "{e:?}: {} laid of {}", r.used[at(*e)], eq.n0[i]);
            }
            // Whole formula units: the elements are exactly the phases'.
            let mut si = 0i64;
            for k in 0..N_PORE {
                for &(e, c) in formula(PORE_PHASES[k]) {
                    if e == El::Si {
                        si += r.moles[k] * c as i64;
                    }
                }
            }
            assert_eq!(si, r.used[at(El::Si)]);
            println!("pH {ph} W {:.0e} kg/kg: laid (opal, montmor-ca, analcime, calcite, gibbsite) {:?}; Si kept {:.1} %, Al {:.1} %, Mg {:.1} %, Ca {:.1} %, Na {:.1} %", w / 1.0e9 * 1.0e3,
                r.moles, 100.0 * r.used[at(El::Si)] as f64 / leach[at(El::Si)] as f64, 100.0 * r.used[at(El::Al)] as f64 / leach[at(El::Al)] as f64,
                100.0 * r.used[at(El::Mg)] as f64 / leach[at(El::Mg)] as f64, 100.0 * r.used[at(El::Ca)] as f64 / leach[at(El::Ca)] as f64, 100.0 * r.used[at(El::Na)] as f64 / leach[at(El::Na)] as f64);
        }
    }
}

#[test]
fn the_clay_and_the_zeolite_follow_the_ph_and_the_water_rock_ratio_as_prause_2022_finds() {
    // Prause et al. 2022's path model (preprint of the thesis, abstract of
    // paper III): clays and hydroxides first at high water-rock ratios and
    // circumneutral pH; zeolites "at low water-rock ratios" and alkaline
    // fluid. The same ordering here, from the LLNL constants alone.
    let (leach, _) = released();
    let sea = big_sea();
    // (the glass is 1e6 kg: a ratio w is w x 1e6 kg of water)
    let laid = |ph: f64, ratio: f64| pore_equilibrium(&leach, &sea, 280.0, ph, &Pores { free_m3: 1.0e12, water_kg: ratio * 1.0e6 });
    // Open-sea and Surtsey-leachate pH, 1000 kg of water per kg of glass: clay
    // and gibbsite, no analcime, and the clay and the Al-hydroxide take every
    // Al and no sodium phase is saturated, so the Na goes to the sea.
    for ph in [7.0, 8.1] {
        let r = laid(ph, 1000.0);
        assert!(r.moles[pk(Phase::MontmorCa)] > 0 && r.moles[pk(Phase::Analcime)] == 0 && r.moles[pk(Phase::Gibbsite)] > 0, "pH {ph}: {:?}", r.moles);
        assert!(r.used[at(El::Al)] as f64 > 0.999 * leach[at(El::Al)] as f64);
        assert_eq!(r.used[at(El::Na)], 0);
    }
    // The analcime comes with little water: alkaline pore water at 1 kg per kg
    // (the island's step), or the sea's pH at a tenth of that.
    let alk = laid(9.0, 1.0);
    assert!(alk.moles[pk(Phase::Analcime)] > 0, "{:?}", alk.moles);
    let dry = laid(8.1, 0.1);
    assert!(dry.moles[pk(Phase::Analcime)] > 0, "{:?}", dry.moles);
    // ... and not at the sea's pH with the island's 1 kg per kg.
    assert_eq!(laid(8.1, 1.0).moles[pk(Phase::Analcime)], 0);
    // Silica in excess of the Al the clay can pair with goes to opal.
    let mut si_rich = leach;
    si_rich[at(El::Si)] *= 2;
    let r = pore_equilibrium(&si_rich, &sea, 280.0, 8.1, &Pores { free_m3: 1.0e12, water_kg: 1.0e9 });
    assert!(r.moles[pk(Phase::Opal)] > 0, "{:?}", r.moles);
}

#[test]
fn sweeping_one_phase_at_a_time_is_stuck_where_the_newton_solve_is_not() {
    // `weather.rs`'s sinks are taken one after the other, each to its own
    // saturation (Gauss-Seidel sweeps). With opal and gibbsite each able to
    // hold the silica and the Al the clay needs, that goes nowhere: the same
    // reactor swept 4000 times leaves the clay at Omega over 1e3 (ln Omega 7),
    // opal and gibbsite holding what it needs, while the Newton solve has it at 1.
    let (leach, _) = released();
    let eq = pore_reactor(&leach, &big_sea(), 280.0, 8.1, 1.0e8).unwrap();
    let (newton, ok) = eq.solve();
    assert!(ok);
    let lo_newton = eq.ln_omega(&eq.dissolved(&newton));
    assert!(lo_newton[pk(Phase::MontmorCa)].abs() < 1.0e-3);
    let order = [0usize, 1, 3, 2, 4];
    let mut xi = [0.0f64; N_PORE];
    for _ in 0..4000 {
        for &k in &order {
            let mut without = xi;
            without[k] = 0.0;
            let n0 = eq.dissolved(&without);
            let xmax = (0..N_SP).filter(|&i| PORE_NU[k][i] > 0.0).map(|i| n0[i] / PORE_NU[k][i]).fold(f64::INFINITY, f64::min);
            let f = |x: f64| {
                let mut y = without;
                y[k] = x;
                eq.ln_omega(&eq.dissolved(&y))[k]
            };
            xi[k] = if f(0.0) <= 0.0 {
                0.0
            } else if f(xmax * (1.0 - 1e-12)) >= 0.0 {
                xmax * (1.0 - 1e-12)
            } else {
                let (mut lo, mut hi) = (0.0, xmax);
                for _ in 0..200 {
                    let mid = 0.5 * (lo + hi);
                    if f(mid) > 0.0 {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                0.5 * (lo + hi)
            };
        }
    }
    let lo_gs = eq.ln_omega(&eq.dissolved(&xi));
    println!("swept: ln Omega of the clay {:.2} (Newton {:.1e}); clay {:.3e} vs {:.3e} LLNL units", lo_gs[pk(Phase::MontmorCa)], lo_newton[pk(Phase::MontmorCa)], xi[pk(Phase::MontmorCa)], newton[pk(Phase::MontmorCa)]);
    assert!(lo_gs[pk(Phase::MontmorCa)] > 7.0, "ln Omega {}", lo_gs[pk(Phase::MontmorCa)]);
}

#[test]
fn the_pore_phases_are_laid_in_whole_moles_and_the_book_is_exact() {
    let sea0 = big_sea();
    let (mut a, mut ra, mut sa) = (frag(), Rind::default(), sea0);
    let (mut b, mut rb, mut sb) = (frag(), Rind::default(), sea0);
    let fluid = Fluid::at_gibbsite_saturation(8.1, 280.0);
    let pores = Pores { free_m3: 1.0e12, water_kg: 1.0e8 };
    let book0 = whole_book(&a, &sea0);
    let with = palagonitize_pores(&mut a, &mut ra, &mut sa, 280.0, 1.0e12, &fluid, None, Some(&pores)).unwrap();
    let without = palagonitize_in(&mut b, &mut rb, &mut sb, 280.0, 1.0e12, &fluid, None).unwrap();
    // The palagonite is Prause's, pores or none: the glass, the rind and what
    // the glass gave the sea are the same.
    assert_eq!(ra, rb);
    assert_eq!(with.from_sea, without.from_sea);
    assert_eq!(a.glass, b.glass);
    // What the pores laid is in the layer, and the sea has that much less.
    assert!(with.pore.moles.iter().any(|&m| m > 0) && with.pore.converged);
    assert_eq!(without.pore, PoreResult { converged: true, ..Default::default() });
    for (k, p) in PORE_PHASES.iter().enumerate() {
        assert_eq!(a.mol_of(*p), with.pore.moles[k]);
        assert_eq!(b.mol_of(*p), 0);
    }
    for i in 0..N_EL {
        assert_eq!(sb[i] - sa[i], with.pore.used[i], "{:?}", ELS[i]);
    }
    // Layer plus sea, every element, exactly.
    assert!(whole_book(&a, &sa).same(&book0).is_ok());
    // And None is the old call.
    assert_eq!(with.fraction, without.fraction);
    let (mut c, mut rc, mut sc) = (frag(), Rind::default(), sea0);
    let none = palagonitize_pores(&mut c, &mut rc, &mut sc, 280.0, 1.0e12, &fluid, None, None).unwrap();
    assert_eq!((c, rc, sc, none), (b, rb, sb, without));
}

#[test]
fn a_full_pore_space_cuts_the_precipitates_back_together_and_no_room_lays_nothing() {
    let (leach, _) = released();
    let sea = big_sea();
    let free = |m3: f64| pore_equilibrium(&leach, &sea, 280.0, 8.1, &Pores { free_m3: m3, water_kg: 1.0e8 });
    let all = free(1.0e12);
    assert!(!all.pore_limited);
    let cm3: f64 = (0..N_PORE).map(|k| phase_cm3(PORE_PHASES[k], all.moles[k] as f64)).sum();
    let half = free(0.5 * cm3 * 1.0e-6);
    assert!(half.pore_limited);
    let kept: f64 = (0..N_PORE).map(|k| phase_cm3(PORE_PHASES[k], half.moles[k] as f64)).sum();
    assert!(kept <= 0.5 * cm3 * (1.0 + 1e-9) && kept > 0.49 * cm3, "{kept} of {cm3}");
    // The same share of each phase, to a whole formula unit.
    for k in 0..N_PORE {
        if all.moles[k] > 1000 {
            let r = half.moles[k] as f64 / all.moles[k] as f64;
            assert!((r - 0.5).abs() < 0.01, "{:?} {r}", PORE_PHASES[k]);
        }
    }
    // No room, no water, nothing released, no sea: nothing laid, nothing refused.
    let none = PoreResult { converged: true, ..Default::default() };
    assert_eq!(free(0.0), none);
    assert_eq!(pore_equilibrium(&leach, &sea, 280.0, 8.1, &Pores { free_m3: 1.0e9, water_kg: 0.0 }), none);
    assert_eq!(pore_equilibrium(&[0; N_EL], &sea, 280.0, 8.1, &Pores { free_m3: 1.0e9, water_kg: 1.0e8 }), none);
    assert_eq!(pore_equilibrium(&leach, &[0; N_EL], 280.0, 8.1, &Pores { free_m3: 1.0e9, water_kg: 1.0e8 }), none);
}
