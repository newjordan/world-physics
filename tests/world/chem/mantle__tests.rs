use super::*;
use crate::world::cosmos::Cosmos;
use crate::world::matter::{El, N_EL};

#[test]
fn seed_22_mantle_beside_earths_primitive_mantle() {
    let c = Cosmos::of(22);
    let b = &c.bodies[c.home.index];
    let ox = silicate_oxides(b);
    let ms = [
        (Ox::SiO2, 45.0),
        (Ox::TiO2, 0.201),
        (Ox::Al2O3, 4.45),
        (Ox::Cr2O3, 0.384),
        (Ox::FeO, 8.05),
        (Ox::MnO, 0.135),
        (Ox::MgO, 37.8),
        (Ox::NiO, 0.25),
        (Ox::CaO, 3.55),
        (Ox::Na2O, 0.36),
        (Ox::K2O, 0.029),
        (Ox::P2O5, 0.021),
    ];
    println!("seed 22 stone vs McDonough & Sun 1995 primitive mantle (wt%):");
    for (o, v) in ms {
        println!("  {:>6} {:>7.3} {:>7.3}", o.name(), ox.get(o), v);
    }
    println!("  {:>6} {:>7.3}", "S", ox.get(Ox::S));
    println!("  {:>6} {:>7.3}", "Cl", ox.get(Ox::Cl));
    assert!((ox.total() - 100.0).abs() < 1e-9);
    // The stock never goes below zero.
    assert!(silicate_stock(b).iter().all(|&v| v >= 0));
}

#[test]
fn seed_22_mantle_melted_under_a_plume_names_its_lava() {
    // Prints only: the world's own mantle through the same path as the
    // Hawaii benchmark (Katz rise, pooled melt, olivine off to 8 wt% MgO).
    use crate::world::chem::{melt, name, primary};
    let c = Cosmos::of(22);
    let ox = silicate_oxides(&c.bodies[c.home.index]);
    for tp in [1450.0, 1526.0] {
        let r = melt::rise(tp, 0.0, 0.15, 8.0, 3.3, 0.002);
        let path: Vec<(f64, f64)> = r.path.iter().map(|s| (s.p, s.f)).collect();
        let pm = primary::pooled_melt(&ox, &path);
        let prim = pm.melt_oxides();
        let fr = primary::olivine_fractionate(&pm.melt, 0.9, primary::KD_OL, 8.0, 1e-4);
        let lava = primary::to_oxides(&fr.melt);
        println!(
            "Tp {tp}: F {:.3}; primary {} (SiO2 {:.1} Na2O+K2O {:.2}); lava {} (SiO2 {:.1} alk {:.2})",
            pm.f,
            name::tas(&prim).name(),
            prim.anhydrous().get(Ox::SiO2),
            prim.anhydrous().get(Ox::Na2O) + prim.anhydrous().get(Ox::K2O),
            name::tas(&lava).name(),
            lava.anhydrous().get(Ox::SiO2),
            lava.anhydrous().get(Ox::Na2O) + lava.anhydrous().get(Ox::K2O)
        );
    }
}

/// Sossi et al. 2022 (Nature Astronomy 6: 951), Supplementary Table 2, the
/// book's lithophile elements (source notes: volatility-core.md section
/// 5e): element, Tc50 (K) refs 22,76, BSE normalised to CI and Mg, 1 sigma.
/// Al is in the table at 1.210, so CI- and Al-normalised is each value over
/// it. (Ti, Fe, Ni, Cr, P, S are not in the table: it is lithophile only.)
const SOSSI_BSE: [(El, i64, f64, f64); 10] = [
    (El::Th, 1659, 1.183, 0.106),
    (El::Al, 1653, 1.210, 0.084),
    (El::U, 1610, 1.222, 0.110),
    (El::Ca, 1517, 1.223, 0.062),
    (El::Mg, 1336, 1.000, 0.000),
    (El::Si, 1265, 0.857, 0.002),
    (El::Mn, 1158, 0.235, 0.021),
    (El::Na, 960, 0.224, 0.005),
    (El::K, 915, 0.207, 0.025),
    (El::Cl, 400, 0.019, 0.005),
];

/// A world's silicate part, each element CI- and Al-normalised (the cloud it
/// came from is the CI), with the BSE beside it; prints the table and returns
/// the root-mean-squared deviation over the elements but Al (the paper's
/// own, 0.071 for its fit to Earth's, is over 35 of 36 lithophiles).
fn depletion_beside_the_bse(c: &Cosmos, what: &str) -> f64 {
    let b = &c.bodies[c.home.index];
    let s = silicate_stock(b);
    let al = |v: &[i64; N_EL]| v[El::Al as usize] as f64;
    let bse_al = SOSSI_BSE.iter().find(|r| r.0 == El::Al).unwrap().2;
    println!("{what} (seed {}, {:?} disc; world {} of ours, heat {} of ours, star {} of ours): silicate vs BSE, CI- and Al-normalised", c.seed, c.disc, c.home.mass, c.home.heat, c.star.mass);
    println!("  {:>3} {:>5} {:>8} {:>8} {:>8}", "el", "Tc50", "world", "BSE", "diff");
    let (mut sum, mut n) = (0.0, 0);
    for &(el, tc, bse, _) in &SOSSI_BSE {
        let model = (s[el as usize] as f64 / al(&s)) / (c.first[el as usize] as f64 / al(&c.first));
        let data = bse / bse_al;
        println!("  {:>3} {:>5} {:>8.3} {:>8.3} {:>+8.3}", el.sign(), tc, model, data, model - data);
        if el != El::Al {
            sum += (model - data) * (model - data);
            n += 1;
        }
    }
    let rms = (sum / n as f64).sqrt();
    println!("  RMS deviation {rms:.3} over {n} elements (Sossi 2022's own fit to Earth: 0.071)");
    rms
}

#[test]
fn sossi_disc_silicate_depletion_beside_the_bse() {
    use crate::world::cosmos::Disc;
    // Seed 22, and the seed of 1..=64 whose world is nearest ours in weight
    // and in the fire in its deep (thousandths of ours, squared apart).
    let apart = |c: &Cosmos| (c.home.mass - 1000).pow(2) + (c.home.heat - 1000).pow(2);
    let nearest = (1..=64u32).map(|s| Cosmos::of_with(s, Disc::Sossi2022)).min_by_key(|c| apart(c)).unwrap();
    for c in [Cosmos::of_with(22, Disc::Sossi2022), nearest] {
        let rms = depletion_beside_the_bse(&c, "Sossi disc");
        assert!(rms.is_finite());
        let rule = Cosmos::of_with(c.seed, Disc::Rule);
        depletion_beside_the_bse(&rule, "default disc, same seed");
    }
}

#[test]
fn the_stone_and_the_core_agree_on_both_discs() {
    use crate::world::cosmos::{Disc, EARTH_CORE};
    use crate::world::matter::weight;
    for disc in [Disc::Rule, Disc::Sossi2022] {
        for seed in 1..=64u32 {
            let c = Cosmos::of_with(seed, disc);
            for b in &c.bodies {
                let (stone, core) = (silicate_stock(b), b.core_parts());
                // Rock = stone + core, element by element; the core's weight
                // and the mantle's are the same parts.
                assert!((0..N_EL).all(|k| stone[k] >= 0 && stone[k] + core[k] == b.rock[k]), "{disc:?} seed {seed}");
                assert_eq!(weight(&core), b.core(), "{disc:?} seed {seed}");
                assert_eq!(weight(&stone), b.mantle(), "{disc:?} seed {seed}");
                if disc == Disc::Sossi2022 {
                    // Earth's core's shares (Fischer & McDonough Table 7);
                    // a cold-born body's iron mostly rusted instead.
                    for (el, share) in EARTH_CORE {
                        let share = if el == El::Fe && b.cold { 20 } else { share };
                        assert_eq!(core[el as usize], b.rock[el as usize] * share / 100, "seed {seed}: {el:?}");
                    }
                    let others: i64 = (0..N_EL).filter(|&k| !EARTH_CORE.iter().any(|(el, _)| *el as usize == k)).map(|k| core[k]).sum();
                    assert_eq!(others, 0, "seed {seed}: the core holds what Earth's does not");
                }
            }
        }
    }
}

#[test]
fn sossi_disc_seed_22_mantle_beside_earths_primitive_mantle() {
    use crate::world::cosmos::Disc;
    // Prints only (the default disc's is `seed_22_mantle_beside_earths_primitive_mantle`).
    let c = Cosmos::of_with(22, Disc::Sossi2022);
    let ox = silicate_oxides(&c.bodies[c.home.index]);
    println!("seed 22 stone on the Sossi disc vs McDonough & Sun 1995 primitive mantle (wt%):");
    for (o, v) in [(Ox::SiO2, 45.0), (Ox::Al2O3, 4.45), (Ox::Cr2O3, 0.384), (Ox::FeO, 8.05), (Ox::MnO, 0.135), (Ox::MgO, 37.8), (Ox::NiO, 0.25), (Ox::CaO, 3.55), (Ox::Na2O, 0.36), (Ox::K2O, 0.029), (Ox::P2O5, 0.021)] {
        println!("  {:>6} {:>7.3} {:>7.3}", o.name(), ox.get(o), v);
    }
    println!("  {:>6} {:>7.3}", "S", ox.get(Ox::S));
    assert!((ox.total() - 100.0).abs() < 1e-9);
}

#[test]
fn seed_22_on_the_sossi_disc_melted_under_a_plume() {
    // Prints only: as `seed_22_mantle_melted_under_a_plume_names_its_lava`,
    // with the world built on the Sossi et al. 2022 disc (opt-in).
    use crate::world::chem::{melt, name, primary};
    use crate::world::cosmos::Disc;
    let c = Cosmos::of_with(22, Disc::Sossi2022);
    let ox = silicate_oxides(&c.bodies[c.home.index]);
    println!(
        "seed 22 Sossi stone: SiO2 {:.2} MgO {:.2} FeO {:.2} Al2O3 {:.2} CaO {:.2} Na2O {:.3} K2O {:.3} P2O5 {:.3} MnO {:.3} S {:.3}",
        ox.get(Ox::SiO2), ox.get(Ox::MgO), ox.get(Ox::FeO), ox.get(Ox::Al2O3), ox.get(Ox::CaO),
        ox.get(Ox::Na2O), ox.get(Ox::K2O), ox.get(Ox::P2O5), ox.get(Ox::MnO), ox.get(Ox::S)
    );
    for tp in [1450.0, 1526.0] {
        let r = melt::rise(tp, 0.0, 0.15, 8.0, 3.3, 0.002);
        let path: Vec<(f64, f64)> = r.path.iter().map(|s| (s.p, s.f)).collect();
        let pm = primary::pooled_melt(&ox, &path);
        let prim = pm.melt_oxides();
        let fr = primary::olivine_fractionate(&pm.melt, 0.9, primary::KD_OL, 8.0, 1e-4);
        let lava = primary::to_oxides(&fr.melt);
        println!(
            "Tp {tp}: F {:.3}; primary {} (alk {:.2}); lava {} (SiO2 {:.1} alk {:.2})",
            pm.f,
            name::tas(&prim).name(),
            prim.anhydrous().get(Ox::Na2O) + prim.anhydrous().get(Ox::K2O),
            name::tas(&lava).name(),
            lava.anhydrous().get(Ox::SiO2),
            lava.anhydrous().get(Ox::Na2O) + lava.anhydrous().get(Ox::K2O)
        );
    }
}

// ── The twelve traces in the silicate, beside the bulk silicate Earth ────

/// McDonough & Sun 1995 (Chem. Geol. 120: 223), primitive mantle, ppm by
/// weight: as EarthRef's GERM database transcribes them (the paper is closed
/// access; source notes: ore-metals.md 3c, mcdonough-sun1995.md): Li 1.6,
/// Be 0.068, B 0.3, F 25, Co 105, Cu 30, Zn 55, Zr 10.5, Ag 8 ppb, Sn 130
/// ppb, Au 1 ppb, Pb 150 ppb.
const MS95_PPM: [(El, f64); 12] = [(El::Li, 1.6), (El::Be, 0.068), (El::B, 0.3), (El::F, 25.0), (El::Co, 105.0), (El::Cu, 30.0), (El::Zn, 55.0), (El::Zr, 10.5), (El::Ag, 0.008), (El::Sn, 0.13), (El::Au, 0.001), (El::Pb, 0.150)];

/// Fischer & McDonough (Treatise 3rd ed. preprint) Table 4, bulk silicate
/// Earth and bulk Earth, ppm by weight (volatility-core.md 3b).
const FM_BSE_BE_PPM: [(El, f64, f64); 12] = [
    (El::Li, 1.6, 1.1),
    (El::Be, 0.060, 0.041),
    (El::B, 0.30, 0.20),
    (El::F, 25.0, 17.0),
    (El::Co, 105.0, 900.0),
    (El::Cu, 30.0, 98.0),
    (El::Zn, 55.0, 80.0),
    (El::Zr, 10.3, 6.96),
    (El::Ag, 0.008, 0.15),
    (El::Sn, 0.13, 0.41),
    (El::Au, 0.0017, 0.198),
    (El::Pb, 0.150, 0.620),
];

/// A world's silicate traces, ppm, beside the sources': printed.
fn traces_beside_the_bse(c: &Cosmos, what: &str) -> Vec<(El, f64)> {
    use crate::world::matter::weight;
    let b = &c.bodies[c.home.index];
    let ppm = silicate_trace_ppm(b);
    println!("{what} (seed {}, {:?} disc, ring {} thousandths of an AU): silicate trace elements, ppm by weight", c.seed, c.disc, b.at);
    println!("  {:>2} {:>11} {:>9} {:>9} {:>7} | {:>10} {:>9}", "el", "world", "M&S 1995", "F&M BSE", "ratio", "rock", "F&M BE");
    for ((el, p), (_, ms)) in ppm.iter().zip(MS95_PPM.iter()) {
        let (_, bse, be) = FM_BSE_BE_PPM.iter().find(|r| r.0 == *el).unwrap();
        let rock = b.rock[*el as usize] as f64 / weight(&b.rock) as f64 * 1e6;
        println!("  {:>2} {:>11.4} {:>9.4} {:>9.4} {:>7.2} | {:>10.3} {:>9.3}", el.sign(), p, ms, bse, p / ms, rock, be);
    }
    ppm
}

#[test]
fn the_silicate_traces_beside_mcdonough_and_sun_1995_are_printed_for_seed_22_and_an_earth_analogue() {
    use crate::world::cosmos::{Disc, EARTH_CORE};
    use crate::world::matter::weight;
    // Seed 22, our cloud's world, and the seed of 1..=64 whose world is nearest
    // ours in weight and fire (as `cosmos__tests`' depletion test picks it).
    let apart = |c: &Cosmos| (c.home.mass - 1000).pow(2) + (c.home.heat - 1000).pow(2);
    let nearest = (1..=64u32).map(|s| Cosmos::of_with(s, Disc::Sossi2022)).min_by_key(|c| apart(c)).unwrap();
    let ours = std::sync::Arc::new(Cosmos::ours_with(1, Disc::Sossi2022));
    for c in [Cosmos::of_with(22, Disc::Rule), Cosmos::of_with(22, Disc::Sossi2022), nearest.clone(), ours] {
        let ppm = traces_beside_the_bse(&c, "world");
        let b = &c.bodies[c.home.index];
        // What the book says, which the sources' Table 7 fixes: the silicate is the rock less the core's share.
        for (el, share) in EARTH_CORE.iter().filter(|(el, _)| el.is_trace()) {
            let want = b.rock[*el as usize] - b.rock[*el as usize] * share / 100;
            assert_eq!(silicate_stock(b)[*el as usize], want, "seed {} {:?}", c.seed, el);
            let p = ppm.iter().find(|(e, _)| e == el).unwrap().1;
            assert!((p - want as f64 / b.mantle() as f64 * 1e6).abs() < 1e-9);
        }
        assert!(weight(&silicate_stock(b)) == b.mantle());
    }
    // The refractory lithophiles are in chondritic proportion to aluminium in the
    // silicate Earth (Fischer & McDonough Table 5: Be, Al, Zr refractory lithophile;
    // Sossi 2022 Supplementary Table 2: Zr 1.230, Be 1.276, Al 1.210 times CI and
    // Mg, so a world built the sourced way whose ring was cooler than 1450 K holds them
    // to within the book's abundances: the Lodders 2003 conversion's own seven in a
    // hundred, the book's Al rounded). Compare M&S 1995: Zr/Al and Be/Al of the
    // primitive mantle (10.5 ppm and 0.068 ppm over 2.35 wt% Al).
    for c in [Cosmos::of_with(22, Disc::Sossi2022), nearest] {
        let b = &c.bodies[c.home.index];
        let s = silicate_stock(b);
        let al = s[El::Al as usize] as f64;
        let (zr, be) = (s[El::Zr as usize] as f64 / al, s[El::Be as usize] as f64 / al);
        let (ms_zr, ms_be) = (10.5 / 23_500.0, 0.068 / 23_500.0);
        println!("seed {} Sossi disc: Zr/Al {:.3e} (M&S 1995 {:.3e}), Be/Al {:.3e} ({:.3e})", c.seed, zr, ms_zr, be, ms_be);
        assert!((zr / ms_zr - 1.0).abs() < 0.2 && (be / ms_be - 1.0).abs() < 0.25, "seed {}: Zr {:.3}, Be {:.3} of M&S", c.seed, zr / ms_zr, be / ms_be);
    }
}

// ── The volatility trend on the sourced disc (Sossi et al. 2022 eq. 1) ───

/// Sossi et al. 2022 Supplementary Table 2's other lithophile traces the book
/// holds (source notes: volatility-core.md section 5e): element, Tc50
/// (K) refs 22,76, BSE normalised to CI and Mg. Al is 1.210 in the same
/// table, so CI- and Al-normalised is each over it.
const SOSSI_TRACES_BSE: [(El, i64, f64); 8] = [
    (El::Zr, 1741, 1.230),
    (El::Be, 1452, 1.276),
    (El::Li, 1142, 0.470),
    (El::B, 908, 0.145),
    (El::F, 734, 0.186),
    (El::Pb, 727, 0.030),
    (El::Zn, 650, 0.072),
    (El::Sn, 704, 0.037),
];

/// The paper's own scatter: "Root-Mean Squared deviations of 0.071 (n = 35)
/// for Earth" (Fig. 1's caption), in CI- and Al-normalised abundance.
const SOSSI_EARTH_RMS: f64 = 0.071;
/// Earth's fitted T0, K ("1144+-12 K", 5a).
const SOSSI_EARTH_T0: f64 = 1144.0;

#[test]
fn eq_1_at_earths_own_fit_lands_within_the_papers_scatter_of_the_bse() {
    use crate::world::cosmos::SOSSI_WIDTH;
    use crate::world::matter::frozen_step;
    // The curve as the book computes it (`frozen_step`, parts in a thousand)
    // at Earth's T0 and the planet width, against every lithophile of the
    // paper's table that the book holds. Mn is left out of the RMS as the
    // paper leaves it out of its trend: it "falls significantly below the
    // trend for Earth's mantle, likely owing to partial incorporation into
    // Earth's core" (Fig. 1's caption).
    let bse_al = SOSSI_BSE.iter().find(|r| r.0 == El::Al).unwrap().2;
    let table: Vec<(El, i64, f64)> = SOSSI_BSE.iter().filter(|r| r.0 != El::Al).map(|r| (r.0, r.1, r.2)).chain(SOSSI_TRACES_BSE).collect();
    println!("eq. 1 at T0 {SOSSI_EARTH_T0} K, sigma {SOSSI_WIDTH} K (Earth's fit) vs the BSE, CI- and Al-normalised:");
    println!("  {:>3} {:>5} {:>7} {:>7} {:>7}", "el", "Tc50", "model", "BSE", "diff");
    let (mut sum, mut n) = (0.0, 0);
    for &(el, tc, bse) in &table {
        let model = frozen_step(el, SOSSI_EARTH_T0, SOSSI_WIDTH) as f64 / 1000.0;
        let data = bse / bse_al;
        assert_eq!(el.freezes_at_sossi(), Some(tc), "{el:?}");
        println!("  {:>3} {:>5} {:>7.3} {:>7.3} {:>+7.3}", el.sign(), tc, model, data, model - data);
        if el != El::Mn {
            sum += (model - data).powi(2);
            n += 1;
        }
    }
    let rms = (sum / n as f64).sqrt();
    println!("  RMS deviation {rms:.3} over {n} elements, Mn left out (the paper's own for its fit: {SOSSI_EARTH_RMS})");
    assert!(rms <= SOSSI_EARTH_RMS, "{rms}");
}

/// McDonough & Sun 1995 (Chem. Geol. 120: 223), primitive mantle, ppm by
/// weight, as GERM transcribes them (source notes: mcdonough-sun1995.md;
/// ore-metals.md 3c): Na 2670, K 240, Zn 55, Pb 150 ppb, Cu 30, Li 1.6, B
/// 0.3, F 25, S 250, Cl 17; and Al, 2.35 wt%, to normalise by.
const MS95_TEN: [(El, f64); 10] = [(El::Na, 2670.0), (El::K, 240.0), (El::Zn, 55.0), (El::Pb, 0.150), (El::Cu, 30.0), (El::Li, 1.6), (El::B, 0.3), (El::F, 25.0), (El::S, 250.0), (El::Cl, 17.0)];
const MS95_AL_PPM: f64 = 23_500.0;

/// Wang, Lineweaver & Ireland 2019 (Icarus 328: 287) trend for the bulk
/// Earth, the Earth-to-Sun ratio normalised to Al: `log f = alpha log Tc +
/// beta`, alpha 3.676+-0.142, beta -11.556+-0.436 (volatility-core.md 1a),
/// and 1 above their devolatilisation temperature, 1391 K.
fn wang_f(tc: f64) -> f64 {
    10f64.powf(3.676 * tc.log10() - 11.556).min(1.0)
}

/// Ten elements of a world's silicate beside M&S 1995's, printed with the
/// bulk beside Wang's trend; returns the RMS of the CI- and Al-normalised
/// difference and its worst element. `rock` is what froze, `silicate` is
/// what the core left, `mantle` is the silicate's weight.
fn ten_beside_the_bse(what: &str, rock: &[i64; N_EL], silicate: &[i64; N_EL], mantle: i64, cloud: &[i64; N_EL]) -> (f64, f64) {
    let al = El::Al as usize;
    println!("{what}: silicate, then bulk rock beside Wang 2019's trend (f = CI- and Al-normalised):");
    println!("  {:>2} {:>11} {:>9} {:>7} | {:>7} {:>7} {:>7} | {:>7} {:>7}", "el", "model ppm", "M&S ppm", "mod/obs", "f model", "f BSE", "diff", "f bulk", "f Wang");
    let (mut sum, mut worst) = (0.0f64, 0.0f64);
    for &(el, obs) in &MS95_TEN {
        let k = el as usize;
        let ppm = silicate[k] as f64 / mantle as f64 * 1e6;
        let cl = cloud[k] as f64 / cloud[al] as f64;
        let (fm, fo) = ((silicate[k] as f64 / silicate[al] as f64) / cl, (obs / MS95_AL_PPM) / cl);
        let (bulk, wang) = ((rock[k] as f64 / rock[al] as f64) / cl, wang_f(el.freezes_at().unwrap() as f64));
        println!("  {:>2} {:>11.4} {:>9.4} {:>7.3} | {:>7.4} {:>7.4} {:>+7.4} | {:>7.4} {:>7.4}", el.sign(), ppm, obs, ppm / obs, fm, fo, fm - fo, bulk, wang);
        sum += (fm - fo).powi(2);
        worst = worst.max((fm - fo).abs());
        // The bug this guards: a moderately volatile element is depleted, not
        // stripped. (Chlorine, Tc50 400 K, is the exception that eq. 1 itself
        // makes: at Earth's T0 it is 0.0004 of the chondritic share, under the
        // half part in a thousand `frozen_step` resolves, so a ring that hot
        // freezes none.)
        assert!(silicate[k] > 0 || el == El::Cl, "{what}: no {} in the silicate", el.name());
    }
    let rms = (sum / MS95_TEN.len() as f64).sqrt();
    println!("  RMS {rms:.4} (worst {worst:.4}) over {} elements; the paper's own scatter for its Earth fit {SOSSI_EARTH_RMS}", MS95_TEN.len());
    (rms, worst)
}

#[test]
fn an_earth_analogue_on_the_sourced_disc_holds_the_moderately_volatiles_beside_mcdonough_and_sun() {
    use crate::world::cosmos::{midplane, Disc, EARTH_CORE, SOSSI_WIDTH};
    use crate::world::matter::{self, split_sossi_with, weight};
    // 1. The body by construction: our cloud at one ring's heat, no accretion,
    // the core taking Earth's shares (`EARTH_CORE`): at Earth's fitted T0 (the
    // paper's 1144 K), and at what eq. 2 gives at 1 AU (printed only: eq. 2
    // at 1 AU is cooler than the mean heat of what built Earth, the paper's
    // "Earth's building blocks", which its Grand Tack runs gather from 0.7 to
    // 3 AU).
    let cloud = matter::cloud(matter::SUN, matter::OUR_DUST, 50);
    let (t_1au, t_07) = (midplane(1000, 1000), midplane(700, 1000));
    println!("eq. 2 round the Sun: {t_07:.0} K at 0.7 AU, {t_1au:.0} K at 1 AU (Earth's fit: {SOSSI_EARTH_T0} K, a mean at {:.2} AU)", libm::pow(t_1au / SOSSI_EARTH_T0, 16.0 / 15.0));
    let made = |t0: f64| {
        let (rock, ..) = split_sossi_with(&cloud, 1250, t0, SOSSI_WIDTH, false);
        let mut silicate = rock;
        for (el, share) in EARTH_CORE {
            silicate[el as usize] -= rock[el as usize] * share / 100;
        }
        let mantle = weight(&silicate);
        (rock, silicate, mantle)
    };
    let (rock, silicate, mantle) = made(t_1au);
    ten_beside_the_bse("body at eq. 2's heat at 1 AU", &rock, &silicate, mantle, &cloud);
    let (rock, silicate, mantle) = made(SOSSI_EARTH_T0);
    let (rms, worst) = ten_beside_the_bse("body at Earth's fitted T0", &rock, &silicate, mantle, &cloud);
    assert!(rms <= SOSSI_EARTH_RMS, "rms {rms}");
    assert!(worst <= 2.0 * SOSSI_EARTH_RMS, "worst {worst}");
    // 2. Our cloud's world as the sourced disc grows it (the home world of
    // `Cosmos::ours_with`, its rings' heats from eq. 2, merged), and seed 22's
    // (a cooler-born world, which should hold more of every volatile).
    let ours = Cosmos::ours_with(1, Disc::Sossi2022);
    let b = &ours.bodies[ours.home.index];
    println!("our cloud's world: ring {} thousandths of an AU, eq. 2 heat there {:.0} K, weight {} of ours", b.at, midplane(b.at, ours.star.mass), ours.home.mass);
    let (rms, worst) = ten_beside_the_bse("our cloud's world", &b.rock, &silicate_stock(b), b.mantle(), &ours.first);
    assert!(rms <= SOSSI_EARTH_RMS, "rms {rms}");
    assert!(worst <= 2.0 * SOSSI_EARTH_RMS, "worst {worst}");
    let c22 = Cosmos::of_with(22, Disc::Sossi2022);
    let b = &c22.bodies[c22.home.index];
    println!("seed 22's world: ring {} thousandths of an AU, eq. 2 heat there {:.0} K, weight {} of ours", b.at, midplane(b.at, c22.star.mass), c22.home.mass);
    ten_beside_the_bse("seed 22's world", &b.rock, &silicate_stock(b), b.mantle(), &c22.first);
}

#[test]
fn wang_2019s_trend_is_one_at_its_devolatilisation_temperature() {
    // log f = alpha log Tc + beta is 0 at T_D = 10^(-beta/alpha) = 1391 K
    // (their abstract); the book's cross-check of eq. 1 uses it as printed.
    assert!((wang_f(1391.0) - 1.0).abs() < 0.01, "{}", wang_f(1391.0));
    assert!((wang_f(1500.0) - 1.0).abs() < 1e-12);
    assert!(wang_f(700.0) < wang_f(900.0) && wang_f(900.0) < wang_f(1200.0));
}

// ── The traces as the melting models take them ───────────────────────────

#[test]
fn the_trace_source_is_the_silicate_stock_on_the_oxides_mass() {
    use crate::world::cosmos::Disc;
    let ours = std::sync::Arc::new(Cosmos::ours_with(1, Disc::Sossi2022));
    for c in [Cosmos::of_with(22, Disc::Sossi2022), ours] {
        let b = &c.bodies[c.home.index];
        let src = silicate_trace_source(b);
        let rock = silicate_trace_ppm(b);
        assert_eq!(src.len(), 12);
        // The mass of the oxide view (what a parcel's grams are) against the rock's weight: the same
        // stock over a slightly different mass (the oxygen and volatiles of the weight are not in
        // the oxides; the oxides' own oxygen is).
        let s = silicate_stock(b);
        for ((e, p), (e2, q)) in src.iter().zip(rock.iter()) {
            assert_eq!(e, e2);
            assert!(e.is_trace());
            assert!(*p > 0.0 || s[*e as usize] == 0, "{e:?}");
            if *q > 0.0 {
                assert!((p / q - 1.0).abs() < 0.2, "{e:?}: {p} vs {q}");
            }
        }
        // Each is the stock over the total of the oxides' masses, to the float.
        let ox_mass: f64 = {
            let ox = silicate_oxides(b);
            let mg = s[El::Mg as usize] as f64 * Ox::MgO.molar_mass() / (Ox::MgO.cation_weight());
            mg / (ox.get(Ox::MgO) / 100.0)
        };
        for (e, p) in &src {
            assert!((p - s[*e as usize] as f64 / ox_mass * 1.0e6).abs() <= 1e-9 * p.max(1e-30), "{e:?}");
        }
        println!("seed {} ({:?}): oxides' mass / rock weight = {:.4}; Cu {:.2} Zn {:.2} Co {:.1} Li {:.2} Zr {:.2} Pb {:.3} ppm", c.seed, c.disc, ox_mass / b.mantle() as f64, src.iter().find(|x| x.0 == El::Cu).unwrap().1, src.iter().find(|x| x.0 == El::Zn).unwrap().1, src.iter().find(|x| x.0 == El::Co).unwrap().1, src.iter().find(|x| x.0 == El::Li).unwrap().1, src.iter().find(|x| x.0 == El::Zr).unwrap().1, src.iter().find(|x| x.0 == El::Pb).unwrap().1);
    }
}
