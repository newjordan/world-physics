use super::*;
use crate::world::makeup::{bake_path, bake_path_og, bake_path_wt2, write_comp, Bake, Source};

/// A composition from its minerals' formulas.
fn rock(parts: &[(Phase, f64)]) -> Comp {
    let mut el = [0.0; N_EL];
    for &(p, f) in parts {
        for &(e, n) in phase::formula(p) {
            el[e as usize] += f / phase::molar_mass(p) * f64::from(n) * aw(e);
        }
    }
    let t: f64 = el.iter().sum();
    Comp {
        name: "test".into(),
        mat: voxel::ROCK0,
        source: Source::Judgment,
        minerals: parts.iter().map(|&(p, f)| (Mineral::Phase(p), f)).collect(),
        el: el.map(|x| x / t),
        glass_el: [0.0; N_EL],
        trace_el: [0.0; N_EL],
        density: 2900.0,
        porosity: 0.0,
    }
}

/// The elements the minerals' formulas (and the trace) add up to.
fn from_minerals(c: &Comp) -> [f64; N_EL] {
    let mut el = [0.0; N_EL];
    for &(m, f) in &c.minerals {
        match m {
            Mineral::Trace => {
                for i in 0..N_EL {
                    el[i] += f * c.trace_el[i];
                }
            }
            _ => {
                for (e, n) in m.formula().expect("a formula") {
                    el[e as usize] += f / m.molar_mass().unwrap() * n as f64 * aw(e);
                }
            }
        }
    }
    el
}

#[test]
fn apatite_takes_its_calcium_and_the_book_balances() {
    for parts in [
        &[(Phase::Anorthite, 0.5), (Phase::Diopside, 0.4), (Phase::Quartz, 0.1)][..],
        &[(Phase::Calcite, 0.9), (Phase::Quartz, 0.1)][..],
        &[(Phase::Quartz, 0.7), (Phase::Albite, 0.3)][..],
    ] {
        let before = rock(parts);
        let mut c = before.clone();
        let p = 6.0e-4;
        let rest = put_phosphorus(&mut c, p);
        assert!((c.minerals.iter().map(|m| m.1).sum::<f64>() - 1.0).abs() < 1.0e-12);
        assert!((c.el.iter().sum::<f64>() - 1.0).abs() < 1.0e-12);
        let made = from_minerals(&c);
        for i in 0..N_EL {
            assert!((made[i] - c.el[i]).abs() < 2.0e-5, "element {i}: minerals {} book {}", made[i], c.el[i]);
        }
        // no new calcium: only P2O5 and water weigh more, a part in a thousand
        let ca = El::Ca as usize;
        assert!((c.el[ca] - before.el[ca]).abs() <= before.el[ca] * 2.0e-3 + 1.0e-12);
        assert!((c.el[El::P as usize] - p).abs() < p * 3.0e-2, "P {}", c.el[El::P as usize]);
        let apatite = c.mineral(Mineral::Phase(Phase::Apatite));
        if before.el[ca] > 0.0 {
            assert!(apatite > 0.0 && rest < 1.0e-9);
        } else {
            assert!(apatite == 0.0 && (rest - p).abs() < 1.0e-12);
        }
    }
}

#[test]
fn the_laws_behave() {
    assert!((melt_enrichment(D_P, 1.0) - 1.0).abs() < 1.0e-12);
    assert!(melt_enrichment(D_P, MELT_F) > 5.0);
    // a granite's melt holds far less than a basalt's
    assert!(apatite_saturation(0.72, 1073.0) < 0.001);
    assert!(apatite_saturation(0.50, 1473.0) > 0.02);
    assert!((no_per_joule(0.025) / NO_PER_J_LO.1 - 1.0).abs() < 1.0e-9);
    assert!((no_per_joule(0.65) / NO_PER_J_HI.1 - 1.0).abs() < 1.0e-9);
    assert!(no_per_joule(1.0e-3) < NO_PER_J_LO.1);
    // more calcium, less phosphate
    assert!(phosphate_ceiling(1.0e-2, 0.0, 7.5, 0.7) < phosphate_ceiling(3.0e-4, 0.0, 7.5, 0.0));
}

fn bytes(mk: &Makeup) -> Vec<u8> {
    let mut out = Vec::new();
    for c in &mk.comps {
        write_comp(c, &mut out);
    }
    for f in [&mk.fluids.sea, &mk.fluids.fresh] {
        for x in f.el {
            out.extend_from_slice(&x.to_le_bytes());
        }
    }
    out
}

/// Seed 22 as baked (skipped, loudly, where no bake is on this machine).
#[test]
fn the_seed_with_the_switch_off_and_on() {
    let Some(raw) = [bake_path_og(22, 8), bake_path_wt2(22, 8), bake_path(22, 8)].into_iter().find_map(|p| std::fs::read(p).ok()) else {
        eprintln!("SKIPPED: no bake of seed 22");
        return;
    };
    let off = Makeup::of_bake(Bake::from_bytes(&raw).expect("reads"));
    assert!(off.nutrients.is_none());
    let was = bytes(&off);
    let on = Makeup::of_bake(Bake::from_bytes(&raw).expect("reads")).with_nutrients();
    // building with the switch on leaves the next build without it as it was
    assert!(bytes(&Makeup::of_bake(Bake::from_bytes(&raw).expect("reads"))) == was);
    assert_eq!(off.comps.len(), on.comps.len());
    let r = on.nutrients.as_deref().expect("a report").clone();
    for l in r.lines() {
        println!("{l}");
    }
    let (p, n) = (El::P as usize, El::N as usize);
    let mut with_p = 0;
    for (i, (a, b)) in off.comps.iter().zip(&on.comps).enumerate() {
        assert_eq!(off.key(i as u16), on.key(i as u16));
        assert_eq!((&a.name, a.density, a.porosity), (&b.name, b.density, b.porosity));
        assert!((b.el.iter().sum::<f64>() - 1.0).abs() < 1.0e-9, "{}: elements", b.name);
        assert!((b.minerals.iter().map(|m| m.1).sum::<f64>() - 1.0).abs() < 1.0e-9, "{}: minerals", b.name);
        assert!(b.el.iter().all(|&x| x >= -1.0e-12) && b.minerals.iter().all(|m| m.1 >= 0.0), "{}: below nothing", b.name);
        assert!(b.el[p] < 0.01, "{}: P {}", b.name, b.el[p]);
        with_p += usize::from(b.el[p] > a.el[p]);
        // the other metals are only diluted, by under two parts in a hundred
        for e in [El::Si, El::Al, El::Fe, El::Mg, El::Ca, El::Na, El::K] {
            let k = e as usize;
            assert!((b.el[k] - a.el[k]).abs() <= a.el[k] * 0.02 + 1.0e-9, "{}: {e:?} {} -> {}", b.name, a.el[k], b.el[k]);
        }
    }
    let carbon = |mk: &Makeup| {
        let soils: Vec<f64> = mk.comps.iter().filter(|c| c.mat == REGOLITH).map(|c| c.el[El::C as usize]).collect();
        soils.iter().sum::<f64>() / soils.len().max(1) as f64
    };
    println!("soil C g/kg {:.4} -> {:.4}; P ppm igneous {:.2} soil {:.2}", carbon(&off) * 1000.0, carbon(&on) * 1000.0, r.igneous_p_ppm, r.soil_p_ppm);
    assert!(with_p * 2 > on.comps.len(), "{with_p} of {}", on.comps.len());
    assert!(on.fluids.sea.el[p] > 0.0 && on.fluids.fresh.el[p] > 0.0);
    assert!(on.fluids.sea.el[n] > off.fluids.sea.el[n] && on.fluids.fresh.el[n] > off.fluids.fresh.el[n]);
    assert!(r.mantle_p_ppm > 5.0 && r.mantle_p_ppm < 1000.0);
    // twice is once
    let again = bytes(&on);
    assert!(bytes(&on.with_nutrients()) == again);
}
