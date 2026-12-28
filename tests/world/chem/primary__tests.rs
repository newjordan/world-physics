use super::*;

// Reference sources for the benchmarks below:
// - source notes: peridotite-melts.md sections 1, 3, 6, 6b (the anchors,
//   starting bulks and the source reader's own mass-balance arithmetic);
// - source notes: peridotite-melts-2.md section 1 (Falloon et al. 1999: the
//   MM-3 bulk and the 1.0 / 1.5 GPa anchors; Tables 1-3 and 5);
// - source notes: mcdonough-sun1995.md (primitive mantle);
// - source notes: primary-melt.md section (d) (Herzberg & Asimow's
//   PRIMELT3 Mauna Kea batch primary magma, sheet MKea row 11).

fn all() -> Vec<&'static Anchor> {
    ANCHORS_3.iter().chain(ANCHORS_5.iter()).collect()
}

fn near(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

#[test]
fn anchors_are_ordered_closed_and_labelled() {
    for set in [&ANCHORS_3[..], &ANCHORS_5[..]] {
        for w in set.windows(2) {
            assert!(w[0].f < w[1].f, "{} then {}: F must ascend", w[0].label, w[1].label);
            assert_eq!(w[0].p_gpa, w[1].p_gpa);
        }
    }
    for a in all() {
        let order = [Mineral::Ol, Mineral::Opx, Mineral::Cpx, Mineral::Grt];
        let sx: f64 = a.modes.iter().map(|m| m.1).sum();
        assert!(near(sx, 1.0, 1e-12), "{} residue sums to {sx}", a.label);
        for k in 0..4 {
            assert_eq!(a.modes[k].0, order[k], "{}", a.label);
            assert_eq!(a.minerals[k].0, order[k], "{}", a.label);
            let tot: f64 = a.minerals[k].1.iter().sum();
            if a.modes[k].1 > 0.0 {
                // Ten oxides of a probe analysis: the printed totals are
                // 99.1-100.8 with NiO (<= 0.25) left out.
                assert!((98.5..=101.0).contains(&tot), "{} {} total {tot}", a.label, a.modes[k].0.name());
            } else if a.minerals[k].1 != [0.0; N_PRIMARY] {
                // only A595's cpx: printed analysis, mode printed as 0
                assert_eq!((a.label, a.modes[k].0), ("A595", Mineral::Cpx));
            }
        }
        let mt: f64 = a.melt.iter().sum();
        assert!((99.4..=100.02).contains(&mt), "{} melt total {mt}", a.label);
    }
    assert!(near(KLB1.iter().sum::<f64>(), 100.01, 1e-9)); // Davis Table 1 total
    // Table 1 prints the total 99.90 with NiO 0.10; its cells add to 99.92,
    // so the ten oxides add to 99.82.
    assert!(near(GKR001.iter().sum::<f64>(), 99.82, 1e-9));
}

#[test]
fn reconstruction_agrees_with_the_source_readers_closure_table() {
    // Section 6b of peridotite-melts.md: the source reader's reconstruction,
    // sum(mode x phase)/100 with the printed modes. Order SiO2 Al2O3 FeO MgO
    // CaO Na2O. Mine uses F and the renormalised residue, so it differs a
    // little where the printed modes (with melt) do not sum to 100 (UHP44,
    // UHP39: 97.90 and 100.57). A typo in a mineral or melt cell moves these
    // by tenths of a percent or more.
    let table: [(&str, [f64; 6]); 9] = [
        ("A591", [44.65, 3.58, 8.06, 39.35, 3.12, 0.21]),
        ("A593", [44.03, 3.48, 8.31, 39.56, 3.06, 0.21]),
        ("A595", [44.77, 3.52, 8.16, 39.52, 3.11, 0.20]),
        ("A597", [44.79, 3.66, 7.92, 39.54, 3.16, 0.19]),
        ("UHP40", [45.68, 4.42, 7.13, 38.31, 3.97, 0.09]),
        ("UHP42", [45.60, 4.42, 7.13, 38.25, 3.98, 0.09]),
        ("UHP37", [45.72, 4.43, 7.14, 38.34, 3.98, 0.07]),
        ("UHP44", [45.71, 3.97, 6.75, 38.70, 4.23, 0.07]),
        ("UHP39", [45.77, 4.59, 6.53, 38.33, 4.35, 0.08]),
    ];
    let cols = [0usize, 2, 4, 6, 7, 8]; // OXP indices of the six printed oxides
    for (label, row) in table {
        let a = all().into_iter().find(|a| a.label == label).unwrap();
        let rec = reconstructed_source(a);
        let tol = if label == "UHP44" || label == "UHP39" { 0.25 } else { 0.08 };
        for (k, &i) in cols.iter().enumerate() {
            assert!(near(rec[i], row[k], tol), "{label} {}: mine {:.3} vs 6b {:.2}", OXP[i].name(), rec[i], row[k]);
        }
    }
}

/// D from the anchors' own data: spot values and the undefined case.
#[test]
fn anchor_d_values_and_the_undefined_oxide() {
    let a = &ANCHORS_5[3];
    assert_eq!(a.label, "UHP44");
    let d = anchor_d(a);
    assert!(d[9].is_none(), "K2O of UHP44's melt is 0: D undefined");
    assert!(d.iter().take(9).all(|x| x.is_some()));
    // Hand check, UHP40 MgO: x = (51.84, 8.24, 19.66, 12.23)/91.97.
    let u = &ANCHORS_5[0];
    let x = [51.84, 8.24, 19.66, 12.23].map(|v| v / 91.97);
    let cs = x[0] * 50.24 + x[1] * 32.98 + x[2] * 26.74 + x[3] * 22.71;
    assert!(near(anchor_d(u)[6].unwrap(), cs / 18.0, 1e-12));
    // An oxide in the melt and 0 (bdl) in every mineral has D = 0: UHP37 K2O.
    assert_eq!(anchor_d(&ANCHORS_5[2])[9], Some(0.0));
}

#[test]
fn bulk_d_returns_the_anchor_values_at_the_anchors() {
    for a in all() {
        let d = bulk_d_with(a.p_gpa, a.f, true);
        let ad = anchor_d(a);
        for i in 0..N_PRIMARY {
            if let Some(v) = ad[i] {
                assert!(near(d[i], v, 1e-12), "{} {}", a.label, OXP[i].name());
            }
        }
    }
    // UHP44's K2O is skipped, so it is the line between its neighbours.
    let d = bulk_d_with(5.0, ANCHORS_5[3].f, true);
    let (lo, hi) = (anchor_d(&ANCHORS_5[2])[9].unwrap(), anchor_d(&ANCHORS_5[4])[9].unwrap());
    let t = (ANCHORS_5[3].f - ANCHORS_5[2].f) / (ANCHORS_5[4].f - ANCHORS_5[2].f);
    assert!(near(d[9], lo + (hi - lo) * t, 1e-12));
}

#[test]
fn bulk_d_interpolates_and_clamps() {
    // Between two 3 GPa anchors, linear in F.
    let (a, b) = (&ANCHORS_3[1], &ANCHORS_3[2]);
    let f = 0.5 * (a.f + b.f);
    let d = bulk_d_with(3.0, f, true);
    for i in 0..N_PRIMARY {
        let mid = 0.5 * (anchor_d(a)[i].unwrap() + anchor_d(b)[i].unwrap());
        assert!(near(d[i], mid, 1e-12));
    }
    // F clamps at the ends of each set.
    assert_eq!(bulk_d_with(3.0, 0.0, true), bulk_d_with(3.0, ANCHORS_3[0].f, true));
    assert_eq!(bulk_d_with(3.0, 0.9, true), bulk_d_with(3.0, ANCHORS_3[3].f, true));
    assert_eq!(bulk_d_with(5.0, 0.0, true), bulk_d_with(5.0, ANCHORS_5[0].f, true));
    assert_eq!(bulk_d_with(5.0, 1.0, true), bulk_d_with(5.0, ANCHORS_5[6].f, true));
    // P clamps outside [3, 5] and is linear inside.
    assert_eq!(bulk_d_with(0.5, 0.2, true), bulk_d_with(3.0, 0.2, true));
    assert_eq!(bulk_d_with(9.0, 0.2, true), bulk_d_with(5.0, 0.2, true));
    let (d3, d5, d4) = (bulk_d_with(3.0, 0.2, true), bulk_d_with(5.0, 0.2, true), bulk_d_with(4.0, 0.2, true));
    for i in 0..N_PRIMARY {
        assert!(near(d4[i], 0.5 * (d3[i] + d5[i]), 1e-12));
    }
}

const ONLY_1: Sets = Sets { gpa1: true, gpa1_5: false, gpa3: false, gpa5: false, low_f: false };
const ONLY_15: Sets = Sets { gpa1: false, gpa1_5: true, gpa3: false, gpa5: false, low_f: false };
const ONLY_3: Sets = Sets { gpa1: false, gpa1_5: false, gpa3: true, gpa5: false, low_f: false };
const ONLY_5: Sets = Sets { gpa1: false, gpa1_5: false, gpa3: false, gpa5: true, low_f: false };

/// D is linear in P between however many sets are enabled, held outside their
/// range; an oxide a set does not define (K2O of the Falloon sets) is taken
/// from the enabled sets that do.
#[test]
fn bulk_d_interpolates_in_p_within_each_facies_and_blends_between() {
    // Defaults: the Falloon sets and the 5 GPa set; the Davis set stays off.
    assert!(!USE_3GPA_SET);
    assert_eq!(Sets::DEFAULT, Sets::P1_P15_P5);
    assert_eq!(bulk_d(3.3, 0.2), bulk_d_with(3.3, 0.2, Sets::P1_P15_P5));
    // The old explicit switch keeps its meaning.
    assert_eq!(Sets::from(true), Sets::P3_P5);
    assert_eq!(Sets::from(false), Sets::P5);
    let f = 0.2;
    let (d1, d15, d3, d5) = (
        bulk_d_with(1.0, f, ONLY_1),
        bulk_d_with(1.5, f, ONLY_15),
        bulk_d_with(3.0, f, ONLY_3),
        bulk_d_with(5.0, f, ONLY_5),
    );
    // Like for like: the single-set references above carry no low-F
    // anchors, so the interpolation mechanics are checked on the same sets
    // without them (the low-F chaining has its own tests).
    let s = Sets::P1_P15_P5_NO_LOW_F;
    // Nodes, clamps, midpoints (K2O, undefined in the Falloon sets, is the 5 GPa D).
    for i in 0..N_PRIMARY {
        let (l1, l15) = if i == 9 { (d5[i], d5[i]) } else { (d1[i], d15[i]) };
        assert!(near(bulk_d_with(1.0, f, s)[i], l1, 1e-12), "1.0 GPa node {}", OXP[i].name());
        assert!(near(bulk_d_with(0.2, f, s)[i], l1, 1e-12), "below 1.0 GPa holds {}", OXP[i].name());
        assert!(near(bulk_d_with(1.5, f, s)[i], l15, 1e-12), "1.5 GPa node {}", OXP[i].name());
        assert!(near(bulk_d_with(1.25, f, s)[i], 0.5 * (l1 + l15), 1e-12), "1.25 GPa {}", OXP[i].name());
        // By facies: at and above GARNET_FROM (3 GPa) the garnet-field set
        // alone; halfway through the 1.5-3 GPa window, half of each family.
        assert!(near(bulk_d_with(3.25, f, s)[i], d5[i], 1e-12), "3.25 GPa {}", OXP[i].name());
        assert!(near(bulk_d_with(2.25, f, s)[i], 0.5 * (l15 + d5[i]), 1e-12), "2.25 GPa {}", OXP[i].name());
        assert!(near(bulk_d_with(5.0, f, s)[i], d5[i], 1e-12), "5 GPa node {}", OXP[i].name());
        assert!(near(bulk_d_with(9.0, f, s)[i], d5[i], 1e-12), "above 5 GPa holds {}", OXP[i].name());
    }
    for p in [0.5, 1.0, 1.25, 1.5, 3.3, 5.0, 8.0] {
        assert_eq!(bulk_d_with(p, f, s)[9], d5[9], "K2O at {p} GPa");
    }
    // All four sets: the Davis set is a node between the 1.5 and 5 GPa ones,
    // and K2O now runs from 3 GPa (the first set that defines it) to 5.
    let all = Sets::ALL_NO_LOW_F; // like for like with the single-set references
    for i in 0..9 {
        assert!(near(bulk_d_with(2.25, f, all)[i], 0.5 * (d15[i] + d3[i]), 1e-12), "2.25 GPa {}", OXP[i].name());
        assert!(near(bulk_d_with(4.0, f, all)[i], 0.5 * (d3[i] + d5[i]), 1e-12), "4 GPa {}", OXP[i].name());
    }
    assert_eq!(bulk_d_with(2.25, f, all)[9], d3[9]);
    assert!(near(bulk_d_with(4.0, f, all)[9], 0.5 * (d3[9] + d5[9]), 1e-12));
    // One set alone has no pressure dependence; no set at all gives 0.
    for p in [0.1, 1.0, 1.7, 5.0, 9.0] {
        assert_eq!(bulk_d_with(p, f, ONLY_15), bulk_d_with(1.5, f, ONLY_15));
    }
    let none = Sets { gpa1: false, gpa1_5: false, gpa3: false, gpa5: false, low_f: false };
    assert_eq!(bulk_d_with(3.0, f, none), [0.0; N_PRIMARY]);
}

#[test]
fn batch_melt_closes_to_100_and_is_the_source_at_total_melting() {
    let src = to_oxides(&GKR001);
    for (p, f) in [(3.0, 0.1), (4.2, 0.3), (5.0, 0.6), (6.0, 0.9)] {
        let m = batch_melt_with(&src, p, f, true);
        assert!(near(m.total(), 100.0, 1e-9), "P{p} F{f}: {}", m.total());
        assert!(m.get(Ox::Fe2O3) == 0.0 && m.get(Ox::NiO) == 0.0 && m.get(Ox::P2O5) == 0.0);
    }
    // F = 1: C_L = C_0 exactly, so the melt is the source's ten oxides rescaled.
    let m = batch_melt_with(&src, 4.0, 1.0, true);
    let t: f64 = GKR001.iter().sum();
    for (i, o) in OXP.iter().enumerate() {
        assert!(near(m.get(*o), GKR001[i] * 100.0 / t, 1e-9), "{}", o.name());
    }
    // Iron is read as total FeO.
    let mut s2 = Oxides::from_pairs(&[(Ox::SiO2, 45.0), (Ox::MgO, 40.0), (Ox::Fe2O3, 5.0), (Ox::NiO, 0.3)]);
    let v = source_vector(&s2);
    assert!(near(v[4], 5.0 * 2.0 * Ox::FeO.molar_mass() / Ox::Fe2O3.molar_mass(), 1e-12));
    s2.0[Ox::FeO as usize] = 3.0;
    assert!(near(source_vector(&s2)[4], 3.0 + 4.4988, 1e-3));
}

/// Every anchor, run backwards: its own bulk, its own P and F, against its
/// own measured melt.
///
/// What the misfit is. At an anchor D_i C_iL = sum_j x_j C_ij, so
/// (D + F (1 - D)) C_L = F C_L + (1 - F) sum x C = the reconstructed source.
/// The raw model melt is therefore C_L x (bulk / reconstructed source): the
/// misfit is exactly the data's own mass-balance error (section 6b of the
/// source note, `mass_balance_residual`) and nothing else, before the
/// rescale to 100 wt% that follows it. The tolerance is that closure error:
/// per anchor and oxide, melt x |bulk/rec - 1| x (100/S) + melt x |100/S - 1|
/// (S the raw total), the triangle bound on the rescaled value. A fixed
/// backstop of 1.7 wt% sits above the data's largest closure residual, MgO of
/// UHP47 (a residue of olivine alone, whose printed modes carry +-1-2 wt%).
#[test]
fn every_anchor_reproduces_its_own_melt_within_its_own_closure_error() {
    let mut worst = (0.0f64, "", "");
    let mut worst_rel = (0.0f64, "", "");
    let mut max_closure = 0.0f64;
    println!();
    for a in all() {
        let src = to_oxides(&a.bulk);
        let model = batch_melt_with(&src, a.p_gpa, a.f, true);
        let raw = batch_melt_raw_with(&src, a.p_gpa, a.f, true);
        let s: f64 = raw.iter().sum();
        let rec = reconstructed_source(a);
        let res = mass_balance_residual(a);
        println!(
            "{}  P {} GPa  F {:.4}   raw sum {:.3}   measured melt sum {:.3}",
            a.label,
            a.p_gpa,
            a.f,
            s,
            a.melt.iter().sum::<f64>()
        );
        println!("  oxide    measured   model   misfit   closure resid (rec - bulk)   D");
        for (i, o) in OXP.iter().enumerate() {
            let m = model.get(*o);
            let miss = m - a.melt[i];
            let dtxt = match anchor_d(a)[i] {
                Some(d) => format!("{d:.4}"),
                None => "undefined (interpolated)".to_string(),
            };
            println!("  {:6} {:9.3} {:8.3} {:+8.3}   {:+8.3}   {}", o.name(), a.melt[i], m, miss, res[i], dtxt);

            // Exactness: the raw model is the measured melt scaled by bulk / rec.
            // (Not for UHP44's K2O, whose D is interpolated.)
            if anchor_d(a)[i].is_some() {
                let want = a.melt[i] * a.bulk[i] / rec[i];
                assert!(near(raw[i], want, 1e-9 * want.max(1.0)), "{} {}", a.label, o.name());
            }
            // The tolerance, from the data's closure.
            let tol = a.melt[i] * ((a.bulk[i] / rec[i] - 1.0).abs() * (100.0 / s) + (100.0 / s - 1.0).abs()) + 1e-6;
            if anchor_d(a)[i].is_some() {
                assert!(miss.abs() <= tol, "{} {}: misfit {miss:+.3} > closure bound {tol:.3}", a.label, o.name());
            }
            assert!(miss.abs() <= 1.7, "{} {}: misfit {miss:+.3} over the 1.7 wt% backstop", a.label, o.name());
            max_closure = max_closure.max(res[i].abs());
            if miss.abs() > worst.0 {
                worst = (miss.abs(), a.label, o.name());
            }
            if a.melt[i] >= 0.1 && (miss / a.melt[i]).abs() > worst_rel.0 {
                worst_rel = ((miss / a.melt[i]).abs(), a.label, o.name());
            }
        }
    }
    println!(
        "\nworst absolute misfit {:.3} wt% ({} {}); worst relative misfit (melt >= 0.1 wt%) {:.0}% ({} {}); largest closure residual {:.3} wt%",
        worst.0,
        worst.1,
        worst.2,
        100.0 * worst_rel.0,
        worst_rel.1,
        worst_rel.2,
        max_closure
    );
    assert!(max_closure < 1.7);
    // Section 6b: about a third of the bulk Na2O is missing from every Davis
    // run (reconstruction 0.19-0.21 against 0.30), so the Davis Na2O melt
    // comes out up to bulk/rec = 0.30/0.19 = 1.6 times the measured value.
    for a in &ANCHORS_3 {
        let m = batch_melt_with(&to_oxides(&a.bulk), a.p_gpa, a.f, true).get(Ox::Na2O);
        assert!(m / a.melt[8] > 1.3 && m / a.melt[8] < 1.7, "{}: Na2O ratio {}", a.label, m / a.melt[8]);
    }
}

fn falloon() -> Vec<&'static Anchor> {
    ANCHORS_1.iter().chain(ANCHORS_1_5.iter()).collect()
}

#[test]
fn falloon_anchors_are_ordered_closed_and_labelled() {
    for (set, p) in [(&ANCHORS_1[..], 1.0), (&ANCHORS_1_5[..], 1.5)] {
        for w in set.windows(2) {
            assert!(w[0].f < w[1].f, "{} then {}: F must ascend", w[0].label, w[1].label);
        }
        assert!(set.iter().all(|a| a.p_gpa == p), "one pressure per set");
    }
    // Table 1: MM-3 total (K2O not reported) and mg-number 0.905.
    assert!(near(MM3.iter().sum::<f64>(), 99.76, 1e-9));
    let (mg, fe) = (MM3[6] / Ox::MgO.molar_mass(), MM3[4] / Ox::FeO.molar_mass());
    assert!(near(mg / (mg + fe), 0.905, 5e-4), "mg-number {}", mg / (mg + fe));
    let order = [Mineral::Ol, Mineral::Opx, Mineral::Cpx, Mineral::Grt, Mineral::Sp];
    for a in falloon() {
        assert_eq!(a.bulk, MM3, "{}", a.label);
        let sx: f64 = a.modes.iter().map(|m| m.1).sum();
        assert!(near(sx, 1.0, 1e-12), "{} residue sums to {sx}", a.label);
        for k in 0..N_MIN {
            assert_eq!(a.modes[k].0, order[k], "{}", a.label);
            assert_eq!(a.minerals[k].0, order[k], "{}", a.label);
            let tot: f64 = a.minerals[k].1.iter().sum();
            if a.modes[k].1 > 0.0 {
                // The authors normalise each analysis to 100 wt% over the oxides
                // they report; MnO and the like are left blank in places.
                assert!((98.5..=101.0).contains(&tot), "{} {} total {tot}", a.label, a.modes[k].0.name());
            } else {
                assert_eq!(a.minerals[k].1, [0.0; N_PRIMARY], "{} {}", a.label, a.modes[k].0.name());
            }
            // No K2O is reported in any Falloon phase.
            assert_eq!(a.minerals[k].1[9], 0.0);
        }
        assert_eq!(a.modes[3].1, 0.0, "{}: no garnet at 1.0-1.5 GPa", a.label);
        assert_eq!(a.melt[9], 0.0);
        let mt: f64 = a.melt.iter().sum();
        assert!((99.7..=100.1).contains(&mt), "{} melt total {mt}", a.label);
    }
    // Spinel is in the residue of exactly these runs (Table 3 prints a spinel
    // mode and analysis); the others are olivine + pyroxene or olivine alone.
    let with_sp: Vec<&str> = falloon().into_iter().filter(|a| a.modes[4].1 > 0.0).map(|a| a.label).collect();
    assert_eq!(with_sp, ["T-4280", "T-4256", "T-4255", "T-4262", "T-4335"]);
}

/// D from the Falloon anchors' own data: hand checks, the cells the paper
/// leaves blank, and a cross-check of one run against the paper's second
/// printing of it (Table 5).
#[test]
fn falloon_anchor_d_values_and_the_unreported_cells() {
    let get = |l: &str| falloon().into_iter().find(|a| a.label == l).unwrap();
    // Hand check, T-4243 MgO: modes ol 0.592, opx 0.094 (Table 3, MB MM-3).
    let a = get("T-4243");
    let x = [0.592, 0.094].map(|v| v / 0.686);
    assert!(near(anchor_d(a)[6].unwrap(), (x[0] * 50.8 + x[1] * 33.79) / 16.23, 1e-12));
    // Hand check, T-4335 Cr2O3 (spinel holds most of it): ol 0.56 opx 0.21 sp 0.01.
    let a = get("T-4335");
    let x = [0.56, 0.21, 0.01].map(|v| v / 0.78);
    assert!(near(anchor_d(a)[3].unwrap(), (x[0] * 0.35 + x[1] * 1.55 + x[2] * 41.2) / 0.59, 1e-12));
    // K2O: not in MM-3, not in any phase, so D_K2O is undefined at every anchor.
    // Oxides the run does not report for every phase that holds them (MnO and
    // Na2O of T-4280; MnO of T-4256; TiO2, MnO, Na2O of T-4262) and the one
    // the glass leaves blank (MnO of T-4333) have no D there either; every
    // other D is defined.
    for a in falloon() {
        let skipped: &[usize] = match a.label {
            "T-4280" => &[5, 8],
            "T-4256" | "T-4333" => &[5],
            "T-4262" => &[1, 5, 8],
            _ => &[],
        };
        let d = anchor_d(a);
        assert!(d[9].is_none(), "{}", a.label);
        for i in 0..9 {
            assert_eq!(d[i].is_none(), skipped.contains(&i), "{} {}", a.label, OXP[i].name());
        }
    }
    // T-4255 is printed twice in the paper, in Table 3 and in Table 5; the
    // cells agree (olivine, opx, spinel, glass).
    let a = get("T-4255");
    assert_eq!((a.minerals[0].1[6], a.minerals[0].1[4], a.minerals[0].1[3]), (50.4, 7.6, 0.5));
    assert_eq!((a.minerals[1].1[6], a.minerals[1].1[7], a.minerals[1].1[2]), (33.3, 2.2, 2.5));
    assert_eq!((a.minerals[4].1[2], a.minerals[4].1[3], a.minerals[4].1[6]), (22.2, 50.1, 17.3));
    assert_eq!((a.melt[6], a.melt[7], a.melt[8], a.melt[3]), (15.7, 11.4, 0.94, 0.64));
    // T-4256's glass is printed again in Table 10 (SiO2 50.20, TiO2 0.59, Al2O3
    // 14.60, FeO 6.90, MgO 13.20, CaO 12.80, Na2O 1.12).
    let m = get("T-4256").melt;
    assert_eq!([m[0], m[1], m[2], m[4], m[6], m[7], m[8]], [50.2, 0.59, 14.6, 6.9, 13.2, 12.8, 1.12]);
}

/// The Falloon anchors, run backwards, as the Davis and Rodrigues ones are
/// above: own bulk (MM-3), own P and F, against the measured melt, with the
/// 1.0, 1.5 and 5 GPa sets (every anchor's P is a node, so its own set's D
/// applies exactly). The misfit is the data's own mass-balance closure, as
/// shown above; the bound is the same triangle bound and the backstop the same
/// 1.7 wt%. The largest closure residual here is T-4262's (SiO2 +0.57, CaO
/// -0.46 wt%: its MB MM-3 fractions total 0.986), which also lifts the raw sum
/// to 101.8 and so the renormalised SiO2 of its model melt 1.4 wt% under the
/// measured one.
#[test]
fn every_falloon_anchor_reproduces_its_own_melt_within_its_own_closure_error() {
    let sets = Sets::P1_P15_P5;
    let mut worst = (0.0f64, "", "");
    let mut max_closure = 0.0f64;
    println!();
    for a in falloon() {
        let src = to_oxides(&a.bulk);
        let model = batch_melt_with(&src, a.p_gpa, a.f, sets);
        let raw = batch_melt_raw_with(&src, a.p_gpa, a.f, sets);
        let s: f64 = raw.iter().sum();
        let rec = reconstructed_source(a);
        let res = mass_balance_residual(a);
        println!(
            "{}  P {} GPa  F {:.4}   raw sum {:.3}   measured melt sum {:.3}",
            a.label,
            a.p_gpa,
            a.f,
            s,
            a.melt.iter().sum::<f64>()
        );
        println!("  oxide    measured   model   misfit   closure resid (rec - bulk)   D");
        for (i, o) in OXP.iter().enumerate() {
            let m = model.get(*o);
            let miss = m - a.melt[i];
            let dtxt = match anchor_d(a)[i] {
                Some(d) => format!("{d:.4}"),
                None => "undefined (interpolated)".to_string(),
            };
            println!("  {:6} {:9.3} {:8.3} {:+8.3}   {:+8.3}   {}", o.name(), a.melt[i], m, miss, res[i], dtxt);
            if anchor_d(a)[i].is_some() {
                let want = a.melt[i] * a.bulk[i] / rec[i];
                assert!(near(raw[i], want, 1e-9 * want.max(1.0)), "{} {}", a.label, o.name());
                let tol = a.melt[i] * ((a.bulk[i] / rec[i] - 1.0).abs() * (100.0 / s) + (100.0 / s - 1.0).abs()) + 1e-6;
                assert!(miss.abs() <= tol, "{} {}: misfit {miss:+.3} > closure bound {tol:.3}", a.label, o.name());
                max_closure = max_closure.max(res[i].abs());
            }
            assert!(miss.abs() <= 1.7, "{} {}: misfit {miss:+.3} over the 1.7 wt% backstop", a.label, o.name());
            if miss.abs() > worst.0 {
                worst = (miss.abs(), a.label, o.name());
            }
        }
    }
    println!("\nworst absolute misfit {:.3} wt% ({} {}); largest closure residual {:.3} wt%", worst.0, worst.1, worst.2, max_closure);
    assert!(max_closure < 0.7);
}

/// Apply the 3 GPa D's to GKR-001 at F ~ 0.15 and set the result beside the
/// 5 GPa UHP42 melt (F = 0.1537). Different pressure and different bulk
/// mineralogy: printed for a look, not asserted.
#[test]
fn transfer_3_gpa_d_to_the_5_gpa_bulk_printed() {
    let u = &ANCHORS_5[1];
    let src = to_oxides(&GKR001);
    let m3 = batch_melt_with(&src, 3.0, u.f, true);
    let m5 = batch_melt_with(&src, 5.0, u.f, true);
    println!("\nGKR-001 at F = {} : 3 GPa D (KLB-1 anchors) vs 5 GPa D vs measured UHP42 melt (5 GPa)", u.f);
    println!("  oxide   GKR-001   model D(3 GPa)   model D(5 GPa)   UHP42 measured   3GPa-D minus measured");
    for (i, o) in OXP.iter().enumerate() {
        println!(
            "  {:6} {:8.2} {:12.3} {:15.3} {:15.3} {:+18.3}",
            o.name(),
            GKR001[i],
            m3.get(*o),
            m5.get(*o),
            u.melt[i],
            m3.get(*o) - u.melt[i]
        );
    }
    println!("  raw sums: 3 GPa D {:.3}, 5 GPa D {:.3}", batch_melt_raw_sum_with(&src, 3.0, u.f, true), batch_melt_raw_sum_with(&src, 5.0, u.f, true));
}

fn mcdonough_sun_pm() -> Oxides {
    // McDonough & Sun 1995 primitive mantle, as listed by the EarthRef GERM
    // database (source notes: mcdonough-sun1995.md); FeO is total iron;
    // P2O5 0.021 and NiO 0.25 are left out of the ten.
    Oxides::from_pairs(&[
        (Ox::SiO2, 45.0),
        (Ox::TiO2, 0.201),
        (Ox::Al2O3, 4.45),
        (Ox::Cr2O3, 0.384),
        (Ox::FeO, 8.05),
        (Ox::MnO, 0.135),
        (Ox::MgO, 37.8),
        (Ox::CaO, 3.55),
        (Ox::Na2O, 0.36),
        (Ox::K2O, 0.029),
    ])
}

fn herzberg_mauna_kea_batch() -> Oxides {
    // PRIMELT3 (Herzberg & Asimow 2015) sheet MKea, row 11, batch melt
    // (primary-melt.md section (d)); Fe2O3 and FeO are combined as total FeO
    // by `feo_total`; P2O5 0.2219 and NiO 0 are left out.
    Oxides::from_pairs(&[
        (Ox::SiO2, 46.0394),
        (Ox::TiO2, 1.9048),
        (Ox::Al2O3, 9.4174),
        (Ox::Cr2O3, 0.0),
        (Ox::Fe2O3, 0.8765),
        (Ox::FeO, 10.2801),
        (Ox::MnO, 0.1745),
        (Ox::MgO, 19.4409),
        (Ox::CaO, 9.4897),
        (Ox::Na2O, 1.6268),
        (Ox::K2O, 0.5280),
    ])
}

/// Hawaii: the primitive mantle melted to the Mauna Kea melt fraction at the
/// pressures PRIMELT3-P gives for its final melting (3.1-3.5 GPa), beside
/// Herzberg & Asimow's batch primary magma. Printed only; the source here is
/// fertile pyrolite, the lava's is a Hawaiian source, so TiO2, Na2O and K2O
/// will not match.
#[test]
fn hawaii_benchmark_against_primelt3_printed() {
    let src = mcdonough_sun_pm();
    let f = 0.16258;
    let h = herzberg_mauna_kea_batch();
    let hv = source_vector(&h);
    let hs: f64 = hv.iter().sum();
    let ms = [3.1, 3.3, 3.5].map(|p| batch_melt_with(&src, p, f, true));
    println!("\nMcDonough & Sun 1995 primitive mantle, F = {f}");
    println!("  oxide   source   P=3.1    P=3.3    P=3.5   | H&A batch (ten oxides /100)   (as printed, total FeO)");
    for (i, o) in OXP.iter().enumerate() {
        println!(
            "  {:6} {:7.3} {:8.3} {:8.3} {:8.3}   | {:12.3} {:18.3}",
            o.name(),
            source_vector(&src)[i],
            ms[0].get(*o),
            ms[1].get(*o),
            ms[2].get(*o),
            hv[i] * 100.0 / hs,
            hv[i]
        );
    }
    println!(
        "  raw sums (source ten oxides {:.3}): P=3.1 {:.3}, P=3.3 {:.3}, P=3.5 {:.3}; H&A ten-oxide total {:.3}",
        source_vector(&src).iter().sum::<f64>(),
        batch_melt_raw_sum_with(&src, 3.1, f, true),
        batch_melt_raw_sum_with(&src, 3.3, f, true),
        batch_melt_raw_sum_with(&src, 3.5, f, true),
        hs
    );
    let (d3, d5) = (bulk_d_with(3.0, f, true), bulk_d_with(5.0, f, true));
    println!("  D at F={f}: oxide  D(3 GPa)  D(5 GPa)");
    for (i, o) in OXP.iter().enumerate() {
        println!("    {:6} {:8.4} {:8.4}", o.name(), d3[i], d5[i]);
    }
    for m in &ms {
        assert!(near(m.total(), 100.0, 1e-9));
    }
}

/// The data say Na2O in the melt falls as F rises (1.20 -> 0.75 wt% across
/// the four KLB-1 runs, 0.45 -> 0.07 across the seven GKR-001 runs), and
/// this asserts that. Whether a FIXED source then gives a falling Na2O melt
/// depends on the interpolated D (the melt is C_0 / (D + F (1 - D)), and a D
/// that falls faster than F rises lifts it), which the data do not fix: so
/// the model's own curve is printed with every F interval where it rises;
/// only the end-to-end fall and a small cap on the rises are asserted.
#[test]
fn na2o_in_the_melt_falls_with_f_in_the_data_and_the_model_is_printed() {
    for a in [&ANCHORS_3[..], &ANCHORS_5[..]] {
        for w in a.windows(2) {
            assert!(w[1].melt[8] < w[0].melt[8], "the data: {} -> {}", w[0].label, w[1].label);
        }
    }
    let src = mcdonough_sun_pm();
    println!("\nNa2O (wt%) of the melt of the M&S primitive mantle, fixed source:");
    for p in [3.0, 3.5, 4.0, 4.5, 5.0] {
        let (f0, f1, n) = (0.06, 0.69, 630);
        let mut prev = f64::INFINITY;
        let mut rises: Vec<(f64, f64, f64)> = Vec::new(); // (F start, F end, rise)
        let mut line = String::new();
        for k in 0..=n {
            let f = f0 + (f1 - f0) * k as f64 / n as f64;
            let na = batch_melt_with(&src, p, f, true).get(Ox::Na2O);
            if na > prev + 1e-12 {
                match rises.last_mut() {
                    Some(r) if (r.1 - (f - (f1 - f0) / n as f64)).abs() < 1e-9 => {
                        r.1 = f;
                        r.2 += na - prev;
                    }
                    _ => rises.push((f - (f1 - f0) / n as f64, f, na - prev)),
                }
            }
            prev = na;
            if k % 105 == 0 {
                line += &format!("  F {f:.2}: {na:.3}");
            }
        }
        // The model curve falls end to end; its only rises are the small
        // kinks where cpx runs out and D falls faster than F climbs.
        assert!(prev < 0.5 * batch_melt_with(&src, p, f0, true).get(Ox::Na2O), "P {p}: Na2O does not fall end to end");
        assert!(rises.iter().map(|r| r.2).sum::<f64>() < 0.15, "P {p}: Na2O rises by more than the cpx-out kink");
        let r: Vec<String> = rises.iter().map(|r| format!("F {:.3}-{:.3} (+{:.3})", r.0, r.1, r.2)).collect();
        println!("  P {p} GPa:{line}   rises over: {}", if r.is_empty() { "none".to_string() } else { r.join(", ") });
    }
}


fn herzberg_mauna_kea_afm() -> Oxides {
    // PRIMELT3 (Herzberg & Asimow 2015) sheet MKea, row 15, accumulated
    // fractional melt (primary-melt.md section (d)); T_P 1526 C, F_AFM
    // 0.16255, final melting 3.1-3.5 GPa; P2O5 and NiO left out.
    Oxides::from_pairs(&[
        (Ox::SiO2, 46.1883),
        (Ox::TiO2, 1.9588),
        (Ox::Al2O3, 9.6889),
        (Ox::Cr2O3, 0.0),
        (Ox::Fe2O3, 0.9022),
        (Ox::FeO, 10.3422),
        (Ox::MnO, 0.1760),
        (Ox::MgO, 18.5362),
        (Ox::CaO, 9.7608),
        (Ox::Na2O, 1.6746),
        (Ox::K2O, 0.5435),
    ])
}

#[test]
fn pooled_melting_conserves_every_oxide() {
    let src = mcdonough_sun_pm();
    let r = crate::world::chem::melt::rise(1526.0, 0.0, 0.15, 8.0, 3.3, 0.002);
    let path: Vec<(f64, f64)> = r.path.iter().map(|s| (s.p, s.f)).collect();
    let pm = pooled_melt(&src, &path);
    let c0 = source_vector(&src);
    for i in 0..N_PRIMARY {
        let back = pm.f * pm.melt[i] + (1.0 - pm.f) * pm.residue[i];
        assert!((back - c0[i]).abs() < 1e-9 * c0[i].max(1.0), "{} off by {}", OXP[i].name(), back - c0[i]);
    }
}

#[test]
fn a_hawaiian_plume_pools_a_melt_like_mauna_keas_primary_magma() {
    // Primitive mantle (McDonough & Sun 1995) rising on Katz's isentrope at
    // Herzberg's T_P, melting from the onset to the final pressure, the melts
    // pooled; side by side with Herzberg's Mauna Kea accumulated-fractional
    // primary magma. Print first; the assertions below are on what the
    // model is built to get (MgO, FeO, SiO2, Al2O3, CaO); TiO2, Na2O, K2O
    // depend on the plume source's enrichment, which a primitive mantle
    // does not carry.
    let src = mcdonough_sun_pm();
    let hz = primary_vec(&herzberg_mauna_kea_afm());
    for tp in [1526.0, 1549.0] {
        for p_top in [3.1, 3.3, 3.5] {
            let r = crate::world::chem::melt::rise(tp, 0.0, 0.15, 8.0, p_top, 0.002);
            let path: Vec<(f64, f64)> = r.path.iter().map(|s| (s.p, s.f)).collect();
            let pm = pooled_melt(&src, &path);
            let m = primary_vec(&pm.melt_oxides());
            let mut line = format!("Tp {tp} top {p_top}: onset {:.2} F {:.3} |", r.p_onset.unwrap(), pm.f);
            for i in 0..N_PRIMARY {
                line += &format!(" {} {:.2}/{:.2}", OXP[i].name(), m[i], hz[i]);
            }
            println!("{line}");
        }
    }
    // Asserted, like for like (AFM at Herzberg's AFM T_P 1526 C, final
    // melting 3.3 GPa, the middle of his 3.1-3.5): the oxides the model is
    // built to get, within the bounds measured 11-24 (5 GPa D set; numbers
    // SiO2 45.26/46.34, Al2O3 9.01/9.72, FeO 12.33/11.19, MgO 17.30/18.60,
    // Na2O 1.70/1.68).
    // NOT asserted, known misses: CaO 12.6 vs 9.8 (the 5 GPa source GKR-001
    // is CaO-rich and D_Ca comes from its cpx; no open 3-4 GPa set to
    // check), and TiO2, K2O (a primitive mantle lacks the plume source's
    // enrichment). Step 1 is not done while CaO misses.
    // (11-24, later: these bounds were measured with the 5 GPa set alone. With
    // the Falloon 1.0 and 1.5 GPa sets in the default the MgO bound fails, and
    // the bounds are left as they were: see
    // `hawaii_before_and_after_the_falloon_sets_printed` for the whole table.)
    let r = crate::world::chem::melt::rise(1526.0, 0.0, 0.15, 8.0, 3.3, 0.002);
    let path: Vec<(f64, f64)> = r.path.iter().map(|s| (s.p, s.f)).collect();
    let m = primary_vec(&pooled_melt(&src, &path).melt_oxides());
    for (o, tol) in [(Ox::SiO2, 1.5), (Ox::Al2O3, 1.0), (Ox::FeO, 1.5), (Ox::MgO, 1.5), (Ox::Na2O, 0.3)] {
        let i = OXP.iter().position(|x| *x == o).unwrap();
        assert!((m[i] - hz[i]).abs() <= tol, "{}: model {:.2} vs Herzberg {:.2}", o.name(), m[i], hz[i]);
    }
}

fn primary_vec(o: &Oxides) -> [f64; N_PRIMARY] {
    let mut v = source_vector(o);
    let t: f64 = v.iter().sum();
    for x in v.iter_mut() {
        *x *= 100.0 / t;
    }
    v
}

#[test]
fn diagnostic_pooled_melt_on_the_5_gpa_set_alone() {
    // Diagnostic (prints only): the same rise with every step's D taken from
    // one pressure's anchor set alone (P forced to that set's pressure with
    // every set enabled, so the forced P is that set's node), to see how much
    // of the Hawaii misfit comes from which set (the Davis 3 GPa author flags
    // CaO high, FeO low; the Falloon sets are spinel lherzolite anchors).
    let src = mcdonough_sun_pm();
    let hz = primary_vec(&herzberg_mauna_kea_afm());
    let r = crate::world::chem::melt::rise(1549.0, 0.0, 0.15, 8.0, 3.3, 0.002);
    for forced in [1.0, 1.5, 3.0, 5.0] {
        let path: Vec<(f64, f64)> = r.path.iter().map(|s| (forced, s.f)).collect();
        let m = primary_vec(&pooled_melt_with(&src, &path, Sets::ALL).melt_oxides());
        let mut line = format!("D set {forced} GPa:");
        for i in 0..N_PRIMARY {
            line += &format!(" {} {:.2}/{:.2}", OXP[i].name(), m[i], hz[i]);
        }
        println!("{line}");
    }
}


fn mauna_kea_lava() -> Oxides {
    // Mauna Kea HSDP2 SR0684-8.95 (Stolper et al. 2004) as PRIMELT3's input
    // (primary-melt.md (d), sheet MKea row 4; FeO* = total iron); P2O5,
    // Cr2O3 0 and NiO 0 left out.
    Oxides::from_pairs(&[
        (Ox::SiO2, 48.3),
        (Ox::TiO2, 2.64),
        (Ox::Al2O3, 13.15),
        (Ox::FeO, 11.056),
        (Ox::MnO, 0.18),
        (Ox::MgO, 8.05),
        (Ox::CaO, 13.18),
        (Ox::Na2O, 2.28),
        (Ox::K2O, 0.74),
    ])
}

fn line(label: &str, v: &[f64; N_PRIMARY]) -> String {
    let mut s = format!("{label:>22}:");
    for i in 0..N_PRIMARY {
        s += &format!(" {} {:.2}", OXP[i].name(), v[i]);
    }
    s
}

#[test]
fn stripping_olivine_from_herzbergs_primary_gives_back_his_lava() {
    // The inverse of PRIMELT3: Herzberg added 31.009% olivine (as a share of
    // the lava; primary-melt.md (d) row 15 "% olivine added to lava") to
    // SR0684-8.95 to get the AFM primary. Removing olivine from that primary
    // down to the lava's 8.05 wt% MgO must give the lava back.
    let prim = source_vector(&herzberg_mauna_kea_afm());
    let fr = olivine_fractionate(&prim, 0.9, KD_OL, 8.05, 1e-4);
    let got = primary_vec(&to_oxides(&fr.melt));
    let want = primary_vec(&mauna_kea_lava());
    println!("{}", line("from Herzberg primary", &got));
    println!("{}", line("Mauna Kea lava", &want));
    println!("olivine removed {:.4} (PRIMELT 0.2367), Fo {:.4} -> {:.4} (PRIMELT liquidus Fo 0.91499)", fr.olivine, fr.fo_first, fr.fo_last);
    // Mass balance, oxide by oxide.
    let sum0: f64 = prim.iter().sum();
    let sum1: f64 = fr.melt.iter().sum();
    assert!((sum0 - sum1).abs() < 1e-9 * sum0);
    // PRIMELT uses Toplis's KD 0.2968 and full olivine; ours 0.30 and pure
    // Fo-Fa, so allow 0.4 wt% per oxide and 0.005 in Fo.
    // NOT asserted: the olivine amount. Measured 0.263 of the primary.
    // PRIMELT's "31.009 % olivine added to lava" read as a mass share of the
    // lava (0.2367 of the primary) would need olivine averaging 52.4 wt% MgO
    // by lever on its own rows, above pure Fo91.5's 50.5: the cell's
    // definition is not a plain mass share, and it was not resolved.
    assert!((fr.fo_first - 0.91499).abs() < 0.005, "Fo {:.4}", fr.fo_first);
    for i in 0..N_PRIMARY {
        assert!((got[i] - want[i]).abs() < 0.4, "{}: {:.2} vs {:.2}", OXP[i].name(), got[i], want[i]);
    }
}

#[test]
fn our_hawaiian_primary_fractionated_to_a_lava() {
    // Primitive mantle -> Katz rise at T_P 1526 to 3.3 GPa -> pooled melt ->
    // olivine off to 8.05 wt% MgO; printed beside Mauna Kea SR0684-8.95 and
    // Kilauea 1959 S-1 (8.08 MgO, Murata & Richter 1966 Table 1).
    let src = mcdonough_sun_pm();
    let r = crate::world::chem::melt::rise(1526.0, 0.0, 0.15, 8.0, 3.3, 0.002);
    let path: Vec<(f64, f64)> = r.path.iter().map(|s| (s.p, s.f)).collect();
    let pm = pooled_melt(&src, &path);
    let fr = olivine_fractionate(&pm.melt, 0.9, KD_OL, 8.05, 1e-4);
    let kil = Oxides::from_pairs(&[
        (Ox::SiO2, 49.91),
        (Ox::TiO2, 2.62),
        (Ox::Al2O3, 12.69),
        (Ox::Fe2O3, 2.56),
        (Ox::FeO, 8.86),
        (Ox::MnO, 0.17),
        (Ox::MgO, 8.08),
        (Ox::CaO, 11.92),
        (Ox::Na2O, 2.13),
        (Ox::K2O, 0.55),
    ]);
    println!("{}", line("model lava", &primary_vec(&to_oxides(&fr.melt))));
    println!("{}", line("Mauna Kea SR0684-8.95", &primary_vec(&mauna_kea_lava())));
    println!("{}", line("Kilauea 1959 S-1", &primary_vec(&kil)));
    println!("olivine removed {:.3}, Fo {:.4} -> {:.4}", fr.olivine, fr.fo_first, fr.fo_last);
}

/// The Hawaii benchmark's full ten-oxide table at T_P 1526 C, final melting
/// 3.3 GPa, before the Falloon sets (the 5 GPa set alone, the model as
/// measured 11-24) and after (1.0, 1.5 and 5 GPa, the default), beside
/// Herzberg's AFM primary magma. Printed, with the five oxides the Hawaii test
/// asserts marked pass or miss against the bounds it uses; the only
/// assertions here are that the "before" column is that earlier model and the
/// default is the "after" column.
#[test]
fn hawaii_before_and_after_the_falloon_sets_printed() {
    let src = mcdonough_sun_pm();
    let hz = primary_vec(&herzberg_mauna_kea_afm());
    let r = crate::world::chem::melt::rise(1526.0, 0.0, 0.15, 8.0, 3.3, 0.002);
    let path: Vec<(f64, f64)> = r.path.iter().map(|s| (s.p, s.f)).collect();
    let variants = [("5 GPa alone (before)", Sets::P5), ("1.0+1.5+5 GPa (after)", Sets::P1_P15_P5), ("all four sets", Sets::ALL)];
    let pools: Vec<Pooled> = variants.iter().map(|(_, s)| pooled_melt_with(&src, &path, *s)).collect();
    let ms: Vec<[f64; N_PRIMARY]> = pools.iter().map(|p| primary_vec(&p.melt_oxides())).collect();
    let bounds = [(Ox::SiO2, 1.5), (Ox::Al2O3, 1.0), (Ox::FeO, 1.5), (Ox::MgO, 1.5), (Ox::Na2O, 0.3)];
    println!("\nT_P 1526 C, top 3.3 GPa, onset {:.2} GPa; pooled F {:.4} / {:.4} / {:.4}", r.p_onset.unwrap(), pools[0].f, pools[1].f, pools[2].f);
    println!("  oxide   {:>22} {:>22} {:>22}   Herzberg   after-before   after-Herzberg   (asserted bound)", variants[0].0, variants[1].0, variants[2].0);
    for (i, o) in OXP.iter().enumerate() {
        let b = bounds.iter().find(|b| b.0 == *o).map(|b| {
            let verdict = if (ms[1][i] - hz[i]).abs() <= b.1 { "within" } else { "MISS" };
            format!("+-{} {verdict} (before: {})", b.1, if (ms[0][i] - hz[i]).abs() <= b.1 { "within" } else { "MISS" })
        });
        println!(
            "  {:6} {:22.2} {:22.2} {:22.2} {:10.2} {:+12.2} {:+14.2}   {}",
            o.name(),
            ms[0][i],
            ms[1][i],
            ms[2][i],
            hz[i],
            ms[1][i] - ms[0][i],
            ms[1][i] - hz[i],
            b.unwrap_or_else(|| "not asserted".to_string())
        );
    }
    // The olivine-fractionated lava, as in `our_hawaiian_primary_fractionated_to_a_lava`.
    for (k, (label, _)) in variants.iter().enumerate() {
        let fr = olivine_fractionate(&pools[k].melt, 0.9, KD_OL, 8.05, 1e-4);
        println!("{}", line(&format!("lava, {label}"), &primary_vec(&to_oxides(&fr.melt))));
    }
    println!("{}", line("Mauna Kea SR0684-8.95", &primary_vec(&mauna_kea_lava())));
    // Before = the model of 11-24 (numbers printed by the Hawaii test then).
    for (o, want) in [(Ox::SiO2, 45.26), (Ox::Al2O3, 9.01), (Ox::FeO, 12.33), (Ox::MgO, 17.30), (Ox::CaO, 12.56), (Ox::Na2O, 1.70)] {
        let i = OXP.iter().position(|x| *x == o).unwrap();
        assert!(near(ms[0][i], want, 0.006), "{}: {:.3} vs {want}", o.name(), ms[0][i]);
    }
    let dflt = primary_vec(&pooled_melt(&src, &path).melt_oxides());
    assert_eq!(dflt, ms[1]);
}

#[test]
fn the_experiments_themselves_sit_above_herzbergs_cao_envelope() {
    // Herzberg & Asimow's bounds on accumulated-fractional primary melts of
    // fertile peridotite (PRIMELT3 workbook cell M13; H&A 2008 eqs. A1, 9-11;
    // primary-melt.md): CaO <= 1.095 + 0.154 MgO + 116.58 / MgO, and
    // CaO >= 11.436 - 0.104 MgO for MgO <= 20.6. Prints where each measured
    // anchor melt and our Hawaii pooled melt fall. Finding 11-24: the 3 and
    // 5 GPa measured melts lie ABOVE the upper bound, so the Hawaii CaO miss
    // (model 12.6 vs Herzberg 9.8) is a disagreement between the readable
    // experiments and Herzberg's KR4003-based calibration (Walter 1998, not
    // readable), not a defect of the D model, which reproduces its anchors.
    let upper = |mgo: f64| 1.095 + 0.154 * mgo + 116.58 / mgo;
    let lower = |mgo: f64| 11.436 - 0.104 * mgo;
    let (img, ica) = (6, 7);
    let mut above = 0;
    let mut n = 0;
    for a in ANCHORS_3.iter().chain(ANCHORS_5.iter()) {
        let (m, c) = (a.melt[img], a.melt[ica]);
        if m > 20.6 {
            continue;
        }
        n += 1;
        if c > upper(m) {
            above += 1;
        }
        println!("{:>6} {:.1} GPa F {:.3}: MgO {:.2} CaO {:.2}  envelope {:.2}..{:.2}", a.label, a.p_gpa, a.f, m, c, lower(m), upper(m));
    }
    println!("{above} of {n} measured 3-5 GPa melts lie above the upper bound");
    assert!(above * 2 > n, "the finding no longer holds; revisit the CaO note");
}


#[test]
fn a_melted_mantle_parcel_keeps_every_atom() {
    // One cubic kilometre of primitive mantle at 3300 kg/m3 (Katz Table 2
    // rho_s) rises on the Hawaiian path; the melt and the residue, as whole
    // moles, add back to the source exactly (Book::same), the residue holds
    // no negative element, and the residue's oxides match `pooled_melt`'s
    // residue array to rounding.
    use crate::world::chem::layer::{Book, Layer, Origin};
    let src = mcdonough_sun_pm();
    let r = crate::world::chem::melt::rise(1526.0, 0.0, 0.15, 8.0, 3.3, 0.002);
    let path: Vec<(f64, f64)> = r.path.iter().map(|s| (s.p, s.f)).collect();
    let mass_g = 1e9 * 3300.0 * 1000.0; // 1 km3
    let (s, m, res) = melt_parcel(&src, mass_g, &path);
    assert!(res.el.iter().all(|&v| v >= 0));
    let mut a = Layer::new(Origin::Residual, 0);
    a.add_glass(&s).unwrap();
    let mut melt_l = Layer::new(Origin::Intruded, 0);
    melt_l.add_glass(&m).unwrap();
    let mut res_l = Layer::new(Origin::Residual, 0);
    res_l.add_glass(&res).unwrap();
    let before = Book::of(&[a]).unwrap();
    let after = Book::of(&[melt_l, res_l]).unwrap();
    assert_eq!(before.same(&after), Ok(()));
    // The residue's MgO share against pooled_melt's residue array.
    let pm = pooled_melt(&src, &path);
    // Residue wt% from its own moles over the ten oxides (each cation as its
    // oxide), against the pooled residue array normalised the same way.
    use crate::world::matter::El;
    let els = [El::Si, El::Ti, El::Al, El::Cr, El::Fe, El::Mn, El::Mg, El::Ca, El::Na, El::K];
    let mut ox_mass = [0.0; N_PRIMARY];
    for (i, o) in OXP.iter().enumerate() {
        let (cat, _) = o.cations_oxygens();
        ox_mass[i] = res.el[els[i] as usize] as f64 / cat as f64 * o.molar_mass();
    }
    let tot: f64 = ox_mass.iter().sum();
    let mg_res_wt = ox_mass[6] * 100.0 / tot;
    let want = pm.residue[6] * 100.0 / pm.residue.iter().sum::<f64>();
    println!("melt fraction {:.4}; residue MgO {:.3} wt% vs pooled residue {:.3}", pm.f, mg_res_wt, want);
    // The two differ by the D sets' closure: `pooled_melt`'s raw melt sums
    // to F x (raw total) not F x 100, and the whole-mole split rescales the
    // melt to its true mass F (the residue takes the rest). Measured 11-24:
    // MgO 40.765 vs 40.839 (0.07 wt%) at a raw-sum deviation of a few %.
    // The book above is the exact check; this one bounds the closure effect.
    assert!((mg_res_wt - want).abs() < 0.2);
}

// ---------------------------------------------------------------------------
// Low-F (near-solidus) anchors: `ANCHORS_1_5_NS` (Falloon et al. 1999) and
// `ANCHORS_3_NS` (Davis et al. 2013), see "Low-F anchors" in the module notes.
// ---------------------------------------------------------------------------

fn low_f() -> Vec<&'static Anchor> {
    ANCHORS_1_5_NS.iter().chain(ANCHORS_3_NS.iter()).collect()
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// Gauss-Jordan with partial pivoting; `None` if singular.
fn solve_normal(a: &[Vec<f64>], b: &[f64]) -> Option<Vec<f64>> {
    let n = a.len();
    let mut m: Vec<Vec<f64>> = a.iter().zip(b).map(|(r, v)| r.iter().copied().chain([*v]).collect()).collect();
    for c in 0..n {
        let p = (c..n).max_by(|&i, &j| m[i][c].abs().partial_cmp(&m[j][c].abs()).unwrap()).unwrap();
        m.swap(c, p);
        if m[c][c].abs() < 1e-14 {
            return None;
        }
        for r in 0..n {
            if r != c {
                let f = m[r][c] / m[c][c];
                for k in c..=n {
                    let t = m[c][k];
                    m[r][k] -= f * t;
                }
            }
        }
    }
    Some((0..n).map(|i| m[i][n] / m[i][i]).collect())
}

/// Non-negative least squares by subset enumeration (at most five unknowns
/// here): min |y - sum_j x_j cols[j]|^2, x >= 0, unweighted. Returns (x, rss).
fn nnls(cols: &[Vec<f64>], y: &[f64]) -> (Vec<f64>, f64) {
    let n = cols.len();
    let mut best: Option<(Vec<f64>, f64)> = None;
    for mask in 1u32..(1 << n) {
        let idx: Vec<usize> = (0..n).filter(|j| mask >> j & 1 == 1).collect();
        let a: Vec<Vec<f64>> = idx.iter().map(|&p| idx.iter().map(|&q| dot(&cols[p], &cols[q])).collect()).collect();
        let b: Vec<f64> = idx.iter().map(|&p| dot(&cols[p], y)).collect();
        let Some(x) = solve_normal(&a, &b) else { continue };
        if x.iter().any(|v| *v < -1e-12) {
            continue;
        }
        let mut full = vec![0.0; n];
        for (j, v) in idx.iter().zip(&x) {
            full[*j] = *v;
        }
        let rss: f64 = (0..y.len()).map(|i| (y[i] - (0..n).map(|j| full[j] * cols[j][i]).sum::<f64>()).powi(2)).sum();
        if best.as_ref().map_or(true, |b| rss < b.1 - 1e-15) {
            best = Some((full, rss));
        }
    }
    best.unwrap()
}

/// The module notes' mass balance for one anchor: F and the analysed minerals'
/// weight fractions x_j >= 0 minimising, over the oxide rows `rows` plus the
/// closure row (100 per unit of F + sum x_j, target 100), the unweighted sum
/// of squares of bulk - F melt - sum x_j mineral_j. `cap_tio2`: F may not
/// exceed bulk TiO2 / melt TiO2; when the free fit does, F is fixed there and
/// the minerals refitted. Returns (F, [(mineral, x_j)], residual per row incl.
/// closure).
fn mass_balance_fit(a: &Anchor, rows: &[usize], cap_tio2: bool) -> (f64, Vec<(Mineral, f64)>, Vec<f64>) {
    let minerals: Vec<&(Mineral, [f64; N_PRIMARY])> = a.minerals.iter().filter(|m| m.1 != [0.0; N_PRIMARY]).collect();
    let col = |v: &[f64; N_PRIMARY]| -> Vec<f64> { rows.iter().map(|&i| v[i]).chain([100.0]).collect() };
    let y: Vec<f64> = rows.iter().map(|&i| a.bulk[i]).chain([100.0]).collect();
    let mut cols = vec![col(&a.melt)];
    cols.extend(minerals.iter().map(|m| col(&m.1)));
    let (mut x, _) = nnls(&cols, &y);
    let ceiling = a.bulk[1] / a.melt[1];
    if cap_tio2 && x[0] > ceiling {
        let f = ceiling;
        let y2: Vec<f64> = y.iter().zip(&cols[0]).map(|(yy, c)| yy - f * c).collect();
        let (x2, _) = nnls(&cols[1..], &y2);
        x = std::iter::once(f).chain(x2).collect();
    }
    let res: Vec<f64> = (0..y.len()).map(|i| y[i] - (0..cols.len()).map(|j| x[j] * cols[j][i]).sum::<f64>()).collect();
    (x[0], minerals.iter().map(|m| m.0).zip(x[1..].iter().copied()).collect(), res)
}

#[test]
fn low_f_anchors_are_ordered_closed_and_labelled() {
    for (low, main, p) in [(&ANCHORS_1_5_NS[..], &ANCHORS_1_5[..], 1.5), (&ANCHORS_3_NS[..], &ANCHORS_3[..], 3.0)] {
        for w in low.windows(2) {
            assert!(w[0].f < w[1].f, "{} then {}: F must ascend", w[0].label, w[1].label);
        }
        // They are the low-F end of their set: all below its first run.
        assert!(low.last().unwrap().f < main[0].f, "{} must lie below {}", low.last().unwrap().label, main[0].label);
        assert!(low.iter().all(|a| a.p_gpa == p), "one pressure per set");
        for a in low {
            assert!(main.iter().all(|m| m.label != a.label), "{} is in the main set too", a.label);
            let sx: f64 = a.modes.iter().map(|m| m.1).sum();
            assert!(near(sx, 1.0, 1e-12), "{} residue sums to {sx}", a.label);
            for k in 0..N_MIN {
                let tot: f64 = a.minerals[k].1.iter().sum();
                if a.modes[k].1 > 0.0 {
                    assert!((98.5..=101.0).contains(&tot), "{} {} total {tot}", a.label, a.modes[k].0.name());
                } else {
                    assert_eq!(a.minerals[k].1, [0.0; N_PRIMARY], "{} {}", a.label, a.modes[k].0.name());
                }
            }
            // The point of the anchor: a lherzolite residue with its cpx.
            assert!(a.modes[1].1 >= 0.05 && a.modes[2].1 >= 0.12, "{}: opx {:.3} cpx {:.3}", a.label, a.modes[1].1, a.modes[2].1);
            assert!(a.f > 0.0 && a.f < main[0].f);
        }
    }
    // Falloon's glass analyses are normalised to 100 (99.7-100.1 as in the
    // main sets); Davis's are printed unnormalised, totals 96.4-99.5 in the
    // six (peridotite-melts.md section 2, notes).
    for a in &ANCHORS_1_5_NS {
        let mt: f64 = a.melt.iter().sum();
        assert!((99.7..=100.1).contains(&mt), "{} melt total {mt}", a.label);
        assert_eq!(a.bulk, MM3);
        assert_eq!(a.melt[9], 0.0);
    }
    for a in &ANCHORS_3_NS {
        let mt: f64 = a.melt.iter().sum();
        assert!((96.0..=100.0).contains(&mt), "{} melt total {mt}", a.label);
        assert_eq!(a.bulk, KLB1OX2);
        assert!(a.melt[9] > 1.0, "{}: K2O {}", a.label, a.melt[9]);
    }
    assert!(near(KLB1OX2.iter().sum::<f64>(), 100.00, 1e-9)); // Davis 2013 Table 1 total
    // The 1.5 GPa set's first run holds almost no cpx; every low-F anchor
    // holds 13 % or more: the gap this extension fills.
    assert!(ANCHORS_1_5[0].modes[2].1 < 0.01);
    assert!(ANCHORS_1_5_NS.iter().all(|a| a.modes[2].1 > 0.12));
}

/// Every entered F and residue is the least-squares mass balance of the
/// module notes, redone here from the entered cells; its residuals are
/// printed and screened.
#[test]
fn low_f_fits_are_the_least_squares_mass_balance() {
    let nine: Vec<usize> = (0..9).collect(); // SiO2 .. Na2O (Falloon reports no K2O)
    let no_feo: Vec<usize> = (0..N_PRIMARY).filter(|&i| i != 4).collect(); // Davis: iron is lost to the Pt capsule
    println!();
    for a in low_f() {
        let davis = a.p_gpa == 3.0;
        let (rows, cap) = if davis { (&no_feo, true) } else { (&nine, false) };
        let (f, x, res) = mass_balance_fit(a, rows, cap);
        let sx: f64 = x.iter().map(|m| m.1).sum();
        println!(
            "{}  fitted F {:.4} (entered {:.4})  F + sum x {:.4}   {}",
            a.label,
            f,
            a.f,
            f + sx,
            x.iter().map(|m| format!("{} {:.4}", m.0.name(), m.1)).collect::<Vec<_>>().join("  ")
        );
        // The entered numbers are the fit, to the 4 decimals they are printed with.
        assert!(near(f, a.f, 2e-4), "{}: F {f} vs entered {}", a.label, a.f);
        for (m, v) in &x {
            let k = a.modes.iter().position(|e| e.0 == *m).unwrap();
            assert!(near(v / sx, a.modes[k].1, 5e-4), "{} {}: mode {:.4} vs entered {:.4}", a.label, m.name(), v / sx, a.modes[k].1);
        }
        for k in 0..N_MIN {
            if a.modes[k].1 == 0.0 {
                assert!(!x.iter().any(|m| m.0 == a.modes[k].0 && m.1 > 1e-3), "{}: a mineral fitted but entered as 0", a.label);
            }
        }
        // The data's own closure. Oxide residuals bulk - fit (the last entry
        // is the closure row, in wt% units).
        let worst = res[..rows.len()].iter().fold(0.0f64, |m, v| m.max(v.abs()));
        let line: Vec<String> = rows.iter().zip(&res).map(|(&i, v)| format!("{} {:+.2}", OXP[i].name(), v)).collect();
        println!("      residual: {}   closure row {:+.2}   largest {:.2}", line.join(" "), res[rows.len()], worst);
        if davis {
            // all ten oxides (FeO included, not fitted) inside the backstop of
            // the main sets' closure test (1.7 wt%); nine fitted inside 0.77,
            // the worst accepted Davis 2011 anchor (A593 SiO2 -0.766).
            let rec = |i: usize| -> f64 {
                f * a.melt[i] + x.iter().map(|(m, v)| v * a.minerals.iter().find(|e| e.0 == *m).unwrap().1[i]).sum::<f64>()
            };
            let feo = a.bulk[4] - rec(4);
            println!("      FeO not fitted: bulk - reconstruction {feo:+.2}");
            assert!(feo.abs() < 1.7, "{} FeO {feo}", a.label);
            assert!(worst < 0.77, "{} worst fitted residual {worst}", a.label);
            // F no larger than what the melt's TiO2 allows the bulk.
            assert!(f <= a.bulk[1] / a.melt[1] + 1e-12);
        } else {
            assert!(worst < 0.7, "{} worst residual {worst}", a.label);
        }
    }
    // The method on a run the paper prints its own mass balance for: T-4332's
    // MB MM-3 is F 0.01(4), ol/opx/cpx/sp 0.51/0.31/0.16/0.013.
    let a = &ANCHORS_1_5_NS[0];
    assert_eq!(a.label, "T-4332");
    assert!(near(a.f, 0.01, 0.002));
    for (k, want) in [0.51, 0.31, 0.16, 0.0, 0.013].iter().enumerate() {
        if k != 3 {
            assert!(near(a.modes[k].1, *want, 0.01), "T-4332 {} {} vs printed {}", a.modes[k].0.name(), a.modes[k].1, want);
        }
    }
}

#[test]
fn low_f_anchor_d_values_and_the_unreported_cells() {
    // Hand check, T-4332 CaO: modes ol/opx/cpx/sp 0.5102/0.303/0.1636/0.0131.
    let a = &ANCHORS_1_5_NS[0];
    let s = 0.5102 + 0.303 + 0.1636 + 0.0131;
    let cs = (0.5102 * 0.36 + 0.303 * 2.6 + 0.1636 * 15.19 + 0.0131 * 0.09) / s;
    assert!(near(anchor_d(a)[7].unwrap(), cs / 12.17, 5e-4), "{} vs {}", anchor_d(a)[7].unwrap(), cs / 12.17);
    // The cells each run leaves out: K2O is in no Falloon phase; T-4271 and
    // T-4293 print no MnO anywhere (glass 0: D undefined) and no opx Na2O
    // (flagged); T-4293's glass has no Cr2O3.
    let want_none: [(&str, &[usize]); 3] = [("T-4332", &[9]), ("T-4271", &[5, 8, 9]), ("T-4293", &[3, 5, 8, 9])];
    for (l, none) in want_none {
        let a = ANCHORS_1_5_NS.iter().find(|a| a.label == l).unwrap();
        let d = anchor_d(a);
        for i in 0..N_PRIMARY {
            assert_eq!(d[i].is_none(), none.contains(&i), "{l} {}", OXP[i].name());
        }
    }
    // Davis 2013 prints K2O for every phase and its melt: all ten D's defined.
    for a in &ANCHORS_3_NS {
        assert!(anchor_d(a).iter().all(|d| d.is_some()), "{}", a.label);
        // K2O: in the melt at 1.1-1.7 wt%, in the minerals at the probe's floor.
        assert!(anchor_d(a)[9].unwrap() < 0.02, "{} D_K2O {}", a.label, anchor_d(a)[9].unwrap());
    }
}

/// Each low-F anchor, run backwards, as the main sets' tests do: own bulk,
/// own P and F, with every set and the low-F anchors on, against its own
/// measured melt, within the data's closure (raw model = measured melt x
/// bulk / reconstruction, exactly).
#[test]
fn every_low_f_anchor_reproduces_its_own_melt_within_its_own_closure_error() {
    println!();
    for a in low_f() {
        let sets = Sets::ALL;
        assert!(sets.low_f);
        let src = to_oxides(&a.bulk);
        let model = batch_melt_with(&src, a.p_gpa, a.f, sets);
        let raw = batch_melt_raw_with(&src, a.p_gpa, a.f, sets);
        let s: f64 = raw.iter().sum();
        let rec = reconstructed_source(a);
        let res = mass_balance_residual(a);
        println!("{}  P {} GPa  F {:.4}   raw sum {:.3}   measured melt sum {:.3}", a.label, a.p_gpa, a.f, s, a.melt.iter().sum::<f64>());
        println!("  oxide    measured   model   misfit   closure resid (rec - bulk)   D");
        for (i, o) in OXP.iter().enumerate() {
            let m = model.get(*o);
            let miss = m - a.melt[i];
            let d = anchor_d(a)[i];
            println!(
                "  {:6} {:9.3} {:8.3} {:+8.3}   {:+8.3}   {}",
                o.name(),
                a.melt[i],
                m,
                miss,
                res[i],
                d.map_or("undefined (interpolated)".to_string(), |d| format!("{d:.4}"))
            );
            if d.is_some() {
                let want = a.melt[i] * a.bulk[i] / rec[i];
                assert!(near(raw[i], want, 1e-9 * want.max(1.0)), "{} {}", a.label, o.name());
                let tol = a.melt[i] * ((a.bulk[i] / rec[i] - 1.0).abs() * (100.0 / s) + (100.0 / s - 1.0).abs()) + 1e-6;
                assert!(miss.abs() <= tol, "{} {}: misfit {miss:+.3} > closure bound {tol:.3}", a.label, o.name());
            }
        }
        // The residual here is the renormalised residue's, F + sum x = 1;
        // the main sets' backstop of 1.7 wt% applies.
        assert!(res.iter().all(|r| r.abs() < 1.7), "{}", a.label);
    }
}

/// What the low-F anchors do to D and to the default: the cpx back in the low-F
/// residue at 1.5 GPa, nothing at F >= the main set's first run except the
/// three oxides that run leaves undefined, and nothing at all for a plume
/// (every plume step is deeper than GARNET_FROM, so the spinel sets and
/// their extension carry no weight).
#[test]
fn low_f_anchors_put_cpx_back_in_the_low_f_residue_and_leave_the_plume_alone() {
    let on = Sets::P1_P15_P5;
    let off = Sets::P1_P15_P5_NO_LOW_F;
    assert!(on.low_f && !off.low_f);
    assert_eq!(Sets::DEFAULT, on);
    assert_eq!((Sets { low_f: false, ..on }), off);
    let ca = 7;
    let (d_on, d_off) = (bulk_d_with(1.5, 0.01, on)[ca], bulk_d_with(1.5, 0.01, off)[ca]);
    println!("\nD_CaO at 1.5 GPa, F 0.01: {d_off:.4} without, {d_on:.4} with the low-F anchors");
    assert!(d_on > 2.5 * d_off, "{d_on} vs {d_off}");
    // At F = 0.2, above the 1.5 GPa set's first run, only the oxides T-4262
    // leaves undefined move (D is then interpolated from the low-F anchor
    // instead of held at T-4335's): this is why the existing assertion
    // `bulk_d_interpolates_in_p_within_each_facies_and_blends_between`, which
    // compares the 1.5 GPa node with and without the low-F anchors at F 0.2,
    // no longer holds for TiO2.
    let (a, b) = (bulk_d_with(1.5, 0.2, on), bulk_d_with(1.5, 0.2, off));
    let moved: Vec<&str> = (0..N_PRIMARY).filter(|&i| a[i] != b[i]).map(|i| OXP[i].name()).collect();
    println!("oxides whose D at 1.5 GPa, F 0.2 differs with the low-F anchors: {moved:?}");
    assert_eq!(moved, ["TiO2", "MnO", "Na2O"]);
    // Higher F, higher pressure: not touched.
    for (p, f) in [(1.5, 0.3), (1.0, 0.05), (5.0, 0.05), (4.0, 0.2)] {
        assert_eq!(bulk_d_with(p, f, on), bulk_d_with(p, f, off), "P {p} F {f}");
    }
    // The 3 GPa node's extension is only on with the Davis set on.
    assert_ne!(bulk_d_with(3.0, 0.03, Sets::ALL), bulk_d_with(3.0, 0.03, Sets::ALL_NO_LOW_F));
    // The Hawaii plume (T_P 1526 C, 3.3 GPa): bit-identical.
    let src = mcdonough_sun_pm();
    let r = crate::world::chem::melt::rise(1526.0, 0.0, 0.15, 8.0, 3.3, 0.002);
    let path: Vec<(f64, f64)> = r.path.iter().map(|s| (s.p, s.f)).collect();
    assert!(path.iter().all(|p| p.0 >= 3.3 - 1e-9));
    assert_eq!(pooled_melt_with(&src, &path, on), pooled_melt_with(&src, &path, off));
}

/// The Hawaii plume and a ridge-like column, with and without the low-F
/// anchors, with the default sets and with every set (the Davis 2011 set on):
/// the case for `USE_3GPA_SET`. Printed.
#[test]
fn low_f_anchors_before_and_after_printed() {
    let src = mcdonough_sun_pm();
    let hz = primary_vec(&herzberg_mauna_kea_afm());
    let r = crate::world::chem::melt::rise(1526.0, 0.0, 0.15, 8.0, 3.3, 0.002);
    let plume: Vec<(f64, f64)> = r.path.iter().map(|s| (s.p, s.f)).collect();
    // A ridge-like column: from the onset at 2.8 GPa to 0.1 GPa, F rising
    // linearly to 0.19 (ridge.rs: F at the base of a 7 km crust 0.186).
    let n = 280;
    let ridge: Vec<(f64, f64)> = (0..=n).map(|k| (2.8 - 2.7 * k as f64 / n as f64, 0.19 * k as f64 / n as f64)).collect();
    let variants = [
        ("default, before", Sets::P1_P15_P5_NO_LOW_F),
        ("default, after", Sets::P1_P15_P5),
        ("all four, before", Sets::ALL_NO_LOW_F),
        ("all four, after", Sets::ALL),
    ];
    for (name, path) in [("Hawaii plume, T_P 1526 C, top 3.3 GPa, vs Herzberg AFM", &plume), ("ridge-like column 2.8 -> 0.1 GPa, F -> 0.19, primitive mantle (the ridge benchmark with its MORB means is in ridge.rs)", &ridge)] {
        println!("\n{name}");
        let ms: Vec<[f64; N_PRIMARY]> = variants.iter().map(|(_, s)| primary_vec(&pooled_melt_with(&src, path, *s).melt_oxides())).collect();
        let plume_table = std::ptr::eq(path, &plume);
        println!("  oxide {:>18} {:>18} {:>18} {:>18}{}", variants[0].0, variants[1].0, variants[2].0, variants[3].0, if plume_table { "   Herzberg" } else { "" });
        for (i, o) in OXP.iter().enumerate() {
            let refv = if plume_table { format!(" {:9.2}", hz[i]) } else { String::new() };
            println!("  {:6} {:17.2} {:18.2} {:18.2} {:18.2}{}", o.name(), ms[0][i], ms[1][i], ms[2][i], ms[3][i], refv);
        }
    }
}

// ---------------------------------------------------------------------------
// Trace elements (11-26): the residues' modes carry them into the melt
// ---------------------------------------------------------------------------

mod traces {
    use super::*;
    use crate::world::chem::phase::atomic_weight;
    use crate::world::chem::trace::TRACE_ELS;
    use crate::world::matter::{El, ELS, N_EL, N_MAJOR};

    /// McDonough & Sun 1995 primitive mantle, ppm by weight (as `mantle__tests`).
    const MS95_PPM: [(El, f64); 12] = [
        (El::Li, 1.6),
        (El::Be, 0.068),
        (El::B, 0.3),
        (El::F, 25.0),
        (El::Co, 105.0),
        (El::Cu, 30.0),
        (El::Zn, 55.0),
        (El::Zr, 10.5),
        (El::Ag, 0.008),
        (El::Sn, 0.13),
        (El::Au, 0.001),
        (El::Pb, 0.150),
    ];

    fn hawaii_path() -> Vec<(f64, f64)> {
        let r = crate::world::chem::melt::rise(1526.0, 0.0, 0.15, 8.0, 3.3, 0.002);
        r.path.iter().map(|s| (s.p, s.f)).collect()
    }

    fn col(e: El) -> usize {
        TRACE_ELS.iter().position(|x| *x == e).unwrap()
    }

    #[test]
    fn the_garnet_of_each_anchor_has_its_own_grossular_fraction() {
        // The one variable of the garnet's Li, B and Zr D's (van Westrenen et al.: 0.13-0.91 for
        // Li and Zr, 0.16-0.18 for B; None outside), from the run's own garnet analysis.
        println!("garnet X site (Ca / (Ca+Mg+Fe+Mn), mol) of the anchors that hold garnet, and its Li, B, Zr bulk-D share:");
        let mut n = 0;
        for a in ANCHORS_3.iter().chain(ANCHORS_5.iter()).chain(ANCHORS_3_NS.iter()) {
            let k = 3;
            assert_eq!(a.modes[k].0, Mineral::Grt);
            if a.modes[k].1 <= 0.0 {
                continue;
            }
            let an = &a.minerals[k].1;
            let mol = |o: Ox, i: usize| an[i].max(0.0) / o.molar_mass();
            let (fe, mn, mg, ca) = (mol(Ox::FeO, 4), mol(Ox::MnO, 5), mol(Ox::MgO, 6), mol(Ox::CaO, 7));
            let x_gr = ca / (fe + mn + mg + ca);
            let d = anchor_trace_d(a);
            println!("  {:>6} {:.1} GPa F {:.3}: grt mode {:.3}, x_gr {:.3}; bulk D Li {:.4} B {:.4} Zr {:.4}", a.label, a.p_gpa, a.f, a.modes[k].1, x_gr, d[col(El::Li)], d[col(El::B)], d[col(El::Zr)]);
            assert!(x_gr > 0.02 && x_gr < 0.5, "{}: x_gr {x_gr}", a.label);
            n += 1;
        }
        assert!(n >= 5, "garnet anchors: {n}");
    }

    #[test]
    fn the_bulk_d_of_the_traces_by_facies() {
        let table = TraceTable::new(Sets::DEFAULT);
        println!("bulk D (solid/melt, by mode-weighted mineral D's), default sets; the oxides' Cr2O3 beside the trace path's Cr:");
        print!("   P GPa    F  ");
        for e in TRACE_ELS.iter() {
            print!("{:>8}", e.sign());
        }
        println!("  | Cr2O3 (oxides)");
        for p in [1.0, 1.5, 2.0, 3.0, 3.3, 5.0] {
            for f in [0.03, 0.10, 0.20] {
                let d = table.d(p, f);
                print!("   {p:>5.1} {f:>5.2} ");
                for v in d {
                    print!("{v:>8.3}");
                }
                println!("  | {:.3}", bulk_d(p, f)[3]);
                for (j, v) in d.iter().enumerate() {
                    assert!(v.is_finite() && *v >= 0.0, "{:?}: {v}", TRACE_ELS[j]);
                }
                // No mineral has a sourced D for F: perfectly incompatible, flagged; Co is held by olivine
                // and spinel, so it is not.
                assert_eq!(d[col(El::F)], 0.0);
                assert!(d[col(El::Co)] > 0.3 && d[col(El::Co)] < 3.0, "Co D {} at {p} GPa F {f}", d[col(El::Co)]);
                // Zn about 0.5-1.5 (olivine 0.96, pyroxenes 0.2-0.5, spinel 5): inside the Davis table's range.
                assert!(d[col(El::Zn)] > 0.2 && d[col(El::Zn)] < 1.5, "Zn D {} at {p} GPa F {f}", d[col(El::Zn)]);
                // Cr (Davis 2013): compatible in pyroxenes and spinel.
                assert!(d[col(El::Cr)] > 1.0, "Cr D {}", d[col(El::Cr)]);
                // Cu (Kiseeva): 0.04-0.2, tiny: incompatible.
                assert!(d[col(El::Cu)] < 0.2, "Cu D {}", d[col(El::Cu)]);
            }
        }
        // The garnet field holds Zr (van Westrenen), the spinel field has no D for it.
        assert_eq!(table.d(1.0, 0.1)[col(El::Zr)], 0.0);
    }

    #[test]
    fn the_traces_notes_list_what_has_no_source() {
        for (p, t) in [(1.0, 1300.0), (2.0, 1380.0), (4.0, 1500.0)] {
            let notes = trace_notes(p, t, Sets::DEFAULT);
            let un: Vec<String> = notes.unpartitioned.iter().map(|(e, m)| format!("{}:{}", e.sign(), m)).collect();
            let ex: Vec<String> = notes.extrapolated.iter().map(|(e, m, _)| format!("{}:{}", e.sign(), m)).collect();
            println!("{p} GPa {t} C: no D ({}): {un:?}", un.len());
            println!("{p} GPa {t} C: D used outside its experiments ({}): {ex:?}", ex.len());
            // F, Ag, Sn have no mineral D at all; Zr only garnet's.
            for e in [El::F, El::Ag, El::Sn] {
                assert!(notes.unpartitioned.iter().any(|(x, m)| *x == e && m == "ol"), "{e:?}");
            }
            assert!(notes.unpartitioned.iter().any(|(x, m)| *x == El::Zr && m == "ol"));
            assert!(!notes.unpartitioned.iter().any(|(x, m)| *x == El::Co && m == "ol"));
            // Zn in olivine is Davis's (3 GPa, 1460-1475 C): in range only there.
            if p < 2.5 {
                assert!(notes.extrapolated.iter().any(|(x, m, _)| *x == El::Zn && m == "ol"));
            }
        }
    }

    #[test]
    fn the_pooled_traces_conserve_every_trace_to_rounding() {
        // f melt + (1 - f) residue = source, per trace, along the whole Hawaiian rise.
        let path = hawaii_path();
        let src = trace_source(&mcdonough_sun_pm(), &MS95_PPM);
        let pt = pooled_melt_traces(&src, &path, Sets::DEFAULT);
        println!("Hawaii rise: F {:.4}; pooled melt / source (x{:.1} = 1/F), residue / source", pt.f, 1.0 / pt.f);
        for (j, e) in TRACE_ELS.iter().enumerate() {
            let back = pt.f * pt.melt[j] + (1.0 - pt.f) * pt.residue[j];
            assert!((back - src[j]).abs() <= 1e-9 * src[j].max(1e-30), "{e:?}: {back} vs {}", src[j]);
            println!("  {:>2} melt {:>9.4} ppm (x{:>6.2})  residue {:>9.4} ppm (x{:.3})", e.sign(), pt.melt[j], pt.melt[j] / src[j], pt.residue[j], pt.residue[j] / src[j]);
            assert!(pt.melt[j] >= 0.0 && pt.residue[j] >= 0.0);
        }
        // The Cr of the oxides (a measured bulk D of the same runs) beside Davis's: printed.
        let pm_ox = pooled_melt(&mcdonough_sun_pm(), &path);
        let cr_ox_ppm = pm_ox.melt[3] / pm_ox.melt.iter().sum::<f64>() * 1.0e6 * 2.0 * 51.9961 / Ox::Cr2O3.molar_mass();
        println!("  Cr: oxide path {:.0} ppm (Cr2O3 {:.3} wt% raw), trace path (Davis D's) {:.0} ppm; source {:.0}", cr_ox_ppm, pm_ox.melt[3], pt.melt[col(El::Cr)], src[col(El::Cr)]);
        // A perfectly incompatible element (F: no D in any mineral) goes wholly into the melt: x 1/F.
        assert!((pt.melt[col(El::F)] * pt.f / src[col(El::F)] - 1.0).abs() < 1e-9);
        assert!(pt.residue[col(El::F)] == 0.0);
        // The compatible Co and Cr are held back.
        assert!(pt.melt[col(El::Cr)] < src[col(El::Cr)] * 0.9 / pt.f.max(0.1) || pt.melt[col(El::Cr)] < src[col(El::Cr)]);
        assert!(pt.melt[col(El::Co)] < 2.0 * src[col(El::Co)]);
        // Li, Be: incompatible, enriched in the melt, ahead of the residue.
        for e in [El::Li, El::Be] {
            assert!(pt.melt[col(e)] > 3.0 * src[col(e)] && pt.residue[col(e)] < src[col(e)], "{e:?}");
        }
    }

    #[test]
    fn one_pooled_step_is_the_incremental_batch_law() {
        let table = TraceTable::new(Sets::DEFAULT);
        let src = trace_source(&mcdonough_sun_pm(), &MS95_PPM);
        let (p, f1) = (2.2, 0.06);
        let pt = pooled_melt_traces_with(&table, &src, &[(p, 0.0), (p, f1)]);
        let d = table.d(p, 0.5 * f1);
        for j in 0..N_TR {
            let want = src[j] / (d[j] + f1 * (1.0 - d[j]));
            assert!((pt.melt[j] - want).abs() <= 1e-12 * want.max(1e-30), "{:?}", TRACE_ELS[j]);
        }
        // And the batch law at the same P and F is C0 / (D + F (1 - D)) with the table's D.
        let b = batch_melt_traces(&table, &src, p, f1);
        let d1 = table.d(p, f1);
        for j in 0..N_TR {
            assert!((b[j] - src[j] / (d1[j] + f1 * (1.0 - d1[j]))).abs() <= 1e-12 * b[j].max(1e-30));
        }
    }

    #[test]
    fn a_traced_melt_parcel_keeps_every_atom_and_changes_no_oxide() {
        use crate::world::chem::layer::{Book, Layer, Origin};
        let src = mcdonough_sun_pm();
        let path = hawaii_path();
        let mass_g = 1.0e9 * 3300.0 * 1000.0; // 1 km3
        let (s0, m0, r0) = melt_parcel(&src, mass_g, &path);
        let (s, m, r) = melt_parcel_traced(&src, &MS95_PPM, mass_g, &path);
        // Empty trace source: the parcel, exactly.
        assert_eq!(melt_parcel_traced(&src, &[], mass_g, &path), (s0, m0, r0));
        // The original elements untouched.
        for k in 0..N_MAJOR {
            assert_eq!((s.el[k], m.el[k], r.el[k]), (s0.el[k], m0.el[k], r0.el[k]), "element {k}");
        }
        // Melt + residue = source, in every element, traces too, and no negative moles.
        for k in 0..N_EL {
            assert_eq!(s.el[k], m.el[k] + r.el[k], "element {k}");
            assert!(m.el[k] >= 0 && r.el[k] >= 0);
        }
        let layer = |g: &crate::world::chem::layer::Glass, o: Origin| {
            let mut l = Layer::new(o, 0);
            l.add_glass(g).unwrap();
            l
        };
        let before = Book::of(&[layer(&s, Origin::Residual)]).unwrap();
        let after = Book::of(&[layer(&m, Origin::Intruded), layer(&r, Origin::Residual)]).unwrap();
        assert_eq!(before.same(&after), Ok(()));
        // The traces' moles: the source's, to rounding, by weight; the melt's ppm over the melt's mass.
        let pm_f = pooled_melt(&src, &path).f;
        println!("1 km3, melt fraction {pm_f:.4}: trace ppm of the source / the melt (mol / g):");
        for e in ELS[N_MAJOR..].iter() {
            let k = *e as usize;
            let w = atomic_weight(*e).unwrap();
            let src_ppm = s.el[k] as f64 * w / mass_g * 1.0e6;
            let melt_ppm = m.el[k] as f64 * w / (mass_g * pm_f) * 1.0e6;
            println!("  {:>2} {:>9.4} {:>9.4}   {:>12} mol", e.sign(), src_ppm, melt_ppm, m.el[k]);
            let want = MS95_PPM.iter().find(|(x, _)| x == e).unwrap().1;
            assert!((src_ppm / want - 1.0).abs() < 1e-3, "{e:?}: source {src_ppm} vs {want}");
            assert!(m.el[k] > 0 && m.el[k] <= s.el[k], "{e:?}");
        }
    }
}

// ---------------------------------------------------------------------------
// Sulphide in the melting (11-26): SCSS, the exhaustion, the chalcophiles
// ---------------------------------------------------------------------------
// Sources (sulphide-dmm.md, trace-partitioning.md): Smythe, Wood & Kiseeva 2017 Eq. 12, Table 2
// (the coefficients) and Table 3 / p.801 (the printed SCSS they are checked against); Ding &
// Dasgupta 2018 (J. Petrol. 59:1281) p.1292 for the F at which a mantle's sulphide is exhausted;
// Salters & Stracke 2004 Table 6 for the depleted mantle; Kiseeva, Fonseca & Smythe 2017 Table 1.

mod sulphide {
    use super::*;
    use crate::world::chem::melt;
    use crate::world::chem::trace::TRACE_ELS;

    /// An `OXP`-order melt (SiO2 TiO2 Al2O3 Cr2O3 FeO MnO MgO CaO Na2O K2O) from Smythe 2017
    /// Table 3's eight oxides (SiO2, TiO2, Al2O3, FeO, MgO, CaO, Na2O, K2O), wt%.
    fn melt8(v: [f64; 8]) -> [f64; N_PRIMARY] {
        [v[0], v[1], v[2], 0.0, v[3], 0.0, v[4], v[5], v[6], v[7]]
    }
    const MARTIAN: [f64; 8] = [45.50, 0.60, 6.70, 17.90, 14.30, 9.30, 0.70, 0.05];
    const ANDESITE: [f64; 8] = [56.52, 1.08, 17.54, 7.65, 4.06, 7.40, 3.94, 1.31];
    const NMORB: [f64; 8] = [50.42, 1.53, 15.13, 9.81, 7.76, 11.35, 2.83, 0.14];

    /// Hacker 2008 Table 1 DMM (Workman & Hart 2005) with the primitive mantle's Cr2O3 and MnO
    /// (`ridge__tests`).
    fn dmm() -> Oxides {
        Oxides::from_pairs(&[
            (Ox::SiO2, 44.7),
            (Ox::TiO2, 0.1),
            (Ox::Al2O3, 4.0),
            (Ox::Cr2O3, 0.384),
            (Ox::FeO, 8.2),
            (Ox::MnO, 0.135),
            (Ox::MgO, 38.7),
            (Ox::CaO, 3.2),
            (Ox::Na2O, 0.2),
            (Ox::K2O, 0.0),
        ])
    }

    /// Salters & Stracke 2004 Table 6 depleted mantle, ppm (Li Be B F Co Cu Zn Zr Ag Sn Au Pb).
    const DMM_PPM: [(El, f64); 12] = [
        (El::Li, 0.70),
        (El::Be, 0.025),
        (El::B, 0.060),
        (El::F, 11.0),
        (El::Co, 106.0),
        (El::Cu, 30.0),
        (El::Zn, 56.0),
        (El::Zr, 7.94),
        (El::Ag, 0.006),
        (El::Sn, 0.10),
        (El::Au, 0.001),
        (El::Pb, 0.0232),
    ];
    const DMM_S: f64 = 119.0;

    fn col(e: El) -> usize {
        TRACE_ELS.iter().position(|x| *x == e).unwrap()
    }

    /// A ridge column's (P, F) and T (C): Katz's rise at `tp` with 125 ppm water, 10% cpx, from 8
    /// GPa to the surface.
    fn column(tp: f64) -> (Vec<(f64, f64)>, Vec<f64>) {
        let r = melt::rise(tp, 125.0e-6, 0.10, 8.0, 0.0, 0.01);
        (r.path.iter().map(|s| (s.p, s.f)).collect(), r.path.iter().map(|s| s.t).collect())
    }

    #[test]
    fn scss_against_the_values_smythe_2017_prints_and_its_trends() {
        // Printed (p.801, 1 GPa, 1400 C, FeS saturation, X_FeS = 1): Martian basalt 4692 ppm,
        // andesite 1084. My recomputation of the paper's own Eq. 12 gave 5024 (+7%) and 1038
        // (-4%): the paper's composition normalisation is not exactly reproduced (a 10%
        // reading error is allowed on top, as sulphide-dmm.md says).
        let (mars, andes, morb) = (scss_ppm(&melt8(MARTIAN), 1400.0, 1.0, 1.0), scss_ppm(&melt8(ANDESITE), 1400.0, 1.0, 1.0), scss_ppm(&melt8(NMORB), 1400.0, 1.0, 1.0));
        println!("SCSS at 1 GPa, 1400 C, X_FeS 1: Martian {mars:.0} (printed 4692), andesite {andes:.0} (1084), N-MORB {morb:.0} (my own recomputation of the paper: 1992)");
        assert!((mars / 4692.0 - 1.0).abs() < 0.10, "Martian {mars}");
        assert!((andes / 1084.0 - 1.0).abs() < 0.10, "andesite {andes}");
        assert!((morb / 1992.0 - 1.0).abs() < 0.03, "N-MORB {morb}");
        let m = melt8(NMORB);
        // SCSS rises with T and falls with P in natural compositions; falls linearly with X_FeS.
        assert!(scss_ppm(&m, 1500.0, 1.0, 1.0) > scss_ppm(&m, 1300.0, 1.0, 1.0));
        assert!(scss_ppm(&m, 1400.0, 2.0, 1.0) < scss_ppm(&m, 1400.0, 1.0, 1.0));
        assert!((scss_ppm(&m, 1400.0, 1.0, 0.6) / scss_ppm(&m, 1400.0, 1.0, 1.0) - 0.6).abs() < 1e-12);
        // Any scale of the same melt is the same SCSS (cation fractions).
        let big: [f64; N_PRIMARY] = m.map(|v| v * 3.0);
        assert!((scss_ppm(&big, 1400.0, 1.0, 1.0) / scss_ppm(&m, 1400.0, 1.0, 1.0) - 1.0).abs() < 1e-12);
        // U-shaped in FeO, a minimum near 5 wt% (the paper, p.801; the other oxides held).
        let at_feo = |feo: f64| {
            let mut v = NMORB;
            v[3] = feo;
            scss_ppm(&melt8(v), 1400.0, 1.0, 1.0)
        };
        println!("N-MORB SCSS against FeO (wt%): 2 {:.0}, 5 {:.0}, 9.8 {:.0}, 18 {:.0}", at_feo(2.0), at_feo(5.0), at_feo(9.81), at_feo(18.0));
        assert!(at_feo(5.0) < at_feo(2.0) && at_feo(5.0) < at_feo(9.81) && at_feo(9.81) < at_feo(18.0));
        // No iron, no sulphide capacity (the equation's X_FeO).
        assert_eq!(scss_ppm(&[50.0, 1.0, 15.0, 0.0, 0.0, 0.0, 8.0, 11.0, 2.0, 0.1], 1400.0, 1.0, 1.0), 0.0);
        // The mantle's sulphide: Ding & Dasgupta's 20 wt% Ni, 5 wt% Cu, 36.9 wt% S (Fe 38.1).
        let x = x_fes_mantle();
        assert!(x > 0.60 && x < 0.64, "X_FeS {x}");
    }

    #[test]
    fn without_sulphur_the_march_is_the_old_one_exactly() {
        let (path, temps) = column(1350.0);
        let table = TraceTable::new(Sets::DEFAULT);
        let c0 = trace_source(&dmm(), &DMM_PPM);
        let (pm, pt, run) = pooled_melt_sulphide(&table, &dmm(), &c0, 0.0, &path, &temps, Sets::DEFAULT);
        assert_eq!(pm, pooled_melt_with(&dmm(), &path, Sets::DEFAULT));
        assert_eq!(pt, pooled_melt_traces_with(&table, &c0, &path));
        assert_eq!(run.f_exhausted, None);
        assert_eq!(run.s_melt_ppm, 0.0);
        // A source without S in a `source_ppm` list is no source of sulphide.
        assert_eq!(source_s_ppm(&DMM_PPM), None);
        assert_eq!(source_s_ppm(&[(El::S, 0.0)]), None);
        assert_eq!(source_s_ppm(&[(El::Cu, 3.0), (El::S, 119.0)]), Some(119.0));
        // And `trace_source` skips an S entry: the twelve traces are as before.
        let mut with_s = DMM_PPM.to_vec();
        with_s.push((El::S, 119.0));
        assert_eq!(trace_source(&dmm(), &with_s), c0);
    }

    #[test]
    fn the_sulphide_holds_the_chalcophiles_until_the_melt_has_taken_all_the_sulphur() {
        let (path, temps) = column(1350.0);
        let table = TraceTable::new(Sets::DEFAULT);
        let c0 = trace_source(&dmm(), &DMM_PPM);
        let (pm0, pt0, _) = pooled_melt_sulphide(&table, &dmm(), &c0, 0.0, &path, &temps, Sets::DEFAULT);
        let (pm, pt, run) = pooled_melt_sulphide(&table, &dmm(), &c0, DMM_S, &path, &temps, Sets::DEFAULT);
        println!("{run:?}");
        // The oxides are the march's own; the same F.
        assert_eq!(pm, pm0);
        assert_eq!(pt.f, pt0.f);
        // Exactly conserved: S, and every trace (melt and residue by their masses).
        let f = pt.f;
        assert!((f * run.s_melt_ppm + (1.0 - f) * run.s_residue_ppm - DMM_S).abs() < 1e-9 * DMM_S, "S not conserved");
        for (j, e) in TRACE_ELS.iter().enumerate() {
            let back = f * pt.melt[j] + (1.0 - f) * pt.residue[j];
            assert!((back - c0[j]).abs() <= 1e-9 * c0[j].max(1e-30), "{e:?}: {back} vs {}", c0[j]);
        }
        // This column melts it all out: the melt took the S (none left), at a F inside Ding &
        // Dasgupta's 4-19% for 50-200 ppm S.
        let fe = run.f_exhausted.expect("119 ppm S is exhausted on a 1350 C column");
        println!("DMM S {DMM_S} ppm exhausted at F = {fe:.4} (Ding & Dasgupta 2018, Tp 1450 C: 4.4-18.1% for 50-200 ppm); SCSS {:.0} -> {:.0} ppm; pooled melt S {:.0} ppm over F {f:.3}", run.scss_first_ppm, run.scss_last_ppm, run.s_melt_ppm);
        assert!(run.s_residue_ppm == 0.0 && (f * run.s_melt_ppm - DMM_S).abs() < 1e-9 * DMM_S);
        assert!(fe > 0.0 && fe < f);
        // While sulphide remained the melt held its SCSS: the first increment's S is the SCSS,
        // and the pooled melt (the later, diluted increments in it) holds less than that.
        assert!(run.scss_first_ppm > 500.0 && run.scss_first_ppm < 3000.0);
        assert!(run.s_melt_ppm < run.scss_first_ppm);
        // What no sulphide D covers (Li, Be, B, F, Zr, Sn) is the march's own to the last digit.
        for e in [El::Li, El::Be, El::B, El::F, El::Zr, El::Sn] {
            assert_eq!(pt.melt[col(e)], pt0.melt[col(e)], "{e:?}");
        }
        // A column that melts on past the exhaustion extracts what the sulphide held (Ag has no silicate
        // D at all: it is all in the melt by the end, sulphide or not; Au almost): the held back is
        // read on the column that stops while sulphide remains (to 1.5 GPa, F 0.097: 14 ppm S left),
        // as a ridge's shallower streamlines do.
        let r = melt::rise(1350.0, 125.0e-6, 0.10, 8.0, 1.5, 0.01);
        let (path_s, temps_s): (Vec<(f64, f64)>, Vec<f64>) = (r.path.iter().map(|s| (s.p, s.f)).collect(), r.path.iter().map(|s| s.t).collect());
        let (_, pt0_s, _) = pooled_melt_sulphide(&table, &dmm(), &c0, 0.0, &path_s, &temps_s, Sets::DEFAULT);
        let (_, pt_s, run_s) = pooled_melt_sulphide(&table, &dmm(), &c0, DMM_S, &path_s, &temps_s, Sets::DEFAULT);
        assert!(run_s.f_exhausted.is_none() && run_s.s_residue_ppm > 0.0);
        let held = |e: El| pt_s.melt[col(e)] / pt0_s.melt[col(e)];
        println!("column to 1.5 GPa (F {:.3}, S left {:.0} ppm), melt with / without sulphide: Cu {:.2}, Ag {:.2}, Au {:.2}, Pb {:.3}, Co {:.4}, Zn {:.4}", pt_s.f, run_s.s_residue_ppm, held(El::Cu), held(El::Ag), held(El::Au), held(El::Pb), held(El::Co), held(El::Zn));
        // The big three: Au (D 6300 x 3e-4 = 2) most, then Cu (its silicates hold little, so the sulphide's 0.13 doubles its bulk D), then Ag; Pb a little, Co and Zn not at all.
        assert!(held(El::Au) < 0.2 && held(El::Au) < held(El::Cu) && held(El::Cu) < held(El::Ag) && held(El::Ag) < 0.9);
        assert!(held(El::Pb) < 1.0 && held(El::Pb) > 0.9);
        assert!(held(El::Co) > 0.99 && held(El::Zn) > 0.999);
        let (_, pt_big, big) = pooled_melt_sulphide(&table, &dmm(), &c0, 2000.0, &path, &temps, Sets::DEFAULT);
        // More S than the column can melt out (2000 ppm): the sulphide survives, the melt's S is
        // buffered at its SCSS the whole way, and Au is held much harder.
        assert!(big.f_exhausted.is_none() && big.s_residue_ppm > 0.0);
        assert!(big.s_melt_ppm > run.scss_last_ppm * 0.5 && big.s_melt_ppm < big.scss_first_ppm * 1.5);
        assert!(pt_big.melt[col(El::Au)] < pt.melt[col(El::Au)]);
    }

    #[test]
    fn the_f_at_which_the_sulphide_is_gone_against_ding_and_dasgupta() {
        // Ding & Dasgupta 2018 p.1292 (sulphide-dmm.md 6a), Tp 1450 C, 20 wt% Ni and 5 wt% Cu in
        // the sulphide: F to consume the sulphide of 50-200 ppm bulk S rises from ~4.4 to ~18.1%
        // (the Fig. 7 caption says 5.2-18.8: text and caption disagree); for 150 ppm, from 9.1% at
        // Tp 1650 C to 16.2% at 1350 C; 1-2% melting consumes it only if S <= 35 ppm. Theirs is
        // an adiabatic decompression melting; so is this march.
        let table = TraceTable::new(Sets::DEFAULT);
        let c0 = trace_source(&dmm(), &DMM_PPM);
        let f_exh = |tp: f64, s: f64| {
            let (path, temps) = column(tp);
            pooled_melt_sulphide(&table, &dmm(), &c0, s, &path, &temps, Sets::DEFAULT).2.f_exhausted
        };
        println!("F of exhaustion at Tp 1450 C (Ding & Dasgupta 4.4% at 50 ppm to 18.1% at 200, 5.2-18.8 in the caption):");
        let mut last = 0.0;
        for s in [35.0, 50.0, 100.0, 150.0, 200.0] {
            let f = f_exh(1450.0, s).expect("exhausted");
            println!("  S {s:>5.0} ppm: F {f:.4}");
            assert!(f > last, "F of exhaustion rises with S");
            last = f;
            // Inside their span for 100-200 ppm; at 50 ppm this model is 1% (F) early (SCSS about 1500 ppm
            // here, 1100-1350 in theirs): printed, not asserted.
            if s >= 100.0 {
                assert!((0.04..=0.19).contains(&f), "S {s}: F {f}");
            }
        }
        println!("  (50 ppm: {:.4} against 0.044-0.052: {})", f_exh(1450.0, 50.0).unwrap(), if f_exh(1450.0, 50.0).unwrap() >= 0.044 { "inside" } else { "MISS, early" });
        assert!(f_exh(1450.0, 35.0).unwrap() < 0.05, "35 ppm should go within a few percent");
        println!(
            "150 ppm S by T_P (C): 1300 {:.4}, 1350 {:.4}, 1400 {:.4}, 1450 {:.4}, 1500 {:.4}, 1650 {:.4} (Ding & Dasgupta 16.2% at 1350, 9.1% at 1650; not monotonic here above 1450 C: the column of the hotter mantles starts at 5-8 GPa, past the anchors' 3 GPa, and the 1650 C one is cut by the 8 GPa start)",
            f_exh(1300.0, 150.0).unwrap(),
            f_exh(1350.0, 150.0).unwrap(),
            f_exh(1400.0, 150.0).unwrap(),
            f_exh(1450.0, 150.0).unwrap(),
            f_exh(1500.0, 150.0).unwrap(),
            f_exh(1650.0, 150.0).unwrap()
        );
        // A colder mantle melts the sulphide away later (lower SCSS, deeper SCSS-poor start): the direction D&D find.
        assert!(f_exh(1450.0, 150.0).unwrap() < f_exh(1350.0, 150.0).unwrap() && f_exh(1350.0, 150.0).unwrap() < f_exh(1300.0, 150.0).unwrap());
        assert!(f_exh(1650.0, 150.0).unwrap() < f_exh(1350.0, 150.0).unwrap());
    }

    #[test]
    fn a_batch_melt_with_sulphide_conserves_the_sulphur_and_the_traces() {
        let table = TraceTable::new(Sets::DEFAULT);
        let c0 = trace_source(&dmm(), &DMM_PPM);
        let (p, t) = (1.64, 1285.0);
        // Below exhaustion (F 2%): S in the melt is the SCSS, the rest in the residue.
        let (c, run) = batch_melt_sulphide(&table, &dmm(), &c0, DMM_S, p, t, 0.02, Sets::DEFAULT);
        assert!(run.f_exhausted.is_none() && run.s_residue_ppm > 0.0);
        assert!((run.s_melt_ppm - run.scss_first_ppm).abs() < 1e-9);
        assert!((0.02 * run.s_melt_ppm + 0.98 * run.s_residue_ppm - DMM_S).abs() < 1e-9 * DMM_S);
        // Beyond it (F 15%): all the S is in the melt, none in the residue.
        let (c15, run15) = batch_melt_sulphide(&table, &dmm(), &c0, DMM_S, p, t, 0.15, Sets::DEFAULT);
        let fe = run15.f_exhausted.expect("exhausted");
        assert!(fe < 0.15 && run15.s_residue_ppm == 0.0 && (0.15 * run15.s_melt_ppm - DMM_S).abs() < 1e-9 * DMM_S);
        println!("batch at {p} GPa {t} C: SCSS {:.0} ppm, exhausted at F {fe:.4}; melt S at 15% {:.0} ppm", run15.scss_first_ppm, run15.s_melt_ppm);
        // Without S, `batch_melt_traces`, exactly; the chalcophiles are held while sulphide lasts.
        let (c_none, run0) = batch_melt_sulphide(&table, &dmm(), &c0, 0.0, p, t, 0.02, Sets::DEFAULT);
        assert_eq!(c_none, batch_melt_traces(&table, &c0, p, 0.02));
        assert_eq!(run0.s_melt_ppm, 0.0);
        assert!(c[col(El::Cu)] < c_none[col(El::Cu)] && c[col(El::Au)] < 0.5 * c_none[col(El::Au)]);
        // After exhaustion the sulphide holds nothing: the silicates' own D's again.
        let (c15_none, _) = batch_melt_sulphide(&table, &dmm(), &c0, 0.0, p, t, 0.15, Sets::DEFAULT);
        assert_eq!(c15, c15_none);
    }
}
