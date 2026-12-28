use super::*;

// ----- TAS -----

/// An analysis at one TAS point: SiO2, Na2O and K2O as given, MgO filling the
/// rest to 100 wt% (TAS reads only SiO2, Na2O and K2O).
fn at(sio2: f64, na2o: f64, k2o: f64) -> Oxides {
    Oxides::from_pairs(&[(Ox::SiO2, sio2), (Ox::Na2O, na2o), (Ox::K2O, k2o), (Ox::MgO, 100.0 - sio2 - na2o - k2o)])
}

/// A point with Na2O + K2O = `alk`, split 3:1 between Na2O and K2O. Used where
/// the field has no sodic/potassic split, or either answer is accepted.
fn at_alk(sio2: f64, alk: f64) -> Oxides {
    at(sio2, alk * 0.75, alk * 0.25)
}

/// One composition strictly inside each TAS field, from the polygons in
/// source notes: tas1986.md (GeoParams transcription, retyped here, not
/// read from the module). Each (SiO2, Na2O+K2O) is the polygon's area
/// centroid (shoelace formula) rounded to 0.1 wt%; every one is at least
/// 0.8 wt% from every edge of its polygon.
fn tas_inside() -> Vec<(Tas, Oxides)> {
    vec![
        // F foidite: (35,0)(41,0)(41,7)(45,9.4)(48.4,11.5)(52.5,14)(48,16)(35,16) -> (40.7, 9.8)
        (Tas::Foidite, at_alk(40.7, 9.8)),
        // Pc picrobasalt: (41,0)(45,0)(45,3)(41,3) -> (43.0, 1.5)
        (Tas::Picrobasalt, at_alk(43.0, 1.5)),
        // B basalt: (45,0)(52,0)(52,5)(45,5) -> (48.5, 2.5)
        (Tas::Basalt, at_alk(48.5, 2.5)),
        // U1 basanite/tephrite: (41,3)(45,3)(45,5)(49.4,7.3)(45,9.4)(41,7) -> (44.2, 6.2)
        (Tas::BasaniteTephrite, at_alk(44.2, 6.2)),
        // U2 phonotephrite: (49.4,7.3)(53,9.3)(48.4,11.5)(45,9.4) -> (49.0, 9.4)
        (Tas::Phonotephrite, at_alk(49.0, 9.4)),
        // U3 tephriphonolite: (53,9.3)(57.6,11.7)(52.5,14)(48.4,11.5) -> (52.9, 11.6)
        (Tas::Tephriphonolite, at_alk(52.9, 11.6)),
        // Ph phonolite: (52.5,14)(57.6,11.7)(65,16)(48,16) -> (56.9, 14.6)
        (Tas::Phonolite, at_alk(56.9, 14.6)),
        // S1 trachybasalt: (45,5)(52,5)(49.4,7.3) -> (48.8, 5.8). Sodic: Na2O 4.8, K2O 1.0
        // (4.8 - 2 > 1.0); potassic: Na2O 2.0, K2O 3.8.
        (Tas::Hawaiite, at(48.8, 4.8, 1.0)),
        (Tas::PotassicTrachybasalt, at(48.8, 2.0, 3.8)),
        // S2 basaltic trachyandesite: (52,5)(57,5.9)(53,9.3)(49.4,7.3) -> (53.0, 6.9)
        (Tas::Mugearite, at(53.0, 5.5, 1.4)),
        (Tas::Shoshonite, at(53.0, 2.0, 4.9)),
        // S3 trachyandesite: (57,5.9)(63,7)(57.6,11.7)(53,9.3) -> (57.8, 8.5)
        (Tas::Benmoreite, at(57.8, 6.5, 2.0)),
        (Tas::Latite, at(57.8, 3.0, 5.5)),
        // T trachyte/trachydacite: (63,7)(69,8)(69,16)(65,16)(57.6,11.7) -> (64.6, 11.5)
        (Tas::TrachyteTrachydacite, at_alk(64.6, 11.5)),
        // O1 basaltic andesite: (52,0)(57,0)(57,5.9)(52,5) -> (54.6, 2.7)
        (Tas::BasalticAndesite, at_alk(54.6, 2.7)),
        // O2 andesite: (57,0)(63,0)(63,7)(57,5.9) -> (60.1, 3.2)
        (Tas::Andesite, at_alk(60.1, 3.2)),
        // O3 dacite: (63,0)(77,0)(69,8)(63,7) -> (68.4, 3.3)
        (Tas::Dacite, at_alk(68.4, 3.3)),
        // R rhyolite: (77,0)(100,0)(100,16)(69,16)(69,8) -> (85.4, 8.4)
        (Tas::Rhyolite, at_alk(85.4, 8.4)),
    ]
}

#[test]
fn every_tas_field_has_a_composition_strictly_inside_it() {
    let mut seen = Vec::new();
    for (want, ox) in tas_inside() {
        assert_eq!(tas(&ox), want, "{}", want.name());
        seen.push(want);
    }
    for t in Tas::ALL {
        assert!(t == Tas::Outside || seen.contains(&t), "no test point for {}", t.name());
    }
}

#[test]
fn tas_names_are_distinct_and_set() {
    for (i, a) in Tas::ALL.iter().enumerate() {
        assert!(!a.name().is_empty());
        for b in &Tas::ALL[i + 1..] {
            assert_ne!(a.name(), b.name());
        }
    }
    assert_eq!(Tas::Rhyolite.name(), "rhyolite");
    assert_eq!(Tas::PotassicTrachybasalt.name(), "potassic trachybasalt");
}

#[test]
fn tas_polygons_tile_the_diagram_rectangle() {
    // SiO2 35-100 by alkali 0-16 is 65 x 16 = 1040 wt%^2. The fifteen
    // polygons' shoelace areas must sum to it: no gap, no overlap.
    let mut area = 0.0;
    for (_, poly) in FIELDS {
        let mut s = 0.0;
        for i in 0..poly.len() {
            let (x1, y1) = poly[i];
            let (x2, y2) = poly[(i + 1) % poly.len()];
            s += x1 * y2 - x2 * y1;
        }
        assert!(s > 0.0, "polygon must run counter-clockwise");
        area += s / 2.0;
    }
    assert!((area - 1040.0).abs() < 1e-6, "area {area}");
}

#[test]
fn nothing_inside_the_rectangle_falls_between_fields() {
    // A grid over the whole rectangle, edges included, never gives Outside.
    let mut x = 35.0;
    while x <= 100.0 {
        let mut y = 0.0;
        while y <= 16.0 {
            assert_ne!(tas_point(x, y, 0.0), Tas::Outside, "({x}, {y})");
            y += 0.25;
        }
        x += 0.25;
    }
}

#[test]
fn polygon_vertices_and_rectangle_corners_classify() {
    for (_, poly) in FIELDS {
        for &(x, y) in poly {
            assert_ne!(tas_point(x, y, 0.0), Tas::Outside, "vertex ({x}, {y})");
        }
    }
    for (x, y) in [(35.0, 0.0), (100.0, 0.0), (100.0, 16.0), (35.0, 16.0)] {
        assert_ne!(tas_point(x, y, 0.0), Tas::Outside);
    }
}

#[test]
fn tas_boundaries_have_the_right_field_on_each_side() {
    // Each pair is 0.01-0.1 wt% either side of a line in the source.
    // Vertical line SiO2 = 45 (Pc | B), at alkali 1.
    assert_eq!(tas(&at_alk(44.99, 1.0)), Tas::Picrobasalt);
    assert_eq!(tas(&at_alk(45.01, 1.0)), Tas::Basalt);
    // Horizontal line alkali = 3 (Pc | U1), at SiO2 43.
    assert_eq!(tas(&at_alk(43.0, 2.99)), Tas::Picrobasalt);
    assert_eq!(tas(&at_alk(43.0, 3.01)), Tas::BasaniteTephrite);
    // Foidite line (41,7)-(45,9.4), y = 7 + 0.6 (x - 41): 8.2 at SiO2 43.
    assert_eq!(tas(&at_alk(43.0, 8.1)), Tas::BasaniteTephrite);
    assert_eq!(tas(&at_alk(43.0, 8.3)), Tas::Foidite);
    // Vertical line SiO2 = 52 (B | O1), at alkali 2.
    assert_eq!(tas(&at_alk(51.99, 2.0)), Tas::Basalt);
    assert_eq!(tas(&at_alk(52.01, 2.0)), Tas::BasalticAndesite);
    // Horizontal line alkali = 5 (B | S1), at SiO2 48.
    assert_eq!(tas(&at_alk(48.0, 4.99)), Tas::Basalt);
    assert_ne!(tas(&at_alk(48.0, 5.01)), Tas::Basalt);
    // Line (52,5)-(57,5.9), y = 5 + 0.18 (x - 52): 5.45 at SiO2 54.5 (O1 | S2).
    assert_eq!(tas(&at_alk(54.5, 5.40)), Tas::BasalticAndesite);
    assert!(matches!(tas(&at_alk(54.5, 5.50)), Tas::Mugearite | Tas::Shoshonite));
    // Dacite | rhyolite line (69,8)-(77,0), y = 8 - (x - 69): 4 at SiO2 73.
    assert_eq!(tas(&at_alk(73.0, 3.9)), Tas::Dacite);
    assert_eq!(tas(&at_alk(73.0, 4.1)), Tas::Rhyolite);
    // Phonolite | trachyte line (57.6,11.7)-(65,16): 13.676 at SiO2 61.
    assert_eq!(tas(&at_alk(61.0, 13.6)), Tas::TrachyteTrachydacite);
    assert_eq!(tas(&at_alk(61.0, 13.75)), Tas::Phonolite);
}

#[test]
fn sodic_and_potassic_split_at_na2o_minus_two_equals_k2o() {
    // S1 at alkali 5.8: Na2O - 2 = K2O at Na2O 3.9, K2O 1.9.
    assert_eq!(tas(&at(48.8, 3.91, 1.89)), Tas::Hawaiite);
    assert_eq!(tas(&at(48.8, 3.89, 1.91)), Tas::PotassicTrachybasalt);
    // S2 at alkali 6.9: equal at Na2O 4.45, K2O 2.45.
    assert_eq!(tas(&at(53.0, 4.46, 2.44)), Tas::Mugearite);
    assert_eq!(tas(&at(53.0, 4.44, 2.46)), Tas::Shoshonite);
    // S3 at alkali 8.5: equal at Na2O 5.25, K2O 3.25.
    assert_eq!(tas(&at(57.8, 5.26, 3.24)), Tas::Benmoreite);
    assert_eq!(tas(&at(57.8, 5.24, 3.26)), Tas::Latite);
    // Exactly equal (Na2O 4, K2O 2) is not "greater": potassic. Judgment in the module.
    assert_eq!(tas_point(48.8, 4.0, 2.0), Tas::PotassicTrachybasalt);
}

#[test]
fn a_hydrous_analysis_classifies_as_its_anhydrous_equivalent() {
    // Anhydrous: SiO2 70, Na2O 5, K2O 3, Al2O3 22 -> (70, 8): rhyolite.
    let dry = Oxides::from_pairs(&[(Ox::SiO2, 70.0), (Ox::Na2O, 5.0), (Ox::K2O, 3.0), (Ox::Al2O3, 22.0)]);
    assert_eq!(tas(&dry), Tas::Rhyolite);
    // The same rock with 8 % volatiles: every oxide x 0.92, plus H2O 6, CO2 2
    // (totals 100). Read raw, it plots at (64.4, 7.36): trachyte/trachydacite.
    let wet = Oxides::from_pairs(&[
        (Ox::SiO2, 64.4),
        (Ox::Na2O, 4.6),
        (Ox::K2O, 2.76),
        (Ox::Al2O3, 20.24),
        (Ox::H2O, 6.0),
        (Ox::CO2, 2.0),
    ]);
    assert!((wet.total() - 100.0).abs() < 1e-9);
    assert_eq!(tas_point(64.4, 4.6, 2.76), Tas::TrachyteTrachydacite);
    assert_eq!(tas(&wet), Tas::Rhyolite);
    // S and Cl are removed too, and a total that is not 100 is rescaled:
    // 35 / 50 = 70, 2.5 / 50 = 5, 1.5 / 50 = 3 -> the same rhyolite.
    let odd = Oxides::from_pairs(&[
        (Ox::SiO2, 35.0),
        (Ox::Na2O, 2.5),
        (Ox::K2O, 1.5),
        (Ox::Al2O3, 11.0),
        (Ox::S, 5.0),
        (Ox::Cl, 5.0),
    ]);
    assert_eq!(tas(&odd), Tas::Rhyolite);
}

#[test]
fn analyses_off_the_diagram_are_outside() {
    // SiO2 30 is left of the polygons (35-100).
    assert_eq!(tas(&at_alk(30.0, 5.0)), Tas::Outside);
    // Alkali 17 is above them (0-16).
    assert_eq!(tas(&at(60.0, 10.0, 7.0)), Tas::Outside);
    assert_eq!(tas(&Oxides::default()), Tas::Outside);
    assert_eq!(tas(&Oxides::from_pairs(&[(Ox::H2O, 100.0)])), Tas::Outside);
    assert_eq!(tas(&at(f64::NAN, 3.0, 1.0)), Tas::Outside);
    assert_eq!(Tas::Outside.name(), "outside");
}

// ----- QAPF -----

type Mode = (f64, f64, f64, f64);

/// Q, A, P, F summing to 100 with Q at `qp` % of Q + A + P and plagioclase at
/// `pf` % of A + P (no feldspathoid).
fn qap(qp: f64, pf: f64) -> Mode {
    let r = 100.0 - qp;
    (qp, r * (100.0 - pf) / 100.0, r * pf / 100.0, 0.0)
}

/// Q, A, P, F summing to 100 with F at `fp` % of A + P + F and plagioclase at
/// `pf` % of A + P (no quartz).
fn fap(fp: f64, pf: f64) -> Mode {
    let r = 100.0 - fp;
    (0.0, r * (100.0 - pf) / 100.0, r * pf / 100.0, fp)
}

fn run(m: Mode) -> Qapf {
    qapf(m.0, m.1, m.2, m.3)
}

/// Midpoints of the P/(A+P) intervals 0-10, 10-35, 35-65, 65-90, 90-100.
const QAP_SECTORS: [f64; 5] = [5.0, 22.5, 50.0, 77.5, 95.0];
/// Midpoints of the P/(A+P) intervals 0-10, 10-50, 50-90, 90-100 (F 10-60).
const FAP_SECTORS: [f64; 4] = [5.0, 30.0, 70.0, 95.0];

/// One composition strictly inside each QAPF field, from the levels and radial
/// values in source notes: qapf1976.md (Q 5, 20, 60, 90; F 10, 60;
/// P/(A+P) 10, 35, 65, 90 and, for F 10-60, 10, 50, 90). Each point is the
/// midpoint of its Q or F interval and of its P/(A+P) interval: Q' = 95
/// (field 1a, 90-100), 75 (1b, 60-90), 40 (fields 2-5, 20-60), 12.5 (6*-10*,
/// 5-20), 2.5 (6-10, 0-5); F' = 5 (6'-10', 0-10), 35 (11-14, 10-60), 80 (15,
/// 60-100). Fields 1a, 1b and 15 span the whole A-P width: P/(A+P) = 50.
fn qapf_inside() -> Vec<(Qapf, Mode)> {
    let mut v = vec![
        (Qapf::Quartzolite, qap(95.0, 50.0)),
        (Qapf::QuartzRichGraniticRock, qap(75.0, 50.0)),
        (Qapf::Foidolite, fap(80.0, 50.0)),
    ];
    // Q 20-60: fields 2, 3a, 3b, 4, 5.
    let q20_60 = [
        Qapf::AlkaliFeldsparGranite,
        Qapf::Syenogranite,
        Qapf::Monzogranite,
        Qapf::Granodiorite,
        Qapf::Tonalite,
    ];
    // Q 5-20: fields 6*-10*.
    let q5_20 = [
        Qapf::QuartzAlkaliFeldsparSyenite,
        Qapf::QuartzSyenite,
        Qapf::QuartzMonzonite,
        Qapf::QuartzMonzodioriteMonzogabbro,
        Qapf::QuartzDioriteGabbroAnorthosite,
    ];
    // Q 0-5, F 0-10: fields 6-10.
    let strip = [
        Qapf::AlkaliFeldsparSyenite,
        Qapf::Syenite,
        Qapf::Monzonite,
        Qapf::MonzodioriteMonzogabbro,
        Qapf::DioriteGabbroAnorthosite,
    ];
    // F 0-10: fields 6'-10'.
    let f0_10 = [
        Qapf::FoidBearingAlkaliFeldsparSyenite,
        Qapf::FoidBearingSyenite,
        Qapf::FoidBearingMonzonite,
        Qapf::FoidBearingMonzodioriteMonzogabbro,
        Qapf::FoidBearingDioriteGabbroAnorthosite,
    ];
    // F 10-60: fields 11-14.
    let f10_60 = [
        Qapf::FoidSyenite,
        Qapf::FoidMonzosyenite,
        Qapf::FoidMonzodioriteMonzogabbro,
        Qapf::FoidDioriteGabbro,
    ];
    for (i, &pf) in QAP_SECTORS.iter().enumerate() {
        v.push((q20_60[i], qap(40.0, pf)));
        v.push((q5_20[i], qap(12.5, pf)));
        v.push((strip[i], qap(2.5, pf)));
        v.push((f0_10[i], fap(5.0, pf)));
    }
    for (i, &pf) in FAP_SECTORS.iter().enumerate() {
        v.push((f10_60[i], fap(35.0, pf)));
    }
    v
}

#[test]
fn every_qapf_field_has_a_composition_strictly_inside_it() {
    let mut seen = Vec::new();
    for (want, m) in qapf_inside() {
        assert_eq!(run(m), want, "{}", want.name());
        seen.push(want);
    }
    // Field 16 and the invalid case are tested below.
    for q in Qapf::ALL {
        assert!(matches!(q, Qapf::Ultramafic | Qapf::Invalid) || seen.contains(&q), "no test point for {}", q.name());
    }
}

#[test]
fn qapf_names_are_distinct_and_set() {
    for (i, a) in Qapf::ALL.iter().enumerate() {
        assert!(!a.name().is_empty());
        for b in &Qapf::ALL[i + 1..] {
            assert_ne!(a.name(), b.name());
        }
    }
    assert_eq!(Qapf::Tonalite.name(), "tonalite");
}

#[test]
fn the_a_p_line_itself_is_fields_six_to_ten() {
    // Q = F = 0: the shared A-P base of the double triangle.
    assert_eq!(qapf(0.0, 50.0, 50.0, 0.0), Qapf::Monzonite);
    assert_eq!(qapf(0.0, 95.0, 5.0, 0.0), Qapf::AlkaliFeldsparSyenite);
    assert_eq!(qapf(0.0, 3.0, 97.0, 0.0), Qapf::DioriteGabbroAnorthosite);
}

#[test]
fn qapf_boundaries_have_the_right_field_on_each_side() {
    // Q levels 5, 20, 60, 90 at P/(A+P) = 50 (the middle sector, 35-65).
    assert_eq!(run(qap(4.99, 50.0)), Qapf::Monzonite);
    assert_eq!(run(qap(5.01, 50.0)), Qapf::QuartzMonzonite);
    assert_eq!(run(qap(19.99, 50.0)), Qapf::QuartzMonzonite);
    assert_eq!(run(qap(20.01, 50.0)), Qapf::Monzogranite);
    assert_eq!(run(qap(59.99, 50.0)), Qapf::Monzogranite);
    assert_eq!(run(qap(60.01, 50.0)), Qapf::QuartzRichGraniticRock);
    assert_eq!(run(qap(89.99, 50.0)), Qapf::QuartzRichGraniticRock);
    assert_eq!(run(qap(90.01, 50.0)), Qapf::Quartzolite);
    // Radial lines 10, 35, 65, 90 at Q = 40.
    assert_eq!(run(qap(40.0, 9.99)), Qapf::AlkaliFeldsparGranite);
    assert_eq!(run(qap(40.0, 10.01)), Qapf::Syenogranite);
    assert_eq!(run(qap(40.0, 34.99)), Qapf::Syenogranite);
    assert_eq!(run(qap(40.0, 35.01)), Qapf::Monzogranite);
    assert_eq!(run(qap(40.0, 64.99)), Qapf::Monzogranite);
    assert_eq!(run(qap(40.0, 65.01)), Qapf::Granodiorite);
    assert_eq!(run(qap(40.0, 89.99)), Qapf::Granodiorite);
    assert_eq!(run(qap(40.0, 90.01)), Qapf::Tonalite);
    // F levels 10 and 60 at P/(A+P) = 30 (below F = 10: the 10-35 sector;
    // above: the 10-50 sector).
    assert_eq!(run(fap(9.99, 30.0)), Qapf::FoidBearingSyenite);
    assert_eq!(run(fap(10.01, 30.0)), Qapf::FoidMonzosyenite);
    assert_eq!(run(fap(59.99, 30.0)), Qapf::FoidMonzosyenite);
    assert_eq!(run(fap(60.01, 30.0)), Qapf::Foidolite);
    // Lower radials 10, 50, 90 at F = 35.
    assert_eq!(run(fap(35.0, 9.99)), Qapf::FoidSyenite);
    assert_eq!(run(fap(35.0, 10.01)), Qapf::FoidMonzosyenite);
    assert_eq!(run(fap(35.0, 49.99)), Qapf::FoidMonzosyenite);
    assert_eq!(run(fap(35.0, 50.01)), Qapf::FoidMonzodioriteMonzogabbro);
    assert_eq!(run(fap(35.0, 89.99)), Qapf::FoidMonzodioriteMonzogabbro);
    assert_eq!(run(fap(35.0, 90.01)), Qapf::FoidDioriteGabbro);
}

#[test]
fn a_value_exactly_on_a_line_goes_to_the_larger_q_f_or_plagioclase_side() {
    // Judgment in the module. Q = 5, A = P = 47.5: Q' = 5 exactly.
    assert_eq!(qapf(5.0, 47.5, 47.5, 0.0), Qapf::QuartzMonzonite);
    // A = 90, P = 10: P/(A+P) = 10 exactly, the syenite (7) side of the 10 line.
    assert_eq!(qapf(0.0, 90.0, 10.0, 0.0), Qapf::Syenite);
}

#[test]
fn mafic_minerals_scale_the_modes_without_changing_the_field() {
    // Half the rock mafic: every QAP mode halves, the ratios do not move.
    let (q, a, p, f) = qap(40.0, 50.0);
    assert_eq!(qapf(q / 2.0, a / 2.0, p / 2.0, f / 2.0), Qapf::Monzogranite);
    let (q, a, p, f) = fap(35.0, 70.0);
    assert_eq!(qapf(q / 2.0, a / 2.0, p / 2.0, f / 2.0), Qapf::FoidMonzodioriteMonzogabbro);
}

#[test]
fn above_ninety_percent_mafic_is_field_sixteen() {
    // M = 90 exactly is still on the diagram (it must not be used above 90).
    assert_eq!(qapf(0.0, 5.0, 5.0, 0.0), Qapf::Monzonite);
    assert_eq!(qapf(0.0, 4.99, 4.99, 0.0), Qapf::Ultramafic);
    assert_eq!(qapf(0.0, 0.0, 0.0, 0.0), Qapf::Ultramafic);
}

#[test]
fn quartz_with_feldspathoid_and_bad_modes_are_invalid() {
    assert_eq!(qapf(10.0, 30.0, 30.0, 5.0), Qapf::Invalid);
    assert_eq!(qapf(-1.0, 50.0, 50.0, 0.0), Qapf::Invalid);
    assert_eq!(qapf(0.0, f64::NAN, 50.0, 0.0), Qapf::Invalid);
    assert_eq!(qapf(0.0, f64::INFINITY, 50.0, 0.0), Qapf::Invalid);
    assert_eq!(Qapf::Invalid.name(), "invalid");
}
