use super::*;

const G: f64 = 9.80665;

fn tube_of(count: f64, slope: f64, length: f64) -> Tube {
    Tube {
        born: 0,
        host: (0, 0),
        count,
        length_m: length,
        width_m: 3.0,
        height_m: 5.0,
        slope_deg: slope,
        q_m3_s: 5.0,
        cooling_c_km: 0.6,
        downcut_m: 0.0,
        y_floor_m: 10.0,
        z_floor_m: 100.0,
        roof_m: 2.0,
        dry_m: 0.0,
        wt_m: 0.0,
        flooded_m: 0.0,
        state: State::Dry,
        filled: 0.0,
        unroofed: 0.0,
        born_yr: 0.0,
        dry_years: 0.0,
    }
}

#[test]
fn the_reference_lava_is_kilauea_iki_s1_with_a_vent_temperature_and_a_viscosity() {
    let set = Set::default();
    let r = reference_lava(&set);
    println!("[tube] reference lava (Kilauea Iki S-1, MgO {:.2}): vent {:.0} C, melt log10 eta {:.2} ({:.1} Pa s), apparent {:.1} Pa s with {:.0} % crystals, GRD range {}", r.mgo_wt, r.t_c, r.log10_eta_melt, pow(10.0, r.log10_eta_melt), r.eta_app_pa_s, 100.0 * set.phi_vent, r.in_range);
    assert!(r.t_c > 1100.0 && r.t_c < 1250.0);
    assert!(r.log10_eta_melt > 0.5 && r.log10_eta_melt < 3.0);
    assert!(r.eta_app_pa_s > pow(10.0, r.log10_eta_melt));
    assert!(r.in_range, "the reference lava is inside the GRD model's range");
}

#[test]
fn the_threshold_is_rowland_and_walkers_on_the_reference_and_falls_with_viscosity_and_slope() {
    let set = Set::default();
    let r = reference_lava(&set);
    let q0 = q_crit(&set, &r, set.slope_ref_deg);
    assert!((q0 - 7.5).abs() < 1.0e-9, "the reference lava on the reference slope is the middle of 5-10: {q0}");
    // a steeper slope, a cooler lava: lower threshold
    assert!(q_crit(&set, &r, 10.0) < q0);
    assert!(q_crit(&set, &r, 1.0) > q0);
    let cold = Lava { eta_app_pa_s: 10.0 * r.eta_app_pa_s, ..r };
    assert!(q_crit(&set, &cold, set.slope_ref_deg) < q0);
    // the threshold is the inverse of the viscosity
    assert!((q_crit(&set, &cold, set.slope_ref_deg) - 0.1 * q0).abs() < 1.0e-9);
    for l in split_lines(&set) {
        println!("[tube] {l}");
    }
}

#[test]
fn a_flow_over_the_threshold_makes_no_tube_and_one_under_it_does() {
    let set = Set::default();
    let r = reference_lava(&set);
    let aa = form(&set, &r, 50.0, 3.0, f64::INFINITY, G);
    assert!(!aa.pahoehoe && aa.no_tube.is_some() && aa.length_m == 0.0);
    let ok = form(&set, &r, 4.0, 3.0, f64::INFINITY, G);
    assert!(ok.pahoehoe && ok.no_tube.is_none() && ok.length_m > 1000.0);
    // flat ground: the tube stays full
    let flat = form(&set, &r, 4.0, 0.4, f64::INFINITY, G);
    assert!(flat.pahoehoe && !flat.drains && flat.no_tube.is_some());
    // an eruption of a day is no tube
    let mut short = set;
    short.eruption_days = 1.0;
    assert!(form(&short, &r, 4.0, 3.0, f64::INFINITY, G).no_tube.is_some());
    // the ground cuts a tube short
    let cut = form(&set, &r, 4.0, 3.0, 2000.0, G);
    assert!((cut.length_m - 2000.0).abs() < 1.0e-9 && cut.length_by == "ground");
}

#[test]
fn the_section_grows_with_the_flow_and_is_taller_on_a_steep_slope() {
    let set = Set::default();
    let r = reference_lava(&set);
    let a = section(&set, 1.0, r.eta_app_pa_s, 3.0, G, 280.0);
    let b = section(&set, 5.0, r.eta_app_pa_s, 3.0, G, 280.0);
    assert!(b.area_m2 > a.area_m2 && b.depth_m > a.depth_m);
    let flat = section(&set, 5.0, r.eta_app_pa_s, 0.5, G, 280.0);
    let steep = section(&set, 5.0, r.eta_app_pa_s, 8.0, G, 280.0);
    assert!(flat.height_m < steep.height_m);
    assert!(flat.downcut_m == 0.0 && steep.downcut_m > 0.0);
    // the downcut stops at the observed 2 months
    let long = section(&set, 5.0, r.eta_app_pa_s, 8.0, G, 3000.0);
    assert!((long.downcut_m - set.downcut_m_d * set.downcut_days).abs() < 1.0e-9);
    // a steep tube's stream is as deep as the same flow's on 3 degrees, shallower
    assert!(steep.depth_m < section(&set, 5.0, r.eta_app_pa_s, 3.0, G, 280.0).depth_m);
}

#[test]
fn the_heat_the_lava_has_to_give_runs_from_the_vent_to_the_bingham_onset_in_two_stages() {
    let set = Set::default();
    let r = reference_lava(&set);
    let (dh, dt) = enthalpy_to_stall(&set, &r);
    println!("[tube] reference lava: {:.1} kJ/kg to the Bingham onset over {dt:.1} C ({:.1} C of olivine only, then the three-phase cotectic)", dh * 1.0e-3, (r.t_c - vent_t_c(set.plag_in_mgo_wt)).max(0.0));
    assert!(dh > 5.0e4 && dh < 5.0e5, "{dh}");
    // a lava that is already on the cotectic has less to give than one that has an olivine stage to cool through? no: more of the
    // heat is in the cotectic's crystals, so the one with the olivine stage has the larger budget, and a cooler vent a smaller one
    let cool = Lava { t_c: r.t_c - 20.0, mgo_wt: set.plag_in_mgo_wt, ..r };
    let (dh2, dt2) = enthalpy_to_stall(&set, &cool);
    assert!(dh2 < dh && dt2 < dt + 20.0);
    // a lava as crystalline as the onset has nothing to give
    let mut done = set;
    done.phi_vent = set.phi_stall;
    let (dh3, _) = enthalpy_to_stall(&done, &cool);
    assert_eq!(dh3, 0.0);
}

#[test]
fn the_tubes_benchmarks_are_printed_against_the_sources() {
    let set = Set::default();
    let mut inside = 0usize;
    let b = benchmarks(&set, G);
    for x in &b {
        println!("[tube:bench] {:<75} model {:10.3} {:6} in [{:7.2}, {:7.2}] {} -- {}", x.label, x.model, x.unit, x.low, x.high, if x.inside { "inside" } else { "MISS" }, x.source);
        inside += usize::from(x.inside);
        assert!(x.model.is_finite(), "{}", x.label);
    }
    println!("[tube:bench] {inside} of {} inside their sources' ranges", b.len());
}

#[test]
fn the_roof_is_printed_against_the_measured_roofs() {
    // the roof of the modelled tube against Cooper & Kauahikaua's 177 extinct tubes and the Lava Beds ceilings, and its life under the ground between
    // channels' lowering (the measured 5-18 m/Myr) and under the column's mean denudation (25, 60, 280 m/Myr: the realm's present window and its deep-time columns)
    let set = Set::default();
    // the ground between channels: the flat land's 10 m/Myr (Montgomery & Brandon's E0), Haleakala's flow tops 8.5, Mackey et al.'s inferred 5, Jefferson's 11-18
    for (e_roof, e_col) in [(5.0, 25.0), (8.5, 25.0), (10.0, 25.0), (10.0, 60.0), (18.0, 280.0)] {
        let b = roof_benchmarks(&set, e_roof, e_col);
        println!("[tube:roof] column mean {e_col} m/Myr, roof's ground {e_roof} m/Myr:");
        for x in &b {
            println!("[tube:roof] {:<80} model {:9.3} {:4} in [{:6.2}, {:6.2}] {} -- {}", x.label, x.model, x.unit, x.low, x.high, if x.inside { "inside" } else { "outside" }, x.source);
            assert!(x.model.is_finite() && x.low <= x.high, "{}", x.label);
        }
    }
    // the roof's life is the roof over the lowering; no lowering, no life to report
    assert_eq!(roof_benchmarks(&set, 0.0, 0.0).len(), 4);
    let life = roof_benchmarks(&set, 10.0, 0.0).last().expect("a row").model;
    assert!((life - set.roof_m / 10.0).abs() < 1e-12);
}

#[test]
fn the_water_table_cuts_a_tube_by_its_floor_and_its_roof() {
    // a tube that starts 100 m over the sea and falls at 2 degrees runs under the table of 5 m after (100-5)/tan 2
    let t = tan(2.0f64.to_radians());
    let (d, w, f) = hydro_lengths(100.0, 2.0, 10_000.0, 5.0, 5.0);
    assert!((d - 95.0 / t).abs() < 1.0e-6 && (w - 5.0 / t).abs() < 1.0e-6 && (d + w + f - 10_000.0).abs() < 1.0e-9);
    assert_eq!(state_of(d, w, f), State::Partly, "a quarter of it is over the table");
    assert_eq!(state_of(96.0, 2.0, 2.0), State::Dry, "95 % or more over the table is dry");
    assert_eq!(state_of(50.0, 25.0, 25.0), State::Partly);
    assert_eq!(state_of(0.0, 5.0, 95.0), State::Flooded);
    let (d, w, f) = hydro_lengths(100.0, 2.0, 1000.0, 5.0, 5.0);
    assert_eq!((d, w, f), (1000.0, 0.0, 0.0));
    assert_eq!(state_of(d, w, f), State::Dry);
    // sunk under the table
    let (d, w, f) = hydro_lengths(-20.0, 2.0, 1000.0, 5.0, 5.0);
    assert_eq!((d, w, f), (0.0, 0.0, 1000.0));
    assert_eq!(state_of(d, w, f), State::Flooded);
    let mut tb = tube_of(1.0, 2.0, 1000.0);
    set_state(&mut tb, 3.0, 5.0);
    assert_eq!(tb.state, State::Flooded);
    set_state(&mut tb, 200.0, 5.0);
    assert_eq!(tb.state, State::Dry);
}

#[test]
fn the_lava_laid_over_a_tube_and_the_erosion_of_its_roof_account_for_every_tube() {
    let set = Set::default();
    let mut t = tube_of(100.0, 3.0, 5000.0);
    let (f1, u1) = settle(&set, &mut t, 5.0, 0.0);
    // a flow unit of cover leaves 1/e
    assert!((t.count - 100.0 * exp(-1.0)).abs() < 1.0e-9 && u1 == 0.0);
    assert!((100.0 - t.count - f1).abs() < 1.0e-9);
    // erosion past the roof takes them all
    let before = t.count;
    let (f2, u2) = settle(&set, &mut t, 0.0, 100.0);
    assert!(t.count == 0.0 && (u2 - before).abs() < 1.0e-9 && f2 == 0.0);
    assert!((t.filled + t.unroofed - 100.0).abs() < 1.0e-9, "the tubes lost are the tubes made");
    // no cover, no erosion: nothing is lost
    let mut s = tube_of(7.0, 3.0, 5000.0);
    assert_eq!(settle(&set, &mut s, 0.0, 0.0), (0.0, 0.0));
    assert_eq!(s.count, 7.0);
}

#[test]
fn the_share_of_an_epochs_tubes_alive_at_its_end_falls_with_the_lava_and_the_erosion() {
    let set = Set::default();
    // nothing laid, nothing eroded: all
    assert!((birth_survival(&set, 0.0, 2.0e7, 0.0) - 1.0).abs() < 1.0e-12);
    // 1000 m laid over 20 Myr: 1 / (lam T) = flow unit / cover
    let s = birth_survival(&set, 1000.0, 2.0e7, 0.0);
    assert!((s - set.flow_unit_m / 1000.0 * (1.0 - exp(-1000.0 / set.flow_unit_m))).abs() < 1.0e-9, "{s}");
    // erosion of 50 m/Myr takes the roof of 2 m in 40 kyr: the share is 40 kyr / 20 Myr
    let e = birth_survival(&set, 0.0, 2.0e7, 5.0e-5);
    assert!((e - 4.0e4 / 2.0e7).abs() < 1.0e-9, "{e}");
    assert!(birth_survival(&set, 1000.0, 2.0e7, 5.0e-5) <= s);
}

#[test]
fn a_cooler_more_viscous_lava_goes_aa_at_a_lower_flow() {
    let set = Set::default();
    let r = reference_lava(&set);
    // an arc-like andesite (SiO2 58, MgO 4): GRD says it is far more viscous
    let ox = Oxides::from_pairs(&[
        (Ox::SiO2, 58.0),
        (Ox::TiO2, 0.9),
        (Ox::Al2O3, 17.0),
        (Ox::FeO, 7.0),
        (Ox::MnO, 0.15),
        (Ox::MgO, 4.0),
        (Ox::CaO, 7.5),
        (Ox::Na2O, 3.3),
        (Ox::K2O, 1.2),
        (Ox::P2O5, 0.2),
    ]);
    let a = lava_of(&set, &ox).expect("an andesite has a model");
    println!("[tube] andesite: vent {:.0} C, melt log10 eta {:.2}, threshold {:.4} m3/s on 3 deg (basalt {:.2})", a.t_c, a.log10_eta_melt, q_crit(&set, &a, 3.0), q_crit(&set, &r, 3.0));
    assert!(a.eta_app_pa_s > 10.0 * r.eta_app_pa_s);
    assert!(q_crit(&set, &a, 3.0) < 0.1 * q_crit(&set, &r, 3.0));
}

// ---------------------------------------------------------------------------
// The island chain's tubes (island.rs `tubes_step`)
// ---------------------------------------------------------------------------

mod chain {
    use super::*;
    use crate::world::chem::island;
    use std::sync::OnceLock;

    fn short() -> &'static island::Ledger {
        static RUN: OnceLock<island::Ledger> = OnceLock::new();
        RUN.get_or_init(|| island::run(22, 200_000.0, 10_000.0, &island::Settings::default()))
    }

    /// The chain's tubes in one line: the most it held at once (count, km, dry and flooded km, walkable), what it held at the end.
    fn chain_summary(l: &island::Ledger, what: &str) {
        let peak = l.rows.iter().max_by(|a, b| a.tube.count.partial_cmp(&b.tube.count).unwrap_or(std::cmp::Ordering::Equal)).map(|r| (r.step, r.tube)).unwrap_or_default();
        let end = l.rows.last().map(|r| r.tube).unwrap_or_default();
        let pahoehoe_steps = l.rows.iter().filter(|r| r.tube.pahoehoe && r.tube.erupted).count();
        let aa_steps = l.rows.iter().filter(|r| !r.tube.pahoehoe && r.tube.erupted && r.tube.q_m3_s > 0.0).count();
        println!(
            "[tube:chain-summary] {what}: pahoehoe steps {pahoehoe_steps}, aa steps {aa_steps}; peak at step {}: {:.2} tubes, {:.1} km ({:.1} dry, {:.1} at the water table, {:.1} flooded), {:.2} walkable; at the end {:.2} tubes, {:.1} km; made {:.0}, filled {:.0}, unroofed {:.1}",
            peak.0, peak.1.count, peak.1.length_km, peak.1.dry_km, peak.1.wt_km, peak.1.flooded_km, peak.1.walkable, end.count, end.length_km, l.tubes_made, l.tubes_filled, l.tubes_unroofed
        );
    }

    fn print_chain(l: &island::Ledger, what: &str) {
        chain_summary(l, what);
        println!("[tube:chain] {what}: {} steps, tubes made {:.1}, filled {:.1}, unroofed {:.1}", l.rows.len(), l.tubes_made, l.tubes_filled, l.tubes_unroofed);
        for r in &l.rows {
            let t = &r.tube;
            println!(
                "[tube:chain] step {:2} top {:8.1} m  Q {:.3} m3/s (aa over {:.3}) slope {:.2} deg {} {}  one tube {:.2} km {:.2} x {:.2} m cooling {:.2} C/km by {:<6} | made {:9.1} lost {:9.1} | holds {:8.2} (dry {:.2} partly {:.2} flooded {:.2}) {:.2} km, walkable {:.2}",
                r.step, r.top_m, t.q_m3_s, t.q_crit_m3_s, t.slope_deg, if t.pahoehoe { "pahoehoe" } else { "aa      " }, t.no_tube.unwrap_or(""), t.length_m * 1.0e-3, t.width_m, t.height_m, t.cooling_c_km, t.length_by, t.made, t.filled + t.unroofed, t.count, t.dry, t.partly, t.flooded, t.length_km, t.walkable
            );
        }
    }

    #[test]
    fn the_chains_tubes_are_made_lost_and_held_to_the_last_one_and_the_book_is_exact() {
        let l = short();
        print_chain(l, "seed 22, 200 kyr");
        assert!(l.error.is_none(), "{:?}", l.error);
        assert!(l.rows.iter().all(|r| r.book_ok), "the book");
        // every tube made is held, filled or unroofed
        let held: f64 = l.tubes.iter().map(|t| t.count).sum();
        let tol = 1.0e-6 * l.tubes_made.max(1.0);
        assert!((l.tubes_made - l.tubes_filled - l.tubes_unroofed - held).abs() < tol, "made {} filled {} unroofed {} held {}", l.tubes_made, l.tubes_filled, l.tubes_unroofed, held);
        // the peak the ledger kept is the most the rows ever held
        let most = l.rows.iter().map(|r| r.tube.count).fold(0.0f64, f64::max);
        let kept: f64 = l.tubes_peak.iter().map(|t| t.count).sum();
        assert!((most - kept).abs() < 1.0e-6 * most.max(1.0), "peak {most} kept {kept}");
        // the last row's own sums are the families'
        let last = l.rows.last().unwrap().tube;
        assert!((last.count - held).abs() < 1.0e-6 * held.max(1.0));
        assert!((last.dry + last.partly + last.flooded - last.count).abs() < 1.0e-6 * held.max(1.0));
        // a tube is a void: the layers and the sea of the book are not changed by it (the book is the island's own, exact above)
        for t in &l.tubes {
            assert!(t.count > 0.0 && t.length_m > 0.0 && t.width_m > 0.0 && t.height_m > 0.0);
            assert!((t.dry_m + t.wt_m + t.flooded_m - t.length_m).abs() < 1.0e-6 * t.length_m);
        }
    }

    #[test]
    fn the_chains_json_carries_the_tubes() {
        let j = island::to_json(short());
        assert!(j.contains("\"tubes\":[") && j.contains("\"tubes_peak\":[") && j.contains("\"tubes_made\":") && j.contains("\"tubes\":{\"erupted\""));
        let open = j.matches('{').count();
        let close = j.matches('}').count();
        assert_eq!(open, close, "the braces balance");
    }

    #[test]
    fn a_volcano_whose_flow_is_over_the_threshold_makes_aa_and_no_tubes() {
        let mut set = island::Settings::default();
        set.tubes.q_crit_ref_m3_s = 0.01;
        let l = island::run(22, 60_000.0, 10_000.0, &set);
        assert!(l.error.is_none(), "{:?}", l.error);
        assert!(l.rows.iter().all(|r| r.book_ok));
        let r = &l.rows.iter().rev().find(|r| r.tube.q_m3_s > 0.0).expect("an eruption on land").tube;
        println!("[tube:chain] threshold 0.01 m3/s: Q {:.1} m3/s against {:.3}: {} {:?}", r.q_m3_s, r.q_crit_m3_s, if r.pahoehoe { "pahoehoe" } else { "aa" }, r.no_tube);
        assert!(l.tubes.is_empty() && !r.pahoehoe && r.q_m3_s > r.q_crit_m3_s);
    }

    #[test]
    fn with_the_tubes_off_the_chain_is_as_it_was() {
        let mut set = island::Settings::default();
        set.tubes.on = false;
        let l = island::run(22, 40_000.0, 10_000.0, &set);
        assert!(l.tubes.is_empty() && l.tubes_made == 0.0);
        let on = island::run(22, 40_000.0, 10_000.0, &island::Settings::default());
        // the tubes are voids: the island's moles and its books are the same with them or without
        assert_eq!(l.book1, on.book1);
        assert_eq!(l.rows.last().unwrap().reservoirs, on.rows.last().unwrap().reservoirs);
    }

    #[test]
    fn the_long_chain_sinks_its_tubes_under_the_water_table() {
        let l = island::run_long(22);
        print_chain(l_ref(&l), "seed 22, the 3 Myr run (the Big Island's load)");
        assert!(l.error.is_none(), "{:?}", l.error);
        assert!(l.rows.iter().all(|r| r.book_ok));
        let held: f64 = l.tubes.iter().map(|t| t.count).sum();
        assert!((l.tubes_made - l.tubes_filled - l.tubes_unroofed - held).abs() < 1.0e-6 * l.tubes_made.max(1.0));
    }

    fn l_ref(l: &island::Ledger) -> &island::Ledger {
        l
    }

    #[test]
    fn the_chain_at_the_measured_interfluve_rate_is_printed_against_its_own_30() {
        // PRINTED sensitivity, nothing changed: island.rs `erosion_m_myr` is 30 m/Myr (the basins' range, Ferrier et al. 2013); the ground between channels is
        // lowered at 5-18 m/Myr (young-lava-erosion.md 4, 5, 1). What the chain holds at 10 m/Myr, the flat land's E0, is printed beside it. The tubes are
        // voids, so the books are the same; the roofs last longer, never shorter.
        let old = island::Settings::default();
        let new = island::Settings { erosion_m_myr: 10.0, ..island::Settings::default() };
        let (a, b) = (island::run(22, 200_000.0, 10_000.0, &old), island::run(22, 200_000.0, 10_000.0, &new));
        chain_summary(&a, &format!("seed 22, 200 kyr, erosion {} m/Myr (the default)", old.erosion_m_myr));
        chain_summary(&b, "seed 22, 200 kyr, erosion 10 m/Myr (measured interfluve)");
        assert_eq!(a.book1, b.book1);
        assert!(b.tubes_unroofed <= a.tubes_unroofed + 1.0e-9);
        let la = island::run_long(22);
        let lb = island::run_schedule(22, &island::LONG_SCHEDULE, &island::Settings { erosion_m_myr: 10.0, ..island::Settings::long_run() });
        chain_summary(&la, "seed 22, 3 Myr, the default erosion");
        chain_summary(&lb, "seed 22, 3 Myr, erosion 10 m/Myr (measured interfluve)");
        assert_eq!(la.book1, lb.book1);
        assert!(lb.tubes_unroofed <= la.tubes_unroofed + 1.0e-9);
        for (x, y) in la.rows.iter().zip(lb.rows.iter()).filter(|(x, _)| x.t_years >= 4.0e5) {
            println!("[tube:chain] t {:9.0} yr: tubes held {:6.2} ({} m/Myr) -> {:6.2} (10 m/Myr)", x.t_years, x.tube.count, old.erosion_m_myr, y.tube.count);
        }
        assert!(la.rows.iter().zip(lb.rows.iter()).all(|(x, y)| y.tube.count >= x.tube.count - 1.0e-9), "a slower lowering never holds fewer tubes");
    }
}

#[test]
fn the_birth_window_is_the_old_survival_on_a_shorter_clock_and_names_the_oldest_tube() {
    let set = Set::default();
    // the epoch's own: 20 Myr, 200 m of lava over it, 100 m/Myr: the roof (2 m) lasts 20 kyr
    let (s_epoch, a_epoch) = birth_window(&set, 0.0, 2.0e7, 1.0e-4);
    assert_eq!(s_epoch, birth_survival(&set, 0.0, 2.0e7, 1.0e-4));
    assert!((a_epoch - 2.0 / 1.0e-4).abs() < 1.0e-6, "the roof is gone after roof / E: {a_epoch}");
    // the shield's life: 1 Myr, 150 m of lava over it, the same erosion: the lava outpaces the rain (1.5e-4 against 1e-4 m/yr), no tube is
    // unroofed, and the lava over a tube is the cover that fills it (the survivors are the youngest few flow units)
    let (s_win, a_win) = birth_window(&set, 150.0, 1.0e6, 1.0e-4);
    println!("[clock] tubes alive at the end: epoch {:.5} (oldest {a_epoch:.0} yr), window {s_win:.5} (oldest {a_win:.0} yr)", s_epoch);
    assert_eq!(a_win, 1.0e6, "the lava keeps the roofs on: age is the window's");
    assert!(s_win > 0.0 && s_win < 0.1, "most are filled by the lava laid over them: {s_win}");
    // with no lava over them and a 20 kyr roof, a window of 1 Myr keeps 20 times the share a 20 Myr epoch does
    let (w1, _) = birth_window(&set, 0.0, 1.0e6, 1.0e-4);
    let (e1, _) = birth_window(&set, 0.0, 2.0e7, 1.0e-4);
    assert!((w1 / e1 - 20.0).abs() < 1.0e-9, "{w1} {e1}");
    // no window, no cover: all survive; no years: the old answer
    assert_eq!(birth_window(&set, 0.0, 0.0, 1.0e-4), (1.0, 0.0));
}

/// MANTLE PLUMES v8 (4): the vent's temperature is Helz & Thornber's glass thermometer, 20.1 MgO + 1014 C (Gerlach 1993 Eqn. 3;
/// Fabbrizio & Spillar 2020 Eq. 1), the one Helz et al. 2003's stages are read on: their plagioclase-in, "7.00 to 7.12 weight
/// percent MgO (T = 1,155-1,157 C)", is the module's `plag_in_mgo_wt` at 1155-1157 C; off (`helz_thornber`), Beattie's olivine
/// liquidus as to the v7 (6 C under that range).
#[test]
fn v8_the_vent_is_helz_and_thornbers() {
    let set = Set::default();
    assert!(set.helz_thornber);
    let r = reference_lava(&set);
    assert!((r.t_c - (20.1 * r.mgo_wt + 1014.0)).abs() < 1e-9, "{}", r.t_c);
    let t_plag = vent_t_c_of(&set, set.plag_in_mgo_wt);
    assert!(t_plag >= 1155.0 && t_plag <= 1157.0, "plagioclase-in at {t_plag} C");
    let off = Set { helz_thornber: false, ..set };
    let r0 = reference_lava(&off);
    assert!((r0.t_c - vent_t_c_beattie(r0.mgo_wt)).abs() < 1e-9);
    let t0 = vent_t_c_of(&off, off.plag_in_mgo_wt);
    println!("[tube v8] reference lava MgO {:.2}: vent {:.1} C (Beattie, v7: {:.1} C); plagioclase-in {:.1} C (v7 {:.1} C; Helz et al. 2003: 1155-1157 C)", r.mgo_wt, r.t_c, r0.t_c, t_plag, t0);
    assert!(t0 < 1155.0);
}

// ---------------------------------------------------------------------------
// MANTLE PLUMES v9 (6): the realm degasses its extrusive melt at the vent's temperature
// ---------------------------------------------------------------------------

/// v9 (6): seed 22's N=16 realm with its degassing temperature from the tubes' vent thermometer (`Set::realm_degas`, Helz &
/// Thornber) against the Beattie line it used to the v8: what moves (the water degassed per epoch and in all, the sea's
/// and the air's hydrogen, the crust made). Both runs keep their book (`Realm::run` checks it every epoch).
#[test]
#[ignore]
fn v9_the_realm_degasses_at_the_vent_temperature() {
    use crate::world::chem::realm::{Realm, Settings as RealmSet, World};
    use std::sync::Arc;
    let n: i32 = std::env::var("REALM_N").ok().and_then(|v| v.parse().ok()).unwrap_or(16);
    let w = Arc::new(World::of_seed(22, &RealmSet::default()));
    let mut runs = Vec::new();
    for on in [false, true] {
        let mut set = RealmSet { grid_n: n, ..RealmSet::default() };
        set.tubes.realm_degas = on;
        let mut r = Realm::new(w.clone(), &set).expect("the realm");
        let t = std::time::Instant::now();
        r.run().expect("the epochs");
        println!("[tube v9 realm] realm_degas {on}: N={n}, {} epochs in {:.0} s", r.rows.len(), t.elapsed().as_secs_f64());
        runs.push(r);
    }
    let (a, b) = (&runs[0], &runs[1]);
    let (mut ta, mut tb) = (0i128, 0i128);
    for (ra, rb) in a.rows.iter().zip(&b.rows) {
        ta += ra.h2o_degassed_mol;
        tb += rb.h2o_degassed_mol;
        println!("[tube v9 realm] epoch {}: water degassed {:.4e} mol (Beattie) -> {:.4e} mol (Helz & Thornber), {:+.3} %; crust made {:.1} -> {:.1} m", ra.t, ra.h2o_degassed_mol as f64, rb.h2o_degassed_mol as f64, 100.0 * (rb.h2o_degassed_mol as f64 / (ra.h2o_degassed_mol as f64).max(1.0) - 1.0), ra.crust_made_m, rb.crust_made_m);
    }
    let h = crate::world::matter::El::H as usize;
    println!("[tube v9 realm] all epochs: water degassed {:.4e} -> {:.4e} mol ({:+.3} %); sea H {} -> {}; air H {} -> {}", ta as f64, tb as f64, 100.0 * (tb as f64 / (ta as f64).max(1.0) - 1.0), a.sea[h], b.sea[h], a.air[h], b.air[h]);
}
