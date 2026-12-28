use super::*;

/// The kept record parses, has the realm's 25 spots (its start and every epoch's end), the parcel in every one, and the drive's tables are
/// as long as the history.
///
/// REALM IRON v5 restates the claim at GLOBE LAND v19. The kept record is the default globe's (`Land::standard()`): v19, the v18 land with
/// subduction initiated only where it is forced. On it the realm's parcel (4923) is a continental parcel found in EVERY spot (25 of 25, from
/// -480 Myr), so `of_spots` stands nothing in. The v18 record's parcel (89692) was born at -380 Myr (spot 5) after ten epochs over deep sea:
/// with every initiation spontaneous the continent there broke up; with initiation only where forced it holds, and the realm sits on it from
/// the start. The test holds the exact claims: the count, found in every spot, sea and uplift 0 at spot 0, today's latitude within half a cell
/// of the weather's, and the text round-trips.
#[test]
fn the_kept_record_of_seed_22_reads() {
    let d = Drive::kept(22).expect("seed 22's record is kept and made by this globe's version");
    assert_eq!(d.spots.len(), super::super::super::geology::EPOCHS + 1);
    assert_eq!(d.epochs.len(), super::super::super::geology::EPOCHS);
    assert_eq!(d.sea_m.len(), d.spots.len());
    assert_eq!(d.sea_m[0], 0.0);
    assert_eq!(d.uplift_m[0], 0.0);
    let nfound = d.spots.iter().filter(|s| s.found).count();
    assert!(d.spots.iter().all(|s| s.found), "the v19 default's realm parcel is found in every spot: found in {nfound} of {}", d.spots.len());
    // today's latitude is the weather's (`present_lat_deg`) within half a cell
    let now = d.spots.last().unwrap();
    let want = present_lat_deg(22).unwrap();
    assert!((now.lat_deg - want).abs() <= 0.5 * d.spacing_km / 111.19 + 1e-6, "realm now at {} against {}", now.lat_deg, want);
    // the text round-trips
    let again = Drive::parse(&d.record_text()).unwrap();
    assert_eq!(again.record_text(), d.record_text());
    assert_eq!(again.spots.len(), d.spots.len());
    println!("{}", d.table());
}

/// The kept record is the globe's: a live run of seed 22's globe at the record's n gives the same record (slow: the
/// globe runs twice, ~4 min on 12 threads). Set ONEHIST_WRITE=1 to write the live record over the kept one.
#[test]
#[ignore]
fn the_kept_record_is_the_globes() {
    globe::set_threads(12);
    let live = Drive::live(22, 64);
    let text = live.record_text();
    if std::env::var("ONEHIST_WRITE").is_ok_and(|v| v == "1") {
        let p = concat!(env!("CARGO_MANIFEST_DIR"), "/src/world/chem/realm_globe/seed22-n64.txt");
        let p = std::env::var("ONEHIST_PATH").unwrap_or(p.to_string());
        std::fs::write(&p, &text).unwrap();
        println!("written {p}");
    }
    println!("{}", live.table());
    let kept = Drive::kept(22).expect("kept");
    assert_eq!(kept.record_text(), text, "the kept record is not this globe's: make it again (ONEHIST_WRITE=1)");
}

/// REALM IRON v3 (diagnostic): the seed's record under the GLOBE LAND preset `GLOBE_LAND` (v14 for the realm's re-measure), written to
/// `ONEHIST_PATH` (default target/planet-cache/realmiron3/rec/seed22-n64-<preset>.txt); `REALM_SEED` (default 22) makes another seed's record. The realm then plays it with `REALM_GLOBE_RECORD=<path>`.
/// The record under `Land::standard()` (the default globe) is the kept one (`the_kept_record_is_the_globes`). Run: GLOBE_CACHE=0 GLOBE_LAND=v14 <bin> --ignored --exact
/// world::chem::realm_globe::tests::the_record_under_a_land_preset --nocapture
#[test]
#[ignore]
fn the_record_under_a_land_preset() {
    globe::set_threads(std::env::var("GLOBE_THREADS").ok().and_then(|v| v.parse().ok()).unwrap_or(12));
    let land = globe::Land::from_env();
    let seed: u32 = std::env::var("REALM_SEED").ok().and_then(|v| v.parse().ok()).unwrap_or(22);
    let live = Drive::live_with(seed, 64, land);
    let text = live.record_text();
    let tag = std::env::var("GLOBE_LAND").unwrap_or_else(|_| "off".to_string());
    let p = std::env::var("ONEHIST_PATH").unwrap_or(format!("target/planet-cache/realmiron3/rec/seed{seed}-n64-{tag}.txt"));
    if let Some(dir) = std::path::Path::new(&p).parent() {
        let _ = std::fs::create_dir_all(dir);
    }
    std::fs::write(&p, &text).unwrap();
    println!("written {p}");
    println!("{}", live.table());
    // the text keeps 6 decimals: it reads back to the record it was made from
    assert_eq!(Drive::parse(&text).unwrap().record_text(), text);
    if seed == 22 && land == globe::Land::standard() && std::env::var("REALM_GLOBE_RECORD").is_err() {
        assert_eq!(Drive::kept(22).expect("kept").record_text(), text, "Land::standard() is the kept record");
    }
}

/// The old globe's record of seed 22 (`fixtures/seed22-n64-old-globe.txt`: the kept record until the realm followed the default globe; its body byte for
/// byte, its version word 7): a parcel on continent in every spot with a footprint at every ground, stretched at -56 Ma.
fn old_record() -> Arc<Drive> {
    Arc::new(Drive::parse(include_str!("fixtures/seed22-n64-old-globe.txt")).expect("the old globe's record parses"))
}

/// ONE HISTORY on (the realm's default is off: `Settings::globe`): seed 22's realm at N=32 plays the globe's history in `drive`. Every
/// epoch's sites are the globe's (no arc, ridge where it has none), the continental columns' mean height above the sea is
/// the globe's footprint mean at every ground (to a metre) but those in `unpinned`, which have no continental crust in the footprint (`Spot::foot_cont_m`
/// is NaN: nothing to hold the continents to, and `World::on_globe` leaves them as the realm's own ground has them), the sea moved by the globe's change,
/// and the book is exact. `wants_arc`: the record has an epoch with an arc and the realm makes arc sites (the old globe's record: a parcel on a
/// collision coast) or it has none and the realm makes none (the v19 default's: a continental-interior parcel). Returns the grounds not held.
fn n32_on_the_globe(drive: Arc<Drive>, pin_load: bool, wants_arc: bool) -> Vec<usize> {
    use super::super::realm::{Realm, Settings, Site, World};
    use crate::world::geology::{Crust, EPOCHS};
    let set = Settings { grid_n: 32, globe: true, pin_load, ..Settings::default() };
    let w = Arc::new(World::of_seed_on(22, &set, Some(drive)));
    let d = w.drive.clone().expect("the globe drives seed 22's realm");
    for t in 0..EPOCHS {
        let e = d.epochs[t];
        let n = |s: Site| w.site[t].iter().filter(|&&x| x == s as u8).count();
        if !e.arc {
            assert_eq!(n(Site::Arc), 0, "epoch {t}: arc sites where the globe has no arc");
        }
        if !e.ridge {
            assert_eq!(n(Site::Ridge), 0, "epoch {t}: ridge sites where the globe has no ridge");
        }
    }
    let has_arc = d.epochs.iter().any(|e| e.arc);
    assert_eq!(has_arc, wants_arc, "the record's arc epochs: the globe has an arc over the parcel = {has_arc}");
    assert_eq!((0..EPOCHS).any(|t| w.site[t].iter().any(|&x| x == Site::Arc as u8)), has_arc, "the realm makes arc sites exactly where the globe has an arc");
    let mut r = Realm::new(w, &set).expect("the realm");
    let b0 = r.book().unwrap();
    r.run().expect("the epochs");
    assert!(r.book().unwrap().same(&b0).is_ok(), "the book broke on the globe's history");
    let cont: Vec<usize> = (0..r.cols.len()).filter(|&c| r.cols[c].crust != Crust::Ocean).collect();
    assert!(!cont.is_empty());
    let mut unpinned = Vec::new();
    for k in 1..=EPOCHS {
        let mean = cont.iter().map(|&c| r.elev[k][c]).sum::<f64>() / cont.len() as f64;
        let want = d.spots[k].foot_cont_m;
        println!("[one history] ground {k:2}: continental mean {mean:7.1} m, the globe's {want:7.1} m; sea {:7.1} m (the globe's change {:6.1})", r.sea_level_m[k], d.sea_m[k]);
        if want.is_finite() {
            assert!((mean - want).abs() <= 1.0, "ground {k}: the continents stand {mean} m, the globe's {want} m");
        } else {
            unpinned.push(k);
        }
    }
    unpinned
}

/// ONE HISTORY on the OLD globe's record (the fixture): the realm holds the globe's footprint mean at every one of the 24 grounds, to a metre, as this
/// test read it on the kept record until the realm followed the default globe.
#[test]
fn n32_the_realm_on_the_globe_holds_the_globes_mean_and_runs_its_sites() {
    let unpinned = n32_on_the_globe(old_record(), super::super::realm::Settings::default().pin_load, true);
    assert!(unpinned.is_empty(), "the old record has continent under the footprint at every ground: {unpinned:?}");
}

/// ONE HISTORY on the kept record, the default globe's (REALM IRON v4; restated at GLOBE LAND v19): the same claims at every ground, since the v19
/// record's parcel (4923) is continental in every spot: the realm holds the globe's footprint mean to a metre at all 24 grounds (nothing unpinned),
/// the globe has no arc over it and the realm makes no arc site, and the book is exact. (The v18 record's parcel stood in the sea until -260 Myr: grounds
/// 1-11 were unpinned then.)
#[test]
fn n32_the_realm_on_the_default_globe_holds_the_footprint_where_it_has_continent_and_runs_its_sites() {
    let unpinned = n32_on_the_globe(Drive::kept(22).expect("the kept record"), false, false);
    assert!(unpinned.is_empty(), "the v19 record has continent under the footprint at every ground: unpinned {unpinned:?}");
}

/// GLOBE LAND v19 (diagnostic, asserts nothing): the realm on the kept record with its books kept, epoch by epoch, until a path drives a
/// reservoir under zero: every path's change of the sea's C and O (moles; a path that leaves the sea with more than half a C per O is the
/// one that gives `relax_sea` more CO2 than the sea's oxygen can carry). Run: <bin> --exact --nocapture sea_carbon_by_path
#[test]
#[ignore]
fn sea_carbon_by_path() {
    use super::super::realm::{Realm, Settings, World};
    use crate::world::geology::EPOCHS;
    use crate::world::matter::El;
    let set = Settings { grid_n: 32, globe: true, ..Settings::default() };
    let w = Arc::new(World::of_seed_on(22, &set, Some(Drive::kept(22).expect("the kept record"))));
    let mut r = Realm::new(w, &set).expect("the realm");
    r.keep_books = true;
    // `ResBook` is by element index (`El as usize`: the book's own order)
    let (c, o) = (El::C as usize, El::O as usize);
    for t in 0..EPOCHS {
        let before = (r.sea[c] as i128, r.sea[o] as i128);
        match r.step() {
            Ok(_) => {}
            Err(e) => {
                println!("[sea carbon] epoch {t} FAILED: {e}");
                break;
            }
        }
        let after = (r.sea[c] as i128, r.sea[o] as i128);
        println!("[sea carbon] epoch {t}: sea C {:+.4e} (to {:.4e}), O {:+.4e} (to {:.4e})", after.0 - before.0, after.0 as f64, after.1 - before.1, after.1 as f64);
        let mut v: Vec<_> = r.books.iter().filter(|b| b.t == t && (b.d[2][c] != 0 || b.d[2][o] != 0)).collect();
        v.sort_by_key(|b| std::cmp::Reverse(b.d[2][c].unsigned_abs()));
        for b in v.iter().take(12) {
            let ratio = if b.d[2][c] > 0 { b.d[2][o] as f64 / b.d[2][c] as f64 } else { f64::NAN };
            println!("[sea carbon]   {:<18} sea C {:+.4e}  O {:+.4e}  O/C {:.2}", b.path, b.d[2][c] as f64, b.d[2][o] as f64, ratio);
        }
    }
}
