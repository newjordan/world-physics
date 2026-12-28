//! ONE HISTORY: the realm's epochs driven by the globe's history at the realm's place.
//!
//! The globe (`world::globe`, version 6) carries the planet's crust on plates through the realm's 24 epochs; the realm
//! (`chem::realm`) is a 240 x 176 km window of it at 1 km. Until this module the realm made its own history: its
//! tectonic setting from the old geology's seeded plates (two plate layouts, switched at epoch 10), its sea at a fixed
//! datum, no uplift but its own orogen's, its latitude the planet's mean. Now, for a seed whose record is kept here:
//!
//! * THE RECORD (`Drive::record_text`, kept as `realm_globe/seed<seed>-n<n>.txt`): the planet chooses the realm's
//!   parcel (`voxel_planet::realm_cell`, at the latitude the weather fixed today), and `Globe::history_at` follows that
//!   parcel through the globe's run, taking a `globe::Spot` at the realm's start and at each epoch's end: its plate,
//!   crust, margin, height, the sea's level, and the nearest boundary of each kind (ridge, rift, trench on its side or
//!   under it, collision) with its distance, bearing and rate. The record is kept as text so a realm run does not run the
//!   globe (a run is minutes); `the_kept_record_is_the_globes` checks it against a live run.
//! * THE SETTING (`EpochDrive`). An epoch takes the globe's boundaries at its end. The map stays the old geology's
//!   layout of plates and seams: that is the detail the globe cannot give at its 171 km cells (stated rule: the map's
//!   seams stand for the globe's boundary within the window; the globe says whether each kind runs, and how fast).
//!   - a trench runs on the map where the globe has one within the WINDOW (the map's half diagonal, 148 km, plus half a
//!     globe cell: a boundary that close may cross the map), or the realm's own plate overrides one within the arc's
//!     reach;
//!   - the arc runs where the realm's plate overrides a trench within `ARC_FAR_KM` (Wikipedia, Subduction, "Arc
//!     magmatism": "one hundred to two hundred kilometers from the trench"; `source notes: one-history.md`) plus
//!     the window;
//!   - ridges run where the globe has a ridge or a rift within the window;
//!   - the sea floor on the map moves through it (turns over) where any of those runs or another plate's sea lies
//!     within the window; else the floor is the realm's own plate's (a passive margin): it stays and gathers what the
//!     land and the shelf lay on it;
//!   - the map's plate layout is the old geology's age that has a converging seam where a trench or arc runs, its
//!     diverging age where only ridges run;
//!   - off-map floor arrives at the age of the other plates' floor round the realm on the globe (`Spot::floor_age_myr`)
//!     instead of a draw from the planet's triangle; ridges spread at the globe's own rate across the nearest ridge or
//!     rift; trenches close at the globe's rate across the nearest trench.
//! * THE GROUND. The sea's level moves with the globe's (`Spot::sea_m`, solved from the world's water over its basins),
//!   from epoch 0's. The continental columns' mean height above the sea is the globe's continental mean over the
//!   footprint (`Spot::foot_cont_m`: the globe's isostasy of its own column, its thickening, stretching, the rifted
//!   margin's heat and its erosion in it) at every ground: `Realm::ground_next` shifts every continental column's
//!   reference by one height (`Realm::globe_off_m`) until the mean is the globe's to half a metre (stated rule: the
//!   globe's cell is the map's size, so it gives the mean, the realm the relief within it). At the start the old map's
//!   heights are shifted the same way. The realm's orogen shortens its belts only in the epochs the globe has a
//!   trench or a collision within the window, at Habel's share of the planet's convergence (the globe's boundary rates
//!   reach 155 mm/yr, which at 1/8 is past Oncken's 4-14 mm/yr: the belt's own rate is detail the globe's cell does not
//!   give). `Drive::uplift_m` (the parcel's tectonic uplift: the dry height's change with the globe's booked wear added
//!   back) is printed in the table, not applied: the held mean already carries it.
//! * THE CLIMATE. Each epoch's latitude is the realm's parcel's on the globe (mean of the epoch's two ends).
//!
//! NOT IN IT (said, not hidden): the globe has no plumes, so the realm's hot spot is still the old geology's; the map's
//! seams are still the old geology's geometry; the map's ocean columns keep Earth's GDH1 depths under the realm's sea
//! (the globe's seed-22 ocean stands ~1 km shallower against its own sea, which is 748 m under Earth's frame); a seed
//! with no kept record plays the realm's own history as before.

use std::sync::Arc;

use super::super::globe::{self, Bound, Globe, Margin, Near, Spot, BOUNDS};
use super::super::settings::Settings as WorldSettings;
use super::super::voxel_planet::{present_lat_deg, realm_cell};

/// Wikipedia, "Subduction" (fetched 2026-12-02): arc magmatism "one hundred to two hundred kilometers from the trench".
pub const ARC_FAR_KM: f64 = 200.0;
/// The globe's orogen width (`globe::OROGEN_M`, 650 km): a collision that close shortens the realm's crust on the globe.
pub const OROGEN_KM: f64 = 650.0;
/// Half the realm map's diagonal, km (240 x 176 km).
pub fn half_diagonal_km() -> f64 {
    0.5 * (globe::FOOT_KM.0 * globe::FOOT_KM.0 + globe::FOOT_KM.1 * globe::FOOT_KM.1).sqrt()
}

/// The kept records: (seed, n, text).
const KEPT: [(u32, usize, &str); 1] = [(22, 64, include_str!("realm_globe/seed22-n64.txt"))];

/// What the globe says the realm's epoch `t` is.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EpochDrive {
    pub trench: bool,
    pub arc: bool,
    pub ridge: bool,
    pub turnover: bool,
    /// A continental collision (suture forming) within the window: with a trench, what shortens the map's belts (`Realm::orogen`).
    pub collision: bool,
    /// The globe's closing rate at the nearest trench or collision, and its half spreading rate at the nearest ridge or
    /// rift, mm/yr (= km/Myr) when they run.
    pub conv_mm_yr: Option<f64>,
    pub half_km_myr: Option<f64>,
    /// The age of off-map floor arriving, Myr.
    pub floor_age_myr: Option<f64>,
    /// The realm's latitude over the epoch, degrees north.
    pub lat_deg: f64,
}

/// The globe's drive of a realm: the record and what each epoch and each ground reads from it.
#[derive(Clone, Debug)]
pub struct Drive {
    pub seed: u32,
    pub n: usize,
    pub parcel: u32,
    /// The globe's cell spacing, km, and the model version and facts digest the record was made with.
    pub spacing_km: f64,
    pub version: u32,
    pub digest: u64,
    /// 25 spots: the realm's start and every epoch's end.
    pub spots: Vec<Spot>,
    pub epochs: Vec<EpochDrive>,
    /// Per ground (0 = the start, k = the end of epoch k-1): the sea's level against epoch 0's, m, and the tectonic uplift
    /// of the realm's parcel since epoch 0, m.
    pub sea_m: Vec<f64>,
    pub uplift_m: Vec<f64>,
}

impl Drive {
    /// The kept record of a seed, if any (and only if it was made by this globe: same model version).
    ///
    /// REALM IRON v3 (diagnostic, unset by default): `REALM_GLOBE_RECORD=<path>` reads the record from that text file (one made by
    /// `Drive::live_with`, under other GLOBE LAND switches) in place of the kept one; the seed and the model version must still match.
    pub fn kept(seed: u32) -> Option<Arc<Drive>> {
        if let Ok(p) = std::env::var("REALM_GLOBE_RECORD") {
            return std::fs::read_to_string(&p).ok().and_then(|t| Drive::parse(&t)).filter(|d| d.seed == seed && d.version == globe::MODEL_VERSION).map(Arc::new);
        }
        KEPT.iter().filter(|k| k.0 == seed).find_map(|k| Drive::parse(k.2)).filter(|d| d.version == globe::MODEL_VERSION).map(Arc::new)
    }

    /// The window a boundary must be within to cross the map, km.
    pub fn window_km(&self) -> f64 {
        half_diagonal_km() + 0.5 * self.spacing_km
    }

    fn of_spots(seed: u32, n: usize, parcel: u32, spacing_km: f64, version: u32, digest: u64, spots: Vec<Spot>) -> Drive {
        let mut d = Drive { seed, n, parcel, spacing_km, version, digest, spots, epochs: Vec::new(), sea_m: Vec::new(), uplift_m: Vec::new() };
        // a spot the parcel was not in (made later): the nearest spot it was in stands for it
        let found: Vec<usize> = (0..d.spots.len()).filter(|&k| d.spots[k].found).collect();
        let at = |k: usize| -> &Spot { &d.spots[*found.iter().min_by_key(|&&f| (f as i64 - k as i64).abs()).unwrap_or(&k)] };
        let win = half_diagonal_km() + 0.5 * spacing_km;
        let within = |s: &Spot, b: Bound, km: f64| s.near[b as usize].is_some_and(|x| x.km <= km);
        let mut epochs = Vec::new();
        for t in 0..d.spots.len().saturating_sub(1) {
            let e = at(t + 1);
            let arc = within(e, Bound::Arc, ARC_FAR_KM + win);
            let trench = arc || [Bound::Arc, Bound::Down, Bound::Trench].iter().any(|&b| within(e, b, win));
            let ridge = within(e, Bound::Ridge, win) || within(e, Bound::Rift, win);
            let turnover = trench || ridge || e.other_sea_km.is_some_and(|k| k <= win);
            let nearest = |bs: &[Bound], km: f64| bs.iter().filter_map(|&b| e.near[b as usize].filter(|x| x.km <= km)).min_by(|a, b| a.km.total_cmp(&b.km));
            let conv = if trench { nearest(&[Bound::Arc, Bound::Down, Bound::Trench], ARC_FAR_KM + win).map(|x| x.rate_mm_yr.abs()) } else { None };
            let half = if ridge { nearest(&[Bound::Ridge, Bound::Rift], win).map(|x| 0.5 * x.rate_mm_yr.abs()) } else { None };
            epochs.push(EpochDrive {
                trench,
                arc,
                ridge,
                turnover,
                collision: within(e, Bound::Collision, win),
                conv_mm_yr: conv,
                half_km_myr: half,
                floor_age_myr: e.floor_age_myr,
                lat_deg: 0.5 * (at(t).lat_deg + e.lat_deg),
            });
        }
        // the tectonic uplift: the dry height's change with the wear booked on the parcel added back (sediment off and on at
        // its isostatic share, crust at its own)
        let ps = (globe::RHO_M - globe::RHO_S) / globe::RHO_M;
        let pc = (globe::RHO_M - globe::RHO_C) / globe::RHO_M;
        let tect = |s: &Spot| s.dry_m + s.worn_sed_m * ps + s.worn_crust_m * pc - s.got_sed_m * ps;
        let (s0, z0) = (at(0).sea_m, tect(at(0)));
        d.sea_m = (0..d.spots.len()).map(|k| at(k).sea_m - s0).collect();
        d.uplift_m = (0..d.spots.len()).map(|k| tect(at(k)) - z0).collect();
        d.epochs = epochs;
        d
    }

    /// Run the seed's globe on an `n`-cell face, choose the realm's parcel as the planet does, and follow it: the record.
    ///
    /// REALM IRON v4: the realm follows the default globe, `Land::standard()` (GLOBE LAND v18's flip), as the ground does (`GlobeCrust::live` runs
    /// `Globe::of_seed`, the default). GLOBE LAND v18 had pinned this to `Land::off()` because the standard globe's parcel for seed 22 is born at
    /// -380 Myr (20 of the 25 spots found) and the old contract was a parcel in every spot. No globe since v13 keeps that contract: `Land::off()`
    /// today puts the realm on parcel 116940, born at -180 Myr (10 of 25 spots found), and the parcel the old record followed (8968) is no
    /// globe's. A spot the parcel was not in is stood for by the nearest one it was in (`of_spots`), so the realm plays either record; the standard
    /// one has the parcel for the most of the window. `Land::off()` stays reachable through `live_with`.
    pub fn live(seed: u32, n: usize) -> Drive {
        Drive::live_with(seed, n, globe::Land::standard())
    }

    /// `live` under the GLOBE LAND switches (`Land`; `Land::off()` is `live` without the bake): the globe is run from its start, the realm's
    /// parcel chosen as the planet chooses it, and that parcel followed. REALM IRON v3: the realm's record on the v14 globe.
    pub fn live_with(seed: u32, n: usize, land: globe::Land) -> Drive {
        let mut g = Globe::start_with(seed, n, globe::Facts::of_seed(seed), land);
        g.run();
        let h = g.heights();
        let (_, parcel) = realm_cell(&g, &h, &WorldSettings::of(seed), present_lat_deg(seed));
        let spacing_km = g.grid.spacing() * g.facts.radius_m * 1.0e-3;
        let digest = g.facts.digest();
        let spots = Globe::history_at_with(seed, n, parcel, land);
        Drive::of_spots(seed, n, parcel, spacing_km, globe::MODEL_VERSION, digest, spots)
    }

    /// The record as text (what `parse` reads): a header, then one line per spot.
    pub fn record_text(&self) -> String {
        let mut o = String::new();
        o.push_str("# ONE HISTORY: the globe's record at the realm (chem/realm_globe.rs). Made by Drive::live; do not edit.\n");
        o.push_str(&format!("seed {} n {} parcel {} spacing_km {:.6} version {} digest {:016x}\n", self.seed, self.n, self.parcel, self.spacing_km, self.version, self.digest));
        o.push_str("# time found lat lon plate continent crust_m sed_m arc_share beta rift_age suture dry_m height_m sea_m margin mantle_k foot_land foot_m foot_cont_m suture_km own_sea_km other_sea_km floor_age worn_sed_m worn_crust_m got_sed_m | per bound (ridge rift arc down trench collision transform): km bearing rate\n");
        let f = |v: f64| format!("{v:.6}");
        let fo = |v: Option<f64>| v.map_or("-".to_string(), |x| format!("{x:.6}"));
        for s in &self.spots {
            let mut l = vec![
                f(s.time_myr),
                u8::from(s.found).to_string(),
                f(s.lat_deg),
                f(s.lon_deg),
                s.plate.to_string(),
                u8::from(s.continent).to_string(),
                f(s.crust_m),
                f(s.sed_m),
                f(s.arc_share),
                f(s.beta),
                if s.rift_age_myr.is_finite() { f(s.rift_age_myr) } else { "inf".to_string() },
                u8::from(s.suture).to_string(),
                f(s.dry_m),
                f(s.height_m),
                f(s.sea_m),
                (match s.margin {
                    Margin::Land => "land",
                    Margin::Shelf => "shelf",
                    Margin::Slope => "slope",
                    Margin::Deep => "deep",
                })
                .to_string(),
                f(s.mantle_k),
                f(s.foot_land),
                f(s.foot_m),
                if s.foot_cont_m.is_nan() { "-".to_string() } else { f(s.foot_cont_m) },
                fo(s.suture_km),
                fo(s.own_sea_km),
                fo(s.other_sea_km),
                fo(s.floor_age_myr),
                f(s.worn_sed_m),
                f(s.worn_crust_m),
                f(s.got_sed_m),
                "|".to_string(),
            ];
            for b in BOUNDS {
                match s.near[b as usize] {
                    Some(x) => l.extend([f(x.km), f(x.bearing_deg), f(x.rate_mm_yr)]),
                    None => l.extend(["-".to_string(), "-".to_string(), "-".to_string()]),
                }
            }
            o.push_str(&l.join(" "));
            o.push('\n');
        }
        o
    }

    /// Read a record (`record_text`); None if it is not one.
    pub fn parse(text: &str) -> Option<Drive> {
        let mut lines = text.lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty());
        let head: Vec<&str> = lines.next()?.split_whitespace().collect();
        let get = |k: &str| head.iter().position(|&x| x == k).and_then(|i| head.get(i + 1)).copied();
        let seed: u32 = get("seed")?.parse().ok()?;
        let n: usize = get("n")?.parse().ok()?;
        let parcel: u32 = get("parcel")?.parse().ok()?;
        let spacing_km: f64 = get("spacing_km")?.parse().ok()?;
        let version: u32 = get("version")?.parse().ok()?;
        let digest = u64::from_str_radix(get("digest")?, 16).ok()?;
        let mut spots = Vec::new();
        for l in lines {
            let w: Vec<&str> = l.split_whitespace().collect();
            if w.len() != 28 + 21 {
                return None;
            }
            let f = |i: usize| -> Option<f64> { if w[i] == "inf" { Some(f64::INFINITY) } else { w[i].parse().ok() } };
            let fo = |i: usize| -> Option<Option<f64>> { if w[i] == "-" { Some(None) } else { w[i].parse().ok().map(Some) } };
            let mut near = [None; 7];
            for (j, b) in BOUNDS.iter().enumerate() {
                let i = 28 + 3 * j;
                if w[i] != "-" {
                    near[*b as usize] = Some(Near { km: f(i)?, bearing_deg: f(i + 1)?, rate_mm_yr: f(i + 2)? });
                }
            }
            spots.push(Spot {
                time_myr: f(0)?,
                found: w[1] == "1",
                lat_deg: f(2)?,
                lon_deg: f(3)?,
                plate: w[4].parse().ok()?,
                continent: w[5] == "1",
                crust_m: f(6)?,
                sed_m: f(7)?,
                arc_share: f(8)?,
                beta: f(9)?,
                rift_age_myr: f(10)?,
                suture: w[11] == "1",
                dry_m: f(12)?,
                height_m: f(13)?,
                sea_m: f(14)?,
                margin: match w[15] {
                    "land" => Margin::Land,
                    "shelf" => Margin::Shelf,
                    "slope" => Margin::Slope,
                    _ => Margin::Deep,
                },
                mantle_k: f(16)?,
                foot_land: f(17)?,
                foot_m: f(18)?,
                foot_cont_m: if w[19] == "-" { f64::NAN } else { f(19)? },
                suture_km: fo(20)?,
                own_sea_km: fo(21)?,
                other_sea_km: fo(22)?,
                floor_age_myr: fo(23)?,
                worn_sed_m: f(24)?,
                worn_crust_m: f(25)?,
                got_sed_m: f(26)?,
                near,
            });
        }
        (spots.len() >= 2).then(|| Drive::of_spots(seed, n, parcel, spacing_km, version, digest, spots))
    }

    /// The epoch table: one line per epoch of what the globe says and what the realm takes from it.
    pub fn table(&self) -> String {
        let mut o = String::from("epoch  Ma   lat    lon   kind margin crust_km sed_m height_m foot_land foot_cont_m sea_m(dEus) uplift_m | ridge rift arc down trench collision (km, mm/yr) | map: trench arc ridge turnover conv half floor_age\n");
        for (t, e) in self.epochs.iter().enumerate() {
            let s = &self.spots[t + 1];
            let nb = |b: Bound| s.near[b as usize].map_or("-".to_string(), |x| format!("{:.0}/{:+.0}", x.km, x.rate_mm_yr));
            o.push_str(&format!(
                "{t:>3} {:>6.0} {:>6.1} {:>6.1} {} {:<5} {:>5.1} {:>6.0} {:>7.0} {:>5.2} {:>7.0} {:>6.0}({:+5.0}) {:>6.0} | {} {} {} {} {} {} | {} {} {} {} {} {} {}\n",
                s.time_myr,
                s.lat_deg,
                s.lon_deg,
                if s.continent { "C" } else { "O" },
                format!("{:?}", s.margin),
                s.crust_m * 1e-3,
                s.sed_m,
                s.height_m,
                s.foot_land,
                s.foot_cont_m,
                s.sea_m,
                self.sea_m[t + 1],
                self.uplift_m[t + 1],
                nb(Bound::Ridge),
                nb(Bound::Rift),
                nb(Bound::Arc),
                nb(Bound::Down),
                nb(Bound::Trench),
                nb(Bound::Collision),
                u8::from(e.trench),
                u8::from(e.arc),
                u8::from(e.ridge),
                u8::from(e.turnover),
                e.conv_mm_yr.map_or("-".to_string(), |v| format!("{v:.0}")),
                e.half_km_myr.map_or("-".to_string(), |v| format!("{v:.0}")),
                e.floor_age_myr.map_or("-".to_string(), |v| format!("{v:.0}")),
            ));
        }
        o
    }
}

#[cfg(test)]
#[path = "../../../tests/world/chem/realm_globe__tests.rs"]
mod tests;

// MANTLE PLUMES (12-03), append-only: the realm's hot spot from the globe's plumes (`world::plumes`). Nothing above reads
// it; a realm or island run that does not call `RealmPlume::take_island` / `take_realm` is as it was.

/// The globe's plume nearest the realm at one time.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NearPlume {
    pub id: u32,
    /// Great-circle distance from the realm's parcel to the plume, km; whether its head has reached the top; its tail then.
    pub km: f64,
    pub arrived: bool,
    pub tail: super::super::plumes::Tail,
}

/// The realm's parcel and the plume nearest it at the realm's start and at every epoch's end, on the seed's globe run with
/// its plumes (`world::plumes`, `Settings::of_seed`). The parcel is chosen as the planet chooses it (`realm_cell`) on that
/// globe's present.
#[derive(Clone, Debug)]
pub struct RealmPlume {
    pub seed: u32,
    pub n: usize,
    pub parcel: u32,
    /// The window a plume must be within to stand under the map, km (`Drive::window_km`'s rule: the map's half diagonal
    /// plus half a globe cell).
    pub window_km: f64,
    /// (time Myr, the parcel's latitude and longitude, the nearest living plume).
    pub spots: Vec<(f64, f64, f64, Option<NearPlume>)>,
    /// Every LIP of the run: (time, km from the realm's parcel then, km3).
    pub lips: Vec<(f64, f64, f64)>,
    /// The realm's map points now (its centre, its NE quarter's centre, its NE corner), on the globe with plumes and on
    /// the same seed's globe without them (`Globe::of_seed`): (name, with, without).
    pub points: Vec<(&'static str, MapPoint, MapPoint)>,
    /// PLUMES v6 (1), with `realm_reads_swell`: the realm's swell at every spot (the realm's start and each epoch's end),
    /// and over its map on a `SWELL_MAP_KM` grid (row-major from the SW corner, east fastest; water-loaded m). Empty without.
    pub swell: Vec<SwellSpot>,
    pub swell_map: Vec<Vec<f64>>,
    /// PLUMES v6 (2), with `island_from_plume`: the island's supply from the plume that stood under the map last (None if
    /// none ever did), that plume, and the time of that spot (Myr).
    pub supply: Option<super::super::plumes::Supply>,
    pub supply_under: bool,
    pub supply_plume: Option<NearPlume>,
    pub supply_time_myr: f64,
}

/// PLUMES v6 (1): the realm's swell grid's spacing, km. judgment: 8 km (the swell varies over hundreds of km).
pub const SWELL_MAP_KM: f64 = 8.0;
/// PLUMES v6 (2): the supply's step, years. judgment: 10 kyr (the island's finest step is 20 kyr).
pub const SUPPLY_DT_YR: f64 = 10_000.0;

/// PLUMES v6 (1): the swell the realm stands on at one spot.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SwellSpot {
    pub time_myr: f64,
    /// The realm's parcel was found at this time (else every number is 0).
    pub found: bool,
    /// Over the map (240 x 176 km): at its centre, the mean, the least and the most, and the most minus the least, m.
    pub centre_m: f64,
    pub mean_m: f64,
    pub min_m: f64,
    pub max_m: f64,
    /// The globe's own number there: the swell at the centre of the globe cell the realm's parcel stands in (what the
    /// globe's support takes for that cell), m.
    pub globe_cell_m: f64,
    /// The dome under the realm: along the great circle through the map's centre toward the pond that holds it up most
    /// (or the nearest hot spot), +-3000 km: its highest point (m), that point's distance from the centre (km, + toward
    /// the hot spot), and the full width at half that height of the run of the dome that holds it (km).
    pub dome_peak_m: f64,
    pub dome_at_km: f64,
    pub dome_fwhm_km: f64,
    /// That pond: its plume, its hot spot's distance (km), and its own peak (m) and FWHM across the plate's motion (km).
    pub pond_id: u32,
    pub pond_km: f64,
    pub pond_peak_m: f64,
    pub pond_fwhm_km: f64,
}

/// A point `east_km`, `north_km` from `at` on a planet of radius `r_km`, in `at`'s east/north frame (the realm's map frame).
fn map_offset(at: globe::V3, east_km: f64, north_km: f64, r_km: f64) -> globe::V3 {
    let east = globe::norm(globe::cross([0.0, 0.0, 1.0], at));
    let north = globe::cross(at, east);
    globe::norm([
        at[0] + (east[0] * east_km + north[0] * north_km) / r_km,
        at[1] + (east[1] * east_km + north[1] * north_km) / r_km,
        at[2] + (east[2] * east_km + north[2] * north_km) / r_km,
    ])
}

/// PLUMES v6 (1): the realm's swell at record `k` of a plume run (`Plumes::swells`), its parcel at `at`: the spot and its map.
fn swell_spot(g: &Globe, pl: &super::super::plumes::Plumes, k: usize, parcel: u32, at: globe::V3, time_myr: f64) -> (SwellSpot, Vec<f64>) {
    use super::super::plumes::Plumes;
    let r = g.facts.radius_m;
    let r_km = r * 1e-3;
    let ponds = pl.ponds_of(k);
    let fossil = pl.fossils.get(k).and_then(|f| f.get(&parcel)).copied().unwrap_or(0.0);
    let at_ = |p: globe::V3| Plumes::swell_of(&ponds, p, r, fossil);
    let (nx, ny) = ((globe::FOOT_KM.0 / SWELL_MAP_KM).round() as usize + 1, (globe::FOOT_KM.1 / SWELL_MAP_KM).round() as usize + 1);
    let mut map = Vec::with_capacity(nx * ny);
    for j in 0..ny {
        for i in 0..nx {
            let (e, n) = (-0.5 * globe::FOOT_KM.0 + i as f64 * SWELL_MAP_KM, -0.5 * globe::FOOT_KM.1 + j as f64 * SWELL_MAP_KM);
            map.push(at_(map_offset(at, e, n, r_km)));
        }
    }
    let mut s = SwellSpot { time_myr, found: true, ..SwellSpot::default() };
    s.centre_m = at_(at);
    s.mean_m = map.iter().sum::<f64>() / map.len() as f64;
    s.min_m = map.iter().cloned().fold(f64::INFINITY, f64::min);
    s.max_m = map.iter().cloned().fold(0.0, f64::max);
    s.globe_cell_m = at_(g.grid.centre[g.grid.cell_of(at)]);
    // the pond that holds the centre up most, else the nearest hot spot
    let best = ponds
        .iter()
        .map(|(id, top, pc)| (*id, *top, pc, pc.at(at, *top, r).max(0.0), globe::angle(at, *top)))
        .max_by(|a, b| a.3.total_cmp(&b.3).then(b.4.total_cmp(&a.4)).then(b.0.cmp(&a.0)));
    let nearest = ponds.iter().map(|(id, top, pc)| (*id, *top, pc, 0.0, globe::angle(at, *top))).min_by(|a, b| a.4.total_cmp(&b.4).then(a.0.cmp(&b.0)));
    let pick = match best {
        Some(b) if b.3 > 0.0 => Some(b),
        _ => nearest,
    };
    if let Some((id, top, pc, _, ang)) = pick {
        s.pond_id = id;
        s.pond_km = ang * r_km;
        s.pond_peak_m = pc.peak_m;
        s.pond_fwhm_km = pc.fwhm_m * 1e-3;
        // the transect: the great circle through the centre toward the hot spot, 10 km steps (judgment)
        if ang > 1e-9 {
            let ax = globe::norm(globe::cross(at, top));
            let step_km = 10.0;
            let n = (3000.0 / step_km) as i64;
            let prof: Vec<(f64, f64)> = (-n..=n).map(|i| (i as f64 * step_km, at_(globe::rotate(at, ax, i as f64 * step_km / r_km)))).collect();
            let (im, &(xm, hm)) = prof.iter().enumerate().max_by(|a, b| a.1 .1.total_cmp(&b.1 .1).then(b.0.cmp(&a.0))).expect("a profile");
            s.dome_peak_m = hm;
            s.dome_at_km = xm;
            if hm > 0.0 {
                let half = 0.5 * hm;
                let mut lo = im;
                while lo > 0 && prof[lo - 1].1 >= half {
                    lo -= 1;
                }
                let mut hi = im;
                while hi + 1 < prof.len() && prof[hi + 1].1 >= half {
                    hi += 1;
                }
                s.dome_fwhm_km = prof[hi].0 - prof[lo].0 + step_km;
            }
        }
    }
    (s, map)
}

/// One point of the realm's map on a globe now.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct MapPoint {
    pub cell: usize,
    pub parcel: u32,
    pub continent: bool,
    /// The globe's height of the point's cell (isostatic: it carries the plume crust laid on an ocean parcel), m.
    pub height_m: f64,
    /// Plume crust laid on the point's ocean parcel, m of thickness (0 on a continent, whose plume melt joins `cont_m3`).
    pub plume_crust_m: f64,
    /// The swell the living tails hold up there now, m (water-loaded). PLUMES v6 (`plumes::Settings::realm_reads_swell`):
    /// the plumes' own ponds and fossil swells there, as the globe's support takes them. Without it (v2-v5): each tail's
    /// height falling off as a Gaussian of half-width W/2 with distance from its root (judgment: the shape; W, the height
    /// from `Plumes::swell`). Not in `height_m`.
    pub swell_m: f64,
    /// The nearest tail now, km.
    pub tail_km: f64,
}

/// The map's points: (name, km east, km north) of the realm's parcel centre.
const MAP_POINTS: [(&str, f64, f64); 3] =
    [("centre", 0.0, 0.0), ("NE quarter", 0.25 * globe::FOOT_KM.0, 0.25 * globe::FOOT_KM.1), ("NE corner", 0.5 * globe::FOOT_KM.0, 0.5 * globe::FOOT_KM.1)];

fn map_point(g: &Globe, h: &[f64], at: globe::V3, east_km: f64, north_km: f64, pl: Option<&super::super::plumes::Plumes>) -> MapPoint {
    let r_km = g.facts.radius_m * 1e-3;
    let east = globe::norm(globe::cross([0.0, 0.0, 1.0], at));
    let north = globe::cross(at, east);
    let p = globe::norm([
        at[0] + (east[0] * east_km + north[0] * north_km) / r_km,
        at[1] + (east[1] * east_km + north[1] * north_km) / r_km,
        at[2] + (east[2] * east_km + north[2] * north_km) / r_km,
    ]);
    let cell = g.grid.cell_of(p);
    let q = &g.parcels[g.owner[cell] as usize];
    let continent = q.kind == globe::Kind::Continent;
    let mut m = MapPoint { cell, parcel: q.id, continent, height_m: h[cell], tail_km: f64::INFINITY, ..MapPoint::default() };
    if let Some(pl) = pl {
        if !continent {
            m.plume_crust_m = pl.floor_m3.get(&q.id).copied().unwrap_or(0) as f64 / q.area_m2;
        }
        if pl.set.realm_reads_swell && pl.set.pancake_swell {
            // PLUMES v6 (1): the plumes' own swell there: every living pond about its hot spot and the parcel's fossil swell,
            // as the globe's support combines them
            let r = g.facts.radius_m;
            let mut w4 = pl.fossil.get(&q.id).copied().unwrap_or(0.0).max(0.0).powi(4);
            for x in pl.plumes.iter().filter(|x| x.died.is_none() && x.arrives <= g.now + 1e-9) {
                if let Some(pc) = &x.pancake {
                    w4 += pc.at(p, x.top, r).max(0.0).powi(4);
                }
                if x.now.swell_w_m > 0.0 {
                    m.tail_km = m.tail_km.min(globe::angle(p, x.top) * r * 1e-3);
                }
            }
            m.swell_m = w4.powf(0.25);
        } else {
            for x in pl.plumes.iter().filter(|x| x.died.is_none() && x.arrives <= g.now + 1e-9 && x.now.swell_w_m > 0.0) {
                let d = globe::angle(p, x.p) * g.facts.radius_m;
                let half = 0.5 * x.now.swell_w_m;
                m.swell_m += x.now.swell_m * (-(d / half) * (d / half)).exp();
                m.tail_km = m.tail_km.min(d * 1e-3);
            }
        }
    }
    m
}

impl RealmPlume {
    /// Run the seed's globe with its plumes on an `n`-cell face and follow the realm's parcel.
    pub fn live(seed: u32, n: usize) -> RealmPlume {
        RealmPlume::live_with(seed, n, super::super::plumes::Settings::of_seed(seed))
    }

    /// `live` with these plume settings.
    pub fn live_with(seed: u32, n: usize, set: super::super::plumes::Settings) -> RealmPlume {
        RealmPlume::live_full(seed, n, set).0
    }

    /// `live_with`, and the globe and its plumes at the end of the run.
    pub fn live_full(seed: u32, n: usize, set: super::super::plumes::Settings) -> (RealmPlume, Globe, super::super::plumes::Plumes) {
        use super::super::plumes::{self, Plumes};
        let mut g = Globe::start(seed, n, globe::Facts::of_seed(seed));
        let mut pl = Plumes::new(&g, set);
        plumes::run(&mut g, &mut pl);
        let h = g.heights();
        let (_, parcel) = realm_cell(&g, &h, &WorldSettings::of(seed), present_lat_deg(seed));
        let r_km = g.facts.radius_m * 1e-3;
        let spacing_km = g.grid.spacing() * r_km;
        let mut spots = Vec::new();
        for (k, (t, places)) in pl.places.iter().enumerate() {
            let Some(&p) = places.get(&parcel) else {
                spots.push((*t, f64::NAN, f64::NAN, None));
                continue;
            };
            let (la, lo) = globe::lat_lon(p);
            let near = pl.tails[k]
                .iter()
                .map(|&(id, q, arrived, tail)| NearPlume { id, km: globe::angle(p, q) * r_km, arrived, tail })
                .min_by(|a, b| a.km.total_cmp(&b.km).then(a.id.cmp(&b.id)));
            spots.push((*t, la, lo, near));
        }
        let place_at = |t: f64| -> Option<globe::V3> {
            let k = pl.places.iter().position(|(tt, _)| *tt >= t - 1e-9)?;
            pl.places[k].1.get(&parcel).copied()
        };
        let lips = pl
            .lips
            .iter()
            .filter_map(|l| {
                let p = place_at(l.time)?;
                let (la, lo) = (l.lat_deg.to_radians(), l.lon_deg.to_radians());
                let q = [la.cos() * lo.cos(), la.cos() * lo.sin(), la.sin()];
                Some((l.time, globe::angle(p, q) * r_km, l.m3 * 1e-9))
            })
            .collect();
        let at = g.parcels.iter().find(|q| q.id == parcel).map(|q| q.p).expect("the realm's parcel stands");
        let with: Vec<MapPoint> = MAP_POINTS.iter().map(|&(_, e, nn)| map_point(&g, &h, at, e, nn, Some(&pl))).collect();
        let off = Globe::of_seed(seed, n);
        let h_off = off.heights();
        let (_, parcel_off) = realm_cell(&off, &h_off, &WorldSettings::of(seed), present_lat_deg(seed));
        let at_off = off.parcels.iter().find(|q| q.id == parcel_off).map(|q| q.p).expect("the realm's parcel stands");
        let points = MAP_POINTS.iter().zip(with).map(|(&(name, e, nn), w)| (name, w, map_point(&off, &h_off, at_off, e, nn, None))).collect();
        let mut rp = RealmPlume {
            seed,
            n,
            parcel,
            window_km: half_diagonal_km() + 0.5 * spacing_km,
            spots,
            lips,
            points,
            swell: Vec::new(),
            swell_map: Vec::new(),
            supply: None,
            supply_under: false,
            supply_plume: None,
            supply_time_myr: f64::NAN,
        };
        // PLUMES v6 (1): the realm's swell from the plumes' own ponds at every spot
        if pl.set.realm_reads_swell && pl.set.pancake_swell {
            for (k, (t, places)) in pl.places.iter().enumerate() {
                match places.get(&parcel) {
                    Some(&p) => {
                        let (sp, map) = swell_spot(&g, &pl, k, parcel, p, *t);
                        rp.swell.push(sp);
                        rp.swell_map.push(map);
                    }
                    None => {
                        rp.swell.push(SwellSpot { time_myr: *t, ..SwellSpot::default() });
                        rp.swell_map.push(Vec::new());
                    }
                }
            }
        }
        // PLUMES v6 (2): the island's supply from the plume that stood under the map last (none if none ever did: the globe
        // makes no hot spot under the realm, and the realm's island has no plume to feed it)
        if pl.set.island_from_plume {
            if let Some(&(k, near)) = rp.under().last() {
                let ponds = pl.ponds_of(k);
                let pond = ponds.iter().find(|x| x.0 == near.id).map(|x| &x.2);
                rp.supply = pl.volcano_supply(&near.tail, pond, SUPPLY_DT_YR);
                rp.supply_under = true;
                rp.supply_plume = Some(near);
                rp.supply_time_myr = rp.spots[k].0;
            }
        }
        (rp, g, pl)
    }

    /// PLUMES v6 (2): the island takes the plume's supply (`supply`): its rate step by step (the volcano's, on the column as
    /// `take_island` scales it: `island_km2` of the Big Island's 10,433 km2), the melt-weighted T_P and top of what it takes
    /// (each step's lava from those), the swell it rides off (the pond's fall under it over the run, mm/yr, when it falls),
    /// and the plate's age under it. The run's time starts at the volcano's first melt. Returns what it set.
    pub fn take_supply(sp: &super::super::plumes::Supply, t: &super::super::plumes::Tail, set: &mut super::island::Settings, years: f64) -> String {
        let scale = set.island_km2 / 10_433.0;
        set.erupt_km3_per_yr = sp.peak_km3_yr * scale;
        if sp.rejuv.is_some() {
            // PLUMES v7 (2): the primary pieces melt fresh source, the secondary ones the primary's residue
            set.supply = sp
                .steps
                .iter()
                .filter(|s| s.km3_yr - s.sec_km3_yr > 0.0)
                .map(|s| (s.t0_yr, s.t0_yr + s.dt_yr, (s.km3_yr - s.sec_km3_yr) / sp.peak_km3_yr, s.pri_t_p_katz_c, s.pri_p_top_gpa))
                .collect();
            set.supply_res = sp
                .steps
                .iter()
                .filter(|s| s.sec_km3_yr > 0.0 && s.sec_p1_gpa > s.sec_p_top_gpa)
                .map(|s| (s.t0_yr, s.t0_yr + s.dt_yr, s.sec_km3_yr / sp.peak_km3_yr, s.sec_t_p_katz_c, s.sec_p_top_gpa, s.sec_p1_gpa, s.sec_gain))
                .collect();
        } else {
            set.supply = sp
                .steps
                .iter()
                .filter(|s| s.km3_yr > 0.0)
                .map(|s| (s.t0_yr, s.t0_yr + s.dt_yr, s.km3_yr / sp.peak_km3_yr, s.t_p_katz_c, s.p_top_gpa))
                .collect();
        }
        // PLUMES v7 (3): the lava's MgO by its path
        set.mgo_by_path = sp.lava_by_path;
        set.t_p_override_c = None;
        set.plate_age_myr = t.floor_age_myr;
        // the swell under the volcano over the run: its mean fall, when it falls (flex takes a subsidence only)
        let at = |yr: f64| -> f64 {
            let i = ((yr / SUPPLY_DT_YR) as usize).min(sp.steps.len().saturating_sub(1));
            sp.steps.get(i).map_or(0.0, |s| s.swell_m)
        };
        let fall_mm_yr = (at(0.0) - at(years)) / years * 1.0e3;
        let peak_step = sp.steps.iter().max_by(|a, b| a.km3_yr.total_cmp(&b.km3_yr)).copied().unwrap_or_default();
        let swell_was = set.swell_mm_yr;
        if sp.steps.iter().any(|s| s.swell_m > 0.0) {
            set.swell_mm_yr = fall_mm_yr.max(0.0);
        }
        format!(
            "plume melt {:.3} km3/yr (+{:.4} secondary), plate {:.0} mm/yr, spacing {:.0} km (a volcano every {:.0} kyr): the volcano's peak {:.4} km3/yr, {:.0} km3 over {:.2} Myr ({:.0} km3 primary over {:.2} Myr, {:.2} Myr over half its peak laying {:.0} %), gap to the secondary {}; melting zone r {:.0} km; at the peak T_P {:.0} C, top {:.2} GPa, F {:.3}; the column's peak {:.3e} km3/yr; swell under it {:.0} -> {:.0} m over {:.2} Myr ({:.3} mm/yr; was {:.3}); plate {:.0} Myr",
            sp.plume_km3_yr,
            sp.plume_sec_km3_yr,
            sp.v_mm_yr,
            sp.spacing_m * 1e-3,
            sp.every_yr * 1e-3,
            sp.peak_km3_yr,
            sp.total_km3,
            sp.steps.len() as f64 * SUPPLY_DT_YR * 1e-6,
            sp.primary_km3,
            sp.primary_yr * 1e-6,
            sp.half_peak_yr * 1e-6,
            100.0 * sp.half_peak_share,
            sp.gap_yr.map_or("none (no secondary melt)".to_string(), |g| format!("{:.2} Myr", g * 1e-6)),
            sp.melt_r_m * 1e-3,
            peak_step.t_p_katz_c,
            peak_step.p_top_gpa,
            peak_step.f,
            set.erupt_km3_per_yr,
            at(0.0),
            at(years),
            years * 1e-6,
            set.swell_mm_yr,
            swell_was,
            t.floor_age_myr
        )
    }

    /// PLUMES v6 (1): the realm's swell over its spots (one line each).
    pub fn swell_table(&self) -> String {
        let mut o = String::from("  Ma   | realm map: centre  mean   min   max (m) | globe cell (m) | dome: peak(m) at(km) FWHM(km) | pond: id  km   peak(m) FWHM(km)\n");
        for s in &self.swell {
            if !s.found {
                o.push_str(&format!("{:>6.0} | not found\n", -s.time_myr));
                continue;
            }
            o.push_str(&format!(
                "{:>6.0} | {:>6.0} {:>6.0} {:>5.0} {:>5.0} | {:>6.0} | {:>6.0} {:>6.0} {:>6.0} | {:>4} {:>6.0} {:>6.0} {:>6.0}\n",
                -s.time_myr, s.centre_m, s.mean_m, s.min_m, s.max_m, s.globe_cell_m, s.dome_peak_m, s.dome_at_km, s.dome_fwhm_km, s.pond_id, s.pond_km, s.pond_peak_m, s.pond_fwhm_km
            ));
        }
        o
    }

    /// The epochs (by the spot at their end) a plume whose head has arrived stands under the map.
    pub fn under(&self) -> Vec<(usize, NearPlume)> {
        self.spots.iter().enumerate().filter_map(|(k, s)| s.3.filter(|n| n.arrived && n.km <= self.window_km && n.tail.melt_m3_yr > 0.0).map(|n| (k, n))).collect()
    }

    /// The plume the realm's island takes: the last time one stood under the map; else None (the globe puts no hot spot
    /// under the realm).
    pub fn its_plume(&self) -> Option<NearPlume> {
        self.under().last().map(|x| x.1)
    }

    /// The nearest plume now (whether under the map or not).
    pub fn nearest_now(&self) -> Option<NearPlume> {
        self.spots.last().and_then(|s| s.3)
    }

    /// OPT-IN: the island chain (`chem::island`) takes this plume: its T_P, the lid's base (where melting stops), its melt
    /// rate scaled to the island's column as the island scales Hawaii's (0.2 km3/yr over the Big Island's 10,433 km2), and
    /// the plate's age under it. Returns what it set.
    pub fn take_island(p: &NearPlume, set: &mut super::island::Settings, gravity: f64) -> String {
        let t = &p.tail;
        // PLUMES v2: the island's lava comes from the part of the conduit that melts (its melt-weighted excess; v1's
        // uniform conduit: the mean, `melt_dt_k` = `dt_top_k`). v3: on Katz's scale (`Tail::melt_tp_katz_c`), the island's
        // melting law's own
        let t_p = RealmPlume::katz_t_p(t);
        set.t_p_override_c = Some(t_p);
        set.p_top_gpa = globe::RHO_M * gravity * t.lid_m * 1e-9;
        set.erupt_km3_per_yr = t.melt_m3_yr * 1e-9 * set.island_km2 / 10_433.0;
        set.plate_age_myr = t.floor_age_myr;
        format!(
            "T_P {:.0} C, lid {:.0} km ({:.2} GPa), plume melt {:.3} km3/yr -> the column's {:.3e} km3/yr, plate {:.0} Myr",
            t_p,
            t.lid_m * 1e-3,
            set.p_top_gpa,
            t.melt_m3_yr * 1e-9,
            set.erupt_km3_per_yr,
            t.floor_age_myr
        )
    }

    /// OPT-IN: the realm (`chem::realm`) takes this plume's excess over the ambient mantle for its hot spot's melts.
    pub fn take_realm(p: &NearPlume, set: &mut super::realm::Settings) {
        let t = &p.tail;
        set.plume_excess_c = RealmPlume::katz_t_p(t) - (t.t_p_c - t.dt_top_k);
    }

    /// PLUMES v3: the melt-weighted T_P of a tail on Katz's scale (`Tail::melt_tp_katz_c`; v2's tails, which have none,
    /// the plumes' own scale).
    pub fn katz_t_p(t: &super::super::plumes::Tail) -> f64 {
        if t.melt_tp_katz_c > 0.0 { t.melt_tp_katz_c } else { t.t_p_c - t.dt_top_k + t.melt_dt_k }
    }

    /// The map's points with and without the plumes.
    pub fn points_table(&self) -> String {
        let mut o = String::from("  point       | with plumes: cell parcel cont height(m) plume crust(m) swell(m) tail(km) | without: cell parcel cont height(m)\n");
        for (name, w, f) in &self.points {
            o.push_str(&format!(
                "  {name:<11} | {:>6} {:>6} {} {:>7.0} {:>7.0} {:>6.0} {:>7.0} | {:>6} {:>6} {} {:>7.0}\n",
                w.cell, w.parcel, u8::from(w.continent), w.height_m, w.plume_crust_m, w.swell_m, w.tail_km, f.cell, f.parcel, u8::from(f.continent), f.height_m
            ));
        }
        o
    }

    /// One line per spot: time, the realm's place, the nearest plume.
    pub fn table(&self) -> String {
        let mut o = format!("seed {} n {} parcel {} window {:.0} km\n  Ma     lat    lon | plume   km arrived  T_P(C) dT(K)  B(Mg/s) melt(km3/yr) F    lid(km) v(mm/yr) swell(m) w(km)\n", self.seed, self.n, self.parcel, self.window_km);
        for (t, la, lo, near) in &self.spots {
            match near {
                Some(n) => o.push_str(&format!(
                    "{:>5.0} {:>6.1} {:>6.1} | {:>4} {:>6.0} {} {:>6.0} {:>5.0} {:>7.2} {:>8.3} {:.3} {:>5.0} {:>6.0} {:>6.0} {:>5.0}\n",
                    -t, la, lo, n.id, n.km, u8::from(n.arrived), n.tail.t_p_c, n.tail.dt_top_k, n.tail.b_kg_s * 1e-3, n.tail.melt_m3_yr * 1e-9, n.tail.f_mean, n.tail.lid_m * 1e-3, n.tail.v_mm_yr, n.tail.swell_m, n.tail.swell_w_m * 1e-3
                )),
                None => o.push_str(&format!("{:>5.0} {:>6.1} {:>6.1} | none\n", -t, la, lo)),
            }
        }
        o
    }
}
