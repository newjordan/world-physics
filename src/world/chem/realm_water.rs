//! THE GROUND WATER at the realm's scale (`ground.rs` is the physics; this is its hook into the realm, a child module of `realm` so that it reads the
//! realm's own fields and the realm's file stays small). Design: HANDOFF-FIRST-PRINCIPLES.md "GROUND WATER DESIGN".
//!
//! Once an epoch, after the epoch's end ground is made (`ground_next`), the realm hands `ground::solve` the map of that ground (240 x 176 cells of 1 km, the
//! sea where the ground is at or under the sea level), each cell's rock (its block's column: the beds as `ground::Rock`s, their age from the epoch they
//! were laid in), and the epoch's recharge: the climate's net water (`runoff_of`, P - E: the world has no plants, evaporation is the climate's) less
//! what the surface cannot take (`Set::runoff_share`, the top bed's conductivity against the storms). What comes back is the water table (the head over the
//! sea), the springs (where it stands at the ground) and the flows; the columns keep their own cell's (`Realm::water`, `ground::ColWater`), the caves and
//! the tubes read the head (`Realm::table_m`), the rivers read the overland runoff (`Realm::runoff_split`).
//!
//! THE BOOK. The water in the pores of the saturated rock of each column (`Column::ground_mol`, H2O moles) is in `Realm::book()`; its target at the end
//! of the epoch is the pore water between the new table and the Ghyben-Herzberg interface (`Profile::water_m`) over the column's 1 km2, and the
//! difference is paid by the open ocean (`air`): the regional sea box is held at its reference by `mix_sea` every epoch, so the pores' water is the open
//! ocean's, and the sea's chemistry, the ledgers and the climate are untouched. The rain, the recharge and the discharge are the fluxes of one steady state.

use super::*;
use crate::world::chem::ground::{self, ColWater, Land, Lith, Rock, WaterRow};

/// A column's water in the epoch's sky, split: the climate's net water, what ran over the ground and what soaked in, m/yr.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Split {
    pub net_m_yr: f64,
    pub overland_m_yr: f64,
    pub recharge_m_yr: f64,
}

impl Realm {
    /// The column whose block a map cell is in (the columns are the centres of `grid_n` x `grid_n` blocks, row by row).
    pub fn col_of_cell(&self, cell: usize) -> usize {
        let n = self.set.grid_n.max(1);
        let (nx, ny) = ((W / n).max(1), (H / n).max(1));
        let (x, y) = ((cell as i32) % W, (cell as i32) / W);
        ((y / n).min(ny - 1) * nx + (x / n).min(nx - 1)) as usize
    }

    /// The beds of column `c`, top down, as the ground water sees them at the end of epoch `t`: their class, age, thickness and porosity. A bed's age
    /// is the time since its epoch began (the realm lays an epoch's events at its start); a plume lava laid in the present's window is as old as the
    /// window's middle.
    pub fn ground_rocks(&self, c: usize, t: usize) -> Vec<Rock> {
        self.ground_rocks_with(&self.set.ground, c, t)
    }

    /// `ground_rocks` under the laws `set` (a benchmark's variant of the realm's own): with `Set::mantle` on, the weathered mantle of a land that carries a
    /// soil (`Set::mantle_over`) leads the list, over the beds, which are unchanged. The mantle is laid over the stack (its thickness is added, the beds
    /// are not thinned): judgment, the stack's own thickness is not the water's to change.
    pub fn ground_rocks_with(&self, set: &ground::Set, c: usize, t: usize) -> Vec<Rock> {
        let area = self.area_m2();
        let te = self.set.epoch_years;
        let late = self.tube_window_yr[c];
        let beds: Vec<Rock> = self.cols[c].beds.iter().rev().map(|b| Self::bed_rock(set, b, t, late, te, area)).collect();
        if !set.mantle {
            return beds;
        }
        let Some(top) = beds.first().copied() else { return beds };
        let Some(land) = self.mantle_land(set, c, t, self.surface_age_yr(c, t)) else { return beds };
        let mut out = set.mantle_over(&top, &land);
        out.extend(beds);
        out
    }

    /// One bed of a column as the ground water sees it at the end of epoch `t` (`ground_rocks_with`'s own rule, for each bed): its class, its age (the time since its epoch
    /// began; a plume lava laid in the present's window, `late` years long, is as old as the window's middle), its thickness over `area` and its porosity. THE PATH
    /// from a tube's or a cave's host bed to the permeability the ground water gives it: `set.log_k(&Realm::bed_rock(..))` (`realm_drip.rs`).
    pub(super) fn bed_rock(set: &ground::Set, b: &Bed, t: usize, late: f64, te: f64, area: f64) -> Rock {
        let age_yr = if b.born == t && late > 0.0 && b.kind == Kind::Flow { 0.5 * late } else { (t.saturating_sub(b.born) + 1) as f64 * te };
        let lith = match b.kind {
            Kind::Flow | Kind::Pillow | Kind::Hyaloclastite => Lith::Basalt,
            Kind::Cumulate | Kind::Intrusive | Kind::Basement => Lith::Crystalline,
            // a cooked bed is metamorphic rock: Gleeson's crystalline class
            _ if b.meta.is_some() => Lith::Crystalline,
            Kind::Regolith | Kind::Clastic => set.debris(b.layer.grain_log2_um, age_yr),
            Kind::Carbonate => Lith::Carbonate,
            Kind::Evaporite => Lith::Evaporite,
        };
        Rock { lith, age_yr, th_m: island::thickness_m(&b.layer, area), porosity: f64::from(b.layer.porosity_pm) / 1000.0 }
    }

    /// The years the top of column `c`'s stack has had at epoch `t`: the top bed's age (`ground_rocks`'s) except for a lava laid in the present's window,
    /// whose surface is as old as its last flow, not as the window's middle: the resurfacing time, a flow unit (`tube::Set::flow_unit_m`) over the lava's
    /// rate of rise (the lava laid on the column over the window), at most the window (THE WEATHERED MANTLE, regolith-k.md 3 and the handoff's W5
    /// re-read). The bed's own age (for its bulk rock's permeability) is not changed.
    fn surface_age_yr(&self, c: usize, t: usize) -> f64 {
        let te = self.set.epoch_years;
        let late = self.tube_window_yr[c];
        match self.cols[c].beds.last() {
            Some(b) if b.born == t && late > 0.0 && b.kind == Kind::Flow => self.resurfacing_yr(c),
            Some(b) => (t.saturating_sub(b.born) + 1) as f64 * te,
            None => 0.0,
        }
    }

    /// The resurfacing time of the lava a plume laid on column `c` in the present's window, years: a flow unit over the rate of rise, at most the window; half
    /// the window where the column holds no lava record.
    fn resurfacing_yr(&self, c: usize) -> f64 {
        let (late, lava) = (self.tube_window_yr[c], self.tube_lava_m[c]);
        if late > 0.0 && lava > 0.0 { (self.set.tubes.flow_unit_m * late / lava).min(late) } else { 0.5 * late }
    }

    /// What the epoch's denudation says about column `c`'s mantle (`ground::Land`): the denudation of the epoch's relief path (`iso_path`: the mean over the
    /// epoch and the last window's), the weathering zone's thickness and the surface's age `surface_age_yr`. `None` where the column was not land at the
    /// epoch's start (the land step never ran on it: no soil), or the epoch's relief is not known.
    /// The zone's thickness is the realm's weathering zone (`denude::Settings::zone_m`, bounded by the relief at the epoch's end as `denude::zone_thickness_m`
    /// does); the realm turns that zone off in its chemistry (`zone_m` 0: a cost), and the mantle then takes denude.rs's own sourced thickness for it, the
    /// mantle of eastern Kauai, "commonly about 60 feet thick" (`ZONE_KAUAI_TYPICAL_M`, 18.3 m; inside Pickens County's 1.5 to 41 m of saprolite and
    /// Piedmont's 11.4 m mean, regolith-k.md section 2). judgment: that one thickness for the lava's clay and the crystalline rock's saprolite.
    fn mantle_land(&self, set: &ground::Set, c: usize, t: usize, surface_age_yr: f64) -> Option<Land> {
        let cell = self.cols[c].cell;
        if self.height.get(t).map_or(true, |h| h[cell] <= 0) || self.relief.len() <= t || self.base_frac.len() <= t {
            return None;
        }
        let path = self.iso_path_cut(c, t, None);
        let years: f64 = path.years.iter().sum();
        if !(years > 0.0) {
            return None;
        }
        let zone_m = set.mantle_laws.zone_m.unwrap_or(if self.set.denude.zone_m > 0.0 { self.set.denude.zone_m } else { denude::ZONE_KAUAI_TYPICAL_M });
        let zone = denude::zone_thickness_m(&denude::Settings { zone_m, ..self.set.denude }, Some(path.relief_m.last().copied().unwrap_or(0.0)));
        Some(Land { e_mean_m_yr: path.total_m / years, e_end_m_yr: path.e_win_m_yr.last().copied().unwrap_or(0.0), surface_age_yr, zone_m: zone })
    }

    /// The index of epoch `t`'s sky in the three-entry tables (`Settings::runoff_m_per_yr`, `ground::Set::storm_by_sky`): 0 humid, 1 arid, 2 mild (the order
    /// `runoff_of` reads).
    pub fn sky_index(&self, t: usize) -> usize {
        match self.world.skies[t] {
            Sky::Humid => 0,
            Sky::Arid => 1,
            Sky::Mild => 2,
        }
    }

    /// The water table under column `c` at the end of epoch `t`, m over the sea (`None`: the ground water is off, or that epoch has not been played).
    pub fn table_m(&self, t: usize, c: usize) -> Option<f64> {
        self.water_of(t, c).map(|w| w.head_m)
    }

    /// The column's water at the end of epoch `t` (`None` as `table_m`).
    pub fn water_of(&self, t: usize, c: usize) -> Option<&ColWater> {
        self.water.get(t).and_then(|w| w.get(c))
    }

    /// The climate's net water of epoch `t` over column `c` and how it splits at the column's surface NOW (its top bed, or the least conductive layer of its weathered mantle with `ground::Set::mantle` on: `surface_k_of`; `ground::Set::runoff_share`): the
    /// overland runoff the rivers carry at once and the recharge that soaks in, m/yr. The net water (P - E) is what the column sends down its river
    /// in all (overland + the springs' baseflow, steady). With the ground water off nothing runs over the ground (`overland` 0): the old realm's one
    /// runoff.
    pub fn runoff_split(&self, c: usize, t: usize) -> Split {
        let net = self.runoff_of(c, t);
        let set = &self.set.ground;
        if !set.on {
            return Split { net_m_yr: net, overland_m_yr: 0.0, recharge_m_yr: net };
        }
        let rocks = self.ground_rocks(c, t);
        let k = match set.surface_k_of(&rocks, self.gravity) {
            Some(k) => k,
            None => set.k_m_yr(set.log_k_crystalline, self.gravity) * set.depth.f(0.0),
        };
        let share = set.runoff_share_in(self.sky_index(t), k);
        Split { net_m_yr: net, overland_m_yr: net * share, recharge_m_yr: net * (1.0 - share) }
    }

    /// One ground-water solve on `height` (a map of the ground, m over the sea) with the epoch `t`'s sky and the columns' rock as they stand now: each column's profile,
    /// its surface's conductivity and the share of the net water the surface sheds, the recharge of every cell, and the table (`ground::solve`, warm from the
    /// last pass's head). The part `ground_epoch` (the epoch's END ground) and `water_start` (its START ground, ONE WATER W1) share; it changes nothing.
    fn ground_pass(&self, t: usize, height: &[i16], dump: bool) -> Pass {
        let warm = if self.water_head.len() == N { Some(&self.water_head[..]) } else { None };
        self.ground_pass_with(&self.set.ground, t, height, dump, warm)
    }

    /// `ground_pass` under the laws `set` and from the warm start `warm` (a benchmark's variants of the realm's own laws, one warm start each: the answer
    /// is the table to the solver's tolerance whatever the start).
    fn ground_pass_with(&self, set: &ground::Set, t: usize, height: &[i16], dump: bool, warm: Option<&[f64]>) -> Pass {
        let n_cols = self.cols.len();
        let g = self.gravity;
        let net = self.runoff_of(0, t);
        // each column's profile, its surface's conductivity and the share of the net water the surface sheds
        let mut profs: Vec<ground::Profile> = Vec::with_capacity(n_cols);
        let mut k_inf = vec![0.0f64; n_cols];
        let mut shed = vec![0.0f64; n_cols];
        let mut top = Vec::with_capacity(n_cols);
        let sky = self.sky_index(t);
        for c in 0..n_cols {
            let rocks = self.ground_rocks_with(set, c, t);
            profs.push(set.profile_of(&rocks, g));
            k_inf[c] = match set.surface_k_of(&rocks, g) {
                Some(k) => k,
                None => set.k_m_yr(set.log_k_crystalline, g) * set.depth.f(0.0),
            };
            shed[c] = set.runoff_share_in(sky, k_inf[c]);
            top.push(rocks.first().map_or(Lith::Crystalline, |r| r.lith));
        }
        let z: Vec<f64> = height.iter().map(|&v| f64::from(v)).collect();
        let block: Vec<u32> = (0..N).map(|cell| self.col_of_cell(cell) as u32).collect();
        let rech: Vec<f64> = (0..N).map(|cell| if z[cell] > 0.0 { net * (1.0 - shed[block[cell] as usize]) } else { 0.0 }).collect();
        let grid = ground::Grid { w: W as usize, h: H as usize, dx_m: 1000.0, z_m: &z, block: &block, recharge_m_yr: &rech };
        let delta = ground::delta_of(set.rho_w, RHO_SEA);
        // THE HILLSLOPE INSIDE THE CELL (`Set::hillslope`, off by default: no drains, the solve is as it was): each land cell whose surface sheds enough of its rain
        // gets a drain at its own streams' stage, from the erosion rate of its column
        let hill_e = self.hillslope_cells(set, t, &z, &block, &shed);
        let drains = set.hillslope.as_ref().map(|h| h.drains(&z, &hill_e));
        if dump {
            if let Ok(v) = std::env::var("GW_DUMP_EPOCH") {
                if v.parse::<usize>().ok() == Some(t) {
                    // (a record of the pass for the solver's own tests: ground, blocks, recharge, the profiles' tables, the warm start)
                    let mut o = String::new();
                    o.push_str(&format!("delta {delta:e}\nz {}\n", z.iter().map(|x| format!("{x}")).collect::<Vec<_>>().join(" ")));
                    o.push_str(&format!("block {}\n", block.iter().map(|x| format!("{x}")).collect::<Vec<_>>().join(" ")));
                    o.push_str(&format!("rech {}\n", rech.iter().map(|x| format!("{x:e}")).collect::<Vec<_>>().join(" ")));
                    // (WATER TABLE v2: the hillslope's erosion rate of every cell, NaN where no drain: `Hillslope::drains(z, hill)` rebuilds the pass's drains)
                    if set.hillslope.is_some() {
                        o.push_str(&format!("hill {}\n", hill_e.iter().map(|x| format!("{x:e}")).collect::<Vec<_>>().join(" ")));
                    }
                    o.push_str(&format!("warm {}\n", warm.map_or(String::new(), |w| w.iter().map(|x| format!("{x:e}")).collect::<Vec<_>>().join(" "))));
                    for p in &profs {
                        let (d, i, j, w) = p.tables();
                        let f = |a: &[f64]| a.iter().map(|x| format!("{x:e}")).collect::<Vec<_>>().join(" ");
                        o.push_str(&format!("profile {}|{}|{}|{}\n", f(d), f(i), f(j), f(w)));
                    }
                    let _ = std::fs::write(format!("target/planet-cache/gw-dump-{t}.txt"), o);
                }
            }
        }
        let sol = ground::solve_with(&grid, &profs, delta, &set.numerics, warm, drains.as_ref());
        Pass { net, z, block, profs, k_inf, shed, delta, sol, top }
    }

    /// THE SPRINGS AS POINTS of the last epoch's ground water (WATER TABLE v2, `ground::spring_points`): the realm's last pass solved again on its end ground
    /// (the same inputs `ground_epoch` used, warm from its table), and the points where the water that flows under drier land meets the ground. Empty with
    /// the ground water off or before the first epoch. It changes nothing.
    pub fn spring_points_now(&self) -> Vec<ground::SpringPoint> {
        let set = &self.set.ground;
        if !set.on || self.t_next == 0 {
            return Vec::new();
        }
        let t = self.t_next - 1;
        let Some(height) = self.height.get(t + 1) else { return Vec::new() };
        let Pass { z, block, profs, delta, sol, .. } = self.ground_pass(t, height, false);
        let grid = ground::Grid { w: W as usize, h: H as usize, dx_m: 1000.0, z_m: &z, block: &block, recharge_m_yr: &[] };
        // judgment: 0.01 m, a head held at the ground by the seepage face's stiff drain (its residual is millimetres)
        ground::spring_points(&grid, &profs, delta, &set.numerics, &sol.head_m, 0.01)
    }

    /// The last epoch's table under the laws `set` (a variant of the realm's own: the hillslope's drains off, say), on the realm's end ground with its rock and
    /// sky: (the ground, the head, converged), per map cell. It changes nothing.
    pub fn last_table_with(&self, set: &ground::Set) -> (Vec<f64>, Vec<f64>, bool) {
        if self.t_next == 0 {
            return (Vec::new(), Vec::new(), false);
        }
        let t = self.t_next - 1;
        let Some(height) = self.height.get(t + 1) else { return (Vec::new(), Vec::new(), false) };
        let warm = if self.water_head.len() == N { Some(&self.water_head[..]) } else { None };
        let p = self.ground_pass_with(set, t, height, false, warm);
        (p.z, p.sol.head_m.clone(), p.sol.converged)
    }

    /// The erosion rate of column `c` at the end of epoch `t`, m/yr: the realm's own relief law for the column (`iso_path_cut`, the path the weathered mantle's
    /// `Land` reads, so with ONE WATER on the law reads the epoch's stream runoff once its start pass has made it), at the epoch's last step: the hillslope's relief
    /// at the epoch's end has had its response time, `L^2 / D` (about 1 Myr), of an epoch of 20 Myr to follow the rate the law gives then. NaN where the epoch's
    /// relief is not known.
    pub(super) fn hillslope_e_m_yr(&self, c: usize, t: usize) -> f64 {
        if self.relief.len() <= t || self.base_frac.len() <= t {
            return f64::NAN;
        }
        self.iso_path_cut(c, t, None).e_m_yr.last().copied().unwrap_or(f64::NAN)
    }

    /// The erosion rate of every map cell the rule applies to, m/yr (NaN elsewhere: no drain): a land cell (`z` over 0) whose column's surface sheds at least
    /// `Hillslope::min_shed` of the net water (`shed`, the column's `Set::runoff_share_in` of its surface's conductivity: the solver's own infiltration law), with
    /// the erosion rate of that column (`hillslope_e_m_yr`, the realm's own: the cell takes its block's column's, as it takes its rock and its recharge).
    pub(super) fn hillslope_cells(&self, set: &ground::Set, t: usize, z: &[f64], block: &[u32], shed: &[f64]) -> Vec<f64> {
        let Some(h) = set.hillslope.as_ref() else { return vec![f64::NAN; z.len()] };
        let e_col: Vec<f64> = (0..self.cols.len()).map(|c| if h.applies(shed[c]) { self.hillslope_e_m_yr(c, t) } else { f64::NAN }).collect();
        (0..z.len()).map(|cell| if z[cell] > 0.0 { e_col[block[cell] as usize] } else { f64::NAN }).collect()
    }

    /// THE GROUND WATER of epoch `t`: solve the table on the epoch's end ground, keep every column's water, move the pores' water in the book.
    pub(super) fn ground_epoch(&mut self, t: usize, row: &mut EpochRow) -> R<()> {
        let set = self.set.ground.clone();
        let t1 = t + 1;
        if !set.on || self.height.len() <= t1 {
            return Ok(());
        }
        let clock = std::time::Instant::now();
        let n_cols = self.cols.len();
        let height = self.height[t1].clone();
        let area = self.area_m2();
        let Pass { net, z, block, profs, k_inf, shed, delta, sol, top: _ } = self.ground_pass(t, &height, true);
        self.water_head = sol.head_m.clone();
        // (a benchmark's variants of the laws, run on the same ground and stacks: `tests::shadow_hook`; nothing outside the tests)
        #[cfg(test)]
        tests::shadow_hook(&*self, t, &height);

        // the streams' spacing for Haitjema & Mitchell-Bruker: the distance of every cell to a stream (a cell draining `river_km2` or more) or the sea
        let drain = drain_map(&height, net, &self.set);
        let dist = distance_to_water(&height, &drain.area, self.set.river_km2);
        let radius = self.set.relief_radius_km;
        let blk = self.set.grid_n.max(1);

        // the columns' own water
        let mut waters: Vec<ColWater> = Vec::with_capacity(n_cols);
        let mut stock_now: i128 = 0;
        let mut stock_before: i128 = 0;
        let mol_per_m3 = set.rho_w * 1000.0 / M_H2O;
        for c in 0..n_cols {
            let cell = self.cols[c].cell;
            let zc = z[cell];
            let land = zc > 0.0;
            let head = if land { sol.head_m[cell] } else { 0.0 };
            let mut w = ColWater { z_m: zc, head_m: head, depth_m: if land { (zc - head).max(0.0) } else { 0.0 }, spring: land && sol.spring[cell], wtr: f64::NAN, ..ColWater::default() };
            let mut target: i128 = 0;
            if land {
                w.net_m_yr = net;
                w.recharge_m_yr = net * (1.0 - shed[c]);
                w.runoff_m_yr = net * shed[c];
                w.k_inf_m_yr = k_inf[c];
                let relief = relief_in(&height, cell, radius);
                // L: four times the block's mean distance to water (a hillslope between two streams L apart is on average L / 4 from the nearer)
                let (x0, y0) = ((cell as i32 % W) / blk * blk, (cell as i32 / W) / blk * blk);
                let (mut s, mut k) = (0.0f64, 0.0f64);
                for yy in y0..(y0 + blk).min(H) {
                    for xx in x0..(x0 + blk).min(W) {
                        s += f64::from(dist[(yy * W + xx) as usize]);
                        k += 1.0;
                    }
                }
                let l_m = 4.0 * 1000.0 * s / k.max(1.0);
                if relief >= 1.0 && l_m > 0.0 && w.recharge_m_yr > 0.0 {
                    // K H = the transmissivity of the whole flow system (the profile's integral)
                    w.wtr = ground::wtr(w.recharge_m_yr, l_m, profs[c].cum_t(set.d_max_m), 1.0, relief, 8.0);
                }
                let m3 = profs[c].water_m(zc, head, delta) * area;
                target = round(m3 * mol_per_m3) as i128;
            }
            stock_before += self.cols[c].ground_mol;
            stock_now += target;
            // the pores' water: the open ocean pays what the column takes in and takes back what it gives
            let d = target - self.cols[c].ground_mol;
            self.cols[c].ground_mol = target;
            self.ocean[el(El::H)] -= 2 * d;
            self.ocean[el(El::O)] -= d;
            waters.push(w);
        }

        // the row: the land cells' depths, the flows, the criterion
        let mut depths: Vec<f64> = Vec::new();
        let (mut springs, mut runoff_sum) = (0u32, 0.0f64);
        for cell in 0..N {
            if z[cell] > 0.0 {
                depths.push(if sol.spring[cell] { 0.0 } else { (z[cell] - sol.head_m[cell]).max(0.0) });
                springs += u32::from(sol.spring[cell]);
                runoff_sum += net * shed[block[cell] as usize];
            }
        }
        let nl = depths.len().max(1) as f64;
        let bins = ground::fan_bins(&depths);
        depths.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let overland_m3 = runoff_sum * 1.0e6;
        let (mut gt1, mut lt1, mut dg, mut dl) = (0u32, 0u32, Vec::new(), Vec::new());
        for c in 0..n_cols {
            let w = &waters[c];
            if w.wtr.is_finite() {
                if w.wtr > 1.0 {
                    gt1 += 1;
                    dg.push(w.depth_m);
                } else {
                    lt1 += 1;
                    dl.push(w.depth_m);
                }
            }
        }
        dg.sort_by(|a, b| a.partial_cmp(b).unwrap());
        dl.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let wr = WaterRow {
            on: true,
            land_cells: depths.len() as u32,
            spring_cells: springs,
            depth_mean_m: depths.iter().sum::<f64>() / nl,
            depth_p10_m: ground::quantile(&depths, 0.1),
            depth_p50_m: ground::quantile(&depths, 0.5),
            depth_p90_m: ground::quantile(&depths, 0.9),
            fan_bins: bins,
            net_mean_m_yr: net,
            recharge_mean_m_yr: sol.recharge_m3_yr / 1.0e6 / nl,
            runoff_mean_m_yr: runoff_sum / nl,
            recharge_m3_yr: sol.recharge_m3_yr,
            springs_m3_yr: sol.springs_m3_yr,
            coast_m3_yr: sol.coast_total_m3_yr,
            imbalance: sol.imbalance(),
            bfi: if sol.springs_m3_yr + overland_m3 > 0.0 { sol.springs_m3_yr / (sol.springs_m3_yr + overland_m3) } else { f64::NAN },
            wtr_gt1_share: f64::from(gt1) / f64::from((gt1 + lt1).max(1)),
            wtr_depth_p50_gt1_m: ground::quantile(&dg, 0.5),
            wtr_depth_p50_lt1_m: ground::quantile(&dl, 0.5),
            stock_mol: stock_now,
            stock_change_mol: stock_now - stock_before,
            outer: sol.outer as u32,
            cg: sol.cg as u32,
            converged: sol.converged,
        };
        if self.water_secs.len() > t {
            self.water_secs[t] = clock.elapsed().as_secs_f64();
        } else {
            self.water_secs.push(clock.elapsed().as_secs_f64());
        }
        row.water = wr;
        // (a pass made again for an epoch replaces that epoch's: a test that changes the stack mid-history asks for it)
        if self.water.len() > t {
            self.water[t] = waters;
        } else {
            self.water.push(waters);
        }
        // the book is exact: the pores took what the open ocean gave
        let b = self.book()?;
        if b.same(&self.book0).is_err() {
            let d = b.same(&self.book0).err().unwrap_or([0; N_EL]);
            return Err(format!("the book broke in the ground water of epoch {t}: {d:?}"));
        }
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// ONE WATER: the erosion from the water that is really in the streams (HANDOFF-FIRST-PRINCIPLES.md "ONE WATER DESIGN")
// ---------------------------------------------------------------------------

/// What the start pass keeps of an epoch (`Realm::start_water`): the stream runoff of every map cell and the numbers the relief law reads per column.
#[derive(Clone, Debug, Default)]
pub struct StartWater {
    /// q_s of every map cell, m/yr: the overland runoff (the net water less what soaks in) plus the cell's springs' discharge over its 1 km2; 0 on the sea.
    pub q_cell: Vec<f64>,
    /// Per column: the mean of `q_cell` over the land cells of its block (the sea's cells have no stream), m/yr. The relief law's runoff (W2).
    pub q_col: Vec<f64>,
    /// Per column that holds lava for the present's window (W5): the land step the window starts at and the water the young lava sheds, m/yr.
    pub late: Vec<Option<(usize, f64)>>,
    /// Per column whose top bed at the epoch's start is carbonate (W4): the denudation of the bare rock by its own water, m/yr.
    pub e_sol: Vec<Option<f64>>,
}

/// What ONE WATER did in an epoch, over the land columns at its start (`EpochRow::one_water`; the rock class is the column's top bed: crystalline, lava,
/// carbonate, debris, evaporite).
#[derive(Clone, Debug, Default)]
pub struct OneWaterRow {
    pub on: bool,
    pub land_cols: u32,
    /// The columns of each class and the mean over them of q_s / net (the block mean the relief law read, over the climate's net water).
    pub class_cols: [u32; 5],
    pub class_q_net: [f64; 5],
    /// The mean of q_s / net over all land columns, and over the map's land cells (what the streams carry of the net water: the rest goes under the shore).
    pub q_net_mean: f64,
    pub cell_q_net_mean: f64,
    /// The mean factor of the relief term, (q_s / R_ref)^m, over the land columns, against the sky's one (`sky_factor`).
    pub factor_mean: f64,
    pub sky_factor: f64,
    /// W4: the columns whose top bed is carbonate and the denudation of the bare rock by its water, m/Myr.
    pub carbonate_cols: u32,
    pub e_sol_m_myr: f64,
    /// Columns of more than 1000 m of relief whose factor is under 0.1: a dry cliff, whose rockfall needs no water (named, not modelled).
    pub dry_cliff_cols: u32,
    /// W5: the columns that hold lava for the present's window, the mean of their q_s / net there, and how many of them stand at a spring in the epoch's END pass.
    pub late_cols: u32,
    pub late_q_net_mean: f64,
    pub late_spring_end: u32,
    pub secs: f64,
}

/// The class a top bed's rock makes for the row: crystalline 0, lava 1, carbonate 2, debris 3, evaporite 4.
fn class_of(l: Lith) -> usize {
    match l {
        Lith::Crystalline | Lith::Saprolite | Lith::Fissured => 0,
        Lith::Basalt | Lith::LavaClay => 1,
        Lith::Carbonate => 2,
        Lith::Evaporite => 4,
        _ => 3,
    }
}

impl Realm {
    /// THE START PASS (ONE WATER W1): the ground water of the ground the epoch STARTS on (`height[t]`), with the epoch's sky and the stacks as they are
    /// after the epoch's melts are laid, before the epoch's rivers and land step. It is a flux state, not a stock: it does not touch the book, the pores'
    /// water (`Column::ground_mol`), the end pass's table or its warm start. It keeps per map cell the stream runoff q_s = overland + spring (the water the
    /// cell's own streams carry; what leaves under the shore, and what comes up in another cell, is not this cell's), per column its block mean over the
    /// land cells, the carbonate tops' E_sol (W4) and the present's young lava's own share (W5), and writes `row.one_water`. `annual_k` and `p_air_atm` are
    /// the T and the free air's CO2 the caves read this epoch (`karst_epoch`).
    pub(super) fn water_start(&mut self, t: usize, annual_k: f64, p_air_atm: f64, row: &mut EpochRow) -> R<()> {
        // (a benchmark's shadow passes of the erosion law on the same stacks, ground and sky: `tests::erosion_shadow_hook`; nothing outside the tests)
        #[cfg(test)]
        tests::erosion_shadow_hook(&*self, t, annual_k, p_air_atm);
        if !self.set.one_water {
            return Ok(());
        }
        if !self.set.ground.on {
            return Err("Settings::one_water needs Settings::ground.on".to_string());
        }
        let clock = std::time::Instant::now();
        let set = self.set.ground.clone();
        let n_cols = self.cols.len();
        let height = self.height[t].clone();
        let (sw, pass) = self.start_water_with(&set, t, annual_k, p_air_atm);
        let net = pass.net;
        let (q_cell, q_col, late, e_sol) = (&sw.q_cell, &sw.q_col, &sw.late, &sw.e_sol);
        let (mut cell_sum, mut cell_n) = (0.0f64, 0u32);
        for cell in 0..N {
            if pass.z[cell] > 0.0 {
                cell_sum += q_cell[cell];
                cell_n += 1;
            }
        }
        let land = |c: usize| height[self.cols[c].cell] > 0;
        let (mut late_q_sum, mut late_n) = (0.0f64, 0u32);
        for c in 0..n_cols {
            if !land(c) {
                continue;
            }
            if let Some((_, q_late)) = late[c] {
                late_q_sum += q_late / net.max(1.0e-300);
                late_n += 1;
            }
        }
        let e_sol_rate = e_sol.iter().flatten().next().copied().unwrap_or(0.0);
        // the row
        let d = &self.set.denude;
        let mut r = OneWaterRow { on: true, sky_factor: denude::runoff_factor(d, net), ..OneWaterRow::default() };
        let (mut q_sum, mut f_sum, mut class_sum) = (0.0f64, 0.0f64, [0.0f64; 5]);
        let mut e_sol_n = 0u32;
        for c in 0..n_cols {
            if !land(c) {
                continue;
            }
            r.land_cols += 1;
            let k = class_of(pass.top[c]);
            r.class_cols[k] += 1;
            class_sum[k] += q_col[c] / net.max(1.0e-300);
            q_sum += q_col[c] / net.max(1.0e-300);
            let f = denude::runoff_factor(d, q_col[c]);
            f_sum += f;
            if e_sol[c].is_some() {
                e_sol_n += 1;
            }
            if f64::from(self.relief[t][c]) > 1000.0 && f < 0.1 {
                r.dry_cliff_cols += 1;
            }
        }
        let nl = f64::from(r.land_cols.max(1));
        r.q_net_mean = q_sum / nl;
        r.factor_mean = f_sum / nl;
        for k in 0..5 {
            r.class_q_net[k] = if r.class_cols[k] > 0 { class_sum[k] / f64::from(r.class_cols[k]) } else { f64::NAN };
        }
        r.cell_q_net_mean = if cell_n > 0 { cell_sum / (f64::from(cell_n) * net.max(1.0e-300)) } else { f64::NAN };
        r.carbonate_cols = e_sol_n;
        r.e_sol_m_myr = if e_sol_n > 0 { e_sol_rate * 1.0e6 } else { f64::NAN };
        r.late_cols = late_n;
        r.late_q_net_mean = if late_n > 0 { late_q_sum / f64::from(late_n) } else { f64::NAN };
        r.secs = clock.elapsed().as_secs_f64();
        row.one_water = r;
        if self.start_water.len() > t {
            self.start_water[t] = sw;
        } else {
            self.start_water.push(sw);
        }
        Ok(())
    }

    /// THE START PASS under the laws `set` (the part of `water_start` a benchmark's shadow shares with it; it changes nothing): the ground water of the ground epoch
    /// `t` starts on, with the epoch's sky and the stacks as they are now, and what the relief law reads of it (`StartWater`: q_s of every cell, its block mean per
    /// column, W4's E_sol of the carbonate tops, W5's young lava). `set` is the realm's own ground-water laws, or a variant of them (the mantle on, the storm by sky).
    fn start_water_with(&self, set: &ground::Set, t: usize, annual_k: f64, p_air_atm: f64) -> (StartWater, Pass) {
        let n_cols = self.cols.len();
        let height = self.height[t].clone();
        let warm = if self.water_head.len() == N { Some(&self.water_head[..]) } else { None };
        let pass = self.ground_pass_with(set, t, &height, false, warm);
        let net = pass.net;
        // W1: the stream runoff of every land cell, and the mean of it over each block's land
        let mut q_cell = vec![0.0f64; N];
        let (mut sum, mut cnt) = (vec![0.0f64; n_cols], vec![0u32; n_cols]);
        for cell in 0..N {
            if pass.z[cell] > 0.0 {
                let c = pass.block[cell] as usize;
                q_cell[cell] = net * pass.shed[c] + pass.sol.spring_m3_yr[cell] / 1.0e6;
                sum[c] += q_cell[cell];
                cnt[c] += 1;
            }
        }
        let q_col: Vec<f64> = (0..n_cols).map(|c| if cnt[c] > 0 { sum[c] / f64::from(cnt[c]) } else { net }).collect();
        // W4 (amended): the carbonate top bed's lowering, E_sol = net x s x ceq(T, soil air) x V_calcite, s = `Settings::one_water_saturation` (the switch of the
        // caves' rate law: White 2007 p. 46 Eq. [2], Gabrovsek 2007 p. 10-11; karst-denudation.md 11a, 11b). judgment: the open-system ceq (the water at the top of
        // the epikarst is in contact with the soil air, as in White's Eq. [2] and Dreybrodt & Kaufmann's ceq: the realm's `ceq_open` is 0.57 mol/m3 at 20 C and
        // 400 ppm against their 0.57 measured at 25 C); the soil air is the free air's CO2 plus the world's soil excess (0: lifeless).
        let p_soil = p_air_atm + self.set.soil_excess_atm;
        let ceq_mol_m3 = karst::ceq_open(annual_k, p_soil) * 1.0e6;
        let e_sol_rate = net * self.set.one_water_saturation * ceq_mol_m3 * karst::V_CALCITE * 1.0e-6;
        let land = |c: usize| height[self.cols[c].cell] > 0;
        let mut e_sol: Vec<Option<f64>> = vec![None; n_cols];
        // W5: a column that holds plume lava for the present's window: that window's water is the young lava's own overland share (age = half the window,
        // as `ground_rocks` ages it). judgment: no spring on a growing shield's flank (printed against the end pass's spring flags).
        let mut late: Vec<Option<(usize, f64)>> = vec![None; n_cols];
        let sky = self.sky_index(t);
        for c in 0..n_cols {
            if !land(c) {
                continue;
            }
            // (a cooked carbonate is marble: crystalline for the water, the rivers and here)
            if self.cols[c].beds.last().map_or(false, |b| b.kind == Kind::Carbonate && b.meta.is_none()) {
                e_sol[c] = Some(e_sol_rate);
            }
            if !self.late_beds[c].is_empty() {
                if let Some(k0) = self.late_cut(c) {
                    let area = self.area_m2();
                    let top = self.late_beds[c].last().expect("a held bed");
                    let rock = Rock { lith: Lith::Basalt, age_yr: 0.5 * self.tube_window_yr[c], th_m: island::thickness_m(&top.layer, area), porosity: f64::from(top.layer.porosity_pm) / 1000.0 };
                    // (THE WEATHERED MANTLE: the window's lava has the clay of a lava old enough to have a soil only where its resurfacing time is: the shield's
                    // flows come a flow unit at a time, kyr apart, so it has none unless the rise is slow)
                    let mut late_rocks = vec![rock];
                    if set.mantle {
                        if let Some(land) = self.mantle_land(set, c, t, self.resurfacing_yr(c)) {
                            let mut with = set.mantle_over(&rock, &land);
                            with.push(rock);
                            late_rocks = with;
                        }
                    }
                    let k_late = set.surface_k_of(&late_rocks, self.gravity).unwrap_or_else(|| set.surface_k_m_yr(&rock, self.gravity));
                    let q_late = net * set.runoff_share_in(sky, k_late);
                    late[c] = Some((k0, q_late));
                }
            }
        }
        (StartWater { q_cell, q_col, late, e_sol }, pass)
    }

    /// W5's check, after the epoch's END pass: how many of the columns that held young lava for the present's window stand at a spring there.
    pub(super) fn water_start_check(&self, t: usize, row: &mut EpochRow) {
        let (Some(sw), Some(w)) = (self.start_water.get(t), self.water.get(t)) else { return };
        row.one_water.late_spring_end = (0..self.cols.len()).filter(|&c| sw.late[c].is_some() && w[c].spring).count() as u32;
    }

    /// The runoff of every map cell the rivers carry down their network this epoch, m/yr (ONE WATER W3): the stream runoff q_s of the start pass.
    pub(super) fn one_water_cells(&self, t: usize) -> Option<&[f64]> {
        if !self.set.one_water {
            return None;
        }
        self.start_water.get(t).map(|s| &s.q_cell[..])
    }

    /// `iso_path_cut` with the stream runoff in place of the sky's one number (ONE WATER W2, W4, W5): the relief law's runoff is the column's block mean q_s
    /// (the relief term only: E0 is the sky's, as it was); a carbonate top bed's background is E_sol; in the present's window a column that holds young lava
    /// reads the lava's own overland share and E0. The relief's decay (the path's relief) runs on the same law. The rest is `iso_path_cut`'s: the column's
    /// share `base_frac` of the relief term, the rivers' slot.
    pub(super) fn iso_path_one_water(&self, c: usize, t: usize, cut: Option<usize>, sw: &StartWater) -> IsoPath {
        self.iso_path_one_water_with(&self.set.denude, c, t, cut, sw)
    }

    /// `iso_path_one_water` under the relief law's settings `d` (a benchmark's shadow of the same law with one of its numbers changed, e.g. `runoff_ref_m_yr`: the
    /// realm's own is `self.set.denude`); the same arithmetic, number for number.
    pub(super) fn iso_path_one_water_with(&self, d: &denude::Settings, c: usize, t: usize, cut: Option<usize>, sw: &StartWater) -> IsoPath {
        let set = &self.set;
        let q = sw.q_col[c];
        let late = sw.late[c];
        let e_of = |k: usize, r: f64| -> f64 {
            match late {
                Some((k0, q_late)) if k >= k0 => denude::denudation_in_climate_m_yr(d, r, q_late),
                _ => denude::denudation_in_climate_m_yr(d, r, q),
            }
        };
        let mut p = relief_path_steps(f64::from(self.relief[t][c]), set.epoch_years, set.rho_continent / set.rho_mantle, set.iso_steps, set.iso_max_windows, set.iso_window_ratio, cut, &e_of);
        // the column's share of the relief term, and the background under it: E0 (the sky's), or E_sol on a carbonate top until the young lava covers it
        let u = f64::from(self.base_frac[t][c]);
        let es = sw.e_sol[c];
        if u < 1.0 || es.is_some() {
            let bg0 = denude::denudation_in_climate_m_yr(d, 0.0, self.runoff_of(c, t));
            let n = set.iso_steps.max(1);
            let bg_step = |k: usize| -> f64 {
                match (late, es) {
                    (Some((k0, _)), _) if k >= k0 => bg0,
                    (_, Some(e)) => e,
                    _ => bg0,
                }
            };
            let last = p.e_m_yr.len() - 1;
            for k in 0..=last {
                p.e_m_yr[k] = bg_step(k.min(n - 1)) + u * (p.e_m_yr[k] - bg0).max(0.0);
            }
            let mut a = 0usize;
            for w in 0..p.years.len() {
                let end = p.ends[w];
                let bg_sum: f64 = (a..end).map(|k| bg_step(k) * p.step_years).sum();
                p.strip_m[w] = bg_sum + u * (p.strip_m[w] - bg0 * p.years[w]).max(0.0);
                p.e_win_m_yr[w] = if p.years[w] > 0.0 { p.strip_m[w] / p.years[w] } else { 0.0 };
                a = end;
            }
            p.total_m = p.strip_m.iter().sum();
        }
        p
    }
}

/// The epoch's ONE WATER row as a JSON member (with its trailing comma); nothing with the flag off.
pub(super) fn one_water_json(e: &EpochRow) -> String {
    let r = &e.one_water;
    if !r.on {
        return String::new();
    }
    let arr = |v: &[f64]| v.iter().map(|&x| jn(x)).collect::<Vec<_>>().join(",");
    format!(
        "\"one_water\":{{\"land_cols\":{},\"class_cols\":{:?},\"class_q_net\":[{}],\"q_net_mean\":{},\"cell_q_net_mean\":{},\"factor_mean\":{},\"sky_factor\":{},\"carbonate_cols\":{},\"e_sol_m_myr\":{},\"dry_cliff_cols\":{},\"late_cols\":{},\"late_q_net_mean\":{},\"late_spring_end\":{},\"secs\":{}}},",
        r.land_cols,
        r.class_cols,
        arr(&r.class_q_net),
        jn(r.q_net_mean),
        jn(r.cell_q_net_mean),
        jn(r.factor_mean),
        jn(r.sky_factor),
        r.carbonate_cols,
        jn(r.e_sol_m_myr),
        r.dry_cliff_cols,
        r.late_cols,
        jn(r.late_q_net_mean),
        r.late_spring_end,
        jn(r.secs)
    )
}

/// What one ground-water solve gives (`Realm::ground_pass`).
struct Pass {
    net: f64,
    z: Vec<f64>,
    block: Vec<u32>,
    profs: Vec<ground::Profile>,
    k_inf: Vec<f64>,
    shed: Vec<f64>,
    delta: f64,
    sol: ground::Solution,
    /// The class of each column's top bed.
    top: Vec<Lith>,
}

/// The distance (cells of the map, 4-neighbour steps) of every cell to the nearest sea cell or stream cell (a land cell that drains `river_km2` cells or more).
fn distance_to_water(above: &[i16], area: &[u32], river_km2: u32) -> Vec<f32> {
    let mut dist = vec![f32::INFINITY; N];
    let mut queue: std::collections::VecDeque<usize> = std::collections::VecDeque::new();
    for i in 0..N {
        if above[i] <= 0 || area[i] >= river_km2 {
            dist[i] = 0.0;
            queue.push_back(i);
        }
    }
    while let Some(i) = queue.pop_front() {
        let (x, y) = ((i as i32) % W, (i as i32) / W);
        for (dx, dy) in [(1, 0), (-1, 0), (0, 1), (0, -1)] {
            let (nx, ny) = (x + dx, y + dy);
            if nx < 0 || ny < 0 || nx >= W || ny >= H {
                continue;
            }
            let j = (ny * W + nx) as usize;
            if dist[j] > dist[i] + 1.0 {
                dist[j] = dist[i] + 1.0;
                queue.push_back(j);
            }
        }
    }
    for d in dist.iter_mut() {
        if !d.is_finite() {
            *d = 0.0;
        }
    }
    dist
}

#[cfg(test)]
#[path = "../../../tests/world/chem/realm_water__tests.rs"]
mod tests;
