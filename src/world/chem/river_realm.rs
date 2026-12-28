//! The realm's rivers: the hook of `river.rs` into the epoch (`Settings::river`, RIVERS DESIGN in the handoff). A child module of
//! `realm` so it reads the realm's own state; `realm.rs` calls it in four places only (`Realm::step`, `iso_path_cut`,
//! `finish_ground`, `to_json`).
//!
//! The epoch's river, in order (`river_epoch`, called once the epoch's drainage is known and before the land step):
//!  1. the network: the D8 tree of `drain_map(height[t])`, the sea and closed basins skipped; the filled ground; the bed at the start
//!     (filled ground less the depth the rivers carried in, `Realm::river_d`);
//!  2. the rock of every river cell: the stack of the column that gives the cell's rock (`river_owner`), walked top down from the depth the bed stands at below the cell's
//!     ground (`river_strata`, `river::strata_of`); each class in it has its K from the table of `river::Set::k`, times the relief law's own runoff factor;
//!  3. the bed is cut for the epoch through those rocks, each part of the cut with the K of the rock it is in, while the rock under it rises (`river::incise_layered`): the heights are
//!     the sea's, and the strip of every column (its relief-law lowering over the epoch, without the rivers: the ROCK it loses, isostasy feeding it all the way) is read off `iso_path`.
//!     The rock of a column rises by `rebound x strip` (`rebound` = `rho_continent / rho_mantle`, the number the relief path passes: erosion at E lowers the ground by (1 - rebound) E) and
//!     its ground comes down by `(1 - rebound) x strip` only. The strip at the cell is the columns' laid over the map's cells as the map's own ground is (`DatumGrid`, the weights of
//!     `Realm::datum_map`: bilinear between the columns' centres, the edge column's outside the outermost ones), since the rock and the ground at the cell move by that mix and not by one
//!     column's whole strip; the solver is given the rise of the rock at each cell, `rebound x strip / epoch`;
//!  4. the slot: the width of the bed x its length x the river's cut beyond that strip is rock the cell's owner gives over the epoch (`river_extra`, m/yr over the block; `iso_path_cut`
//!     adds it to the column's E so the stack cut, the weathering and the debris routing carry it: the book needs nothing new). The river's cut in the rock's frame is the bed's lowering
//!     against the sea, `z0 - z1`, plus the rise of the rock under it, `rebound x strip`; less the column's `strip` that is `(z0 - z1) - (1 - rebound) x strip`, the number the slot is made of;
//!  5. the depth the bed keeps below the ground is carried, in the sea's frame (`river_d`; it belongs to the map cell, and the ground over it falls by `(1 - rebound)` of the rock's lowering, the
//!     strips and the slots of the columns laid over the map as the map's ground is (`DatumGrid`), not by those of the cell's owner: a cell whose block's sample stands in the sea has the rock of a
//!     neighbour, and a lowering that is the mix of its land neighbours' and the sea column's, which is none, by the cell's place between their centres), the solver's own bed is kept per cell
//!     (`river_bed`: nothing in the play reads it) and the rows are made. The row's rates are in the rock's frame, to be read against the column's strip (`river::Row`).
//!     One approximation: the slots' own rock (`extra_m`) rebounds too, and that rise is not given to the bed (the slots' rock is a small part of the strip: the N = 32 test holds its mean
//!     over the columns under 5 % of the mean strip).
//!
//! What the rivers gave an epoch is kept for that epoch, so that the play can be recomputed after it with the rivers on: the epoch's `river_extra` (`river_extra_kept`, read by
//! `iso_path_cut` through `river_extra_at`) and the depths `river_d` stood at when the epoch's relief was read (`river_d_kept`, kept by `finish_ground`; `river_relief_at` gives the
//! relief of a column at a past epoch back from them, by the function the play read it with). The play reads the carried values exactly as it did: nothing it computes has moved.

use super::*;
use std::time::Instant;

/// The settings' class of a bed.
fn lith_of(b: &Bed) -> river::Lith {
    use river::Lith;
    if b.meta.is_some() {
        return Lith::Crystalline;
    }
    match b.kind {
        Kind::Cumulate | Kind::Intrusive | Kind::Basement => Lith::Crystalline,
        Kind::Flow | Kind::Pillow => Lith::Lava,
        Kind::Hyaloclastite => Lith::Volcaniclastic,
        Kind::Carbonate => Lith::Carbonate,
        Kind::Clastic | Kind::Regolith => Lith::Clastic,
        Kind::Evaporite => Lith::Salt,
    }
}

impl Realm {
    /// A column's rock for the rivers, top down: for each run of beds of one class (`lith_of`), the depth of the run's bottom below the top of the stack, m (the thickness of the
    /// beds by `island::thickness_m`, the one the stack cut strips by), and the class. A bed with no thickness holds no rock and is left out. Below the pile the rock is the
    /// basement, crystalline (a column with no bed is crystalline), so the last run has no bottom: infinity.
    pub(super) fn river_strata(&self, c: usize) -> Vec<(f64, river::Lith)> {
        let area = self.area_m2();
        let mut out: Vec<(f64, river::Lith)> = Vec::new();
        let mut depth = 0.0f64;
        for b in self.cols[c].beds.iter().rev() {
            let h = island::thickness_m(&b.layer, area);
            if !(h > 0.0 && h.is_finite()) {
                continue;
            }
            depth += h;
            let l = lith_of(b);
            match out.last_mut() {
                Some(last) if last.1 == l => last.0 = depth,
                _ => out.push((depth, l)),
            }
        }
        match out.last_mut() {
            Some(last) if last.1 == river::Lith::Crystalline => last.0 = f64::INFINITY,
            _ => out.push((f64::INFINITY, river::Lith::Crystalline)),
        }
        out
    }

    /// The column whose block holds map cell `i`.
    fn river_block(&self, i: usize) -> usize {
        let n = self.set.grid_n.max(1) as usize;
        let (w, h) = (W as usize, H as usize);
        let (nx, ny) = (w / n, h / n);
        (((i / w) / n).min(ny - 1)) * nx + ((i % w) / n).min(nx - 1)
    }

    /// The land column that gives the rock of a river cell (the stack its bed is cut through and the stack its slot is taken from, not the lowering of its ground: that is the
    /// map's own at the cell, the columns' laid over the cells by `DatumGrid`, `river_epoch`): its own block's if that block stands on land (`height`), else the nearest land
    /// block among the eight round it (by the distance of the block's sample cell), else none. A block's sample that stands in the sea one epoch and on land the next changes
    /// its cells' owner back and forth.
    fn river_owner(&self, i: usize, height: &[i16]) -> Option<usize> {
        let c = self.river_block(i);
        if height[self.cols[c].cell] > 0 {
            return Some(c);
        }
        let n = self.set.grid_n.max(1) as usize;
        let (w, h) = (W as usize, H as usize);
        let (nx, ny) = ((w / n) as i64, (h / n) as i64);
        let (bx, by) = ((c as i64) % nx, (c as i64) / nx);
        let (x, y) = ((i % w) as i64, (i / w) as i64);
        let mut best: Option<(i64, usize)> = None;
        for dy in -1..=1i64 {
            for dx in -1..=1i64 {
                let (px, py) = (bx + dx, by + dy);
                if (dx == 0 && dy == 0) || px < 0 || py < 0 || px >= nx || py >= ny {
                    continue;
                }
                let k = (py * nx + px) as usize;
                if height[self.cols[k].cell] <= 0 {
                    continue;
                }
                let (cx, cy) = (i64::from(self.cols[k].at.0), i64::from(self.cols[k].at.1));
                let d2 = (cx - x) * (cx - x) + (cy - y) * (cy - y);
                if best.map_or(true, |b| (d2, k) < b) {
                    best = Some((d2, k));
                }
            }
        }
        best.map(|b| b.1)
    }

    /// The highest and lowest ground of the relief window of a cell with the rivers' beds in it: the lowest is the lowest of (ground less
    /// the depth the bed keeps below it), as the map cannot resolve a gorge narrower than its columns' spacing (`Settings::river
    /// .relief_feedback`). Off, or with no bed cut yet, it is `window_in`'s. The depths are the realm's own (`river_d`).
    pub(super) fn river_window(&self, height: &[i16], cell: usize, radius_km: f64) -> (i32, i32) {
        self.river_window_with(&self.river_d, height, cell, radius_km)
    }

    /// `river_window` with the beds' depths given: the realm's (`river_d`) when the epoch's relief is read, or the depths an epoch's relief was read with
    /// (`river_d_kept`) when it is read again after the play. The one function of both.
    fn river_window_with(&self, depth: &[f32], height: &[i16], cell: usize, radius_km: f64) -> (i32, i32) {
        let (hi, lo) = window_in(height, cell, radius_km);
        if !(self.set.river.on && self.set.river.relief_feedback) || hi == i32::MIN {
            return (hi, lo);
        }
        let mut lo2 = lo;
        for j in river::window_cells(W as usize, H as usize, cell, radius_km) {
            let d = depth[j];
            if d > 0.0 && height[j] > 0 {
                lo2 = lo2.min((f64::from(height[j]) - f64::from(d)).round() as i32);
            }
        }
        (hi, lo2)
    }

    /// The relief of every column on the map `height` with the beds' depths `depth` in its window (`river_relief_with`; 0 where the column is not land), and the share
    /// of the way up its window each column stands (`base_frac`: 1 where the physics is off or the column is not land, or the window is flat). The epoch's map pass reads
    /// them with the depths the beds start the epoch with; the implicit coupling reads them again with the depths it solves for (`water_and_rivers`).
    pub(super) fn read_relief(&self, height: &[i16], depth: &[f32]) -> (Vec<f32>, Vec<f32>) {
        let radius = self.set.relief_radius_km;
        let relief = self.cols.iter().map(|c| if height[c.cell] > 0 { self.river_relief_with(depth, height, c.cell, radius) as f32 } else { 0.0 }).collect();
        let frac = self
            .cols
            .iter()
            .map(|col| {
                let cell = col.cell;
                if !self.set.physics() || height[cell] <= 0 {
                    return 1.0;
                }
                let (hi, lo) = self.river_window_with(depth, height, cell, radius);
                let lo = lo.max(0);
                if hi - lo <= 0 { 1.0 } else { (f64::from(height[cell] - lo as i16) / f64::from(hi - lo)).clamp(0.0, 1.0) as f32 }
            })
            .collect();
        (relief, frac)
    }

    /// THE EPOCH'S WATER AND RIVERS: the start pass of the ground water (`water_start`) and the rivers' step (`river_epoch`), once with the relief read at the epoch's
    /// start; with `river::Set::relief_implicit` (and the rivers and their feedback on) again with the relief read from the depths the beds end the epoch with, by the
    /// damped fixed point of `relief_damping`, until no cell's depth moves more than `relief_tol_m` or `relief_iter_max` solves were made. Each solve starts from the same
    /// depths (`river_d` as the epoch found it); `water_start` and `river_epoch` replace what they set, so the last solve is the epoch's. The relief, the base shares
    /// and the depths they were read with (`river_d_kept[t]`, which `river_relief_at` reads again after the play) are the last solve's.
    pub(super) fn water_and_rivers(&mut self, t: usize, drain: &Drainage, runoff: f64, annual_k: f64, p_air_atm: f64, row: &mut EpochRow) -> R<()> {
        self.water_start(t, annual_k, p_air_atm, row)?;
        self.river_epoch(t, drain, runoff, row)?;
        let set = self.set.river.clone();
        if !(set.on && set.relief_feedback && set.relief_implicit) {
            return Ok(());
        }
        let d0 = self.river_d_kept[t].clone();
        let (mut solves, mut water_passes) = (1u32, 1u32);
        // whether the start pass was made with the relief the last river solve was made with (the epoch's first was), and whether every solve makes it again (from the
        // first time the relief held on a pass made with another relief: the pass can move the relief again, through the rivers' discharge and its own mantle)
        let (mut water_fresh, mut water_each) = (true, false);
        let (mut hist, mut moving): (Vec<f32>, Vec<u32>) = (Vec::new(), Vec::new());
        loop {
            // THE TEST, exact in what the law reads: the columns read the relief (whole metres: the window's heights are whole and its lowest point is rounded) and,
            // from the same window, their base share. The solve is the backward step's when the relief read from the depths it ENDS with is the relief it was made with
            let (rel_end, _) = self.read_relief(&self.height[t], &self.river_d);
            let mut residual = 0.0f32;
            let mut n_moving = 0u32;
            for (c, &x) in rel_end.iter().enumerate() {
                let m = (x - self.relief[t][c]).abs();
                residual = residual.max(m);
                n_moving += u32::from(m > set.relief_tol_m);
            }
            hist.push(residual);
            moving.push(n_moving);
            row.river.relief_solves = solves;
            row.river.relief_water_passes = water_passes;
            row.river.relief_residual_m = f64::from(residual);
            row.river.relief_residuals_m = hist.clone();
            row.river.relief_moving_cells = moving.clone();
            let last = solves as usize >= set.relief_iter_max;
            if water_fresh && (residual <= set.relief_tol_m || last) {
                return Ok(());
            }
            // THE NEXT SOLVE. The rivers' step is about a hundredth of the start pass's cost, so the rivers are solved alone on the start pass already made while the
            // relief moves, and the start pass is made again when the relief holds; from then on every solve makes it again (and the last solve allowed always does):
            // the epoch keeps only a solve whose start pass and rivers were both made with the relief it was tested on
            water_each |= residual <= set.relief_tol_m;
            let water = water_each || solves as usize + 1 >= set.relief_iter_max;
            if residual > set.relief_tol_m {
                // the depths the relief is read with move toward the end's: the whole way at the first (a cell whose end does not answer its relief is then done), then
                // `relief_damping` of the way (a cell whose end answers against its relief, the cycle's, then comes to its balance instead of swinging past it)
                let w = if solves == 1 { 1.0 } else { set.relief_damping };
                let read = &self.river_d_kept[t];
                let next: Vec<f32> = read.iter().zip(&self.river_d).map(|(&a, &e)| a + w * (e - a)).collect();
                let (relief, frac) = self.read_relief(&self.height[t], &next);
                self.relief[t] = relief;
                self.base_frac[t] = frac;
                self.river_d_kept[t] = next;
            }
            // the solve again from the epoch's own start depths
            self.river_d = d0.clone();
            #[cfg(test)]
            tests::unrecord();
            if water {
                // the start pass again as the epoch's first was made: before its own entry (`iso_path_cut` reads the sky's one number until `start_water[t]` is there,
                // and the pass's mantle and hillslope read `iso_path_cut`)
                self.start_water.truncate(t);
                self.water_start(t, annual_k, p_air_atm, row)?;
                water_passes += 1;
            }
            water_fresh = water;
            self.river_epoch(t, drain, runoff, row)?;
            solves += 1;
        }
    }

    /// `relief_in` of the same window with the rivers' beds in it (`river_window`).
    pub(super) fn river_relief(&self, height: &[i16], cell: usize, radius_km: f64) -> f64 {
        self.river_relief_with(&self.river_d, height, cell, radius_km)
    }

    /// `river_relief` with the beds' depths given (`river_window_with`).
    fn river_relief_with(&self, depth: &[f32], height: &[i16], cell: usize, radius_km: f64) -> f64 {
        let (hi, lo) = self.river_window_with(depth, height, cell, radius_km);
        if hi == i32::MIN {
            return 0.0;
        }
        f64::from((hi - lo.max(0)).max(0))
    }

    /// The relief column `c` had in epoch `t`, m, recomputed after the play: the epoch's own map (`height[t]`) and the depths the beds kept under the ground when the epoch's
    /// relief was read (`river_d_kept[t]`), through the function the play read it with (`river_relief_with`), 0 where the column is not land in that map, as the play has it.
    /// `relief[t][c]` is this number as an f32. With the rivers off (or `relief_feedback` off) it is `relief_in` of the map, exactly.
    pub fn river_relief_at(&self, c: usize, t: usize) -> f64 {
        let (cell, height) = (self.cols[c].cell, &self.height[t]);
        if height[cell] > 0 { self.river_relief_with(&self.river_d_kept[t], height, cell, self.set.relief_radius_km) } else { 0.0 }
    }

    /// The rock the rivers' bed slots took from column `c` over the strip of the relief law in epoch `t`, m/yr over the column's block, which `iso_path_cut` adds to the column's
    /// E: the epoch's own once its river step has run (`river_extra_kept`, so a past epoch's can be asked after the play), and until then the working value `river_extra` (the
    /// epoch before's, until the epoch's river step has zeroed and set it).
    pub fn river_extra_at(&self, c: usize, t: usize) -> f64 {
        self.river_extra_kept.get(t).map_or(self.river_extra[c], |e| e[c])
    }

    /// THE SOURCE OF DISCHARGE, the one switch: the local runoff of every map cell this epoch, m/yr (each cell's own 1 km2). Today the epoch's sky scalar
    /// (`runoff_of`, the same over the map, `epoch_runoff`); the ground water's overland runoff (`ground.rs`) is the next source and plugs in here as
    /// another array, the discharge of every river, its width and the climate factor of its K following from it (`river_epoch`).
    fn river_runoff_map(&self, t: usize, epoch_runoff: f64) -> Vec<f64> {
        // ONE WATER (W3): the stream runoff of the epoch's start pass (overland + springs), the water the rivers really carry
        if let Some(q) = self.one_water_cells(t) {
            return q.to_vec();
        }
        vec![epoch_runoff; (W * H) as usize]
    }

    /// THE EPOCH'S RIVERS (module doc). Sets `river_extra` (m/yr of every column, which `iso_path_cut` adds to its E), carries `river_d` and
    /// writes `row.river`. Keeps the solver's bed in `river_bed`. Nothing at all happens with the flag off.
    pub(super) fn river_epoch(&mut self, t: usize, drain: &Drainage, runoff: f64, row: &mut EpochRow) -> R<()> {
        self.river_extra.iter_mut().for_each(|x| *x = 0.0);
        // the epoch's entry of the history is made when the step has set `river_extra` (until then the epoch reads the working value, as it always did)
        self.river_extra_kept.resize(t, vec![0.0; self.river_extra.len()]);
        if !self.set.river.on {
            self.river_extra_kept.push(self.river_extra.clone());
            return Ok(());
        }
        let clock = Instant::now();
        let set = self.set.river.clone();
        let (w, h) = (W as usize, H as usize);
        let n_cells = w * h;
        let t_e = self.set.epoch_years;
        let n_blk = self.set.grid_n.max(1) as usize;
        let height: Vec<i16> = self.height[t].clone();
        let skip: Vec<bool> = (0..n_cells).map(|i| height[i] <= 0 || drain.fate[i] == Fate::Closed).collect();
        let net = river::Net { w, h, height: &height, down: &drain.down, area_km2: &drain.area, skip: &skip };
        let order = net.downstream_order();
        let level = river::filled(&net, &order);
        // the columns: strip of the relief law (rock thickness over the epoch, without the rivers)
        let ncols = self.cols.len();
        let on_land: Vec<bool> = (0..ncols).map(|c| height[self.cols[c].cell] > 0).collect();
        let strip: Vec<f64> = (0..ncols).map(|c| if on_land[c] { self.iso_path(c, t).total_m } else { 0.0 }).collect();
        // the columns' lowering of the ground over the epoch is laid over the map's cells by the weights the map's own ground is laid by (`DatumGrid`, `Realm::datum_map`): the ground at a cell
        // is bilinear between the columns' centres, so it falls by the same mix of the columns' lowerings, not by the whole of the column whose block the cell stands in. A column under the
        // sea enters with its own values, none (strip 0, and `extra_m` is booked to land columns only), as the map's ground between it and a land column is the straight line between them
        let grid = DatumGrid::new(self.set.grid_n);
        // THE ROCK RISES, THE FRAME IS THE SEA'S. The strip is the ROCK the column loses over the epoch, isostasy feeding it all the way: with `rebound` = rho_continent / rho_mantle (the number
        // `relief_path_cut` and `iso_path_one_water_with` both pass to the relief path, so the one every column's strip was made with) the rock rises by `rebound x strip` and the ground comes
        // down against the sea by `(1 - rebound) x strip`. The bed is cut in the sea's frame while its rock rises at the strip's laid over the map (`strip_cell`, the columns' mix at the cell)
        // times `rebound`, per year: the solver's `uplift`
        let rebound = self.set.rho_continent / self.set.rho_mantle;
        // the discharge of every cell from the source of discharge, and the runoff its catchment mean is (the relief law's own factor on it)
        let q_field = river::discharge_field(&net, &order, &self.river_runoff_map(t, runoff));
        // the rock of every column, top down (`river_strata`): the rocks a bed meets as it is cut down through a column's stack
        let column: Vec<Vec<(f64, river::Lith)>> = (0..ncols).map(|c| self.river_strata(c)).collect();
        let mut rf_cell = vec![0.0f64; n_cells];
        let mut own = vec![usize::MAX; n_cells];
        for &iu in &order {
            let i = iu as usize;
            own[i] = self.river_owner(i, &height).unwrap_or(usize::MAX);
            let mean_runoff = q_field[i] * river::SECONDS_PER_YEAR / (f64::from(drain.area[i].max(1)) * 1.0e6);
            rf_cell[i] = denude::runoff_factor(&self.set.denude, mean_runoff);
        }
        let z0 = river::start_bed(&net, &order, &level, &self.river_d);
        // the strip at every cell of the network (the columns' laid over the map) and the rise of the rock under it, m/yr
        let mut strip_cell = vec![0.0f64; n_cells];
        let mut uplift = vec![0.0f64; n_cells];
        for &iu in &order {
            let i = iu as usize;
            strip_cell[i] = grid.at(&strip, i % w, i / w);
            uplift[i] = rebound * strip_cell[i] / t_e;
        }
        // the rocks of each channel cell's cut: the stack of the column that gives the cell's rock (`river_owner`), from the depth the bed stands below the cell's ground at the
        // epoch's start down, each rock with the constant of the law of its own class (the class's K, the cell's runoff factor, area and step); `ka` is the one of the rock the bed
        // is in at the start (the knickpoints' celerity and the row's classes read it)
        let mut strata = river::Strata::new(n_cells);
        let mut ka = vec![0.0f64; n_cells];
        let mut start_lith = vec![river::Lith::Crystalline; n_cells];
        for &iu in &order {
            let i = iu as usize;
            if !(river::coefficient(&net, i, 1.0, set.m, set.n, set.channel_km2) > 0.0) {
                continue;
            }
            let rock_col = if own[i] != usize::MAX { own[i] } else { self.river_block(i) };
            let rocks = river::strata_of(&column[rock_col], f64::from(height[i]), z0[i], |l| river::coefficient(&net, i, set.k_of(l, rf_cell[i]) as f32, set.m, set.n, set.channel_km2));
            ka[i] = rocks[0].ka;
            start_lith[i] = rocks[0].lith;
            strata.set(i, &rocks);
        }
        let mut z1 = z0.clone();
        // under its ground: the ground at a cell falls `(1 - rebound) / rebound` for each metre its rock rises, and a bed the law would leave over it comes down with it
        river::incise_under_ground(&net, &order, &strata, &uplift, &level, (1.0 - rebound) / rebound, set.n, t_e, set.steps, &mut z1);
        // the slot: width x length x the river's cut beyond the column's strip, as a depth over the block. The river's cut is in the rock's frame `(z0 - z1) + rebound x strip` (the bed's
        // lowering against the sea and the rise of the rock under it), the column's own strip is the rock the relief law takes there, so the rock the river takes beyond it is
        // `(z0 - z1) - (1 - rebound) x strip`, in either frame
        let block_m2 = (n_blk * n_blk) as f64 * 1.0e6;
        let mut extra_m = vec![0.0f64; ncols];
        let mut r = river::Row { on: true, ..river::Row::default() };
        let mut lith_n = [0u32; 6];
        let mut lith_e = [0.0f64; 6];
        let (mut e_sum, mut e_col_sum, mut d_sum) = (0.0f64, 0.0f64, 0.0f64);
        let mut unowned_m3 = 0.0f64;
        for &iu in &order {
            let i = iu as usize;
            if !(ka[i] > 0.0) {
                continue;
            }
            // the bed's lowering against the sea (the solver's answer, the rise of its rock in it) and the river's cut in the rock's frame
            let inc = z0[i] - z1[i];
            let c = own[i];
            // the ground at the cell is lowered by the strip of the columns laid over the map (`grid`): the rock of the slot is the owner's (`river_owner`), the lowering is the cell's own.
            // This is the strip alone: the slots' rock (`extra_m`) is still being booked in this loop, so a reading of it here would depend on how far the loop has got; the ground's fall by it
            // is read after the loop, when every column's is complete
            let strip_i = strip_cell[i];
            let cut = inc + rebound * strip_i;
            let d = drain.down[i] as usize;
            let q = q_field[i];
            let vol = set.width_m(q) * river::step_m(i, d, w) * (inc - (1.0 - rebound) * strip_i).max(0.0);
            if c != usize::MAX {
                extra_m[c] += vol / block_m2;
            } else {
                unowned_m3 += vol;
            }
            r.channel_cells += 1;
            let l = start_lith[i] as usize;
            lith_n[l] += 1;
            // the row's rates are in the rock's frame, to be read against the column's strip
            let e = cut / t_e * 1.0e6;
            lith_e[l] += e;
            e_sum += e;
            e_col_sum += strip_i / t_e * 1.0e6;
            r.e_riv_max_m_myr = r.e_riv_max_m_myr.max(e);
            r.cut_cells += u32::from(cut >= 1.0);
            r.faster_cells += u32::from(cut > strip_i + 1.0);
        }
        // the rock the columns give, as a rate over the epoch (the stack cut reads it through `iso_path_cut`)
        for c in 0..ncols {
            self.river_extra[c] = extra_m[c] / t_e;
        }
        self.river_extra_kept.push(self.river_extra.clone());
        // the depth the bed keeps below the ground at the end, in the sea's frame: the bed stands `z0 - z1` lower against the sea (the solver's answer, the rise of its rock in it) and the ground at
        // the cell has fallen by `(1 - rebound)` of its rock's lowering, the columns' whole lowering (the relief law's strip and the slots' rock, as `iso_path_cut` lowers them) laid over the map as the
        // map's ground is; the rest of that rock's lowering came up under the ground as the rebound. The slots' rock is complete here, whichever cell booked it to whichever column. (The slots' own
        // rock rebounds too, and that rise is not given to the bed: the one approximation, a small part of the strip)
        let low_all: Vec<f64> = (0..ncols).map(|c| strip[c] + extra_m[c]).collect();
        let mut depth_new = vec![0.0f32; n_cells];
        for &iu in &order {
            let i = iu as usize;
            // the depth belongs to the map cell: the ground over it falls by `(1 - rebound)` of the rock's lowering by the strips and the slots of the columns round it (`strip_cell` above), whoever
            // `river_owner` gives the cell's rock to this epoch. (A column under the sea has neither: `extra_m` is only ever booked to a column on land.)
            let strip_all = grid.at(&low_all, i % w, i / w);
            let before = (level[i] - z0[i]).max(0.0);
            depth_new[i] = river::deepen(before as f32, z0[i] - z1[i], (1.0 - rebound) * strip_all);
            if ka[i] > 0.0 {
                d_sum += f64::from(depth_new[i]);
                r.depth_max_m = r.depth_max_m.max(f64::from(depth_new[i]));
            }
        }
        // the canyons: depth below the rim (the highest ground of the relief window), at the epoch's start map
        let radius = self.set.relief_radius_km;
        let mut canyon_depth = vec![0.0f32; n_cells];
        for &iu in &order {
            let i = iu as usize;
            if !(ka[i] > 0.0) || drain.area[i] < set.canyon_km2 || depth_new[i] < set.canyon_min_m {
                continue;
            }
            let rim = river::window_cells(w, h, i, radius).into_iter().map(|j| i32::from(height[j])).max().unwrap_or(i32::from(height[i]));
            let bed = (f64::from(height[i]) - f64::from(depth_new[i])).max(0.0);
            canyon_depth[i] = (f64::from(rim) - bed).max(0.0) as f32;
        }
        let found = river::canyons(&net, &order, &canyon_depth, &depth_new, set.canyon_min_m);
        r.canyons = found.len() as u32;
        r.canyon_km = found.iter().map(|c| f64::from(c.length_km)).sum();
        r.top = found.into_iter().take(set.canyons_kept).collect();
        // the solver's own bed under the deepest point of each canyon kept, and the rim over it (`Canyon::bed_solver_m`; the rim as above)
        for c in r.top.iter_mut() {
            let i = c.y_km as usize * w + c.x_km as usize;
            let rim = river::window_cells(w, h, i, radius).into_iter().map(|j| i32::from(height[j])).max().unwrap_or(i32::from(height[i]));
            c.bed_solver_m = z1[i] as f32;
            c.depth_solver_m = (f64::from(rim) - z1[i]).max(0.0) as f32;
        }
        let nc = f64::from(r.channel_cells.max(1));
        r.e_riv_mean_m_myr = e_sum / nc;
        r.e_col_mean_m_myr = e_col_sum / nc;
        r.depth_mean_m = d_sum / nc;
        for l in 0..6 {
            r.cells_by_lith[l] = lith_n[l];
            r.e_riv_by_lith_m_myr[l] = if lith_n[l] > 0 { lith_e[l] / f64::from(lith_n[l]) } else { 0.0 };
        }
        let land_cols = on_land.iter().filter(|&&b| b).count().max(1) as f64;
        r.extra_km3 = extra_m.iter().sum::<f64>() * 1.0e-3 * self.set.column_km2;
        r.extra_m_mean = extra_m.iter().sum::<f64>() / land_cols;
        r.extra_m_max = extra_m.iter().copied().fold(0.0, f64::max);
        r.unowned_km3 = unowned_m3 * 1.0e-9;
        r.strip_m_mean = strip.iter().sum::<f64>() / land_cols;
        if let Some((theta, ksn)) = river::slope_area(&net, &order, &z1, set.channel_km2, 0.45, 20) {
            r.theta = theta;
            r.ksn_median = ksn;
        }
        let main_km = river::main_stream_km(&net, &order);
        if let Some((c, hh, r2)) = river::hack_fit(&net, &order, &main_km, self.set.river_km2) {
            r.hack_c = c;
            r.hack_h = hh;
            r.hack_r2 = r2;
        }
        if set.n == 1.0 {
            let k = river::knickpoints(&net, &order, &ka, &z0, t_e, self.set.river_km2);
            r.rivers = k.rivers;
            r.knick_open = k.open;
            r.knick_step_m_max = k.step_max_m;
            r.knick_front_km_max = k.front_km_max;
            r.response_myr_median = k.response_myr_median;
        }
        #[cfg(test)]
        tests::record(self, t, &net, &order, &level, &z0, &z1, &ka, &rf_cell, &depth_new, &own, &strip, &extra_m, &on_land, Some(&strata), rebound, &uplift, &q_field);
        // the solver's bed of the epoch, kept per cell (`Realm::river_bed`): the network's cells hold `z1`, every other cell the ground of the start map
        let mut bed_kept: Vec<f32> = height.iter().map(|&g| f32::from(g)).collect();
        for &iu in &order {
            bed_kept[iu as usize] = z1[iu as usize] as f32;
        }
        self.river_bed = bed_kept;
        self.river_d = depth_new;
        r.secs = clock.elapsed().as_secs_f64();
        r.relief_solves = 1;
        r.relief_water_passes = 1;
        row.river = r;
        Ok(())
    }
}

/// The epoch's rivers as a JSON member (with its trailing comma).
pub(super) fn river_json(e: &EpochRow) -> String {
    let r = &e.river;
    if !r.on {
        return String::new();
    }
    let top: Vec<String> = r
        .top
        .iter()
        .map(|c| format!("{{\"depth_m\":{},\"carved_m\":{},\"length_km\":{},\"x\":{},\"y\":{},\"area_km2\":{},\"cells\":{},\"mouth\":[{},{}]}}", jn(f64::from(c.depth_m)), jn(f64::from(c.carved_m)), jn(f64::from(c.length_km)), c.x_km, c.y_km, c.area_km2, c.cells, c.mouth_x_km, c.mouth_y_km))
        .collect();
    format!(
        "\"river\":{{\"channel_cells\":{},\"cut_cells\":{},\"faster_cells\":{},\"e_riv_mean_m_myr\":{},\"e_riv_max_m_myr\":{},\"e_col_mean_m_myr\":{},\"extra_km3\":{},\"extra_m_mean\":{},\"depth_mean_m\":{},\"depth_max_m\":{},\"canyons\":{},\"canyon_km\":{},\"theta\":{},\"ksn\":{},\"hack_c\":{},\"hack_h\":{},\"rivers\":{},\"knick_open\":{},\"knick_step_m_max\":{},\"knick_front_km_max\":{},\"response_myr_median\":{},\"top\":[{}]}},",
        r.channel_cells,
        r.cut_cells,
        r.faster_cells,
        jn(r.e_riv_mean_m_myr),
        jn(r.e_riv_max_m_myr),
        jn(r.e_col_mean_m_myr),
        jn(r.extra_km3),
        jn(r.extra_m_mean),
        jn(r.depth_mean_m),
        jn(r.depth_max_m),
        r.canyons,
        jn(r.canyon_km),
        jn(r.theta),
        jn(r.ksn_median),
        jn(r.hack_c),
        jn(r.hack_h),
        r.rivers,
        r.knick_open,
        jn(r.knick_step_m_max),
        jn(r.knick_front_km_max),
        jn(r.response_myr_median),
        top.join(",")
    )
}

#[cfg(test)]
#[path = "../../../tests/world/chem/river_realm__tests.rs"]
mod tests;
