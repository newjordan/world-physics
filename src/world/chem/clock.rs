//! The present's clock: what the last Myr of the history made, at its own age.
//!
//! The realm steps 20 Myr epochs and the last epoch ends NOW. Everything an epoch makes used to be put at its start and aged by
//! the whole epoch before the snapshot, so a feature younger than an epoch (a lava tube, a cave level of the last Myr) could not
//! exist at the present: seed 22's 22 tubes were all filled or stripped inside their epoch and its present held none.
//! (HANDOFF-FIRST-PRINCIPLES.md, FINER CLOCK DESIGN, 11-27.)
//!
//! What this module is: the settings and the pure arithmetic of one PRESENT WINDOW, the last `window_years` of an epoch. The
//! epoch stays the step of every process; the window is a cut in two of the epoch's land step and its water-table path:
//!  * PLUME LAVA ON LAND is laid at the start of the window. The geology (`geology.rs` `plume`) puts epoch t's volcano where the
//!    plate is over the plume at the END of epoch t ("up the drift of every epoch since": the last epoch's volcano is where
//!    the plume rises now), and the shield lives `tube::Set::edifice_years` (Moore 1987, the island chain's `shield_years`):
//!    its lava is the last `edifice_years` of the epoch. The land step is cut at that step (`realm::relief_path_with_cut`), the
//!    beds of the event are pushed on the stack there and stripped by the window's own E.
//!  * TUBES made in the window are born uniform in it (a steady supply) and survive the later lava and the roof's erosion of
//!    the window alone (`tube::birth_window`).
//!  * THE WATER TABLE of the last epoch is its straight path (the grounds' two ends) cut at the window's start, and the
//!    passages are run in two pieces (`caves::advance` twice), so the stands of the last Myr are their own.
//!
//! The present is the last epoch by default; `every_epoch` makes it every epoch's last window (to measure what that would change:
//! it moves the lava of every plume epoch and so the deep-time ledgers a little). Off, the realm is what it was.
//!
//! Every number cites a read source or is marked `judgment:`.

use libm::round;

/// The settings of the present window.
#[derive(Clone, Copy, Debug)]
pub struct Set {
    /// Whether the window is run at all. Off: the realm of before the clock, bit for bit.
    // judgment: on.
    pub on: bool,
    /// Run the window at the end of every epoch, not only the last (the present). Deep-time results move when it is on: the plume
    /// lava of an epoch is then laid at its end and weathered for the window, not 20 Myr.
    // judgment: off, so epochs 0..22 and every ledger are what they were.
    pub every_epoch: bool,
    /// The length of the water table's window, years (the plume lava's is `tube::Set::edifice_years`).
    // judgment: 1 Myr: the shield's life (Moore 1987 via `island::Settings::shield_years`), and a few of the 0.3-Myr stands a
    // 30 m/Myr incision leaves at 10 m a stand (Granger et al. 2001 abstract: ~30 m/m.y. Pleistocene incision; Palmer 2018
    // abstract: Mammoth's levels 15 m apart, 1.3 Ma and now).
    pub window_years: f64,
}

impl Default for Set {
    fn default() -> Set {
        Set { on: true, every_epoch: false, window_years: 1.0e6 }
    }
}

impl Set {
    /// Whether epoch `t` of `epochs` runs a present window: the last, or every one under `every_epoch`.
    pub fn active(&self, t: usize, epochs: usize) -> bool {
        self.on && (self.every_epoch || t + 1 >= epochs)
    }

    /// The water table's window in an epoch of `epoch_years`, years: `window_years`, at most half the epoch; 0 where the window is off.
    pub fn table_years(&self, epoch_years: f64) -> f64 {
        if self.window_years > 0.0 { self.window_years.min(0.5 * epoch_years) } else { 0.0 }
    }
}

/// The step of a `steps`-step epoch of `epoch_years` at which a window of `window_years` before its end starts: `None` where the
/// window is no part of the epoch (it is nothing, the whole epoch or more, or the epoch has one step). The window is then
/// `steps - k` whole steps: `window_of_cut`.
pub fn cut_step(steps: usize, epoch_years: f64, window_years: f64) -> Option<usize> {
    if steps < 2 || !(window_years > 0.0) || !(window_years < epoch_years) {
        return None;
    }
    let k = round(steps as f64 * (1.0 - window_years / epoch_years)) as usize;
    (k >= 1 && k < steps).then_some(k)
}

/// The years from step `k` of a `steps`-step epoch of `epoch_years` to its end.
pub fn window_of_cut(steps: usize, epoch_years: f64, k: usize) -> f64 {
    (steps - k.min(steps)) as f64 * epoch_years / steps.max(1) as f64
}

/// `a + f (b - a)`, exactly `a` at `f = 0` and exactly `b` at `f = 1` (so a single piece over the whole epoch is the old arithmetic).
pub fn lerp(a: f64, b: f64, f: f64) -> f64 {
    if f >= 1.0 {
        b
    } else if f <= 0.0 {
        a
    } else {
        a + f * (b - a)
    }
}

#[cfg(test)]
#[path = "../../../tests/world/chem/clock__tests.rs"]
mod tests;
