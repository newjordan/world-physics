//! The star in the sky: where the sun stands over a place at a time, from the
//! world's own day, year and tilt, and the light that reaches the top of its air.
//!
//! The orbit is a circle (judgment: the settings carry no eccentricity). The
//! solar day is the world's `day` in hours (seed 22: nine), the year its `year`
//! in our days; the sun's declination follows from the tilt and the angle round
//! the orbit, sin(decl) = sin(tilt) sin(lambda), lambda the angle from the
//! equinox (the textbook spherical-astronomy relation, derived here, no number).

use libm::{asin, cos, sin};
use std::f64::consts::PI;

#[derive(Clone, Copy, Debug)]
pub struct Sun {
    /// The year and the day, seconds.
    pub year_s: f64,
    pub day_s: f64,
    /// The tilt of the spin to the orbit, radians.
    pub tilt: f64,
    /// Light at the top of the air facing the star, W/m2 (the solar constant
    /// times the world's flux).
    pub flux: f64,
}

impl Sun {
    /// From the settings' units: year in our days, day in hours, tilt in degrees,
    /// flux in thousandths of ours, and the solar constant `s0` of ours.
    pub fn of(year_days: f64, day_hours: f64, tilt_deg: f64, flux_thousandths: f64, s0: f64) -> Sun {
        Sun { year_s: year_days * 86_400.0, day_s: day_hours * 3600.0, tilt: tilt_deg.to_radians(), flux: s0 * flux_thousandths / 1000.0 }
    }

    /// The angle round the orbit from the equinox at `t` seconds into the year.
    pub fn lambda(&self, t: f64) -> f64 {
        2.0 * PI * (t / self.year_s).rem_euclid(1.0)
    }

    /// The sun's declination, radians.
    pub fn declination(&self, t: f64) -> f64 {
        asin(sin(self.tilt) * sin(self.lambda(t)))
    }

    /// Cosine of the sun's zenith angle at latitude `lat` (radians) and `lon`
    /// (radians east of the place the sun is overhead at t = 0 at noon), at `t`
    /// seconds; negative below the horizon.
    pub fn cos_zenith(&self, t: f64, lat: f64, lon: f64) -> f64 {
        let decl = self.declination(t);
        let h = 2.0 * PI * (t / self.day_s).rem_euclid(1.0) + lon;
        sin(lat) * sin(decl) + cos(lat) * cos(decl) * cos(h)
    }

    /// Light on a horizontal surface at the top of the air, W/m2 (0 at night).
    pub fn toa(&self, t: f64, lat: f64, lon: f64) -> f64 {
        self.flux * self.cos_zenith(t, lat, lon).max(0.0)
    }

    /// Mean over the day of the light on a horizontal surface at `t`'s season.
    pub fn daily_mean(&self, t: f64, lat: f64) -> f64 {
        let decl = self.declination(t);
        let x = -libm::tan(lat) * libm::tan(decl);
        let h0 = if x >= 1.0 {
            0.0
        } else if x <= -1.0 {
            PI
        } else {
            libm::acos(x)
        };
        self.flux / PI * (h0 * sin(lat) * sin(decl) + cos(lat) * cos(decl) * sin(h0))
    }

    /// Annual mean light on a horizontal surface at `lat`, W/m2, by 360 samples.
    pub fn annual_mean(&self, lat: f64) -> f64 {
        (0..360).map(|i| self.daily_mean(self.year_s * (i as f64 + 0.5) / 360.0, lat)).sum::<f64>() / 360.0
    }
}
