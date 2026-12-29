//! A continuous spherical paint layer. Warmth, latitude and relief guide
//! the palette. Noise affects colour only, never the coast or physical maps.
use super::{Planet, Rgb, Sample, V3};
use world_physics::hash;

fn mix(a: f64, b: f64, t: f64) -> f64 {
    a + (b - a) * t
}
fn smooth(t: f64) -> f64 {
    let x = t.clamp(0., 1.);
    x * x * (3. - 2. * x)
}

fn noise(d: V3, scale: f64, seed: u32) -> f64 {
    let q = d.map(|a| a * scale);
    let [x, y, z] = q.map(|a| a.floor() as i32);
    let [u, v, w] = q.map(|a| smooth(a - a.floor()));
    let f = |j, k| {
        let key = seed ^ (z + k) as u32;
        let r = |i| f64::from(hash(x + i, y + j, key)) / f64::from(u32::MAX);
        mix(r(0), r(1), u)
    };
    mix(mix(f(0, 0), f(1, 0), v), mix(f(0, 1), f(1, 1), v), w)
}

// Each row is a four-stop gradient. The voxel edition samples the same
// ramps at sixteen steps each so the entire skin fits in one VOX palette.
const RAMPS: [[Rgb; 4]; 7] = [
    [[9, 23, 55], [15, 60, 108], [21, 128, 163], [86, 215, 188]],
    [[17, 80, 67], [44, 119, 71], [105, 150, 79], [168, 175, 100]],
    [
        [110, 113, 58],
        [170, 155, 80],
        [207, 172, 95],
        [241, 208, 143],
    ],
    [
        [143, 74, 44],
        [183, 104, 54],
        [220, 151, 80],
        [248, 217, 153],
    ],
    [
        [81, 77, 68],
        [131, 113, 90],
        [169, 146, 119],
        [215, 200, 170],
    ],
    [
        [113, 164, 188],
        [168, 205, 219],
        [214, 231, 237],
        [252, 253, 247],
    ],
    [
        [45, 112, 121],
        [87, 155, 153],
        [133, 193, 183],
        [165, 224, 220],
    ],
];

#[derive(Clone, Copy)]
pub(super) struct Tint {
    row: usize,
    value: f64,
}
impl Tint {
    pub(super) fn rgb(self) -> Rgb {
        let a = RAMPS[self.row];
        let t = self.value.clamp(0., 1.) * 3.;
        let i = (t.floor() as usize).min(2);
        std::array::from_fn(|k| {
            mix(f64::from(a[i][k]), f64::from(a[i + 1][k]), t - i as f64).round() as u8
        })
    }
    pub(super) fn index(self) -> u8 {
        128 + self.row as u8 * 16 + (self.value.clamp(0., 1.) * 15.).round() as u8
    }
}
pub(super) fn swatch(index: u8) -> Rgb {
    if !(128..240).contains(&index) {
        return [0; 3];
    }
    Tint {
        row: ((index - 128) / 16) as usize,
        value: f64::from(index % 16) / 15.,
    }
    .rgb()
}

pub(super) fn tint(p: &Planet, d: V3, s: Sample, warmth_k: f64) -> Tint {
    let seed = p.globe.seed;
    let warm = warmth_k - 273.;
    let lat = d[2].abs();
    let broad = noise(d, 5., seed) - 0.5;
    let fine =
        noise(d, 32., seed) * 0.55 + noise(d, 78., seed) * 0.3 + noise(d, 155., seed) * 0.15 - 0.5;
    let temp = warm + 15. - lat * lat * 50. - s.ground.max(0.) * 0.006 + 7. * broad + 10. * fine;
    let (row, value) = if s.mask != 0 {
        let depth = (s.water - s.ground).max(0.);
        if temp + depth.min(8000.) * 0.00072 < -12. {
            (5, 0.35 + 0.6 * fine + 0.27 * broad)
        } else if s.mask == 128 {
            (6, 0.73 + 0.4 * fine)
        } else {
            (
                0,
                1. - 0.60 * (depth / 6400.).clamp(0., 1.).sqrt()
                    - 0.37 * (depth / 1500.).clamp(0., 1.).sqrt()
                    + 0.045 * fine,
            )
        }
    } else if temp < -3. {
        (5, 0.7 + 0.5 * fine + 0.13 * broad)
    } else if s.ground > 2600. + 800. * broad + 1400. * fine {
        (4, 0.30 + 0.52 * fine + s.ground / 15000.)
    } else {
        let dry = 0.72 * libm::exp(-((lat - 0.43) / 0.23).powi(2))
            + broad
            + 0.65 * fine
            + (warm - 17.) * 0.04;
        let band = if dry > 0.9 {
            3
        } else if dry > 0.43 {
            2
        } else {
            1
        };
        let shore = 0.24 * (1. - smooth(s.ground / 115.));
        (
            band,
            0.35 + 0.66 * fine + 0.44 * broad + shore + (s.ground / 6000.).clamp(0., 0.42),
        )
    };
    Tint { row, value }
}
