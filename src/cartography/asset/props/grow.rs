//! Small constructive solids. Positions here are voxel centres in the local
//! east/south/up frame. Bases sit at z = 0, halfway between four columns.
use super::{Kind, Kind::*, Tile};
use std::collections::VecDeque;
use world_physics::hash;

const N: usize = 32;
type Point = [f32; 3];
const WOOD: u8 = 160;
const FIR: u8 = 164;
const ICE: u8 = 168;
const LEAF: u8 = 172;
const AMBER: u8 = 176;
const FAN: u8 = 180;
const OLIVE: u8 = 184;
const SUCCULENT: u8 = 188;
const FLOWER: u8 = 192;
const GRASS: u8 = 196;
const STONE: u8 = 200;
const LAVA: u8 = 204;
const CLAY: u8 = 208;
const STRAW: u8 = 212;

pub(super) fn color(m: u8) -> [u8; 3] {
    let rgb: [u8; 3] = match m & !3 {
        WOOD => [133, 79, 50],
        FIR => [41, 116, 88],
        ICE => [204, 231, 244],
        LEAF => [103, 160, 60],
        AMBER => [232, 109, 31],
        FAN => [65, 164, 82],
        OLIVE => [150, 163, 56],
        SUCCULENT => [58, 155, 110],
        FLOWER => [230, 59, 89],
        GRASS => [133, 180, 63],
        STONE => [155, 147, 139],
        LAVA => [87, 92, 109],
        CLAY => [196, 99, 53],
        STRAW => [233, 177, 91],
        _ => [0; 3],
    };
    rgb.map(|c| ((u16::from(c) * [69, 87, 100, 119][m as usize % 4] / 100).min(255)) as u8)
}

struct Brush {
    seed: u32,
    paint: Vec<u8>,
}

fn radial(angle: f32, r: f32, z: f32) -> Point {
    [libm::cosf(angle) * r, libm::sinf(angle) * r, z]
}

impl Brush {
    fn rand(&self, i: i32) -> f32 {
        (hash(i, 37, self.seed) >> 8) as f32 / 16777216.
    }

    fn blob(&mut self, [a, b, c]: Point, [rx, ry, rz]: Point, m: u8) {
        let range =
            |v: f32, r: f32| (v - r).ceil().max(0.) as usize..=(v + r).floor().min(31.) as usize;
        for z in range(c, rz) {
            for y in range(b + 15.5, ry) {
                for x in range(a + 15.5, rx) {
                    let dx = (x as f32 - 15.5 - a) / rx;
                    let dy = (y as f32 - 15.5 - b) / ry;
                    let dz = (z as f32 - c) / rz;
                    if dx * dx + dy * dy + dz * dz <= 1. {
                        self.paint[x + N * (y + N * z)] = m;
                    }
                }
            }
        }
    }

    fn limb(&mut self, a: Point, b: Point, r: f32, m: u8) {
        let length = (0..3).map(|i| (b[i] - a[i]).abs()).fold(0., f32::max);
        let n = (length * 3.).ceil().max(1.) as usize;
        for j in 0..=n {
            let p = std::array::from_fn(|i| a[i] + (b[i] - a[i]) * j as f32 / n as f32);
            self.blob(p, [r; 3], m);
        }
    }
    fn trunk(&mut self, h: f32, r: f32) {
        self.limb([0.; 3], [0., 0., h], r, WOOD + 1);
        for i in 0..5 {
            let p = radial(self.rand(1) * 6. + 1.257 * i as f32, 1.58 * r, 0.);
            self.limb([0., 0., 4.], p, r * 0.72, WOOD);
        }
    }
    fn evergreen(&mut self, snow: bool) {
        let height = 26. + self.rand(9) * 3.;
        self.trunk(height, 1.5);
        for i in 0..6 {
            let z = height - 20. + i as f32 * 4.;
            let r = 9.5 - i as f32 * 1.55;
            let angle = self.rand(i) * 6.;
            self.blob([0., 0., z], [r * 0.86, r * 0.86, 3.6], FIR + 1);
            for j in 0..9 {
                let a = angle + j as f32 * 0.698;
                let tip = radial(a, r * (0.94 + self.rand(i * 10 + j) * 0.26), z - 1.8);
                let base = [0., 0., z + 1.];
                self.limb(base, tip, 1.55, FIR + (j % 2) as u8);
                let cap = radial(a, r * 0.87, z - 0.6);
                self.limb(
                    [0., 0., z + 2.],
                    cap,
                    1.38,
                    if snow { ICE + 2 } else { FIR + 2 },
                );
            }
            if snow {
                self.blob([0., 0., z + 2.4], [r * 0.7, r * 0.7, 1.4], ICE + 3)
            }
        }
    }

    fn crown(&mut self, kind: Kind) {
        let (leaf, h, spread, depth) = match kind {
            Acacia => (OLIVE, 14., 9., 2.4),
            Shrub => (LEAF, 6., 6., 4.),
            Maple => (AMBER, 18., 5.5, 6.),
            _ => (LEAF, 16., 7.4, 5.),
        };
        self.trunk(h * 0.76, if kind == Oak { 1.85 } else { 1.4 });
        for i in 0..10 {
            let a = self.rand(2) * 6. + i as f32 * 2.4;
            let dist = if i < 6 {
                spread * (0.76 + self.rand(i + 7) * 0.33)
            } else {
                spread * 0.42
            };
            let z = h + self.rand(77 + i) * 3. + if i < 6 { 0. } else { depth * 0.92 };
            let head = radial(a, dist, z);
            let elbow = radial(a, dist * 0.65, z * 0.62);
            self.limb([0., 0., h * 0.44], elbow, 1.25, WOOD + 1);
            self.limb(elbow, head, 1.14, WOOD + 2);
            let r = 4.6 + self.rand(i) * 1.8;
            let mut top = head;
            top[2] += depth * 0.47;
            self.blob(head, [r, r, depth], leaf + (i % 2) as u8);
            self.blob(
                top,
                [r * 0.88, r * 0.88, depth * 0.8],
                leaf + 2 + (i % 2) as u8,
            );
        }
        if kind == Shrub {
            for i in 0..23 {
                let a = i as f32 * 2.4;
                let p = radial(a, 7. + self.rand(30 + i) * 3., 8. + self.rand(3 * i) * 5.);
                self.blob(p, [1.18; 3], FLOWER + 2);
            }
        }
    }
    fn palm(&mut self) {
        let bend = radial(self.rand(5) * 6., 3.3, 0.);
        let centre = |h: f32| {
            [
                bend[0] * libm::sinf(h * 0.14),
                bend[1] * libm::sinf(h * 0.14),
                h,
            ]
        };
        for i in 0..22 {
            self.limb(
                centre(i as f32),
                centre(i as f32 + 1.),
                1.46,
                WOOD + 1 + (i % 3 == 0) as u8,
            );
        }
        for i in 0..12 {
            let angle = i as f32 * 2.4 + self.rand(0) * 6.;
            let high = i >= 7;
            let len = if high { 8. } else { 12. };
            for j in 0..=16 {
                let t = j as f32 / 16.;
                let z = 22. + t * (if high { 22. } else { 13. })
                    - t * t * (if high { 19. } else { 18. });
                let r = 1. + libm::sinf(std::f32::consts::PI * t) * 1.1;
                let p = radial(angle + t * 0.25, t * len, z);
                self.blob(p, [r, r, 1.05], FAN + if high { 3 } else { (i % 3) as u8 });
            }
            if i % 3 == 0 {
                self.blob(radial(angle, 2., 20.5), [1.53; 3], AMBER + 1)
            }
        }
    }

    fn reeds(&mut self) {
        for i in 0..34 {
            let a = i as f32 * 2.4;
            let d = self.rand(i) * 8.;
            let h = 8. + self.rand(i + 900) * 13.;
            let p = radial(a, d + 1.7, h);
            self.limb(radial(a, d, 0.), p, 0.96, GRASS + (i % 3) as u8);
            if i % 4 == 0 {
                self.blob([p[0], p[1], h + 2.], [1.26, 1.26, 3.], WOOD + 1);
            } else {
                self.limb(p, radial(a, d + 5., h + 2.), 0.94, GRASS + 3);
            }
        }
    }

    fn cactus(&mut self) {
        self.limb([0.; 3], [0., 0., 25.], 3.1, SUCCULENT + 1);
        for i in 0..4 {
            let a = self.rand(7) * 6. + i as f32 * 1.57;
            let (d, h) = if i == 3 {
                (0., 25.)
            } else {
                (7. + self.rand(i) * 3., 12. + i as f32 * 4.)
            };
            let p = radial(a, d, h);
            if i < 3 {
                let base = radial(a, d, h - 7.);
                self.limb([0., 0., h - 9.], base, 2.38, SUCCULENT + 1);
                self.limb(base, p, 2.4, SUCCULENT + 2);
            }
            self.blob([p[0], p[1], h + 3.], [2.3, 2.3, 1.45], FLOWER + 2);
            self.blob([p[0], p[1], h + 4.], [1.; 3], STRAW + 3);
        }
    }
    fn rocks(&mut self, kind: Kind) {
        match kind {
            Granite => {
                for i in 0..7 {
                    let r = if i == 0 { 9. } else { 3. + self.rand(i) * 2. };
                    let p = radial(
                        self.rand(9) * 6. + i as f32 * 2.4,
                        if i == 0 { 0. } else { 9. },
                        r * 0.38,
                    );
                    self.blob(p, [r, r * 0.84, r * 1.22], STONE + 1 + (i % 2) as u8);
                    self.blob(
                        [p[0] + 0.6, p[1] - 0.7, p[2] + r * 0.38],
                        [r * 0.91, r * 0.74, r],
                        STONE + 2,
                    );
                }
            }
            Basalt => {
                for i in 0..10 {
                    let [a, b, _] = radial(
                        i as f32 * 2.4 + self.rand(0) * 6.,
                        3.5 * libm::sqrtf(i as f32),
                        0.,
                    );
                    let h = (25. - 1.65 * i as f32 + self.rand(i) * 5.) as usize;
                    for z in 0..h {
                        for dy in -3i32..=3 {
                            for dx in -3i32..=3 {
                                if 2 * dx.abs() + dy.abs() > 6 {
                                    continue;
                                }
                                let x = (a.round() as i32 + dx + 15) as usize;
                                let y = (b.round() as i32 + dy + 15) as usize;
                                let id = &mut self.paint[x + N * (y + N * z)];
                                if *id == 0 {
                                    *id = LAVA + if z == h - 1 { 3 } else { (i % 3) as u8 }
                                }
                            }
                        }
                    }
                }
            }
            _ => {
                for z in 0..29 {
                    let (r, m) = match z {
                        0..=8 => (11. - z as f32 * 0.68, CLAY + 1),
                        9..=13 => (6.3, STRAW + 1),
                        14..=21 => (4.8, CLAY + 2),
                        22..=26 => (9., CLAY + 1),
                        _ => (7.5, STRAW + 2),
                    };
                    let x = 2. * libm::sinf(z as f32 * 0.28 + self.rand(3) * 6.);
                    let r = r + self.rand(z);
                    self.blob(
                        [x, 0., z as f32],
                        [r, r * 0.77, 0.8],
                        m + (z % 5 == 2) as u8,
                    );
                }
            }
        }
    }
}

// Discard isolated leaves and diagonal-only contacts. A cluster can have
// several separate roots, but every voxel must have a face path to ground.
fn rooted(paint: &[u8]) -> Vec<u8> {
    let mut out = vec![0; paint.len()];
    let mut queue = VecDeque::new();
    for i in 0..N * N {
        if paint[i] != 0 {
            queue.push_back(i);
            out[i] = paint[i]
        }
    }
    while let Some(i) = queue.pop_front() {
        for d in [1, N, N * N] {
            let k = i / d % N;
            for (allowed, j) in [(k > 0, i.wrapping_sub(d)), (k < N - 1, i + d)] {
                if allowed && paint[j] != 0 && out[j] == 0 {
                    queue.push_back(j);
                    out[j] = paint[j];
                }
            }
        }
    }
    out
}

pub(super) fn make(kind: Kind, seed: u32) -> Tile {
    let mut b = Brush {
        seed: hash(kind as i32, 12, seed),
        paint: vec![0; N * N * N],
    };
    match kind {
        Fir | Frost => b.evergreen(kind == Frost),
        Oak | Maple | Acacia | Shrub => b.crown(kind),
        Palm => b.palm(),
        Reed => b.reeds(),
        Cactus => b.cactus(),
        _ => b.rocks(kind),
    }
    Tile {
        n: N,
        step: 1,
        origin: [0; 3],
        blocks: Vec::new(),
        paint: rooted(&b.paint),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn separate_roots_survive_but_diagonal_contacts_do_not() {
        let mut p = vec![0; N * N * N];
        for i in [0, N - 1, N * N, N * N + N - 1, 2 * N * N + 1, 2 * N * N + 2] {
            p[i] = WOOD;
        }
        let result = rooted(&p);
        assert_eq!(result[..2 * N * N], p[..2 * N * N]);
        assert!(result[2 * N * N..].iter().all(|&id| id == 0));
    }

    #[test]
    fn seeded_sculptures_have_support_and_vary() {
        for (kind, _, _, _) in super::super::KINDS {
            let t = make(kind, 22);
            assert_eq!(t.paint, make(kind, 22).paint);
            assert_ne!(t.paint, make(kind, 23).paint, "{kind:?}");
            for seed in [0, 1, 2, 22, u32::MAX] {
                let p = make(kind, seed).paint;
                assert!(p[N * N * 10..].iter().any(|&m| m != 0), "{kind:?} {seed}");
                assert_eq!(p, rooted(&p));
                assert!(p.iter().all(|&m| m == 0 || color(m) != [0; 3]));
            }
        }
    }
}
