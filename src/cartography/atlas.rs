//! Paint a world's geology as an atlas sheet, to look at what a seed makes.
//!
//! `cargo run --release --locked -- map <seed> <out.png>`
//! `... -- film <seed> <dir>` writes a frame for each epoch (the land and
//! its rock as the history is played), and `... -- survey <n>` prints a
//! line of numbers for each of n seeds.
//!
//! Six maps (the plates and their seams, the land today, the rock at the
//! surface, the rain, the buried beds, the provinces with their lodes and
//! gems) and two cuts through the ground, west to east and north to south
//! through the Keep. It prints the world's numbers as it goes.

use world_physics::strata::{CRITICALS, Critical, PROVINCES, Province};
use world_physics::world::cosmos::{self, Class, Cosmos, FALL_STEPS, Fall, Kind};
use world_physics::world::geology::{Crust, EPOCHS, GEMS, Gem, Geology, H, N, NONE, ROCKS, Regime, Rock, Sky, W, Water, at, xy};
use world_physics::world::matter::{self, Ground};
use world_physics::world::will::{Heavens, Holder, Ledger, Stores};

type Rgb = [u8; 3];

const PAPER: Rgb = [14, 13, 12];
const FRAME: Rgb = [58, 55, 51];
const WORD: Rgb = [176, 168, 154];
const FAINT: Rgb = [112, 106, 97];
const SEA_DEEP: Rgb = [15, 27, 40];
const SEA_SHOAL: Rgb = [31, 58, 76];
const LAKE: Rgb = [44, 92, 112];
const RIVER: Rgb = [94, 146, 170];

struct Sheet {
    w: i32,
    h: i32,
    px: Vec<u8>,
}

impl Sheet {
    fn new(w: i32, h: i32) -> Sheet {
        let mut px = Vec::with_capacity((w * h * 3) as usize);
        for _ in 0..w * h {
            px.extend_from_slice(&PAPER);
        }
        Sheet { w, h, px }
    }

    fn set(&mut self, x: i32, y: i32, c: Rgb) {
        if x >= 0 && y >= 0 && x < self.w && y < self.h {
            let i = ((y * self.w + x) * 3) as usize;
            self.px[i..i + 3].copy_from_slice(&c);
        }
    }

    fn rect(&mut self, x: i32, y: i32, w: i32, h: i32, c: Rgb) {
        for yy in y..y + h {
            for xx in x..x + w {
                self.set(xx, yy, c);
            }
        }
    }

    fn frame(&mut self, x: i32, y: i32, w: i32, h: i32, c: Rgb) {
        for xx in x..x + w {
            self.set(xx, y, c);
            self.set(xx, y + h - 1, c);
        }
        for yy in y..y + h {
            self.set(x, yy, c);
            self.set(x + w - 1, yy, c);
        }
    }

    fn line(&mut self, (x0, y0): (i32, i32), (x1, y1): (i32, i32), c: Rgb) {
        let steps = (x1 - x0).abs().max((y1 - y0).abs()).max(1);
        for s in 0..=steps {
            self.set(x0 + (x1 - x0) * s / steps, y0 + (y1 - y0) * s / steps, c);
        }
    }

    fn disc(&mut self, cx: i32, cy: i32, r: i32, c: Rgb) {
        for dy in -r..=r {
            for dx in -r..=r {
                if dx * dx + dy * dy <= r * r {
                    self.set(cx + dx, cy + dy, c);
                }
            }
        }
    }

    fn ring(&mut self, cx: i32, cy: i32, r: i32, c: Rgb) {
        for a in 0..96 {
            let t = a as f32 * std::f32::consts::TAU / 96.0;
            self.set(cx + (t.cos() * r as f32).round() as i32, cy + (t.sin() * r as f32).round() as i32, c);
        }
    }

    fn text(&mut self, x: i32, y: i32, s: &str, k: i32, c: Rgb) -> i32 {
        let mut cx = x;
        for ch in s.chars() {
            for (ry, row) in glyph(ch.to_ascii_uppercase()).iter().enumerate() {
                for bx in 0..5 {
                    if row >> (4 - bx) & 1 == 1 {
                        self.rect(cx + bx * k, y + ry as i32 * k, k, k, c);
                    }
                }
            }
            cx += 6 * k;
        }
        cx
    }
}

fn glyph(ch: char) -> [u8; 7] {
    match ch {
        'A' => [0x0e, 0x11, 0x11, 0x1f, 0x11, 0x11, 0x11],
        'B' => [0x1e, 0x11, 0x11, 0x1e, 0x11, 0x11, 0x1e],
        'C' => [0x0e, 0x11, 0x10, 0x10, 0x10, 0x11, 0x0e],
        'D' => [0x1e, 0x11, 0x11, 0x11, 0x11, 0x11, 0x1e],
        'E' => [0x1f, 0x10, 0x10, 0x1e, 0x10, 0x10, 0x1f],
        'F' => [0x1f, 0x10, 0x10, 0x1e, 0x10, 0x10, 0x10],
        'G' => [0x0e, 0x11, 0x10, 0x17, 0x11, 0x11, 0x0f],
        'H' => [0x11, 0x11, 0x11, 0x1f, 0x11, 0x11, 0x11],
        'I' => [0x0e, 0x04, 0x04, 0x04, 0x04, 0x04, 0x0e],
        'J' => [0x07, 0x02, 0x02, 0x02, 0x02, 0x12, 0x0c],
        'K' => [0x11, 0x12, 0x14, 0x18, 0x14, 0x12, 0x11],
        'L' => [0x10, 0x10, 0x10, 0x10, 0x10, 0x10, 0x1f],
        'M' => [0x11, 0x1b, 0x15, 0x15, 0x11, 0x11, 0x11],
        'N' => [0x11, 0x19, 0x15, 0x13, 0x11, 0x11, 0x11],
        'O' => [0x0e, 0x11, 0x11, 0x11, 0x11, 0x11, 0x0e],
        'P' => [0x1e, 0x11, 0x11, 0x1e, 0x10, 0x10, 0x10],
        'Q' => [0x0e, 0x11, 0x11, 0x11, 0x15, 0x12, 0x0d],
        'R' => [0x1e, 0x11, 0x11, 0x1e, 0x14, 0x12, 0x11],
        'S' => [0x0f, 0x10, 0x10, 0x0e, 0x01, 0x01, 0x1e],
        'T' => [0x1f, 0x04, 0x04, 0x04, 0x04, 0x04, 0x04],
        'U' => [0x11, 0x11, 0x11, 0x11, 0x11, 0x11, 0x0e],
        'V' => [0x11, 0x11, 0x11, 0x11, 0x11, 0x0a, 0x04],
        'W' => [0x11, 0x11, 0x11, 0x15, 0x15, 0x1b, 0x11],
        'X' => [0x11, 0x11, 0x0a, 0x04, 0x0a, 0x11, 0x11],
        'Y' => [0x11, 0x11, 0x0a, 0x04, 0x04, 0x04, 0x04],
        'Z' => [0x1f, 0x01, 0x02, 0x04, 0x08, 0x10, 0x1f],
        '0' => [0x0e, 0x11, 0x13, 0x15, 0x19, 0x11, 0x0e],
        '1' => [0x04, 0x0c, 0x04, 0x04, 0x04, 0x04, 0x0e],
        '2' => [0x0e, 0x11, 0x01, 0x02, 0x04, 0x08, 0x1f],
        '3' => [0x1e, 0x01, 0x01, 0x0e, 0x01, 0x01, 0x1e],
        '4' => [0x02, 0x06, 0x0a, 0x12, 0x1f, 0x02, 0x02],
        '5' => [0x1f, 0x10, 0x1e, 0x01, 0x01, 0x11, 0x0e],
        '6' => [0x06, 0x08, 0x10, 0x1e, 0x11, 0x11, 0x0e],
        '7' => [0x1f, 0x01, 0x02, 0x04, 0x08, 0x08, 0x08],
        '8' => [0x0e, 0x11, 0x11, 0x0e, 0x11, 0x11, 0x0e],
        '9' => [0x0e, 0x11, 0x11, 0x0f, 0x01, 0x02, 0x0c],
        '-' => [0x00, 0x00, 0x00, 0x1f, 0x00, 0x00, 0x00],
        '.' => [0x00, 0x00, 0x00, 0x00, 0x00, 0x06, 0x06],
        ':' => [0x00, 0x06, 0x06, 0x00, 0x06, 0x06, 0x00],
        ',' => [0x00, 0x00, 0x00, 0x00, 0x06, 0x04, 0x08],
        '/' => [0x01, 0x01, 0x02, 0x04, 0x08, 0x10, 0x10],
        '+' => [0x00, 0x04, 0x04, 0x1f, 0x04, 0x04, 0x00],
        '\'' => [0x04, 0x04, 0x08, 0x00, 0x00, 0x00, 0x00],
        _ => [0; 7],
    }
}

fn mix(a: Rgb, b: Rgb, t: i32) -> Rgb {
    let t = t.clamp(0, 256);
    let f = |p: u8, q: u8| ((i32::from(p) * (256 - t) + i32::from(q) * t) >> 8) as u8;
    [f(a[0], b[0]), f(a[1], b[1]), f(a[2], b[2])]
}

fn lit(c: Rgb, k: i32) -> Rgb {
    let f = |p: u8| (i32::from(p) * k / 256).clamp(0, 255) as u8;
    [f(c[0]), f(c[1]), f(c[2])]
}

pub(super) fn rock_ink(r: Rock) -> Rgb {
    match r {
        Rock::Gneiss => [142, 111, 124],
        Rock::Schist => [111, 122, 90],
        Rock::Seafloor => [47, 59, 74],
        Rock::Granite => [192, 138, 138],
        Rock::Basalt => [78, 64, 100],
        Rock::Tuff => [185, 154, 168],
        Rock::Sandstone => [201, 178, 106],
        Rock::Shale => [125, 128, 135],
        Rock::Limestone => [95, 147, 184],
        Rock::Chalk => [169, 196, 207],
        Rock::Peat => [96, 76, 44],
        Rock::Coal => [38, 36, 36],
        Rock::Salt => [217, 184, 166],
        Rock::Ironstone => [156, 74, 52],
        Rock::Slate => [69, 86, 107],
        Rock::Marble => [183, 203, 224],
        Rock::Quartzite => [214, 201, 160],
        Rock::Breccia => [160, 106, 58],
    }
}

fn province_ink(p: Province) -> Rgb {
    match p {
        Province::Karst => [95, 147, 184],
        Province::Ironroot => [156, 74, 52],
        Province::CoalMeasures => [70, 68, 66],
        Province::Rift => [106, 74, 124],
        Province::SaltBasin => [217, 184, 166],
        Province::CrystalMassif => [127, 184, 176],
        Province::Granite => [192, 138, 138],
    }
}

fn gem_ink(g: Gem) -> Rgb {
    match g {
        Gem::Garnet => [190, 60, 76],
        Gem::Amber => [216, 146, 44],
        Gem::Emerald => [64, 168, 96],
        Gem::Sapphire => [70, 112, 208],
        Gem::Amethyst => [150, 96, 200],
    }
}

fn critical_mark(c: Critical) -> &'static str {
    match c {
        Critical::Mithril => "MI",
        Critical::Adamant => "AD",
        Critical::Starmetal => "ST",
        Critical::Deepglass => "DG",
        Critical::Sunstone => "SU",
    }
}

const S: i32 = 3;
const PW: i32 = W * S;
const PH: i32 = H * S;

fn shade(g: &Geology, x: i32, y: i32) -> i32 {
    let h = |x: i32, y: i32| g.level[at(x.clamp(0, W - 1), y.clamp(0, H - 1))];
    let slope = (h(x - 1, y) - h(x + 1, y)) + (h(x, y - 1) - h(x, y + 1));
    (256 + slope * 2 / 5).clamp(150, 340)
}

fn panel_at(sheet: &mut Sheet, ox: i32, oy: i32, s: i32, title: &str, paint: impl Fn(i32, i32) -> Rgb) {
    sheet.text(ox, oy - 22, title, 2, WORD);
    for y in 0..H {
        for x in 0..W {
            sheet.rect(ox + x * s, oy + y * s, s, s, paint(x, y));
        }
    }
    sheet.frame(ox - 1, oy - 1, W * s + 2, H * s + 2, FRAME);
}

fn panel(sheet: &mut Sheet, ox: i32, oy: i32, title: &str, paint: impl Fn(i32, i32) -> Rgb) {
    panel_at(sheet, ox, oy, S, title, paint);
}

/// The sea's edge, drawn over a map.
fn coast(sheet: &mut Sheet, g: &Geology, ox: i32, oy: i32, c: Rgb) {
    for y in 0..H {
        for x in 0..W {
            let wet = g.water[at(x, y)] == Water::Sea;
            if x + 1 < W && wet != (g.water[at(x + 1, y)] == Water::Sea) {
                sheet.rect(ox + (x + 1) * S - 1, oy + y * S, 1, S, c);
            }
            if y + 1 < H && wet != (g.water[at(x, y + 1)] == Water::Sea) {
                sheet.rect(ox + x * S, oy + (y + 1) * S - 1, S, 1, c);
            }
        }
    }
}

fn rivers(sheet: &mut Sheet, g: &Geology, ox: i32, oy: i32, s: i32) {
    for i in 0..N {
        let r = g.down[i];
        if r == NONE || g.water[i] != Water::Land || g.flow[i] < 900 {
            continue;
        }
        let (x, y) = xy(i);
        let (rx, ry) = xy(r as usize);
        let c = if g.flow[i] >= 12_000 { RIVER } else { mix(RIVER, [60, 96, 110], 128) };
        let a = (ox + x * s + s / 2, oy + y * s + s / 2);
        let b = (ox + rx * s + s / 2, oy + ry * s + s / 2);
        // A greater river is drawn wider (wider still on a bigger map).
        let wide = 1 + i32::from(g.flow[i] >= 40_000) + i32::from(s >= 4 && g.flow[i] >= 9000);
        for o in 0..wide {
            sheet.line((a.0 + o, a.1), (b.0 + o, b.1), c);
            sheet.line((a.0, a.1 + o), (b.0, b.1 + o), c);
        }
    }
}

/// The land as it would look from high above: green where it rains, sand
/// where it does not, bare rock on the heights and snow above the snow
/// line, all lit from the north-west.
fn land_paint(g: &Geology, x: i32, y: i32) -> Rgb {
    let i = at(x, y);
    match g.water[i] {
        Water::Sea => mix(SEA_SHOAL, SEA_DEEP, (g.sea - g.height(i)) * 256 / 1200),
        Water::Lake => LAKE,
        Water::Playa => [186, 170, 150],
        Water::Land => {
            let up = g.height(i) - g.sea;
            let rain = i32::from(g.rain[i]);
            const SAND: Rgb = [170, 146, 104];
            const OLIVE: Rgb = [112, 116, 76];
            const GREEN: Rgb = [66, 98, 62];
            const DEEP_GREEN: Rgb = [48, 82, 58];
            let grown = if rain < 12 {
                mix(SAND, OLIVE, rain * 256 / 12)
            } else if rain < 28 {
                mix(OLIVE, GREEN, (rain - 12) * 256 / 16)
            } else {
                mix(GREEN, DEEP_GREEN, ((rain - 28) * 256 / 50).min(256))
            };
            let bare = mix(grown, [132, 124, 114], ((up - 900) * 256 / 1300).clamp(0, 230));
            let snow = mix(bare, [212, 216, 220], ((up - (g.given.snow - 350)) * 256 / 450).clamp(0, 256));
            lit(snow, shade(g, x, y))
        }
    }
}

/// A cell value read between cells: the four nearest, weighed by nearness.
fn between(v: impl Fn(usize) -> f32, fx: f32, fy: f32) -> f32 {
    let (gx, gy) = ((fx - 0.5).clamp(0.0, (W - 1) as f32), (fy - 0.5).clamp(0.0, (H - 1) as f32));
    let (x0, y0) = (gx.floor() as i32, gy.floor() as i32);
    let (x1, y1) = ((x0 + 1).min(W - 1), (y0 + 1).min(H - 1));
    let (tx, ty) = (gx - x0 as f32, gy - y0 as f32);
    let top = v(at(x0, y0)) * (1.0 - tx) + v(at(x1, y0)) * tx;
    let bot = v(at(x0, y1)) * (1.0 - tx) + v(at(x1, y1)) * tx;
    top * (1.0 - ty) + bot * ty
}

/// The land at a point between cells, for a map drawn larger than the
/// grid: heights, water and rain are eased from cell to cell, so coasts
/// and slopes are smooth instead of stepped.
fn land_fine(g: &Geology, fx: f32, fy: f32) -> Rgb {
    let i = at((fx as i32).clamp(0, W - 1), (fy as i32).clamp(0, H - 1));
    let level = |x: f32, y: f32| between(|k| g.level[k] as f32, x, y);
    let ground = between(|k| g.height(k) as f32, fx, fy);
    let here = level(fx, fy);
    let deep = here - ground;
    let at_sea = (here - g.sea as f32).abs() < 1.5;
    // Water is where the world says it is (a pond in a marsh is not a
    // lake); its edge is eased between cells so shores are not stepped.
    let wet = between(|k| if g.water[k] == Water::Land { 0.0 } else { 1.0 }, fx, fy);
    if wet > 0.5 {
        return if at_sea {
            let shoal = mix([52, 92, 112], SEA_SHOAL, (deep * 256.0 / 40.0).min(256.0) as i32);
            mix(shoal, SEA_DEEP, (deep * 256.0 / 1200.0).min(256.0) as i32)
        } else if g.water[i] == Water::Playa {
            [186, 170, 150]
        } else {
            mix([58, 110, 130], [34, 74, 96], (deep * 256.0 / 160.0).min(256.0) as i32)
        };
    }
    let rain = between(|k| f32::from(g.rain[k]), fx, fy) as i32;
    let up = ground as i32 - g.sea;
    const SAND: Rgb = [170, 146, 104];
    const OLIVE: Rgb = [112, 116, 76];
    const GREEN: Rgb = [66, 98, 62];
    const DEEP_GREEN: Rgb = [48, 82, 58];
    let grown = if rain < 12 {
        mix(SAND, OLIVE, rain * 256 / 12)
    } else if rain < 28 {
        mix(OLIVE, GREEN, (rain - 12) * 256 / 16)
    } else {
        mix(GREEN, DEEP_GREEN, ((rain - 28) * 256 / 50).min(256))
    };
    let bare = mix(grown, [132, 124, 114], ((up - 900) * 256 / 1300).clamp(0, 230));
    let snow = mix(bare, [196, 202, 208], ((up - (g.given.snow - 350)) * 256 / 450).clamp(0, 236));
    let slope = (level(fx - 0.5, fy) - level(fx + 0.5, fy)) + (level(fx, fy - 0.5) - level(fx, fy + 0.5));
    lit(snow, (256.0 + slope * 0.8).clamp(150.0, 345.0) as i32)
}

/// Rivers as curves: each bends through the cell it passes, from the
/// middle of the way in to the middle of the way out.
fn rivers_fine(sheet: &mut Sheet, g: &Geology, ox: i32, oy: i32, s: i32) {
    let centre = |i: usize| {
        let (x, y) = xy(i);
        ((ox + x * s + s / 2) as f32, (oy + y * s + s / 2) as f32)
    };
    for i in 0..N {
        let r = g.down[i];
        if r == NONE || g.water[i] != Water::Land || g.flow[i] < 900 {
            continue;
        }
        let r = r as usize;
        let (p0, p1) = (centre(i), centre(r));
        let p2 = if g.down[r] != NONE && g.water[r] == Water::Land {
            centre(g.down[r] as usize)
        } else {
            p1
        };
        let (a, b) = (((p0.0 + p1.0) / 2.0, (p0.1 + p1.1) / 2.0), ((p1.0 + p2.0) / 2.0, (p1.1 + p2.1) / 2.0));
        let c = if g.flow[i] >= 12_000 { RIVER } else { mix(RIVER, [60, 96, 110], 128) };
        let wide = 1 + i32::from(g.flow[i] >= 40_000) + i32::from(s >= 4 && g.flow[i] >= 9000);
        let mut last = (p0.0 as i32, p0.1 as i32);
        for k in 0..=10 {
            // The first three steps run in from the cell's own middle.
            let p = if k < 3 {
                let t = k as f32 / 3.0;
                (p0.0 + (a.0 - p0.0) * t, p0.1 + (a.1 - p0.1) * t)
            } else {
                let t = (k - 3) as f32 / 7.0;
                let u = 1.0 - t;
                (
                    u * u * a.0 + 2.0 * u * t * p1.0 + t * t * b.0,
                    u * u * a.1 + 2.0 * u * t * p1.1 + t * t * b.1,
                )
            };
            let now = (p.0 as i32, p.1 as i32);
            for o in 0..wide {
                sheet.line((last.0 + o, last.1), (now.0 + o, now.1), c);
                sheet.line((last.0, last.1 + o), (now.0, now.1 + o), c);
            }
            last = now;
        }
    }
}

/// A few far stars, to give the dark some depth.
fn stars(s: &mut Sheet, (x, y, w, h): Rect, seed: u32) {
    for k in 0..w * h / 5200 {
        let hx = world_physics::hash(k, 1, seed ^ 0x57a2);
        let hy = world_physics::hash(k, 2, seed ^ 0x57a2);
        let b = 34 + (hx >> 16) % 60;
        s.set(x + (hx % w as u32) as i32, y + (hy % h as u32) as i32, [b as u8, b as u8, (b + 10) as u8]);
    }
}

fn rock_paint(g: &Geology, x: i32, y: i32) -> Rgb {
    let i = at(x, y);
    let c = rock_ink(g.top(i));
    if g.water[i] == Water::Sea {
        mix(c, SEA_DEEP, 150)
    } else {
        lit(c, (shade(g, x, y) + 256) / 2)
    }
}

const STAR_INK: [Rgb; 3] = [[224, 150, 84], [236, 206, 128], [232, 228, 214]];

fn star_ink(c: Class) -> Rgb {
    STAR_INK[match c {
        Class::Orange => 0,
        Class::Yellow => 1,
        Class::White => 2,
    }]
}

fn kind_ink(k: Kind) -> Rgb {
    match k {
        Kind::Rock => [158, 134, 108],
        Kind::Sea => [84, 132, 176],
        Kind::Shroud => [120, 168, 172],
        Kind::Giant => [204, 170, 122],
    }
}

/// How big a body is drawn, by its weight: a tenth of our world 3, ours 7,
/// a great giant 19.
fn body_px(mass: i64) -> i32 {
    (3.0 + 4.0 * (mass.max(20) as f32 / 100.0).log10()).round() as i32
}

/// A distance on a rule that runs from a fifth of our world's distance to
/// forty-five times it, each doubling the same width.
fn along(at: i64, width: i32) -> i32 {
    ((at.clamp(200, 45_000) as f32 / 200.0).ln() / (225.0f32).ln() * width as f32) as i32
}

/// The system as a chart: the star, the bodies by their distance, the snow
/// line, the belt and the band a world can be lived on.
fn sky_chart(sheet: &mut Sheet, c: &Cosmos, bodies: &[cosmos::Body], home: Option<usize>, ox: i32, oy: i32, w: i32, h: i32) {
    let mid = oy + h / 2;
    let (near, far) = (isqrt_f(c.star.light as f32 / 1.4), isqrt_f(c.star.light as f32 / 0.7));
    let band = (ox + along(near, w), ox + along(far, w));
    sheet.rect(band.0, oy + 18, band.1 - band.0, h - 36, [30, 44, 34]);
    sheet.text(band.0 + 3, oy + h - 14, "WARM ENOUGH, NOT TOO WARM", 1, [86, 120, 92]);
    for (au, word) in [(300, "0.3"), (1000, "1"), (3000, "3"), (10_000, "10"), (30_000, "30")] {
        let x = ox + along(au, w);
        sheet.rect(x, oy + h - 22, 1, 6, FAINT);
        sheet.text(x - 4, oy + h - 14, word, 1, FAINT);
    }
    let sx = ox + along(c.snow, w);
    for y in (oy + 10..oy + h - 24).step_by(6) {
        sheet.rect(sx, y, 1, 3, [120, 150, 176]);
    }
    sheet.text(sx + 5, oy + 6, "SNOW LINE", 1, [120, 150, 176]);
    if let Some((from, to, _)) = c.belt {
        for x in (ox + along(from, w)..ox + along(to, w)).step_by(3) {
            let k = (x * 7919) % 23 - 11;
            sheet.rect(x, mid + k, 1, 1, [150, 140, 126]);
            sheet.rect(x + 1, mid - k / 2, 1, 1, [110, 104, 96]);
        }
    }
    sheet.disc(ox - 4, mid, 16, star_ink(c.star.class));
    for (k, b) in bodies.iter().enumerate() {
        let x = ox + along(b.at, w);
        let r = body_px(b.weight());
        sheet.disc(x, mid, r, kind_ink(b.kind()));
        if home == Some(k) {
            sheet.frame(x - r - 4, mid - r - 4, 2 * r + 9, 2 * r + 9, [232, 226, 210]);
            sheet.text(x - 30, mid - r - 18, "THE REALM", 1, [232, 226, 210]);
        }
    }
    sheet.frame(ox - 26, oy, w + 40, h, FRAME);
}

fn isqrt_f(v: f32) -> i64 {
    (v.max(0.0).sqrt() * (1000.0f32).sqrt()) as i64
}

/// What is known of the sky and the will, as lines of words.
fn sky_words(c: &Cosmos, g: &Geology) -> Vec<(Rgb, String)> {
    let h = &c.home;
    let s = Stores::of(g);
    let will = |m: i64| format!("{}", m / 1000);
    let ledger = Ledger::at_the_making();
    vec![
        (WORD, "THE CLOUD".into()),
        (
            FAINT,
            format!(
                "{:.2} SUNS OF GAS, {:.1} IN 100 OF IT DUST, TURNING {}, SPARK {}",
                c.cloud.mass as f32 / 1000.0,
                c.cloud.metal as f32 / 100.0,
                c.cloud.spin,
                c.cloud.spark
            ),
        ),
        (WORD, "THE STAR".into()),
        (
            FAINT,
            format!(
                "{} , {:.2} SUNS, LIGHT {:.2}, {:.1} OF ITS {:.1} THOUSAND MILLION YEARS BURNT",
                c.star.class.name(),
                c.star.mass as f32 / 1000.0,
                c.star.light as f32 / 1000.0,
                c.star.age as f32 / 1000.0,
                c.star.life as f32 / 1000.0
            ),
        ),
        (WORD, "THE WORLD".into()),
        (
            FAINT,
            format!(
                "WEIGHT {:.2}, PULL {:.2}, YEAR {} DAYS, DAY {} HOURS, TILT {}, {}",
                h.mass as f32 / 1000.0,
                h.gravity as f32 / 1000.0,
                h.year,
                h.day,
                h.tilt,
                if h.moon > 0 {
                    format!("A MOON {:.1} OF OURS", h.moon as f32 / 1000.0)
                } else {
                    "NO MOON".into()
                }
            ),
        ),
        (
            FAINT,
            format!(
                "WARMTH {}, SEAS {} M DEEP IF SPREAD EVEN, HEAT IN THE DEEP {:.2}, {} SHIELDS, {} FALLS",
                h.warmth,
                h.seas,
                h.heat as f32 / 1000.0,
                h.shields,
                h.falls
            ),
        ),
        (WORD, "THE WILL".into()),
        (
            FAINT,
            format!(
                "WHOSE: THE MAKER'S, {} PARTS IN {}. NO OTHER HAND HOLDS ANY.",
                ledger.share(Holder::Maker),
                ledger.whole()
            ),
        ),
        (
            FAINT,
            format!(
                "IN THE REALM: {} WILL IN THE LAND'S HEIGHT, {} BURIED AS COAL AND PEAT",
                will(s.height),
                will(s.buried)
            ),
        ),
        (
            FAINT,
            format!(
                "THE STAR GIVES IT {} WILL A YEAR, THE DEEP {}. RAISING THE LAND TOOK {}, WEARING IT {}",
                will(s.sun_year),
                will(s.deep_year),
                will(s.lifted),
                will(s.worn)
            ),
        ),
    ]
}

fn value_noise(x: f32, y: f32, seed: u32) -> f32 {
    let (gx, gy) = (x.floor(), y.floor());
    let (fx, fy) = (x - gx, y - gy);
    let v = |a: f32, b: f32| (world_physics::hash(a as i32, b as i32, seed) & 1023) as f32 / 1023.0;
    let (sx, sy) = (fx * fx * (3.0 - 2.0 * fx), fy * fy * (3.0 - 2.0 * fy));
    let top = v(gx, gy) + (v(gx + 1.0, gy) - v(gx, gy)) * sx;
    let bot = v(gx, gy + 1.0) + (v(gx + 1.0, gy + 1.0) - v(gx, gy + 1.0)) * sx;
    top + (bot - top) * sy
}

/// The world's whole history as frames: the cloud's fall, the worlds
/// gathering, the world's own birth, and then the realm's ground epoch by
/// epoch.
fn film(seed: u32, dir: &str) -> Result<(), String> {
    const K: i32 = 2;
    const GAP: i32 = 24;
    const TOP: i32 = 104;
    std::fs::create_dir_all(dir).map_err(|e| format!("{dir}: {e}"))?;
    let (pw, ph) = (W * K, H * K);
    let (w, h) = (GAP + 2 * (pw + GAP), TOP + 4 + ph + GAP);
    let c = Cosmos::of(seed);
    let mut count = 0usize;
    let mut wrote = Ok(());
    let mut put = |sheet: Sheet| {
        if wrote.is_ok() {
            wrote = png(&format!("{dir}/f{count:03}.png"), w as u32, h as u32, &sheet.px);
        }
        count += 1;
    };
    // A frame's head: the chapter, what is happening, and how far through.
    let head = |sheet: &mut Sheet, chapter: &str, line: &str, done: (usize, usize)| {
        sheet.text(GAP, 12, &format!("SEED {seed}   {chapter}"), 2, WORD);
        sheet.text(GAP, 36, line, 2, FAINT);
        sheet.rect(GAP, 62, w - 2 * GAP, 2, FRAME);
        sheet.rect(GAP, 62, (w - 2 * GAP) * done.0 as i32 / done.1.max(1) as i32, 2, WORD);
    };
    let blank = |chapter: &str, line: &str, left: &str, right: &str, done: (usize, usize)| {
        let mut sheet = Sheet::new(w, h);
        head(&mut sheet, chapter, line, done);
        sheet.text(GAP, TOP - 22, left, 2, WORD);
        sheet.text(GAP + pw + GAP, TOP - 22, right, 2, WORD);
        sheet.frame(GAP - 1, TOP - 1, pw + 2, ph + 2, FRAME);
        sheet.frame(GAP + pw + GAP - 1, TOP - 1, pw + 2, ph + 2, FRAME);
        sheet
    };
    let (lx, rx, cy) = (GAP + pw / 2, GAP + pw + GAP + pw / 2, TOP + ph / 2);

    // 1. Gas into the sun.
    for (t, f) in c.fall.iter().enumerate() {
        let line = format!(
            "THE CLOUD IS {} ACROSS, OUR WORLD'S DISTANCE BEING 1.  ITS HEART: {}",
            f.reach,
            if f.core == 0 {
                "NONE YET".to_string()
            } else if f.lit {
                format!("{} MILLION DEGREES. LIT.", f.heat / 1_000_000)
            } else {
                format!("{} DEGREES", f.heat)
            }
        );
        let mut sheet = blank(
            "CHAPTER 1 OF 4: GAS INTO THE SUN",
            &line,
            "FROM ABOVE",
            "FROM THE SIDE",
            (t + 1, FALL_STEPS),
        );
        let r = 26.0 + 138.0 * (f.reach as f32 / 12.0).ln() / (10_000.0f32 / 12.0).ln();
        let squash = 1.0 - 0.94 * f.flat as f32 / 1000.0;
        let turn = t as f32 * (0.05 + c.cloud.spin as f32 * 0.012) * (1.0 + f.flat as f32 / 250.0);
        for (cx, flat) in [(lx, 1.0), (rx, squash)] {
            for dy in -(r as i32)..=r as i32 {
                for dx in -(r as i32)..=r as i32 {
                    let (fx, fy) = (dx as f32, dy as f32 / flat);
                    let d = (fx * fx + fy * fy).sqrt() / r;
                    if d >= 1.0 {
                        continue;
                    }
                    // Wisps, wound tighter as the cloud spins up.
                    let a = fy.atan2(fx) + turn * (1.2 - d) * if flat < 1.0 { 0.0 } else { 1.0 };
                    let wisp = value_noise(
                        a.cos() * 2.4 + d * 4.0 + 40.0,
                        a.sin() * 2.4 + d * 3.0 + t as f32 * 0.3 + 40.0,
                        seed ^ 0x51,
                    );
                    let thick = (1.0 - d).powf(0.7) * (0.35 + 0.65 * wisp);
                    if thick > 0.16 {
                        let warm = ((1.0 - d).powi(3) * (f.heat as f32).log10() / 7.0).min(1.0);
                        sheet.set(
                            cx + dx,
                            cy + dy,
                            mix(mix(PAPER, [70, 82, 108], (thick * 256.0) as i32), [236, 170, 96], (warm * 200.0) as i32),
                        );
                    }
                }
            }
            if f.core > 0 {
                let glow = if f.lit {
                    star_ink(c.star.class)
                } else {
                    mix([120, 40, 30], [240, 200, 140], ((f.heat as f32).log10() - 3.5).max(0.0) as i32 * 64)
                };
                sheet.disc(cx, cy, if f.lit { 7 } else { 4 }, glow);
                if f.lit {
                    for k in 0..8 {
                        let a = k as f32 * std::f32::consts::TAU / 8.0;
                        sheet.line(
                            (cx + (a.cos() * 10.0) as i32, cy + (a.sin() * 10.0) as i32),
                            (cx + (a.cos() * 17.0) as i32, cy + (a.sin() * 17.0) as i32),
                            glow,
                        );
                    }
                }
            }
        }
        put(sheet);
    }

    // 2. The worlds gather.
    let chart = |sheet: &mut Sheet, bodies: &[cosmos::Body], gas: i64, t: usize, home: Option<usize>| {
        let radius = |at: i64| 14 + along(at, 150);
        // The disc of gas, thinning.
        let reach = radius((c.disc_reach * 1000).min(40_000));
        for dy in -reach..=reach {
            for dx in -reach..=reach {
                let d2 = dx * dx + dy * dy;
                if d2 < reach * reach && d2 > 100 && (world_physics::hash(dx, dy, seed ^ 0x9a5) % 1000) as i64 * 3 < gas {
                    sheet.set(lx + dx, cy + dy, [46, 54, 72]);
                }
            }
        }
        sheet.ring(lx, cy, radius(c.snow), [70, 92, 112]);
        sheet.disc(lx, cy, 6, star_ink(c.star.class));
        // Weight against distance.
        let (gx, gw, gy, gh) = (rx - pw / 2 + 30, pw - 50, TOP + 16, ph - 44);
        let high = |mass: i64| gy + gh - ((mass.clamp(10, 3_000_000) as f32 / 10.0).log10() / 5.5 * gh as f32) as i32;
        let (near, far) = (isqrt_f(c.star.light as f32 / 1.4), isqrt_f(c.star.light as f32 / 0.7));
        sheet.rect(gx + along(near, gw), gy, along(far, gw) - along(near, gw), gh, [30, 44, 34]);
        for y in (gy..gy + gh).step_by(6) {
            sheet.rect(gx + along(c.snow, gw), y, 1, 3, [120, 150, 176]);
        }
        for x in (gx..gx + gw).step_by(6) {
            sheet.rect(x, high(8000), 3, 1, [150, 120, 84]);
        }
        sheet.text(gx + 4, high(8000) - 10, "A HEART THIS HEAVY SWALLOWS GAS", 1, [150, 120, 84]);
        sheet.text(gx + along(c.snow, gw) + 4, gy + 2, "SNOW LINE", 1, [120, 150, 176]);
        for (au, word) in [(300, "0.3"), (1000, "1"), (3000, "3"), (10_000, "10"), (30_000, "30")] {
            sheet.text(gx + along(au, gw) - 4, gy + gh + 6, word, 1, FAINT);
        }
        for (mass, word) in [(100, "0.1"), (1000, "1"), (10_000, "10"), (100_000, "100"), (1_000_000, "1000")] {
            sheet.text(gx - 28, high(mass) - 3, word, 1, FAINT);
        }
        for (k, b) in bodies.iter().enumerate() {
            let r = (body_px(b.weight()) / 2).max(1);
            // Each goes round at its own pace, the near ones quickest.
            let a = (world_physics::hash(k as i32, 3, seed ^ 0x0b17) % 628) as f32 / 100.0 + t as f32 * 0.5 * (b.at as f32 / 250.0).powf(-0.75);
            let d = radius(b.at) as f32;
            let at = (lx + (a.cos() * d) as i32, cy + (a.sin() * d) as i32);
            sheet.disc(at.0, at.1, r, kind_ink(b.kind()));
            let on = (gx + along(b.at, gw), high(b.weight()));
            sheet.disc(on.0, on.1, r.max(2), kind_ink(b.kind()));
            if home == Some(k) {
                sheet.frame(at.0 - r - 3, at.1 - r - 3, 2 * r + 7, 2 * r + 7, [232, 226, 210]);
                sheet.frame(on.0 - r - 3, on.1 - r - 3, 2 * r + 7, 2 * r + 7, [232, 226, 210]);
            }
        }
    };
    for (t, s) in c.scenes.iter().enumerate() {
        let line = if s.striking {
            format!("THE GAS IS GONE. PATHS CROSS: THEY STRIKE AND JOIN.  {} LEFT", s.bodies.len())
        } else {
            format!("{:.2} MILLION YEARS.  GAS LEFT: {} IN 100", (t + 1) as f32 * 0.25, s.gas / 10)
        };
        let mut sheet = blank(
            "CHAPTER 2 OF 4: THE WORLDS GATHER",
            &line,
            "THE DISC FROM ABOVE",
            "WEIGHT AGAINST DISTANCE",
            (t + 1, c.scenes.len()),
        );
        chart(&mut sheet, &s.bodies, s.gas, t, None);
        put(sheet);
    }
    for hold in 0..6 {
        let mut sheet = blank(
            "CHAPTER 2 OF 4: THE WORLDS GATHER",
            "WHAT IS LEFT, AND THE ONE THE REALM IS ON",
            "THE DISC FROM ABOVE",
            "WEIGHT AGAINST DISTANCE",
            (1, 1),
        );
        chart(&mut sheet, &c.bodies, 0, c.scenes.len() + hold, Some(c.home.index));
        put(sheet);
    }

    // 3. The world's own birth.
    let home = &c.home;
    let wet = (0.3 + home.seas as f32 / 9000.0).clamp(0.3, 0.92);
    let stages: [(String, u8); 7] = [
        (
            format!("{} MILLION YEARS: THE LAST GREAT STRIKE. THE WORLD IS MELTED THROUGH", home.struck_at),
            0,
        ),
        ("A SKIN OF ROCK SETS ON THE MELT AND BREAKS AND SETS AGAIN".to_string(), 1),
        ("THE FIRST CRUST HOLDS".to_string(), 2),
        (format!("{} MILLION YEARS: IT IS COOL ENOUGH TO RAIN, AND IT RAINS", home.rain_at), 3),
        ("THE SEAS FILL".to_string(), 4),
        (
            format!("{} MILLION YEARS: THE CRUST BREAKS INTO PLATES AND THEY BEGIN TO MOVE", home.plates_at),
            5,
        ),
        (
            format!("{} THOUSAND MILLION YEARS ON: THE REALM IS A SMALL PIECE OF THIS", home_age(&c)),
            5,
        ),
    ];
    let world = Geology::of(seed);
    let told = sky_words(&c, &world);
    for (k, (words, stage)) in stages.iter().enumerate() {
        let mut sheet = blank(
            "CHAPTER 3 OF 4: THE WORLD",
            words,
            "THE WORLD",
            "WHAT IT IS, AND WHOSE",
            (k + 1, stages.len()),
        );
        let r = 150.0f32;
        for dy in -(r as i32)..=r as i32 {
            for dx in -(r as i32)..=r as i32 {
                let d = ((dx * dx + dy * dy) as f32).sqrt() / r;
                if d >= 1.0 {
                    continue;
                }
                let (u, v) = (dx as f32 / 34.0 + 9.0, dy as f32 / 34.0 + 9.0);
                let n = 0.6 * value_noise(u, v, seed ^ 0x77)
                    + 0.3 * value_noise(u * 2.3, v * 2.3, seed ^ 0x78)
                    + 0.1 * value_noise(u * 6.0, v * 6.0, seed ^ 0x79);
                // (Three sizes of swirl, each on its own slant, so the melt
                // does not show the grid it is drawn on.)
                let swirl = 0.5 * value_noise(u * 1.7 - v * 0.9 + k as f32, u * 0.9 + v * 1.7, seed ^ 0x7a)
                    + 0.3 * value_noise(u * 3.1 + v * 2.2, v * 3.1 - u * 2.2 + k as f32 * 0.5, seed ^ 0x7d)
                    + 0.2 * value_noise(u * 7.0 + v * 3.0, v * 7.0 - u * 3.0, seed ^ 0x7e);
                let melt = mix([120, 26, 14], [255, 150, 50], (swirl * 300.0 - 22.0) as i32);
                let crust: Rgb = [58, 50, 48];
                let land = mix([112, 104, 84], [70, 96, 62], (value_noise(u * 4.0, v * 4.0, seed ^ 0x7b) * 256.0) as i32);
                let sea: Rgb = [28, 66, 104];
                let ink = match stage {
                    0 => melt,
                    1 => {
                        if n > 0.56 {
                            crust
                        } else {
                            melt
                        }
                    }
                    2 => {
                        if (n * 9.0).fract() < 0.09 {
                            melt
                        } else {
                            crust
                        }
                    }
                    3 => mix(crust, [150, 152, 162], (value_noise(u * 5.0, v * 2.0 + 3.0, seed ^ 0x7c) * 300.0) as i32),
                    4 => {
                        if n < wet * 0.75 {
                            sea
                        } else {
                            crust
                        }
                    }
                    _ => {
                        if n < wet * 0.84 {
                            sea
                        } else {
                            land
                        }
                    }
                };
                sheet.set(lx + dx, cy + dy, lit(ink, (80.0 + 200.0 * (1.0 - d * d).sqrt()) as i32));
            }
        }
        if home.moon > 0 {
            let a = 0.6 + k as f32 * 0.5;
            sheet.disc(
                lx + (a.cos() * 205.0) as i32,
                cy - (a.sin() * 150.0) as i32,
                4 + (home.moon / 500) as i32,
                [170, 166, 158],
            );
        }
        // The world's numbers and the will's, long lines broken at a comma
        // to fit the panel.
        let mut y = TOP + 14;
        for (ink, words) in told.iter().skip(4).take(6) {
            if *ink == WORD && y > TOP + 14 {
                y += 10;
            }
            for part in split_to_fit(words, (pw - 24) / 12) {
                sheet.text(GAP + pw + GAP + 12, y, &part, 2, *ink);
                y += 20;
            }
        }
        put(sheet);
    }

    // 4. The realm's ground.
    let mut frame = |t: usize, g: &Geology, line: String| {
        let mut sheet = Sheet::new(w, h);
        head(&mut sheet, "CHAPTER 4 OF 4: THE REALM'S GROUND", &line, ((t + 1).min(EPOCHS), EPOCHS));
        panel_at(&mut sheet, GAP, TOP, K, "THE LAND", |x, y| land_paint(g, x, y));
        rivers(&mut sheet, g, GAP, TOP, K);
        panel_at(&mut sheet, GAP + pw + GAP, TOP, K, "THE ROCK AT THE SURFACE", |x, y| rock_paint(g, x, y));
        put(sheet);
    };
    let g = Geology::watched(seed, |t, g| {
        let sky = match g.skies[t] {
            Sky::Humid => "WET SKIES",
            Sky::Arid => "DRY SKIES",
            Sky::Mild => "MILD SKIES",
        };
        let age = if t < world_physics::world::geology::TURN {
            "FIRST AGE"
        } else {
            "SECOND AGE"
        };
        frame(t, g, format!("EPOCH {:>2} OF {EPOCHS}.  {age}.  {sky}.  SEA {:+} M", t + 1, g.seas[t]));
    });
    for _ in 0..10 {
        frame(EPOCHS, &g, format!("TODAY.  SEA {:+} M.  THE KEEP STANDS IN THE MIDDLE OF IT.", g.sea));
    }
    wrote?;
    println!("wrote {count} frames to {dir}");
    Ok(())
}

fn home_age(c: &Cosmos) -> String {
    format!("{:.1}", c.star.age as f32 / 1000.0)
}

/// Break a line between words so no part is longer than `most` letters.
fn split_to_fit(words: &str, most: i32) -> Vec<String> {
    let mut out = vec![String::new()];
    for word in words.split(' ') {
        let last = out.last_mut().expect("never empty");
        if !last.is_empty() && (last.len() + word.len() + 1) as i32 > most {
            out.push(word.to_string());
        } else {
            if !last.is_empty() {
                last.push(' ');
            }
            last.push_str(word);
        }
    }
    out
}

fn mark(sheet: &mut Sheet, x: i32, y: i32, word: &str, c: Rgb) {
    for d in -4i32..=4 {
        let w = 4 - d.abs();
        sheet.rect(x - w, y + d, w * 2 + 1, 1, PAPER);
    }
    for d in -3i32..=3 {
        let w = 3 - d.abs();
        sheet.rect(x - w, y + d, w * 2 + 1, 1, c);
    }
    let tx = x + 7;
    sheet.rect(tx - 2, y - 5, word.len() as i32 * 6 + 3, 11, PAPER);
    sheet.text(tx, y - 3, word, 1, c);
}

fn section(sheet: &mut Sheet, g: &Geology, ox: i32, oy: i32, tall: i32, cells: &[(i32, i32)], title: &str) {
    const PX: i32 = 9;
    const M: i32 = 12;
    let top = cells.iter().map(|&(x, y)| g.level[at(x, y)]).max().unwrap_or(0) + 300;
    sheet.text(ox, oy - 22, title, 2, WORD);
    for (k, &(x, y)) in cells.iter().enumerate() {
        let i = at(x, y);
        let ground = g.height(i);
        for row in 0..tall {
            let e = top - row * M;
            let c = if e > g.level[i] {
                PAPER
            } else if e > ground {
                if g.water[i] == Water::Sea {
                    mix(SEA_SHOAL, SEA_DEEP, (g.level[i] - e) * 256 / 1500)
                } else {
                    LAKE
                }
            } else {
                let r = g.rock_under(x, y, ground - e);
                let c = rock_ink(r);
                // The beds' edges, faintly: a darker row where the rock changes.
                if g.rock_under(x, y, ground - e - M) != r { lit(c, 190) } else { c }
            };
            sheet.rect(ox + k as i32 * PX, oy + row, PX, 1, c);
        }
    }
    let sea_row = (top - g.sea) / M;
    for x in (0..cells.len() as i32 * PX).step_by(6) {
        sheet.rect(ox + x, oy + sea_row, 3, 1, FAINT);
    }
    for km in (-4..=6).filter(|k| k % 1 == 0) {
        let row = (top - g.sea - km * 1000) / M;
        if row > 8 && row < tall - 8 {
            sheet.text(ox + cells.len() as i32 * PX + 6, oy + row - 3, &format!("{}", km * 1000), 1, FAINT);
            sheet.rect(ox + cells.len() as i32 * PX, oy + row, 4, 1, FAINT);
        }
    }
    sheet.frame(ox - 1, oy - 1, cells.len() as i32 * PX + 2, tall + 2, FRAME);
}

// ── The recording: the whole history, 1920 x 1080, thirty frames a second ──

const FW: i32 = 1920;
const FH: i32 = 1080;
type Rect = (i32, i32, i32, i32);
const MAIN: Rect = (40, 150, 960, 704);
const STRIP: Rect = (40, 884, 960, 166);
const SIDE_A: Rect = (1040, 150, 840, 352);
const SIDE_B: Rect = (1040, 532, 840, 352);
const SIDE_C: Rect = (1040, 914, 840, 136);
const CHAPTERS: [&str; 4] = ["GAS INTO THE SUN", "THE WORLDS GATHER", "THE WORLD", "THE REALM'S GROUND"];
const KEEP_INK: Rgb = [232, 226, 210];

/// Frames go out as they are made, raw, for an encoder to take.
struct Reel {
    out: Box<dyn std::io::Write>,
    last: Vec<u8>,
    frames: usize,
    failed: Option<String>,
}

impl Reel {
    fn write(&mut self, px: &[u8]) {
        if self.failed.is_none() {
            if let Err(e) = self.out.write_all(px) {
                self.failed = Some(e.to_string());
            }
        }
        self.frames += 1;
    }

    fn show(&mut self, s: &Sheet) {
        self.write(&s.px);
        self.last.clone_from(&s.px);
    }

    fn hold(&mut self, s: &Sheet, n: usize) {
        for _ in 0..n {
            self.show(s);
        }
    }

    /// Dissolve from what was last shown to this, over `n` frames.
    fn fade(&mut self, s: &Sheet, n: usize) {
        if self.last.len() != s.px.len() {
            return self.show(s);
        }
        let from = std::mem::take(&mut self.last);
        let mut buf = vec![0u8; from.len()];
        for k in 1..=n {
            let t = (k * 256 / n) as u32;
            for ((b, a), z) in buf.iter_mut().zip(&from).zip(&s.px) {
                *b = ((u32::from(*a) * (256 - t) + u32::from(*z) * t) >> 8) as u8;
            }
            self.write(&buf);
        }
        self.last.clone_from(&s.px);
    }
}

impl Sheet {
    fn get(&self, x: i32, y: i32) -> Rgb {
        if x >= 0 && y >= 0 && x < self.w && y < self.h {
            let i = ((y * self.w + x) * 3) as usize;
            [self.px[i], self.px[i + 1], self.px[i + 2]]
        } else {
            PAPER
        }
    }

    fn tint(&mut self, x: i32, y: i32, c: Rgb, t: i32) {
        let under = self.get(x, y);
        self.set(x, y, mix(under, c, t));
    }

    /// Light spilling round a point, strongest at the middle.
    fn glow(&mut self, cx: i32, cy: i32, r: i32, c: Rgb) {
        for dy in -r..=r {
            for dx in -r..=r {
                let d = ((dx * dx + dy * dy) as f32).sqrt() / r as f32;
                if d < 1.0 {
                    self.tint(cx + dx, cy + dy, c, ((1.0 - d) * (1.0 - d) * 256.0) as i32);
                }
            }
        }
    }

    /// A ball lit from one side (`lx`, `ly`: the way to the light).
    fn ball(&mut self, cx: i32, cy: i32, r: i32, c: Rgb, lx: f32, ly: f32) {
        if r <= 1 {
            return self.disc(cx, cy, r.max(1), c);
        }
        for dy in -r..=r {
            for dx in -r..=r {
                let d2 = (dx * dx + dy * dy) as f32 / (r * r) as f32;
                if d2 <= 1.0 {
                    let lam = (dx as f32 / r as f32 * lx + dy as f32 / r as f32 * ly + (1.0 - d2).sqrt() * 0.55).max(0.0);
                    self.set(cx + dx, cy + dy, lit(c, (84.0 + 230.0 * lam) as i32));
                }
            }
        }
    }
}

/// A frame with its head on: the title, the four chapters with how far
/// through, and a line of what is happening.
fn stage(seed: u32, chapter: usize, line: &str, part: (usize, usize)) -> Sheet {
    let mut s = Sheet::new(FW, FH);
    s.text(40, 24, "FROM GAS TO THE KEEP", 3, WORD);
    let tag = format!("SEED {seed}");
    s.text(FW - 40 - tag.len() as i32 * 12, 30, &tag, 2, FAINT);
    let seg = (FW - 80 - 3 * 16) / 4;
    for (k, name) in CHAPTERS.iter().enumerate() {
        let x = 40 + k as i32 * (seg + 16);
        s.rect(x, 62, seg, 3, FRAME);
        let done = match k.cmp(&chapter) {
            std::cmp::Ordering::Less => seg,
            std::cmp::Ordering::Equal => (seg * part.0 as i32 / part.1.max(1) as i32).min(seg),
            std::cmp::Ordering::Greater => 0,
        };
        s.rect(x, 62, done, 3, WORD);
        s.text(x, 74, &format!("{} {name}", k + 1), 2, if k == chapter { WORD } else { FAINT });
    }
    s.text(40, 102, line, 2, FAINT);
    s
}

fn boxed(s: &mut Sheet, (x, y, w, h): Rect, caption: &str) {
    s.text(x, y - 22, caption, 2, WORD);
    s.frame(x - 1, y - 1, w + 2, h + 2, FRAME);
}

fn narrate(s: &mut Sheet, (x, y, w, _): Rect, lines: &[(Rgb, String)]) {
    let mut yy = y + 14;
    for (ink, words) in lines {
        for part in split_to_fit(words, (w - 28) / 12) {
            s.text(x + 14, yy, &part, 2, *ink);
            yy += 20;
        }
        yy += 6;
    }
}

fn meter(s: &mut Sheet, x: i32, y: i32, w: i32, label: &str, fill: i32, ink: Rgb) {
    s.text(x, y, label, 2, FAINT);
    s.rect(x, y + 20, w, 10, [30, 29, 27]);
    s.rect(x, y + 20, w * fill.clamp(0, 1000) / 1000, 10, ink);
}

/// The cloud: wisps of gas, wound round as it turns, warm at the heart.
#[allow(clippy::too_many_arguments)]
fn cloud(s: &mut Sheet, cx: i32, cy: i32, r: f32, squash: f32, turn: f32, heat: f32, drift: f32, seed: u32, (bx, by, bw, bh): Rect) {
    let tall = (r * squash).ceil() as i32;
    for dy in -tall..=tall {
        for dx in -(r as i32)..=r as i32 {
            let (px, py) = (cx + dx, cy + dy);
            if px < bx || py < by || px >= bx + bw || py >= by + bh {
                continue;
            }
            let (fx, fy) = (dx as f32, dy as f32 / squash);
            let d = (fx * fx + fy * fy).sqrt() / r;
            if d >= 1.0 {
                continue;
            }
            let a = fy.atan2(fx) + if squash > 0.999 { turn * (1.25 - d) } else { 0.0 };
            let wisp = 0.7 * value_noise(a.cos() * 2.4 + d * 4.0 + 40.0, a.sin() * 2.4 + d * 3.0 + drift + 40.0, seed ^ 0x51)
                + 0.3 * value_noise(a.cos() * 5.5 + d * 9.0 + 3.0, a.sin() * 5.5 + drift * 2.0 + 7.0, seed ^ 0x52);
            let thick = (1.0 - d).powf(0.7) * (0.3 + 0.7 * wisp);
            if thick > 0.1 {
                let warm = ((1.0 - d).powi(3) * heat.max(10.0).log10() / 7.0).min(1.0);
                s.set(
                    px,
                    py,
                    mix(mix(PAPER, [80, 92, 122], (thick * 256.0) as i32), [242, 178, 102], (warm * 215.0) as i32),
                );
            }
        }
    }
}

/// A body as the disc's views draw it.
#[derive(Clone, Copy)]
struct Seen {
    id: usize,
    at: f32,
    mass: f32,
    kind: Kind,
    phase: f32,
}

fn seen_px(mass: f32) -> i32 {
    (3.0 + 4.0 * (mass.max(20.0) / 100.0).log10()).round() as i32
}

/// The disc from above: gas thinning, parted where a giant goes round, the
/// snow line, and every body on its way round the star.
fn disc_view(s: &mut Sheet, c: &Cosmos, seen: &[Seen], gas: f32, spin: f32, home: Option<usize>, (bx, by, bw, bh): Rect, seed: u32) {
    let (cx, cy) = (bx + bw / 2, by + bh / 2);
    let radius = |at: f32| 26.0 + along(at as i64, 300) as f32;
    let reach = radius((c.disc_reach * 1000).min(40_000) as f32);
    let snow = radius(c.snow as f32);
    let parted: Vec<f32> = seen.iter().filter(|b| b.kind == Kind::Giant).map(|b| radius(b.at)).collect();
    if gas > 0.004 {
        let r = reach as i32;
        for dy in -r..=r {
            for dx in -r..=r {
                let d = ((dx * dx + dy * dy) as f32).sqrt();
                if d >= reach || d < 12.0 {
                    continue;
                }
                let a = (dy as f32).atan2(dx as f32) + spin * (1.6 - d / reach);
                let wisp = 0.65 * value_noise(a.cos() * 3.0 + d / 46.0 + 20.0, a.sin() * 3.0 + d / 60.0 + 20.0, seed ^ 0x61)
                    + 0.35 * value_noise(a.cos() * 7.0 + d / 19.0, a.sin() * 7.0 + 9.0, seed ^ 0x62);
                let gap = if parted.iter().any(|g| (d - g).abs() < 9.0) { 0.22 } else { 1.0 };
                let thick = gas.sqrt() * (0.3 + 0.7 * wisp) * (1.0 - 0.45 * d / reach) * gap;
                let cool = if d < snow { [112, 98, 88] } else { [74, 88, 116] };
                s.tint(cx + dx, cy + dy, cool, (thick * 215.0) as i32);
            }
        }
    }
    for b in seen {
        let r = radius(b.at);
        for k in 0..180 {
            if k % 2 == 0 {
                let a = k as f32 * std::f32::consts::TAU / 180.0;
                s.tint(cx + (a.cos() * r) as i32, cy + (a.sin() * r) as i32, [70, 70, 78], 110);
            }
        }
    }
    for k in 0..240 {
        if k % 3 != 2 {
            let a = k as f32 * std::f32::consts::TAU / 240.0;
            s.set(cx + (a.cos() * snow) as i32, cy + (a.sin() * snow) as i32, [84, 112, 138]);
        }
    }
    s.text(
        cx + (snow * 0.72) as i32 + 6,
        cy - (snow * 0.72) as i32 - 12,
        "SNOW LINE",
        1,
        [120, 150, 176],
    );
    s.glow(cx, cy, 40, star_ink(c.star.class));
    s.disc(cx, cy, 8, star_ink(c.star.class));
    for b in seen {
        let (r, d) = (seen_px(b.mass), radius(b.at));
        let at = (cx + (b.phase.cos() * d) as i32, cy + (b.phase.sin() * d) as i32);
        s.ball(at.0, at.1, r, kind_ink(b.kind), -b.phase.cos(), -b.phase.sin());
        if home == Some(b.id) {
            s.frame(at.0 - r - 5, at.1 - r - 5, 2 * r + 11, 2 * r + 11, KEEP_INK);
            s.text(at.0 + r + 10, at.1 - 3, "THE REALM'S WORLD", 1, KEEP_INK);
        }
    }
}

/// Every body by its weight and its distance, with the line a heart must
/// cross to swallow gas, the snow line and the warm band.
fn weight_chart(s: &mut Sheet, c: &Cosmos, seen: &[Seen], home: Option<usize>, (bx, by, bw, bh): Rect) {
    let (gx, gw, gy, gh) = (bx + 70, bw - 110, by + 24, bh - 64);
    let high = |mass: f32| gy + gh - ((mass.clamp(10.0, 3_000_000.0) / 10.0).log10() / 5.5 * gh as f32) as i32;
    let (near, far) = (isqrt_f(c.star.light as f32 / 1.4), isqrt_f(c.star.light as f32 / 0.7));
    s.rect(gx + along(near, gw), gy, along(far, gw) - along(near, gw), gh, [28, 42, 32]);
    s.text(gx + along(near, gw) + 4, gy + gh - 12, "WARM ENOUGH", 1, [86, 120, 92]);
    for y in (gy..gy + gh).step_by(6) {
        s.rect(gx + along(c.snow, gw), y, 1, 3, [120, 150, 176]);
    }
    s.text(gx + along(c.snow, gw) + 5, gy + 2, "SNOW LINE", 1, [120, 150, 176]);
    for x in (gx..gx + gw).step_by(6) {
        s.rect(x, high(8000.0), 3, 1, [150, 120, 84]);
    }
    s.text(gx + 6, high(8000.0) - 11, "A HEART THIS HEAVY SWALLOWS GAS", 1, [150, 120, 84]);
    for (au, word) in [(300, "0.3"), (1000, "1"), (3000, "3"), (10_000, "10"), (30_000, "30")] {
        s.text(gx + along(au, gw) - 6, gy + gh + 8, word, 2, FAINT);
    }
    s.text(gx + gw - 300, gy + gh + 26, "DISTANCE, OURS BEING 1", 1, FAINT);
    for (mass, word) in [(100.0, "0.1"), (1000.0, "1"), (10_000.0, "10"), (100_000.0, "100"), (1_000_000.0, "1000")] {
        s.text(bx + 8, high(mass) - 6, word, 2, FAINT);
        s.rect(gx - 6, high(mass), 6, 1, FAINT);
    }
    for b in seen {
        let r = (seen_px(b.mass) * 2 / 3).max(2);
        let on = (gx + along(b.at as i64, gw), high(b.mass));
        s.disc(on.0, on.1, r, kind_ink(b.kind));
        if home == Some(b.id) {
            s.frame(on.0 - r - 4, on.1 - r - 4, 2 * r + 9, 2 * r + 9, KEEP_INK);
        }
    }
}

/// The world as a ball, lit from the upper left, at one stage of its birth.
#[allow(clippy::too_many_arguments)]
fn world_ball(s: &mut Sheet, cx: i32, cy: i32, r: f32, stage: u8, wet: f32, k: usize, moon: i64, seed: u32) {
    let (lx, ly, lz) = (-0.52f32, -0.5f32, 0.69f32);
    if stage >= 3 {
        s.glow(cx, cy, (r * 1.09) as i32, [70, 110, 160]);
    }
    for dy in -(r as i32)..=r as i32 {
        for dx in -(r as i32)..=r as i32 {
            let d2 = (dx * dx + dy * dy) as f32 / (r * r);
            if d2 >= 1.0 {
                continue;
            }
            let (u, v) = (dx as f32 / (r * 0.24) + 9.0, dy as f32 / (r * 0.24) + 9.0);
            let n = 0.6 * value_noise(u * 0.8 - v * 0.3, v * 0.8 + u * 0.3, seed ^ 0x77)
                + 0.3 * value_noise(u * 2.1 + v * 0.8, v * 2.1 - u * 0.8, seed ^ 0x78)
                + 0.1 * value_noise(u * 6.0, v * 6.0, seed ^ 0x79);
            let swirl = 0.5 * value_noise(u * 1.7 - v * 0.9 + k as f32, u * 0.9 + v * 1.7, seed ^ 0x7a)
                + 0.3 * value_noise(u * 3.1 + v * 2.2, v * 3.1 - u * 2.2 + k as f32 * 0.5, seed ^ 0x7d)
                + 0.2 * value_noise(u * 7.0 + v * 3.0, v * 7.0 - u * 3.0, seed ^ 0x7e);
            let melt = mix([124, 28, 14], [255, 156, 54], (swirl * 300.0 - 22.0) as i32);
            let crust: Rgb = [60, 52, 50];
            let land = mix([118, 108, 86], [72, 100, 64], (value_noise(u * 3.4, v * 3.4, seed ^ 0x7b) * 256.0) as i32);
            let sea = mix([24, 58, 96], [36, 84, 124], ((n / (wet * 0.84)).min(1.0) * 256.0) as i32);
            let (mut ink, glows) = match stage {
                0 => (melt, true),
                1 => {
                    if n > 0.56 {
                        (crust, false)
                    } else {
                        (melt, true)
                    }
                }
                2 => {
                    if (n * 9.0).fract() < 0.08 {
                        (melt, true)
                    } else {
                        (crust, false)
                    }
                }
                3 => (crust, false),
                4 => (if n < wet * 0.72 { sea } else { crust }, false),
                _ => (if n < wet * 0.84 { sea } else { land }, false),
            };
            // Cloud, once there is rain: thick at first, broken later.
            if stage >= 3 {
                let cover = 0.6 * value_noise(u * 1.3 + 31.0, v * 2.6 + k as f32 * 0.7, seed ^ 0x7c)
                    + 0.4 * value_noise(u * 4.0, v * 5.0 + 11.0, seed ^ 0x7f);
                let bar = if stage == 3 { 0.34 } else { 0.6 };
                if cover > bar {
                    ink = mix(ink, [196, 200, 208], (((cover - bar) * 5.0).min(0.85) * 256.0) as i32);
                }
            }
            let face = (1.0 - d2).sqrt();
            let lam = (dx as f32 / r * lx + dy as f32 / r * ly + face * lz).max(0.0);
            // Melt gives its own light; rock and sea only the star's.
            let bright = if glows { 150.0 + 130.0 * face } else { 34.0 + 250.0 * lam };
            s.set(cx + dx, cy + dy, lit(ink, bright as i32));
        }
    }
    if moon > 0 {
        let a = 0.5 + k as f32 * 0.55;
        s.ball(
            cx + (a.cos() * r * 1.34) as i32,
            cy - (a.sin() * r * 0.96) as i32,
            7 + (moon / 400) as i32,
            [176, 172, 164],
            lx,
            ly,
        );
    }
}

fn buried_paint(g: &Geology, x: i32, y: i32) -> Rgb {
    let i = at(x, y);
    let t = |r: &[Rock]| g.thick_of(i, r, i32::MAX);
    let coal = t(&[Rock::Coal, Rock::Peat]);
    let salt = t(&[Rock::Salt]);
    let lime = t(&[Rock::Limestone, Rock::Chalk, Rock::Marble]);
    let iron = t(&[Rock::Ironstone]);
    let mut c: Rgb = [34, 32, 30];
    if lime > 0 {
        c = mix(c, rock_ink(Rock::Limestone), (48 + lime * 208 / 600).min(256));
    }
    if iron > 0 {
        c = mix(c, rock_ink(Rock::Ironstone), (60 + iron * 196 / 90).min(256));
    }
    if salt > 0 {
        c = mix(c, rock_ink(Rock::Salt), (40 + salt * 216 / 160).min(256));
    }
    if coal > 0 {
        c = mix(c, [226, 222, 210], (30 + coal * 226 / 90).min(256));
    }
    c
}

/// A cut through the ground along a row of cells, on a fixed scale so it
/// can be watched filling and wearing from epoch to epoch.
fn cut_strip(s: &mut Sheet, g: &Geology, (ox, oy, _, tall): Rect, px: i32, top: i32, m: i32, cells: &[(i32, i32)]) {
    for (k, &(x, y)) in cells.iter().enumerate() {
        let i = at(x, y);
        let ground = g.height(i);
        for row in 0..tall {
            let e = top - row * m;
            let c = if e > g.level[i] {
                PAPER
            } else if e > ground {
                if g.water[i] == Water::Sea {
                    mix(SEA_SHOAL, SEA_DEEP, (g.level[i] - e) * 256 / 1500)
                } else {
                    LAKE
                }
            } else {
                let r = g.rock_under(x, y, ground - e);
                if g.rock_under(x, y, ground - e - m) != r {
                    lit(rock_ink(r), 196)
                } else {
                    rock_ink(r)
                }
            };
            s.rect(ox + k as i32 * px, oy + row, px, 1, c);
        }
    }
    let sea = oy + (top - g.sea) / m;
    for x in (0..cells.len() as i32 * px).step_by(6) {
        s.rect(ox + x, sea, 3, 1, FAINT);
    }
}

/// The whole history, recorded: every frame written raw to `out` (a file,
/// or `-` for the encoder waiting on the other end of a pipe).
fn reel(seed: u32, out: &str) -> Result<(), String> {
    use std::io::Write;
    let sink: Box<dyn Write> = if out == "-" {
        Box::new(std::io::BufWriter::with_capacity(1 << 24, std::io::stdout().lock()))
    } else {
        Box::new(std::io::BufWriter::with_capacity(
            1 << 24,
            std::fs::File::create(out).map_err(|e| format!("{out}: {e}"))?,
        ))
    };
    let mut reel = Reel {
        out: sink,
        last: Vec::new(),
        frames: 0,
        failed: None,
    };
    let c = Cosmos::of(seed);
    let world = Geology::of(seed);
    let told = sky_words(&c, &world);
    let (mx, my) = (MAIN.0 + MAIN.2 / 2, MAIN.1 + MAIN.3 / 2);
    let class = c.star.class.name().to_uppercase();

    // ── 1. Gas into the sun ──
    let first = Fall {
        reach: 16_000,
        core: 0,
        heat: 10,
        flat: 0,
        lit: false,
    };
    let mut turn = 0.0f32;
    const SUB_FALL: usize = 12;
    for (t, f) in c.fall.iter().enumerate() {
        let was = if t == 0 { first } else { c.fall[t - 1] };
        for sub in 0..SUB_FALL {
            let k = (sub + 1) as f32 / SUB_FALL as f32;
            let reach = (was.reach as f32).ln() + ((f.reach as f32).ln() - (was.reach as f32).ln()) * k;
            let flat = (was.flat as f32 + (f.flat - was.flat) as f32 * k) / 1000.0;
            let heat = ((was.heat as f32).ln() + ((f.heat as f32).ln() - (was.heat as f32).ln()) * k).exp();
            let lit = f.lit && (was.lit || k > 0.5);
            turn += (0.006 + c.cloud.spin as f32 * 0.0011) * (1.0 + flat * 5.0);
            let grown = (reach - (12.0f32).ln()) / ((16_000.0f32).ln() - (12.0f32).ln());
            let mut s = stage(
                seed,
                0,
                "A CLOUD OF GAS, COLD AND NEARLY STILL, BEGINS TO FALL IN ON ITSELF.",
                (t * SUB_FALL + sub + 1, FALL_STEPS * SUB_FALL),
            );
            boxed(&mut s, MAIN, "FROM ABOVE");
            boxed(&mut s, SIDE_A, "FROM THE SIDE");
            boxed(&mut s, SIDE_B, "WHAT IT IS DOING");
            boxed(&mut s, SIDE_C, "THE CLOUD");
            boxed(&mut s, STRIP, "");
            stars(&mut s, MAIN, seed);
            stars(&mut s, SIDE_A, seed ^ 1);
            let (r, drift) = (44.0 + 292.0 * grown, (t * SUB_FALL + sub) as f32 * 0.012);
            cloud(&mut s, mx, my, r, 1.0, turn, heat, drift, seed, MAIN);
            let (ax, ay) = (SIDE_A.0 + SIDE_A.2 / 2, SIDE_A.1 + SIDE_A.3 / 2);
            cloud(&mut s, ax, ay, r * 0.5, 1.0 - 0.94 * flat, turn, heat, drift, seed, SIDE_A);
            if f.core > 0 || was.core > 0 {
                let ember = mix([130, 44, 30], [244, 206, 146], ((heat.log10() - 3.5) * 70.0) as i32);
                for (x, y, big) in [(mx, my, 2), (ax, ay, 1)] {
                    if lit {
                        s.glow(x, y, 46 * big, star_ink(c.star.class));
                        s.disc(x, y, 5 * big, star_ink(c.star.class));
                    } else {
                        s.glow(x, y, 14 * big, ember);
                        s.disc(x, y, 2 * big, ember);
                    }
                }
            }
            let (bx, by) = (SIDE_B.0 + 30, SIDE_B.1 + 26);
            meter(
                &mut s,
                bx,
                by,
                780,
                &format!("HOW FAR IT REACHES: {} TIMES OUR WORLD'S DISTANCE", reach.exp() as i64),
                (grown * 1000.0) as i32,
                [96, 110, 140],
            );
            meter(
                &mut s,
                bx,
                by + 70,
                780,
                &format!("HOW FLAT ITS TURNING HAS SPUN IT: {} IN 100", (flat * 100.0) as i32),
                (flat * 1000.0) as i32,
                [128, 124, 150],
            );
            let hot = if heat < 1000.0 {
                format!("{} DEGREES", heat as i64)
            } else if heat < 1_000_000.0 {
                format!("{} THOUSAND DEGREES", heat as i64 / 1000)
            } else {
                format!("{:.1} MILLION DEGREES", heat / 1_000_000.0)
            };
            meter(
                &mut s,
                bx,
                by + 140,
                780,
                &format!("THE HEAT AT ITS HEART: {hot}"),
                ((heat.log10() - 1.0) / 6.2 * 1000.0) as i32,
                [226, 150, 84],
            );
            let lights = bx + (780.0 * (7.0 - 1.0) / 6.2) as i32;
            s.rect(lights, by + 156, 1, 20, KEEP_INK);
            s.text(lights - 300, by + 182, "IT LIGHTS AT TEN MILLION", 2, FAINT);
            s.text(
                bx,
                by + 240,
                if lit {
                    "IT IS A STAR."
                } else if f.core > 0 {
                    "A HOT HEART HAS FORMED. IT IS NOT YET A STAR."
                } else {
                    "THERE IS NO HEART YET: ONLY GAS, FALLING."
                },
                2,
                WORD,
            );
            narrate(
                &mut s,
                SIDE_C,
                &[
                    (FAINT, told[1].1.clone()),
                    (
                        FAINT,
                        "THOSE FOUR NUMBERS ARE ALL THE CHANCE THERE IS IN THE SKY. THE REST FOLLOWS.".into(),
                    ),
                ],
            );
            let says = if lit {
                format!(
                    "TEN MILLION DEGREES. IT LIGHTS: A {class} STAR, {:.2} OF OUR SUN'S WEIGHT. THE GAS LEFT LYING ROUND IT IS THE DISC THE WORLDS WILL BE MADE OF.",
                    c.star.mass as f32 / 1000.0
                )
            } else if f.core > 0 {
                "THE GAS AT THE MIDDLE IS SQUEEZED BY ALL THAT FALLS ON IT, AND SQUEEZED GAS HEATS. A HEART FORMS AND SHRINKS AND GROWS HOTTER."
                    .to_string()
            } else if flat > 0.04 {
                "AS IT SHRINKS IT TURNS FASTER. THE GAS ROUND ITS MIDDLE CANNOT FALL STRAIGHT IN, AND BEGINS TO LIE OUT FLAT.".to_string()
            } else {
                "THE CLOUD FALLS IN UNDER ITS OWN WEIGHT. NOTHING HOLDS IT UP BUT THE LITTLE IT TURNS.".to_string()
            };
            narrate(&mut s, STRIP, &[(WORD, says)]);
            reel.show(&s);
        }
    }
    let held = Sheet {
        w: FW,
        h: FH,
        px: reel.last.clone(),
    };
    reel.hold(&held, 30);
    // Between chapters the picture dips to the bare page and comes back,
    // so one chapter's words never lie over the next's.
    reel.fade(&stage(seed, 1, "", (0, 1)), 10);

    // ── 2. The worlds gather ──
    let mut phase: std::collections::HashMap<usize, f32> = std::collections::HashMap::new();
    let mut spin = 0.0f32;
    let whole = c.scenes.len();
    let home_id = c.bodies[c.home.index].born_in();
    for (t, scene) in c.scenes.iter().enumerate() {
        let was = if t == 0 { scene } else { &c.scenes[t - 1] };
        let subs = if scene.striking { 9 } else { 7 };
        for sub in 0..subs {
            let k = (sub + 1) as f32 / subs as f32;
            let mut seen: Vec<Seen> = Vec::new();
            for b in &scene.bodies {
                let p = was.bodies.iter().find(|p| p.born_in() == b.born_in()).unwrap_or(b);
                let mass = ((p.weight().max(8) as f32).ln() + ((b.weight().max(8) as f32).ln() - (p.weight().max(8) as f32).ln()) * k).exp();
                seen.push(Seen {
                    id: b.born_in(),
                    at: p.at as f32 + (b.at - p.at) as f32 * k,
                    mass,
                    kind: b.kind(),
                    phase: 0.0,
                });
            }
            // What struck and joined, or was thrown out, dwindles away.
            for p in was.bodies.iter().filter(|p| !scene.bodies.iter().any(|b| b.born_in() == p.born_in())) {
                if k < 0.9 {
                    seen.push(Seen {
                        id: p.born_in(),
                        at: p.at as f32,
                        mass: p.weight() as f32 * (1.0 - k),
                        kind: p.kind(),
                        phase: 0.0,
                    });
                }
            }
            seen.retain(|b| b.mass >= 9.0);
            for b in &mut seen {
                let ph = phase
                    .entry(b.id)
                    .or_insert_with(|| (world_physics::hash(b.id as i32, 3, seed ^ 0x0b17) % 628) as f32 / 100.0);
                *ph += 0.03 * (b.at / 1000.0).powf(-0.9);
                b.phase = *ph;
            }
            spin += 0.01;
            let gas = (was.gas as f32 + (scene.gas - was.gas) as f32 * k) / 1000.0;
            let giants = seen.iter().filter(|b| b.kind == Kind::Giant).count();
            let line = if scene.striking {
                "THE GAS IS GONE. THE WORLDS' PATHS CROSS.".to_string()
            } else {
                format!("{:.2} MILLION YEARS SINCE THE STAR LIT.", (t as f32 + k) * 0.25)
            };
            let mut s = stage(seed, 1, &line, (t * 8 + sub + 1, whole * 8));
            boxed(&mut s, MAIN, "THE DISC FROM ABOVE");
            boxed(&mut s, SIDE_A, "EVERY BODY BY ITS WEIGHT AND ITS DISTANCE, OURS BEING 1");
            boxed(&mut s, SIDE_B, "THE SAME, IN A ROW OUT FROM THE STAR");
            boxed(&mut s, SIDE_C, "THE DISC");
            boxed(&mut s, STRIP, "");
            stars(&mut s, MAIN, seed);
            disc_view(&mut s, &c, &seen, gas, spin, None, MAIN, seed);
            weight_chart(&mut s, &c, &seen, None, SIDE_A);
            sky_chart(&mut s, &c, &scene.bodies, None, SIDE_B.0 + 26, SIDE_B.1, SIDE_B.2 - 40, SIDE_B.3);
            meter(
                &mut s,
                SIDE_C.0 + 30,
                SIDE_C.1 + 20,
                780,
                &format!("GAS LEFT: {} IN 100", (gas * 100.0) as i32),
                (gas * 1000.0) as i32,
                [96, 110, 140],
            );
            s.text(
                SIDE_C.0 + 30,
                SIDE_C.1 + 76,
                &format!(
                    "BODIES: {}     GIANTS: {giants}     STRIKES SO FAR: {}",
                    seen.len(),
                    if scene.striking {
                        t + 1 - c.scenes.iter().filter(|x| !x.striking).count()
                    } else {
                        0
                    }
                ),
                2,
                FAINT,
            );
            let says = if scene.striking {
                "WITH NO GAS TO STEADY THEM THE BODIES PULL ONE ANOTHER ASKEW. THE NEAREST PAIRS STRIKE AND JOIN, UNTIL THOSE LEFT STAND FAR ENOUGH APART TO LAST.".to_string()
            } else if giants > 0 {
                "PAST THE SNOW LINE A HEART OF EIGHT OF OUR WORLDS HAS GATHERED IN TIME. IT SWALLOWS THE GAS ROUND IT AND PARTS THE DISC: A GIANT."
                    .to_string()
            } else if gas < 0.35 {
                "THE DISC DRAINS INTO THE STAR, AND THE STAR'S WIND BLOWS AT WHAT IS LEFT. WHAT HAS NOT GROWN HEAVY BY NOW WILL GET NO GAS."
                    .to_string()
            } else {
                "DUST GATHERS INTO BODIES, FAST NEAR THE STAR AND SLOWLY FAR OUT. PAST THE SNOW LINE WATER FREEZES TOO, SO THERE IS TWICE THE STUFF TO BUILD WITH.".to_string()
            };
            narrate(&mut s, STRIP, &[(WORD, says)]);
            reel.show(&s);
        }
    }
    for hold in 0..75 {
        let mut seen: Vec<Seen> = c
            .bodies
            .iter()
            .map(|b| Seen {
                id: b.born_in(),
                at: b.at as f32,
                mass: b.weight() as f32,
                kind: b.kind(),
                phase: 0.0,
            })
            .collect();
        for b in &mut seen {
            let ph = phase.entry(b.id).or_insert(0.0);
            *ph += 0.03 * (b.at / 1000.0).powf(-0.9);
            b.phase = *ph;
        }
        let mut s = stage(seed, 1, "WHAT IS LEFT.", (1, 1));
        boxed(&mut s, MAIN, "THE SYSTEM FROM ABOVE");
        boxed(&mut s, SIDE_A, "EVERY BODY BY ITS WEIGHT AND ITS DISTANCE, OURS BEING 1");
        boxed(&mut s, SIDE_B, "THE SAME, IN A ROW OUT FROM THE STAR");
        boxed(&mut s, SIDE_C, "THE SYSTEM");
        boxed(&mut s, STRIP, "");
        stars(&mut s, MAIN, seed);
        disc_view(&mut s, &c, &seen, 0.0, spin, Some(home_id), MAIN, seed);
        weight_chart(&mut s, &c, &seen, Some(home_id), SIDE_A);
        sky_chart(
            &mut s,
            &c,
            &c.bodies,
            Some(c.home.index),
            SIDE_B.0 + 26,
            SIDE_B.1,
            SIDE_B.2 - 40,
            SIDE_B.3,
        );
        narrate(
            &mut s,
            SIDE_C,
            &[
                (
                    FAINT,
                    format!(
                        "{} BODIES, {} OF THEM GIANTS{}",
                        c.bodies.len(),
                        c.giants(),
                        if c.belt.is_some() {
                            ", AND A BELT OF RUBBLE INSIDE THE FIRST GIANT"
                        } else {
                            ""
                        }
                    ),
                ),
                (FAINT, told[3].1.clone()),
            ],
        );
        narrate(&mut s, STRIP, &[(WORD, "THE REALM'S WORLD IS THE ROCKY ONE THE STAR WARMS NEITHER TOO LITTLE NOR TOO MUCH. A CLOUD THAT MAKES NO SUCH WORLD IS ONLY ANOTHER STAR IN THE SKY.".into())]);
        if hold == 0 {
            reel.fade(&s, 12);
        } else {
            reel.show(&s);
        }
    }

    // ── 3. The world ──
    let home = &c.home;
    let wet = (0.3 + home.seas as f32 / 9000.0).clamp(0.3, 0.92);
    let stages: [(String, u8); 7] = [
        (
            format!("{} MILLION YEARS IN. THE LAST GREAT STRIKE HAS MELTED THE WORLD THROUGH.", home.struck_at),
            0,
        ),
        ("A SKIN OF ROCK SETS ON THE MELT, BREAKS, SINKS, AND SETS AGAIN.".to_string(), 1),
        ("THE FIRST CRUST HOLDS. THE HEAT OF THE DEEP SHOWS ONLY IN ITS CRACKS.".to_string(), 2),
        (
            format!("{} MILLION YEARS IN. IT IS COOL ENOUGH TO RAIN, AND IT RAINS FOR AN AGE.", home.rain_at),
            3,
        ),
        (
            "THE LOW GROUND FILLS. THE WATER IS WHAT THE GIANTS THREW INWARD AND WHAT THE ROCK HELD.".to_string(),
            4,
        ),
        (
            format!(
                "{} MILLION YEARS IN. THE CRUST BREAKS INTO PLATES, AND THE HEAT BELOW SETS THEM MOVING.",
                home.plates_at
            ),
            5,
        ),
        (
            format!(
                "{} THOUSAND MILLION YEARS ON. THE REALM IS A SMALL PIECE OF THIS, {} KILOMETRES BY {}.",
                home_age(&c),
                W,
                H
            ),
            5,
        ),
    ];
    reel.fade(&stage(seed, 2, "", (0, 1)), 10);
    for (k, (words, at_stage)) in stages.iter().enumerate() {
        let mut s = stage(
            seed,
            2,
            "THE ROCKY WORLD IN THE WARM BAND, FROM ITS LAST GREAT STRIKE TO THE DAY THE REALM STANDS ON IT.",
            (k + 1, stages.len()),
        );
        boxed(&mut s, MAIN, "THE WORLD");
        boxed(&mut s, SIDE_A, "WHERE IT LIES");
        boxed(&mut s, SIDE_B, "WHAT IT IS");
        boxed(&mut s, SIDE_C, "THE WILL");
        boxed(&mut s, STRIP, "");
        stars(&mut s, MAIN, seed);
        world_ball(&mut s, mx, my, 300.0, *at_stage, wet, k, home.moon, seed);
        sky_chart(
            &mut s,
            &c,
            &c.bodies,
            Some(c.home.index),
            SIDE_A.0 + 26,
            SIDE_A.1,
            SIDE_A.2 - 40,
            SIDE_A.3,
        );
        narrate(
            &mut s,
            SIDE_B,
            &[
                (FAINT, told[5].1.clone()),
                (FAINT, told[6].1.clone()),
                (
                    FAINT,
                    format!(
                        "WHAT THAT GIVES THE GROUND: PLATES DRIVEN AT {:.2} OF OURS, SNOW ABOVE {} M, {} OF THE REALM'S SEVEN PLATES OLD SHIELD",
                        world.given.vigor as f32 / 1000.0,
                        world.given.snow,
                        world.given.shields
                    ),
                ),
            ],
        );
        narrate(
            &mut s,
            SIDE_C,
            &[
                (WORD, "ALL OF IT IS THE MAKER'S: 1000000 PARTS IN 1000000.".into()),
                (
                    FAINT,
                    "WILL IS THE WORLD'S ENERGY AND THE ONLY THING THAT CHANGES IT. NO OTHER HAND HOLDS ANY.".into(),
                ),
            ],
        );
        // The world changes first, with the last words fading out; then
        // the new words come in. (Words never lie over words.)
        reel.fade(&s, 16);
        narrate(&mut s, STRIP, &[(WORD, words.clone())]);
        reel.fade(&s, 7);
        reel.hold(&s, if k + 1 == stages.len() { 45 } else { 14 });
    }

    // ── 4. The realm's ground ──
    let cut: Vec<(i32, i32)> = (0..W).map(|x| (x, 81)).collect();
    let end = Stores::of(&world);
    let most = [end.height, end.buried, end.lifted, end.worn].into_iter().max().unwrap_or(1).max(1) * 11 / 10;
    let ground = |reel: &mut Reel, t: usize, g: &Geology, today: bool| {
        let line = if today {
            format!("TODAY. THE SEA STANDS AT {:+} M. THE KEEP IS BUILT IN THE MIDDLE OF IT.", g.sea)
        } else if t >= EPOCHS {
            format!(
                "THE ICE AGES, COLD SPELL {} OF {}. THE SNOW COMES 900 M LOWER; GLACIERS GRIND THE VALLEYS DEEP AND LEAVE THEIR SIDE VALLEYS HANGING.",
                t - EPOCHS + 1,
                world_physics::world::geology::GLACIALS
            )
        } else {
            format!(
                "EPOCH {} OF {EPOCHS}, EACH SOME TWENTY-FIVE MILLION YEARS. THE {} AGE OF THE PLATES.",
                t + 1,
                if t < world_physics::world::geology::TURN { "FIRST" } else { "SECOND" }
            )
        };
        let mut s = stage(seed, 3, &line, ((t + 1).min(EPOCHS), EPOCHS));
        boxed(&mut s, MAIN, "THE LAND");
        boxed(&mut s, STRIP, "");
        boxed(&mut s, (SIDE_A.0, SIDE_A.1, W * 2, H * 2), "THE ROCK AT THE SURFACE");
        boxed(
            &mut s,
            (SIDE_B.0, SIDE_B.1, W * 2, H * 2),
            "WHAT LIES BURIED: COAL, SALT, LIMESTONE, IRON",
        );
        boxed(&mut s, SIDE_C, "THE WILL IN THE REALM. ONE WILL LIFTS A CUBIC KM OF ROCK ONE KM.");
        for py in 0..MAIN.3 {
            for px in 0..MAIN.2 {
                s.set(MAIN.0 + px, MAIN.1 + py, land_fine(g, (px as f32 + 0.5) / 4.0, (py as f32 + 0.5) / 4.0));
            }
        }
        for y in 0..H {
            for x in 0..W {
                s.rect(SIDE_A.0 + x * 2, SIDE_A.1 + y * 2, 2, 2, rock_paint(g, x, y));
                let b = buried_paint(g, x, y);
                s.rect(
                    SIDE_B.0 + x * 2,
                    SIDE_B.1 + y * 2,
                    2,
                    2,
                    if g.water[at(x, y)] == Water::Sea { mix(b, SEA_DEEP, 110) } else { b },
                );
            }
        }
        rivers_fine(&mut s, g, MAIN.0, MAIN.1, 4);
        // In the cold spells, the ice: every cell the glaciers have ground
        // so far lies under it, the deeper the cut the whiter.
        if t >= EPOCHS && !today {
            for y in 0..H {
                for x in 0..W {
                    let cut = g.ice[at(x, y)];
                    if cut > 0 {
                        for py in 0..4 {
                            for px in 0..4 {
                                let (sx, sy) = (MAIN.0 + x * 4 + px, MAIN.1 + y * 4 + py);
                                let under = s.get(sx, sy);
                                s.set(sx, sy, mix(under, [228, 236, 242], (120 + cut / 4).min(225)));
                            }
                        }
                    }
                }
            }
        }
        let keep = (MAIN.0 + 133 * 4, MAIN.1 + 81 * 4);
        s.frame(keep.0 - 7, keep.1 - 7, 15, 15, KEEP_INK);
        s.text(keep.0 + 12, keep.1 - 3, "THE KEEP", 1, KEEP_INK);
        s.rect(MAIN.0, keep.1, 6, 1, KEEP_INK);
        s.rect(MAIN.0 + MAIN.2 - 6, keep.1, 6, 1, KEEP_INK);
        cut_strip(&mut s, g, STRIP, 4, 3200, 39, &cut);
        s.rect(STRIP.0 + 133 * 4, STRIP.1, 1, 8, KEEP_INK);
        s.text(STRIP.0 + 8, STRIP.1 + 6, "THE GROUND CUT WEST TO EAST THROUGH THE KEEP", 1, FAINT);
        // The epoch in words, beside the small maps.
        let tx = SIDE_A.0 + W * 2 + 22;
        let land = (0..N).filter(|&i| g.water[i] == Water::Land).count();
        let high = (0..N).map(|i| g.height(i) - g.sea).max().unwrap_or(0);
        let sky = match g.skies[t.min(EPOCHS - 1)] {
            Sky::Humid => "WET SKIES",
            Sky::Arid => "DRY SKIES",
            Sky::Mild => "MILD SKIES",
        };
        let mut said = vec![
            (
                WORD,
                if today {
                    "TODAY".to_string()
                } else if t >= EPOCHS {
                    format!("ICE AGE, COLD SPELL {} OF {}", t - EPOCHS + 1, world_physics::world::geology::GLACIALS)
                } else {
                    format!("EPOCH {} OF {EPOCHS}", t + 1)
                },
            ),
            (FAINT, sky.to_string()),
            (FAINT, format!("SEA {:+} M", g.sea)),
            (FAINT, format!("LAND {} IN 100", land * 100 / N)),
            (FAINT, format!("HIGHEST {high} M")),
            (FAINT, format!("GRANITE BODIES {}", g.plutons.len())),
            (FAINT, format!("VOLCANOES {}", g.vents.len())),
            (FAINT, format!("FALLS FROM THE SKY {}", g.craters.len())),
        ];
        if today {
            said.push((
                FAINT,
                format!("WIND FROM THE {}", ["WEST", "EAST", "NORTH", "SOUTH"][usize::from(g.wind)]),
            ));
        }
        for (row, (ink, words)) in said.iter().enumerate() {
            s.text(tx, SIDE_A.1 + 10 + row as i32 * 24, words, 2, *ink);
        }
        // The rock that shows most, with its ink.
        let mut shows: Vec<(usize, Rock)> = ROCKS
            .iter()
            .map(|r| ((0..N).filter(|&i| g.water[i] == Water::Land && g.top(i) == *r).count(), *r))
            .collect();
        shows.sort_by(|a, b| b.cmp(a));
        s.text(tx, SIDE_B.1 + 6, "MOST OF THE LAND IS", 2, WORD);
        for (row, (n, r)) in shows.iter().take(11).filter(|(n, _)| *n > 0).enumerate() {
            let y = SIDE_B.1 + 36 + row as i32 * 24;
            s.rect(tx, y, 20, 14, rock_ink(*r));
            s.text(tx + 30, y, &format!("{} {}", r.name(), n * 100 / land.max(1)), 2, FAINT);
        }
        // The will, and the sky's spans with the sea's rise and fall.
        let st = Stores::of(g);
        let (wx, wy, half) = (SIDE_C.0 + 16, SIDE_C.1 + 8, 400);
        let bar = |s: &mut Sheet, row: i32, label: &str, v: i64, ink: Rgb| {
            s.text(wx, wy + row * 32, &format!("{label} {}", v / 1000), 2, FAINT);
            s.rect(wx, wy + row * 32 + 17, half, 6, [30, 29, 27]);
            s.rect(wx, wy + row * 32 + 17, (half as i64 * v / most) as i32, 6, ink);
        };
        bar(&mut s, 0, "IN THE LAND'S HEIGHT", st.height, [150, 140, 120]);
        bar(&mut s, 1, "BURIED AS COAL AND PEAT", st.buried, [226, 222, 210]);
        bar(&mut s, 2, "SPENT RAISING THE LAND", st.lifted, [196, 85, 63]);
        bar(&mut s, 3, "SPENT WEARING IT DOWN", st.worn, [94, 146, 170]);
        let (gx, gy, gw) = (SIDE_C.0 + 450, SIDE_C.1 + 22, 372);
        s.text(gx, gy - 14, "THE SEA, AND THE SKIES", 2, FAINT);
        let (lo, hi) = (g.seas.iter().min().copied().unwrap_or(0), g.seas.iter().max().copied().unwrap_or(1));
        let mut last: Option<(i32, i32)> = None;
        for (e, sea) in g.seas.iter().enumerate() {
            let x = gx + e as i32 * gw / EPOCHS as i32;
            let ink = match g.skies[e] {
                Sky::Humid => [62, 108, 96],
                Sky::Arid => [170, 146, 104],
                Sky::Mild => [70, 74, 66],
            };
            s.rect(x, gy + 92, gw / EPOCHS as i32 - 2, 10, if e <= t { ink } else { lit(ink, 110) });
            let p = (x + 6, gy + 78 - (sea - lo) * 60 / (hi - lo).max(1));
            if let Some(q) = last {
                s.line(q, p, if e <= t { RIVER } else { [50, 62, 70] });
            }
            last = Some(p);
            if e == t.min(EPOCHS - 1) {
                s.frame(x - 2, gy + 10, gw / EPOCHS as i32 + 2, 96, KEEP_INK);
            }
        }
        if today {
            reel.fade(&s, 20);
            reel.hold(&s, 120);
        } else if t >= EPOCHS {
            reel.fade(&s, 16);
            reel.hold(&s, 50);
        } else {
            reel.fade(&s, 9);
            reel.hold(&s, 4);
        }
    };
    reel.fade(&stage(seed, 3, "", (0, 1)), 10);
    let last = Geology::watched(seed, |t, g| ground(&mut reel, t, g, false));
    ground(&mut reel, EPOCHS, &last, true);

    reel.out.flush().map_err(|e| e.to_string())?;
    if let Some(e) = reel.failed {
        return Err(e);
    }
    eprintln!(
        "recorded {} frames ({:.1} s at 30 a second), {FW}x{FH}",
        reel.frames,
        reel.frames as f32 / 30.0
    );
    Ok(())
}

/// A weight in Earths, to four figures.
fn earths(n: i64) -> String {
    let e = n as f64 / matter::EARTH as f64;
    if n == 0 {
        "0".into()
    } else if e.abs() >= 1000.0 {
        format!("{e:.0}")
    } else if e.abs() >= 0.01 {
        format!("{e:.4}")
    } else {
        format!("{e:.3e}")
    }
}

/// The book: every element of the cloud and where it is, every body and
/// what it is made of, the realm's world, the realm's ground, and the will.
fn account(seed: u32) -> Result<(), String> {
    use matter::{ELS, El, weight};
    let c = Cosmos::of(seed);
    let g = Geology::of(seed);
    let home = &c.home;
    println!("THE BOOK OF SEED {seed}");
    println!("weights in Earths unless it says otherwise (one Earth = a million million pico-Earths, the unit the book is kept in)");
    println!();
    println!("1. THE CLOUD");
    println!(
        "   {:.3} suns of gas ({} Earths), {:.2} in 100 of it not hydrogen or helium, turning {}, spark {}",
        c.cloud.mass as f64 / 1000.0,
        earths(weight(&c.first)),
        c.cloud.metal as f64 / 100.0,
        c.cloud.spin,
        c.cloud.spark
    );
    println!("   it took {} cloud(s) before one made a world the realm could stand on", c.tried + 1);
    println!();
    println!("2. WHERE EVERY PART OF IT IS TODAY");
    let worlds = c.bodies.iter().fold(matter::NOTHING, |mut all, b| {
        matter::put(&mut all, &b.stuff());
        all
    });
    let rubble = c.rubble.iter().fold(matter::NOTHING, |mut all, r| {
        matter::put(&mut all, r);
        all
    });
    let all = c.accounted();
    println!(
        "   {:<11} {:>12} {:>12} {:>12} {:>12} {:>12} {:>12} {:>12} {:>12} {:>9}",
        "", "the cloud", "the star", "the worlds", "rubble", "thrown off", "blown away", "thrown out", "leaked", "off by"
    );
    let row = |name: &str, k: Option<usize>| {
        let of = |s: &matter::Stuff| k.map_or_else(|| weight(s), |k| s[k]);
        println!(
            "   {:<11} {:>12} {:>12} {:>12} {:>12} {:>12} {:>12} {:>12} {:>12} {:>9}",
            name,
            earths(of(&c.first)),
            earths(of(&c.star_stuff)),
            earths(of(&worlds)),
            earths(of(&rubble)),
            earths(of(&c.dark.shed)),
            earths(of(&c.dark.blown)),
            earths(of(&c.dark.thrown)),
            earths(of(&c.dark.leaked)),
            of(&all) - of(&c.first),
        );
    };
    for (k, el) in ELS.iter().enumerate() {
        row(el.name(), Some(k));
    }
    row("ALL", None);
    println!("   (off by: what the places add up to, less the cloud, in pico-Earths. The star's column is what it holds now:");
    println!(
        "    it has burnt {} Earths of its hydrogen into {} of helium and {} of light, and the count puts that back as the hydrogen it was.)",
        earths(c.burnt),
        earths(c.burnt - c.lit),
        earths(c.lit)
    );
    println!(
        "   rubble lies: {} among the inner worlds, {} in the belt, {} past the last world",
        earths(weight(&c.rubble[0])),
        earths(weight(&c.rubble[1])),
        earths(weight(&c.rubble[2]))
    );
    println!();
    println!("3. THE STAR");
    println!(
        "   {} , {:.3} suns, light {:.3} of our sun's ({:.3} when it lit), {:.2} of its {:.2} thousand million years burnt",
        c.star.class.name(),
        c.star.mass as f64 / 1000.0,
        c.star.light as f64 / 1000.0,
        c.star.young as f64 / 1000.0,
        c.star.age as f64 / 1000.0,
        c.star.life as f64 / 1000.0
    );
    println!(
        "   water froze past {:.2} of our distance; the gas was gone after {:.2} million years",
        c.snow as f64 / 1000.0,
        c.cleared as f64 * 0.25
    );
    println!();
    println!("4. THE WORLDS, NEAREST FIRST");
    println!(
        "   {:>6} {:<9} {:>9} {:>8} {:>7} {:>6} {:>7} {:>6} {:>5} {:>5} {:>5} {:>5} {:>9}  most of it is",
        "at", "kind", "weight", "km wide", "kg/m3", "pull", "km/s", "warm", "core", "rock", "ice", "gas", "water"
    );
    for (k, b) in c.bodies.iter().enumerate() {
        let m = b.mass().max(1);
        let pc = |n: i64| n * 100 / m;
        let stuff = b.stuff();
        let mut top: Vec<(i64, El)> = ELS.iter().map(|e| (stuff[*e as usize], *e)).collect();
        top.sort_by(|a, b| b.cmp(a));
        let most: Vec<String> = top.iter().take(5).map(|(n, e)| format!("{} {}", e.sign(), n * 100 / m)).collect();
        println!(
            "   {:>6.3} {:<9} {:>9} {:>8} {:>7} {:>6.2} {:>7.1} {:>6} {:>5} {:>5} {:>5} {:>5} {:>9}  {}{}",
            b.at as f64 / 1000.0,
            b.kind().name(),
            earths(m),
            b.across(),
            b.density(),
            b.gravity() as f64 / 1000.0,
            b.escape() as f64 / 1000.0,
            c.bare_warmth(b),
            pc(b.core()),
            pc(weight(&b.rock)),
            pc(weight(&b.ice)),
            pc(weight(&b.gas)),
            format!("{:.2}", b.water as f64 / cosmos::OUR_SEAS as f64),
            most.join(", "),
            if k == home.index { "   <- THE REALM'S WORLD" } else { "" },
        );
    }
    println!(
        "   (pull against ours; km/s to leave it; warm = degrees above absolute cold with no air; core, rock, ice, gas in 100; water in our seas)"
    );
    println!();
    let b = &c.bodies[home.index];
    println!("5. THE REALM'S WORLD");
    println!(
        "   {} Earths, {} km wide, {} kg to the cubic metre, pull {:.2}, {:.1} km/s to leave",
        earths(b.mass()),
        b.across(),
        b.density(),
        home.gravity as f64 / 1000.0,
        b.escape() as f64 / 1000.0
    );
    println!(
        "   inside: a metal core of {} ({} in 1000), stone over it of {}, water {} ({:.2} of our seas, {} m deep spread even), air pressing {:.2} of ours",
        earths(b.core()),
        home.core,
        earths(b.mantle()),
        earths(b.water),
        b.water as f64 / cosmos::OUR_SEAS as f64,
        home.seas,
        home.air as f64 / 1000.0
    );
    println!(
        "   year {} of our days, day {} hours, tilt {} degrees, {}; light {:.2} of ours, air at {} degrees above absolute cold",
        home.year,
        home.day,
        home.tilt,
        if home.moon > 0 {
            format!("a moon {:.2} of ours", home.moon as f64 / 1000.0)
        } else {
            "no moon".into()
        },
        home.flux as f64 / 1000.0,
        home.warmth
    );
    let f = &home.fire;
    println!(
        "   the fire in its deep, thousand million watts: heavy uranium {}, light uranium {}, thorium {}, potassium {}: {} in all (ours: {}); for its surface, {:.2} of ours",
        f.heavy_uranium,
        f.light_uranium,
        f.thorium,
        f.potassium,
        f.all(),
        cosmos::OUR_FIRE,
        home.heat as f64 / 1000.0
    );
    println!("   what that gives the realm's ground: {:?}", g.given);
    println!();
    let ground = Ground::of(&g, 10_000);
    println!(
        "6. THE REALM'S GROUND: {} BY {} KM, DOWN TO {} KM (the thousand layers a cave can reach)",
        W,
        H,
        ground.depth / 1000
    );
    println!(
        "   {} million tonnes of rock: {:.3e} of its world",
        ground.whole,
        ground.whole as f64 / (b.mass() as f64 * matter::MT as f64)
    );
    println!("   by rock, million tonnes:");
    for (rock, mt) in &ground.rocks {
        println!(
            "     {:<17} {:>14}  {:>5.1} in 100",
            rock.name(),
            mt,
            *mt as f64 * 100.0 / ground.whole as f64
        );
    }
    println!("   by element, million tonnes, and the share of the world's whole stock of it that lies in the realm:");
    let stock = b.stuff();
    for el in ELS {
        let mt = ground.of[el as usize];
        if mt > 0 {
            let world = stock[el as usize] as f64 * matter::MT as f64;
            println!(
                "     {:<11} {:>14}  {:>5.1} in 100 of the ground   {:.2e} of the world's",
                el.name(),
                mt,
                mt as f64 * 100.0 / ground.whole as f64,
                mt as f64 / world.max(1.0)
            );
        }
    }
    let frac = (W * H) as f64 / (4.0 * std::f64::consts::PI * (b.across() as f64 / 2.0).powi(2));
    println!("   (the realm is {frac:.2e} of its world's surface)");
    println!();
    println!("7. THE WILL (one will lifts a cubic kilometre of rock one kilometre)");
    let ledger = Ledger::at_the_making();
    println!(
        "   whose: the Maker's, {} parts in {}; no other hand holds any",
        ledger.share(Holder::Maker),
        ledger.whole()
    );
    let sky = Heavens::of(&c);
    println!(
        "   the sky: {:.3e} let go as the cloud fell into the star; {:.3e} made by its burning so far; {:.3e} still to burn",
        sky.fall as f64, sky.burnt as f64, sky.to_burn as f64
    );
    println!(
        "   {:>6} {:<9} {:>12} {:>12} {:>14} {:>12}",
        "at", "kind", "its making", "its going", "light a year", "deep a year"
    );
    for (b, h) in c.bodies.iter().zip(&sky.bodies) {
        println!(
            "   {:>6.3} {:<9} {:>12.3e} {:>12.3e} {:>14.3e} {:>12.3e}",
            b.at as f64 / 1000.0,
            b.kind().name(),
            h.making as f64,
            h.going as f64,
            h.light_year as f64,
            h.deep_year as f64
        );
    }
    let s = Stores::of(&g);
    println!(
        "   the realm: {} in the land's height, {} buried as coal and peat; the star lays {} on it a year, the deep sends up {}",
        s.height / 1000,
        s.buried / 1000,
        s.sun_year / 1000,
        s.deep_year / 1000
    );
    println!(
        "   raising the land in the realm's epochs took {}, wearing it down {}",
        s.lifted / 1000,
        s.worn / 1000
    );
    println!();
    let t = world_physics::world::orbits::follow(&c, 1000.0);
    println!(
        "8. NEWTON'S CHECK: THE STAR AND EVERY WORLD SET GOING, EACH PULLING ON ALL THE REST, FOR {:.0} YEARS ({} STEPS)",
        t.years, t.steps
    );
    println!(
        "   {}: the nearest any two came was {:.1} of their reaches; the whole energy drifted {:.1e} of itself",
        if t.held() { "it holds" } else { "IT DOES NOT HOLD" },
        t.nearest,
        t.drift
    );
    println!("   {:>6} {:>8} {:>8} {:>9} {:>9}", "at", "nearest", "farthest", "stretch", "strayed");
    for p in &t.paths {
        println!(
            "   {:>6.3} {:>8.4} {:>8.4} {:>9.5} {:>9.5}",
            p.at,
            p.near,
            p.far,
            p.stretch(),
            p.strayed()
        );
    }
    println!(
        "   (this is a thousand years, not a thousand million: it shows the worlds keep their paths under each other's pull for that long, no more)"
    );
    println!();
    living(&g);
    println!();
    wonders_of(&g);
    println!();
    fluids_of(seed);
    println!();
    locked(seed)
}

/// What moves in the rock: oil, gas, ice-gas, water, hot springs, caves.
fn fluids_of(seed: u32) {
    use world_physics::world::fluids::{Brine, Fluids};
    use world_physics::world::settings::Settings;
    let s = Settings::of(seed);
    let f = Fluids::of(&s);
    let (made, kept, trapped, iced, seeped) = f.book();
    println!("12. WHAT MOVES IN THE ROCK");
    println!(
        "   cooked from the dead in the beds: {} kt of oil and {} kt of gas",
        f.made_oil, f.made_gas
    );
    println!(
        "   of it: {kept} kt still in its source beds, {trapped} kt in {} traps, {iced} kt locked in ice, {seeped} kt seeped out; {} = {}: the book {}",
        f.traps.len(),
        made,
        kept + trapped + iced + seeped,
        if made == kept + trapped + iced + seeped {
            "closes"
        } else {
            "DOES NOT CLOSE"
        }
    );
    let mut big = f.traps.clone();
    big.sort_by_key(|t| std::cmp::Reverse(t.oil + t.gas));
    for t in big.iter().take(8) {
        println!(
            "     a trap at {:>3},{:<3} in {} {:>4} m down: {:>6} kt oil, {:>6} kt gas (about {} million barrels, {} million m3 of gas at the surface)",
            t.at.0,
            t.at.1,
            t.rock.name(),
            t.depth,
            t.oil,
            t.gas,
            t.oil * 7 / 1000,
            t.gas * 1394 / 1000
        );
    }
    let seeps: Vec<(usize, _)> = f.seeps.iter().enumerate().filter(|(_, s)| s.oil + s.gas > 0).collect();
    let land = seeps.iter().filter(|(i, _)| s.cells[*i].water == Water::Land).count();
    println!(
        "   {} kt breathed out thin and eaten by the soil's microbes; {} kt seeped out where it gathered",
        f.breathed.iter().sum::<i64>(),
        f.seeps.iter().map(|p| p.oil + p.gas).sum::<i64>()
    );
    println!(
        "   {} cells seep ({} on land: tar and gas that burns; the rest bubble up through water); {} cells hold gas locked in ice",
        seeps.len(),
        land,
        f.hydrate.iter().filter(|&&h| h > 0).count()
    );
    let mut aq = [0i64; 3];
    let mut beds = 0;
    for a in f.aquifers.iter().flatten() {
        beds += 1;
        aq[match a.brine {
            Brine::Fresh => 0,
            Brine::Salt => 1,
            Brine::Sea => 2,
        }] += a.water;
    }
    println!(
        "   water in the rock: {} beds hold {} km3 fresh, {} km3 brine, {} km3 sea water",
        beds,
        aq[0] / 1_000_000,
        aq[1] / 1_000_000,
        aq[2] / 1_000_000
    );
    println!(
        "   {} hot springs ({} geysers, {} fizzing), the hottest {} C",
        f.springs.len(),
        f.springs.iter().filter(|s| s.geyser).count(),
        f.springs.iter().filter(|s| s.fizz).count(),
        f.springs.iter().map(|s| s.warm).max().unwrap_or(0) / 10
    );
    println!(
        "   {} caves in {} cells ({} flooded, {} opened from below by sour gas, {} with a mouth at the surface); the most open {} in a thousand",
        f.caves.len(),
        {
            let mut c: Vec<_> = f.caves.iter().map(|c| c.at).collect();
            c.dedup();
            c.len()
        },
        f.caves.iter().filter(|c| c.flooded).count(),
        f.caves.iter().filter(|c| c.sour).count(),
        f.caves.iter().filter(|c| c.mouth).count(),
        f.caves.iter().map(|c| c.open).max().unwrap_or(0)
    );
}

/// The ice ages' work and the wonders the world made.
fn wonders_of(g: &Geology) {
    use world_physics::world::ecology::Ecology;
    use world_physics::world::wonders::{KINDS, wonders};
    let e = Ecology::of(g);
    println!("11. THE ICE AGES AND THE WONDERS");
    let cut: Vec<i32> = (0..N).map(|i| g.ice[i]).filter(|&c| c > 0).collect();
    println!(
        "   the ice ages ({} cold spells, snow {} m lower than today's {} m) ground at {} cells, {} of them over 200 m; the deepest cut {} m",
        world_physics::world::geology::GLACIALS,
        900,
        g.given.snow,
        cut.len(),
        cut.iter().filter(|&&c| c > 200).count(),
        cut.iter().max().copied().unwrap_or(0)
    );
    let found = wonders(g, &e);
    let counts: Vec<String> = KINDS
        .iter()
        .map(|k| format!("{} {}", found.iter().filter(|w| w.kind == *k).count(), k.name()))
        .collect();
    println!("   {} wonders: {}", found.len(), counts.join(", "));
    for w in found.iter().take(16) {
        let i = at(w.at.0, w.at.1);
        println!(
            "     {:<15} at {:>3},{:<3} score {:>5}  wall {:>5} m  ice cut {:>4} m  fall {:>4} m  river {:>4} m3/s  {} on {}, {} mm rain",
            w.kind.name(),
            w.at.0,
            w.at.1,
            w.score,
            w.relief,
            w.ice,
            w.fall,
            w.flow,
            e.cover[i].name(),
            g.top(i).name(),
            e.rain[i]
        );
    }
}

/// Spread of a set of whole numbers: least, a quarter, half, three
/// quarters, most.
fn spread(mut v: Vec<i64>) -> String {
    if v.is_empty() {
        return "none".into();
    }
    v.sort_unstable();
    let q = |k: usize| v[(v.len() - 1) * k / 4];
    format!("{} / {} / {} / {} / {}", q(0), q(1), q(2), q(3), q(4))
}

/// The ecology's book, printed to be read for faults.
fn living(g: &Geology) {
    use world_physics::world::ecology::{COVERS, Ecology, SOILS, ZONES, laid};
    let e = Ecology::of(g);
    let a = &e.air;
    let land: Vec<usize> = (0..N).filter(|&i| g.water[i] == Water::Land).collect();
    let pc = |n: i64, of: i64| n as f64 * 100.0 / of.max(1) as f64;
    println!("9. THE LIVING GROUND");
    println!(
        "   the air: pull {:.2}, weight {:.2}; {:.1} degrees at the sea, {:.1} colder a km up, the coast's year swings {:.1} either way; wind {:.1} m/s from the {}; {} of its days to its year; rain {} in 100 of ours for a measure; snow from {} m; rock warms {:.1} degrees a km down",
        a.pull as f64 / 1000.0,
        a.press as f64 / 1000.0,
        a.warm as f64 / 10.0,
        a.lapse as f64 / 10.0,
        a.swing as f64 / 10.0,
        a.wind as f64 / 10.0,
        ["west", "east", "north", "south"][usize::from(a.from % 4)],
        a.days,
        a.wetter,
        a.snow,
        a.hot as f64 / 10.0,
    );
    let on_land = |v: &dyn Fn(usize) -> i64| spread(land.iter().map(|&i| v(i)).collect());
    println!("   over {} land cells (least / quarter / half / three quarters / most):", land.len());
    println!("     warmth, tenths of a degree     {}", on_land(&|i| i64::from(e.warm[i])));
    println!("     half the year's swing, tenths  {}", on_land(&|i| i64::from(e.swing[i])));
    println!("     months warm enough to grow     {}", on_land(&|i| i64::from(e.months[i])));
    println!("     rain, mm a year                {}", on_land(&|i| i64::from(e.rain[i])));
    println!("     what the air could drink, mm   {}", on_land(&|i| i64::from(e.thirst[i])));
    println!("     drunk, mm                      {}", on_land(&|i| i64::from(e.drunk[i])));
    println!("     wind, tenths of m/s            {}", on_land(&|i| i64::from(e.wind[i])));
    println!("     water table, m down            {}", on_land(&|i| i64::from(e.table[i])));
    println!("     soil depth, cm                 {}", on_land(&|i| i64::from(e.earth[i])));
    println!("     soil richness, of 100          {}", on_land(&|i| i64::from(e.rich[i])));
    println!("     growth, g a square metre       {}", on_land(&|i| i64::from(e.growth[i])));
    println!("     deep warming, tenths a km      {}", on_land(&|i| i64::from(e.hot[i])));
    println!("   what covers the realm (cells, in 100 of the realm, mean growth g/m2):");
    for c in COVERS {
        let cells: Vec<usize> = (0..N).filter(|&i| e.cover[i] == c).collect();
        if !cells.is_empty() {
            let mean = cells.iter().map(|&i| i64::from(e.growth[i])).sum::<i64>() / cells.len() as i64;
            println!(
                "     {:<14} {:>6} {:>6.1} {:>6}",
                c.name(),
                cells.len(),
                pc(cells.len() as i64, N as i64),
                mean
            );
        }
    }
    println!("   the soil of the land (cells, in 100 of the land, mean depth cm, mean richness):");
    for s in SOILS {
        let cells: Vec<usize> = land.iter().copied().filter(|&i| e.soil[i] == s).collect();
        if !cells.is_empty() {
            let n = cells.len() as i64;
            println!(
                "     {:<14} {:>6} {:>6.1} {:>6} {:>5}",
                s.name(),
                n,
                pc(n, land.len() as i64),
                cells.iter().map(|&i| i64::from(e.earth[i])).sum::<i64>() / n,
                cells.iter().map(|&i| i64::from(e.rich[i])).sum::<i64>() / n
            );
        }
    }
    let w = &e.water;
    println!("   THE WATER BOOK, thousand cubic metres a year (off by {}):", w.accounted() - w.rain);
    println!("     rain on the land and its lakes {:>12}", w.rain);
    for (name, v) in [
        ("drunk by the air", w.drunk),
        ("dried off lakes", w.lakes),
        ("dried off salt pans", w.pans),
        ("run to the sea", w.to_sea),
        ("run off the map", w.off_map),
    ] {
        println!("     {:<30} {:>12}  {:>5.1} in 100", name, v, pc(v, w.rain));
    }
    let streams = (0..N).filter(|&i| e.river[i] >= world_physics::world::ecology::STREAM).count();
    let biggest = (0..N).max_by_key(|&i| e.river[i]).unwrap_or(0);
    let (bx, by) = xy(biggest);
    println!(
        "     {} cells carry a stream the year round; the greatest flow is {:.0} cubic metres a second, leaving ({bx},{by})",
        streams,
        e.river[biggest] as f64 * 1000.0 / 31_557_600.0
    );
    let b = &e.book;
    println!("   THE GROWTH BOOK, million joules a year (off by {}):", b.accounted() - b.grown);
    println!("     light on the realm   {:>16}", b.light);
    println!(
        "     grown                {:>16}  {:.3} in 100 of the light",
        b.grown,
        b.grown as f64 * 100.0 / b.light.max(1) as f64
    );
    for (name, v) in [
        ("eaten or rotted", b.eaten),
        ("washed down rivers", b.washed),
        ("buried as peat", b.buried),
        ("carried under ground", b.under),
    ] {
        println!("     {:<20} {:>16}  {:>6.2} in 100 of growth", name, v, pc(v, b.grown));
    }
    println!(
        "     grown on land {:.1} in 100, in the waters {:.1}; dry growth {:.1} million tonnes a year",
        pc(
            (0..N).filter(|&i| g.water[i] == Water::Land).map(|i| i64::from(e.growth[i])).sum(),
            (0..N).map(|i| i64::from(e.growth[i])).sum()
        ),
        pc(
            (0..N).filter(|&i| g.water[i] != Water::Land).map(|i| i64::from(e.growth[i])).sum(),
            (0..N).map(|i| i64::from(e.growth[i])).sum()
        ),
        // (grams on a square metre over a square kilometre are tonnes)
        (0..N).map(|i| i64::from(e.growth[i])).sum::<i64>() as f64 / 1_000_000.0,
    );
    // What is carried down is laid layer by layer; check it adds back up.
    let mut worst = 0i64;
    for &i in land.iter().step_by(97) {
        let u = e.under(g, i);
        let total: i64 = (0..2000u16).map(|l| laid(&u, l)).sum();
        worst = worst.max(u.seep * 1000 - total);
    }
    println!(
        "     laid layer by layer through 2,000 layers, the worst cell falls short of what went down by {} thousand joules (rounding)",
        worst
    );
    println!("   UNDER THE GROUND: what kind of place each layer is (every 7th cell, every 5th layer, in 100 of the band):");
    let bands: [(u16, u16, &str); 5] = [
        (0, 10, "0-100 m"),
        (10, 50, "100-500 m"),
        (50, 100, "500 m-1 km"),
        (100, 300, "1-3 km"),
        (300, 1000, "3-10 km"),
    ];
    let mut head = format!("     {:<11}", "");
    for z in ZONES {
        head.push_str(&format!(" {:>8}", z.name().split(' ').next_back().unwrap_or("")));
    }
    println!("{head}  food/layer");
    for (lo, hi, name) in bands {
        let mut count = [0i64; 10];
        let mut food = 0i64;
        let mut n = 0i64;
        for i in (0..N).step_by(7) {
            let (x, y) = xy(i);
            for l in (lo..hi).step_by(5) {
                let d = e.deep(g, x, y, l);
                count[ZONES.iter().position(|z| *z == d.zone).unwrap_or(0)] += 1;
                food += d.food;
                n += 1;
            }
        }
        let mut line = format!("     {:<11}", name);
        for c in count {
            line.push_str(&format!(" {:>8.1}", pc(c, n)));
        }
        println!("{line}  {:>10}", food / n.max(1));
    }
    println!(
        "     (zones left to right: {})",
        ZONES.iter().map(|z| z.name()).collect::<Vec<_>>().join(", ")
    );
    let home = world_physics::HOME_TILE;
    let k = at(home.0, home.1);
    println!(
        "   the home cave's cell ({},{}): {} m up, {:.1} degrees, {} mm rain, {} soil {} cm deep, {} growing {} g/m2, water {} m down",
        home.0,
        home.1,
        g.height(k) - g.sea,
        e.warm[k] as f64 / 10.0,
        e.rain[k],
        e.soil[k].name(),
        e.earth[k],
        e.cover[k].name(),
        e.growth[k],
        e.table[k]
    );
    for l in [0u16, 2, 5, 10, 30, 60, 100, 200, 400, 700, 999] {
        let d = e.deep(g, home.0, home.1, l);
        println!(
            "     layer {:>4} ({:>5} m): {:<17} {:>6.1} deg  {:?}/{:?}  open {:>2}  food {:>9}  {}",
            l,
            i32::from(l) * 10,
            d.rock.name(),
            d.warm as f64 / 10.0,
            d.wet,
            d.air,
            d.open,
            d.food,
            d.zone.name()
        );
    }
}

/// The locked settings: what they cost to make, to keep and to ask.
fn locked(seed: u32) -> Result<(), String> {
    use std::time::Instant;
    use world_physics::world::ecology::Ecology;
    use world_physics::world::settings::Settings;
    println!("10. THE LOCKED SETTINGS: WHAT THEY COST");
    let t = Instant::now();
    let g = Geology::make(seed);
    let t_ground = t.elapsed();
    let t = Instant::now();
    let e = Ecology::of(&g);
    let t_life = t.elapsed();
    let t = Instant::now();
    let s = Settings::cut(&g, &e)?;
    let t_cut = t.elapsed();
    let t = Instant::now();
    let bytes = s.bytes();
    let t_bytes = t.elapsed();
    let t = Instant::now();
    let back = Settings::open(&bytes).map_err(String::from)?;
    let t_open = t.elapsed();
    println!(
        "   locking (once, never in play): the ground {:.0} ms, the living ground {:.0} ms, cutting the table {:.1} ms",
        t_ground.as_secs_f64() * 1000.0,
        t_life.as_secs_f64() * 1000.0,
        t_cut.as_secs_f64() * 1000.0
    );
    println!(
        "   kept: {} bytes ({:.2} MB), {} beds; written in {:.1} ms, opened and checked in {:.1} ms; seal {:016x}; read back equal: {}",
        bytes.len(),
        bytes.len() as f64 / 1_048_576.0,
        s.beds(0, 0).len() + (1..N).map(|i| s.beds(i as i32 % W, i as i32 / W).len()).sum::<usize>(),
        t_bytes.as_secs_f64() * 1000.0,
        t_open.as_secs_f64() * 1000.0,
        s.seal,
        back == s
    );
    // Asking: time a million of each kind of question.
    let mut sink = 0i64;
    let ask = |label: &str, f: &mut dyn FnMut(u32) -> i64, sink: &mut i64| {
        let t = Instant::now();
        for k in 0..1_000_000u32 {
            *sink = sink.wrapping_add(f(k));
        }
        println!(
            "   a million {:<38} {:>7.1} ms  ({:.0} ns each)",
            label,
            t.elapsed().as_secs_f64() * 1000.0,
            t.elapsed().as_secs_f64() * 1000.0
        );
    };
    let tile = |k: u32| ((k.wrapping_mul(2_654_435_761) >> 8) as i32 % W, (k.wrapping_mul(40_503) >> 4) as i32 % H);
    ask(
        "cells (height, cover, growth)",
        &mut |k| {
            let (x, y) = tile(k);
            let c = s.cell(x, y);
            i64::from(c.height) + i64::from(c.growth) + c.cover as i64
        },
        &mut sink,
    );
    ask(
        "rocks at a depth (rock_under)",
        &mut |k| {
            let (x, y) = tile(k);
            s.rock_under(x, y, (k % 3000) as i32) as i64
        },
        &mut sink,
    );
    ask(
        "strata layers (deep)",
        &mut |k| {
            let (x, y) = tile(k);
            s.deep(x, y, (k % 1000) as u16).food
        },
        &mut sink,
    );
    ask(
        "the same strata layers from the sim",
        &mut |k| {
            let (x, y) = tile(k);
            e.deep(&g, x, y, (k % 1000) as u16).food
        },
        &mut sink,
    );
    let held = std::mem::size_of_val(&s.cells[..]);
    println!(
        "   held in memory: cells {} bytes ({} each), and the beds and finds about {} bytes more (sum of every answer above, so none was skipped: {sink})",
        held,
        std::mem::size_of::<world_physics::world::settings::Cell>(),
        bytes.len() - N * 59
    );
    Ok(())
}

/// `lock <seed> <out.bin>`: write a world's sealed settings to a file.
fn lock_out(seed: u32, out: &str) -> Result<(), String> {
    let s = world_physics::world::settings::Settings::lock(seed)?;
    std::fs::write(out, s.bytes()).map_err(|e| e.to_string())?;
    println!("seed {seed}: {} bytes, seal {:016x} -> {out}", s.bytes().len(), s.seal);
    Ok(())
}

use super::save_png as png;

pub(super) fn run(args: &[String]) -> Result<(), String> {
    // `survey <n>`: a line of numbers for each of n seeds, no picture.
    if args.first().map(String::as_str) == Some("survey") {
        let n: u32 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(32);
        let mut lacking = 0;
        for seed in 1..=n {
            let g = Geology::make(seed);
            let land = (0..N).filter(|&i| g.water[i] == Water::Land).count();
            let lake = (0..N).filter(|&i| matches!(g.water[i], Water::Lake | Water::Playa)).count();
            let high = (0..N).map(|i| g.height(i) - g.sea).max().unwrap_or(0);
            let keep = g.height(at(133, 81)) - g.sea;
            let shares: Vec<String> = PROVINCES
                .iter()
                .map(|p| format!("{:>4.1}", g.province.iter().filter(|q| *q == p).count() as f64 * 100.0 / N as f64))
                .collect();
            let wet = |r: Rock| (0..N).filter(|&i| g.cols[i].iter().any(|u| u.rock == r)).count() * 1000 / N;
            let home = world_physics::HOME_TILE;
            let deep_keep: i32 = g.cover[at(home.0, home.1)];
            if !g.keep_stands() {
                lacking += 1;
            }
            println!(
                "seed {seed:>3} {} keep {:>5} m{} land {:>3}% lake {:>2}% peak {:>5} | K I C R S X G {} | coal {:>3} salt {:>3} iron {:>3} lime {:>3} per mille | cover at keep {:>5} m, {} beds | granite {:>2} vents {:>2}",
                if g.roll == g.seed { "first " } else { "moved " },
                keep,
                if g.keep_stands() { " " } else { "!" },
                land * 100 / N,
                lake * 100 / N,
                high,
                shares.join(" "),
                wet(Rock::Coal),
                wet(Rock::Salt),
                wet(Rock::Ironstone),
                wet(Rock::Limestone),
                deep_keep,
                g.cols[at(home.0, home.1)].len(),
                g.plutons.len(),
                g.vents.len(),
            );
        }
        println!("{lacking} of {n} worlds left the Keep on bad ground");
        return Ok(());
    }
    // `sky <n>`: the sky each of n seeds was born under, a line each.
    if args.first().map(String::as_str) == Some("sky") {
        let n: u32 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(32);
        let (mut giants, mut moons) = (0, 0);
        let (mut held, mut closest, mut most_bodies, mut least_bodies) = (0usize, f64::MAX, 0usize, usize::MAX);
        let mut closed = 0usize;
        for seed in 1..=n {
            let c = Cosmos::make(seed);
            let h = &c.home;
            let bodies: Vec<String> = c
                .bodies
                .iter()
                .enumerate()
                .map(|(k, b)| {
                    let mark = if k == h.index { "*" } else { "" };
                    let kind = match b.kind() {
                        Kind::Rock => "r",
                        Kind::Sea => "w",
                        Kind::Shroud => "s",
                        Kind::Giant => "G",
                    };
                    format!("{mark}{kind}{:.2}@{:.2}", b.weight() as f64 / 1000.0, b.at as f64 / 1000.0)
                })
                .collect();
            giants += usize::from(c.giants() > 0);
            moons += usize::from(h.moon > 0);
            // Newton's check on every sky: a thousand years of each body
            // pulling on all the rest.
            let t = world_physics::world::orbits::follow(&c, 1000.0);
            held += usize::from(t.held());
            // And the book: every element in every place, against the cloud.
            closed += usize::from(c.accounted() == c.first);
            closest = closest.min(t.nearest);
            most_bodies = most_bodies.max(c.bodies.len());
            least_bodies = least_bodies.min(c.bodies.len());
            print!(
                "{} nearest {:>5.1} stretch {:.4} | ",
                if t.held() { "holds" } else { "BREAKS" },
                t.nearest,
                t.paths.iter().map(|p| p.stretch()).fold(0.0, f64::max)
            );
            println!(
                "seed {seed:>3} try {:>2} cloud {:>4} spin {:>2} metal {:>3} spark {:>3} | star {:.2} {} light {:.2} age {:.1} | snow {:.2} gas gone {:>2} | home {:.2} at {:.2} flux {:>4} warm {:>3} seas {:>5} m grav {:>4} day {:>2} h year {:>3} d tilt {:>2} moon {:>4} heat {:>4} shields {} falls {} | {}",
                c.tried,
                c.cloud.mass,
                c.cloud.spin,
                c.cloud.metal,
                c.cloud.spark,
                c.star.mass as f64 / 1000.0,
                c.star.class.name(),
                c.star.light as f64 / 1000.0,
                c.star.age as f64 / 1000.0,
                c.snow as f64 / 1000.0,
                c.cleared,
                h.mass as f64 / 1000.0,
                c.bodies[h.index].at as f64 / 1000.0,
                h.flux,
                h.warmth,
                h.seas,
                h.gravity,
                h.day,
                h.year,
                h.tilt,
                h.moon,
                h.heat,
                h.shields,
                h.falls,
                bodies.join(" "),
            );
        }
        println!("{giants} of {n} skies have a giant; {moons} worlds have a moon");
        println!("{closed} of {n} skies' books close: every one of the 23 elements adds up to the cloud, to the last pico-Earth");
        println!(
            "{held} of {n} skies hold for a thousand years under Newton's pull; the nearest any two bodies came in any sky was {closest:.1} of their reaches; a sky has {least_bodies} to {most_bodies} bodies"
        );
        return Ok(());
    }
    // `account <seed>`: the book. Every element of the cloud and where it
    // is, every body and what it is made of, the realm's ground, the will.
    if args.first().map(String::as_str) == Some("account") {
        return account(args.get(1).and_then(|s| s.parse().ok()).unwrap_or(4242));
    }
    // `wonders <n>`: for each of n seeds, the wonders it made, and the best
    // of each kind with its climate.
    if args.first().map(String::as_str) == Some("wonders") {
        use world_physics::world::ecology::Ecology;
        use world_physics::world::wonders::{KINDS, wonders};
        let n: u32 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(32);
        for seed in 1..=n {
            let g = Geology::make(seed);
            let e = Ecology::of(&g);
            let found = wonders(&g, &e);
            let mut line = format!("seed {seed:>4} warm {:>5.1} |", e.air.warm as f64 / 10.0);
            for k in KINDS {
                let best = found.iter().filter(|w| w.kind == k).max_by_key(|w| w.score);
                let count = found.iter().filter(|w| w.kind == k).count();
                match best {
                    Some(w) => {
                        let i = at(w.at.0, w.at.1);
                        line.push_str(&format!(
                            " {} {}x best {} ({:.0}C {}mm {})",
                            k.name(),
                            count,
                            w.score,
                            e.warm[i] as f64 / 10.0,
                            e.rain[i],
                            e.cover[i].name()
                        ));
                    }
                    None => line.push_str(&format!(" {} 0", k.name())),
                }
                line.push_str(" |");
            }
            println!("{line}");
        }
        return Ok(());
    }
    // `site <seed> <x> <y>`: one cell's ground epoch by epoch - its height
    // against that epoch's sea, its floor and the beds over it - and its
    // column today, top down.
    if args.first().map(String::as_str) == Some("site") {
        let seed: u32 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(40);
        let x: i32 = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(0);
        let y: i32 = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(0);
        let i = at(x, y);
        let g = Geology::watched(seed, |t, g| {
            let (label, sea) = super::history::stage(t, g);
            println!(
                "  {label} · elevation {:>6} m, sea {:+} m vs today, floor {:>6} m, beds {:>5} m, top {}",
                g.height(i) - sea,
                sea - g.seas[EPOCHS - 1],
                g.floor[i] - sea,
                g.cover[i],
                g.top(i).name()
            );
        });
        println!(
            "seed {seed} {x},{y}: {:?} crust; today {} m against the sea",
            g.crust(i),
            g.height(i) - g.sea
        );
        let mut d = 0;
        while d < g.height(i) - g.floor[i] + 10 {
            println!("  {d:>5} m down: {}", g.rock_under(x, y, d).name());
            d += 100;
        }
        return Ok(());
    }
    // `oceans <seed>`: the sea floor's plates today - their cells' heights
    // over today's sea, the basement (floor) and the beds over it
    // (cover), percentiles; and the seas of each epoch.
    if args.first().map(String::as_str) == Some("oceans") {
        let seed: u32 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(40);
        let g = Geology::watched(seed, |t, g| {
            let mut f: Vec<i32> = (0..N).filter(|&i| g.crust(i) == Crust::Ocean).map(|i| g.floor[i]).collect();
            let mut h: Vec<i32> = (0..N).filter(|&i| g.crust(i) == Crust::Ocean).map(|i| g.height(i)).collect();
            f.sort_unstable();
            h.sort_unstable();
            if !f.is_empty() {
                println!(
                    "  epoch {t:>2}: floor p10 {} p50 {} p90 {}; height p50 {}",
                    f[f.len() / 10],
                    f[f.len() / 2],
                    f[f.len() * 9 / 10],
                    h[h.len() / 2]
                );
            }
        });
        let pick = |v: &mut Vec<i32>| -> String {
            v.sort_unstable();
            if v.is_empty() {
                return "-".into();
            }
            let q = |p: usize| v[(v.len() - 1) * p / 100];
            format!("p10 {} p50 {} p90 {}", q(10), q(50), q(90))
        };
        let (mut h, mut f, mut c) = (Vec::new(), Vec::new(), Vec::new());
        for i in 0..N {
            if g.crust(i) == Crust::Ocean {
                h.push(g.height(i));
                f.push(g.floor[i]);
                c.push(g.cover[i]);
            }
        }
        let n = h.len();
        println!(
            "seed {seed}: {n} sea-floor cells; height {}; floor {}; cover {}",
            pick(&mut h),
            pick(&mut f),
            pick(&mut c)
        );
        println!("seas by epoch: {:?}", g.seas);
        return Ok(());
    }
    // `plumes <seed>`: each mantle plume's track, epoch by epoch, as the
    // world stands now: the volcano's height over today's sea, its top rock.
    if args.first().map(String::as_str) == Some("plumes") {
        let seed: u32 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(40);
        let g = Geology::make(seed);
        let live: Vec<String> = g
            .vents
            .iter()
            .filter(|v| usize::from(v.epoch) + 1 == EPOCHS)
            .map(|v| format!("{},{} ({} m)", v.at.0, v.at.1, g.height(at(v.at.0, v.at.1)) - g.sea))
            .collect();
        println!("vents erupting now: {}", live.join(", "));
        let h = &g.sky.home;
        println!(
            "the sea's warmth: {:.1} C the year round, {:.1} C in the coldest month (reefs need 18)",
            (h.warmth * 10 - 2731) as f64 / 10.0,
            ((h.warmth * 10 - 2731) - h.tilt * 40 / 23) as f64 / 10.0
        );
        for (k, p) in g.plumes.iter().enumerate() {
            println!(
                "plume {k} rises at {},{} under {} (flux {} m an epoch)",
                p.at.0,
                p.at.1,
                if p.ocean { "the sea floor" } else { "a continent" },
                p.flux
            );
            for &((x, y), age, summit) in &p.chain {
                let i = at(x, y);
                let mut top = g.height(i) - g.sea;
                let mut lime = 0;
                for dy in -12..=12 {
                    for dx in -12..=12 {
                        if world_physics::world::geology::inside(x + dx, y + dy) {
                            let j = at(x + dx, y + dy);
                            top = top.max(g.height(j) - g.sea);
                            if g.top(j) == Rock::Limestone && (g.height(j) - g.sea).abs() < 60 {
                                lime += 1;
                            }
                        }
                    }
                }
                println!(
                    "  young chain: {:>4.1} My old at {x:>3},{y:<3} (plate {}, {:?} crust) built to {summit:>5} m; now its top {top:>5} m over the sea ({}), rock at its middle {} over {}; {lime} cells of limestone at the sea round it (its reef, or older shelf lime from warmer ages)",
                    age as f64 / 10.0,
                    g.tect.plate[i],
                    g.crust(i),
                    if top > 0 { "an island" } else { "drowned" },
                    g.top(i).name(),
                    g.rock_under(x, y, 300).name()
                );
            }
            for ((x, y), lows) in &p.lowstands {
                println!(
                    "  the island at {x},{y}: ice-age reefs drowned as the ice melted, today {}",
                    lows.iter()
                        .map(|(d, c)| format!("{d} m down on {c} cells"))
                        .collect::<Vec<_>>()
                        .join(", ")
                );
            }
            for &((x, y), cells, sunk) in &p.terraces {
                println!("  the island at {x},{y} has sunk {sunk} m; a drowned reef terrace on {cells} cells");
            }
            for &((x, y), kind, ring, fringe) in &p.reefs {
                println!("  reef round the island at {x},{y}: {kind} ({ring} cells of ring where its young shore was, {fringe} fringing today's)");
            }
            for &((x, y), dir, moved, kept) in &p.slides {
                println!(
                    "  a flank slid into the sea from the island at {x},{y} toward {:.0} degrees: {:.1} km3 of rock, {:.1} of it on the map",
                    f64::from(dir) / 1000.0 * 57.3,
                    moved as f64 / 1000.0,
                    kept as f64 / 1000.0
                );
            }
            if let Some((x, y)) = p.seamount {
                println!(
                    "  the next volcano, on the sea floor at {x},{y}: its top {} m under the sea, {}",
                    g.sea - g.height(at(x, y)),
                    g.top(at(x, y)).name()
                );
            }
            for (t, step) in p.track.iter().enumerate() {
                let Some((x, y)) = *step else { continue };
                let i = at(x, y);
                let h = g.height(i) - g.sea;
                // Highest point within three cells (the shield's top).
                let mut top = h;
                for dy in -3..=3 {
                    for dx in -3..=3 {
                        if world_physics::world::geology::inside(x + dx, y + dy) {
                            top = top.max(g.height(at(x + dx, y + dy)) - g.sea);
                        }
                    }
                }
                println!(
                    "  epoch {t:>2} at {x:>3},{y:<3}: top {top:>5} m over today's sea, {} at the surface{}",
                    g.top(i).name(),
                    if top > 0 {
                        "  ISLAND"
                    } else if g.top(i) == Rock::Limestone {
                        "  reef"
                    } else {
                        ""
                    }
                );
            }
        }
        return Ok(());
    }
    // `fluids <seed> [out.json]`: section 12 alone, and what the page draws.
    if args.first().map(String::as_str) == Some("fluids") {
        use world_physics::world::fluids::Fluids;
        use world_physics::world::settings::Settings;
        let seed: u32 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(40);
        fluids_of(seed);
        if let Some(out) = args.get(2) {
            let s = Settings::of(seed);
            let f = Fluids::of(&s);
            let rk = |r: Rock| ROCKS.iter().position(|q| *q == r).unwrap_or(0);
            let mut j = format!("{{\"seed\":{seed},\"seal\":\"{:016x}\",\"made\":[{},{}],", s.seal, f.made_oil, f.made_gas);
            let list = |v: Vec<String>| format!("[{}]", v.join(","));
            j += &format!(
                "\"traps\":{},",
                list(
                    f.traps
                        .iter()
                        .map(|t| format!("[{},{},{},{},{},{},{}]", t.at.0, t.at.1, t.bed, rk(t.rock), t.depth, t.oil, t.gas))
                        .collect()
                )
            );
            j += &format!(
                "\"seeps\":{},",
                list(
                    f.seeps
                        .iter()
                        .enumerate()
                        .filter(|(_, p)| p.oil + p.gas > 0)
                        .map(|(i, p)| format!("[{},{},{},{}]", i as i32 % W, i as i32 / W, p.oil, p.gas))
                        .collect()
                )
            );
            j += &format!(
                "\"ice\":{},",
                list(
                    f.hydrate
                        .iter()
                        .enumerate()
                        .filter(|(_, h)| **h > 0)
                        .map(|(i, h)| format!("[{},{},{}]", i as i32 % W, i as i32 / W, h))
                        .collect()
                )
            );
            j += &format!(
                "\"springs\":{},",
                list(
                    f.springs
                        .iter()
                        .map(|p| format!("[{},{},{},{},{}]", p.at.0, p.at.1, p.warm, u8::from(p.geyser), u8::from(p.fizz)))
                        .collect()
                )
            );
            j += &format!(
                "\"fumaroles\":{},",
                list(
                    f.fumaroles
                        .iter()
                        .map(|p| format!("[{},{},{},{},{}]", p.at.0, p.at.1, p.warm, p.steam, u8::from(p.sulphur)))
                        .collect()
                )
            );
            j += &format!(
                "\"caves\":{}}}",
                list(
                    f.caves
                        .iter()
                        .map(|c| format!(
                            "[{},{},{},{},{},{},{},{},{},{}]",
                            c.at.0,
                            c.at.1,
                            c.bed,
                            rk(c.rock),
                            c.depth,
                            c.thick,
                            c.open,
                            u8::from(c.flooded),
                            u8::from(c.sour),
                            u8::from(c.mouth)
                        ))
                        .collect()
                )
            );
            std::fs::write(out, j).map_err(|e| e.to_string())?;
        }
        return Ok(());
    }
    // `nest <seed> <every>`: for every so-many'th cell, one number folded
    // from all its plots and patches (to hold another nester to this one).
    if args.first().map(String::as_str) == Some("nest") {
        use world_physics::world::nest::{cell_patches, plots};
        use world_physics::world::settings::Settings;
        let seed: u32 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(40);
        let every: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(997);
        let s = Settings::of(seed);
        // `nest <seed> heights <x> <y>`: the plot heights round one cell.
        if args.get(2).map(String::as_str) == Some("heights") {
            let x: i32 = args.get(3).and_then(|v| v.parse().ok()).unwrap_or(0);
            let y: i32 = args.get(4).and_then(|v| v.parse().ok()).unwrap_or(0);
            for j in -1..=world_physics::world::nest::PLOTS {
                let row: Vec<String> = (-1..=world_physics::world::nest::PLOTS)
                    .map(|i| world_physics::world::nest::plot_height(&s, x * 16 + i, y * 16 + j).to_string())
                    .collect();
                println!("{}", row.join(" "));
            }
            return Ok(());
        }
        // `nest <seed> cell <x> <y>`: every plot of one cell, in full.
        if args.get(2).map(String::as_str) == Some("cell") {
            let x: i32 = args.get(3).and_then(|v| v.parse().ok()).unwrap_or(0);
            let y: i32 = args.get(4).and_then(|v| v.parse().ok()).unwrap_or(0);
            for (k, p) in plots(&s, x, y).iter().enumerate() {
                println!(
                    "{k} {} {} {} {} {} {:?} {:?} {:?}",
                    p.height, p.outcrop as i64, p.slope, p.bend, p.makeup.depth, p.makeup.rock, p.makeup.soil, p.makeup.ore
                );
            }
            return Ok(());
        }
        for i in (0..N).step_by(every) {
            let (x, y) = xy(i);
            let mut h = 0xcbf2_9ce4_8422_2325u64;
            let mut eat = |v: i64| {
                h ^= v as u64;
                h = h.wrapping_mul(0x0000_0100_0000_01b3);
            };
            let ps = plots(&s, x, y);
            for p in &ps {
                for v in [
                    i64::from(p.height),
                    p.outcrop as i64,
                    i64::from(p.slope),
                    i64::from(p.bend),
                    p.makeup.depth,
                ] {
                    eat(v);
                }
                p.makeup
                    .rock
                    .iter()
                    .chain(p.makeup.soil.iter())
                    .chain(p.makeup.ore.iter())
                    .for_each(|&v| eat(v));
            }
            for pats in cell_patches(&s, x, y) {
                for m in pats {
                    eat(m.depth);
                    m.rock.iter().chain(m.soil.iter()).chain(m.ore.iter()).for_each(|&v| eat(v));
                }
            }
            println!("{x},{y} {h:016x}");
        }
        return Ok(());
    }
    // `lock <seed> <out.bin>`: the sealed settings, as a realm keeps them.
    if args.first().map(String::as_str) == Some("lock") {
        let seed: u32 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(4242);
        return lock_out(seed, args.get(2).map_or("settings.bin", String::as_str));
    }
    // `reel <seed> <out|->`: the whole history recorded, raw frames
    // (1920x1080, rgb24, thirty a second) to a file or down a pipe.
    if args.first().map(String::as_str) == Some("reel") {
        let seed: u32 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(4242);
        return reel(seed, args.get(2).map_or("-", String::as_str));
    }
    // `film <seed> <dir>`: a frame for each epoch, to string into a film.
    if args.first().map(String::as_str) == Some("film") {
        let seed: u32 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(4242);
        return film(seed, args.get(2).map_or("geology-film", String::as_str));
    }
    let seed: u32 = args.first().and_then(|s| s.parse().ok()).unwrap_or(4242);
    let out = args.get(1).cloned().unwrap_or_else(|| format!("geology-{seed}.png"));
    let began = std::time::Instant::now();
    let g = Geology::make(seed);
    let took = began.elapsed();

    // The numbers.
    let land: Vec<usize> = (0..N).filter(|&i| g.water[i] == Water::Land).collect();
    let pct = |n: usize, of: usize| n as f64 * 100.0 / of.max(1) as f64;
    println!(
        "seed {seed}: made in {:.0} ms, fingerprint {:016x}",
        took.as_secs_f64() * 1000.0,
        g.fingerprint()
    );
    println!(
        "wind from the {}; skies {}; sea today {} m",
        ["west", "east", "north", "south"][usize::from(g.wind)],
        g.skies
            .iter()
            .map(|s| match s {
                Sky::Humid => 'H',
                Sky::Arid => 'A',
                Sky::Mild => '.',
            })
            .collect::<String>(),
        g.sea
    );
    println!("seas by epoch {:?}", g.seas);
    for (_, line) in sky_words(&g.sky, &g) {
        println!("{}", line.to_lowercase());
    }
    println!("what the sky gave the ground: {:?}", g.given);
    for (k, p) in g.tect.plates.iter().enumerate() {
        println!("plate {k}: {:?} at {:?}, drift {:?} then {:?}", p.crust, p.at, p.drift[0], p.drift[1]);
    }
    for s in &g.tect.seams {
        println!(
            "seam {}-{}: {} cells, {:?} {} then {:?} {} (under {:?} then {:?})",
            s.a, s.b, s.cells, s.regime[0], s.force[0], s.regime[1], s.force[1], s.under[0], s.under[1]
        );
    }
    let up: Vec<i32> = land.iter().map(|&i| g.height(i) - g.sea).collect();
    println!(
        "land {:.1}% (sea {:.1}%, lake {:.1}%, dry pan {:.1}%); highest {} m, mean land {} m; deepest sea {} m",
        pct(land.len(), N),
        pct(g.water.iter().filter(|w| **w == Water::Sea).count(), N),
        pct(g.water.iter().filter(|w| **w == Water::Lake).count(), N),
        pct(g.water.iter().filter(|w| **w == Water::Playa).count(), N),
        up.iter().max().copied().unwrap_or(0),
        up.iter().map(|v| i64::from(*v)).sum::<i64>() / up.len().max(1) as i64,
        (0..N).map(|i| g.sea - g.height(i)).max().unwrap_or(0),
    );
    println!(
        "rain on land: least {}, most {}, mean {}; greatest river {}",
        land.iter().map(|&i| g.rain[i]).min().unwrap_or(0),
        land.iter().map(|&i| g.rain[i]).max().unwrap_or(0),
        land.iter().map(|&i| u32::from(g.rain[i])).sum::<u32>() / land.len().max(1) as u32,
        land.iter().map(|&i| g.flow[i]).max().unwrap_or(0)
    );
    print!("rock at the surface (land):");
    for r in ROCKS {
        let n = land.iter().filter(|&&i| g.top(i) == r).count();
        if n > 0 {
            print!(" {} {:.1}%", r.name(), pct(n, land.len()));
        }
    }
    println!();
    print!("rock anywhere in the beds (cells holding any):");
    for r in ROCKS {
        let n = (0..N).filter(|&i| g.cols[i].iter().any(|u| u.rock == r)).count();
        if n > 0 {
            print!(" {} {:.1}%", r.name(), pct(n, N));
        }
    }
    println!();
    println!(
        "beds: thickest cover {} m, mean {} m, most beds in one column {}; stripped most {} m; squeeze most {} m",
        g.cover.iter().max().copied().unwrap_or(0),
        g.cover.iter().map(|v| i64::from(*v)).sum::<i64>() / N as i64,
        g.cols.iter().map(|c| c.len()).max().unwrap_or(0),
        g.stripped.iter().max().copied().unwrap_or(0),
        g.squeeze.iter().max().copied().unwrap_or(0)
    );
    print!("grade:");
    for k in 0..4u8 {
        print!(" {k}: {:.1}%", pct((0..N).filter(|&i| g.grade(i) == k).count(), N));
    }
    println!();
    print!("provinces:");
    for p in PROVINCES {
        print!(" {} {:.1}%", p.short(), pct(g.province.iter().filter(|q| **q == p).count(), N));
    }
    println!();
    println!(
        "granite bodies {} ({} under volcanoes), vents {}, falls {}, pipes {:?}",
        g.plutons.len(),
        g.plutons.iter().filter(|p| p.arc).count(),
        g.vents.len(),
        g.craters.len(),
        g.pipes
    );
    for c in CRITICALS {
        for l in g.lodes_of(c) {
            let i = at(l.tile.0, l.tile.1);
            println!(
                "  {} at {:?}: {} ({:?}, {} m up, {})",
                c.name(),
                l.tile,
                l.how,
                g.water[i],
                g.height(i) - g.sea,
                g.top(i).name()
            );
        }
    }
    for s in &g.gems {
        let i = at(s.tile.0, s.tile.1);
        println!("  {} at {:?} ({:?}, {})", s.gem.name(), s.tile, g.water[i], g.top(i).name());
    }
    // What a shaft sunk at the home cave passes through, top down.
    let home = world_physics::HOME_TILE;
    let hi = at(home.0, home.1);
    println!("under the home cave at {home:?} ({} m up, {:?}):", g.height(hi) - g.sea, g.province[hi]);
    let mut deep = 0;
    for u in g.cols[hi].iter().rev() {
        println!(
            "  {:>5} m to {:>5} m  {:<10} laid in epoch {:>2}  ({})",
            deep,
            deep + u.thick,
            u.rock.name(),
            u.age + 1,
            u.rock.made()
        );
        deep += u.thick;
    }
    let mut last = None;
    for d in (deep + 1..deep + 4000).step_by(50) {
        let r = g.rock_under(home.0, home.1, d);
        if last != Some(r) {
            println!("  {:>5} m on          {:<10} basement", d, r.name());
            last = Some(r);
        }
    }

    draw(&g, &out)
}

pub(super) fn draw(g: &Geology, out: &str) -> Result<(), String> {
    let seed = g.seed;
    // The sheet.
    const GAP: i32 = 30;
    const SKY: i32 = 250;
    const TOP: i32 = 96 + SKY;
    let sec_tall = 430;
    let sheet_w = GAP + 3 * (PW + GAP);
    let sheet_h = TOP + 2 * (PH + GAP + 26) + 2 * (sec_tall + GAP + 30) + 110;
    let mut sheet = Sheet::new(sheet_w, sheet_h);
    sheet.text(GAP, 26, &format!("THE REALM'S GEOLOGY  -  SEED {seed}"), 4, WORD);
    sheet.text(
        GAP,
        64,
        "FROM A CLOUD OF GAS TO THE GROUND UNDER THE KEEP. NOTHING PLACED BY HAND.",
        2,
        FAINT,
    );
    // The sky it was born under, and the will.
    sheet.text(GAP, 104, "THE SKY: THE STAR, ITS WORLDS BY DISTANCE, AND THE REALM'S OWN", 2, WORD);
    sky_chart(&mut sheet, &g.sky, &g.sky.bodies, Some(g.sky.home.index), GAP + 26, 130, 900, 190);
    for (row, (ink, words)) in sky_words(&g.sky, &g).iter().enumerate() {
        sheet.text(GAP + 990, 104 + row as i32 * 20, words, 2, *ink);
    }
    let col = |k: i32| GAP + k * (PW + GAP);
    let row = |k: i32| TOP + 26 + k * (PH + GAP + 26);

    // 1. Plates and seams.
    let (ox, oy) = (col(0), row(0));
    panel(&mut sheet, ox, oy, "1  PLATES AND THEIR SEAMS", |x, y| {
        let i = at(x, y);
        let k = usize::from(g.tect.plate[i]);
        let base = match g.tect.plates[k].crust {
            Crust::Craton => [74, 62, 52],
            Crust::Terrane => [52, 60, 50],
            Crust::Ocean => [24, 38, 54],
        };
        lit(base, 232 + (k as i32 % 3) * 24)
    });
    for s in &g.tect.seams {
        for i in 0..N {
            if s.far[i] != 0 {
                continue;
            }
            let (x, y) = xy(i);
            let c = match s.regime[1] {
                Regime::Converge => [196, 85, 63],
                Regime::Diverge => [79, 143, 192],
                Regime::Slide => [201, 176, 74],
                Regime::Quiet => [92, 90, 86],
            };
            sheet.rect(ox + x * S, oy + y * S, S, S, c);
            if s.regime[0] != s.regime[1] && (x + y) % 4 == 0 {
                let old = match s.regime[0] {
                    Regime::Converge => [120, 52, 40],
                    Regime::Diverge => [44, 80, 112],
                    Regime::Slide => [120, 104, 44],
                    Regime::Quiet => [60, 58, 56],
                };
                sheet.rect(ox + x * S, oy + y * S, S, S, old);
            }
        }
    }
    for p in &g.tect.plates {
        let a = (ox + p.at.0 * S, oy + p.at.1 * S);
        let b = (a.0 + p.drift[1].0 * 12, a.1 + p.drift[1].1 * 12);
        sheet.line(a, b, WORD);
        sheet.rect(a.0 - 2, a.1 - 2, 5, 5, WORD);
        let word = match p.crust {
            Crust::Craton => "SHIELD",
            Crust::Terrane => "LAND",
            Crust::Ocean => "SEA FLOOR",
        };
        sheet.text(a.0 + 8, a.1 + 6, word, 1, FAINT);
    }
    for s in &g.tect.sags {
        for a in 0..48 {
            if a % 2 == 0 {
                let t = a as f32 * std::f32::consts::TAU / 48.0;
                sheet.set(
                    ox + s.at.0 * S + (t.cos() * (s.reach * S) as f32) as i32,
                    oy + s.at.1 * S + (t.sin() * (s.reach * S) as f32) as i32,
                    FAINT,
                );
            }
        }
    }
    for p in &g.plutons {
        sheet.ring(ox + p.at.0 * S, oy + p.at.1 * S, p.reach * S, [192, 138, 138]);
    }
    for v in &g.vents {
        let c = if v.rift { [140, 110, 190] } else { [220, 150, 70] };
        let (x, y) = (ox + v.at.0 * S, oy + v.at.1 * S);
        for d in 0..5 {
            sheet.rect(x - d, y - 4 + d * 2, d * 2 + 1, 2, c);
        }
    }
    for c in &g.craters {
        sheet.ring(ox + c.at.0 * S, oy + c.at.1 * S, c.reach * S, [200, 200, 190]);
        sheet.ring(ox + c.at.0 * S, oy + c.at.1 * S, 2, [200, 200, 190]);
    }

    // 2. The land today.
    let (ox, oy) = (col(1), row(0));
    panel(&mut sheet, ox, oy, "2  THE LAND TODAY", |x, y| land_paint(g, x, y));
    for py in 0..PH {
        for px in 0..PW {
            sheet.set(ox + px, oy + py, land_fine(g, (px as f32 + 0.5) / S as f32, (py as f32 + 0.5) / S as f32));
        }
    }
    rivers_fine(&mut sheet, g, ox, oy, S);

    // 3. Bedrock.
    let (ox, oy) = (col(2), row(0));
    panel(&mut sheet, ox, oy, "3  THE ROCK AT THE SURFACE", |x, y| rock_paint(g, x, y));
    coast(&mut sheet, g, ox, oy, PAPER);

    // 4. Rain.
    let (ox, oy) = (col(0), row(1));
    panel(&mut sheet, ox, oy, "4  RAIN, AND THE WIND THAT BRINGS IT", |x, y| {
        let i = at(x, y);
        if g.water[i] == Water::Sea {
            return SEA_DEEP;
        }
        let r = i32::from(g.rain[i]);
        let c = if r < 12 {
            mix([150, 120, 84], [136, 128, 92], r * 256 / 12)
        } else if r < 28 {
            mix([136, 128, 92], [84, 118, 88], (r - 12) * 256 / 16)
        } else {
            mix([84, 118, 88], [52, 96, 116], ((r - 28) * 256 / 60).min(256))
        };
        lit(c, (shade(g, x, y) + 512) / 3)
    });
    {
        let (dx, dy) = [(1, 0), (-1, 0), (0, 1), (0, -1)][usize::from(g.wind)];
        for k in 0..5 {
            let (cx, cy) = (ox + PW / 2 + dy * (k - 2) * 90 - dx * 40, oy + PH / 2 + dx * (k - 2) * 90 - dy * 40);
            let tip = (cx + dx * 80, cy + dy * 80);
            sheet.line((cx, cy), tip, WORD);
            sheet.line(tip, (tip.0 - dx * 10 + dy * 6, tip.1 - dy * 10 + dx * 6), WORD);
            sheet.line(tip, (tip.0 - dx * 10 - dy * 6, tip.1 - dy * 10 - dx * 6), WORD);
        }
    }
    coast(&mut sheet, g, ox, oy, PAPER);

    // 5. Buried beds.
    let (ox, oy) = (col(1), row(1));
    panel(&mut sheet, ox, oy, "5  WHAT LIES BURIED: COAL, SALT, LIMESTONE, IRON", |x, y| {
        buried_paint(g, x, y)
    });
    coast(&mut sheet, g, ox, oy, PAPER);

    // 6. Provinces, lodes and gems.
    let (ox, oy) = (col(2), row(1));
    panel(&mut sheet, ox, oy, "6  PROVINCES, LODES AND GEMS", |x, y| {
        let i = at(x, y);
        let c = lit(province_ink(g.province[i]), 150);
        if g.water[i] == Water::Sea { mix(c, SEA_DEEP, 170) } else { c }
    });
    coast(&mut sheet, g, ox, oy, PAPER);
    for s in &g.gems {
        let (x, y) = (ox + s.tile.0 * S + 1, oy + s.tile.1 * S + 1);
        sheet.rect(x - 3, y - 3, 7, 7, PAPER);
        sheet.rect(x - 2, y - 2, 5, 5, gem_ink(s.gem));
    }
    for l in &g.lodes {
        mark(
            &mut sheet,
            ox + l.tile.0 * S + 1,
            oy + l.tile.1 * S + 1,
            critical_mark(l.what),
            [232, 226, 210],
        );
    }
    // The Keep, for bearings, on every map.
    for (k, r) in [(0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (2, 1)] {
        let (x, y) = (col(k) + 133 * S, row(r) + 81 * S);
        sheet.frame(x - 5, y - 5, 11, 11, [232, 226, 210]);
    }

    // The cuts.
    let sy = row(2);
    let we: Vec<(i32, i32)> = (0..W).map(|x| (x, 81)).collect();
    section(
        &mut sheet,
        g,
        GAP,
        sy,
        sec_tall,
        &we,
        "A CUT WEST TO EAST THROUGH THE KEEP  (12 M TO A ROW, HEIGHTS FROM TODAY'S SEA)",
    );
    let ns: Vec<(i32, i32)> = (0..H).map(|y| (133, y)).collect();
    let sy2 = sy + sec_tall + GAP + 30;
    section(&mut sheet, g, GAP, sy2, sec_tall, &ns, "A CUT NORTH TO SOUTH THROUGH THE KEEP");

    // The key.
    let kx = GAP + H * 9 + 70;
    sheet.text(kx, sy2 - 22, "ROCKS", 2, WORD);
    for (k, r) in ROCKS.iter().enumerate() {
        let (x, y) = (kx + (k as i32 / 9) * 250, sy2 + 8 + (k as i32 % 9) * 22);
        sheet.rect(x, y, 22, 14, rock_ink(*r));
        sheet.frame(x, y, 22, 14, FRAME);
        sheet.text(x + 30, y, r.name(), 2, FAINT);
    }
    let ky = sy2 + 8 + 9 * 22 + 16;
    sheet.text(kx, ky, "PROVINCES", 2, WORD);
    for (k, p) in PROVINCES.iter().enumerate() {
        let (x, y) = (kx + (k as i32 / 4) * 250, ky + 24 + (k as i32 % 4) * 22);
        sheet.rect(x, y, 22, 14, lit(province_ink(*p), 150));
        sheet.frame(x, y, 22, 14, FRAME);
        sheet.text(x + 30, y, p.short(), 2, FAINT);
    }
    let ky = ky + 24 + 4 * 22 + 16;
    sheet.text(kx, ky, "GEMS", 2, WORD);
    for (k, gem) in GEMS.iter().enumerate() {
        let (x, y) = (kx + (k as i32 / 3) * 250, ky + 24 + (k as i32 % 3) * 22);
        sheet.rect(x + 6, y + 2, 10, 10, gem_ink(*gem));
        sheet.text(x + 30, y, gem.name(), 2, FAINT);
    }
    let ky = ky + 24 + 3 * 22 + 16;
    sheet.text(kx, ky, "LODES", 2, WORD);
    for (k, c) in CRITICALS.iter().enumerate() {
        let (x, y) = (kx + (k as i32 / 3) * 250, ky + 24 + (k as i32 % 3) * 22);
        sheet.text(x, y, &format!("{} {}", critical_mark(*c), c.name()), 2, FAINT);
    }
    let _ = EPOCHS;

    png(out, sheet.w as u32, sheet.h as u32, &sheet.px)?;
    eprintln!("wrote {out} ({}x{})", sheet.w, sheet.h);
    Ok(())
}
