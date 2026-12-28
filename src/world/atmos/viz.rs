//! Looking at the weather without a renderer: PNG pictures (written here, stored
//! deflate: no dependencies) of the cloud, rain, wind and temperature over the map, and
//! a cross-section of the cloud through the air. For checking the model, not for show.

use super::sim::Atmos;
use super::surface::Kind;
use std::io::Write;

pub struct Image {
    pub w: usize,
    pub h: usize,
    pub px: Vec<[u8; 3]>,
}

impl Image {
    pub fn new(w: usize, h: usize, fill: [u8; 3]) -> Image {
        Image { w, h, px: vec![fill; w * h] }
    }

    pub fn put(&mut self, x: usize, y: usize, c: [u8; 3]) {
        if x < self.w && y < self.h {
            self.px[y * self.w + x] = c;
        }
    }

    pub fn get(&self, x: usize, y: usize) -> [u8; 3] {
        self.px[y * self.w + x]
    }

    /// Copy `src` into this image with its top-left at (x0, y0).
    pub fn blit(&mut self, src: &Image, x0: usize, y0: usize) {
        for y in 0..src.h {
            for x in 0..src.w {
                self.put(x0 + x, y0 + y, src.get(x, y));
            }
        }
    }

    /// A line by Bresenham.
    pub fn line(&mut self, x0: i32, y0: i32, x1: i32, y1: i32, c: [u8; 3]) {
        let (dx, dy) = ((x1 - x0).abs(), -(y1 - y0).abs());
        let (sx, sy) = (if x0 < x1 { 1 } else { -1 }, if y0 < y1 { 1 } else { -1 });
        let (mut x, mut y, mut e) = (x0, y0, dx + dy);
        loop {
            if x >= 0 && y >= 0 {
                self.put(x as usize, y as usize, c);
            }
            if x == x1 && y == y1 {
                break;
            }
            let e2 = 2 * e;
            if e2 >= dy {
                e += dy;
                x += sx;
            }
            if e2 <= dx {
                e += dx;
                y += sy;
            }
        }
    }

    pub fn png(&self) -> Vec<u8> {
        let mut raw = Vec::with_capacity((self.w * 3 + 1) * self.h);
        for y in 0..self.h {
            raw.push(0u8);
            for x in 0..self.w {
                raw.extend_from_slice(&self.px[y * self.w + x]);
            }
        }
        png_bytes(self.w as u32, self.h as u32, &raw)
    }

    pub fn save(&self, path: &str) -> std::io::Result<()> {
        if let Some(d) = std::path::Path::new(path).parent() {
            std::fs::create_dir_all(d)?;
        }
        std::fs::File::create(path)?.write_all(&self.png())
    }
}

fn crc32(data: &[u8]) -> u32 {
    let mut table = [0u32; 256];
    for n in 0..256u32 {
        let mut c = n;
        for _ in 0..8 {
            c = if c & 1 != 0 { 0xedb8_8320 ^ (c >> 1) } else { c >> 1 };
        }
        table[n as usize] = c;
    }
    let mut c = 0xffff_ffffu32;
    for &b in data {
        c = table[((c ^ u32::from(b)) & 0xff) as usize] ^ (c >> 8);
    }
    c ^ 0xffff_ffff
}

fn adler32(data: &[u8]) -> u32 {
    let (mut a, mut b) = (1u32, 0u32);
    for &d in data {
        a = (a + u32::from(d)) % 65521;
        b = (b + a) % 65521;
    }
    (b << 16) | a
}

/// A PNG of 8-bit RGB scanlines (each led by a filter byte), zlib "stored" blocks.
pub fn png_bytes(w: u32, h: u32, raw: &[u8]) -> Vec<u8> {
    let mut out = vec![0x89, b'P', b'N', b'G', 0x0d, 0x0a, 0x1a, 0x0a];
    let chunk = |out: &mut Vec<u8>, kind: &[u8; 4], data: &[u8]| {
        out.extend_from_slice(&(data.len() as u32).to_be_bytes());
        let mut body = kind.to_vec();
        body.extend_from_slice(data);
        out.extend_from_slice(&body);
        out.extend_from_slice(&crc32(&body).to_be_bytes());
    };
    let mut ihdr = Vec::new();
    ihdr.extend_from_slice(&w.to_be_bytes());
    ihdr.extend_from_slice(&h.to_be_bytes());
    ihdr.extend_from_slice(&[8, 2, 0, 0, 0]);
    chunk(&mut out, b"IHDR", &ihdr);
    let mut z = vec![0x78, 0x01];
    let mut i = 0;
    while i < raw.len() {
        let n = (raw.len() - i).min(65535);
        let last = i + n == raw.len();
        z.push(u8::from(last));
        z.extend_from_slice(&(n as u16).to_le_bytes());
        z.extend_from_slice(&(!(n as u16)).to_le_bytes());
        z.extend_from_slice(&raw[i..i + n]);
        i += n;
    }
    if raw.is_empty() {
        z.extend_from_slice(&[1, 0, 0, 0xff, 0xff]);
    }
    z.extend_from_slice(&adler32(raw).to_be_bytes());
    chunk(&mut out, b"IDAT", &z);
    chunk(&mut out, b"IEND", &[]);
    out
}

fn lerp(a: [f64; 3], b: [f64; 3], t: f64) -> [f64; 3] {
    let t = t.clamp(0.0, 1.0);
    [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t]
}

/// A linear value (0..1) as an sRGB byte (the sRGB transfer function; judgment: the standard form, not read here).
fn srgb(v: f64) -> f64 {
    let v = v.clamp(0.0, 1.0);
    255.0 * if v <= 0.003_130_8 { 12.92 * v } else { 1.055 * v.powf(1.0 / 2.4) - 0.055 }
}

fn rgb(c: [f64; 3]) -> [u8; 3] {
    [c[0].clamp(0.0, 255.0) as u8, c[1].clamp(0.0, 255.0) as u8, c[2].clamp(0.0, 255.0) as u8]
}

/// A colour ramp through stops (position 0..1, rgb).
fn ramp(stops: &[(f64, [f64; 3])], t: f64) -> [f64; 3] {
    let t = t.clamp(0.0, 1.0);
    for w in stops.windows(2) {
        if t <= w[1].0 {
            return lerp(w[0].1, w[1].1, (t - w[0].0) / (w[1].0 - w[0].0).max(1e-9));
        }
    }
    stops[stops.len() - 1].1
}

impl Atmos {
    /// Terrain colour of a map column (i, j from the south), hill-shaded.
    pub fn ground_colour(&self, i: usize, j: usize) -> [f64; 3] {
        let c = self.col(i, j);
        let nx = self.nx();
        let h = self.s.height[c];
        let at = |di: i32, dj: i32| -> f64 {
            let ii = (i as i32 + di).clamp(0, self.spec.nx as i32 - 1) as usize;
            let jj = (j as i32 + dj).clamp(0, self.spec.ny as i32 - 1) as usize;
            self.s.height[self.col(ii, jj)]
        };
        // light from the north-west: slope toward the south-east is bright
        let slope = (at(-1, 0) - at(1, 0) + at(0, 1) - at(0, -1)) / (2.0 * self.spec.dx);
        let shade = (1.0 + 2.2 * slope).clamp(0.45, 1.4);
        let _ = nx;
        // the land is its bare rock and regolith (`Surface::rgb`, linear albedo, shown in sRGB): the world is lifeless, nothing on it is green
        let base = match self.s.kind[c] {
            Kind::Sea => [20.0, 58.0, 96.0],
            Kind::Lake => [40.0, 90.0, 130.0],
            Kind::Land => {
                let a = self.s.rgb[c];
                let _ = h;
                [srgb(a[0]), srgb(a[1]), srgb(a[2])]
            }
        };
        let sc = if self.s.kind[c] == Kind::Land { shade } else { 1.0 };
        let mut col = [base[0] * sc, base[1] * sc, base[2] * sc];
        if self.s.swe[c] > 2.0 {
            col = lerp(col, [240.0, 242.0, 250.0], (self.s.swe[c] / 40.0).min(1.0));
        }
        col
    }

    /// Cloud water path of a column, kg/m2: liquid and ice, and their optical depth.
    pub fn cloud_path(&self, c: usize) -> (f64, f64, f64) {
        let nc = self.m.grid.nc;
        let r = &self.m.grid.reference;
        let (mut lwp, mut iwp, mut tau) = (0.0, 0.0, 0.0);
        for k in self.m.grid.kg[c]..self.m.grid.nz {
            let mass = r.rho[k] * self.m.grid.a[k * nc + c];
            lwp += mass * (self.m.ql[k * nc + c] + self.m.qw[k * nc + c]);
            iwp += mass * (self.m.qi[k * nc + c] + self.m.qa[k * nc + c]);
        }
        tau += self.rad.ext_l * lwp + self.rad.ext_i * iwp;
        (lwp, iwp, tau)
    }

    /// The map seen from above: ground, then cloud by its optical depth, then rain and snow tints. Rows north at the top.
    pub fn picture_cloud(&self, scale: usize, rain: bool) -> Image {
        let (nx, ny) = (self.spec.nx, self.spec.ny);
        let mut img = Image::new(nx * scale, ny * scale, [0, 0, 0]);
        for j in 0..ny {
            for i in 0..nx {
                let c = self.col(i, j);
                let mut col = self.ground_colour(i, j);
                let (_, _, tau) = self.cloud_path(c);
                if rain {
                    let (rr, ss) = (self.rain_rate[c] * 3600.0, self.snow_rate[c] * 3600.0);
                    if rr > 0.05 {
                        col = lerp(col, [30.0, 70.0, 200.0], (rr / 8.0).sqrt().min(0.9));
                    }
                    if ss > 0.05 {
                        col = lerp(col, [250.0, 240.0, 255.0], (ss / 4.0).sqrt().min(0.9));
                    }
                }
                let a = 1.0 - (-tau / 3.0).exp();
                let bright = 255.0 - 90.0 * (1.0 - (-tau / 25.0).exp());
                let cl = [bright, bright, bright + 4.0];
                col = lerp(col, cl, a);
                let py = ny - 1 - j;
                for sy in 0..scale {
                    for sx in 0..scale {
                        img.put(i * scale + sx, py * scale + sy, rgb(col));
                    }
                }
            }
        }
        img
    }

    /// Wind at the lowest layer: speed as colour, with a tick for direction every few columns.
    pub fn picture_wind(&self, scale: usize, layer: usize) -> Image {
        let (nx, ny) = (self.spec.nx, self.spec.ny);
        let mut img = Image::new(nx * scale, ny * scale, [0, 0, 0]);
        let nc = self.m.grid.nc;
        let mut uv = vec![(0.0, 0.0); nx * ny];
        for j in 0..ny {
            for i in 0..nx {
                let c = self.col(i, j);
                let k = layer.max(self.m.grid.kg[c]);
                let (w, s) = (self.m.grid.iw[c] as usize, self.m.grid.is_[c] as usize);
                let u = 0.5 * (self.m.u[k * nc + c] + self.m.u[k * nc + w]);
                let v = 0.5 * (self.m.v[k * nc + c] + self.m.v[k * nc + s]);
                uv[j * nx + i] = (u, v);
                let sp = (u * u + v * v).sqrt();
                let col = ramp(&[(0.0, [30.0, 30.0, 60.0]), (0.25, [40.0, 100.0, 160.0]), (0.5, [90.0, 190.0, 120.0]), (0.75, [240.0, 220.0, 80.0]), (1.0, [240.0, 70.0, 50.0])], sp / 24.0);
                let py = ny - 1 - j;
                for sy in 0..scale {
                    for sx in 0..scale {
                        img.put(i * scale + sx, py * scale + sy, rgb(col));
                    }
                }
            }
        }
        let step = (6 / scale.max(1)).max(3);
        for j in (step / 2..ny).step_by(step) {
            for i in (step / 2..nx).step_by(step) {
                let (u, v) = uv[j * nx + i];
                let sp = (u * u + v * v).sqrt().max(1e-6);
                let len = (sp / 24.0 * 2.2 * step as f64 * scale as f64).min(2.0 * step as f64 * scale as f64);
                let (cx, cy) = ((i * scale + scale / 2) as f64, ((ny - 1 - j) * scale + scale / 2) as f64);
                img.line(cx as i32, cy as i32, (cx + u / sp * len) as i32, (cy - v / sp * len) as i32, [255, 255, 255]);
            }
        }
        img
    }

    /// Temperature of the air at the lowest layer: blue-white-red over `range` kelvin about `centre`.
    pub fn picture_temperature(&self, scale: usize, centre: f64, range: f64) -> Image {
        let (nx, ny) = (self.spec.nx, self.spec.ny);
        let mut img = Image::new(nx * scale, ny * scale, [0, 0, 0]);
        let nc = self.m.grid.nc;
        for j in 0..ny {
            for i in 0..nx {
                let c = self.col(i, j);
                let t = self.m.t[self.m.grid.kg[c] * nc + c];
                let col = ramp(&[(0.0, [40.0, 60.0, 200.0]), (0.5, [235.0, 235.0, 235.0]), (1.0, [210.0, 40.0, 30.0])], (t - centre) / range + 0.5);
                let py = ny - 1 - j;
                for sy in 0..scale {
                    for sx in 0..scale {
                        img.put(i * scale + sx, py * scale + sy, rgb(col));
                    }
                }
            }
        }
        img
    }

    /// A west-east section of the air along row `j` (from the south) up to `top` m: cloud and rain over a sky gradient, the ground in brown,
    /// the winds' vertical motion as small ticks. `px_per_col` wide, `px_per_km` tall.
    pub fn picture_section(&self, j: usize, top: f64, px_per_col: usize, px_per_km: usize) -> Image {
        let nx = self.spec.nx;
        let h = (top / 1000.0 * px_per_km as f64) as usize;
        let mut img = Image::new(nx * px_per_col, h, [0, 0, 0]);
        let nc = self.m.grid.nc;
        let r = &self.m.grid.reference;
        for i in 0..nx {
            let c = self.col(i, j);
            for py in 0..h {
                let z = (h - 1 - py) as f64 / px_per_km as f64 * 1000.0 + 0.5 * 1000.0 / px_per_km as f64;
                let sky = lerp([150.0, 190.0, 235.0], [40.0, 70.0, 140.0], z / top);
                let mut col = sky;
                let ground = self.s.height[c];
                if z < ground {
                    col = [92.0, 70.0, 50.0];
                } else if self.s.kind[c] == Kind::Sea && z < 30.0 {
                    col = [20.0, 58.0, 96.0];
                } else {
                    // the layer this height falls in
                    let mut k = self.m.grid.nz - 1;
                    for kk in 0..self.m.grid.nz {
                        if z < r.zf[kk + 1] {
                            k = kk;
                            break;
                        }
                    }
                    let idx = k * nc + c;
                    let rho = r.rho[k];
                    let (ql, qi) = (self.m.ql[idx] + self.m.qw[idx], self.m.qi[idx] + self.m.qa[idx]);
                    // extinction per metre: the cloud's optical depth over a 1000 m
                    let ext = rho * (self.rad.ext_l * ql + self.rad.ext_i * qi) * 1000.0;
                    let a = 1.0 - (-ext / 2.0).exp();
                    let bright = 255.0 - 70.0 * (1.0 - (-ext / 12.0).exp());
                    col = lerp(col, [bright, bright, bright + 4.0], a);
                    let pr = rho * (self.m.qr[idx] + self.m.qrc[idx] + 0.5 * (self.m.qs[idx] + self.m.qsc[idx])) * 1000.0;
                    if pr > 0.0 {
                        let a2 = (pr / 1.5).min(0.7);
                        col = lerp(col, [40.0, 70.0, 200.0], a2);
                    }
                }
                for sx in 0..px_per_col {
                    img.put(i * px_per_col + sx, py, rgb(col));
                }
            }
        }
        img
    }
}

// ---- a tiny font and the panels of the day's film ----

/// 3x5 glyphs for the digits, the colon and the dot: each row three bits.
fn glyph(c: char) -> [u8; 5] {
    match c {
        '0' => [7, 5, 5, 5, 7],
        '1' => [2, 6, 2, 2, 7],
        '2' => [7, 1, 7, 4, 7],
        '3' => [7, 1, 7, 1, 7],
        '4' => [5, 5, 7, 1, 1],
        '5' => [7, 4, 7, 1, 7],
        '6' => [7, 4, 7, 5, 7],
        '7' => [7, 1, 1, 1, 1],
        '8' => [7, 5, 7, 5, 7],
        '9' => [7, 5, 7, 1, 7],
        ':' => [0, 2, 0, 2, 0],
        '.' => [0, 0, 0, 0, 2],
        '-' => [0, 0, 7, 0, 0],
        _ => [0, 0, 0, 0, 0],
    }
}

impl Image {
    pub fn text(&mut self, s: &str, x0: usize, y0: usize, scale: usize, col: [u8; 3]) {
        let mut x = x0;
        for ch in s.chars() {
            let g = glyph(ch);
            for (row, bits) in g.iter().enumerate() {
                for bit in 0..3 {
                    if bits & (4 >> bit) != 0 {
                        for sy in 0..scale {
                            for sx in 0..scale {
                                self.put(x + bit * scale + sx, y0 + row * scale + sy, col);
                            }
                        }
                    }
                }
            }
            x += 4 * scale;
        }
    }
}

impl Atmos {
    /// One frame of the film: the cloud and rain from above, the wind, the air's warmth, and a west-east section of the cloud through the
    /// map's middle row, with the world's hour of the day written on it and a bar for how far through the day.
    pub fn film_frame(&self, scale: usize) -> Image {
        let a = self.picture_cloud(scale, true);
        let b = self.picture_wind(scale, 1);
        let c = self.picture_temperature(scale, self.world.t_surface - 3.0, 14.0);
        let sec = self.picture_section(self.spec.ny / 2, 11_000.0, scale, 8 * scale / 3 * 3 / 2);
        let gap = 4;
        let w = a.w + b.w + c.w + 2 * gap;
        let h = a.h + gap + sec.h + 12;
        let mut img = Image::new(w, h, [10, 10, 14]);
        img.blit(&a, 0, 0);
        img.blit(&b, a.w + gap, 0);
        img.blit(&c, a.w + b.w + 2 * gap, 0);
        // the section stretched to the whole width
        for y in 0..sec.h {
            for x in 0..w {
                let sx = x * sec.w / w;
                img.put(x, a.h + gap + y, sec.get(sx, y));
            }
        }
        let day = self.world.sun.day_s;
        let hours = (self.time / day).fract() * self.world.sun.day_s / 3600.0;
        let (hh, mm) = (hours.floor() as usize, ((hours.fract()) * 60.0) as usize);
        img.text(&format!("{hh:02}:{mm:02}"), 6, 6, 2, [255, 255, 255]);
        let days = (self.time / day).floor() as usize;
        img.text(&format!("{days}"), w - 6 * 4 - 4, 6, 2, [255, 255, 255]);
        let bar_y = h - 8;
        let frac = (self.time / day).fract();
        for x in 0..w {
            let on = (x as f64 / w as f64) < frac;
            for y in 0..4 {
                img.put(x, bar_y + y, if on { [240, 200, 80] } else { [40, 40, 50] });
            }
        }
        img
    }
}
