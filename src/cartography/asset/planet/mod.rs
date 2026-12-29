//! Whole-planet exports share an orientation, a centre and a sea radius of
//! one viewer unit. Physical data stays in metres in the maps and manifests.
mod orbit;
mod paint;
mod region;
mod volume;

use super::{Result, Tile, mesh::Buffer, vox};
use serde_json::{Value, json};
use std::{fs, path::Path};
use world_physics::world::{
    chem::oxide::{OXES, Ox},
    cosmos::{Cosmos, Disc},
    globe::{self, Kind, Margin, V3, lat_lon, par_map},
    voxel::{self, AIR, SEA},
    voxel_planet::{Planet, Spec, Where},
};

const WIDTH: usize = 1024;
const HEIGHT: usize = WIDTH / 2;
const RELIEF: f64 = 24.;
// The cube-sphere cell address is an unsigned 16-bit sample in cells.r16.
pub(super) const MAX_FACE: usize = 96;
const _: () = assert!(6 * MAX_FACE * MAX_FACE <= u16::MAX as usize + 1);
type Rgb = [u8; 3];

fn direction(u: f64, v: f64) -> V3 {
    // Return exactly identical directions at both sides of the seam and
    // at every duplicate pole, even before conversion to single precision.
    if v == 0. {
        return [0., 0., 1.];
    }
    if v == 1. {
        return [0., 0., -1.];
    }
    let lon = (u.rem_euclid(1.) - 0.5) * std::f64::consts::TAU;
    let lat = (0.5 - v) * std::f64::consts::PI;
    let r = libm::cos(lat);
    [r * libm::cos(lon), r * libm::sin(lon), libm::sin(lat)]
}

fn gltf([x, y, z]: V3) -> V3 {
    [y, z, x]
}

#[derive(Clone, Copy)]
struct Sample {
    ground: f64,
    water: f64,
    mask: u8,
}
impl Sample {
    fn at(p: &Planet, d: V3) -> Self {
        if let Where::Realm(mx, my) = p.where_is(d) {
            let c = p.realm.column(mx, my, false);
            return Self {
                ground: c.ground,
                water: c.water_top,
                mask: if c.water_top <= c.ground {
                    0
                } else if c.water_mat == SEA {
                    255
                } else {
                    128
                },
            };
        }
        let ground = p.ground_m(d);
        Self {
            ground,
            water: 0.,
            mask: if ground < 0. { 255 } else { 0 },
        }
    }
    fn radius(self, r: f64) -> f64 {
        let z = if self.mask == 0 {
            self.ground
        } else {
            self.water
        };
        1. + (RELIEF * z / r).clamp(-0.08, 0.08)
    }
}

fn png(
    w: usize,
    h: usize,
    color: png::ColorType,
    depth: png::BitDepth,
    data: &[u8],
) -> Result<Vec<u8>> {
    let mut bytes = Vec::new();
    let mut enc = png::Encoder::new(&mut bytes, w as u32, h as u32);
    enc.set_color(color);
    enc.set_depth(depth);
    let mut writer = enc.write_header()?;
    writer.write_image_data(data)?;
    writer.finish()?;
    Ok(bytes)
}

fn maps(dir: &Path, p: &Planet, warmth_k: f64) -> Result<Value> {
    let pixels = par_map(WIDTH * HEIGHT, |i| {
        let (x, y) = (i % WIDTH, i / WIDTH);
        let d = direction(
            (x as f64 + 0.5) / WIDTH as f64,
            (y as f64 + 0.5) / HEIGHT as f64,
        );
        let sample = Sample::at(p, d);
        let tint = paint::tint(p, d, sample, warmth_k);
        (sample, tint.rgb(), p.globe.grid.cell_of(d) as u16)
    });
    let low = pixels
        .iter()
        .map(|v| v.0.ground)
        .fold(f64::INFINITY, f64::min)
        .floor();
    let high = pixels
        .iter()
        .map(|v| v.0.ground)
        .fold(f64::NEG_INFINITY, f64::max)
        .ceil();
    let range = (high - low).max(1.);
    let mut base = Vec::new();
    let mut rough = Vec::new();
    let mut mask = Vec::new();
    let mut heights = Vec::new();
    let mut cells = Vec::new();
    let mut area = 0.;
    let mut wet = 0.;
    for (i, (s, rgb, cell)) in pixels.into_iter().enumerate() {
        base.extend(rgb);
        rough.extend([255, if s.mask == 0 { 224 } else { 72 }, 0]);
        mask.push(s.mask);
        heights.push(((s.ground - low) / range * 65535.).round() as u16);
        cells.push(cell);
        let weight = libm::sin(std::f64::consts::PI * ((i / WIDTH) as f64 + 0.5) / HEIGHT as f64);
        area += weight;
        if s.mask != 0 {
            wet += weight
        }
    }
    use png::{
        BitDepth::{Eight, Sixteen},
        ColorType::{Grayscale, Rgb},
    };
    let color = png(WIDTH, HEIGHT, Rgb, Eight, &base)?;
    let mr = png(WIDTH, HEIGHT, Rgb, Eight, &rough)?;
    fs::write(dir.join("albedo.png"), &color)?;
    fs::write(dir.join("metallic-roughness.png"), &mr)?;
    fs::write(
        dir.join("water.png"),
        png(WIDTH, HEIGHT, Grayscale, Eight, &mask)?,
    )?;
    let be: Vec<u8> = heights.iter().flat_map(|q| q.to_be_bytes()).collect();
    fs::write(
        dir.join("height.png"),
        png(WIDTH, HEIGHT, Grayscale, Sixteen, &be)?,
    )?;
    for (file, words) in [("height.r16", heights), ("cells.r16", cells)] {
        let raw = words
            .into_iter()
            .flat_map(u16::to_le_bytes)
            .collect::<Vec<_>>();
        fs::write(dir.join(file), raw)?;
    }
    fs::write(dir.join("preview.png"), orbit::preview(p, &base, &mask)?)?;
    let (mesh, triangles) = orbit::model(p, &color, &mr);
    fs::write(dir.join("planet.glb"), mesh)?;
    Ok(
        json!({"projection":"equirectangular","width":WIDTH,"height":HEIGHT,
        "height_base_m":low,"height_range_m":range,"encoding":"uint16-le",
        "water_values":{"dry":0,"fresh":128,"sea":255},"water_area_fraction":wet/area,
        "mesh_triangles":triangles,"vertical_exaggeration":RELIEF,"max_radial_offset":0.08}),
    )
}

fn crust(p: &Planet) -> Value {
    // Store each plate cell only once. cells.r16 indexes these rows directly.
    let g = &p.globe;
    let heights = g.heights();
    let rows: Vec<_> = g
        .grid
        .centre
        .iter()
        .enumerate()
        .map(|(i, &d)| {
            let c = g.column(i);
            let q = g.parcel_at(d);
            let margin = match c.margin {
                Margin::Land => "land",
                Margin::Shelf => "shelf",
                Margin::Slope => "slope",
                Margin::Deep => "deep",
            };
            let kind = if c.kind == Kind::Ocean {
                "ocean"
            } else {
                "continent"
            };
            let (lat, lon) = lat_lon(d);
            json!([
                lat,
                lon,
                g.grid.sr[i],
                q.plate,
                q.id,
                kind,
                margin,
                heights[i],
                c.age_myr,
                c.floor_epoch,
                c.sed_m,
                c.sed_arc_share,
                c.crust_m,
                c.crust_arc_share,
                c.floor_m,
                c.beta
            ])
        })
        .collect();
    let chem = p.chem();
    let melts: Vec<_> = chem
        .morb
        .iter()
        .enumerate()
        .map(|(i, v)| {
            let mut ridge = v.0;
            ridge[Ox::H2O as usize] = chem.morb_h2o_wt[i];
            json!({"ridge":ridge,"arc":chem.arc[i].0})
        })
        .collect();
    json!({"format":"world-physics-crust-1","seed":g.seed,"face":g.grid.n,
        "fields":["latitude_deg","longitude_deg","area_sr","plate","parcel","kind","margin","ground_m",
            "age_myr","floor_epoch","sediment_m","sediment_arc_share","crust_m","crust_arc_share","floor_m","beta"],
        "rows":rows,"oxide_order":OXES.map(|ox|ox.name()),"melts_wt_pct":melts})
}

pub(super) fn export(dir: &Path, p: &Planet) -> Result<()> {
    fs::create_dir(dir)?;
    // Use the same disc as Planet::of_seed. The regional simulation has
    // its own sky and its own settings seal.
    let sky = Cosmos::of_with(p.globe.seed, Disc::Sossi2022);
    let home = &sky.home;
    let warmth = home.warmth as f64;
    region::save(dir, p)?;
    let texture = maps(dir, p, warmth)?;
    let grid = volume::save(dir, p, warmth)?;
    fs::write(dir.join("crust.json"), serde_json::to_vec(&crust(p))?)?;
    let g = &p.globe;
    let s = &p.realm.s;
    let (lat, lon) = lat_lon(p.realm_at);
    let (w, h) = Planet::map_m();
    let info = json!({
        "format":"world-physics-planet-1","seed":g.seed,"face":g.grid.n,
        "globe_version":globe::MODEL_VERSION,"facts":format!("{:016x}",g.facts.digest()),
        "radius_m":p.radius_m,"core_radius_m":p.core_m,"inner_core_radius_m":p.inner_core_m,
        "transition_depth_m":p.d400_m,"lower_mantle_depth_m":p.d670_m,
        "gravity_earth":home.gravity as f64/1000.,"warmth_k":home.warmth,
        "year_days":home.year,"day_hours":home.day,"tilt_deg":home.tilt,
        "glb_axes":["90E","north","0E"],"glb_radius":1.,
        "maps":texture,"voxels":grid,
        "realm":{"latitude_deg":lat,"longitude_deg":lon,"width_m":w,"height_m":h,
            "glb_centre":gltf(p.realm_at),"glb_north":gltf(p.north),"glb_east":gltf(p.east),
            "seal":format!("{:016x}",s.seal),"parcel":p.realm_parcel}
    });
    fs::write(dir.join("planet.json"), serde_json::to_vec_pretty(&info)?)?;
    fs::write(dir.join("LICENSE"), include_str!("../../../../LICENSE"))?;
    Ok(())
}

pub(crate) fn run(args: &[String]) -> Result<()> {
    if !(3..=4).contains(&args.len()) {
        return Err("usage: planet SEED NEW_DIRECTORY [FACE]".into());
    }
    let seed = args[1].parse()?;
    let face = args
        .get(3)
        .map(|s| s.parse::<usize>())
        .transpose()?
        .unwrap_or(32);
    if !(16..=MAX_FACE).contains(&face) {
        return Err("choose 16..96 cells per cube face edge".into());
    }
    let dir = Path::new(&args[2]);
    if dir.try_exists()? {
        return Err("choose a new output directory".into());
    }
    eprintln!(
        "Simulating planet {seed} · {face} × {face} per face · the first run can take minutes"
    );
    let p = Planet::of_seed(seed, face, Spec::default());
    export(dir, &p)?;
    fs::write(dir.join("world.bin"), p.realm.s.bytes())?;
    println!(
        "Planet {seed} · radius {:.0} km · {}",
        p.radius_m / 1000.,
        dir.display()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn axes_match_the_texture_and_the_two_poles() {
        assert_eq!(gltf(direction(0.5, 0.5)), [0., 0., 1.]);
        assert_eq!(gltf(direction(0.1, 0.)), [0., 1., 0.]);
        assert_eq!(gltf(direction(0.7, 1.)), [0., -1., 0.]);
        assert!((gltf(direction(0.75, 0.5))[0] - 1.).abs() < 1e-12);
        for v in [0.1, 0.25, 0.5, 0.8] {
            assert_eq!(direction(0., v), direction(1., v));
        }
    }

    #[test]
    fn only_mesh_relief_is_exaggerated_and_water_sits_above_the_bed() {
        let mut s = Sample {
            ground: -1100.,
            water: 0.,
            mask: 255,
        };
        assert_eq!(s.radius(6_000_000.), 1.);
        s.mask = 128;
        s.water = 500.;
        assert_eq!(s.radius(6_000_000.), 1.002);
        s.mask = 0;
        s.ground = 6000.;
        assert_eq!(s.radius(6_000_000.), 1.024);
        assert_eq!(s.radius(100_000.), 1.08);
        assert_eq!(s.ground, 6000.);
    }

    #[test]
    fn validate_grid_and_destination_before_simulation() {
        for (seed, face) in [("0", "15"), ("4", "97"), ("-1", "32"), ("22", "64")] {
            let args = ["planet", seed, ".", face].map(str::to_owned);
            let err = run(&args).unwrap_err().to_string();
            if face == "64" {
                assert!(err.contains("new output"))
            } else if seed != "-1" {
                assert!(err.contains("16..96"))
            }
        }
    }
}
