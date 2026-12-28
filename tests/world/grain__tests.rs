use super::super::chem::gems::Gem;
use super::super::chem::phase::Phase;
use super::super::chem::realm::Kind;
use super::super::geology::Rock;
use super::super::makeup::{BedRec, ColRec, CompId, CompKey, Makeup, Strata};
use super::super::matter::{El, N_EL};
use super::super::settings::Settings;
use super::super::voxel::{self, rock_mat, Mat, Spec, Voxels, AIR};
use super::*;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, OnceLock};

// ───────────────────────── a toy world, to test the mechanics exactly and fast ─────────────────────────

/// A small hand-made column: granite, basalt, limestone, mudstone, regolith (as the makeup tests').
fn strata() -> Strata {
    let bed = |kind: Kind, meta: bool, name: &str, thick: f64, grain: i8, phases: Vec<(Phase, i64)>, glass: [i64; N_EL]| BedRec {
        kind,
        meta,
        name: name.into(),
        thick_m: thick,
        porosity_pm: 50,
        grain_log2_um: grain,
        pore_water_mol: 1000,
        phases,
        glass,
        ..BedRec::default()
    };
    let mut glass = [0i64; N_EL];
    glass[El::Si as usize] = 5000;
    glass[El::O as usize] = 10000;
    glass[El::Mg as usize] = 800;
    let mut ore = [0.0; N_EL];
    ore[El::Cu as usize] = 2.0e6;
    ore[El::Au as usize] = 300.0;
    let col = ColRec {
        at: (4, 4),
        beds: vec![
            bed(Kind::Intrusive, false, "granite", 2000.0, 9, vec![(Phase::Quartz, 4_000_000), (Phase::KFeldspar, 1_200_000), (Phase::Albite, 1_000_000), (Phase::Muscovite, 100_000)], [0; N_EL]),
            bed(Kind::Flow, false, "basalt", 300.0, 8, vec![(Phase::Anorthite, 500_000), (Phase::Diopside, 400_000), (Phase::Forsterite, 200_000)], glass),
            bed(Kind::Carbonate, false, "limestone", 200.0, 6, vec![(Phase::Calcite, 3_000_000)], [0; N_EL]),
            bed(Kind::Clastic, false, "mudstone", 100.0, 2, vec![(Phase::Illite, 300_000), (Phase::Quartz, 900_000)], [0; N_EL]),
            bed(Kind::Regolith, false, "regolith", 2.0, 4, vec![(Phase::Kaolinite, 10_000), (Phase::Quartz, 30_000)], [0; N_EL]),
        ],
        ore,
        salts: vec![],
        gems: vec![(Gem::Zircon, 5_000, 1.5)],
        ..ColRec::default()
    };
    Strata { seed: 22, grid_n: 8, area_m2: 1.0e6, cols: vec![col], ..Strata::default() }
}

/// The toy: ground of rolling relief, a round cave, a thin vein of basalt (0.6 m) through the rock, limestone under
/// -100 m, granite over it. Everything an analytic function of position, so any resolution is true.
struct Toy {
    mk: Arc<Makeup>,
    granite: (Mat, CompId),
    lime: (Mat, CompId),
    basalt: (Mat, CompId),
    air: (Mat, CompId),
    calls: AtomicUsize,
    id: u64,
}

const CAVE: [f64; 3] = [500.0, 500.0, -30.0];
const CAVE_R: f64 = 18.0;

impl Toy {
    fn new() -> Toy {
        Toy::of(strata())
    }

    /// The toy over a makeup made of other strata (a re-bake of the same world).
    fn of(st: Strata) -> Toy {
        let mk = Arc::new(Makeup::new(st));
        let pick = |r: Rock, depth: f64| (rock_mat(r), mk.comp_at(rock_mat(r), 4500.0, 4500.0, -depth, depth));
        let granite = pick(Rock::Granite, 2400.0);
        let lime = pick(Rock::Limestone, 150.0);
        let basalt = pick(Rock::Basalt, 2100.0);
        let air = (AIR, mk.fixed(AIR));
        Toy { mk, granite, lime, basalt, air, calls: AtomicUsize::new(0), id: 7 }
    }

    fn ground(x: f64, y: f64) -> f64 {
        20.0 + 6.0 * (x / 37.0).sin() + 6.0 * (y / 53.0).cos()
    }

    fn at(&self, p: [f64; 3]) -> (Mat, CompId) {
        self.calls.fetch_add(1, Ordering::Relaxed);
        let (x, y, z) = (p[0], p[1], p[2]);
        if z > Toy::ground(x, y) {
            return self.air;
        }
        let d2 = (x - CAVE[0]).powi(2) + (y - CAVE[1]).powi(2) + (z - CAVE[2]).powi(2);
        if d2 < CAVE_R * CAVE_R {
            return self.air;
        }
        if ((x + y + z) / 3f64.sqrt() - 330.0).abs() < 0.3 {
            return self.basalt;
        }
        if z < -100.0 { self.lime } else { self.granite }
    }
}

impl Ground for Toy {
    fn makeup(&self) -> &Makeup {
        &self.mk
    }
    fn domain(&self) -> Domain {
        Domain::of_metres([0.0, 0.0, -512.0], [1024.0, 1024.0, 512.0])
    }
    fn top_level(&self) -> i8 {
        10
    }
    fn world_id(&self) -> u64 {
        self.id
    }
    fn sample(&self, p: [f64; 3]) -> (Mat, CompId) {
        self.at(p)
    }
    fn column_pieces(&self, x: f64, y: f64, z0: f64, z1: f64, splits: usize, out: &mut Vec<(f64, f64, Mat, CompId)>) {
        let mut cuts = vec![Toy::ground(x, y), -100.0, 330.0 * 3f64.sqrt() - x - y - 0.3 * 3f64.sqrt(), 330.0 * 3f64.sqrt() - x - y + 0.3 * 3f64.sqrt()];
        let d2 = (x - CAVE[0]).powi(2) + (y - CAVE[1]).powi(2);
        if d2 < CAVE_R * CAVE_R {
            let h = (CAVE_R * CAVE_R - d2).sqrt();
            cuts.extend([CAVE[2] - h, CAVE[2] + h]);
        }
        for i in 1..splits.max(1) {
            cuts.push(z0 + (z1 - z0) * i as f64 / splits as f64);
        }
        cuts.retain(|&c| c > z0 && c < z1);
        cuts.sort_by(|a, b| a.total_cmp(b));
        cuts.push(z1);
        let mut a = z0;
        for b in cuts {
            if b - a < 1.0 / 32.0 {
                continue;
            }
            let (m, k) = self.at([x, y, (a + b) / 2.0]);
            out.push((a, b, m, k));
            a = b;
        }
    }
    fn hidden_detail(&self, lo: [f64; 3], hi: [f64; 3]) -> bool {
        let (mut gmin, mut gmax) = (f64::INFINITY, f64::NEG_INFINITY);
        for j in 0..3 {
            for i in 0..3 {
                let g = Toy::ground(lo[0] + (hi[0] - lo[0]) * f64::from(i) / 2.0, lo[1] + (hi[1] - lo[1]) * f64::from(j) / 2.0);
                gmin = gmin.min(g);
                gmax = gmax.max(g);
            }
        }
        let slack = 0.1 * (hi[0] - lo[0]).max(hi[1] - lo[1]) + 0.5;
        if hi[2] > gmin - slack && lo[2] < gmax + slack {
            return true;
        }
        let cave = (0..3).all(|k| hi[k] > CAVE[k] - CAVE_R && lo[k] < CAVE[k] + CAVE_R);
        let s = 3f64.sqrt();
        let vein = (lo[0] + lo[1] + lo[2]) / s <= 330.3 && (hi[0] + hi[1] + hi[2]) / s >= 329.7;
        cave || vein
    }
}

fn toy() -> Grain<Toy> {
    Grain::with_ground(Toy::new())
}

/// The mass of everything the store holds, mass units: the roots' sum.
fn total<G: Ground>(gr: &Grain<G>) -> u128 {
    gr.root_cells(gr.domain().lo_m(), gr.domain().hi_m()).into_iter().map(|rc| gr.mix(rc).mass).sum()
}

fn rng(s: &mut u64) -> f64 {
    *s = s.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut z = *s;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
}

/// What a cell, sampled at its own resolution, is: the world's value at its middle, at every level from 4 m to 1/16 m
/// (the vein, 0.6 m thick, shows only to the finer ones).
#[test]
fn a_cell_is_the_worlds_own_sample_at_its_resolution() {
    let gr = toy();
    let mut s = 1u64;
    let mut checked = 0;
    for l in [2i8, 1, 0, -1, -2, -3, -4] {
        for _ in 0..400 {
            let p = [4.0 + rng(&mut s) * 1016.0, 4.0 + rng(&mut s) * 1016.0, -400.0 + rng(&mut s) * 440.0];
            let v = gr.sample(p, l);
            let want = gr.g.sample(v.cell.centre_m());
            assert_eq!((v.mat, v.comp), want, "level {l} at {p:?}");
            assert!(v.pure && v.src == Src::Generated);
            assert_eq!(v.mass, vol_units(l) * u128::from(gr.rho(v.comp)));
            checked += 1;
        }
    }
    // the vein: the 4 m cells miss it where the 1/8 m cells find it
    let basalt = gr.g.basalt;
    let near = |l: i8| {
        let e = edge_m(l);
        let g = gr.grid(l, [(300.0 / e) as i32, (300.0 / e) as i32, (-60.0 / e) as i32], [(16.0 / e) as usize; 3]);
        (0..g.len()).filter(|&i| (g.mat[i], g.comp[i]) == basalt).count() as f64 * vol_units(l) as f64 / 4096.0
    };
    let (coarse, fine) = (near(2), near(-3));
    println!("[grain] vein volume in a 16 m cube: {coarse:.2} m3 at 4 m, {fine:.2} m3 at 1/8 m ({checked} cells checked)");
    assert!(fine > 0.0, "the fine cells find the vein");
}

/// A coarse cell's mixture is its children's, exactly, at every level up from the base.
#[test]
fn a_coarse_cells_mass_is_its_children_exactly() {
    let mut gr = toy();
    gr.ensure_all_roots();
    let (lo, hi) = ([300.0, 300.0, -200.0], [400.0, 400.0, 60.0]);
    gr.refine(lo, hi, &|_| 2, None);
    let mut leaves: Vec<Cell> = Vec::new();
    gr.for_each_leaf(lo, hi, &mut |c, _, _| leaves.push(c));
    assert!(leaves.len() > 100, "{} leaves", leaves.len());
    let mut checked = 0;
    for &leaf in leaves.iter().step_by(7) {
        let mut a = leaf;
        while a.l < gr.cfg.top {
            a = a.parent();
            let m = gr.mix(a);
            let kids: Vec<Mix> = (0..8).map(|o| gr.mix(a.child(o))).collect();
            assert_eq!(m.mass, kids.iter().map(|k| k.mass).sum::<u128>(), "mass of {a:?}");
            assert_eq!(m.vol, kids.iter().map(|k| k.vol).sum::<u128>(), "volume of {a:?}");
            assert_eq!(m.vol, gr.vol(a), "a cell's mixture fills the cell");
            // and part by part
            let mut sum: Vec<Part> = Vec::new();
            for k in &kids {
                for p in &k.parts {
                    content::add_part(&mut sum, key(p.mat, p.comp), p.vol);
                }
            }
            let own: Vec<Part> = m.parts.iter().map(|p| (key(p.mat, p.comp), p.vol)).collect();
            assert_eq!(own, sum, "parts of {a:?}");
            checked += 1;
        }
    }
    // the cached mixtures say the same
    let before: Vec<Mix> = leaves.iter().step_by(11).map(|c| gr.mix(c.ancestor(8))).collect();
    let cached = gr.summarise(4);
    let after: Vec<Mix> = leaves.iter().step_by(11).map(|c| gr.mix(c.ancestor(8))).collect();
    assert_eq!(before, after);
    println!("[grain] {checked} ancestor sums exact; {cached} mixtures cached");
}

/// A coarse cell's mixture is the world integrated down its probe columns (cut at the ground, the cave's roof and
/// floor, the vein): its error against a fine sum of the world, 1/2 m cells, is measured; it is small where the ground
/// and the cave cross the cell, and the cells that are one thing are exact.
#[test]
fn a_coarse_estimate_is_close_to_the_world_it_stands_for() {
    let gr = toy();
    for p in [[330.0, 420.0, 18.0], [500.0, 500.0, -30.0], [100.0, 100.0, -60.0]] {
        for l in [3i8, 4, 5, 6] {
            let c = Cell::of_point(p, l);
            let est = gr.mix(c);
            let n = (c.edge() / 0.5) as i32;
            let mut exact: Vec<Part> = Vec::new();
            for z in 0..n {
                for y in 0..n {
                    for x in 0..n {
                        let b = Cell::new(-1, c.x * n + x, c.y * n + y, c.z * n + z);
                        let (m, k) = gr.g.sample(b.centre_m());
                        content::add_part(&mut exact, key(m, k), vol_units(-1));
                    }
                }
            }
            let exact_mass = gr.mass_of(&exact);
            let err = (est.mass as f64 - exact_mass as f64) / exact_mass as f64;
            println!("[grain] cell level {l} ({:.0} m) at {p:?}: estimate {:.1} t, fine sum {:.1} t, error {:+.3} %", c.edge(), est.kg() / 1e3, exact_mass as f64 / MASS_PER_KG / 1e3, err * 100.0);
            // against what the cell would hold if it were all granite (a mostly-hollow cell has little rock to be wrong about)
            let cap = vol_units(l) as f64 * gr.rho(gr.g.granite.1) as f64;
            let err_cap = (est.mass as f64 - exact_mass as f64) / cap;
            assert!(err_cap.abs() < 0.02, "level {l}: error {err} ({err_cap} of the full cell)");
        }
    }
}

/// Splitting every uniform cell down and merging them back is the identity: structure and mass.
#[test]
fn subdivide_then_merge_is_lossless() {
    let mut gr = toy();
    gr.ensure_all_roots();
    let (lo, hi) = ([96.0, 96.0, -80.0], [160.0, 160.0, -16.0]);
    gr.refine(lo, hi, &|_| 3, None);
    gr.compact();
    let (s0, m0) = (gr.stats(), total(&gr));
    // every cell of the box down to 2 m, the world having detail there or not
    let split = gr.refine(lo, hi, &|_| 3, Some(1));
    let (s1, m1) = (gr.stats(), total(&gr));
    assert!(split > 0 && s1.leaves > s0.leaves + 1000, "{} -> {} leaves", s0.leaves, s1.leaves);
    assert_eq!(m0, m1, "children of a uniform cell hold the cell's mass");
    gr.compact();
    let (s2, m2) = (gr.stats(), total(&gr));
    assert_eq!(m0, m2);
    assert_eq!((s0.leaves, s0.splits, &s0.by_level), (s2.leaves, s2.splits, &s2.by_level), "the shape is back");
    println!("[grain] {} leaves -> {} (all cells to 2 m) -> {} merged back; mass {:.3e} kg throughout", s0.leaves, s1.leaves, s2.leaves, m0 as f64 / MASS_PER_KG);
}

/// A player's coarse edit split by a small cut and merged back is the same edit.
#[test]
fn an_edit_split_by_a_cut_merges_back() {
    let mut gr = toy();
    let (lm, lime) = gr.g.lime;
    // a 32 m block of limestone in the granite, one coarse edit
    let block = Cell::of_point([200.0, 200.0, -60.0], 5);
    assert!(gr.set_cell(block, Content::Solid(lm, lime), true));
    let before = gr.edit_leaves();
    assert_eq!(before, vec![(block, lm, lime)]);
    // a small sphere out of its middle
    let c = block.centre_m();
    let t0 = total(&gr);
    let m = gr.mine(Shape::Sphere { c, r: 2.0 }, -2);
    assert!(m.cells > 10);
    let mid = gr.edit_leaves();
    assert!(mid.len() > 1 && mid.iter().all(|e| block.contains(e.0)), "the hole and the block round it");
    assert_eq!(total(&gr) as i128, t0 as i128 + m.revised - m.removed.mass as i128 + m.placed_mass as i128);
    // put it back (the same stuff, by the scoop)
    gr.restore(&m.scoop);
    assert_eq!(gr.edit_leaves(), before, "the block is whole again");
    assert_eq!(total(&gr), t0 + m.revised as u128, "and its mass");
}

/// What a mine yields is the density times the volume it took, to the milligram, in minerals and elements both; the
/// world's mass changes by exactly that.
#[test]
fn mining_yields_density_times_volume() {
    let mut gr = toy();
    gr.ensure_all_roots();
    let granite = gr.g.granite;
    let rho = gr.rho(granite.1);
    let comp = gr.makeup().comp(granite.1).clone();
    let t0 = total(&gr);
    // a box on the grid (16 x 8 x 8 m = 1024 m3) at 1/4 m, inside the granite
    let shape = Shape::Box { lo: [100.0, 100.0, -60.0], hi: [116.0, 108.0, -52.0] };
    let m = gr.mine(shape, -2);
    let vol_m3 = 16.0 * 8.0 * 8.0;
    assert_eq!(m.removed.vol, (vol_m3 * 4096.0) as u128);
    assert_eq!(m.removed.mass, m.removed.vol * u128::from(rho), "mass is density x volume, exactly (integers)");
    assert_eq!(m.removed.parts.len(), 1);
    let kg = m.removed.kg();
    assert!((kg - comp.density * vol_m3).abs() < 1e-6 * kg, "{kg} kg vs {} kg", comp.density * vol_m3);
    // the haul: every element and mineral kg adds to the mass
    let el: f64 = m.haul.elements.iter().sum();
    let mn: f64 = m.haul.minerals.iter().map(|x| x.1).sum();
    assert!((el - kg).abs() < 1e-6 * kg && (mn - kg).abs() < 1e-6 * kg, "elements {el}, minerals {mn}, mass {kg}");
    for e in [El::Si, El::O] {
        let want = comp.frac(e) * kg;
        assert!((m.haul.elements[e as usize] - want).abs() < 1e-9 * kg, "{e:?}");
    }
    // the book: after = before + what was revised - what came out + the air that took its place
    let t1 = total(&gr);
    assert_eq!(t1 as i128, t0 as i128 + m.revised - m.removed.mass as i128 + m.placed_mass as i128);
    assert_eq!(m.placed_vol, m.removed.vol);
    assert_eq!(m.placed_mass, m.placed_vol * u128::from(gr.rho(gr.air().1)));
    // a box whole cells at the edit's own size merge: a few leaves, not 524k
    let es = gr.edit_leaves();
    println!(
        "[grain] mined 1024 m3 of granite at 1/4 m: {:.3} t, {} edit leaves, {} scoop cells, {} bytes saved",
        kg / 1e3,
        es.len(),
        m.scoop.cells.len(),
        gr.save_all().iter().map(|r| r.1.len()).sum::<usize>()
    );
    assert!(es.len() < 600, "{} leaves", es.len());
    // a sphere: the cells whose middle is in it, counted by brute force
    let sph = Shape::Sphere { c: [208.3, 204.1, -56.2], r: 3.0 };
    let m2 = gr.mine(sph, -2);
    let mut n = 0u128;
    let e = edge_m(-2);
    for z in -300..-200 {
        for y in 780..840 {
            for x in 810..860 {
                if sph.contains([(f64::from(x) + 0.5) * e, (f64::from(y) + 0.5) * e, (f64::from(z) + 0.5) * e]) {
                    n += 1;
                }
            }
        }
    }
    assert_eq!(m2.removed.vol, n * vol_units(-2));
    let ideal = 4.0 / 3.0 * std::f64::consts::PI * 27.0;
    let got = m2.removed.volume_m3();
    assert!((got - ideal).abs() < 0.03 * ideal, "{got} vs {ideal}");
    assert_eq!(m2.removed.mass, m2.removed.vol * u128::from(rho));
}

/// A cut put back restores the world exactly: with the scoop, or by placing the same material; no edit is left, and
/// every cell reads as before.
#[test]
fn mine_then_place_back_restores_the_region_and_its_mass() {
    let mut gr = toy();
    gr.ensure_all_roots();
    // the ground's face and the cave wall: detail both
    let g300 = Toy::ground(300.0, 300.0);
    for (name, shape, res) in [
        ("granite sphere", Shape::Sphere { c: [140.2, 130.7, -50.1], r: 4.0 }, -2i8),
        ("through the cave's wall", Shape::Sphere { c: [500.0, 500.0, -9.0], r: 6.0 }, -2),
        ("over the ground", Shape::Box { lo: [300.0, 300.0, g300 - 3.0], hi: [312.0, 308.0, g300 + 3.0] }, 0),
    ] {
        let (b0, _) = shape.bounds();
        let grid_at = |gr: &Grain<Toy>| gr.grid(-2, [(b0[0] / 0.25) as i32 - 8, (b0[1] / 0.25) as i32 - 8, (b0[2] / 0.25) as i32 - 8], [112, 112, 112]);
        // the first cut makes the detail the cut needs from the world; put back, that is the state to restore to
        let m = gr.mine(shape, res);
        gr.restore(&m.scoop);
        let (g0, t0) = (grid_at(&gr), total(&gr));
        let e0 = gr.edit_leaves();
        assert!(e0.is_empty(), "{name}: restoring the world's own leaves leaves no edit ({} left)", e0.len());
        // mine, then restore the scoop
        let m = gr.mine(shape, res);
        assert!(m.removed.vol > 0 && m.cells > 0);
        assert_ne!(grid_at(&gr), g0, "{name}: the hole is there");
        let t1 = total(&gr);
        assert_eq!(t1 as i128, t0 as i128 + m.revised - m.removed.mass as i128 + m.placed_mass as i128, "{name}: the books balance");
        gr.restore(&m.scoop);
        assert_eq!(grid_at(&gr), g0, "{name}: every cell is back");
        assert_eq!(total(&gr), t0 + m.revised as u128, "{name}: the mass is back, to the unit");
        assert!(gr.edit_leaves().is_empty(), "{name}: no edit is left");
        gr.compact();
        let st = gr.stats();
        assert_eq!(st.edit_leaves, 0);
        println!("[grain] {name}: cut {} cells ({:.1} kg), restored exactly; {} leaves", m.cells, m.removed.kg(), st.leaves);
    }
    // by hand: the granite put back with `place` is the world's own again
    let sph = Shape::Sphere { c: [140.2, 130.7, -50.1], r: 4.0 };
    let t0 = total(&gr);
    let m = gr.mine(sph, -2);
    let p = gr.place(sph, -2, gr.g.granite.0, gr.g.granite.1, false);
    assert_eq!(p.placed_vol, m.removed.vol);
    assert!(gr.edit_leaves().is_empty(), "granite put back into granite is no edit");
    // the hole's air went out again and the granite came back: net the same mass
    assert_eq!(p.removed.mass, m.placed_mass);
    assert_eq!(total(&gr) as i128, t0 as i128 + (m.revised + p.revised) - m.removed.mass as i128 + p.placed_mass as i128);
    assert_eq!(p.placed_mass, m.removed.mass, "the same granite, the same mass");
}

/// Building into the air only (`fill_only`) leaves the ground alone; a replace overwrites; the books balance.
#[test]
fn placing_fills_air_and_replaces_ground() {
    let mut gr = toy();
    gr.ensure_all_roots();
    let g = Toy::ground(300.0, 300.0);
    let lime = gr.g.lime;
    let shape = Shape::Box { lo: [296.0, 296.0, g - 4.0], hi: [304.0, 304.0, g + 4.0] };
    let t0 = total(&gr);
    let p = gr.place(shape, 0, lime.0, lime.1, true);
    // only the air part was filled: the placed volume is the air's, and the ground's rock (granite) is untouched
    assert!(p.placed_vol > 0 && p.removed.parts.iter().all(|x| x.mat == AIR), "only air was displaced");
    assert_eq!(total(&gr) as i128, t0 as i128 + p.revised - p.removed.mass as i128 + p.placed_mass as i128);
    let t1 = total(&gr);
    let up = gr.sample([300.0, 300.0, g + 2.0], 0);
    assert_eq!((up.mat, up.comp), lime);
    let down = gr.sample([300.0, 300.0, g - 2.0], 0);
    assert_eq!((down.mat, down.comp), gr.g.granite, "the ground is left alone");
    // a replace over the whole box
    let r = gr.place(shape, 0, lime.0, lime.1, false);
    assert!(r.removed.share_of_mat(gr.g.granite.0) > 0.3 && r.placed_vol == 8 * 8 * 8 * 4096);
    assert_eq!(total(&gr) as i128, t1 as i128 + r.revised - r.removed.mass as i128 + r.placed_mass as i128);
    println!("[grain] filled {:.1} m3 of air with limestone ({:.0} kg), replaced {:.0} kg of ground", p.placed_vol as f64 / 4096.0, p.placed_mass as f64 / MASS_PER_KG, r.removed.kg());
}

/// Edits saved a region at a time and replayed over a fresh world are the same edits, and read the same.
#[test]
fn edits_save_and_replay() {
    let mut a = toy();
    a.cfg.region_l = 7;
    a.ensure_all_roots();
    let lime = a.g.lime;
    let g = Toy::ground(300.0, 300.0);
    a.mine(Shape::Sphere { c: [140.2, 130.7, -50.1], r: 4.0 }, -1);
    a.mine(Shape::Box { lo: [496.0, 492.0, -20.0], hi: [510.0, 508.0, -4.0] }, 0);
    a.place(Shape::Box { lo: [296.0, 296.0, g + 0.0], hi: [304.0, 304.0, g + 6.0] }, 1, lime.0, lime.1, true);
    a.place(Shape::Sphere { c: [610.0, 410.0, -60.0], r: 3.0 }, -2, lime.0, lime.1, false);
    let edits = a.edit_leaves();
    assert!(edits.len() > 50);
    let rs = a.save_all();
    let bytes: usize = rs.iter().map(|r| r.1.len()).sum();
    assert!(rs.len() >= 3);
    // a fresh world, the saved records replayed in any order
    let mut b = toy();
    b.cfg.region_l = 7;
    for (_, rec) in rs.iter().rev() {
        b.load_region(rec).expect("replays");
    }
    let (mut ea, mut eb) = (edits.clone(), b.edit_leaves());
    ea.sort();
    eb.sort();
    assert_eq!(ea, eb, "the same edits");
    // and the same cells at the finest edit resolution, round each edit
    let mut s = 3u64;
    let spots = [[140.2, 130.7, -50.1], [503.0, 500.0, -12.0], [300.0, 300.0, g + 3.0], [610.0, 410.0, -60.0]];
    let mut n = 0;
    for sp in spots {
        for _ in 0..800 {
            let p = [sp[0] + (rng(&mut s) - 0.5) * 12.0, sp[1] + (rng(&mut s) - 0.5) * 12.0, sp[2] + (rng(&mut s) - 0.5) * 12.0];
            let (va, vb) = (a.sample(p, -2), b.sample(p, -2));
            assert_eq!((va.mat, va.comp), (vb.mat, vb.comp), "{p:?}");
            n += 1;
        }
    }
    println!("[grain] {} edit leaves in {} regions: {} bytes ({:.2} bytes a leaf); {n} cells read alike after replay", edits.len(), rs.len(), bytes, bytes as f64 / edits.len() as f64);
    // loading twice changes nothing
    for (_, rec) in &rs {
        b.load_region(rec).unwrap();
    }
    let mut eb2 = b.edit_leaves();
    eb2.sort();
    assert_eq!(ea, eb2);
    // a record refuses another world; a cut record, a bad magic
    let mut other = Grain::with_ground(Toy { id: 8, ..Toy::new() });
    assert_eq!(other.load_region(&rs[0].1), Err(GrainError::WrongWorld));
    assert_eq!(b.load_region(&rs[0].1[..40]), Err(GrainError::Truncated));
    let mut bad = rs[0].1.clone();
    bad[0] = b'X';
    assert_eq!(b.load_region(&bad), Err(GrainError::BadMagic));
}

/// A toy grain over other strata (the same world, re-baked), with the regions of the edits test.
fn toy_of(st: Strata) -> Grain<Toy> {
    let mut g = Grain::with_ground(Toy::of(st));
    g.cfg.region_l = 7;
    g
}

/// What a grain's edits are, by what they are made of (a composition by its stable key, not its id): cell, material, key.
fn keyed_edits(gr: &Grain<Toy>) -> Vec<(Cell, Mat, CompKey)> {
    let mut v: Vec<_> = gr.edit_leaves().into_iter().map(|(c, m, k)| (c, m, gr.makeup().key(k))).collect();
    v.sort_by_key(|e| e.0);
    v
}

/// Saved edits name their compositions by key: after a re-bake that renumbers them (a column put first, so every composition
/// moves) the same edits replay and read the same rock; a bake that no longer holds a composition refuses its record, cleanly
/// (nothing applied), and puts no other rock in its place (the bed at the limestone's index is now a mudstone).
#[test]
fn saved_edits_survive_a_rebake_and_refuse_when_the_composition_is_gone() {
    let mut a = toy();
    a.cfg.region_l = 7;
    a.ensure_all_roots();
    let lime = a.g.lime;
    let g = Toy::ground(300.0, 300.0);
    a.mine(Shape::Sphere { c: [140.2, 130.7, -50.1], r: 4.0 }, -1);
    a.mine(Shape::Box { lo: [496.0, 492.0, -20.0], hi: [510.0, 508.0, -4.0] }, 0);
    a.place(Shape::Box { lo: [296.0, 296.0, g], hi: [304.0, 304.0, g + 6.0] }, 1, lime.0, lime.1, true);
    a.place(Shape::Sphere { c: [610.0, 410.0, -60.0], r: 3.0 }, -2, lime.0, lime.1, false);
    let before = keyed_edits(&a);
    let rs = a.save_all();
    assert!(before.len() > 50 && rs.len() >= 3);
    let key_lime = a.makeup().key(lime.1);
    assert!(before.iter().any(|e| e.2 == key_lime), "the limestone is among the edits");

    // the same bake again, and the bake with a column more put first (every composition's id moves)
    let mut more = strata();
    let mut extra = more.cols[0].clone();
    extra.at = (20, 4);
    more.cols.insert(0, extra);
    for (label, st, moves) in [("the same bake", strata(), false), ("a column more, first", more, true)] {
        let mut b = toy_of(st);
        let id_now = b.makeup().id_of(key_lime).expect("the limestone is in the bake");
        assert_eq!(id_now != lime.1, moves, "{label}: the limestone's id {} then, {id_now} now", lime.1);
        for (_, rec) in rs.iter().rev() {
            b.load_region(rec).unwrap_or_else(|e| panic!("{label}: {e}"));
        }
        assert_eq!(keyed_edits(&b), before, "{label}: the same edits, of the same compositions");
        // and the cells read back the same rock (by key) at the finest edit resolution
        let mut s = 3u64;
        let mut n = 0;
        for sp in [[140.2, 130.7, -50.1], [503.0, 500.0, -12.0], [300.0, 300.0, g + 3.0], [610.0, 410.0, -60.0]] {
            for _ in 0..300 {
                let p = [sp[0] + (rng(&mut s) - 0.5) * 12.0, sp[1] + (rng(&mut s) - 0.5) * 12.0, sp[2] + (rng(&mut s) - 0.5) * 12.0];
                let (va, vb) = (a.sample(p, -2), b.sample(p, -2));
                assert_eq!(va.mat, vb.mat, "{label}: {p:?}");
                assert_eq!(a.makeup().key(va.comp), b.makeup().key(vb.comp), "{label}: {p:?}");
                n += 1;
            }
        }
        println!("[grain] {label}: {} edits in {} regions replay as the same edits; {n} cells read the same rock (the limestone is id {} then, {id_now} now)", before.len(), rs.len(), lime.1);
    }

    // a bake without the limestone bed: the records that name the limestone are refused whole; the others replay
    let mut no_lime = strata();
    no_lime.cols[0].beds.remove(2);
    let mut c = toy_of(no_lime);
    assert_eq!(c.makeup().id_of(key_lime), None, "the bed at the limestone's index is now the mudstone: not the limestone");
    let (mut refused, mut applied) = (0, 0);
    for (_, rec) in &rs {
        let was = c.edit_leaves();
        match c.load_region(rec) {
            Ok(n) => {
                assert!(n > 0);
                applied += 1;
            }
            Err(e) => {
                assert_eq!(e, GrainError::CompGone(key_lime), "refused for the limestone and nothing else");
                assert_eq!(c.edit_leaves(), was, "a refused record changes nothing");
                refused += 1;
            }
        }
    }
    println!("[grain] a bake without the limestone: {refused} records refused (CompGone), {applied} replayed");
    assert!(refused >= 2 && applied >= 1, "{refused} refused, {applied} applied");
}

/// The focus: the cells beside it are fine, the far ones coarse; the tree stays under its cap; letting detail go
/// keeps the mass, and keeps the edits.
#[test]
fn the_focus_refines_near_and_lets_go_far() {
    let mut gr = toy();
    gr.ensure_all_roots();
    // an edit far from the first focus: it must survive
    let m = gr.mine(Shape::Sphere { c: [800.0, 800.0, -40.0], r: 3.0 }, -1);
    assert!(m.cells > 0);
    let kept = gr.edit_leaves();
    let at = [330.0, 420.0, Toy::ground(330.0, 420.0)];
    let f = Focus { at, near_m: 16.0, fine_l: 0, max_nodes: 400_000 };
    let r = gr.focus(&f);
    let st = gr.stats();
    println!("[grain] focus at the ground: {} expanded, {} nodes, {} leaves, {} kB", r.expanded, r.nodes, st.leaves, st.bytes / 1024);
    assert!(r.expanded > 0 && !r.capped && r.nodes <= f.max_nodes);
    // the cell at the focus is fine (it holds the ground: air and rock), the far ground is coarser
    let near = gr.locate(Cell::of_point(at, 0)).expect("stored");
    println!("[grain] the cell on the focus is level {}", near.1.l);
    assert!(near.1.l <= 2, "a cell on the focus: level {}", near.1.l);
    let far = gr.locate(Cell::of_point([30.0, 30.0, Toy::ground(30.0, 30.0)], 0)).expect("stored").1;
    assert!(far.l >= 4, "the far ground is held coarse: level {}", far.l);
    // no mixed leaf is coarser than its distance wants
    let mut bad = 0;
    gr.for_each_leaf(gr.domain().lo_m(), gr.domain().hi_m(), &mut |c, cont, edit| {
        if edit {
            return;
        }
        let want = f.want_l(gr.dist_to(at, c));
        if c.l > want && matches!(cont, Content::Mixed(_)) {
            bad += 1;
        }
    });
    assert_eq!(bad, 0, "no mixed leaf is coarser than its distance wants");
    assert_eq!(gr.edit_leaves(), kept);
    // under a cap: the farthest goes, mass exactly kept
    let t = total(&gr);
    let small = Focus { max_nodes: st.nodes / 2, ..f };
    let r2 = gr.focus(&small);
    println!("[grain] cap {} nodes: {} let go, {} nodes, capped {}", small.max_nodes, r2.evicted, r2.nodes, r2.capped);
    assert!(r2.evicted > 0 && r2.nodes <= small.max_nodes);
    assert_eq!(total(&gr), t, "letting detail go keeps the mass, exactly");
    assert_eq!(gr.edit_leaves(), kept, "edits are never let go");
    // the focus moves: the old place coarsens, the new refines
    let at2 = [700.0, 200.0, Toy::ground(700.0, 200.0)];
    let f2 = Focus { at: at2, max_nodes: 400_000, ..f };
    let r3 = gr.focus(&f2);
    assert!(r3.collapsed > 0 && r3.expanded > 0, "{r3:?}");
    println!("[grain] moved: {r3:?}; leaf at the new focus {:?}, tag {:?}", gr.locate(Cell::of_point(at2, 0)), gr.locate(Cell::of_point(at2, 0)).map(|x| gr.nodes[x.0 as usize]));
    assert!(gr.locate(Cell::of_point(at2, 0)).unwrap().1.l <= 2);
    assert!(gr.locate(Cell::of_point(at, 0)).unwrap().1.l >= 2, "the old place has let go its finest cells");
    assert_eq!(gr.edit_leaves(), kept);
}

// ───────────────────────── the realm and the planet ─────────────────────────

fn realm() -> Option<&'static (Arc<Voxels>, Arc<Makeup>)> {
    static R: OnceLock<Option<(Arc<Voxels>, Arc<Makeup>)>> = OnceLock::new();
    R.get_or_init(|| {
        let strata = ["target/planet-cache/makeup/strata-v1-22-n8.bin", "target/planet-cache/makeup/strata-v2-22-n8.bin"].iter().find_map(|p| std::fs::read(p).ok().and_then(|b| Strata::from_bytes(&b)));
        let Some(strata) = strata else {
            eprintln!("SKIPPED: no makeup bake for seed 22 under target/planet-cache/makeup");
            return None;
        };
        let v = Voxels::new(Settings::of(22), Spec::default());
        Some((Arc::new(v), Arc::new(Makeup::new(strata))))
    })
    .as_ref()
}

fn realm_grain() -> Option<Grain<RealmGround>> {
    let (v, mk) = realm()?;
    Some(Grain::with_ground(RealmGround::new(v.clone(), mk.clone())))
}

/// A place on a cave's passage: (map x, y, z) in metres.
fn cave_spot(v: &Voxels) -> [f64; 3] {
    let p = v.caves.iter().filter(|p| !p.segs.is_empty()).max_by(|a, b| a.void_m3.total_cmp(&b.void_m3)).expect("a cave");
    let g = &p.segs[p.segs.len() / 2];
    [(g.a[0] + g.b[0]) / 2.0, (g.a[1] + g.b[1]) / 2.0, (g.a[2] + g.b[2]) / 2.0]
}

/// At the base level a block is `Voxels::chunk` (materials) and `Makeup::chunk` (compositions), cell for cell: on the
/// ground, through a cave, deep in the rock, over the sea.
#[test]
fn the_base_level_is_the_voxel_chunk() {
    let Some(gr) = realm_grain() else { return };
    let (v, mk) = realm().unwrap();
    let cave = cave_spot(v);
    let mut chunks = vec![];
    let cv = |m: f64| (m / 128.0).floor() as i32;
    let zv = |z: f64| ((z - v.spec.z_floor_m) / 128.0).floor() as i32;
    chunks.push((cv(cave[0]), cv(cave[1]), zv(cave[2])));
    let top = v.surface_m(cave[0], cave[1]);
    chunks.push((cv(cave[0]), cv(cave[1]), zv(top)));
    chunks.push((cv(cave[0]), cv(cave[1]), zv(top - 900.0)));
    chunks.push((cv(60_000.0), cv(40_000.0), zv(-50.0)));
    chunks.push((cv(60_000.0), cv(40_000.0), zv(v.surface_m(60_000.0, 40_000.0))));
    let mut cells = 0usize;
    for (cx, cy, cz) in chunks {
        // a chunk over the domain's top holds cells that are outside it: skip those
        if v.spec.z_floor_m + f64::from(cz + 1) * 128.0 > gr.domain().hi_m()[2] {
            println!("[grain] chunk ({cx}, {cy}, {cz}) is over the domain's top: skipped");
            continue;
        }
        // the voxels count z from their floor (-6000 m = 1500 base cells), the grain from the sea
        let g = gr.grid(2, [cx * 32, cy * 32, cz * 32 + (v.spec.z_floor_m / 4.0) as i32], [32, 32, 32]);
        let want = v.chunk(cx, cy, cz);
        let comps = mk.chunk(v, cx, cy, cz);
        let bad: Vec<usize> = (0..g.len()).filter(|&i| g.mat[i] != want.mats[i]).collect();
        if let Some(&i) = bad.first() {
            let (x, y, z) = (i % 32, (i / 32) % 32, i / 1024);
            let (mx, my, mz) = v.metres((cx * 32) + x as i32, (cy * 32) + y as i32, (cz * 32) + z as i32);
            panic!("chunk ({cx}, {cy}, {cz}): {} of {} materials differ, first at ({x}, {y}, {z}) = {mx:.1}, {my:.1}, {mz:.1}: grain {} voxels {}", bad.len(), g.len(), g.mat[i], want.mats[i]);
        }
        let badc = (0..g.len()).filter(|&i| g.comp[i] != comps[i]).count();
        assert_eq!(badc, 0, "{badc} compositions differ in chunk ({cx}, {cy}, {cz})");
        cells += g.len();
    }
    println!("[grain] {cells} cells equal Voxels::chunk and Makeup::chunk");
}

/// Finer cells show the world's true finer detail: at any level a cell reads what `Voxels::mat_in` and the makeup say
/// at its middle.
#[test]
fn finer_sampling_agrees_with_the_voxels() {
    let Some(gr) = realm_grain() else { return };
    let (v, mk) = realm().unwrap();
    let cave = cave_spot(v);
    let mut s = 9u64;
    let mut n = 0;
    let mut airs = [0usize; 7];
    for (li, l) in [2i8, 1, 0, -1, -2, -3, -4].into_iter().enumerate() {
        for _ in 0..300 {
            let p = [cave[0] + (rng(&mut s) - 0.5) * 40.0, cave[1] + (rng(&mut s) - 0.5) * 40.0, cave[2] + (rng(&mut s) - 0.5) * 24.0];
            let view = gr.sample(p, l);
            let c = view.cell.centre_m();
            let col = v.column(c[0], c[1], true);
            let mat = v.mat_in(&col, c[2]);
            assert_eq!(view.mat, mat, "level {l} at {c:?}");
            assert_eq!(view.comp, mk.at_voxel(v, c[0], c[1], c[2]), "composition at level {l} {c:?}");
            airs[li] += usize::from(mat == AIR);
            n += 1;
        }
    }
    println!("[grain] {n} cells across 7 levels agree with mat_in and at_voxel (air among them by level 2..-4: {airs:?})");
}

/// Over the sea the rock's pores are full of sea water, in the grain as in `Makeup::at_voxel` (the realm ground asks `comp_in`
/// with the voxel column's own standing water, not `comp_at`): a cell of the sea floor's rock at 4 m, and the porous solids of a
/// coarse cell's mixture over it.
#[test]
fn rock_under_the_sea_has_sea_filled_pores() {
    let Some(gr) = realm_grain() else { return };
    let (v, mk) = realm().unwrap();
    let solid = |m: Mat| voxel::mat_rock(m).is_some() || m == voxel::SAND || m == voxel::REGOLITH;
    let (mut s, mut tries, mut n, mut wet, mut mixes, mut mix_parts) = (5u64, 0, 0, 0, 0, 0);
    while n < 300 && tries < 200_000 {
        tries += 1;
        let (mx, my) = (rng(&mut s) * 239_000.0 + 500.0, rng(&mut s) * 175_000.0 + 500.0);
        let col = v.column(mx, my, true);
        if !(col.water_top > col.ground + 1.0 && col.water_mat == voxel::SEA) {
            continue;
        }
        let z = col.ground - 1.0 - rng(&mut s) * 60.0;
        let view = gr.sample([mx, my, z], 2);
        let c = view.cell.centre_m();
        let cc = v.column(c[0], c[1], true);
        let mat = v.mat_in(&cc, c[2]);
        assert_eq!(view.mat, mat, "material at {c:?}");
        let want = mk.at_voxel(v, c[0], c[1], c[2]);
        assert_eq!(view.comp, want, "a sea-floor cell's composition is at_voxel's at {c:?}");
        n += 1;
        if solid(mat) {
            let dry = mk.comp_at(mat, c[0], c[1], c[2], cc.ground - c[2]);
            if dry != want {
                wet += 1;
                assert!(mk.comp(want).name.ends_with("(pores full of sea water)"), "{}", mk.comp(want).name);
            }
        }
        // a 16 m cell on the floor of a deep sea: every porous solid in its mixture is sea-filled
        if col.water_top - col.ground > 40.0 && mixes < 40 {
            let m = gr.mix(Cell::of_point([mx, my, col.ground - 8.0], 4));
            for p in m.parts.iter().filter(|p| solid(p.mat) && mk.comp(p.comp).porosity > 0.0) {
                assert!(mk.comp(p.comp).name.ends_with("(pores full of sea water)"), "a dry {} in a mixture under the sea at ({mx:.0}, {my:.0})", mk.comp(p.comp).name);
                mix_parts += 1;
            }
            mixes += 1;
        }
    }
    println!("[grain] {n} sea-floor cells equal at_voxel ({wet} of them rock or sand whose pores the sea fills); {mix_parts} porous solid parts of {mixes} coarse cells under the sea are sea-filled");
    assert!(n >= 100, "{n} cells found under the sea in {tries} tries");
    assert!(wet >= 5, "{wet} cells where the pores are the sea's");
}

/// Repacking the arena changes no cell: mass, edits and reads are the same, and the memory is what the live tree needs.
#[test]
fn repacking_keeps_the_tree() {
    let mut gr = toy();
    gr.ensure_all_roots();
    gr.mine(Shape::Sphere { c: [140.2, 130.7, -50.1], r: 5.0 }, -2);
    gr.refine([300.0, 300.0, 0.0], [364.0, 364.0, 40.0], &|_| 1, Some(3));
    gr.compact();
    gr.summarise(6);
    let (t0, e0, s0) = (total(&gr), gr.edit_leaves(), gr.stats());
    let probe: Vec<CellView> = (0..200).map(|i| gr.sample([300.0 + f64::from(i) * 0.3, 310.0 + f64::from(i % 7), 5.0 + f64::from(i % 13)], 0)).collect();
    gr.repack();
    let s1 = gr.stats();
    assert_eq!((total(&gr), gr.edit_leaves()), (t0, e0));
    assert_eq!((s1.nodes, s1.leaves, s1.splits, &s1.by_level), (s0.nodes, s0.leaves, s0.splits, &s0.by_level));
    assert!(s1.bytes <= s0.bytes && s1.slots == s1.nodes, "the arena holds only what is live");
    let after: Vec<CellView> = (0..200).map(|i| gr.sample([300.0 + f64::from(i) * 0.3, 310.0 + f64::from(i % 7), 5.0 + f64::from(i % 13)], 0)).collect();
    assert_eq!(probe, after);
    println!("[grain] repacked {} slots into {}; {} kB -> {} kB", s0.slots, s1.slots, s0.bytes / 1024, s1.bytes / 1024);
}

/// A real cave wall mined at 1/2 m: the books balance in minerals and elements.
#[test]
fn mining_the_real_ground_keeps_the_books() {
    let Some(mut gr) = realm_grain() else { return };
    let (v, _) = realm().unwrap();
    let cave = cave_spot(v);
    gr.ensure_all_roots();
    let t0 = total(&gr);
    let shape = Shape::Sphere { c: cave, r: 9.0 };
    let m = gr.mine(shape, -1);
    let t1 = total(&gr);
    assert_eq!(t1 as i128, t0 as i128 + m.revised - m.removed.mass as i128 + m.placed_mass as i128);
    let kg = m.removed.kg();
    let el: f64 = m.haul.elements.iter().sum();
    assert!((el - kg).abs() < 1e-6 * kg.max(1.0), "elements {el} vs {kg}");
    assert_eq!(m.removed.mass, m.removed.parts.iter().map(|p| p.vol * u128::from(gr.rho(p.comp))).sum::<u128>());
    let rock: f64 = m.removed.parts.iter().filter(|p| p.mat >= voxel::ROCK0).map(|p| p.vol as f64).sum::<f64>() / m.removed.vol as f64;
    println!("[grain] cave sphere r=9 m at 1/2 m: {} cells, {:.1} t ({:.0} % rock by volume), {} kinds of matter, {} minerals", m.cells, kg / 1e3, rock * 100.0, m.removed.parts.len(), m.haul.minerals.len());
    // put it back and it is the ground again
    gr.restore(&m.scoop);
    let left = gr.edit_leaves();
    for e in left.iter().take(5) {
        println!("[grain] edit left: {:?} mat {} comp {} gen {:?}", e.0, e.1, e.2, gr.generate(e.0));
    }
    assert!(left.is_empty(), "{} edit leaves left", left.len());
    assert_eq!(total(&gr), t0 + m.revised as u128);
}

/// The focus in the real ground: on a cave's wall the cells are fine, a long way off coarse, and the tree stays under its
/// cap; the focus moving lets the wall's detail go (keeping the mass of what it held) and finds the new place's.
#[test]
fn the_focus_finds_a_real_cave_wall() {
    let Some(mut gr) = realm_grain() else { return };
    let (v, _) = realm().unwrap();
    let spot = cave_spot(v);
    gr.ensure_all_roots();
    // the cave's floor under the passage: the first change from air to rock going down
    let mut z = spot[2] + 3.0;
    let mut floor = None;
    while z > spot[2] - 8.0 {
        let (a, b) = (gr.g.sample([spot[0], spot[1], z]).0, gr.g.sample([spot[0], spot[1], z - 0.05]).0);
        if a == AIR && b >= voxel::ROCK0 {
            floor = Some(z - 0.025);
            break;
        }
        z -= 0.05;
    }
    let wall = [spot[0], spot[1], floor.expect("a floor under the passage")];
    let f = Focus { at: wall, near_m: 16.0, fine_l: -1, max_nodes: 600_000 };
    let t = std::time::Instant::now();
    let r = gr.focus(&f);
    let dt = t.elapsed().as_secs_f64();
    let st = gr.stats();
    let at_wall = gr.locate(Cell::of_point(wall, -1)).expect("stored").1.l;
    let away = gr.locate(Cell::of_point([wall[0] + 4000.0, wall[1] + 4000.0, 100.0], 2)).expect("stored").1.l;
    println!("[grain] focus on a real cave floor: {} expanded in {dt:.2} s, {} nodes ({} kB, capped {}), the wall's cell is level {at_wall}, 4 km off level {away}", r.expanded, r.nodes, st.bytes / 1024, r.capped);
    // the cap is what stops it (the whole realm's ground, caves and beds want detail): nearest first, so the wall is fine
    assert!(r.nodes <= f.max_nodes);
    assert!(at_wall <= 0, "the wall is held at 1 m or finer: level {at_wall}");
    assert!(away >= 6, "far off it is coarse: level {away}");
    // the focus goes 3 km east: the wall's detail goes, its mass kept in the coarse cell
    let probe = gr.locate(Cell::of_point(wall, 6)).map(|x| x.1).expect("stored");
    let before = gr.mix(probe.ancestor(6)).mass;
    let mut f2 = f;
    f2.at = [wall[0] + 3000.0, wall[1], wall[2]];
    let r2 = gr.focus(&f2);
    println!("[grain] the focus moved 3 km: {} merged, {} expanded, {} nodes", r2.collapsed, r2.expanded, r2.nodes);
    assert!(r2.collapsed > 0);
    assert_eq!(gr.mix(probe.ancestor(6)).mass, before, "merging the wall's detail into its cell kept the cell's mass");
    assert!(gr.locate(Cell::of_point(wall, -1)).unwrap().1.l >= 3, "the old wall is held coarse");
}

/// The store can be read from many threads (a mesher per chunk) and moved to one.
#[test]
fn the_store_is_send_and_sync() {
    fn both<T: Send + Sync>() {}
    both::<Grain<RealmGround>>();
    both::<Grain<PlanetGround>>();
    both::<Grain<Toy>>();
    // and read from threads at once
    let gr = toy();
    let sums: Vec<u128> = std::thread::scope(|s| {
        let hs: Vec<_> = (0..4).map(|k| { let gr = &gr; s.spawn(move || (0..200).map(|i| gr.sample([100.0 + f64::from(i) * 3.1 + f64::from(k), 200.0, 10.0], 0).mass).sum::<u128>()) }).collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });
    assert_eq!(sums.len(), 4);
}

/// The whole planet as a pyramid: coarse cells out to the globe, each holding its mixture and mass.
#[test]
fn the_planet_is_a_pyramid() {
    let Some((_, mk)) = realm() else { return };
    static P: OnceLock<Arc<super::super::voxel_planet::Planet>> = OnceLock::new();
    let p = P.get_or_init(|| Arc::new(super::super::voxel_planet::Planet::of_seed(22, 24, super::super::voxel_planet::Spec::default()))).clone();
    let mut gr = Grain::with_ground(PlanetGround::new(p.clone(), mk.clone()));
    gr.ensure_all_roots();
    let t = std::time::Instant::now();
    let n = gr.pyramid(19);
    let st = gr.stats();
    let mass = total(&gr) as f64 / MASS_PER_KG;
    println!("[grain] planet pyramid to 524 km cells: {n} splits, {} leaves, {} kB, {:.1} s; mass {:.3e} kg", st.leaves, st.bytes / 1024, t.elapsed().as_secs_f64(), mass);
    // the planet's mass is about 4/3 pi R^3 times its mean density (core and mantle: a few thousand to ten thousand kg/m3)
    let sphere = 4.0 / 3.0 * std::f64::consts::PI * p.radius_m.powi(3);
    let mean = mass / sphere;
    println!("[grain] mean density {mean:.0} kg/m3 over a {:.0} km world", p.radius_m / 1e3);
    assert!(mean > 3000.0 && mean < 9000.0, "mean density {mean}");
    // the deep is uniform and stays coarse: a few cells hold the whole core
    let core = gr.view(Cell::of_point([0.0, 0.0, 0.0], 20));
    println!("[grain] the 1000 km cell at the middle holds {:?} (pure {})", core.mat, core.pure);
}

// ───────────────────────── costs (ignored: run with --ignored --nocapture) ─────────────────────────

fn rss_mb() -> f64 {
    std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|s| s.lines().find(|l| l.starts_with("VmRSS:")).and_then(|l| l.split_whitespace().nth(1).and_then(|v| v.parse::<f64>().ok())))
        .unwrap_or(0.0)
        / 1024.0
}

fn bench_realm(fine: bool) -> Option<(Arc<Voxels>, Arc<Makeup>)> {
    let (v0, mk) = realm()?;
    if !fine {
        return Some((v0.clone(), mk.clone()));
    }
    let v = Voxels::new(Settings::of(22), Spec::default()).with_fine(Some("target/planet-cache/fine-cache".into()));
    Some((Arc::new(v), mk.clone()))
}

/// A 256 x 256 x 128 m region of the realm round a cave's trunk: 4 m cells everywhere (the base voxels), refined to 1/4 m
/// along the passage in rings (1/4 m within 2 m of its wall, 1/2 m to 4 m, 1 m to 8 m, 2 m to 16 m). `GRAIN_FINE=1`
/// puts the realm on its fine ground.
#[test]
#[ignore]
fn bench_cave_region() {
    let fine = std::env::var("GRAIN_FINE").is_ok_and(|v| v == "1");
    let Some((v, mk)) = bench_realm(fine) else { return };
    let spot = cave_spot(&v);
    let mut gr = Grain::with_ground(RealmGround::new(v.clone(), mk.clone()));
    let lo = [(spot[0] / 4.0).floor() * 4.0 - 128.0, (spot[1] / 4.0).floor() * 4.0 - 128.0, (spot[2] / 4.0).floor() * 4.0 - 64.0];
    let hi = [lo[0] + 256.0, lo[1] + 256.0, lo[2] + 128.0];
    // the passage: the trunk of the cave the spot is on, every piece of it that meets the region
    let cave = v.caves.iter().filter(|p| !p.segs.is_empty()).max_by(|a, b| a.void_m3.total_cmp(&b.void_m3)).expect("a cave");
    let wmax = cave.segs.iter().map(|g| g.w).fold(0.0, f64::max);
    let mut segs: Vec<([f64; 3], [f64; 3], f64)> = Vec::new();
    for g in &cave.segs {
        let r = g.w / 2.0 + 1.0;
        if g.w >= 0.85 * wmax && (0..3).all(|k| g.a[k].max(g.b[k]) + r > lo[k] - 16.0 && g.a[k].min(g.b[k]) - r < hi[k] + 16.0) {
            segs.push((g.a, g.b, g.w.max(g.h) / 2.0 + g.canyon));
        }
    }
    let run_m: f64 = segs.iter().map(|(a, b, _)| (0..3).map(|k| (b[k] - a[k]).powi(2)).sum::<f64>().sqrt()).sum();
    let wall_dist = |c: Cell| -> f64 {
        let m = c.centre_m();
        let mut best = f64::INFINITY;
        for (a, b, r) in &segs {
            let d: [f64; 3] = std::array::from_fn(|k| b[k] - a[k]);
            let l2: f64 = d.iter().map(|x| x * x).sum();
            let t = if l2 > 0.0 { ((0..3).map(|k| (m[k] - a[k]) * d[k]).sum::<f64>() / l2).clamp(0.0, 1.0) } else { 0.0 };
            let dist = ((0..3).map(|k| (m[k] - a[k] - t * d[k]).powi(2)).sum::<f64>()).sqrt();
            best = best.min(dist - r);
        }
        best - c.edge() * 0.87
    };
    let want = |c: Cell| -> i8 {
        let d = wall_dist(c);
        if d <= 2.0 {
            -2
        } else if d <= 4.0 {
            -1
        } else if d <= 8.0 {
            0
        } else if d <= 16.0 {
            1
        } else {
            2
        }
    };
    let rss0 = rss_mb();
    let t = std::time::Instant::now();
    gr.ensure_all_roots();
    let split = gr.refine(lo, hi, &want, Some(2));
    let dt = t.elapsed().as_secs_f64();
    let st = gr.stats();
    println!("[bench] region {lo:?} .. {hi:?} (256 x 256 x 128 m), the passage: {} pieces, {run_m:.0} m of trunk, fine ground {fine}", segs.len());
    let (tops, deeps) = gr.g.columns_made();
    println!("[bench] refine: {split} cells split in {dt:.1} s on {} threads; the world made {tops} top columns and {deeps} deep columns", gr.cfg.threads);
    println!("[bench] dense 4 m layout: {} nodes, {} leaves, {:.1} MB in the store ({:.1} MB RSS growth); leaves by level {:?}", st.nodes, st.leaves, st.bytes as f64 / 1e6, rss_mb() - rss0, st.by_level);
    let in_region = |gr: &Grain<RealmGround>| {
        let mut n = 0usize;
        gr.for_each_leaf(lo, hi, &mut |_, _, _| n += 1);
        n
    };
    println!("[bench] leaves meeting the region: {}", in_region(&gr));
    let t = std::time::Instant::now();
    gr.compact();
    let st2 = gr.stats();
    gr.repack();
    let st3 = gr.stats();
    println!(
        "[bench] compact (uniform siblings merged) and repacked: {} nodes, {} leaves, {:.2} MB ({:.2} s); leaves by level {:?}",
        st3.nodes,
        st3.leaves,
        st3.bytes as f64 / 1e6,
        t.elapsed().as_secs_f64(),
        st2.by_level
    );
    println!("[bench] for scale: a flat 1/4 m grid of the region is {:.2e} cells ({:.1} GB at 3 bytes); a flat 4 m grid is {} cells", 256.0 * 256.0 * 128.0 / 0.015625, 256.0 * 256.0 * 128.0 / 0.015625 * 3.0 / 1e9, 64 * 64 * 32);
    // read it out: the whole region at 4 m, and a chunk of 8 m at 1/4 m at the passage
    let t = std::time::Instant::now();
    let g = gr.grid(2, [(lo[0] / 4.0) as i32, (lo[1] / 4.0) as i32, (lo[2] / 4.0) as i32], [64, 64, 32]);
    println!("[bench] grid of the region at 4 m ({} cells): {:.3} s", g.len(), t.elapsed().as_secs_f64());
    let t = std::time::Instant::now();
    let c = Cell::of_point(spot, -2);
    let g = gr.grid(-2, [c.x - 16, c.y - 16, c.z - 16], [32, 32, 32]);
    let air = g.mat.iter().filter(|&&m| m == AIR).count();
    println!("[bench] chunk of 32^3 cells at 1/4 m on the passage: {:.4} s ({} air of {})", t.elapsed().as_secs_f64(), air, g.len());
    // and a cut at the passage
    let t = std::time::Instant::now();
    let m = gr.mine(Shape::Sphere { c: spot, r: 3.0 }, -2);
    println!("[bench] mine a 3 m sphere at 1/4 m on the passage: {:.3} s, {} cells, {:.1} t, scoop {} cells", t.elapsed().as_secs_f64(), m.cells, m.removed.kg() / 1e3, m.scoop.cells.len());
    let bytes: usize = gr.save_all().iter().map(|r| r.1.len()).sum();
    println!("[bench] its edit: {} leaves, {} bytes saved", gr.edit_leaves().len(), bytes);
}

/// The realm as a pyramid, level by level down from the root (262 km): time, nodes and memory at each floor.
/// `GRAIN_FINE=1` for the fine ground, `GRAIN_FLOOR` (a level, default 8 = 256 m) the finest floor.
#[test]
#[ignore]
fn bench_realm_pyramid() {
    let fine = std::env::var("GRAIN_FINE").is_ok_and(|v| v == "1");
    let floor: i8 = std::env::var("GRAIN_FLOOR").ok().and_then(|v| v.parse().ok()).unwrap_or(8);
    let Some((v, mk)) = bench_realm(fine) else { return };
    let mut gr = Grain::with_ground(RealmGround::new(v, mk));
    let rss0 = rss_mb();
    let t0 = std::time::Instant::now();
    gr.ensure_all_roots();
    println!("[bench] realm pyramid, fine ground {fine}, {} threads", gr.cfg.threads);
    let mut l = 16i8;
    while l >= floor {
        let t = std::time::Instant::now();
        let n = gr.pyramid(l);
        let st = gr.stats();
        let sum = gr.summarise(l.max(8));
        let mass: u128 = gr.root_cells(gr.domain().lo_m(), gr.domain().hi_m()).into_iter().map(|rc| gr.mix(rc).mass).sum();
        println!(
            "[bench] floor level {l} ({:>6.0} m): +{n} splits in {:.1} s (total {:.1} s); {} nodes, {} leaves ({} mixed), {:.1} MB store, {:.1} MB RSS; realm mass {:.4e} kg; {} cells cached; columns {:?}",
            edge_m(l),
            t.elapsed().as_secs_f64(),
            t0.elapsed().as_secs_f64(),
            st.nodes,
            st.leaves,
            st.mixed,
            st.bytes as f64 / 1e6,
            rss_mb() - rss0,
            mass as f64 / MASS_PER_KG,
            sum,
            gr.g.columns_made()
        );
        if t.elapsed().as_secs_f64() > 400.0 {
            println!("[bench] stopping: that floor took over 400 s");
            break;
        }
        l -= 1;
    }
    println!("[bench] leaves by level {:?}", gr.stats().by_level);
}

/// REACT v2: compositions made in play are first-class in the store. A reaction's product (`react::Overlay::over` the store's makeup)
/// and a mixture (`Makeup::register_mix`, what erosion's deposits are: `erosion::wire::deposit_comp`) take ids past the bake's, are
/// placed through `Grain::place` with their own density (mass = volume x density, exactly), mined back with their own minerals and
/// elements, saved with their keys AND the compositions themselves, and reload on a fresh makeup of the same world (where no such
/// composition was ever made) leaf for leaf, bit for bit.
#[test]
fn made_compositions_place_save_and_reload() {
    use crate::world::erosion::types::{NC, NSP};
    use crate::world::erosion::wire;
    use crate::world::react::{AnyKey, Overlay, RockBook};
    let mut a = toy_of(strata());
    a.ensure_all_roots();
    let mk = a.g.mk.clone();
    let (granite, lime) = (a.g.granite, a.g.lime);
    let base = mk.comps.len() as CompId;
    // a reaction's product: the granite's book with 400 mol of calcite laid on it
    let ov = Overlay::over(mk.clone());
    let mut book = RockBook::of_comp(mk.comp(granite.1), 2000.0);
    book.layer.add(Phase::Calcite, 400).unwrap();
    let r = ov.register_book(&book, AnyKey::World(mk.key(granite.1)), granite.0, "granite", 1.0, 0.0).expect("registers");
    assert!(r >= base, "a made id is past the bake's ({r} vs {base})");
    assert_eq!(ov.register_book(&book, AnyKey::World(mk.key(granite.1)), granite.0, "granite", 1.0, 0.0), Some(r), "the same book is one composition");
    assert!(matches!(mk.key(r), CompKey::Made { .. }) && mk.id_of(mk.key(r)) == Some(r));
    assert_eq!(mk.comp(r).name, ov.made(r).unwrap().comp.name);
    assert_eq!(mk.provenance(r), crate::world::makeup::Provenance::Made);
    // a mixture: 3 parts granite to 1 limestone by mass; the same shares again are the same composition; one part is itself
    let m = mk.register_mix(&[(granite.1, 3.0), (lime.1, 1.0)], 256).expect("a mixture");
    assert_eq!(mk.register_mix(&[(lime.1, 0.5), (granite.1, 1.5)], 256), Some(m));
    assert_eq!(mk.register_mix(&[(lime.1, 7.0)], 256), Some(lime.1));
    for e in 0..N_EL {
        let want = 0.75 * mk.comp(granite.1).el[e] + 0.25 * mk.comp(lime.1).el[e];
        assert!((mk.comp(m).el[e] - want).abs() < 1e-12, "the mixture's element {e}");
    }
    // erosion's deposit: species gained of two rock tags (gravel and sand of the granite, fines of the limestone)
    let mut gained = [0i64; NSP];
    gained[0] = 600;
    gained[1] = 150;
    gained[NC + 2] = 250;
    let tags = [granite.1, lime.1];
    let tag_of = |t: usize| tags[t];
    let d = wire::deposit_comp(&mk, &gained, &tag_of).expect("a deposit's mixture");
    assert_eq!(d, m, "750 of granite to 250 of limestone is the 3:1 mixture");
    let sed = wire::mixed_sediment(&mk, voxel::REGOLITH, &tag_of, lime.1);
    assert_eq!(sed(0, &gained), (voxel::REGOLITH, m));
    assert_eq!(sed(0, &[0; NSP]), (voxel::REGOLITH, lime.1), "nothing gained: the fallback");
    let (_, near) = wire::nearest_comp(&mk, mk.comp(m), None);
    println!("[grain] made: a reacted granite {r}, a 3:1 granite-limestone mixture {m} (the bake's nearest is {near:.3} away in element fractions; base {base})");
    // placed, with its own density
    let g = Toy::ground(200.0, 200.0);
    let e1 = a.place(Shape::Box { lo: [192.0, 192.0, g + 1.0], hi: [200.0, 200.0, g + 5.0] }, 0, granite.0, r, false);
    let e2 = a.place(Shape::Sphere { c: [700.0, 300.0, -40.0], r: 3.0 }, -1, voxel::REGOLITH, m, false);
    for (ed, id) in [(&e1, r), (&e2, m)] {
        let rho = (mk.comp(id).density * 1.0e6).round() as u64;
        assert_eq!(a.rho(id), rho);
        assert_eq!(ed.placed_mass, ed.placed_vol * u128::from(rho), "placed mass is volume x its density");
        assert!(ed.cells > 0);
    }
    // mined back: the haul is the made composition's own
    let back = a.mine(Shape::Box { lo: [194.0, 194.0, g + 2.0], hi: [198.0, 198.0, g + 4.0] }, 0);
    let kg = back.removed.mass as f64 / MASS_PER_KG;
    let ca = back.haul.elements[El::Ca as usize];
    assert!(kg > 0.0 && (ca - mk.comp(r).el[El::Ca as usize] * kg).abs() < 1e-6 * kg, "the haul's Ca is the reacted rock's: {ca} of {kg} kg");
    // saved and reloaded over a fresh makeup of the same world
    let edits = keyed_edits(&a);
    let rs = a.save_all();
    let mut b = toy_of(strata());
    assert_eq!(b.makeup().made_len(), 0);
    for (_, rec) in rs.iter().rev() {
        b.load_region(rec).expect("replays with its made compositions");
    }
    assert_eq!(keyed_edits(&b), edits, "the same edits, by key");
    assert_eq!(b.makeup().made_len(), 2, "both made compositions came back with the record");
    for id in [r, m] {
        let k = a.makeup().key(id);
        let bid = b.makeup().id_of(k).expect("found by its key");
        let (ca, cb) = (a.makeup().comp(id), b.makeup().comp(bid));
        assert_eq!((ca.name.as_str(), ca.mat, ca.density.to_bits(), ca.porosity.to_bits()), (cb.name.as_str(), cb.mat, cb.density.to_bits(), cb.porosity.to_bits()));
        assert!(ca.el.iter().zip(cb.el.iter()).all(|(x, y)| x.to_bits() == y.to_bits()));
        assert_eq!(format!("{:?}", ca.minerals), format!("{:?}", cb.minerals));
        assert_eq!(a.rho(id), b.rho(bid));
    }
    // and the store's cells read alike
    let mut s = 11u64;
    for sp in [[196.0, 196.0, g + 3.0], [700.0, 300.0, -40.0]] {
        for _ in 0..400 {
            let p = [sp[0] + (rng(&mut s) - 0.5) * 10.0, sp[1] + (rng(&mut s) - 0.5) * 10.0, sp[2] + (rng(&mut s) - 0.5) * 8.0];
            let (va, vb) = (a.sample(p, -1), b.sample(p, -1));
            assert_eq!((va.mat, a.makeup().key(va.comp)), (vb.mat, b.makeup().key(vb.comp)), "{p:?}");
        }
    }
    // the overlay's own record (the exact books) loads over b's makeup to the same ids the grain record gave
    let ovb = Overlay::over(b.g.mk.clone());
    let ids = ovb.load(b.makeup(), &ov.to_bytes()).expect("the books load");
    assert_eq!(ids, vec![b.makeup().id_of(a.makeup().key(r)).unwrap()]);
}
