use super::collapse::{self, Cell, P3, Params, Why};
use super::*;
use crate::world::chem::phase::Phase;
use crate::world::geology::Rock;
use crate::world::makeup::{Comp, Mineral as Mn};
use crate::world::makeup::{Makeup, Strata};
use crate::world::settings::Settings;
use crate::world::voxel::{self, Spec, Voxels};
use crate::world::voxel::{AIR, FRESH, SAND};
use std::sync::OnceLock;

const BAKE: &str = "target/planet-cache/makeup/strata-v1-22-n8.bin";

/// The seed 22 realm's compositions, from the baked chemistry (None where the bake is not on this machine).
fn realm() -> Option<&'static Makeup> {
    static M: OnceLock<Option<Makeup>> = OnceLock::new();
    M.get_or_init(|| std::fs::read(BAKE).ok().and_then(|b| Strata::from_bytes(&b)).map(Makeup::new)).as_ref()
}

// ───────────────────────── helpers: hand-made compositions and scenes ─────────────────────────

/// A composition of the given phases (mass fractions, summing to one), `porosity`, pores dry or full of water: made by
/// altering a composition of the baked realm so that this file does not depend on the shape of `Comp`.
fn synth(name: &str, mat: Mat, minerals: &[(Phase, f64)], porosity: f64, wet: bool) -> Comp {
    let mut c = realm().expect("the bake").comps[0].clone();
    c.name = name.to_string();
    c.mat = mat;
    let tot: f64 = minerals.iter().map(|m| m.1).sum();
    let rho_s = 1.0 / minerals.iter().map(|&(p, f)| f / tot / (phase::density(p).unwrap_or(2.7) * 1000.0)).sum::<f64>();
    c.minerals = minerals.iter().map(|&(p, f)| (Mn::Phase(p), f / tot)).collect();
    c.porosity = porosity;
    c.density = rho_s * (1.0 - porosity) + if wet { 1000.0 * porosity } else { 0.0 };
    if wet && porosity > 0.0 {
        // the pore water is a mineral of the composition, by mass
        let w = 1000.0 * porosity / c.density;
        for m in c.minerals.iter_mut() {
            m.1 *= 1.0 - w;
        }
        c.minerals.push((Mn::Water, w));
    }
    c
}

fn limestone(porosity: f64) -> Comp {
    synth("limestone", voxel::rock_mat(Rock::Limestone), &[(Phase::Calcite, 0.97), (Phase::Quartz, 0.03)], porosity, false)
}

fn granite() -> Comp {
    synth(
        "granite",
        voxel::rock_mat(Rock::Granite),
        &[(Phase::Quartz, 0.3), (Phase::Albite, 0.3), (Phase::KFeldspar, 0.3), (Phase::Muscovite, 0.1)],
        0.01,
        false,
    )
}

fn sandstone(porosity: f64) -> Comp {
    synth("sandstone", voxel::rock_mat(Rock::Sandstone), &[(Phase::Quartz, 0.9), (Phase::KFeldspar, 0.05), (Phase::Kaolinite, 0.05)], porosity, false)
}

fn sand() -> Comp {
    let mut c = sandstone(0.4);
    c.mat = SAND;
    c
}

fn air() -> Comp {
    let mut c = realm().expect("the bake").comps[0].clone();
    c.name = "air".into();
    c.mat = AIR;
    c.minerals = vec![(Mn::Gas, 1.0)];
    c.density = 1.2;
    c.porosity = 1.0;
    c
}

/// A scene: a function from a position to 0 air, 1 rock, 2 sand, the book of its three compositions.
struct Scene {
    mech: Mechanics,
    rock_mat: Mat,
}

fn scene(rock: Comp) -> Scene {
    let rock_mat = rock.mat;
    let g = world_gravity(&Settings::of(22));
    Scene { mech: Mechanics::from_comps(&[rock, sand(), air()], g), rock_mat }
}

impl Scene {
    fn cell(&self, k: u8) -> Cell {
        match k {
            1 => Cell { mat: self.rock_mat, comp: 0 },
            2 => Cell { mat: SAND, comp: 1 },
            _ => Cell { mat: AIR, comp: 2 },
        }
    }
    fn params(&self, reach: i32) -> Params {
        let mut p = Params::new(4.0, self.mech.gravity);
        p.reach = reach;
        p
    }
    fn run(&self, f: impl Fn(i32, i32, i32) -> u8, edits: &[P3], reach: i32) -> collapse::Collapse {
        collapse::settle(&self.mech, |p| self.cell(f(p[0], p[1], p[2])), edits, &self.params(reach))
    }
}

fn kinds(c: &collapse::Collapse) -> Vec<Why> {
    let mut w: Vec<Why> = c.fallen.iter().map(|f| f.why).collect();
    w.dedup();
    w
}

// ───────────────────────── the mineral table ─────────────────────────

#[test]
fn the_table_has_a_row_for_every_phase_in_the_phase_tables_order() {
    assert_eq!(table::TABLE.len(), phase::PHASES.len());
    for (i, p) in phase::PHASES.iter().enumerate() {
        assert_eq!(table::TABLE[i].phase, *p, "row {i}");
        assert_eq!(*p as usize, i, "the phase's number is its place");
    }
}

#[test]
fn every_row_is_physical_and_says_where_it_came_from() {
    let (mut mohs_j, mut k_j, mut g_j, mut cond_j, mut t_j) = (0, 0, 0, 0, 0);
    for r in table::TABLE.iter() {
        let n = phase::name(r.phase);
        assert!(r.mohs.0 >= 1.0 && r.mohs.1 <= 10.0 && r.mohs.0 <= r.mohs.1, "{n}: Mohs {:?}", r.mohs);
        assert!(r.k_gpa > 1.0 && r.k_gpa < 350.0, "{n}: K {}", r.k_gpa);
        assert!(r.g_gpa > 0.5 && r.g_gpa < 250.0, "{n}: G {}", r.g_gpa);
        // Poisson's ratio of an isotropic solid lies in 0..0.5; real minerals' aggregates in 0.05..0.40
        let nu = (3.0 * r.k_gpa - 2.0 * r.g_gpa) / (2.0 * (3.0 * r.k_gpa + r.g_gpa));
        assert!(nu > 0.0 && nu < 0.45, "{n}: Poisson {nu:.3} (K {}, G {})", r.k_gpa, r.g_gpa);
        assert!(r.cond > 0.1 && r.cond < 40.0, "{n}: conductivity {}", r.cond);
        assert!(matches!(r.cond_basis, b'R' | b'D' | b'J'), "{n}");
        // the heat capacity at 300 K of a mole is between Dulong-Petit-ish bounds per atom (about 15-30 J/mol/K per atom)
        let atoms: u32 = phase::formula(r.phase).iter().map(|x| x.1).sum();
        let cp = cp_at(r.phase, 300.0);
        assert!(cp / f64::from(atoms) > 8.0 && cp / f64::from(atoms) < 45.0, "{n}: cp {cp} over {atoms} atoms");
        assert!(!r.k_basis.is_empty() && !r.g_basis.is_empty() && !r.cp_basis.is_empty());
        mohs_j += usize::from(!r.mohs_read);
        k_j += usize::from(r.k_basis.starts_with("proxy") || r.k_basis == "judgment");
        g_j += usize::from(r.g_basis.starts_with("nu:") || r.g_basis.starts_with("proxy") || r.g_basis == "judgment");
        cond_j += usize::from(r.cond_basis == b'J');
        t_j += usize::from(!r.t_break_c.2);
        if r.t_break_c.0.is_finite() {
            assert!(r.t_break_c.0 <= r.t_break_c.1 && r.t_break_c.0 > 50.0 && r.t_break_c.1 < 3000.0, "{n}: {:?}", r.t_break_c);
        }
    }
    println!(
        "[mechanics] 107 phases: Mohs judged {mohs_j}, bulk modulus judged {k_j}, shear modulus judged {g_j}, conductivity judged {cond_j}, breakdown temperature judged {t_j}"
    );
    // most of the table is read, not judged
    assert!(mohs_j <= 5 && k_j <= 20);
}

#[test]
fn the_classes_name_their_sources() {
    for c in Class::ALL {
        let p = c.params();
        assert!(p.basis.contains("HR") || p.basis.contains("CZK06") || p.basis.starts_with("J"), "{c:?}: {}", p.basis);
        assert!(p.ucs_mpa > 1.0 && p.mi > 2.0 && p.mr > 100.0 && p.b_por > 4.0);
    }
}

// ───────────────────────── properties of compositions ─────────────────────────

#[test]
fn the_world_has_its_own_gravity() {
    let g = world_gravity(&Settings::of(22));
    assert!((g - 13.19).abs() < 0.05, "seed 22's pull is 13.19 m/s2, got {g}");
}

/// Hoek's worked examples (Practical Rock Engineering ch. 11): the massive gneiss of the Rio Grande tailrace (UCS 110 MPa,
/// mi 28, GSI 75: mb 11.46, s 0.062, a 0.501, Em 45,000 MPa) and the Nathpa Jhakri schist (30 MPa, mi 15, GSI 65: mb 4.3, s
/// 0.02, a 0.5, Em 10,000 MPa).
#[test]
fn hoek_brown_reproduces_the_printed_examples() {
    let a = hoek_brown(110e6, 28.0, 75.0, 0.0, 500.0 * 110e6);
    assert!((a.mb - 11.46).abs() < 0.02 && (a.s - 0.062).abs() < 0.001 && (a.a - 0.501).abs() < 0.001, "{a:?}");
    assert!((a.e_rm / 1e6 - 45000.0).abs() < 2500.0, "Em {} MPa", a.e_rm / 1e6);
    let b = hoek_brown(30e6, 15.0, 65.0, 0.0, 527.0 * 30e6);
    assert!((b.mb - 4.3).abs() < 0.02 && (b.s - 0.02).abs() < 0.001 && (b.a - 0.5).abs() < 0.003, "{b:?}");
    assert!((b.e_rm / 1e6 - 10000.0).abs() < 600.0, "Em {} MPa", b.e_rm / 1e6);
    // the intact rock is its own limit: GSI 100 gives mb = mi, s = 1, a = 0.5, tension UCS / mi-ish
    let i = hoek_brown(100e6, 20.0, 100.0, 0.0, 1e11);
    assert!((i.mb - 20.0).abs() < 1e-9 && (i.s - 1.0).abs() < 1e-9 && (i.a - 0.5).abs() < 1e-9);
    assert!((i.sigma_t / 1e6 - 5.0).abs() < 0.1 * 5.0 + 0.2, "tension {} MPa", i.sigma_t / 1e6);
    // and the mass is weaker, the Mohr-Coulomb friction angle in the range Hoek's tables give for rock
    assert!(a.sigma_cm < 110e6 && a.sigma_t < i.sigma_t && a.friction_deg > 25.0 && a.friction_deg < 65.0, "{a:?}");
}

#[test]
fn voigt_reuss_hill_sits_between_the_bounds_and_is_exact_for_one_mineral() {
    if realm().is_none() {
        return;
    }
    let q = synth("quartz", voxel::rock_mat(Rock::Quartzite), &[(Phase::Quartz, 1.0)], 0.0, false);
    let p = Props::of(&q);
    let r = row(Phase::Quartz);
    assert!((p.k_vrh / 1e9 - r.k_gpa).abs() < 1e-6 && (p.g_vrh / 1e9 - r.g_gpa).abs() < 1e-6);
    // a mix of a stiff and a soft mineral: between the Reuss and Voigt averages of its two
    let m = synth("mix", voxel::rock_mat(Rock::Granite), &[(Phase::Quartz, 0.5), (Phase::Muscovite, 0.5)], 0.0, false);
    let pm = Props::of(&m);
    let (rq, rm) = (row(Phase::Quartz), row(Phase::Muscovite));
    let vq = 0.5 / phase::density(Phase::Quartz).unwrap();
    let vm = 0.5 / phase::density(Phase::Muscovite).unwrap();
    let (fq, fm) = (vq / (vq + vm), vm / (vq + vm));
    let k_v = fq * rq.k_gpa + fm * rm.k_gpa;
    let k_r = 1.0 / (fq / rq.k_gpa + fm / rm.k_gpa);
    assert!(pm.k_vrh / 1e9 > k_r && pm.k_vrh / 1e9 < k_v, "{} in ({k_r}, {k_v})", pm.k_vrh / 1e9);
    assert!((pm.k_vrh / 1e9 - (k_v + k_r) / 2.0).abs() < 1e-6);
}

/// The strengths of familiar rocks fall in Hoek's field grades (Table 2) and Chang et al.'s data: granite R5-R6 (over 100
/// MPa), dense limestone R4-R5 (50-250), a 15 % sandstone R4 (50-100), chalk (40 % pores) R2 (5-25), halite R2.
#[test]
fn familiar_rocks_fall_in_their_field_grades() {
    if realm().is_none() {
        return;
    }
    let ucs = |c: &Comp| Props::of(c).ucs / 1e6;
    let g = ucs(&granite());
    let l = ucs(&limestone(0.05));
    let s = ucs(&sandstone(0.15));
    let ch = ucs(&limestone(0.40));
    let h = ucs(&synth("rock salt", voxel::rock_mat(Rock::Salt), &[(Phase::Halite, 0.95), (Phase::Anhydrite, 0.05)], 0.02, false));
    println!("[mechanics] UCS granite {g:.0}, limestone(5 %) {l:.0}, sandstone(15 %) {s:.0}, chalk(40 %) {ch:.0}, rock salt {h:.0} MPa");
    assert!(g > 100.0 && g < 300.0);
    assert!(l > 50.0 && l < 250.0);
    assert!(s > 50.0 && s < 100.0);
    assert!(ch > 5.0 && ch < 25.0);
    assert!(h > 5.0 && h < 25.0);
    // Chang et al. 2006: limestone 143.8 exp(-6.95 phi) and 135.9 exp(-4.8 phi) at phi 0.05: 101.6 and 106.9
    assert!((l - 104.0).abs() < 10.0, "limestone at 5 % pores {l}");
    // sandstone, Eq. 11: 277 exp(-10 phi) at 0.15 = 61.8
    assert!((s - 61.8).abs() < 8.0, "sandstone at 15 % pores {s}");
}

#[test]
fn the_pores_cost_strength_and_stiffness_and_the_rubble_is_loose() {
    if realm().is_none() {
        return;
    }
    let dense = Props::of(&limestone(0.02));
    let porous = Props::of(&limestone(0.30));
    assert!(porous.ucs < 0.4 * dense.ucs && porous.young < 0.4 * dense.young && porous.tensile < dense.tensile);
    // the static modulus is below the crack-free crystal aggregate's, as lab values are
    let e_vrh = 9.0 * dense.k_vrh * dense.g_vrh / (3.0 * dense.k_vrh + dense.g_vrh);
    assert!(dense.young < e_vrh && dense.young > 0.2 * e_vrh, "E {} GPa vs VRH {} GPa", dense.young / 1e9, e_vrh / 1e9);
    let r = dense.rubble(BULKING_ROCK);
    assert!((r.density * BULKING_ROCK - dense.density).abs() < 1e-6 && r.tensile == 0.0 && r.loose.is_some());
    assert!((r.friction_deg - 37.5).abs() < 1e-9);
    // sand stands at 34 degrees and has nothing in tension
    let sd = Props::of(&sand());
    assert!(sd.loose == Some(Loose { repose_deg: 34.0, cohesion: 0.0 }) && sd.tensile == 0.0 && sd.rock_mass(60.0, 0.0).sigma_t == 0.0);
}

#[test]
fn heat_follows_robertsons_rocks() {
    if realm().is_none() {
        return;
    }
    let gab = Props::of(&synth(
        "gabbro",
        voxel::rock_mat(Rock::Seafloor),
        &[(Phase::Anorthite, 0.5), (Phase::Diopside, 0.35), (Phase::Forsterite, 0.15)],
        0.0,
        false,
    ));
    let lim = Props::of(&limestone(0.02));
    let qz = Props::of(&sandstone(0.01));
    let gr = Props::of(&granite());
    println!(
        "[mechanics] k gabbro {:.2} limestone {:.2} quartz sandstone {:.2} granite {:.2} W/m/K; cp gabbro {:.0} granite {:.0} J/kg/K",
        gab.cond, lim.cond, qz.cond, gr.cond, gab.cp, gr.cp
    );
    // Robertson 1988 Table 1: gabbro 4.93 CU = 2.06 W/m/K (range 4.6-5.45 CU = 1.9-2.3); the dense limestone 6.4 CU = 2.68
    assert!(gab.cond > 1.6 && gab.cond < 3.2, "gabbro {}", gab.cond);
    assert!(lim.cond > 2.4 && lim.cond < 3.8, "limestone {}", lim.cond);
    assert!(qz.cond > 4.0 && qz.cond < 8.5, "a quartz sandstone");
    assert!(gr.cond > 2.0 && gr.cond < 4.2, "granite {}", gr.cond);
    // Goranson 1942: rocks 0.7-1.1 kJ/kg/K near room temperature
    for p in [&gab, &lim, &qz, &gr] {
        assert!(p.cp > 700.0 && p.cp < 1100.0, "cp {}", p.cp);
        assert!((p.diffusivity - p.cond / (p.density * p.cp)).abs() < 1e-15);
        assert!(p.diffusivity > 0.5e-6 && p.diffusivity < 3.5e-6, "diffusivity {}", p.diffusivity);
    }
    // water in the pores carries heat better than air and holds more of it
    let wet = Props::of(&synth("wet", voxel::rock_mat(Rock::Limestone), &[(Phase::Calcite, 1.0)], 0.3, true));
    let dry = Props::of(&synth("dry", voxel::rock_mat(Rock::Limestone), &[(Phase::Calcite, 1.0)], 0.3, false));
    assert!(wet.cond > dry.cond);
    // the heat capacity grows with the temperature (ds62), calcite's at 300 K and 800 K per kg
    let c = limestone(0.0);
    assert!(heat_capacity_at(&c, 800.0) > heat_capacity_at(&c, 300.0));
}

#[test]
fn melting_and_breakdown_follow_the_phases() {
    if realm().is_none() {
        return;
    }
    let lim = Props::of(&limestone(0.02));
    assert!(lim.t_break_c > 700.0 && lim.t_break_c < 1000.0, "calcite calcines near 900 C in 1 atm of CO2: {}", lim.t_break_c);
    let gr = Props::of(&granite());
    assert!(gr.t_solidus_c > 1000.0 && gr.t_solidus_c < 1250.0 && gr.t_liquidus_c > 1400.0, "{} {}", gr.t_solidus_c, gr.t_liquidus_c);
    assert!(gr.t_break_c > 600.0 && gr.t_break_c < 950.0, "muscovite dehydrates: {}", gr.t_break_c);
    let qz = Props::of(&synth("quartzite", voxel::rock_mat(Rock::Quartzite), &[(Phase::Quartz, 1.0)], 0.0, false));
    assert!((qz.t_liquidus_c - 1723.0).abs() < 5.0, "quartz melts at {}", qz.t_liquidus_c);
}

#[test]
fn digging_follows_strength_and_tools_need_hardness() {
    if realm().is_none() {
        return;
    }
    let g = world_gravity(&Settings::of(22));
    let gr = Props::of(&granite());
    let ls = Props::of(&limestone(0.30));
    let sd = Props::of(&sand());
    let steel = Tool::TIERS[3];
    let copper = Tool::TIERS[1];
    let carbide = Tool::TIERS[5];
    let (tg, tl, ts) = (gr.dig_seconds(&steel, 4.0, g), ls.dig_seconds(&steel, 4.0, g), sd.dig_seconds(&steel, 4.0, g));
    println!(
        "[mechanics] seconds to dig a 4 m voxel with steel (1 kW): granite {tg:.0}, 30 % limestone {tl:.0}, sand {ts:.0}; energy granite {:.2e} J, sand {:.2e} J",
        gr.dig_energy_j(4.0, g),
        sd.dig_energy_j(4.0, g)
    );
    assert!(tg > tl && tl > ts && ts > 0.0);
    // energy = UCS / eta x volume
    assert!((gr.dig_energy_j(4.0, g) - gr.ucs / DIG_ETA * 64.0).abs() < 1.0);
    // a copper edge (Mohs 3) cannot cut granite as a carbide one can; sand yields to anything
    assert!(gr.tool_effect(&copper) < 0.1 && gr.tool_effect(&carbide) == 1.0 && sd.tool_effect(&copper) == 1.0);
    assert!(gr.dig_seconds(&copper, 4.0, g) > 10.0 * gr.dig_energy_j(4.0, g) / copper.power_w);
    assert!(gr.tool_wear_per_m3(&steel) > gr.tool_wear_per_m3(&carbide));
    // hardest major mineral: quartz 7 in granite, calcite 3 in limestone
    assert!(gr.mohs_hard >= 6.5 && ls.mohs_hard < 4.0);
    assert!((absolute_hardness(7.0) - 100.0).abs() < 1e-9 && (absolute_hardness(9.0) - 400.0).abs() < 1e-9 && (absolute_hardness(3.0) - 14.0).abs() < 1e-9);
}

// ───────────────────────── plates, beams, pillars ─────────────────────────

#[test]
fn the_plate_table_runs_from_the_square_plate_to_the_clamped_beam() {
    assert!((collapse::plate_beta(1.0) - 0.3078).abs() < 1e-9);
    assert!((collapse::plate_beta(2.0) - 0.4974).abs() < 1e-9);
    assert!((collapse::plate_beta(10.0) - 0.5).abs() < 1e-9);
    assert!(collapse::plate_beta(1.5) > 0.4356 && collapse::plate_beta(1.5) < 0.4680);
    // the clamped beam of span L, thickness t, weight rho g t per m2: s = rho g L2 / 2t
    let c = collapse::roof_check(2700.0, 9.8, 4.0, 8.0, 100.0, 2, 2, 4.0, 1.0e6);
    assert!((c.stress - 0.5 * 2700.0 * 9.8 * 64.0 / 4.0).abs() < 1e-6 * c.stress, "{c:?}");
    // a cantilever is six times worse than the clamped beam at the same length, a square plate 0.6 times
    let b = collapse::roof_check(2700.0, 9.8, 4.0, 8.0, 100.0, 2, 0, 4.0, 1.0e6).stress;
    let k = collapse::roof_check(2700.0, 9.8, 4.0, 8.0, 100.0, 1, 0, 4.0, 1.0e6).stress;
    let sq = collapse::roof_check(2700.0, 9.8, 4.0, 8.0, 8.0, 2, 2, 4.0, 1.0e6).stress;
    assert!((k / b - 6.0).abs() < 1e-9 && (sq / b - 0.3078 / 0.5).abs() < 1e-9);
    // Obert and Duvall: 0.38 of the cube strength at w/h = 0.5 (NIOSH's quote)
    assert!((collapse::pillar_factor(0.5) - 0.889).abs() < 1e-9 && (collapse::pillar_factor(0.0) - 0.778).abs() < 1e-9);
}

// ───────────────────────── structure: what stands and what falls ─────────────────────────

/// Rock ground under z < 0 everywhere, nothing above: an edit on it moves nothing.
#[test]
fn flat_ground_stands() {
    if realm().is_none() {
        return;
    }
    let sc = scene(limestone(0.05));
    let c = sc.run(|_, _, z| u8::from(z < 0), &[[0, 0, 0]], 8);
    assert!(c.fallen.is_empty() && c.landed.is_empty() && c.escaped_kg == 0.0, "{:?}", kinds(&c));
    println!("[mechanics] flat ground: {} cells read, {} passes", c.examined, c.passes);
}

/// A trench `span` cells wide and 3 cells high roofed by a slab `thick` cells thick, in rock.
fn trench(span: i32, thick: i32) -> impl Fn(i32, i32, i32) -> u8 {
    move |x, _y, z| {
        if z < 0 {
            1
        } else if z < 3 {
            u8::from(!(0..span).contains(&x))
        } else if z < 3 + thick {
            1
        } else {
            0
        }
    }
}

/// The slab's bending stress against the rock mass's tensile strength, computed here from the closed form (a beam clamped at
/// both ends, a slab as wide as the box): the engine must agree on which spans stand.
fn slab_stands(rock: &Comp, span: i32, thick: i32, gsi: f64) -> bool {
    let p = Props::of(rock);
    let g = world_gravity(&Settings::of(22));
    let l = f64::from(span) * 4.0;
    let t = (f64::from(thick) * 4.0).min(l);
    let s = 0.5 * p.density * g * l * l / t;
    s <= p.rock_mass(gsi, 0.0).sigma_t
}

#[test]
fn a_long_thin_slab_falls_and_a_short_one_stands() {
    if realm().is_none() {
        return;
    }
    let rock = limestone(0.05);
    let sc = scene(rock.clone());
    let gsi = sc.params(8).gsi;
    let (mut stood, mut fell) = (0, 0);
    println!("[mechanics] limestone (5 % pores) sigma_t of the mass at GSI {gsi}: {:.3} MPa", Props::of(&rock).rock_mass(gsi, 0.0).sigma_t / 1e6);
    for thick in [1, 2, 4] {
        for span in [1, 2, 3, 4, 6, 8] {
            let c = sc.run(trench(span, thick), &[[span / 2, 0, 0]], 8);
            let want = slab_stands(&rock, span, thick, gsi);
            // a slab that stands moves nothing; one that fails drops its underside first (the first fall is a Roof)
            let first_pass_fails = c.fallen.iter().any(|f| f.why == Why::Roof);
            println!(
                "[mechanics]   span {:>2} m thick {:>2} m: closed form {:<5} engine {:<5} (fallen {} cells, {} passes)",
                span * 4,
                thick * 4,
                if want { "stands" } else { "falls" },
                if c.fallen.is_empty() { "stands" } else { "falls" },
                c.fallen.len(),
                c.passes
            );
            assert_eq!(!want, first_pass_fails || (!want && !c.fallen.is_empty()), "span {span} thick {thick}");
            if want {
                assert!(c.fallen.is_empty(), "span {span} thick {thick} should stand: {:?}", kinds(&c));
                stood += 1;
            } else {
                fell += 1;
            }
        }
    }
    assert!(stood >= 4 && fell >= 4, "the grid has both: stood {stood}, fell {fell}");
    // the headline: a 1-voxel (4 m) slab over 32 m falls; over 8 m it stands (limestone with 5 % pores)
    assert!(!sc.run(trench(8, 1), &[[4, 0, 0]], 12).fallen.is_empty());
    assert!(sc.run(trench(2, 1), &[[1, 0, 0]], 8).fallen.is_empty());
}

#[test]
fn mass_is_conserved_through_a_collapse() {
    if realm().is_none() {
        return;
    }
    let sc = scene(limestone(0.05));
    let c = sc.run(trench(8, 1), &[[4, 0, 0]], 12);
    let (fell, lies) = c.balance();
    assert!(fell > 0.0, "something fell");
    assert!((fell - lies).abs() < 1e-9 * fell, "fell {fell} kg, lies {lies} kg");
    // the rubble is the rock's own, bulked: the heaps' volume is the fallen rock's times the bulking (nothing left the box)
    let rho = sc.mech.props(0).density;
    let vol_fell = fell / rho;
    let vol_heaps: f64 = c.landed.iter().map(|l| l.kg.iter().map(|k| k.1).sum::<f64>() / (rho / BULKING_ROCK)).sum();
    println!(
        "[mechanics] {} cells ({:.2e} kg) fell, heaps hold {:.3e} m3 of rubble for {:.3e} m3 of rock, escaped {:.1} kg, {} passes",
        c.fallen.len(),
        fell,
        vol_heaps,
        vol_fell,
        c.escaped_kg,
        c.passes
    );
    if c.escaped_kg == 0.0 {
        assert!((vol_heaps / vol_fell - BULKING_ROCK).abs() < 1e-6);
    }
    assert!(c.landed.iter().all(|l| l.kg.iter().all(|k| k.0 == 0)), "the rubble's composition is the rock's");
}

/// The rubble of a roof fills the void it fell into and holds the rest up: a thick roof of weak rock over a low void
/// collapses a layer or two and stops, not all the way to the sky.
#[test]
fn rubble_that_fills_the_void_stops_the_collapse() {
    if realm().is_none() {
        return;
    }
    let sc = scene(limestone(0.25));
    // 6 cells (24 m) wide, one cell (4 m) high, 10 cells (40 m) of roof over it
    let f = |x: i32, _y: i32, z: i32| -> u8 {
        if z < 0 {
            1
        } else if z < 1 {
            u8::from(!(0..6).contains(&x))
        } else if z < 11 {
            1
        } else {
            0
        }
    };
    let c = sc.run(f, &[[3, 0, 0]], 8);
    let (fell, lies) = c.balance();
    let top_fallen = c.fallen.iter().map(|x| x.at[2]).max().unwrap_or(-1);
    println!(
        "[mechanics] weak thick roof over a low void: {} cells fell up to layer {top_fallen} of 10, {} passes, balance {fell:.0}/{lies:.0}",
        c.fallen.len(),
        c.passes
    );
    assert!(!c.fallen.is_empty(), "the weak roof fails at 24 m");
    assert!(top_fallen < 6, "the rubble choked the collapse well under the surface (layer {top_fallen})");
    assert!(c.passes < 30);
    assert!((fell - lies).abs() < 1e-9 * fell);
}

#[test]
fn an_overhang_past_its_reach_falls() {
    if realm().is_none() {
        return;
    }
    let rock = limestone(0.05);
    let sc = scene(rock.clone());
    let p = Props::of(&rock);
    let g = sc.mech.gravity;
    let st = p.rock_mass(sc.params(8).gsi, 0.0).sigma_t;
    // a cliff in x < 0, a shelf one cell thick and one cell wide jutting `l` cells out at z = 5
    let shelf = |l: i32| {
        move |x: i32, y: i32, z: i32| -> u8 {
            if z < 0 || (x < 0 && z < 6) {
                1
            } else if z == 5 && (0..l).contains(&x) && y == 0 {
                1
            } else {
                0
            }
        }
    };
    for l in 1..=4 {
        let len = f64::from(l) * 4.0;
        let stress = 3.0 * p.density * g * len * len / len.min(4.0);
        let c = sc.run(shelf(l), &[[l, 0, 5]], 8);
        println!(
            "[mechanics] shelf {len:.0} m: closed form {:.3} MPa vs {:.3} MPa -> engine {}",
            stress / 1e6,
            st / 1e6,
            if c.fallen.is_empty() { "stands" } else { "falls" }
        );
        assert_eq!(c.fallen.is_empty(), stress <= st, "shelf of {l}");
        if !c.fallen.is_empty() {
            assert!(c.fallen.iter().any(|f| f.why == Why::Cantilever));
        }
    }
}

#[test]
fn a_long_stalactite_snaps_and_a_short_one_hangs() {
    if realm().is_none() {
        return;
    }
    let rock = limestone(0.05);
    let sc = scene(rock.clone());
    let p = Props::of(&rock);
    let st = p.rock_mass(sc.params(8).gsi, 0.0).sigma_t;
    let g = sc.mech.gravity;
    // a chamber 3 x 3 cells wide and 20 cells high in rock, a column hanging `n` cells from its roof along its axis
    let hang = |n: i32| {
        move |x: i32, y: i32, z: i32| -> u8 { if z < 0 || z >= 20 || x.abs() > 1 || y.abs() > 1 || (x == 0 && y == 0 && z >= 20 - n) { 1 } else { 0 } }
    };
    for n in [1, 2, 3, 5, 8] {
        let w = f64::from(n) * 4.0 * p.density * g;
        let c = sc.run(hang(n), &[[0, 0, 20 - n]], n + 3);
        let pend = c.fallen.iter().any(|f| f.why == Why::Pendant);
        println!("[mechanics] stalactite {} m: weight {:.3} MPa vs {:.3} MPa -> pendant fall {pend} ({:?})", n * 4, w / 1e6, st / 1e6, kinds(&c));
        assert_eq!(pend, w > st, "stalactite of {n} cells");
    }
}

#[test]
fn a_block_with_nothing_to_hold_it_falls_to_the_ground() {
    if realm().is_none() {
        return;
    }
    let sc = scene(limestone(0.05));
    let f = |x: i32, y: i32, z: i32| -> u8 { if z < 0 || (x == 0 && y == 0 && (3..5).contains(&z)) { 1 } else { 0 } };
    let c = sc.run(f, &[[0, 0, 3]], 8);
    assert_eq!(c.fallen.len(), 2);
    assert!(c.fallen.iter().all(|f| f.why == Why::Orphan));
    let (fell, lies) = c.balance();
    assert!((fell - lies).abs() < 1e-9 * fell);
    assert!(!c.landed.is_empty() && c.escaped_kg == 0.0 || c.escaped_kg > 0.0);
}

#[test]
fn a_slender_pillar_crushes_under_a_deep_load_and_stands_under_a_light_one() {
    if realm().is_none() {
        return;
    }
    let rock = limestone(0.05);
    let sc = scene(rock.clone());
    // rooms 2 cells (8 m) wide between ribs of rock one cell (4 m) thick, 2 cells (8 m) high, roof from layer 2 up to layer `top`
    let rp = |top: i32| {
        move |x: i32, y: i32, z: i32| -> u8 {
            if z < 0 {
                1
            } else if z < 2 {
                u8::from(x.rem_euclid(3) == 0)
            } else if z < top {
                1
            } else {
                0
            }
        }
    };
    let p = Props::of(&rock);
    let cm = p.rock_mass(sc.params(4).gsi, 0.0).sigma_cm;
    println!("[mechanics] rock mass compressive strength {:.1} MPa, pillar factor {:.3}", cm / 1e6, collapse::pillar_factor(0.5));
    // light: 6 cells (24 m) of roof, no cover read above
    let mut light = sc.params(4);
    light.cover = 0;
    let c1 = collapse::settle(&sc.mech, |q| sc.cell(rp(8)(q[0], q[1], q[2])), &[[0, 0, 0]], &light);
    // deep: the same rooms with a column of rock above the box that the cover reads, 80 cells (320 m)
    let deep = |x: i32, y: i32, z: i32| -> u8 { if z >= 8 { 1 } else { rp(8)(x, y, z) } };
    let mut heavy = sc.params(4);
    heavy.cover = 80;
    let c2 = collapse::settle(&sc.mech, |q| sc.cell(deep(q[0], q[1], q[2])), &[[0, 0, 0]], &heavy);
    let crush = |c: &collapse::Collapse| c.fallen.iter().filter(|f| f.why == Why::Crush).count();
    println!(
        "[mechanics] pillars under 24 m of roof: {} crushed, {} fell; under 320 m: {} crushed, {} fell",
        crush(&c1),
        c1.fallen.len(),
        crush(&c2),
        c2.fallen.len()
    );
    assert!(c1.fallen.is_empty(), "the light rooms stand: {:?}", kinds(&c1));
    assert!(crush(&c2) > 0, "{:?}", kinds(&c2));
}

// ───────────────────────── loose ground ─────────────────────────

/// Sand dumped on a flat floor slumps to its angle of repose: the cone's volume is the dump's, its slope the sand's 34 degrees.
#[test]
fn sand_piles_to_its_angle_of_repose() {
    if realm().is_none() {
        return;
    }
    let sc = scene(limestone(0.05));
    // a disc of sand of radius 3 cells and 3 cells high on the floor
    let f = |x: i32, y: i32, z: i32| -> u8 {
        if z < 0 {
            1
        } else if z < 3 && x * x + y * y <= 9 {
            2
        } else {
            0
        }
    };
    let cells = (0..3).flat_map(|z| (-3..=3).flat_map(move |y| (-3..=3).map(move |x| (x, y, z)))).filter(|&(x, y, z)| f(x, y, z) == 2).count();
    let dump: Vec<P3> = (0..3).flat_map(|z| (-3..=3).flat_map(move |y| (-3..=3).map(move |x| [x, y, z]))).filter(|q| f(q[0], q[1], q[2]) == 2).collect();
    let c = sc.run(f, &dump, 12);
    let (fell, lies) = c.balance();
    let sand_kg = cells as f64 * sc.mech.props(1).density * 64.0;
    println!(
        "[mechanics] sand disc of {cells} cells ({sand_kg:.3e} kg): {} slumped, heaps {} columns, escaped {:.1} kg, {} passes, {} cells read",
        c.fallen.len(),
        c.landed.len(),
        c.escaped_kg,
        c.passes,
        c.examined
    );
    // everything that slumped lies in heaps (or left the box), and what slumped plus what stayed is the dump
    assert!((fell - lies).abs() < 1e-9 * fell.max(1.0));
    // the surface: the sand left standing, plus the heaps on it
    let vox = 4.0;
    let mut top = std::collections::HashMap::<(i32, i32), f64>::new();
    for y in -12..=12 {
        for x in -12..=12 {
            if f(x, y, 0) == 2 {
                let slumped = c.fallen.iter().filter(|q| q.at[0] == x && q.at[1] == y).count() as i32;
                let h = (0..3).filter(|&z| f(x, y, z) == 2).count() as i32 - slumped;
                top.insert((x, y), f64::from(h) * vox);
            }
        }
    }
    for l in &c.landed {
        *top.entry((l.at[0], l.at[1])).or_insert(0.0) += l.height_m;
    }
    let tan = 34.0f64.to_radians().tan();
    // no slope between neighbouring columns steeper than the angle of repose
    let mut worst = 0.0f64;
    for (&(x, y), &h) in &top {
        for (dx, dy) in [(1, 0), (0, 1), (1, 1), (1, -1)] {
            if let Some(&h2) = top.get(&(x + dx, y + dy)) {
                let d = vox * f64::from(dx * dx + dy * dy).sqrt();
                worst = worst.max((h - h2).abs() / d);
            }
        }
    }
    let hmax = top.values().cloned().fold(0.0, f64::max);
    let base = top.values().filter(|&&h| h > 0.05).count() as f64 * vox * vox;
    let radius = (base / std::f64::consts::PI).sqrt();
    let vol: f64 = top.values().sum::<f64>() * vox * vox;
    println!(
        "[mechanics] steepest slope {:.3} (tan 34 deg = {tan:.3}); height {hmax:.1} m, base radius {radius:.1} m, volume {vol:.0} m3 (dump {:.0} m3)",
        worst,
        cells as f64 * 64.0
    );
    assert!(worst <= tan * 1.02 + 1e-6, "steepest {worst} vs {tan}");
    // volume of the sand is conserved (escaped none)
    assert!((vol - cells as f64 * 64.0).abs() < 0.02 * vol, "volume {vol}");
    // and the pile reached its angle: a cone of this volume at 34 degrees is 13 m high; the lattice and the stairs of the disc keep it within a third
    let cone_h = (3.0 * vol * tan * tan / std::f64::consts::PI).powf(1.0 / 3.0);
    assert!(hmax > 0.6 * cone_h && hmax < 1.25 * cone_h, "height {hmax} vs the cone's {cone_h}");
}

#[test]
fn a_sand_wall_beside_a_dug_pit_slumps_into_it() {
    if realm().is_none() {
        return;
    }
    let sc = scene(limestone(0.05));
    // sand 5 cells deep on a rock floor, a pit dug through all of it at x = 0 across the box
    let f = |x: i32, _y: i32, z: i32| -> u8 {
        if z < 0 {
            1
        } else if z < 5 && x != 0 {
            2
        } else {
            0
        }
    };
    let c = sc.run(f, &[[0, 0, 0], [0, 0, 1], [0, 0, 2], [0, 0, 3], [0, 0, 4]], 6);
    let (fell, lies) = c.balance();
    println!("[mechanics] a 20 m sand wall beside a 4 m pit: {} cells slumped, heaps {}, escaped {:.0} kg", c.fallen.len(), c.landed.len(), c.escaped_kg);
    assert!(c.fallen.iter().any(|q| q.why == Why::Slump) && !c.landed.is_empty());
    assert!((fell - lies).abs() < 1e-9 * fell);
    // the heap spills into the pit
    assert!(c.landed.iter().any(|l| l.at[0] == 0 && l.height_m > 0.0));
}

// ───────────────────────── the realm's own caves ─────────────────────────

fn world22() -> Option<&'static Voxels> {
    static V: OnceLock<Voxels> = OnceLock::new();
    realm()?;
    Some(V.get_or_init(|| Voxels::new(Settings::of(22), Spec::default())))
}

/// What a passage is made of and how deep it lies, at one place along it.
struct Site {
    at: (f64, f64),
    zc: f64,
    w: f64,
    h: f64,
    ground: f64,
    cover: f64,
    soil: f64,
    roof: CompId,
}

fn site_of(v: &Voxels, mk: &Makeup, g: &voxel::Seg) -> Option<Site> {
    let (mx, my) = ((g.a[0] + g.b[0]) / 2.0, (g.a[1] + g.b[1]) / 2.0);
    let zc = (g.a[2] + g.b[2]) / 2.0;
    let col = v.column(mx, my, true);
    let crown = zc + g.h / 2.0;
    let soil = col.soil + col.sand;
    let z = crown + 2.0;
    let mat = v.mat_in(&col, z);
    if !voxel::is_solid(mat) || mat == REGOLITH_MAT || mat == SAND || col.ground - crown < 8.0 {
        return None;
    }
    let roof = mk.comp_at(mat, mx, my, z, col.ground - z);
    Some(Site { at: (mx, my), zc, w: g.w, h: g.h, ground: col.ground, cover: col.ground - crown - soil, soil, roof })
}

const REGOLITH_MAT: Mat = voxel::REGOLITH;

/// What a voxel of the realm is, cached by column.
struct Lattice<'a> {
    v: &'a Voxels,
    mk: &'a Makeup,
    cols: std::cell::RefCell<std::collections::HashMap<(i32, i32), voxel::Column>>,
}

impl Lattice<'_> {
    fn cell(&self, p: P3) -> Cell {
        let (mx, my, mz) = self.v.metres(p[0], p[1], p[2]);
        let mut cols = self.cols.borrow_mut();
        let col = cols.entry((p[0], p[1])).or_insert_with(|| self.v.column(mx, my, true));
        let mat = self.v.mat_in(col, mz);
        Cell { mat, comp: self.mk.comp_at(mat, mx, my, mz, col.ground - mz) }
    }
}

/// The realm's dry passages: sampled along their length, each checked three ways under the rock mass of a GSI: a flat roof
/// (the voxel model's: beam theory on the slab over the opening), the arch the passage really is (an ellipse in ground under
/// its own weight, Inglis), and the voxel lattice itself run through `settle` as if a player had just dug it.
#[test]
fn the_realms_dry_caves_under_their_real_roofs() {
    let (Some(v), Some(mk)) = (world22(), realm()) else { return };
    let g = world_gravity(&Settings::of(22));
    let mech = Mechanics::new(mk, g);
    // sample: every dry passage network, a few pieces each, spread over the realm
    let dry: Vec<&voxel::Passages> = v.caves.iter().filter(|p| !p.cave.flooded && !p.cave.mouth).collect();
    println!("[caves] {} dry passage networks of {}", dry.len(), v.caves.len());
    let mut sites: Vec<Site> = Vec::new();
    let mut seen = std::collections::HashSet::new();
    let stride = (dry.len() / 70).max(1);
    for (i, p) in dry.iter().enumerate().step_by(stride) {
        for k in [p.segs.len() / 5, p.segs.len() / 2, 4 * p.segs.len() / 5] {
            if let Some(seg) = p.segs.get(k).and_then(|s| site_of(v, mk, s)) {
                let key = ((seg.at.0 / 8.0) as i64, (seg.at.1 / 8.0) as i64, (seg.zc / 4.0) as i64);
                if seen.insert(key) && sites.len() < 120 {
                    sites.push(seg);
                }
            }
        }
        let _ = i;
    }
    println!("[caves] {} sites sampled", sites.len());
    assert!(sites.len() >= 30, "enough sites");
    let lat = Lattice { v, mk, cols: Default::default() };
    for gsi in [50.0, 65.0, 80.0] {
        let (mut flat_fail, mut arch_fail, mut lat_fail, mut n) = (0, 0, 0, 0);
        let (mut shelf, mut roof_thick, mut crush, mut other) = (0, 0, 0, 0);
        let mut worst_lines: Vec<(f64, String)> = Vec::new();
        let mut spans: Vec<f64> = Vec::new();
        let mut by_rock: std::collections::BTreeMap<String, [usize; 4]> = Default::default();
        let mut depths = Vec::new();
        for s in &sites {
            let p = mech.props(s.roof);
            if !p.solid || p.loose.is_some() {
                continue;
            }
            n += 1;
            let rm = p.rock_mass(gsi, 0.0);
            // the loose cover adds its weight, the rock's thickness is what resists
            let rock_t = s.cover.max(0.0);
            let flat = collapse::roof_check(p.density, g, rock_t, s.w, 1.0e4, 2, 2, 4.0, rm.sigma_t);
            let depth = s.ground - s.zc;
            let sv = p.density * g * (depth - s.soil) + 1700.0 * g * s.soil;
            let (wall, crown) = collapse::opening_stress(s.w / 2.0, s.h / 2.0, sv, sv);
            let arch_ok = wall.max(crown) <= rm.sigma_cm && crown >= -rm.sigma_t;
            // the lattice: the void cell at the site, settled with the world's own gravity
            let (ix, iy) = ((s.at.0 / 4.0).floor() as i32, (s.at.1 / 4.0).floor() as i32);
            let iz = v.z_of(s.zc);
            let mut prm = collapse::Params::new(4.0, g);
            prm.reach = 8;
            prm.cover = 16;
            prm.gsi = gsi;
            let c = collapse::settle(&mech, |q| lat.cell(q), &[[ix, iy, iz]], &prm);
            let (fell, lies) = c.balance();
            assert!((fell - lies).abs() <= 1e-9 * fell.max(1.0), "mass at {:?}", s.at);
            let lat_ok = c.fallen.is_empty();
            if gsi == 65.0 && !lat_ok && worst_lines.len() < 400 {
                let mut cnt: std::collections::BTreeMap<String, usize> = Default::default();
                for f in &c.fallen {
                    *cnt.entry(format!("{:?}", f.why)).or_default() += 1;
                }
                let worst = c.fallen.iter().max_by(|a, b| a.ratio.total_cmp(&b.ratio)).unwrap();
                worst_lines.push((worst.ratio, format!("[caves]   lattice falls at ({:.0}, {:.0}) depth {:.0} m, passage {:.1} x {:.1} m: {:?} in {} passes; worst {:?} demand/capacity {:.2}, span {:.0} m, slab {:.0} m thick, rock {}", s.at.0, s.at.1, s.ground - s.zc, s.w, s.h, cnt, c.passes, worst.why, worst.ratio, worst.span_m, worst.thick_m, mk.comp(s.roof).name)));
                spans.push(worst.span_m);
                shelf += usize::from(worst.why == Why::Roof && worst.thick_m <= 4.0 + 1e-9);
                roof_thick += usize::from(worst.why == Why::Roof && worst.thick_m > 4.0 + 1e-9);
                crush += usize::from(worst.why == Why::Crush);
                other += usize::from(!matches!(worst.why, Why::Roof | Why::Crush));
            }
            flat_fail += usize::from(flat.factor() < 1.0);
            arch_fail += usize::from(!arch_ok);
            lat_fail += usize::from(!lat_ok);
            let e = by_rock.entry(format!("{} (phi {:.2})", mk.comp(s.roof).name, p.porosity)).or_default();
            e[0] += 1;
            e[1] += usize::from(flat.factor() < 1.0);
            e[2] += usize::from(!arch_ok);
            e[3] += usize::from(!lat_ok);
            depths.push(depth);
        }
        depths.sort_by(|a, b| a.total_cmp(b));
        println!(
            "[caves] GSI {gsi}: {n} sites, depth to the passage {:.0}..{:.0} m (median {:.0}); flat roof fails {flat_fail}, arched passage fails {arch_fail}, voxel lattice drops cells at {lat_fail}",
            depths[0],
            depths[depths.len() - 1],
            depths[depths.len() / 2]
        );
        if gsi == 65.0 {
            println!(
                "[caves]   the lattice's worst failure at each of those {lat_fail} sites: a one-voxel shelf {shelf}, a thicker slab {roof_thick}, a crushed pillar {crush}, other {other}"
            );
            spans.sort_by(|a, b| a.total_cmp(b));
            if !spans.is_empty() {
                println!(
                    "[caves]   the spans that failed: median {:.0} m, largest {:.0} m (a passage is {:.1} m wide)",
                    spans[spans.len() / 2],
                    spans[spans.len() - 1],
                    sites[0].w
                );
            }
            worst_lines.sort_by(|a, b| b.0.total_cmp(&a.0));
            for (_, l) in worst_lines.iter().take(4) {
                println!("{l}");
            }
            for (k, e) in &by_rock {
                println!("[caves]   roof {k}: {} sites, flat fails {}, arch fails {}, lattice falls {}", e[0], e[1], e[2], e[3]);
            }
        }
    }
    // the weakest mass (lowest GSI) at which each sampled passage stands, by the flat roof and by the arch
    let mut need: Vec<(f64, f64)> = Vec::new();
    for s in &sites {
        let p = mech.props(s.roof);
        if !p.solid || p.loose.is_some() {
            continue;
        }
        let depth = s.ground - s.zc;
        let sv = p.density * g * (depth - s.soil) + 1700.0 * g * s.soil;
        let (wall, crown) = collapse::opening_stress(s.w / 2.0, s.h / 2.0, sv, sv);
        let mut flat_gsi = 100.0;
        let mut arch_gsi = 100.0;
        for gsi in (20..=100).step_by(5).map(f64::from) {
            let rm = p.rock_mass(gsi, 0.0);
            if flat_gsi == 100.0 && collapse::roof_check(p.density, g, s.cover.max(0.0), s.w, 1.0e4, 2, 2, 4.0, rm.sigma_t).factor() >= 1.0 {
                flat_gsi = gsi;
            }
            if arch_gsi == 100.0 && wall.max(crown) <= rm.sigma_cm {
                arch_gsi = gsi;
            }
        }
        need.push((flat_gsi, arch_gsi));
    }
    let q = |f: fn(&(f64, f64)) -> f64, frac: f64| {
        let mut v: Vec<f64> = need.iter().map(f).collect();
        v.sort_by(|a, b| a.total_cmp(b));
        v[((v.len() - 1) as f64 * frac) as usize]
    };
    println!(
        "[caves] the GSI a passage needs to stand: flat roof median {} 90th {} max {}; arch median {} 90th {} max {}",
        q(|x| x.0, 0.5),
        q(|x| x.0, 0.9),
        q(|x| x.0, 1.0),
        q(|x| x.1, 0.5),
        q(|x| x.1, 0.9),
        q(|x| x.1, 1.0)
    );
}

// ───────────────────────── seed 22's own compositions, and what it all costs ─────────────────────────

#[test]
fn seed_22_property_table_and_costs() {
    let Some(mk) = realm() else { return };
    let g = world_gravity(&Settings::of(22));
    let t0 = std::time::Instant::now();
    let mech = Mechanics::new(mk, g);
    let book = t0.elapsed();
    println!(
        "[mechanics] the book of {} compositions at {g:.2} m/s2: {:.1} ms ({:.1} us each)",
        mech.len(),
        book.as_secs_f64() * 1e3,
        book.as_secs_f64() * 1e6 / mech.len() as f64
    );
    let mut seen = std::collections::HashSet::new();
    for (i, c) in mk.comps.iter().enumerate() {
        if !matches!(c.source, crate::world::makeup::Source::Bed(..)) || c.name.contains("pores full") || !seen.insert(c.name.clone()) {
            continue;
        }
        let p = mech.props(i as CompId);
        let rm = p.rock_mass(65.0, 0.0);
        let steel = Tool::TIERS[3];
        println!(
            "[table] {:<44} {:>5.0} kg/m3 phi {:.2} | UCS {:>6.1} MPa tens {:>5.2} E {:>5.1} GPa nu {:.2} c {:>5.1} MPa phi {:>4.1} deg | mass(GSI 65): tens {:.2} MPa comp {:>5.1} MPa | Mohs {:.1} abr {:.2} | k {:.2} cp {:>4.0} kappa {:.2e} | breaks {:>5.0} solidus {:>5.0} liquidus {:>5.0} C | dig {:.2e} J/m3, steel {:.2e} s/voxel",
            c.name,
            p.density,
            p.porosity,
            p.ucs / 1e6,
            p.tensile / 1e6,
            p.young / 1e9,
            p.poisson,
            p.cohesion / 1e6,
            p.friction_deg,
            rm.sigma_t / 1e6,
            rm.sigma_cm / 1e6,
            p.mohs_hard,
            p.abrasion,
            p.cond,
            p.cp,
            p.diffusivity,
            p.t_break_c,
            p.t_solidus_c,
            p.t_liquidus_c,
            p.dig_energy_j(1.0, g),
            p.dig_seconds(&steel, 4.0, g)
        );
    }
    for (name, id) in [("sand", mk.fixed(SAND)), ("regolith", mk.fixed(voxel::REGOLITH))] {
        let p = mech.props(id);
        println!("[table] {name:<44} {:>5.0} kg/m3 phi {:.2} | repose {:?} | k {:.2} cp {:.0}", p.density, p.porosity, p.loose, p.cond, p.cp);
    }
    // the cost of an edit
    let sc = scene(limestone(0.05));
    for reach in [6, 8, 12, 16] {
        let t = std::time::Instant::now();
        let c = sc.run(trench(10, 1), &[[5, 0, 0]], reach);
        println!(
            "[mechanics] reach {reach}: {} cells read, {} fell in {} passes, {:.1} ms",
            c.examined,
            c.fallen.len(),
            c.passes,
            t.elapsed().as_secs_f64() * 1e3
        );
    }
    let t = std::time::Instant::now();
    let c = sc.run(|_, _, z| u8::from(z < 0), &[[0, 0, 0]], 12);
    println!("[mechanics] a harmless edit (reach 12): {} cells read, {:.1} ms", c.examined, t.elapsed().as_secs_f64() * 1e3);
    assert!(book.as_secs_f64() < 2.0);
}
