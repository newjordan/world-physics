use super::process::{recipes, Product, Thing};
use super::*;

/// A bed's dry composition over a square kilometre of its column's sample (what `makeup::comp_of_bed` was, used by nothing else).
fn comp_of_bed(b: &BedRec, mat: Mat, source: Source, ore_g: Option<&[f64; N_EL]>) -> Comp {
    comp_of_bed_in(b, 1.0e6, mat, source, ore_g, &[], None)
}

/// A small hand-made column: a granite (quartz, feldspars, mica), a basalt flow with glass, a limestone, a shale, a
/// regolith on top, with an ore record and a zircon find.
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
    };
    Strata { seed: 22, grid_n: 8, area_m2: 1.0e6, cols: vec![col] }
}

#[test]
fn the_strata_bake_reads_back_as_written() {
    let s = strata();
    assert_eq!(Strata::from_bytes(&s.to_bytes()).expect("reads"), s);
}

#[test]
fn every_composition_is_whole_and_of_its_class() {
    let mk = Makeup::new(strata());
    println!("{} compositions", mk.comps.len());
    for c in &mk.comps {
        let m: f64 = c.minerals.iter().map(|x| x.1).sum();
        let e: f64 = c.el.iter().sum();
        println!("  {:<44} {:>6.0} kg/m3  minerals {:.4}  elements {:.4}  {:?}", c.name, c.density, m, e, c.source);
        assert!((m - 1.0).abs() < 1e-6, "{}: mineral fractions sum to one ({m})", c.name);
        assert!((e - 1.0).abs() < 1e-6, "{}: element fractions sum to one ({e})", c.name);
        assert!(c.density > 0.5 && c.density < 20_000.0, "{}: density {}", c.name, c.density);
    }
}

#[test]
fn the_beds_class_as_the_voxels_rocks() {
    let s = strata();
    let mk = Makeup::new(s.clone());
    let rocks: Vec<Option<Rock>> = s.cols[0].beds.iter().map(|b| rock_of(b, &comp_of_bed(b, voxel::ROCK0, Source::Judgment, None))).collect();
    assert_eq!(rocks, vec![Some(Rock::Granite), Some(Rock::Basalt), Some(Rock::Limestone), Some(Rock::Shale), None]);
    // a voxel of granite under the column takes the column's granite (deep), its limestone the limestone
    let (mx, my) = (4500.0, 4500.0);
    let g = mk.comp(mk.comp_at(voxel::rock_mat(Rock::Granite), mx, my, -2000.0, 2400.0));
    assert!(matches!(g.source, Source::Bed(0, 0) | Source::Lode(0) | Source::Pocket(0)), "granite from its bed: {:?}", g.source);
    let l = mk.comp(mk.comp_at(voxel::rock_mat(Rock::Limestone), mx, my, 0.0, 150.0));
    assert!(l.mineral(Mineral::Phase(Phase::Calcite)) > 0.9, "limestone is calcite");
    // a rock the column has none of takes the column's own bed at that depth: the chemistry wins over the geology's name
    let m = mk.comp(mk.comp_at(voxel::rock_mat(Rock::Marble), mx, my, 0.0, 150.0));
    assert!(matches!(m.source, Source::Bed(0, _)), "marble the column lacks: its bed at 150 m, {:?}", m.source);
    assert_eq!(m.mat, voxel::rock_mat(Rock::Limestone), "the chemistry's rock at 150 m is the limestone");
    // the waters, the air and the deep resolve to their own class
    for mat in [AIR, SEA, FRESH, MANTLE, TRANSITION, LOWER_MANTLE, CORE, INNER_CORE, REGOLITH, SAND] {
        let c = mk.comp(mk.comp_at(mat, mx, my, 0.0, 1.0));
        assert_eq!(c.mat, mat, "{} for mat {mat}", c.name);
    }
    // every rock voxel over a column with beds resolves to that column's own chemistry
    for r in ROCKS {
        for depth in [5.0, 400.0, 1500.0, 2500.0, 9000.0] {
            let c = mk.comp(mk.comp_at(voxel::rock_mat(r), mx, my, -depth, depth));
            assert!(matches!(c.source, Source::Bed(0, _) | Source::Lode(0) | Source::Pocket(0)), "{} at {depth} m: {:?}", r.name(), c.source);
        }
    }
    // a column with no rock beds falls back to the realm's mean of the rock, else a textbook mode (marked)
    let mut empty = strata();
    empty.cols[0].beds.retain(|b| b.kind == Kind::Regolith);
    let mk2 = Makeup::new(empty);
    let g = mk2.comp(mk2.comp_at(voxel::rock_mat(Rock::Granite), mx, my, 0.0, 100.0));
    assert!(matches!(g.source, Source::RealmMean(_) | Source::Judgment), "{:?}", g.source);
}

#[test]
fn the_veins_hold_exactly_the_columns_ore() {
    let s = strata();
    let mk = Makeup::new(s.clone());
    let lode = mk.comps.iter().find(|c| matches!(c.source, Source::Lode(0))).expect("a lode");
    // the ore's grams over the igneous beds' grams at the vein share
    let ig: f64 = s.cols[0].beds[..2].iter().map(|b| comp_of_bed(b, 0, Source::Judgment, None).density * b.thick_m * s.area_m2 * 1000.0).sum();
    let cu_g = s.cols[0].ore[El::Cu as usize] * 63.546;
    let vein_g = ig * VEIN_SHARE;
    let want = cu_g / vein_g;
    println!("copper in the veins: {:.4} wt% (the column's {:.3e} g of Cu in {:.3e} g of vein)", lode.frac(El::Cu) * 100.0, cu_g, vein_g);
    assert!((lode.frac(El::Cu) / want - 1.0).abs() < 0.02, "Cu grade {} against {}", lode.frac(El::Cu), want);
    // and the veins take about the share of the host they are meant to
    let (mut hit, mut n) = (0, 0);
    for i in 0..60 {
        for j in 0..60 {
            for k in 0..20 {
                let (x, y, z) = (4000.0 + i as f64 * 7.3, 4000.0 + j as f64 * 6.1, -1200.0 - k as f64 * 9.7);
                n += 1;
                if mk.in_vein(x, y, z, 0) {
                    hit += 1;
                }
            }
        }
    }
    let share = hit as f64 / n as f64;
    println!("vein share sampled: {share:.4} (meant {VEIN_SHARE})");
    assert!(share > VEIN_SHARE * 0.5 && share < VEIN_SHARE * 2.0);
}

#[test]
fn the_deep_is_the_seeds_own_body() {
    let mk = Makeup::new(strata());
    let core = mk.comp(mk.fixed(CORE));
    let upper = mk.comp(mk.fixed(MANTLE));
    println!("core Fe {:.1} Ni {:.1} S {:.2} wt%; mantle Mg {:.1} Si {:.1} Fe {:.1} O {:.1} wt%", core.frac(El::Fe) * 100.0, core.frac(El::Ni) * 100.0, core.frac(El::S) * 100.0, upper.frac(El::Mg) * 100.0, upper.frac(El::Si) * 100.0, upper.frac(El::Fe) * 100.0, upper.frac(El::O) * 100.0);
    assert!(core.frac(El::Fe) > 0.6, "the core is iron");
    assert!(upper.frac(El::O) > 0.3 && upper.frac(El::Mg) > 0.1 && upper.frac(El::Si) > 0.1, "the mantle is a magnesian silicate");
}

#[test]
fn every_recipe_balances_and_a_chain_conserves_mass() {
    for r in recipes() {
        assert!(r.balanced(), "{} balances", r.name);
    }
    // limestone to clinker, by way of a stock: the mass in is the mass out
    let all = recipes();
    let clinker = all.iter().find(|r| r.name == "burn cement clinker").unwrap();
    let mut stock = vec![(Thing::Mineral(Mineral::Phase(Phase::Calcite)), 30.0), (Thing::Mineral(Mineral::Phase(Phase::Quartz)), 10.0)];
    let mass = |s: &Vec<(Thing, f64)>| s.iter().map(|x| x.0.molar_mass().unwrap() * x.1).sum::<f64>();
    let before = mass(&stock);
    clinker.run(&mut stock, 10.0).expect("enough stock");
    assert!((mass(&stock) - before).abs() < 1e-6 * before);
    assert!(stock.iter().any(|x| x.0 == Thing::Product(Product::Clinker) && (x.1 - 10.0).abs() < 1e-9));
    // and a recipe refuses to run short
    assert!(clinker.run(&mut stock, 1.0).is_err());
}

// ───────────────────────── the waters, the salts, the pores, the deep's iron ─────────────────────────

/// The hand-made bake with water: four columns 8 km apart. Column 0 (the one above) a land column whose table stands 20 m under
/// the ground, 100 m over the sea, so the interface is far below; column 1 a closed basin's pan column (an evaporite bed of halite
/// and a trona the phase table has no entry for, the pan's bittern); column 2 on the sea floor; column 3 a coastal land column
/// (table 4.5 m under the ground, 0.5 m over the sea). A sea (the Reference-Composition vector), rivers, one pan.
fn bake_wet() -> Bake {
    let mut st = strata();
    let bed = |kind: Kind, name: &str, thick: f64, phases: Vec<(Phase, i64)>| BedRec { kind, meta: false, name: name.into(), thick_m: thick, porosity_pm: 100, grain_log2_um: 6, pore_water_mol: 0, phases, glass: [0; N_EL] };
    let n0 = st.cols[0].beds.len();
    let mut cc0 = ColChem { beds: vec![BedChem::default(); n0], elev_m: 120.0, ..ColChem::default() };
    cc0.water = Some(WaterRec { z_m: 120.0, head_m: 100.0, depth_m: 20.0, spring: false, recharge_m_yr: 0.05, runoff_m_yr: 0.1 });
    cc0.regolith = Some((
        BedRec { kind: Kind::Regolith, meta: false, name: "kaolinitic regolith".into(), thick_m: 2.0, porosity_pm: 400, grain_log2_um: 4, pore_water_mol: 0, phases: vec![(Phase::Kaolinite, 5_000), (Phase::Goethite, 2_000), (Phase::Quartz, 3_000)], glass: [0; N_EL] },
        [0; N_EL],
    ));
    // column 0's own soil water: a calcium-bicarbonate water, 2 mmol/kg of Ca and 4.5 of HCO3 (a limestone's), in 1e9 mol of water
    let kg0 = 1.0e9 * 18.015 / 1000.0;
    cc0.soil_water = Some(SoilWater { load: [2.0e-3 * kg0, 0.5e-3 * kg0, 0.1e-3 * kg0, 0.0, 0.3e-3 * kg0, 4.5e-3 * kg0], water_mol: 1.0e9 });
    // the pan's column
    let pan_col = ColRec {
        at: (12, 4),
        beds: vec![bed(Kind::Clastic, "mudstone", 80.0, vec![(Phase::Illite, 300_000), (Phase::Quartz, 900_000)]), bed(Kind::Evaporite, "halite", 30.0, vec![(Phase::Halite, 500_000)])],
        ore: [0.0; N_EL],
        salts: vec![(Salt::Trona, 400_000)],
        gems: vec![],
    };
    let mut cc1 = ColChem { beds: vec![BedChem::default(); 2], elev_m: 40.0, drain: Drain::Closed, ..ColChem::default() };
    cc1.water = Some(WaterRec { z_m: 40.0, head_m: 35.0, depth_m: 5.0, spring: false, recharge_m_yr: 0.01, runoff_m_yr: 0.0 });
    cc1.pan[El::Na as usize] = 1.2e6;
    let sea_col = ColRec { at: (20, 4), beds: vec![bed(Kind::Carbonate, "limestone", 300.0, vec![(Phase::Calcite, 3_000_000)])], ore: [0.0; N_EL], salts: vec![], gems: vec![] };
    let mut cc2 = ColChem { beds: vec![BedChem::default(); 1], elev_m: -150.0, submerged: true, drain: Drain::Sea, ..ColChem::default() };
    cc2.water = Some(WaterRec { z_m: -150.0, ..WaterRec::default() });
    let coast_col = ColRec { at: (28, 4), beds: vec![bed(Kind::Clastic, "sandstone", 120.0, vec![(Phase::Quartz, 1_500_000), (Phase::KFeldspar, 200_000)])], ore: [0.0; N_EL], salts: vec![], gems: vec![] };
    let mut cc3 = ColChem { beds: vec![BedChem::default(); 1], elev_m: 5.0, drain: Drain::Coast, ..ColChem::default() };
    cc3.water = Some(WaterRec { z_m: 5.0, head_m: 0.5, depth_m: 4.5, spring: false, recharge_m_yr: 0.2, runoff_m_yr: 0.1 });
    st.cols.extend([pan_col, sea_col, coast_col]);
    // the sea: 35.3 g/kg, DIC 2.07 mmol/kg, alkalinity 2.34 mmol/kg (the chemistry's own epoch 23 numbers, `realm-22.json`'s row)
    let kg = 1.0e15;
    let el = crate::world::chem::deposit::seawater_vector(kg, 35.27, 2.0637e-3, 2.3337e-3);
    let per = |e: El| el[e as usize] as f64 / kg * 1000.0;
    let sea = SeaRec {
        el,
        kg,
        na_mmol: per(El::Na),
        mg_mmol: per(El::Mg),
        ca_mmol: per(El::Ca),
        k_mmol: per(El::K),
        cl_mmol: per(El::Cl),
        so4_mmol: per(El::S),
        si_umol: 0.0,
        fe_umol: 0.0,
        dic_mmol: per(El::C),
        ta_mmol: 2.3337,
        ph: 8.2,
        salinity: 35.27,
        t_k: 283.0,
    };
    // the rivers of the epoch: Ca 0.1, Mg 0.3, Na 0.04, K 0.001 mmol/kg, SiO2 0.33, HCO3 0.82 mmol/kg, in 1e18 mol of water
    let w = 1.0e18;
    let kgw = w * 18.015 / 1000.0;
    let rivers = RiverRec {
        epoch: 23,
        load: [0.1e-3 * kgw, 0.3e-3 * kgw, 0.04e-3 * kgw, 0.001e-3 * kgw, 0.33e-3 * kgw, 0.82e-3 * kgw],
        water_mol: w,
        rain_cl_river_mol: 0.5e-3 * kgw,
        runoff_m_yr: 0.3,
    };
    // one pan: the bittern of the basin (Na, Cl, Mg, SO4, a little K, carbonate) in 2e6 mol of water, ionic strength 12
    let pans = vec![PanRec {
        sink: 777,
        cols: vec![1],
        water_left_mol: 2.0e6,
        ionic: 12.0,
        ph_end: 8.9,
        bittern: vec![(El::Na, 1.2e6), (El::Cl, 1.1e6), (El::Mg, 2.0e5), (El::S, 1.0e5), (El::O, 4.0e5), (El::K, 3.0e4)],
        salts: vec![(Salt::Trona, 400_000.0)],
    }];
    Bake { strata: st, chem: Chem { cols: vec![cc0, cc1, cc2, cc3], sea: Some(sea), rivers: Some(rivers), pans, ground: GroundRec::default(), maps: None } }
}

#[test]
fn the_bake_with_waters_reads_back_as_written() {
    let b = bake_wet();
    let back = Bake::from_bytes(&b.to_bytes()).expect("reads");
    assert_eq!(back, b);
    // the piles read back from either format (what `planet_film`'s bake reads is the first's)
    assert_eq!(Strata::from_bytes(&b.to_bytes()).expect("the piles of the second format"), b.strata);
    assert_eq!(Strata::from_bytes(&b.strata.to_bytes()).expect("the first format"), b.strata);
    // the first format reads as a bake with no waters
    let old = Bake::from_bytes(&b.strata.to_bytes()).expect("the first format reads");
    assert_eq!(old.strata, b.strata);
    assert_eq!(old.chem, Chem::default());
    // and its file starts with the magic of its format
    assert_eq!(&b.to_bytes()[..8], b"STRATA02");
    assert_eq!(&b.strata.to_bytes()[..8], b"STRATA01");
}

fn mmol_per_kg(c: &Comp, e: El) -> f64 {
    // mass fraction x 1,000 g/kg / g/mol = mol/kg, x 1,000 = mmol/kg
    c.frac(e) / phase::atomic_weight(e).unwrap() * 1.0e6
}

#[test]
fn the_sea_is_the_realms_own() {
    let b = bake_wet();
    let mk = Makeup::of_bake(b.clone());
    let sea = mk.comp(mk.fixed(SEA));
    let row = b.chem.sea.as_ref().unwrap();
    for (e, want) in [(El::Na, row.na_mmol), (El::Mg, row.mg_mmol), (El::Ca, row.ca_mmol), (El::K, row.k_mmol), (El::Cl, row.cl_mmol), (El::S, row.so4_mmol)] {
        let got = mmol_per_kg(sea, e);
        println!("sea {:?}: {got:.4} mmol/kg against the realm's {want:.4}", e);
        assert!((got / want - 1.0).abs() < 1e-3, "{e:?}: {got} against {want}");
    }
    // a sea water: 3.5 % dissolved, 1,028 kg/m3 (IAPWS slope), not the old 3.5 % halite judgment
    assert!((sea.density - 1028.0).abs() < 3.0, "sea density {}", sea.density);
    assert_eq!(mk.provenance(mk.fixed(SEA)), Provenance::RealmSea);
    assert!(matches!(sea.source, Source::Bed(REALM_WATER, REALM_SEA)));
    assert_eq!(sea.mineral(Mineral::Phase(Phase::Halite)), 0.0, "no halite stand-in");
    assert!((mk.fluids.sea.dissolved - 0.0353).abs() < 0.002, "dissolved share {}", mk.fluids.sea.dissolved);
    // the fresh water is the rivers': Ca 0.1 + the rain's, bicarbonate 0.82 mmol/kg of the water
    let fresh = mk.comp(mk.fixed(FRESH));
    assert_eq!(mk.provenance(mk.fixed(FRESH)), Provenance::RealmRivers);
    let ca_water = mmol_per_kg(fresh, El::Ca);
    let hco3 = mmol_per_kg(fresh, El::C);
    println!("fresh: Ca {ca_water:.3} Mg {:.3} Na {:.3} Cl {:.3} C {hco3:.3} mmol/kg, {:.1} kg/m3", mmol_per_kg(fresh, El::Mg), mmol_per_kg(fresh, El::Na), mmol_per_kg(fresh, El::Cl), fresh.density);
    assert!(ca_water > 0.09 && ca_water < 0.2, "Ca {ca_water}");
    assert!((hco3 / 0.82 - 1.0).abs() < 0.02, "bicarbonate {hco3}");
    assert!(fresh.density > 999.9 && fresh.density < 1001.0);
    // a bake without a sea or rivers falls back to the marked judgments
    let mk0 = Makeup::new(strata());
    assert_eq!(mk0.provenance(mk0.fixed(SEA)), Provenance::Judgment);
    assert!(!mk0.provenance(mk0.fixed(SEA)).is_the_worlds());
    assert!(mk0.comp(mk0.fixed(SEA)).frac(El::Cl) > 0.01);
}

#[test]
fn pores_are_full_below_the_table_and_dry_above() {
    let b = bake_wet();
    let mk = Makeup::of_bake(b.clone());
    let granite = voxel::rock_mat(Rock::Granite);
    let g = |x: f64, y: f64, depth: f64| mk.comp_at(granite, x, y, -depth, depth);
    // column 0 (block 0: x 0..8 km): table 20 m down, fresh water over a far interface
    assert_eq!(mk.pores_at(4500.0, 4500.0, 10.0), Pores::Dry);
    assert_eq!(mk.pores_at(4500.0, 4500.0, 100.0), Pores::Fresh);
    let t = mk.table_at(4500.0, 4500.0).unwrap();
    println!("column 0's table: {t:?}");
    assert!(t.salt_below_m > 3000.0, "the interface stands delta x 100 m + 120 m down: {}", t.salt_below_m);
    // the same bed dry (its own entry: the voxel at 1,000 m is under the table, so it answers wet)
    let wet_fresh = mk.comp(g(4500.0, 4500.0, 1000.0));
    let dry = mk.comps.iter().find(|c| c.name == "granite" && c.source == wet_fresh.source).expect("the dry granite");
    assert_eq!(wet_fresh.name, "granite (pores full of fresh water)");
    // same bed, dry: pores empty; wet: the pores' water, mass = porosity x the fluid's density, nothing else changed
    let phi = dry.porosity;
    let f = mk.fluids.soil[0].as_ref().expect("column 0's own soil water fills its pores");
    println!("granite: dry {:.1} kg/m3, wet {:.1} kg/m3, porosity {phi}, fluid {:.2}", dry.density, wet_fresh.density, f.density);
    assert!((wet_fresh.density - dry.density - phi * f.density).abs() < 0.01, "pore water mass: {} vs {}", wet_fresh.density - dry.density, phi * f.density);
    let water_kg_m3 = wet_fresh.mineral(Mineral::Water) * wet_fresh.density;
    assert!((water_kg_m3 - phi * f.density).abs() < 1e-3 * phi * f.density, "water per m3 {water_kg_m3}");
    // the pores' water is the column's own soil water (Ca 2 mmol/kg and the rain's salt), the rivers' mean where the column has none
    let soil = mk.fluids.soil[0].as_ref().expect("column 0's soil water");
    let ca_mmol = soil.el[El::Ca as usize] / phase::atomic_weight(El::Ca).unwrap() * 1.0e6;
    println!("column 0's soil water: Ca {ca_mmol:.3} mmol/kg, {:.1} mg/kg dissolved", soil.dissolved * 1.0e6);
    assert!(ca_mmol > 2.0 && ca_mmol < 2.3, "Ca {ca_mmol}");
    let pore_ca = (wet_fresh.el[El::Ca as usize] * wet_fresh.density - dry.el[El::Ca as usize] * dry.density) / (phi * soil.density);
    assert!((pore_ca - soil.el[El::Ca as usize]).abs() < 1e-9 * soil.el[El::Ca as usize].max(1e-12) + 1e-12, "the pores' Ca is the soil water's: {pore_ca} against {}", soil.el[El::Ca as usize]);
    assert!(mk.fluids.soil[3].is_none(), "the coast column has none: the rivers' mean stands");
    // above the table the regolith is dry, under it the pores are full
    let r_dry = mk.comp(mk.comp_at(REGOLITH, 4500.0, 4500.0, -1.0, 1.0));
    let r_wet = mk.comp(mk.comp_at(REGOLITH, 4500.0, 4500.0, -30.0, 30.0));
    assert!(r_wet.density > r_dry.density, "the regolith's pores are full below the table: {} against {}", r_wet.density, r_dry.density);
    // column 3 (coast): table 4.5 m, interface at z + delta h = 5 + 33.3 x 0.5 = 21.7 m: fresh between, sea water under
    let (cx, cy) = (28_500.0, 4_500.0);
    let t3 = mk.table_at(cx, cy).unwrap();
    println!("coast column's table: {t3:?}");
    assert!((t3.salt_below_m - (5.0 + b.chem.ground.delta() * 0.5)).abs() < 1e-9);
    assert_eq!(mk.pores_at(cx, cy, 2.0), Pores::Dry);
    assert_eq!(mk.pores_at(cx, cy, 10.0), Pores::Fresh);
    assert_eq!(mk.pores_at(cx, cy, 50.0), Pores::Sea);
    let sand = voxel::rock_mat(Rock::Sandstone);
    let salt_wet = mk.comp(mk.comp_at(sand, cx, cy, -50.0, 50.0));
    assert!(salt_wet.name.ends_with("(pores full of sea water)"), "{}", salt_wet.name);
    assert!(salt_wet.frac(El::Cl) > 0.0 && salt_wet.frac(El::Na) > 0.0, "the sea's own chloride and sodium are in the pores");
    // the sea floor (column 2): full from the ground down
    assert_eq!(mk.pores_at(20_500.0, 4_500.0, 0.5), Pores::Sea);
    // and under the sea of the voxel column whatever the chemistry's table says (`Wet::Under`): column 0's rock under a sea
    let under = mk.comp(mk.comp_in(granite, 4500.0, 4500.0, -5.0, 5.0, Wet::Under(SEA)));
    assert!(under.name.ends_with("(pores full of sea water)"), "{}", under.name);
    let under_l = mk.comp(mk.comp_in(granite, 4500.0, 4500.0, -5.0, 5.0, Wet::Under(FRESH)));
    assert!(under_l.name.ends_with("(pores full of fresh water)"), "{}", under_l.name);
    // a bake of the first format has no table: every rock is dry, as before
    let mk0 = Makeup::new(strata());
    assert_eq!(mk0.pores_at(4500.0, 4500.0, 100.0), Pores::Dry);
    // and every composition is still whole
    for c in &mk.comps {
        let m: f64 = c.minerals.iter().map(|x| x.1).sum();
        let e: f64 = c.el.iter().sum();
        assert!((m - 1.0).abs() < 1e-6 && (e - 1.0).abs() < 1e-6, "{}: minerals {m} elements {e}", c.name);
    }
}

#[test]
fn salts_only_where_the_pans_are() {
    let b = bake_wet();
    let mk = Makeup::of_bake(b.clone());
    // every composition that holds a salt the phase table has no entry for belongs to a column that holds salts
    let mut with_salt = 0;
    for (i, c) in mk.comps.iter().enumerate() {
        if c.minerals.iter().any(|m| matches!(m.0, Mineral::Salt(_))) {
            with_salt += 1;
            let col = match mk.provenance(i as CompId) {
                Provenance::Bed(col, _) | Provenance::Salts(col) | Provenance::Wet(col, _, _) => col,
                // the realm's mean of the rock salt is made of the realm's salt beds
                Provenance::Mean(_) => {
                    assert!(b.strata.cols.iter().any(|c| !c.salts.is_empty()), "a mean with salts in a realm with none");
                    continue;
                }
                p => panic!("a salt in {p:?}: {}", c.name),
            };
            assert!(!b.strata.cols[col as usize].salts.is_empty(), "{} holds salts but its column {col} has none", c.name);
        }
    }
    assert!(with_salt >= 2, "the pan column's evaporite and its wet variants: {with_salt}");
    // the salt voxel over the pan column is the evaporite with the trona in it, its halite beside
    let salt = voxel::rock_mat(Rock::Salt);
    let id = mk.comp_in(salt, 12_500.0, 4_500.0, -5.0, 5.0, Wet::Table);
    let c = mk.comp(id);
    println!("{}: {}", c.name, c.minerals.iter().map(|(m, f)| format!("{} {:.1} %", m.name(), f * 100.0)).collect::<Vec<_>>().join(", "));
    assert!(c.mineral(Mineral::Salt(Salt::Trona)) > 0.0 && c.mineral(Mineral::Phase(Phase::Halite)) > 0.0);
    // the trona's share of the salts is the realm's moles of it against the halite's
    let trona_g = 400_000.0 * Mineral::Salt(Salt::Trona).molar_mass().unwrap();
    let halite_g = 500_000.0 * phase::molar_mass(Phase::Halite);
    let share = trona_g / (trona_g + halite_g);
    let dry_c = mk.comps.iter().find(|x| x.name == "halite" && x.mineral(Mineral::Salt(Salt::Trona)) > 0.0).expect("the dry evaporite");
    let got = dry_c.mineral(Mineral::Salt(Salt::Trona)) / (dry_c.mineral(Mineral::Salt(Salt::Trona)) + dry_c.mineral(Mineral::Phase(Phase::Halite)));
    assert!((got - share).abs() < 1e-9, "trona's share of the salts {got} against {share}");
    // a column with salts but no evaporite bed gets a bed of its own
    let mut t = b.clone();
    t.strata.cols[1].beds.retain(|b| b.kind != Kind::Evaporite);
    t.chem.cols[1].beds.truncate(1);
    let mk2 = Makeup::of_bake(t);
    assert!(mk2.comps.iter().enumerate().any(|(i, _)| mk2.provenance(i as CompId) == Provenance::Salts(1)), "the salts' own bed");
    // a realm without a pan has no salt mineral anywhere
    let mk0 = Makeup::of_bake(Bake { strata: strata(), chem: Chem::default() });
    assert!(mk0.comps.iter().all(|c| !c.minerals.iter().any(|m| matches!(m.0, Mineral::Salt(_)))), "salts without a pan");
}

#[test]
fn a_closed_basins_pores_hold_its_bittern() {
    let b = bake_wet();
    let mk = Makeup::of_bake(b.clone());
    let pan = &b.chem.pans[0];
    let br = &mk.fluids.brines[0];
    // the brine's elements are the bittern plus its water, exactly
    let mut mol = [0.0; N_EL];
    for &(e, n) in &pan.bittern {
        mol[e as usize] += n;
    }
    mol[El::H as usize] += 2.0 * pan.water_left_mol;
    mol[El::O as usize] += pan.water_left_mol;
    let mut g = [0.0; N_EL];
    for i in 0..N_EL {
        g[i] = mol[i] * phase::atomic_weight(ELS[i]).unwrap_or(0.0);
    }
    let tot: f64 = g.iter().sum();
    for e in [El::Na, El::Cl, El::Mg, El::S, El::K] {
        assert!((br.el[e as usize] - g[e as usize] / tot).abs() < 1e-12, "{e:?}");
    }
    assert!(br.density > 1100.0, "a brine of {:.1} % dissolved weighs {} kg/m3", br.dissolved * 100.0, br.density);
    // the pan column's pores are brine from the table (5 m) down; the next column's are not
    assert_eq!(mk.pores_at(12_500.0, 4_500.0, 2.0), Pores::Dry);
    assert_eq!(mk.pores_at(12_500.0, 4_500.0, 50.0), Pores::Brine);
    assert_eq!(mk.pores_at(4_500.0, 4_500.0, 50.0), Pores::Fresh);
    let mud = voxel::rock_mat(Rock::Shale);
    let c = mk.comp(mk.comp_at(mud, 12_500.0, 4_500.0, -85.0, 85.0));
    assert!(c.name.ends_with("(pores full of brine)"), "{}", c.name);
    assert!(c.frac(El::Na) > 0.001, "sodium of the bittern in the pores");
    // a brine's pores weigh more than a fresh one's: the same bed with fresh water in it
    let mut fresh_col = b.clone();
    fresh_col.chem.pans.clear();
    let mk_f = Makeup::of_bake(fresh_col);
    let cf = mk_f.comp(mk_f.comp_at(mud, 12_500.0, 4_500.0, -85.0, 85.0));
    assert!(c.density > cf.density, "brine {} against fresh {}", c.density, cf.density);
}

#[test]
fn the_regolith_is_the_columns_own_weathered_top() {
    // column 0's piled regolith bed (the realm's `Kind::Regolith`) answers first where there is one; without it, the weathered top
    let mut b = bake_wet();
    let own_bed = Makeup::of_bake(b.clone());
    let piled = own_bed.comp(own_bed.comp_at(REGOLITH, 4_500.0, 4_500.0, -0.5, 0.5));
    assert!(matches!(piled.source, Source::Bed(0, 4)), "the piled regolith bed first: {:?}", piled.source);
    b.strata.cols[0].beds.retain(|x| x.kind != Kind::Regolith);
    b.chem.cols[0].beds.truncate(4);
    let mk = Makeup::of_bake(b.clone());
    let r = mk.comp(mk.comp_at(REGOLITH, 4_500.0, 4_500.0, -0.5, 0.5));
    println!("{}: {}", r.name, r.minerals.iter().map(|(m, f)| format!("{} {:.0} %", m.name(), f * 100.0)).collect::<Vec<_>>().join(", "));
    assert_eq!(r.mat, REGOLITH);
    assert_eq!(r.source, Source::Bed(0, REGOLITH_BED));
    assert_eq!(mk.provenance(mk.comp_at(REGOLITH, 4_500.0, 4_500.0, -0.5, 0.5)), Provenance::Weathered(0));
    assert!(r.mineral(Mineral::Phase(Phase::Goethite)) > 0.1 && r.mineral(Mineral::Phase(Phase::Kaolinite)) > 0.3, "the column's own kaolinite and goethite, not the textbook's");
    assert!(r.porosity >= 0.35);
    // a column with none of its own falls back to the marked judgment (the coast column has no regolith in the realm's record)
    let r3 = mk.comp(mk.comp_at(REGOLITH, 28_500.0, 4_500.0, -0.5, 0.5));
    assert_eq!(r3.source, Source::Judgment);
}

#[test]
fn the_deep_carries_its_iron_in_its_minerals() {
    let mk = Makeup::new(strata());
    let cosmos = Cosmos::of_with(22, Disc::Sossi2022);
    let body = cosmos.bodies[cosmos.home.index];
    // (`silicate_stock` is a mass of each element, in pico-Earths: `chem::mantle::oxide_masses` reads it as `el_mass`)
    let stock = mantle::silicate_stock(&body);
    let moles = |e: El| stock[e as usize] as f64 / phase::atomic_weight(e).unwrap();
    let mg_no = moles(El::Mg) / (moles(El::Mg) + moles(El::Fe));
    let tot: f64 = stock.iter().map(|&x| x.max(0) as f64).sum();
    for mat in [MANTLE, TRANSITION, LOWER_MANTLE] {
        let c = mk.comp(mk.fixed(mat));
        // the elements are the seed's own mantle's mass fractions
        // (to the oxygen's rounding below: the layer's elements are its minerals' formulas' and its trace, so where the formulas take
        // 0.1 % more oxygen than the book holds, every other element is that much diluted)
        for e in [El::Mg, El::Si, El::Fe, El::Ca, El::Al, El::Na, El::Cr, El::Ni, El::Ti] {
            let want = stock[e as usize] as f64 / tot;
            assert!((c.frac(e) / want - 1.0).abs() < 1e-3 && c.frac(e) <= want * (1.0 + 1e-12), "{}: {e:?} {} against the mantle's {want}", c.name, c.frac(e));
        }
        // the oxygen: the seed's silicate stock holds 35.72 (in mol of its unit) against the 35.76 its own cations as fully oxidised silicates
        // take (FeO, Al2O3, CaO, SiO2: the cosmos book's rounding, 0.1 %), so the upper layers' oxygen is the minerals' formulas' and
        // is 0.1 % of the oxygen more than the book's, never less (the lower mantle's FeO keeps its oxygen in the trace)
        let o_want = stock[El::O as usize] as f64 / tot;
        let o_over = c.frac(El::O) - o_want;
        println!("{}: oxygen {:.5} against the book's {o_want:.5} ({:+.3} % of it)", c.name, c.frac(El::O), o_over / o_want * 100.0);
        assert!(o_over > -1e-9 && o_over / o_want < 0.003, "{}: oxygen over the book's by {}", c.name, o_over / o_want);
        // the minerals' formulas hold Mg, Si, Ca, Al, and the iron as far as the table's phases go
        let mut from_formulas = [0.0f64; N_EL];
        for &(m, f) in &c.minerals {
            if let (Some(fo), Some(mm)) = (m.formula(), m.molar_mass()) {
                add_formula(&mut from_formulas, &fo, f / mm);
            }
        }
        for e in [El::Mg, El::Si, El::Ca, El::Al] {
            assert!((from_formulas[e as usize] - c.frac(e)).abs() < 1e-9, "{}: {e:?} from the minerals' formulas {} against the elements' {}", c.name, from_formulas[e as usize], c.frac(e));
        }
        let trace = c.mineral(Mineral::Trace);
        let fe_formula = from_formulas[El::Fe as usize];
        let fe_trace = trace * c.trace_el[El::Fe as usize];
        println!(
            "{}: {} | trace {:.2} % (Fe {:.2} % of the layer, O {:.2}, Na {:.2}, Cr {:.2}, Ni {:.2}); Fe in formulas {:.2} % of the layer",
            c.name,
            c.minerals.iter().take(6).map(|(m, f)| format!("{} {:.1}", m.name(), f * 100.0)).collect::<Vec<_>>().join(", "),
            trace * 100.0,
            fe_trace * 100.0,
            trace * c.trace_el[El::O as usize] * 100.0,
            trace * c.trace_el[El::Na as usize] * 100.0,
            trace * c.trace_el[El::Cr as usize] * 100.0,
            trace * c.trace_el[El::Ni as usize] * 100.0,
            fe_formula * 100.0
        );
        assert!((fe_formula + fe_trace - c.frac(El::Fe)).abs() < 1e-9, "{}: the iron of the formulas and of the trace is the layer's", c.name);
        assert!(c.trace_el.iter().all(|&x| x >= 0.0), "{}: a negative remainder", c.name);
        // the iron is in the minerals, at the mantle's own Mg#: moles of Fe over Mg + Fe in the formulas (the lower mantle's FeO,
        // which no phase of the table has, is in the trace with its oxygen)
        let (mg_f, fe_f) = (from_formulas[El::Mg as usize] / 24.305, from_formulas[El::Fe as usize] / 55.845);
        assert!(fe_f > 0.0, "Fe is in {}'s formulas", c.name);
        if mat != LOWER_MANTLE {
            assert!(fe_trace < 1e-9, "{}: all the iron is in the formulas", c.name);
            assert!((mg_f / (mg_f + fe_f) - mg_no).abs() < 5e-4, "{}: Mg# {} against the seed's {mg_no}", c.name, mg_f / (mg_f + fe_f));
        } else {
            assert!(fe_trace > 0.0 && fe_trace < 0.5 * c.frac(El::Fe), "the ferropericlase's FeO in the trace: {fe_trace}");
        }
    }
    println!("the seed's mantle Mg# {mg_no:.4}");
}

/// Seed 22 as baked (`bake_path(22, 8)`; skipped, loudly, where the file is not on this machine): every composition whole, the sea's
/// ions the realm's last epoch's, salts only where the pans are, the pores' water, and the coverage of the voxels by where their
/// composition came from, all printed.
#[test]
fn seed_22_as_the_chemistry_made_it() {
    let path = bake_path(22, 8);
    let Some(b) = std::fs::read(&path).ok().and_then(|x| Bake::from_bytes(&x)).filter(|b| b.chem.sea.is_some()) else {
        println!("SKIPPED: no second-format bake of seed 22 at {} (run `bake_a_realm --ignored`)", path.display());
        return;
    };
    let t = std::time::Instant::now();
    let mk = Makeup::of_bake(b.clone());
    println!("{} compositions from {} columns in {:.2} s\n{}", mk.comps.len(), mk.strata.cols.len(), t.elapsed().as_secs_f64(), b.summary());
    // every composition is whole
    for c in &mk.comps {
        let m: f64 = c.minerals.iter().map(|x| x.1).sum();
        let e: f64 = c.el.iter().sum();
        assert!((m - 1.0).abs() < 1e-6 && (e - 1.0).abs() < 1e-6, "{}: minerals {m} elements {e}", c.name);
        assert!(c.density > 0.5 && c.density < 20_000.0, "{}: density {}", c.name, c.density);
    }
    // the sea is the realm's last epoch: its ions
    let sea = mk.comp(mk.fixed(SEA));
    let row = b.chem.sea.as_ref().unwrap();
    println!("the sea: {:.3} kg/m3, {:.2} % dissolved, practical salinity {:.3}, pH {:.3}", sea.density, mk.fluids.sea.dissolved * 100.0, row.salinity, row.ph);
    for (e, want) in [(El::Na, row.na_mmol), (El::Mg, row.mg_mmol), (El::Ca, row.ca_mmol), (El::K, row.k_mmol), (El::Cl, row.cl_mmol), (El::S, row.so4_mmol), (El::C, row.dic_mmol)] {
        let got = mmol_per_kg(sea, e);
        println!("  {:?} {got:.4} mmol/kg (the realm's row {want:.4})", e);
        assert!((got / want - 1.0).abs() < 2e-3, "{e:?}: {got} against {want}");
    }
    assert_eq!(mk.provenance(mk.fixed(SEA)), Provenance::RealmSea);
    let fresh = mk.comp(mk.fixed(FRESH));
    println!("the rivers' water: {:.2} kg/m3, {:.0} mg/kg dissolved; Ca {:.3} Mg {:.3} Na {:.3} K {:.4} Cl {:.3} SO4 {:.3} C {:.3} Si {:.3} mmol/kg", fresh.density, mk.fluids.fresh.dissolved * 1.0e6, mmol_per_kg(fresh, El::Ca), mmol_per_kg(fresh, El::Mg), mmol_per_kg(fresh, El::Na), mmol_per_kg(fresh, El::K), mmol_per_kg(fresh, El::Cl), mmol_per_kg(fresh, El::S), mmol_per_kg(fresh, El::C), mmol_per_kg(fresh, El::Si));
    // the pores' water against the realm's own book of it: over the land columns, the water of the fresh lens (table to interface) in the
    // piles' beds by their porosities, over each column's 1 km2, against `ColChem::ground_mol` (the chemistry's ground water: its
    // `Profile::water_m`, which holds the same beds' porosity AND the weathered mantle's and the 1 % the crust below the pile is given:
    // `ground::Set::below_porosity`)
    let (mut beds_kg, mut book_kg) = (0.0f64, 0.0f64);
    for (sc, cc) in b.strata.cols.iter().zip(&b.chem.cols) {
        let (Some(tb), false) = (mk.table_at((sc.at.0 as f64 + 0.5) * 1000.0, (sc.at.1 as f64 + 0.5) * 1000.0), cc.submerged) else { continue };
        let total: f64 = sc.beds.iter().map(|x| x.thick_m).sum();
        let mut base = 0.0;
        for bd in &sc.beds {
            let (top, bot) = (total - base - bd.thick_m, total - base);
            base += bd.thick_m;
            let overlap = (bot.min(tb.salt_below_m) - top.max(tb.depth_m)).max(0.0);
            beds_kg += overlap * f64::from(bd.porosity_pm) / 1000.0 * b.strata.area_m2 * 1000.0;
        }
        book_kg += cc.ground_mol * 0.018015;
    }
    println!("pores' water in the fresh lens over the land: {beds_kg:.3e} kg in the piles' beds against the realm's book {book_kg:.3e} kg (the rest of the book is the weathered mantle's and the below-pile crust's pores, which the piles do not hold: crystalline beds are pore-less in the chemistry)");
    println!("{} beds of the piles hold no solids (slivers): they have no composition", mk.empty_beds);
    // salts only where the pans are
    let cols_with_salts = b.strata.cols.iter().filter(|c| !c.salts.is_empty()).count();
    let evap_beds = b.strata.cols.iter().filter(|c| c.beds.iter().any(|x| x.kind == Kind::Evaporite)).count();
    let salt_comps = mk.comps.iter().enumerate().filter(|(_, c)| c.minerals.iter().any(|m| matches!(m.0, Mineral::Salt(_)))).count();
    println!("salts: {cols_with_salts} columns hold salts, {evap_beds} evaporite beds, {} pans; {salt_comps} compositions hold a salt of the pans", b.chem.pans.len());
    if cols_with_salts == 0 {
        assert_eq!(salt_comps, 0, "salts without a pan");
    }
    // the ground water: the tables
    let land: Vec<(&ColRec, &ColChem)> = b.strata.cols.iter().zip(&b.chem.cols).filter(|x| !x.1.submerged).collect();
    let mut depth: Vec<f64> = land.iter().filter_map(|x| x.1.water.map(|w| w.depth_m)).collect();
    depth.sort_by(|a, c| a.total_cmp(c));
    let q = |f: f64| depth.get(((depth.len() as f64 - 1.0) * f) as usize).copied().unwrap_or(f64::NAN);
    let springs = land.iter().filter(|x| x.1.water.is_some_and(|w| w.spring)).count();
    println!("ground water: {} land columns, depth to the table 10th {:.1} median {:.1} 90th {:.1} m, {springs} at a spring", land.len(), q(0.1), q(0.5), q(0.9));
    let mut iface: Vec<f64> = (0..b.strata.cols.len()).filter(|&i| !b.chem.cols[i].submerged).filter_map(|i| mk.table_at((b.strata.cols[i].at.0 as f64 + 0.5) * 1000.0, (b.strata.cols[i].at.1 as f64 + 0.5) * 1000.0)).map(|t| t.salt_below_m).collect();
    iface.sort_by(|a, c| a.total_cmp(c));
    let qi = |f: f64| iface.get(((iface.len() as f64 - 1.0) * f) as usize).copied().unwrap_or(f64::NAN);
    println!("the fresh-salt interface under the land: 10th {:.0} median {:.0} 90th {:.0} m deep; {} of {} land columns reach salt water within 1 km", qi(0.1), qi(0.5), qi(0.9), iface.iter().filter(|&&d| d < 1000.0).count(), iface.len());
}

/// The coverage of the voxels of seed 22 by where their composition came from (ignored: it reads the fine ground's tiles
/// from `target/planet-cache/fine-cache`, some gigabytes, as `planet_film core` does): 20,000 random voxels of the top kilometre over the realm.
#[test]
#[ignore]
fn seed_22_coverage_of_the_voxels() {
    let path = bake_path(22, 8);
    let Some(b) = std::fs::read(&path).ok().and_then(|x| Bake::from_bytes(&x)).filter(|b| b.chem.sea.is_some()) else {
        println!("SKIPPED: no second-format bake of seed 22 at {}", path.display());
        return;
    };
    let mk = Makeup::of_bake(b);
    // coverage: random voxels of the top kilometre over the realm, by where their composition came from
    let geo = crate::world::settings::Settings::of(22);
    let v = Voxels::new(geo, voxel::Spec::default()).with_fine(Some(std::path::PathBuf::from("target/planet-cache/fine-cache")));
    let mut h: u64 = 0x9E37_79B9_7F4A_7C15;
    let mut rnd = || {
        h ^= h << 13;
        h ^= h >> 7;
        h ^= h << 17;
        (h >> 11) as f64 / (1u64 << 53) as f64
    };
    // tally: own column's dry bed, own column's wet bed (+ weathered tops), neighbouring column's, realm mean, vein/pocket/salts, judgment, waters, deep
    let (mut own_dry, mut own_wet, mut near, mut mean, mut special, mut judg, mut waters, mut deep) = (0usize, 0usize, 0usize, 0usize, 0usize, 0usize, 0usize, 0usize);
    let (mut dry_n, mut dry_rho, mut wet_n, mut wet_rho) = (0usize, 0.0f64, 0usize, 0.0f64);
    let n = 20_000;
    let (mut rock_n, mut worlds_own) = (0usize, 0usize);
    for _ in 0..n {
        let (x, y) = (rnd() * 239_000.0 + 500.0, rnd() * 175_000.0 + 500.0);
        let col = v.column(x, y, true);
        let z = col.ground - rnd() * 1000.0;
        let id = mk.at_voxel(&v, x, y, z);
        let own = mk.column_of(x, y);
        let c = mk.comp(id);
        let pv = mk.provenance(id);
        let is_rock = voxel::is_solid(c.mat);
        if is_rock {
            rock_n += 1;
            if pv.is_the_worlds() {
                worlds_own += 1;
            }
        }
        match pv {
            Provenance::Bed(ci, _) | Provenance::Weathered(ci) if Some(ci) == own => {
                own_dry += 1;
                dry_n += 1;
                dry_rho += c.density;
            }
            Provenance::Wet(ci, _, _) if Some(ci) == own => {
                own_wet += 1;
                wet_n += 1;
                wet_rho += c.density;
            }
            Provenance::Bed(..) | Provenance::Weathered(_) | Provenance::Wet(..) | Provenance::Salts(_) | Provenance::Brine(_) => near += 1,
            Provenance::Mean(_) => mean += 1,
            Provenance::Vein(_) | Provenance::Pocket(_) => special += 1,
            Provenance::Judgment => judg += 1,
            Provenance::RealmSea | Provenance::RealmRivers => waters += 1,
            Provenance::Deep => deep += 1,
            Provenance::Made => unreachable!("the world as made holds no composition made in play"),
        }
    }
    let pc = |k: usize| k as f64 * 100.0 / n as f64;
    println!(
        "coverage of {n} voxels of the top km: own column's dry bed {:.1} %, own column's bed with its pores full {:.1} %, a neighbouring column's {:.1} %, realm mean {:.1} %, vein/pocket {:.2} %, judgment {:.1} %, the chemistry's waters {:.1} %, deep {:.1} %; rock voxels from the seed's own chemistry {:.2} %",
        pc(own_dry), pc(own_wet), pc(near), pc(mean), pc(special), pc(judg), pc(waters), pc(deep), worlds_own as f64 * 100.0 / rock_n.max(1) as f64
    );
    println!("mean density: dry rock {:.0} kg/m3 over {dry_n}, wet rock {:.0} kg/m3 over {wet_n}", dry_rho / dry_n.max(1) as f64, wet_rho / wet_n.max(1) as f64);
    assert!(worlds_own as f64 / rock_n.max(1) as f64 > 0.98, "the rock voxels come from the seed's own chemistry");
}

// ───────────────────────── stable keys ─────────────────────────

/// A bake with one more column (a copy of column 0's pile at a map cell of its own, with chem to match), put first (every other
/// column's index shifts by one, every pan's column list with it) or last.
fn with_extra_column(b: &Bake, at: (i32, i32), first: bool) -> Bake {
    let mut b = b.clone();
    let mut col = b.strata.cols[0].clone();
    col.at = at;
    let cc = b.chem.cols.first().cloned().map(|mut c| {
        c.water = None;
        c.regolith = None;
        c.soil_water = None;
        c
    });
    let cc = cc.unwrap_or_default();
    if first {
        b.strata.cols.insert(0, col);
        if !b.chem.cols.is_empty() {
            b.chem.cols.insert(0, cc);
        }
        for p in b.chem.pans.iter_mut() {
            for c in p.cols.iter_mut() {
                *c += 1;
            }
        }
    } else {
        b.strata.cols.push(col);
        if !b.chem.cols.is_empty() {
            b.chem.cols.push(cc);
        }
    }
    b
}

/// A composition by what it is: the same in two makeups when the chemistry it came from is.
fn same_comp(a: &Comp, b: &Comp) -> bool {
    a.name == b.name && a.mat == b.mat && a.density == b.density && a.porosity == b.porosity && a.minerals == b.minerals
}

/// Every composition has its own key, the key finds it, and the key's bytes read back: in the hand-made bake with every kind of
/// composition (beds dry and wet, weathered top, salts, vein, pocket, the realm's means, the fixed ones and their wet fallbacks).
#[test]
fn every_composition_has_its_own_stable_key() {
    // (the pan's column without an evaporite bed of its own, so its salts get one; column 0 without a regolith bed, so it has the
    // weathered top the realm's chemistry made of its pile)
    let mut b = bake_wet();
    b.strata.cols[1].beds.retain(|x| x.kind != Kind::Evaporite);
    b.chem.cols[1].beds.truncate(1);
    b.strata.cols[0].beds.pop();
    b.chem.cols[0].beds.pop();
    let mk = Makeup::of_bake(b.clone());
    let mut seen = std::collections::HashSet::new();
    let mut kinds = [0usize; 9];
    for id in 0..mk.comps.len() as CompId {
        let k = mk.key(id);
        assert!(seen.insert(k), "{:?} is the key of two compositions", k);
        assert_eq!(mk.id_of(k), Some(id), "{k:?} finds {}", mk.comp(id).name);
        let mut bytes = vec![];
        k.write(&mut bytes);
        assert_eq!(CompKey::read(&bytes), Some((k, bytes.len())), "{k:?} reads back from its bytes");
        // a cut key reads as nothing
        assert!(CompKey::read(&bytes[..bytes.len() - 1]).is_none(), "{k:?} cut");
        kinds[match k {
            CompKey::Fixed(_) => 0,
            CompKey::Fallback(..) => 1,
            CompKey::Bed { .. } => 2,
            CompKey::Weathered { .. } => 3,
            CompKey::Salts { .. } => 4,
            CompKey::Vein { .. } => 5,
            CompKey::Pocket { .. } => 6,
            CompKey::Mean(_) => 7,
            CompKey::Banded { .. } => 8,
            CompKey::Made { .. } => unreachable!("a bake holds no composition made in play"),
            CompKey::Globe { .. } => unreachable!("a bake holds none of the globe's crust (`Makeup::with_globe`)"),
        }] += 1;
        // the key says what the provenance says
        match (k, mk.provenance(id)) {
            (CompKey::Bed { at, bed, .. }, Provenance::Bed(ci, bi)) => assert_eq!((at, bed), (b.strata.cols[ci as usize].at, bi)),
            (CompKey::Bed { at, bed, pores, .. }, Provenance::Wet(ci, bi, p)) => assert_eq!((at, bed, pores), (b.strata.cols[ci as usize].at, bi, p)),
            (CompKey::Weathered { at, .. }, Provenance::Weathered(ci)) => assert_eq!(at, b.strata.cols[ci as usize].at),
            (CompKey::Weathered { at, pores }, Provenance::Wet(ci, bi, p)) => assert_eq!((at, pores, bi), (b.strata.cols[ci as usize].at, p, REGOLITH_BED)),
            (CompKey::Salts { at, .. }, Provenance::Salts(ci)) => assert_eq!(at, b.strata.cols[ci as usize].at),
            (CompKey::Salts { at, pores }, Provenance::Wet(ci, _, p)) => assert_eq!((at, pores), (b.strata.cols[ci as usize].at, p)),
            (CompKey::Vein { at }, Provenance::Vein(ci)) | (CompKey::Pocket { at, .. }, Provenance::Pocket(ci)) => assert_eq!(at, b.strata.cols[ci as usize].at),
            (CompKey::Mean(r), Provenance::Mean(m)) => assert_eq!(r, m),
            (CompKey::Banded { at, bed, pores, .. }, Provenance::Wet(ci, bi, p)) => assert_eq!((at, bed, pores), (b.strata.cols[ci as usize].at, bi, p)),
            (CompKey::Mean(_), Provenance::Judgment) | (CompKey::Fallback(..), Provenance::Judgment | Provenance::Mean(_) | Provenance::Wet(..)) => {}
            (CompKey::Fixed(_), _) => {}
            (k, p) => panic!("{k:?} against {p:?}"),
        }
    }
    println!("{} compositions, {} keys: fixed {} fallback {} bed {} weathered {} salts {} vein {} pocket {} mean {}", mk.comps.len(), seen.len(), kinds[0], kinds[1], kinds[2], kinds[3], kinds[4], kinds[5], kinds[6], kinds[7]);
    // (the banded keys, kind 8, are of a bake with the realm's rock list: `banded_*` tests; this toy bake is a v2 bake's kind)
    assert!(kinds[..8].iter().all(|&n| n > 0), "every kind of key is made here: {kinds:?}");
    // a key of nothing in this bake
    assert_eq!(mk.id_of(CompKey::Vein { at: (99, 99) }), None);
}

/// A re-bake renumbers the compositions (a column put first moves every other column's); the keys find the same compositions
/// again, and a bake without a column has no key of its compositions.
#[test]
fn keys_survive_a_rebake_and_say_when_a_composition_is_gone() {
    let b = bake_wet();
    let mk = Makeup::of_bake(b.clone());
    // the same bake again: every key finds the same id
    let again = Makeup::of_bake(b.clone());
    assert_eq!(again.comps.len(), mk.comps.len());
    for id in 0..mk.comps.len() as CompId {
        assert_eq!(again.id_of(mk.key(id)), Some(id));
    }
    // a bake with an extra column, first (ids all move) or last
    for first in [true, false] {
        let more = Makeup::of_bake(with_extra_column(&b, (36, 4), first));
        assert!(more.comps.len() > mk.comps.len());
        let (mut moved, mut kept) = (0, 0);
        for id in 0..mk.comps.len() as CompId {
            let k = mk.key(id);
            let now = more.id_of(k).unwrap_or_else(|| panic!("extra column ({first}): {k:?} ({}) is gone", mk.comp(id).name));
            assert_eq!(more.key(now), k);
            // a composition of a column, a vein, a pocket or a fixed one is what it was; a mean or the fallback sand has the extra bed in it
            if !matches!(k, CompKey::Mean(_) | CompKey::Fallback(..)) {
                assert!(same_comp(mk.comp(id), more.comp(now)), "{k:?}: {} against {}", mk.comp(id).name, more.comp(now).name);
            }
            if now == id {
                kept += 1;
            } else {
                moved += 1;
            }
        }
        println!("an extra column put {}: {} compositions of {} keep their id, {moved} move", if first { "first" } else { "last" }, kept, mk.comps.len());
        assert!(if first { moved > 0 } else { kept > 0 }, "first renumbers, last does not");
    }
    // the columns in another order
    let mut rev = b.clone();
    let n = rev.strata.cols.len();
    rev.strata.cols.reverse();
    rev.chem.cols.reverse();
    for p in rev.chem.pans.iter_mut() {
        for c in p.cols.iter_mut() {
            *c = (n as u32 - 1) - *c;
        }
    }
    let rev = Makeup::of_bake(rev);
    for id in 0..mk.comps.len() as CompId {
        let k = mk.key(id);
        if matches!(k, CompKey::Mean(_) | CompKey::Fallback(..)) {
            continue;
        }
        let now = rev.id_of(k).expect("the same composition after the columns are reordered");
        assert!(same_comp(mk.comp(id), rev.comp(now)), "{k:?}");
    }
    // a bake without the pan's column: its beds, its salts and its brine's pores have no key; the others still do
    let mut less = b.clone();
    less.strata.cols.remove(1);
    less.chem.cols.remove(1);
    less.chem.pans.clear();
    let less = Makeup::of_bake(less);
    let gone = (0..mk.comps.len() as CompId).filter(|&id| less.id_of(mk.key(id)).is_none()).collect::<Vec<_>>();
    assert!(!gone.is_empty());
    for &id in &gone {
        match mk.key(id) {
            CompKey::Bed { at, .. } | CompKey::Weathered { at, .. } | CompKey::Salts { at, .. } | CompKey::Vein { at } | CompKey::Pocket { at, .. } => assert_eq!(at, (12, 4), "{}", mk.comp(id).name),
            k => panic!("{k:?} ({}) is gone", mk.comp(id).name),
        }
    }
    println!("without the pan's column {} of {} compositions have no key", gone.len(), mk.comps.len());
    // a re-bake that makes another rock of a bed (same place, other name) is not that bed
    let mut other = b.clone();
    other.strata.cols[0].beds[2].name = "dolomite".into();
    let other = Makeup::of_bake(other);
    let k_lime = (0..mk.comps.len() as CompId).map(|id| mk.key(id)).find(|k| matches!(k, CompKey::Bed { at: (4, 4), bed: 2, pores: Pores::Dry, .. })).expect("the limestone bed");
    assert_eq!(other.id_of(k_lime), None);
}

/// Seed 22's own bake: every key is its own, finds its composition, and a re-bake with a column more (put first, every index
/// moved) finds them all again, each the composition it was (skipped where the bake is not on this machine).
#[test]
fn seed_22_keys_are_unique_and_survive_an_extra_column() {
    let path = bake_path(22, 8);
    let Some(b) = std::fs::read(&path).ok().and_then(|x| Bake::from_bytes(&x)).filter(|b| b.chem.sea.is_some()) else {
        println!("SKIPPED: no second-format bake of seed 22 at {}", path.display());
        return;
    };
    let mk = Makeup::of_bake(b.clone());
    let mut seen = std::collections::HashSet::new();
    for id in 0..mk.comps.len() as CompId {
        assert!(seen.insert(mk.key(id)), "{:?} twice", mk.key(id));
        assert_eq!(mk.id_of(mk.key(id)), Some(id));
    }
    let far = (b.strata.cols.iter().map(|c| c.at.0).max().unwrap() + 40, 3);
    let more = Makeup::of_bake(with_extra_column(&b, far, true));
    let mut moved = 0;
    for id in 0..mk.comps.len() as CompId {
        let k = mk.key(id);
        let now = more.id_of(k).unwrap_or_else(|| panic!("{k:?} ({}) is gone", mk.comp(id).name));
        if !matches!(k, CompKey::Mean(_) | CompKey::Fallback(..)) {
            assert!(same_comp(mk.comp(id), more.comp(now)), "{k:?}: {} against {}", mk.comp(id).name, more.comp(now).name);
        }
        moved += usize::from(now != id);
    }
    println!("seed 22: {} compositions, all with their own key; with a column more (first) {moved} of them change id and all are found", mk.comps.len());
    assert!(moved > mk.comps.len() / 2);
}

/// The bake (ignored: ~25 min at N = 8): `MAKEUP_SEED` (22) and `MAKEUP_N` (8) say which realm; the bake is kept in
/// `bake_path(seed, n)`, read back and compared, and what it holds printed.
#[test]
#[ignore]
fn bake_a_realm() {
    let seed: u32 = std::env::var("MAKEUP_SEED").ok().and_then(|v| v.parse().ok()).unwrap_or(22);
    let n: i32 = std::env::var("MAKEUP_N").ok().and_then(|v| v.parse().ok()).unwrap_or(8);
    let t = std::time::Instant::now();
    let b = Bake::bake_n(seed, n);
    let path = bake_path(seed, n);
    std::fs::create_dir_all(path.parent().unwrap()).unwrap();
    std::fs::write(&path, b.to_bytes()).unwrap();
    let back = Bake::from_bytes(&std::fs::read(&path).unwrap()).expect("read back");
    assert!(back == b, "the bake reads back as written");
    println!("baked seed {seed} at N = {n} in {:.0} s into {}", t.elapsed().as_secs_f64(), path.display());
    println!("{}", b.summary());
}

// ───────────────────────── MAKEUP v3: the ground water in the voxels ─────────────────────────

use super::aquifer::{self, AqIn, ColAq, BAND_EDGES_M, NB};
use crate::world::chem::ground::{self, Lith};

/// A rock list as the realm's ground water holds one: (class, thickness m, the bed's porosity), top down, at 50 Myr, with the realm's own class permeability.
fn toy_rocks(list: &[(Lith, f64, f64)]) -> Vec<GRock> {
    let set = ground::Set::default();
    list.iter()
        .map(|&(lith, th_m, porosity)| {
            let r = ground::Rock { lith, age_yr: 5.0e7, th_m, porosity };
            GRock { lith, age_yr: r.age_yr, th_m, porosity, log_k_m2: set.log_k(&r) }
        })
        .collect()
}

/// Moles of H2O of `m` metres of water over the sample's square kilometre (what the realm's book holds).
fn book_mol(m: f64) -> f64 {
    m * 1.0e6 * 1000.0 / 18.015e-3
}

/// `bake_wet` with the realm's rock list and book in its land columns (a v3 bake): column 0 a weathered crystalline column (a book of 150 m of water),
/// column 1 the pan's (5 m), column 3 the coast's (2 m), column 2 the sea floor (no book).
fn bake_v3() -> Bake {
    let mut b = bake_wet();
    b.chem.cols[0].rocks = toy_rocks(&[(Lith::Saprolite, 15.0, 0.0), (Lith::Fissured, 37.5, 0.0), (Lith::Siliciclastic, 100.0, 0.1), (Lith::Carbonate, 200.0, 0.4), (Lith::Basalt, 300.0, 0.05), (Lith::Crystalline, 2000.0, 0.0)]);
    b.chem.cols[0].ground_mol = book_mol(150.0);
    b.chem.cols[0].k_inf_m_yr = 5.0;
    b.chem.cols[1].rocks = toy_rocks(&[(Lith::SiliciclasticFine, 80.0, 0.1), (Lith::Evaporite, 30.0, 0.02)]);
    b.chem.cols[1].ground_mol = book_mol(5.0);
    b.chem.cols[2].rocks = toy_rocks(&[(Lith::Carbonate, 300.0, 0.4)]);
    b.chem.cols[3].rocks = toy_rocks(&[(Lith::Siliciclastic, 120.0, 0.1)]);
    b.chem.cols[3].ground_mol = book_mol(2.0);
    b.chem.ground.g_m_s2 = 9.80665;
    b
}

fn book_kg(b: &Bake, ci: usize) -> f64 {
    b.chem.cols[ci].ground_mol * 18.015 / 1000.0
}

/// The book closes per column to the kilogram: the water the compositions hold under each land column's sample area beyond their dry record, over the bands
/// the book counts, is the realm's `ground_mol` of H2O, whatever the rock (a crystalline pile with no porosity of its own, a porous pile with a bed of its own
/// record, a basin's pan with a brine in its pores, a coast with the sea under its lens).
#[test]
fn banded_book_closes_to_the_kg_per_column() {
    let b = bake_v3();
    let mk = Makeup::of_bake(b.clone());
    assert_eq!(mk.band_skipped, 0);
    for ci in [0usize, 1, 3] {
        let aq = mk.aquifer(ci as u32).expect("a profile");
        let (want, got) = (book_kg(&b, ci), mk.column_water_kg(ci as u32).unwrap());
        println!("column {ci}: book {want:.6e} kg, comps {got:.6e} kg, scale {:.4} lam {:.4}, perched {}", aq.scale, aq.lam, aq.perched.len());
        assert!((got - want).abs() <= 1.0, "column {ci}: the compositions hold {got} kg of the book's {want} kg");
        assert!((aq.water_kg - want).abs() <= 1.0 && aq.closed, "column {ci}: the closure itself");
    }
    // the sea floor has no book: its profile is the sources' shape, scale 1
    let a2 = mk.aquifer(2).unwrap();
    assert_eq!((a2.scale, a2.lam, a2.book_kg), (1.0, 1.0, 0.0));
}

/// The closure on its own: the crystalline porosity's amplitude when the fixed porosities hold less than the book, one factor under 1 on everything when
/// they hold more, one over 1 when nothing is crystalline; always exact.
#[test]
fn the_closure_takes_each_of_its_three_roads_exactly() {
    let rho = 1000.0;
    let mk_aq = |rocks: &[(Lith, f64, f64)], book_m: f64| {
        ColAq::build(AqIn {
            layers: aquifer::layers_of(&toy_rocks(rocks)),
            own_ref: [0.0; NB],
            table_depth_m: 10.0,
            closure_bot_m: 5000.0,
            book_kg: Some(book_m * 1.0e6 * rho),
            rho,
            h2o: 1.0,
            recharge_m_yr: 0.0,
            g_m_s2: 9.80665,
            area_m2: 1.0e6,
            hill_len_m: 100.0,
            label: "",
        })
    };
    // a crystalline column: 30 m of water is the crystalline shape times a scale
    let a = mk_aq(&[(Lith::Crystalline, 20_000.0, 0.0)], 30.0);
    assert!(a.closed && a.scale > 0.0 && a.lam == 1.0, "{} {}", a.scale, a.lam);
    assert!((a.water_kg - 30.0e6 * rho).abs() < 1e-3, "{}", a.water_kg);
    // a limestone column that holds more than its book: every porosity by one factor under 1
    let b = mk_aq(&[(Lith::Carbonate, 20_000.0, 0.4)], 100.0);
    assert!(b.closed && b.scale == 0.0 && b.lam < 1.0, "{} {}", b.scale, b.lam);
    // the same limestone with the book far over what the limestone holds: the crust below the pile is the crystalline rock to scale
    let c = mk_aq(&[(Lith::Carbonate, 100.0, 0.4)], 5000.0);
    assert!(c.closed && c.scale > 1.0 && c.lam == 1.0, "{} {}", c.scale, c.lam);
    // a book of nothing: no water at all
    let d = mk_aq(&[(Lith::Crystalline, 20_000.0, 0.0)], 0.0);
    assert!(d.closed && d.water_kg == 0.0 && d.lam == 0.0);
}

/// The laws, against what the sources print.
#[test]
fn the_porosity_and_permeability_laws_are_the_sources() {
    use aquifer::*;
    // the bands tile the 10 km, and a depth is in the band it is in
    assert_eq!(BAND_EDGES_M[0], 0.0);
    assert_eq!(BAND_EDGES_M[NB], D_MAX_M);
    for b in 0..NB {
        assert!(BAND_EDGES_M[b] < BAND_EDGES_M[b + 1]);
        assert_eq!(band_of(0.5 * (BAND_EDGES_M[b] + BAND_EDGES_M[b + 1])), b);
        assert!((overlap(b, 0.0, D_MAX_M) - (BAND_EDGES_M[b + 1] - BAND_EDGES_M[b])).abs() < 1e-9);
    }
    assert_eq!(band_of(1.0e9), NB - 1);
    // the fracture porosity is SKB's by bin, and falls on the cubic law's tail to 6.3e-6 at 10 km (Ingebritsen & Manning's figure: about 5e-6)
    assert!((fracture_phi(50.0) - 3.225e-3).abs() < 1e-9 && (fracture_phi(500.0) - 5.975e-4).abs() < 1e-9);
    let tail = fracture_phi(10_000.0);
    assert!(tail > 4.0e-6 && tail < 9.0e-6, "{tail}");
    for d in [10.0, 100.0, 300.0, 700.0, 1500.0, 5000.0, 9000.0] {
        assert!(fracture_phi(d + 1.0) <= fracture_phi(d) + 1e-12, "fractures close with depth: {d}");
        assert!(crystalline_phi(d) > 0.0015 && crystalline_phi(d) < 0.01);
    }
    // a lava's porosity: Hole 504B's 12.5 / 8.5 / 2 % of one another
    assert_eq!((basalt_depth_factor(10.0), basalt_depth_factor(300.0)), (1.0, 8.5 / 12.5));
    assert_eq!(basalt_depth_factor(2000.0), 2.0 / 12.5);
    // permeability is the realm's: the class value at 100 m, the depth law's fall past it (Manning & Ingebritsen's z^-3.2 below 800 m)
    let l = Layer { top: 0.0, bot: 10_000.0, lith: Lith::Crystalline, phi_realm: 0.0, log_k_m2: -14.1, norm: 1.0 };
    assert!((l.k_m2(100.0).log10() + 14.1).abs() < 1e-9);
    let (k1, k2) = (l.k_m2(2000.0), l.k_m2(4000.0));
    assert!(((k1 / k2).log2() - 3.2).abs() < 1e-6, "z^-3.2 below 800 m: {}", (k1 / k2).log2());
    // a conductivity: 1e-13 m2 at 1000 kg/m3, 9.80665 m/s2, 1 mPa s is 9.8e-7 m/s
    let k = aquifer::k_m_yr(1.0e-13, 9.80665) / (365.25 * 86400.0);
    assert!((k / 9.80665e-7 - 1.0).abs() < 1e-9, "{k}");
    // Meinzer's classes
    for (q, c) in [(12.0, 1), (5.0, 2), (0.5, 3), (0.05, 4), (0.005, 5), (5e-4, 6), (5e-5, 7), (5e-6, 8)] {
        assert_eq!(spring_class(q), c, "{q} m3/s");
    }
}

/// A perched body over an aquitard: the Dupuit mound's crest `(L/2) sqrt((N - Kv)/Kh)`, spread as its lateral mean over the layer it stands in, only where
/// the recharge is more than the aquitard passes, and only with unsaturated rock under it.
#[test]
fn a_perched_body_is_a_dupuit_mound_over_an_aquitard() {
    let rocks = toy_rocks(&[(Lith::Saprolite, 30.0, 0.0), (Lith::SiliciclasticFine, 20.0, 0.1), (Lith::Crystalline, 20_000.0, 0.0)]);
    let layers = aquifer::layers_of(&rocks);
    let g = 9.80665;
    let n = 0.24;
    // the table far under (200 m): the saprolite's conductivity 1e-6 m/s over the fine mudstone's
    let p = aquifer::perched_bodies(&layers, n, 200.0, g, 100.0);
    assert_eq!(p.len(), 1, "{p:?}");
    let (k1, kv) = (p[0].k_above_m_yr, p[0].k_vertical_below_m_yr);
    assert!(kv < n && k1 > 10.0 * kv);
    let want = 100.0 * ((n - kv) / k1).sqrt();
    assert!((p[0].h_max_m - want).abs() < 1e-9, "{} against {want}", p[0].h_max_m);
    // it stands on the aquitard's top, as its lateral mean (pi/4 of the crest)
    assert_eq!(p[0].bot_m, 30.0);
    assert!((30.0 - p[0].top_m - std::f64::consts::FRAC_PI_4 * want).abs() < 1e-9);
    // a table in the aquitard (40 m: 10 m of the fine mudstone over it is the unsaturated rock under the body): the same body (the mound sits on its top)
    assert_eq!(aquifer::perched_bodies(&layers, n, 40.0, g, 100.0).len(), 1);
    // a table 1 m under the aquitard's top: under `PERCH_MIN_UNSAT_M` of unsaturated rock, the body is the table's own fringe, none; a table over it, none
    // (restated from the first version of this test, which asked for the whole layer over the table: the source's test is the unsaturated zone under the
    // body, which a layer holding the table gives as well)
    assert!(aquifer::perched_bodies(&layers, n, 31.0, g, 100.0).is_empty());
    assert!(aquifer::perched_bodies(&layers, n, 20.0, g, 100.0).is_empty());
    // and no recharge, none either
    assert!(aquifer::perched_bodies(&layers, 0.0, 200.0, g, 100.0).is_empty());
    // a recharge the aquitard passes (a mudstone of 1e-14 m2 passes 0.003 m/s x ... far more than 0.24 m/yr): none
    let tight = aquifer::layers_of(&toy_rocks(&[(Lith::Saprolite, 30.0, 0.0), (Lith::Unconsolidated, 20.0, 0.3), (Lith::Crystalline, 20_000.0, 0.0)]));
    assert!(aquifer::perched_bodies(&tight, 0.002, 200.0, g, 100.0).is_empty() || aquifer::perched_bodies(&tight, 0.002, 200.0, g, 100.0)[0].h_max_m < 1.0);
    // and in a column the water is in the voxels: the body's depths answer wet over a dry table
    let mut b = bake_v3();
    b.chem.cols[0].rocks = rocks;
    b.chem.cols[0].water = Some(WaterRec { z_m: 120.0, head_m: -80.0, depth_m: 200.0, spring: false, recharge_m_yr: n, runoff_m_yr: 0.0 });
    let mk = Makeup::of_bake(b.clone());
    let aq = mk.aquifer(0).unwrap();
    assert_eq!(aq.perched.len(), 1);
    let (top, bot) = (aq.perched[0].top_m, aq.perched[0].bot_m);
    let granite = voxel::rock_mat(Rock::Granite);
    let mid = 0.5 * (top + bot);
    assert_eq!(mk.pores_at(4500.0, 4500.0, mid), Pores::Dry, "the table is under it");
    let c = mk.comp(mk.comp_at(granite, 4500.0, 4500.0, -mid, mid));
    let d = mk.comp(mk.comp_at(granite, 4500.0, 4500.0, -(bot + 3.0), bot + 3.0));
    assert!(c.density > d.density, "the perched body's pores hold the ground water ({} against {}), the rock under it dry", c.density, d.density);
    assert_eq!(aquifer::perched_bodies(&aq.layers, n, 200.0, g, 100.0)[0].top_m, top);
    // and the book still closes with the perched water in it
    assert!((mk.column_water_kg(0).unwrap() - book_kg(&b, 0)).abs() <= 1.0);
}

/// The v2 compositions are in the v3 makeup under their own keys and ids: a bake with the realm's rock list holds every composition the same bake without
/// it did, at the same id, and the banded ones come after (so a saved edit of the one loads in the other).
#[test]
fn the_v2_compositions_are_the_v3_ones_and_the_banded_come_after() {
    let b3 = bake_v3();
    let mut b2 = b3.clone();
    for c in b2.chem.cols.iter_mut() {
        c.rocks.clear();
    }
    let (m2, m3) = (Makeup::of_bake(b2), Makeup::of_bake(b3));
    assert!(m3.comps.len() > m2.comps.len() + 20, "{} against {}", m3.comps.len(), m2.comps.len());
    for id in 0..m2.comps.len() as CompId {
        let k = m2.key(id);
        assert_eq!(m3.id_of(k), Some(id), "{k:?}: {}", m2.comp(id).name);
        assert_eq!(m3.comp(id).name, m2.comp(id).name);
        assert_eq!(m3.comp(id).density, m2.comp(id).density);
    }
    let mut banded = 0;
    for id in m2.comps.len() as CompId..m3.comps.len() as CompId {
        match m3.key(id) {
            CompKey::Banded { .. } => banded += 1,
            k => panic!("{k:?} after the v2 compositions"),
        }
    }
    assert_eq!(banded, m3.comps.len() - m2.comps.len());
    // a v2 bake reads and behaves as v2 (no profile)
    assert!(m2.aquifer(0).is_none() && m3.aquifer(0).is_some());
}

/// Every pore water is whole and the wells, springs and water_at answer in a toy.
#[test]
fn the_wet_compositions_are_whole_and_the_water_is_where_the_profile_says() {
    let b = bake_v3();
    let mk = Makeup::of_bake(b.clone());
    for c in &mk.comps {
        let m: f64 = c.minerals.iter().map(|x| x.1).sum();
        let e: f64 = c.el.iter().sum();
        assert!((m - 1.0).abs() < 1e-6 && (e - 1.0).abs() < 1e-6, "{}: minerals {m} elements {e}", c.name);
        assert!(c.density > 0.5 && c.density < 20_000.0, "{}: density {}", c.name, c.density);
    }
    // the crystalline basement of column 0 (granite, 2,000 m from the pile's floor: 300 m basalt, 200 m limestone, 100 m mudstone, 2 m regolith over it), dry
    // over the table and holding the crystalline porosity's water under it, more near the surface than far under
    let granite = voxel::rock_mat(Rock::Granite);
    let d = 2500.0;
    let deep = mk.comp(mk.comp_at(granite, 4500.0, 4500.0, -d, d));
    let deeper = mk.comp(mk.comp_at(granite, 4500.0, 4500.0, -8000.0, 8000.0));
    let dry = mk.comps.iter().find(|c| c.name == "granite" && c.source == deep.source).expect("the dry granite");
    assert!(deep.density > dry.density && deeper.density > dry.density);
    // the water a wet composition holds beyond its own dry bed's (the dry bed of the same name and source)
    let w = |c: &Comp| {
        let dry = mk.comps.iter().find(|d| d.name == c.name.split(" (pores").next().unwrap() && d.source == c.source).expect("the dry bed");
        c.mineral(Mineral::Water) * c.density - dry.mineral(Mineral::Water) * dry.density
    };
    // the profile's porosity falls with depth (the fractures close: the matrix's 0.2 % stays), and the compositions carry it
    let aq = mk.aquifer(0).unwrap();
    assert!(aq.phi(aquifer::band_of(d)) >= aq.phi(aquifer::band_of(8000.0)) && aq.phi(aquifer::band_of(200.0)) > aq.phi(aquifer::band_of(8000.0)), "the crust holds less water deeper");
    let f0 = mk.fluids.soil[0].as_ref().unwrap();
    assert!((w(deep) - aq.phi(aquifer::band_of(d)) * f0.density).abs() < 1e-6 * f0.density, "{} against {}", w(deep), aq.phi(aquifer::band_of(d)) * f0.density);
    // a banded composition's water is the profile's: phi x the fluid's density (the dry bed has no porosity of its own and no own record to subtract: its own
    // record stays in it)
    let aq = mk.aquifer(0).unwrap();
    let f = mk.fluids.soil[0].as_ref().unwrap();
    let band = aquifer::band_of(8000.0);
    // (column 0's interface stands 3.5 km down, delta x 100 m over the sea: 8 km down the pores hold the sea's water)
    assert!(deeper.name.contains("pores of sea water"), "{}", deeper.name);
    let sea_rho = mk.fluids.sea.density;
    assert!((w(deeper) - aq.phi(band) * sea_rho).abs() < 1e-6 * sea_rho, "{} against {}", w(deeper), aq.phi(band) * sea_rho);
    // the pan's column: a brine in its pores, not the fresh water
    let mud = voxel::rock_mat(Rock::Shale);
    let pan_comp = mk.comp(mk.comp_at(mud, 12_500.0, 4_500.0, -60.0, 60.0));
    assert!(pan_comp.name.contains("brine"), "{}", pan_comp.name);
    // the coast: the sea's water under the lens' interface
    let sand = voxel::rock_mat(Rock::Sandstone);
    let sea_pores = mk.comp(mk.comp_at(sand, 28_500.0, 4_500.0, -60.0, 60.0));
    assert!(sea_pores.name.contains("sea water"), "{}", sea_pores.name);
    assert!(sea_pores.frac(El::Cl) > 0.0);
    // a well: dry above the table, a yield under it that grows with depth, the realm's own conductivity
    assert_eq!(mk.well_at(4500.0, 4500.0, 10.0, 0.5).unwrap().limit, "dry");
    let (w1, w2) = (mk.well_at(4500.0, 4500.0, 40.0, 0.5).unwrap(), mk.well_at(4500.0, 4500.0, 80.0, 0.5).unwrap());
    println!("wells: 40 m {w1:?}\n       80 m {w2:?}");
    assert!(w1.q_m3_d > 0.0 && w2.q_m3_d > w1.q_m3_d, "{} {}", w1.q_m3_d, w2.q_m3_d);
    assert!((w1.saturated_m - 20.0).abs() < 1e-9);
}

/// The Thiem well against its own formula: the wall's Dupuit-Thiem, the recharge-balance radius, the cap, the bottom's flat inflow.
#[test]
fn the_thiem_well_is_its_formula() {
    let layers = aquifer::layers_of(&toy_rocks(&[(Lith::Fissured, 50.0, 0.0), (Lith::Crystalline, 20_000.0, 0.0)]));
    let aq = ColAq::build(AqIn { layers, own_ref: [0.0; NB], table_depth_m: 5.0, closure_bot_m: 5000.0, book_kg: None, rho: 1000.0, h2o: 1.0, recharge_m_yr: 0.3, g_m_s2: 9.80665, area_m2: 1.0e6, hill_len_m: 100.0, label: "" });
    let g = 9.80665;
    let y = aquifer::well_yield(&aq, 5.0, 15.0, 0.6, 0.3, g);
    assert_eq!(y.saturated_m, 10.0);
    // the wall's yield is Q = pi K (h_e^2 - h_w^2) / ln(R / r)
    let want = std::f64::consts::PI * y.k_m_d * (10.0f64.powi(2) - aquifer::WELL_MARGIN_M.powi(2)) / (y.radius_of_influence_m / 0.6).ln();
    assert!((y.wall_m3_d / want - 1.0).abs() < 1e-9, "{} against {want}", y.wall_m3_d);
    // the bottom's: 5.5 r K H
    assert!((y.bottom_m3_d / (5.5 * 0.6 * y.k_m_d * (10.0 - aquifer::WELL_MARGIN_M)) - 1.0).abs() < 1e-9);
    assert!((y.q_m3_d - y.wall_m3_d - y.bottom_m3_d).abs() < 1e-9);
    // R is the recharge's: pi R^2 N = Q (unless the cap)
    if y.limit == "recharge" {
        let r = (y.q_m3_d / (std::f64::consts::PI * 0.3 / 365.25)).sqrt();
        assert!((r / y.radius_of_influence_m - 1.0).abs() < 1e-6, "{r} against {}", y.radius_of_influence_m);
    }
    // a deeper well gives more, a wider one gives more, a well with no recharge is capped at the cap radius
    assert!(aquifer::well_yield(&aq, 5.0, 25.0, 0.6, 0.3, g).q_m3_d > y.q_m3_d);
    assert!(aquifer::well_yield(&aq, 5.0, 15.0, 1.2, 0.3, g).q_m3_d > y.q_m3_d);
    let dry_land = aquifer::well_yield(&aq, 5.0, 15.0, 0.6, 0.0, g);
    assert_eq!((dry_land.limit, dry_land.radius_of_influence_m), ("cap", aquifer::WELL_R_CAP_M));
    // a well that stops short of the table is dry
    assert_eq!(aquifer::well_yield(&aq, 5.0, 5.2, 0.6, 0.3, g).limit, "dry");
}

/// The bake of seed 22 the real-bake tests of MAKEUP v3 read: N = 8 where it is kept, else N = 16 (the same realm on a coarser block).
fn v3_bake_of_22() -> Option<(Bake, i32)> {
    for n in [8, 16] {
        let path = bake_path(22, n);
        if let Some(b) = std::fs::read(&path).ok().and_then(|x| Bake::from_bytes(&x)).filter(|b| b.chem.maps.is_some() && b.chem.cols.iter().any(|c| !c.rocks.is_empty())) {
            return Some((b, n));
        }
    }
    println!("SKIPPED: no third-format bake of seed 22 in {} (run `bake_a_realm --ignored`)", bake_path(22, 8).display());
    None
}

fn pct(v: &mut Vec<f64>, p: f64) -> f64 {
    v.sort_by(|a, b| a.total_cmp(b));
    if v.is_empty() { f64::NAN } else { v[((v.len() - 1) as f64 * p).round() as usize] }
}

/// Seed 22's realm: the book of every land column closes in its compositions to the kilogram, the map of the table and its springs are the realm's own pass
/// (converged, balanced), and the numbers are printed.
#[test]
fn seed_22_ground_water_closes_in_every_column() {
    let Some((b, n)) = v3_bake_of_22() else { return };
    let t = std::time::Instant::now();
    let mk = Makeup::of_bake(b.clone());
    println!("N = {n}: {} compositions ({} banded) from {} columns in {:.2} s; columns without bands for want of ids: {}", mk.comps.len(), mk.comps.iter().enumerate().filter(|(i, _)| matches!(mk.key(*i as CompId), CompKey::Banded { .. })).count(), mk.strata.cols.len(), t.elapsed().as_secs_f64(), mk.band_skipped);
    assert_eq!(mk.band_skipped, 0);
    let m = b.chem.maps.as_ref().unwrap();
    println!("the realm's 1 km table: {} cells, converged {}, residual {:.2e} m, imbalance {:.2e}, {:.1} s; head at the columns' cells differs from the realm's own by at most {:.3e} m, the pass's book from the realm's by {:.2} % at worst", m.cells(), m.converged, m.resid_m, m.imbalance, m.secs, m.max_dev_head_m, m.max_dev_book * 100.0);
    assert!(m.converged && m.imbalance.abs() < 1.0e-6 && m.max_dev_head_m < 1.0e-6, "the map is the realm's own pass");
    let (mut worst, mut worst_rel, mut closed, mut land, mut thin) = (0.0f64, 0.0f64, 0usize, 0usize, 0usize);
    let (mut scales, mut lams, mut perched, mut perched_cols, mut books_m, mut table_d, mut crystal_phi, mut crystal_k) = (vec![], vec![], 0usize, 0usize, vec![], vec![], vec![], vec![]);
    for (ci, c) in b.chem.cols.iter().enumerate() {
        let Some(aq) = mk.aquifer(ci as u32) else { continue };
        if c.submerged || c.ground_mol <= 0.0 {
            continue;
        }
        land += 1;
        let want = c.ground_mol * 18.015 / 1000.0;
        let got = mk.column_water_kg(ci as u32).unwrap();
        worst = worst.max((got - want).abs());
        worst_rel = worst_rel.max(((got - want) / want).abs());
        closed += usize::from(aq.closed);
        thin += usize::from(aq.closure_bot_m < aquifer::D_MAX_M);
        scales.push(aq.scale);
        lams.push(aq.lam);
        perched += aq.perched.len();
        for p in &aq.perched {
            println!("  perched body in column {ci} at {:?}: {:.1}-{:.1} m under the ground (crest {:.1} m), over the aquitard at {:.1} m; the table {:.1} m down", b.strata.cols[ci].at, p.top_m, p.bot_m, p.h_max_m, p.bot_m, aq.table_depth_m);
        }
        perched_cols += usize::from(!aq.perched.is_empty());
        books_m.push(want / 1000.0 / b.strata.area_m2);
        table_d.push(aq.table_depth_m);
        crystal_phi.push(aq.phi(NB - 1));
        crystal_k.push(aq.shape.log_k[NB - 1]);
    }
    println!("{land} land columns: {closed} closed; the largest error {worst:.3e} kg ({worst_rel:.2e} of the book); {thin} with a book that stops over 10 km");
    println!("book (m of water) p10 {:.1} p50 {:.1} p90 {:.1}; table depth p50 {:.1} m", pct(&mut books_m.clone(), 0.1), pct(&mut books_m, 0.5), pct(&mut books_m.clone(), 0.9), pct(&mut table_d, 0.5));
    let wide = scales.iter().filter(|&&s| s > 0.0).count();
    println!("crystalline porosity scale s_c (1 = the sources' fractures and matrix): p10 {:.2} p50 {:.2} p90 {:.2} max {:.2}; {wide} columns solve for it, {} thin the fixed porosities (lam < 1: p50 {:.3}), {} with lam > 1", pct(&mut scales.clone(), 0.1), pct(&mut scales.clone(), 0.5), pct(&mut scales.clone(), 0.9), scales.iter().cloned().fold(0.0, f64::max), lams.iter().filter(|&&l| l < 1.0).count(), pct(&mut lams.clone(), 0.5), lams.iter().filter(|&&l| l > 1.0).count());
    println!("deepest band porosity p50 {:.4}, its log10 k p50 {:.2}; perched bodies: {perched} in {perched_cols} columns", pct(&mut crystal_phi, 0.5), pct(&mut crystal_k, 0.5));
    assert!(closed == land, "every land column closes ({closed} of {land})");
    assert!(worst <= 1.0 || worst_rel <= 1.0e-12, "the compositions hold the book: worst {worst} kg");
}

/// Seed 22's springs and wells: the springs are the map's own, biggest first, each at the ground where the realm's pass put the table; a dug well gives
/// more the deeper it goes under the table, and nothing above it.
#[test]
fn seed_22_springs_and_wells() {
    let Some((b, _)) = v3_bake_of_22() else { return };
    let mk = Makeup::of_bake(b.clone());
    let sp = mk.springs();
    println!("{} springs; the biggest {:?}", sp.len(), sp.first());
    assert!(!sp.is_empty());
    assert!(sp.windows(2).all(|w| w[0].discharge_m3_yr >= w[1].discharge_m3_yr));
    let m = b.chem.maps.as_ref().unwrap();
    let mut classes = [0usize; 9];
    for s in &sp {
        let i = (s.cell.1 * crate::world::geology::W + s.cell.0) as usize;
        assert!(m.spring[i] && m.z_m[i] > 0 && (s.head_m - s.ground_m).abs() < 1.0e-3 + 0.5 * s.ground_m.abs().max(1.0), "{s:?}");
        assert!(s.discharge_m3_yr > 0.0 && s.discharge_l_s > 0.0);
        classes[s.class as usize] += 1;
    }
    println!("Meinzer classes of the springs (1 = over 10 m3/s ... 8 = under 10 cm3/s): {:?}", &classes[1..]);
    // the wells of the columns with a book: depth 20 m under the table in a 0.5 m-radius well
    let mut ys = vec![];
    let mut shown = 0;
    for (ci, c) in mk.cols.iter().enumerate() {
        let Some(aq) = c.aq.as_ref() else { continue };
        if mk.chem.cols[ci].submerged || mk.chem.cols[ci].ground_mol <= 0.0 {
            continue;
        }
        let (x, y) = ((c.at.0 as f64 + 0.5) * voxel::CELL_M, (c.at.1 as f64 + 0.5) * voxel::CELL_M);
        let td = aq.table_depth_m;
        let dry = mk.well_at(x, y, (td - 1.0).max(0.1), 0.5).unwrap();
        assert_eq!(dry.limit, "dry");
        let w1 = mk.well_at(x, y, td + 5.0, 0.5).unwrap();
        let w2 = mk.well_at(x, y, td + 20.0, 0.5).unwrap();
        assert!(w2.q_m3_d >= w1.q_m3_d && w1.q_m3_d > 0.0, "{ci}: {} {}", w1.q_m3_d, w2.q_m3_d);
        ys.push(w2.q_m3_d);
        if shown < 4 {
            println!("column {ci} at {:?}: table {td:.1} m; well to {:.0} m: {:.2} m3/d (K {:.2e} m/d, R {:.0} m, {}); to {:.0} m: {:.2} m3/d", c.at, td + 5.0, w1.q_m3_d, w1.k_m_d, w1.radius_of_influence_m, w1.limit, td + 20.0, w2.q_m3_d);
            shown += 1;
        }
    }
    println!("wells 20 m under the table, 0.5 m radius, over {} land columns: p10 {:.2} p50 {:.2} p90 {:.2} m3/day", ys.len(), pct(&mut ys.clone(), 0.1), pct(&mut ys.clone(), 0.5), pct(&mut ys, 0.9));
}

/// A save made on the v2 bake (a `GRN2` record of 1 m blocks, each a composition of the v2 makeup named by its key, `target/planet-cache/makeup/v2-fixtures`, made by
/// the v2 code before the v3 one was written) loads on the v3 bake of the same realm: every v2 key is still a key of the v3 makeup and finds the composition it
/// found (the same id, name and density), and the leaves the save replays are the ones it was made of.
#[test]
fn a_save_made_on_the_v2_bake_loads_on_the_v3_bake() {
    use crate::world::grain::{Grain, RealmGround};
    let dir = std::path::Path::new("target/planet-cache/makeup/v2-fixtures");
    let (Ok(keys), Ok(save), Ok(leaves)) = (std::fs::read_to_string(dir.join("keys.tsv")), std::fs::read(dir.join("save-0.grn")), std::fs::read_to_string(dir.join("leaves.tsv"))) else {
        println!("SKIPPED: no v2 fixtures in {}", dir.display());
        return;
    };
    let Some(b) = std::fs::read(bake_path(22, 8)).ok().and_then(|x| Bake::from_bytes(&x)).filter(|b| b.chem.maps.is_some()) else {
        println!("SKIPPED: no third-format bake of seed 22 at N = 8");
        return;
    };
    let mk = std::sync::Arc::new(Makeup::of_bake(b));
    // every v2 key resolves, to the composition the v2 makeup had under it
    let hex = |s: &str| -> Vec<u8> { (0..s.len()).step_by(2).map(|i| u8::from_str_radix(&s[i..i + 2], 16).unwrap()).collect() };
    let mut n = 0;
    for line in keys.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let (key, n_read) = CompKey::read(&hex(f[0])).expect("a v2 key reads");
        assert_eq!(n_read, f[0].len() / 2);
        let id = mk.id_of(key).unwrap_or_else(|| panic!("the v2 key {key:?} ({}) is gone from the v3 makeup", f[5]));
        let c = mk.comp(id);
        assert_eq!(c.name, f[5], "{key:?}");
        assert_eq!(c.mat.to_string(), f[1]);
        assert!((c.density - f[2].parse::<f64>().unwrap()).abs() < 1e-6 * c.density, "{key:?}: {} kg/m3 against the v2's {}", c.density, f[2]);
        n += 1;
    }
    println!("{n} v2 keys, every one in the v3 makeup with its name, material and density");
    // the save loads and replays the same leaves
    let v = std::sync::Arc::new(Voxels::new(crate::world::settings::Settings::of(22), voxel::Spec::default()));
    let mut gr = Grain::with_ground(RealmGround::new(v, mk.clone()));
    gr.ensure_all_roots();
    let applied = gr.load_region(&save).expect("the v2 save loads on the v3 makeup");
    let got = gr.edit_leaves();
    println!("the save loaded: {applied} leaves applied, {} edit leaves; the fixture has {} lines", got.len(), leaves.lines().count());
    assert_eq!(got.len(), leaves.lines().count());
    let want: std::collections::HashMap<String, (String, String)> = leaves
        .lines()
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f[0].to_string(), (f[1].to_string(), f[2].to_string()))
        })
        .collect();
    for (cell, mat, comp) in got {
        let mut kb = Vec::new();
        mk.key(comp).write(&mut kb);
        let hx: String = kb.iter().map(|x| format!("{x:02x}")).collect();
        let (wm, wk) = want.get(&format!("{cell:?}")).unwrap_or_else(|| panic!("{cell:?} is not in the fixture"));
        assert_eq!((mat.to_string(), hx), (wm.clone(), wk.clone()), "{cell:?}");
    }
}

/// The table in the voxels' frame: the realm's map gives the depth under ITS ground, the voxels' own ground (another history: its coasts and heights
/// differ) says what stands over it. The depth is carried to the voxels' ground and never under the sea's level; a cell the realm has under its sea but the
/// voxels have as land takes the nearest land cell's depth; the sample cell keeps its column's own table.
#[test]
fn the_table_follows_the_voxels_ground_and_never_goes_under_the_sea() {
    use crate::world::geology::{H, W};
    let mut b = bake_v3();
    let n = (W * H) as usize;
    let mut m = GroundMaps { z_m: vec![0; n], head_m: vec![0.0; n], spring: vec![false; n], saturated: vec![0.0; n], spring_m3_yr: vec![0.0; n], coast_m3_yr: vec![0.0; n], recharge_m_yr: vec![0.0; n], converged: true, ..GroundMaps::default() };
    // land over the first block (cells 0..8): the ground 120 m, the table 100 m over the sea (depth 20); a spring at (1,1); the sea elsewhere
    for y in 0..8usize {
        for x in 0..8usize {
            m.z_m[y * W as usize + x] = 120;
            m.head_m[y * W as usize + x] = 100.0;
        }
    }
    m.z_m[W as usize + 1] = 30;
    m.head_m[W as usize + 1] = 30.0;
    m.spring[W as usize + 1] = true;
    b.chem.maps = Some(m);
    let mk = Makeup::of_bake(b.clone());
    let delta = b.chem.ground.delta();
    let ci = mk.column_of(2500.0, 2500.0).expect("column 0");
    // a cell of the block that is not the sample cell: the map's depth under the voxels' ground, the interface under it
    let t = mk.table_in(ci, 2500.0, 2500.0, Some(120.0)).unwrap();
    assert!((t.depth_m - 20.0).abs() < 1e-9 && (t.salt_below_m - (120.0 + delta * 100.0)).abs() < 1e-6, "{t:?}");
    // the voxels' ground higher: the same depth, the table higher over the sea
    let t = mk.table_in(ci, 2500.0, 2500.0, Some(520.0)).unwrap();
    assert!((t.depth_m - 20.0).abs() < 1e-9 && (t.salt_below_m - (520.0 + delta * 500.0)).abs() < 1e-6, "{t:?}");
    // the voxels' ground lower than the realm's table is deep: the table rises to the sea level (at the ground's depth) and the interface with it
    let t = mk.table_in(ci, 2500.0, 2500.0, Some(8.0)).unwrap();
    assert!((t.depth_m - 8.0).abs() < 1e-9 && (t.salt_below_m - 8.0).abs() < 1e-9, "the table does not stand under the sea level: {t:?}");
    assert_eq!(t.pores_at(7.0), Pores::Dry);
    assert_eq!(t.pores_at(9.0), Pores::Sea);
    // the realm's own frame (no ground told): the realm's ground
    let t = mk.table_in(ci, 2500.0, 2500.0, None).unwrap();
    assert!((t.depth_m - 20.0).abs() < 1e-9 && (t.salt_below_m - (120.0 + delta * 100.0)).abs() < 1e-6, "{t:?}");
    // the spring cell of the map
    let t = mk.table_in(ci, 1500.0, 1500.0, None).unwrap();
    assert!(t.spring && t.depth_m == 0.0, "{t:?}");
    // the sample cell keeps its column's own table (depth 20, 100 m over the sea)
    let own = mk.table_in(ci, 4500.0, 4500.0, Some(120.0)).unwrap();
    assert_eq!(own.depth_m, 20.0);
    // a cell of a neighbouring block under the realm's sea (x 8..15, no land) takes the nearest land cell's depth when the voxels' ground is land
    let near = mk.table_in(mk.column_of(10_500.0, 2_500.0).unwrap(), 10_500.0, 2_500.0, Some(60.0)).unwrap();
    assert!((near.depth_m - 20.0).abs() < 1e-9, "{near:?}");
    // and the compositions follow: the voxels' rock at the cell is wet from that depth down
    let granite = voxel::rock_mat(Rock::Granite);
    let wet = |depth: f64| mk.comp_in(granite, 2500.0, 2500.0, 120.0 - depth, depth, Wet::Table);
    assert_ne!(wet(10.0), wet(30.0), "dry over the table, wet under it");
    assert!(mk.comp(wet(30.0)).density > mk.comp(wet(10.0)).density);
}

/// The seed-state reader and `water_at` over the real voxels of seed 22: a box of 4 m cells over a hillside, one column of cells at a time. The cells over the
/// table hold no water, the cells under it hold the porosity's worth of the fluid, a cell the table crosses the share of it under the table, and each cell
/// is what `water_at` says of its centre.
#[test]
fn seed_22_water_in_the_voxels_and_its_seed_reader() {
    let Some((b, _)) = v3_bake_of_22() else { return };
    let mk = Makeup::of_bake(b.clone());
    let geo = crate::world::settings::Settings::of(22);
    let v = Voxels::new(geo, voxel::Spec::default());
    // a land column of the bake, at its sample cell's centre
    let (ci, ix) = mk.cols.iter().enumerate().find(|(ci, c)| c.aq.as_ref().is_some_and(|a| a.table_depth_m > 10.0 && a.table_depth_m < 60.0) && !mk.chem.cols[*ci].submerged && mk.chem.cols[*ci].ground_mol > 0.0).expect("a land column");
    let (x0, y0) = ((ix.at.0 as f64) * voxel::CELL_M + 400.0, (ix.at.1 as f64) * voxel::CELL_M + 400.0);
    let col = v.column(x0 + 8.0, y0 + 8.0, true);
    let z0 = ((col.ground - 100.0) / 4.0).floor() * 4.0;
    let region = crate::world::liquid::Region { x0, y0, z0, h: 4.0, n: [4, 4, 40] };
    let cells = mk.seed_water(&v, &region);
    assert_eq!(cells.len(), 4 * 4 * 40);
    let (mut dry, mut wet, mut part, mut kg) = (0, 0, 0, 0.0f64);
    for k in 0..40 {
        for j in 0..4 {
            for i in 0..4 {
                let c = cells[(k * 4 + j) * 4 + i];
                assert!((0.0..=1.0).contains(&c.saturation) && c.water_kg >= 0.0);
                let (mx, my, z) = (x0 + (i as f64 + 0.5) * 4.0, y0 + (j as f64 + 0.5) * 4.0, z0 + (k as f64 + 0.5) * 4.0);
                let w = mk.water_at(&v, mx, my, z);
                match c.saturation {
                    s if s == 0.0 => dry += 1,
                    s if s == 1.0 => wet += 1,
                    _ => part += 1,
                }
                if c.saturation == 1.0 {
                    assert!(w.saturation == 1.0 || voxel::is_solid(mk.comp(w.comp).mat) == false || w.perched || w.water != Pores::Dry, "{w:?}");
                    let rho = w.chemistry.map_or(1000.0, |f| f.density);
                    assert!((f64::from(c.water_kg) - w.porosity * rho * 64.0).abs() < 1e-3 * (w.porosity * rho * 64.0) + 1e-3, "{} against {}", c.water_kg, w.porosity * rho * 64.0);
                    assert!((f64::from(c.head_m) - w.head_m).abs() < 1e-3 && c.permeability_m2 > 0.0 && w.permeability_m2 > 0.0);
                    assert!(w.conductivity_m_s > 0.0 && w.chemistry.is_some());
                    // WIRE: the H2O is the fluid less its solutes; full pores hold it; the column is the point's
                    let dis = w.chemistry.map_or(0.0, |f| f.dissolved);
                    assert!((c.h2o_kg - f64::from(c.water_kg) * (1.0 - dis)).abs() < 1e-3 * c.h2o_kg.max(1.0), "{c:?}");
                    assert!(c.cap_h2o_kg >= c.h2o_kg * (1.0 - 1e-9) && c.column == mk.column_of(mx, my).unwrap());
                }
                if c.saturation == 0.0 && w.porosity > 0.0 {
                    assert_eq!(w.water, Pores::Dry);
                }
                kg += f64::from(c.water_kg);
            }
        }
    }
    println!("column {ci}: ground {:.1} m, table {:.1} m under it; the box (z {z0:.0}..{:.0}): {dry} dry cells, {wet} full, {part} crossed by the table; {kg:.3e} kg of water", col.ground, mk.water_at(&v, x0 + 8.0, y0 + 8.0, col.ground - 1.0).table_depth_m, z0 + 160.0);
    assert!(dry > 0 && wet > 0, "a box across the table has both");
    assert!(kg > 0.0);
}

/// The grams of each element per kilogram that a composition's minerals hold by their formulas (the glass and the traces by
/// their own element fractions); the water, the core's alloy and the air hold the rest by the composition's elements.
fn formula_elements(c: &Comp) -> ([f64; N_EL], f64) {
    let mut placed = [0.0f64; N_EL];
    let mut rest = 0.0;
    for &(m, f) in &c.minerals {
        match m {
            Mineral::Glass => (0..N_EL).for_each(|i| placed[i] += f * c.glass_el[i]),
            Mineral::Trace => (0..N_EL).for_each(|i| placed[i] += f * c.trace_el[i]),
            Mineral::Water | Mineral::Gas | Mineral::Deep(Deep::Alloy) => rest += f,
            _ => {
                let (fm, mm) = (m.formula().expect("a formula"), m.molar_mass().expect("a molar mass"));
                for (e, n) in fm {
                    placed[e as usize] += f / mm * n as f64 * phase::atomic_weight(e).unwrap_or(0.0);
                }
            }
        }
    }
    (placed, rest)
}

#[test]
fn every_compositions_minerals_hold_exactly_its_elements() {
    // REACT v2: no mineral holds more of an element than the composition's own element book, and the minerals without a
    // formula (water and its solutes, the alloy, the air) are exactly the elements the formulas leave. (v3 as baked: seed
    // 22's sea-floor basalt mean was 2.6 % over, Mn, and its sandstone mean 1e-6 over, K: the realm's mean weighted each
    // bed's glass composition by the bed's mass, not its glass's.)
    let mut mks = vec![("hand-made", Makeup::new(strata())), ("hand-made wet", Makeup::of_bake(bake_wet()))];
    if let Some((b, _)) = v3_bake_of_22() {
        mks.push(("seed 22 v3", Makeup::of_bake(b)));
    }
    for (what, mk) in &mks {
        let mut worst = 0.0f64;
        for c in &mk.comps {
            let (placed, rest) = formula_elements(c);
            let over: f64 = (0..N_EL).map(|i| (placed[i] - c.el[i]).max(0.0)).sum();
            let bal = c.el.iter().sum::<f64>() - placed.iter().sum::<f64>() - rest;
            assert!(over < 1e-12, "{what}: {}: its minerals hold {over:.3e} of a kilogram's elements beyond its own", c.name);
            assert!(bal.abs() < 1e-12, "{what}: {}: water, alloy and air {rest:.6} against the elements the formulas leave ({bal:.3e} off)", c.name);
            worst = worst.max(over);
        }
        println!("{what}: {} compositions, minerals over elements at most {worst:.2e}", mk.comps.len());
    }
}

#[test]
fn the_globes_crust_takes_keys_and_made_ids_follow_it() {
    // GLOBE v2's `with_globe` (applied by REACT v2): its compositions are keyed (codec tag 11) and found again; a composition made
    // in play after it takes an id past them
    let mut mk = Makeup::new(strata());
    let n0 = mk.comps.len();
    let t = std::time::Instant::now();
    let gc = crate::world::globe::Chem::of_seed(22);
    mk.with_globe(&gc);
    let n1 = mk.comps.len();
    assert_eq!(n1 - n0, 2 * gc.morb.len().min(gc.arc.len()));
    let mut worst = 0.0f64;
    for id in n0..n1 {
        let k = mk.key(id as CompId);
        assert!(matches!(k, CompKey::Globe { .. }));
        let mut b = Vec::new();
        k.write(&mut b);
        assert_eq!(CompKey::read(&b), Some((k, b.len())));
        assert_eq!(mk.id_of(k), Some(id as CompId));
        let (placed, _) = formula_elements(mk.comp(id as CompId));
        let c = mk.comp(id as CompId);
        worst = worst.max((0..N_EL).map(|i| (placed[i] - c.el[i]).max(0.0)).sum::<f64>());
    }
    let made = mk.register_mix(&[(0, 1.0), (1, 1.0)], 256).expect("a mixture");
    assert_eq!(made as usize, n1, "made ids follow the globe's");
    let trace = (n0..n1).map(|id| mk.comp(id as CompId).mineral(Mineral::Trace)).fold(0.0f64, f64::max);
    println!("the globe's crust: {} compositions ({:.2} s for its chemistry); minerals over elements at most {worst:.2e}; the textbook's minerals leave at most {:.1} % of the melt as trace", n1 - n0, t.elapsed().as_secs_f64(), 100.0 * trace);
    assert!(worst < 1e-12, "the globe's minerals hold exactly its elements: {worst}");
}

/// WIRE: the exchange ledger of the ground water's book: what play draws from a column leaves its book exactly (and what it gives back returns), a save
/// of the ledger reads back, and a save of another bake's columns is refused.
#[test]
fn ground_water_drawn_by_play_leaves_the_columns_book() {
    let Some((b, _)) = v3_bake_of_22() else { return };
    let mk = Makeup::of_bake(b);
    let (ci, book) = (0..mk.cols.len() as u32).find_map(|c| mk.column_water_kg(c).filter(|&k| k > 1.0e9).map(|k| (c, k))).expect("a column with ground water");
    assert_eq!(mk.column_water_now_kg(ci), Some(book));
    mk.draw_ground(ci, 1_234_567);
    mk.draw_ground(ci, -234_567);
    assert_eq!(mk.ground_drawn_g(ci), 1_000_000);
    assert_eq!(mk.column_water_now_kg(ci), Some(book - 1000.0));
    let saved = mk.ground_draw_bytes();
    let fresh = Makeup::of_bake(v3_bake_of_22().unwrap().0);
    assert_eq!(fresh.ground_drawn_g(ci), 0);
    fresh.load_ground_draw(&saved).expect("reads back");
    assert_eq!(fresh.ground_drawn_g(ci), 1_000_000);
    assert!(fresh.load_ground_draw(&saved[..saved.len() - 8]).is_err());
}

/// WIRE v2: the table under the voxels' own ground (`Makeup::table_sub`) carries the realm's solved head between the 1 km cells' middles, so it is
/// continuous across a cell's edge (`table_in` keeps the cell's depth under each voxel's ground: its head steps at the edge), and round WATER TABLE v2's
/// spring points it meets the ground on a line (wet over part of a box, dry over the rest), not over a whole cell.
#[test]
fn seed_22_the_table_meets_the_slope_on_a_line() {
    use crate::world::makeup::aquifer::MeanGround;
    let Some(b) = std::fs::read(crate::world::makeup::bake_path_wt2(22, 8)).ok().and_then(|x| Bake::from_bytes(&x)) else {
        println!("SKIPPED: no WATER TABLE v2 bake of seed 22");
        return;
    };
    let Ok(txt) = std::fs::read_to_string(crate::world::makeup::spring_points_path_wt2(22, 8)) else {
        println!("SKIPPED: no WATER TABLE v2 spring points of seed 22");
        return;
    };
    let mk = Makeup::of_bake(b);
    let v = Voxels::new(crate::world::settings::Settings::of(22), voxel::Spec::default());
    let mut pts: Vec<(f64, f64, f64)> = txt
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split_whitespace().collect();
            (f[0].parse().unwrap(), f[1].parse().unwrap(), f[3].parse().unwrap())
        })
        .collect();
    pts.sort_by(|a, b| b.2.total_cmp(&a.2));
    let (mut lines, mut sheets, mut dry, mut worst_sub, mut worst_in) = (0, 0, 0, 0.0f64, 0.0f64);
    for p in pts.iter().take(40) {
        let mut mg = MeanGround::default();
        mg.fill(&v, p.0 - 600.0, p.1 - 80.0, p.0 + 600.0, p.1 + 80.0);
        let Some(ci) = mk.column_of(p.0, p.1) else { continue };
        let (mut wet, mut all) = (0, 0);
        for bb in 0..16 {
            for a in 0..16 {
                let (x, y) = (p.0 - 64.0 + (a as f64 + 0.5) * 8.0, p.1 - 64.0 + (bb as f64 + 0.5) * 8.0);
                let g = v.ground_m(x, y);
                if g <= 0.0 {
                    continue;
                }
                all += 1;
                if mk.table_sub(&v, &mg, ci, x, y, g).is_some_and(|t| t.depth_m <= 0.0) {
                    wet += 1;
                }
            }
        }
        if all < 256 {
            continue;
        }
        match wet {
            0 => dry += 1,
            256 => sheets += 1,
            _ => lines += 1,
        }
        // across the nearest 1 km cell edge east or west of the point, 2 m apart: the head's step at the edge
        let edge = (p.0 / 1000.0).round() * 1000.0;
        let head = |x: f64, sub: bool| -> Option<f64> {
            let g = v.ground_m(x, p.1);
            let ci = mk.column_of(x, p.1)?;
            let t = if sub { mk.table_sub(&v, &mg, ci, x, p.1, g)? } else { mk.table_in(ci, x, p.1, Some(g))? };
            Some(g - t.depth_m)
        };
        let ground_step = (v.ground_m(edge + 1.0, p.1) - v.ground_m(edge - 1.0, p.1)).abs();
        if let (Some(a), Some(b), Some(c), Some(d)) = (head(edge - 1.0, true), head(edge + 1.0, true), head(edge - 1.0, false), head(edge + 1.0, false)) {
            worst_sub = worst_sub.max((b - a).abs() - ground_step);
            worst_in = worst_in.max((d - c).abs() - ground_step);
        }
    }
    eprintln!("round the 40 largest spring points (a 128 m box): the table meets the ground on a line in {lines}, stands over it all in {sheets}, under it all in {dry}; the head's step at a 1 km cell edge over the ground's own: table_sub {worst_sub:.2} m, table_in {worst_in:.2} m");
    assert!(lines >= 5, "the table meets the slope on a line round the springs: {lines}");
    assert!(worst_sub < 0.5, "the sub-cell head is continuous at the cells' edges: {worst_sub}");
}

/// WIRE v3: with the world's voxels attached (`Makeup::attach_voxels`), a composition asked for without the voxels (`comp_at`, `comp_in`: the caves',
/// the grains', the erosion's callers) reads the same sub-cell table (`table_sub`) as `at_voxel`, the chunk fill and the region's seed (`water_at`).
/// Without it, `comp_at` reads v1's `table_in` (the 1 km depth under each voxel's ground), which disagrees with the voxels round a spring.
#[test]
fn seed_22_the_compositions_read_the_sub_cell_table_the_seed_reads() {
    let Some(b) = std::fs::read(crate::world::makeup::bake_path_wt2(22, 8)).ok().and_then(|x| Bake::from_bytes(&x)) else {
        println!("SKIPPED: no WATER TABLE v2 bake of seed 22");
        return;
    };
    let Ok(txt) = std::fs::read_to_string(crate::world::makeup::spring_points_path_wt2(22, 8)) else {
        println!("SKIPPED: no WATER TABLE v2 spring points of seed 22");
        return;
    };
    let mk = Makeup::of_bake(b);
    let v = std::sync::Arc::new(Voxels::new(crate::world::settings::Settings::of(22), voxel::Spec::default()));
    let mut pts: Vec<(f64, f64, f64)> = txt
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split_whitespace().collect();
            (f[0].parse().unwrap(), f[1].parse().unwrap(), f[3].parse().unwrap())
        })
        .collect();
    pts.sort_by(|a, b| b.2.total_cmp(&a.2));
    // the boxes round the springs whose table meets the ground on a line (#0 and #2 of the 40 largest)
    let mut probes = Vec::new();
    for p in [pts[0], pts[2]] {
        for b in 0..12 {
            for a in 0..12 {
                let (x, y) = (p.0 - 96.0 + (a as f64 + 0.5) * 16.0, p.1 - 96.0 + (b as f64 + 0.5) * 16.0);
                let col = v.column(x, y, true);
                if col.ground <= 0.0 || !matches!(wet_of_column(&col), Wet::Table) {
                    continue;
                }
                for d in [0.5, 1.5, 3.0, 6.0] {
                    probes.push((x, y, col.ground - d));
                }
            }
        }
    }
    let before = probes.iter().filter(|&&(x, y, z)| {
        let col = v.column(x, y, true);
        mk.comp_at(v.mat_in(&col, z), x, y, z, col.ground - z) != mk.at_voxel(&v, x, y, z)
    });
    let before = before.count();
    assert!(mk.attach_voxels(v.clone()));
    let mut differ = 0;
    for &(x, y, z) in &probes {
        let col = v.column(x, y, true);
        let a = mk.comp_at(v.mat_in(&col, z), x, y, z, col.ground - z);
        let b = mk.at_voxel(&v, x, y, z);
        let c = mk.water_at(&v, x, y, z).comp;
        if a != b || b != c {
            differ += 1;
        }
    }
    eprintln!("{} voxels round springs #0 and #2: `comp_at` by the 1 km table against `at_voxel` by the sub-cell one differ at {before}; with the voxels attached at {differ}", probes.len());
    assert!(before > 0, "the 1 km table and the sub-cell one disagree somewhere round a spring");
    assert_eq!(differ, 0, "the compositions, the voxels and the seed read one table");
}

// ───────────────────────── GROUND AGREEMENT: the present's table on the voxels' ground ─────────────────────────

/// The WATER TABLE v2 bake of seed 22 and its pass on the voxels' ground (`Bake::on_voxel_ground`), made once.
fn ga_of_22() -> Option<&'static (Bake, Bake, crate::world::makeup::OnGround)> {
    static B: std::sync::OnceLock<Option<(Bake, Bake, crate::world::makeup::OnGround)>> = std::sync::OnceLock::new();
    B.get_or_init(|| {
        let Some(b) = std::fs::read(crate::world::makeup::bake_path_wt2(22, 8)).ok().and_then(|x| Bake::from_bytes(&x)) else {
            println!("SKIPPED: no WATER TABLE v2 bake of seed 22");
            return None;
        };
        let (one, on) = b.on_voxel_ground(&crate::world::settings::Settings::of(22)).expect("the pass rebuilds from the bake");
        Some((b, one, on))
    })
    .as_ref()
}

/// THE PASS REBUILT FROM THE BAKE: the realm's recharge map is one net water times (1 - each column's shed) under one sky, to the f32 the map keeps; the pass on
/// the voxels' ground converges and balances; it stands on the voxels' 1 km ground cell for cell; the table never stands over its ground; the book of every
/// column is the bake's; and the same bake gives the same bytes twice.
#[test]
fn seed_22_the_table_is_solved_on_the_voxels_ground() {
    use crate::world::makeup::{pass_in, voxel_ground};
    let Some((b, one, on)) = ga_of_22() else { return };
    let p = pass_in(b).unwrap();
    println!("rebuilt: sky {}, net water {:.5} m/yr, the realm's recharge map within {:.2e} of net (1 - shed)", p.sky, p.net_m_yr, p.rech_miss);
    assert!(p.rech_miss < 1.0e-6, "the recharge is the realm's: {}", p.rech_miss);
    let m = &on.maps;
    println!("the pass on the voxels' ground: converged {}, residual {:.2e} m, imbalance {:.2e}, {:.2} s; {} land cells, {} at the ground, {} spring points", m.converged, m.resid_m, m.imbalance, m.secs, m.z_m.iter().filter(|&&z| z > 0).count(), m.spring.iter().zip(&m.z_m).filter(|(s, z)| **s && **z > 0).count(), on.springs.len());
    assert!(m.converged && m.imbalance.abs() < 1.0e-6);
    let s = crate::world::settings::Settings::of(22);
    let vg = voxel_ground(&s);
    let (mut over, mut off) = (0usize, 0usize);
    for i in 0..m.z_m.len() {
        off += usize::from(f64::from(m.z_m[i]) != vg.z_m[i].round());
        if m.z_m[i] > 0 {
            over += usize::from(f64::from(m.head_m[i]) > f64::from(m.z_m[i]) + 1.0e-3);
        }
    }
    assert_eq!(off, 0, "the maps stand on the voxels' 1 km ground");
    assert_eq!(over, 0, "the table stands over its ground in {over} cells");
    assert!(one.chem.cols.iter().zip(&b.chem.cols).all(|(a, c)| a.ground_mol == c.ground_mol && a.rocks == c.rocks && a.submerged == c.submerged), "the history's records are the bake's");
    // (the pass's own seconds, `GroundMaps::secs`, are a clock reading: set equal before the bytes are compared)
    let mut again = b.on_voxel_ground(&s).unwrap().0;
    let mut first = one.clone();
    again.chem.maps.as_mut().unwrap().secs = 0.0;
    first.chem.maps.as_mut().unwrap().secs = 0.0;
    assert!(again.to_bytes() == first.to_bytes(), "the same bake gives the same bytes");
}

/// THE ONE GROUND'S TABLE IS A SUBDUED REPLICA OF THE VOXELS' GROUND (Haitjema & Mitchell-Bruker 2005's topography-controlled table, which the realm's
/// 26-27 m table on its own ground is): over the cells that are land, the depth to the table follows the voxels' relief (deeper under their ridges: correlated
/// with the cell's height over its eight neighbours) where the realm's carried depth did not, and the table reaches the ground in the voxels' hollows, not on
/// their ridges.
#[test]
fn seed_22_the_one_grounds_table_follows_the_voxels_relief() {
    let Some((b, one, _)) = ga_of_22() else { return };
    let (w, h) = (crate::world::geology::W, crate::world::geology::H);
    let s = crate::world::settings::Settings::of(22);
    let z = |x: i32, y: i32| f64::from(s.cell(x.clamp(0, w - 1), y.clamp(0, h - 1)).height);
    let tpi = |x: i32, y: i32| z(x, y) - [(-1, -1), (0, -1), (1, -1), (-1, 0), (1, 0), (-1, 1), (0, 1), (1, 1)].iter().map(|&(dx, dy)| z(x + dx, y + dy)).sum::<f64>() / 8.0;
    let (rm, om) = (b.chem.maps.as_ref().unwrap(), one.chem.maps.as_ref().unwrap());
    let corr = |a: &[f64], c: &[f64]| -> f64 {
        let n = a.len() as f64;
        let (ma, mc) = (a.iter().sum::<f64>() / n, c.iter().sum::<f64>() / n);
        let cov: f64 = a.iter().zip(c).map(|(x, y)| (x - ma) * (y - mc)).sum();
        cov / (a.iter().map(|x| (x - ma).powi(2)).sum::<f64>() * c.iter().map(|y| (y - mc).powi(2)).sum::<f64>()).sqrt()
    };
    let (mut t, mut d_realm, mut d_one) = (vec![], vec![], vec![]);
    let (mut sp, mut sp_ridge, mut sp_realm, mut sp_realm_ridge) = (0usize, 0usize, 0usize, 0usize);
    for y in 0..h {
        for x in 0..w {
            let i = (y * w + x) as usize;
            let tp = tpi(x, y);
            if om.z_m[i] > 0 {
                sp += usize::from(om.spring[i]);
                sp_ridge += usize::from(om.spring[i] && tp > 50.0);
                if rm.z_m[i] > 0 {
                    t.push(tp);
                    d_realm.push(f64::from(rm.z_m[i]) - f64::from(rm.head_m[i]));
                    d_one.push(f64::from(om.z_m[i]) - f64::from(om.head_m[i]));
                    sp_realm += usize::from(rm.spring[i]);
                    sp_realm_ridge += usize::from(rm.spring[i] && tp > 50.0);
                }
            }
        }
    }
    let (cr, co) = (corr(&d_realm, &t), corr(&d_one, &t));
    println!("depth to the table against the voxels' relief (cell over its 8 neighbours), {} cells land in both: the realm's carried depth {cr:.3}, the one ground's {co:.3}", t.len());
    println!("cells at the ground on a voxel ridge (relief > 50 m): the one ground {sp_ridge} of {sp}; the realm's map {sp_realm_ridge} of {sp_realm}");
    // measured 0.596 and 0.016 (the settings' 1 km relief; 6 of 5,095 cells and 73 of 3,747 on ridges): judgment, the bounds about halfway
    assert!(co > 0.3 && cr.abs() < 0.1, "the one ground's depth follows the voxels' relief: {co} (the realm's {cr})");
    assert!((sp_ridge as f64) < 0.002 * sp as f64, "{sp_ridge} of {sp} cells at the ground on a ridge");
}

/// THE BOOK ON THE ONE GROUND: the makeup of the one-ground bake closes every land column's book (the bake's `ground_mol`, unchanged) in its compositions to
/// the kilogram, as `seed_22_ground_water_closes_in_every_column` asks of the realm's; and the springs are the new map's, at its ground.
#[test]
fn seed_22_the_one_grounds_book_closes_in_every_column() {
    let Some((_, one, _)) = ga_of_22() else { return };
    let mk = Makeup::of_bake(one.clone());
    assert_eq!(mk.band_skipped, 0);
    let (mut worst, mut worst_rel, mut closed, mut land) = (0.0f64, 0.0f64, 0usize, 0usize);
    let mut scales = vec![];
    for (ci, c) in one.chem.cols.iter().enumerate() {
        let Some(aq) = mk.aquifer(ci as u32) else { continue };
        if c.submerged || c.ground_mol <= 0.0 {
            continue;
        }
        land += 1;
        let want = c.ground_mol * 18.015 / 1000.0;
        let got = mk.column_water_kg(ci as u32).unwrap();
        worst = worst.max((got - want).abs());
        worst_rel = worst_rel.max(((got - want) / want).abs());
        closed += usize::from(aq.closed);
        scales.push(aq.scale);
    }
    println!("{land} land columns on the one ground: {closed} closed, the largest error {worst:.3e} kg ({worst_rel:.2e}); crystalline porosity scale s_c p10 {:.2} p50 {:.2} p90 {:.2}", pct(&mut scales.clone(), 0.1), pct(&mut scales.clone(), 0.5), pct(&mut scales, 0.9));
    assert!(closed == land, "every land column closes ({closed} of {land})");
    assert!(worst <= 1.0 || worst_rel <= 1.0e-12, "the compositions hold the book: worst {worst} kg");
    let m = one.chem.maps.as_ref().unwrap();
    let sp = mk.springs();
    assert!(!sp.is_empty());
    for s in &sp {
        let i = (s.cell.1 * crate::world::geology::W + s.cell.0) as usize;
        assert!(m.spring[i] && m.z_m[i] > 0 && (s.head_m - s.ground_m).abs() < 1.0e-3 + 0.5 * s.ground_m.abs().max(1.0), "{s:?}");
    }
    println!("{} springs on the one ground; the biggest {:?}", sp.len(), sp.first());
}

// ───────────────────────── ONE GROUND: the realm steered to end on the settings' ground ─────────────────────────

/// ONE GROUND's bake: seed 22's realm at N = 8 (`MAKEUP_SEED`, `MAKEUP_N`) played with `realm::Settings::one_ground` on, baked to `bake_path_og`, read back
/// and compared; beside it in `target/planet-cache/oneground/` what the lane's pictures read: the realm's JSON and surface map, the end ground (x y height, the realm's
/// map) and the steering field (per column: x y crust steer_m target elev). ~1,500-2,500 s wall.
#[test]
#[ignore]
fn bake_a_one_ground_realm() {
    use crate::world::chem::realm::{self, Settings as RSet, World};
    use crate::world::geology::EPOCHS;
    let seed: u32 = std::env::var("MAKEUP_SEED").ok().and_then(|v| v.parse().ok()).unwrap_or(22);
    let n: i32 = std::env::var("MAKEUP_N").ok().and_then(|v| v.parse().ok()).unwrap_or(8);
    let t = std::time::Instant::now();
    let set = RSet { grid_n: n, one_ground: true, ..RSet::default() };
    let world = std::sync::Arc::new(World::of_seed(seed, &set));
    let mut r = Realm::new(world, &set).expect("the realm");
    r.run().expect("the epochs");
    println!("realm played in {:.0} s", t.elapsed().as_secs_f64());
    for row in &r.rows {
        assert!(row.book_ok, "the book broke at epoch {}", row.t);
    }
    for s in &r.steer_rows {
        println!("[one ground] {s:?}");
    }
    let (agree, cells, rms, rms_land, worst) = r.one_ground_fit().expect("a target");
    println!("[one ground] end ground against the settings': land/sea agree {agree} of {cells} ({:.3} %), height rms {rms:.2} m, land in both {rms_land:.2} m, worst {worst:.0} m", 100.0 * agree as f64 / cells as f64);
    let dir = std::path::Path::new("target/planet-cache/oneground");
    std::fs::create_dir_all(dir).unwrap();
    std::fs::write(dir.join(format!("og-realm-{seed}-n{n}.json")), realm::to_json(&r)).unwrap();
    std::fs::write(dir.join(format!("og-realm-{seed}-n{n}-surface.png")), realm::surface_png(&r)).unwrap();
    let h = &r.height[EPOCHS];
    let mut s = String::from("x\ty\theight\n");
    for (i, v) in h.iter().enumerate() {
        s += &format!("{}\t{}\t{v}\n", i as i32 % crate::world::geology::W, i as i32 / crate::world::geology::W);
    }
    std::fs::write(dir.join(format!("og-end-ground-{seed}-n{n}.tsv")), s).unwrap();
    let tg = r.steer_target();
    let mut s = String::from("c\tx\ty\tcrust\tsteer_m\ttarget_m\telev_m\n");
    for (c, col) in r.cols.iter().enumerate() {
        s += &format!("{c}\t{}\t{}\t{:?}\t{:.3}\t{:.1}\t{:.3}\n", col.at.0, col.at.1, col.crust, r.steer_m[c], tg[c], r.elev[EPOCHS][c]);
    }
    std::fs::write(dir.join(format!("og-steer-{seed}-n{n}.tsv")), s).unwrap();
    let b = Bake::of_realm(&r, seed);
    if let Some(m) = b.chem.maps.as_ref() {
        let mut s = String::from("x\ty\tz_m\thead_m\tspring\n");
        for i in 0..m.z_m.len() {
            s += &format!("{}\t{}\t{}\t{:.3}\t{}\n", i as i32 % MAP_W, i as i32 / MAP_W, m.z_m[i], m.head_m[i], u8::from(m.spring[i]));
        }
        std::fs::write(dir.join(format!("og-maps-{seed}-n{n}.tsv")), s).unwrap();
    }
    let path = crate::world::makeup::bake_path_og(seed, n);
    std::fs::create_dir_all(path.parent().unwrap()).unwrap();
    assert!(!path.exists() || std::env::var("OG_OVERWRITE").is_ok_and(|v| v == "1"), "{} exists: no bake is overwritten", path.display());
    std::fs::write(&path, b.to_bytes()).unwrap();
    let back = Bake::from_bytes(&std::fs::read(&path).unwrap()).expect("read back");
    assert!(back == b, "the bake reads back as written");
    println!("baked seed {seed} at N = {n} with ONE GROUND in {:.0} s into {}", t.elapsed().as_secs_f64(), path.display());
    println!("{}", b.summary());
}

/// ONE GROUND's bake (`bake_path_og`), if made.
fn og_of_22() -> Option<&'static Bake> {
    static B: std::sync::OnceLock<Option<Bake>> = std::sync::OnceLock::new();
    B.get_or_init(|| {
        let b = std::fs::read(crate::world::makeup::bake_path_og(22, 8)).ok().and_then(|x| Bake::from_bytes(&x));
        if b.is_none() {
            println!("SKIPPED: no ONE GROUND bake of seed 22");
        }
        b
    })
    .as_ref()
}

/// THE ONE GROUND BAKE STANDS ON THE SETTINGS' GROUND: the realm's own last pass (its 1 km map, `Chem::maps`) is the sealed settings' map: land and sea agree
/// on 99 % of the cells or more and the height's rms is under 30 m (fine v7's own cell means are 30.5 m off the settings); its table never stands over its
/// ground; and the voxels' land over a realm sea-floor column (10,455 cells on the realm's own ground) is printed.
#[test]
fn seed_22_the_one_ground_bake_stands_on_the_settings_ground() {
    let Some(b) = og_of_22() else { return };
    let s = crate::world::settings::Settings::of(22);
    let m = b.chem.maps.as_ref().expect("the 1 km maps");
    let n = m.z_m.len();
    let (mut agree, mut ss, mut over) = (0usize, 0.0f64, 0usize);
    for i in 0..n {
        let c = &s.cells[i];
        let sea = c.water == crate::world::geology::Water::Sea;
        agree += usize::from((m.z_m[i] > 0) == !sea);
        let want = if sea { c.height.min(0) } else { c.height };
        ss += (f64::from(m.z_m[i]) - f64::from(want)).powi(2);
        if m.z_m[i] > 0 {
            over += usize::from(f64::from(m.head_m[i]) > f64::from(m.z_m[i]) + 1.0e-3);
        }
    }
    let rms = (ss / n as f64).sqrt();
    let g_n = b.strata.grid_n.max(1);
    let nx = MAP_W / g_n;
    let (mut vland, mut on_sea_col) = (0usize, 0usize);
    for y in 0..MAP_H {
        for x in 0..MAP_W {
            let i = (y * MAP_W + x) as usize;
            if s.cells[i].water != crate::world::geology::Water::Sea {
                vland += 1;
                let ci = ((y / g_n).min(MAP_H / g_n - 1) * nx + (x / g_n).min(nx - 1)) as usize;
                on_sea_col += usize::from(b.chem.cols[ci].submerged);
            }
        }
    }
    println!("the one ground's map against the settings': land/sea agree {agree} of {n} ({:.3} %), height rms {rms:.2} m; table over its ground {over}; voxel land cells over a realm sea column {on_sea_col} of {vland} (the realm's own ground: 10,455 of 30,861)", 100.0 * agree as f64 / n as f64);
    assert!(agree as f64 >= 0.99 * n as f64, "land/sea agree on {agree} of {n}");
    assert!(rms <= 30.0, "height rms {rms}");
    assert_eq!(over, 0);
    // judgment: half the realm's own ground's count is the bar (the coast's blocks keep a sea column under some voxel land)
    assert!(on_sea_col < 10_455 / 2, "{on_sea_col} voxel land cells over a realm sea column");
}

/// THE BOOK ON THE ONE GROUND BAKE: every land column's ground-water book closes in its compositions (as `seed_22_ground_water_closes_in_every_column` asks of
/// the realm's own bake), and the carbonate the history laid is still there (the karst's host): columns with a carbonate bed, and with one at the top.
#[test]
fn seed_22_the_one_ground_bakes_book_closes_and_its_carbonate_stands() {
    let Some(b) = og_of_22() else { return };
    let mk = Makeup::of_bake(b.clone());
    let (mut worst, mut closed, mut land) = (0.0f64, 0usize, 0usize);
    for (ci, c) in b.chem.cols.iter().enumerate() {
        let Some(aq) = mk.aquifer(ci as u32) else { continue };
        if c.submerged || c.ground_mol <= 0.0 {
            continue;
        }
        land += 1;
        let want = c.ground_mol * 18.015 / 1000.0;
        worst = worst.max((mk.column_water_kg(ci as u32).unwrap() - want).abs());
        closed += usize::from(aq.closed);
    }
    let carb = |bk: &Bake| -> (usize, usize, f64) {
        let (mut any, mut top, mut m) = (0usize, 0usize, 0.0f64);
        for c in &bk.strata.cols {
            let th: f64 = c.beds.iter().filter(|x| x.kind == crate::world::chem::realm::Kind::Carbonate).map(|x| x.thick_m).sum();
            any += usize::from(th > 0.0);
            top += usize::from(c.beds.last().is_some_and(|x| x.kind == crate::world::chem::realm::Kind::Carbonate));
            m += th;
        }
        (any, top, m)
    };
    let (a1, t1, m1) = carb(b);
    print!("{land} land columns on the one ground bake: {closed} closed, the largest error {worst:.3e} kg; carbonate: {a1} columns hold a bed ({m1:.0} m in all), {t1} at the top");
    if let Some(w) = std::fs::read(crate::world::makeup::bake_path_wt2(22, 8)).ok().and_then(|x| Bake::from_bytes(&x)) {
        let (a0, t0, m0) = carb(&w);
        print!(" (the realm's own ground, the wt2 bake: {a0} columns, {m0:.0} m, {t0} at the top)");
    }
    println!();
    assert_eq!(closed, land, "every land column closes");
    assert!(worst <= 1.0, "the compositions hold the book: worst {worst} kg");
    assert!(a1 > 0, "carbonate stands somewhere");
}

/// GROUND AGREEMENT's solve on the one ground bake (`Bake::on_voxel_ground`): the realm's own last pass already stands on the settings' ground, so the
/// re-solve on the voxels' ground moves the table little; printed against the realm's own pass, cell by cell.
#[test]
fn seed_22_the_one_ground_bake_on_the_voxels_ground() {
    let Some(b) = og_of_22() else { return };
    let s = crate::world::settings::Settings::of(22);
    let (one, on) = b.on_voxel_ground(&s).expect("the pass rebuilds from the bake");
    let (rm, om) = (b.chem.maps.as_ref().unwrap(), one.chem.maps.as_ref().unwrap());
    let mut d = Vec::new();
    let (mut land, mut sp_r, mut sp_o) = (0usize, 0usize, 0usize);
    for i in 0..rm.z_m.len() {
        if rm.z_m[i] > 0 && om.z_m[i] > 0 {
            land += 1;
            d.push(f64::from(om.head_m[i]) - f64::from(rm.head_m[i]));
            sp_r += usize::from(rm.spring[i]);
            sp_o += usize::from(om.spring[i]);
        }
    }
    let rms = (d.iter().map(|x| x * x).sum::<f64>() / d.len().max(1) as f64).sqrt();
    println!("on the voxels' ground: converged {}, imbalance {:.2e}; {land} cells land in both; head re-solved less the realm's own: rms {rms:.2} m, p5 {:.2} p50 {:.2} p95 {:.2} m; cells at the ground: realm {sp_r}, re-solved {sp_o}; {} spring points", om.converged, om.imbalance, pct(&mut d.clone(), 0.05), pct(&mut d.clone(), 0.5), pct(&mut d, 0.95), on.springs.len());
    assert!(om.converged && om.imbalance.abs() < 1.0e-6);
}
