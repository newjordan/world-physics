//! The books: a rock voxel's whole moles and a water body's, read from and written to the makeup's compositions.

use crate::world::chem::layer::{Glass, Layer, Origin};
use crate::world::chem::phase::{atomic_weight, formula, molar_mass};
use crate::world::makeup::{Comp, Fluid, Mineral, Source};
use crate::world::matter::{El, ELS, N_EL};
use crate::world::voxel::Mat;

/// Grams per mole of water (the H and O of `phase::atomic_weight`).
pub fn m_h2o() -> f64 {
    2.0 * aw(El::H) + aw(El::O)
}

/// An element's atomic weight, g/mol (0 for the two the sources give none: He, Ne).
pub fn aw(e: El) -> f64 {
    atomic_weight(e).unwrap_or(0.0)
}

/// Grams of an element vector of moles.
pub fn grams(el: &[i64; N_EL]) -> f64 {
    el.iter().enumerate().map(|(i, &n)| n as f64 * aw(ELS[i])).sum()
}

/// A rock voxel's chemistry in whole moles: the `Layer` the reactions move (phases, glass, pore water and its solutes),
/// and `inert`, the element moles of what no reaction here touches (ore metals in veins, gems, the deep's minerals, salts
/// the phase table has no entry for).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RockBook {
    pub layer: Layer,
    pub inert: [i64; N_EL],
}

impl Default for RockBook {
    fn default() -> RockBook {
        RockBook { layer: Layer::new(Origin::Altered, 0), inert: [0; N_EL] }
    }
}

fn round_mol(g: f64, w: f64) -> i64 {
    if w > 0.0 { (g / w).round().max(0.0) as i64 } else { 0 }
}

impl RockBook {
    /// The book of `kg` of a composition, its elements EXACTLY the composition's element book in whole moles (each element's
    /// mass rounded once to the mole: `of_comp(c, kg).elements()[e] == round(c.el[e] kg / aw(e))`). Each phase (and each salt
    /// the table holds) is put in whole moles, the glass and the traces in whole moles of each of their elements (judgment: the
    /// glass's iron ferrous: a `Comp` keeps no valence), gems and salts with no phase entry to `inert` by their elements; what the
    /// element book holds beyond them is the pore water (its H2O) and its solutes where the composition has water, else `inert`
    /// (the deep's minerals and the air are read this way).
    ///
    /// The rounding never takes more of an element than the book holds: every mineral is first put at the floor of its moles,
    /// then the ones whose remainder is half a mole or more are rounded up, largest remainder first, each only where the
    /// elements it needs are still in the book. Rounding each mineral alone to the nearest mole (REACT v1) read a quarter
    /// tonne of a weathered top 3 % heavier than it is: the table's smectite formula unit is 75.6 kg (LLNL's Montmor-Ca x 200,
    /// `phase::formula`), so 38 kg of it read as one mole, 75.6 kg.
    pub fn of_comp(c: &Comp, kg: f64) -> RockBook {
        let g = kg * 1000.0;
        let mut b = RockBook { layer: Layer::new(origin_of(c), 0), inert: [0; N_EL] };
        // the element book in whole moles: what the reading must hold exactly
        let mut want = [0i64; N_EL];
        for i in 0..N_EL {
            want[i] = round_mol(c.el[i] * g, aw(ELS[i]));
        }
        // the units the minerals are put in: a formula unit of a phase, salt or gem, or a mole of one element of the glass
        // (traces); each with its exact moles
        enum Into {
            Phase(crate::world::chem::phase::Phase),
            Inert,
            Glass,
        }
        let mut units: Vec<(Into, Vec<(El, i64)>, f64)> = Vec::new();
        let mut water_g = 0.0;
        for &(m, f) in &c.minerals {
            let mg = f * g;
            match m {
                Mineral::Phase(p) => {
                    let fm: Vec<(El, i64)> = formula(p).iter().map(|&(e, n)| (e, i64::from(n))).collect();
                    units.push((Into::Phase(p), fm, mg / molar_mass(p)));
                }
                Mineral::Salt(s) => match s.phase() {
                    // a salt the table holds is put as its phase, so its elements are the phase's formula's
                    Some(p) => {
                        let fm: Vec<(El, i64)> = formula(p).iter().map(|&(e, n)| (e, i64::from(n))).collect();
                        units.push((Into::Phase(p), fm, mg / molar_mass(p)));
                    }
                    None => {
                        let fm = s.elements();
                        let w: f64 = fm.iter().map(|&(e, n)| aw(e) * n as f64).sum();
                        units.push((Into::Inert, fm, if w > 0.0 { mg / w } else { 0.0 }));
                    }
                },
                Mineral::Glass => {
                    for i in 0..N_EL {
                        if aw(ELS[i]) > 0.0 && c.glass_el[i] > 0.0 {
                            units.push((Into::Glass, vec![(ELS[i], 1)], c.glass_el[i] * mg / aw(ELS[i])));
                        }
                    }
                }
                Mineral::Trace => {
                    for i in 0..N_EL {
                        if aw(ELS[i]) > 0.0 && c.trace_el[i] > 0.0 {
                            units.push((Into::Inert, vec![(ELS[i], 1)], c.trace_el[i] * mg / aw(ELS[i])));
                        }
                    }
                }
                Mineral::Gem(gm) => {
                    let fm = gm.formula().to_vec();
                    let w: f64 = fm.iter().map(|&(e, n)| aw(e) * n as f64).sum();
                    units.push((Into::Inert, fm, if w > 0.0 { mg / w } else { 0.0 }));
                }
                Mineral::Water => water_g += mg,
                // the deep's minerals and the air: their elements are in the residual (no reaction here takes them)
                Mineral::Deep(_) | Mineral::Gas => {}
            }
        }
        let mut left = want;
        let fits = |left: &[i64; N_EL], fm: &[(El, i64)], mol: i64| fm.iter().all(|&(e, n)| n * mol <= left[e as usize]);
        let most = |left: &[i64; N_EL], fm: &[(El, i64)]| fm.iter().filter(|x| x.1 > 0).map(|&(e, n)| left[e as usize].max(0) / n).min().unwrap_or(0);
        let mut mol: Vec<i64> = vec![0; units.len()];
        // the floors (each bounded by the book: a composition whose minerals agree with its elements is never bounded here)
        for (k, (_, fm, x)) in units.iter().enumerate() {
            let n = (x.max(0.0).floor() as i64).min(most(&left, fm));
            for &(e, a) in fm {
                left[e as usize] -= a * n;
            }
            mol[k] = n;
        }
        // the round-ups, largest remainder first, where the book still holds them
        let mut up: Vec<(usize, f64)> = units.iter().enumerate().map(|(k, u)| (k, u.2.max(0.0) - mol[k] as f64)).filter(|&(_, r)| r >= 0.5).collect();
        up.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
        for (k, _) in up {
            if fits(&left, &units[k].1, 1) {
                for &(e, a) in &units[k].1 {
                    left[e as usize] -= a;
                }
                mol[k] += 1;
            }
        }
        let mut gl = Glass::default();
        for (k, (into, fm, _)) in units.iter().enumerate() {
            let n = mol[k];
            if n == 0 {
                continue;
            }
            match into {
                Into::Phase(p) => b.layer.add(*p, n).expect("phase moles fit"),
                Into::Glass => gl.el[fm[0].0 as usize] += n,
                Into::Inert => {
                    for &(e, a) in fm {
                        b.inert[e as usize] += a * n;
                    }
                }
            }
        }
        b.layer.add_glass(&gl).expect("glass moles fit");
        // what the element book holds beyond the minerals placed: the pore water and its solutes, or inert
        let mut res = left;
        if water_g > 0.0 {
            let w = round_mol(water_g, m_h2o()).min(res[El::H as usize] / 2).min(res[El::O as usize]).max(0);
            b.layer.pore_water = w;
            res[El::H as usize] -= 2 * w;
            res[El::O as usize] -= w;
            b.layer.solutes = res;
        } else {
            for i in 0..N_EL {
                b.inert[i] += res[i];
            }
        }
        b.layer.porosity_pm = (c.porosity.clamp(0.0, 1.0) * 1000.0).round() as u16;
        b
    }

    /// Every element of the book, moles (the layer's, exactly, plus `inert`).
    pub fn elements(&self) -> [i128; N_EL] {
        let mut e = self.layer.elements_wide().expect("a valid layer");
        for i in 0..N_EL {
            e[i] += i128::from(self.inert[i]);
        }
        e
    }

    pub fn mass_kg(&self) -> f64 {
        (self.layer.mass_g() + grams(&self.inert)) / 1000.0
    }

    /// The book as a composition of `volume_m3`: minerals by mass (each phase, the glass, the pore water with its solutes,
    /// the inert elements as `Trace`), elements by mass, its density its mass over the volume.
    pub fn to_comp(&self, name: &str, mat: Mat, volume_m3: f64, porosity: f64) -> Comp {
        let mut minerals: Vec<(Mineral, f64)> = Vec::new();
        for &(p, mol) in &self.layer.phases {
            minerals.push((Mineral::Phase(p), mol as f64 * molar_mass(p)));
        }
        let mut glass_el = [0.0; N_EL];
        if let Some(gl) = &self.layer.glass {
            let gg = grams(&gl.el);
            if gg > 0.0 {
                minerals.push((Mineral::Glass, gg));
                for i in 0..N_EL {
                    glass_el[i] = gl.el[i] as f64 * aw(ELS[i]) / gg;
                }
            }
        }
        let wg = self.layer.pore_water as f64 * m_h2o() + grams(&self.layer.solutes);
        if wg > 0.0 {
            minerals.push((Mineral::Water, wg));
        }
        let ig = grams(&self.inert);
        let mut trace_el = [0.0; N_EL];
        if ig > 0.0 {
            minerals.push((Mineral::Trace, ig));
            for i in 0..N_EL {
                trace_el[i] = self.inert[i] as f64 * aw(ELS[i]) / ig;
            }
        }
        let total: f64 = minerals.iter().map(|m| m.1).sum();
        let tot = total.max(1e-300);
        for m in minerals.iter_mut() {
            m.1 /= tot;
        }
        minerals.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));
        let e = self.elements();
        let mut el = [0.0; N_EL];
        for i in 0..N_EL {
            el[i] = e[i] as f64 * aw(ELS[i]) / tot;
        }
        Comp {
            name: name.to_string(),
            mat,
            source: Source::Judgment,
            minerals,
            el,
            glass_el,
            trace_el,
            density: total / 1000.0 / volume_m3.max(1e-300),
            porosity,
        }
    }
}

fn origin_of(c: &Comp) -> Origin {
    if c.minerals.iter().any(|m| matches!(m.0, Mineral::Glass) && m.1 > 0.5) { Origin::Quenched } else { Origin::Altered }
}

/// A water body's chemistry: whole moles of every element in it, its water's H and O included (the convention of
/// `chem::realm::Realm::sea` and of `chem::quench`'s sea vector).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct WaterBook {
    pub el: [i64; N_EL],
}

impl WaterBook {
    /// `kg` of a water of the makeup (`Fluid`: mass fractions of the solution's elements).
    pub fn of_fluid(f: &Fluid, kg: f64) -> WaterBook {
        let g = kg * 1000.0;
        let mut el = [0i64; N_EL];
        for i in 0..N_EL {
            el[i] = round_mol(f.el[i] * g, aw(ELS[i]));
        }
        WaterBook { el }
    }

    /// `kg` of a composition that is a water (the makeup's sea or fresh water: its `el`).
    pub fn of_comp(c: &Comp, kg: f64) -> WaterBook {
        let g = kg * 1000.0;
        let mut el = [0i64; N_EL];
        for i in 0..N_EL {
            el[i] = round_mol(c.el[i] * g, aw(ELS[i]));
        }
        WaterBook { el }
    }

    /// The realm's own sea (`makeup::SeaRec::el`, the sea box's moles) scaled to `kg` of it.
    pub fn of_sea_moles(sea_el: &[i64; N_EL], sea_kg: f64, kg: f64) -> WaterBook {
        let s = kg / sea_kg;
        let mut el = [0i64; N_EL];
        for i in 0..N_EL {
            el[i] = (sea_el[i] as f64 * s).round() as i64;
        }
        WaterBook { el }
    }

    pub fn kg(&self) -> f64 {
        grams(&self.el) / 1000.0
    }

    /// Split into the brine `chem::brine` works on: the dissolved Na, K, Mg, Ca, Cl, S, C, Si with the H and O `brine::dress`
    /// gives them; the moles of water; and the rest (every other element, and the H and O the two leave), so that
    /// `brine + water x H2O + rest` is the book exactly.
    pub fn split(&self) -> ([i64; N_EL], i64, [i64; N_EL]) {
        let mut brine = [0i64; N_EL];
        for e in [El::Na, El::K, El::Mg, El::Ca, El::Cl, El::S, El::C, El::Si] {
            brine[e as usize] = self.el[e as usize];
        }
        crate::world::chem::brine::dress(&mut brine);
        let (h, o) = (El::H as usize, El::O as usize);
        let water = ((self.el[h] - brine[h]) / 2).min(self.el[o] - brine[o]).max(0);
        let mut rest = [0i64; N_EL];
        for i in 0..N_EL {
            rest[i] = self.el[i] - brine[i];
        }
        rest[h] -= 2 * water;
        rest[o] -= water;
        (brine, water, rest)
    }

    /// The inverse of `split`.
    pub fn join(brine: &[i64; N_EL], water: i64, rest: &[i64; N_EL]) -> WaterBook {
        let mut el = [0i64; N_EL];
        for i in 0..N_EL {
            el[i] = brine[i] + rest[i];
        }
        el[El::H as usize] += 2 * water;
        el[El::O as usize] += water;
        WaterBook { el }
    }

    /// Moles of water (H2O as `split` reckons it).
    pub fn water_mol(&self) -> i64 {
        self.split().1
    }

    /// Molality of an element, mol per kg of water.
    pub fn molal(&self, e: El) -> f64 {
        let w = self.water_mol() as f64 * m_h2o() / 1000.0;
        if w > 0.0 { self.el[e as usize] as f64 / w } else { 0.0 }
    }
}
