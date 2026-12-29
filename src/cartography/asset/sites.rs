//! Use the same cell predicates for discovery, ranked search and slicing.
use super::{Result, Settings, Voxels, context, json};
use serde::Deserialize;
use serde_json::Value;
use std::collections::BTreeMap;
use world_physics::world::{
    ecology::STREAM,
    fluids::{Cave, Fluids},
    geology::{Water, at, inside, xy},
    voxel::{AIR, FRESH},
};
use world_physics::{MAP_H, MAP_W};

pub(super) type Cell = [i32; 2];

pub(super) fn valid(cell: Cell) -> Result<Cell> {
    if !inside(cell[0], cell[1]) {
        return Err("cell must be [x,y] in 0..239 east, 0..175 south".into());
    }
    Ok(cell)
}

#[derive(Deserialize, Clone, Copy, PartialEq)]
#[serde(rename_all = "snake_case")]
pub(super) enum Feature {
    River,
    Cave,
    DryCave,
    FloodedCave,
}

impl Feature {
    pub(super) fn is_cave(self) -> bool {
        self != Self::River
    }

    fn accepts(self, flooded: bool) -> bool {
        match self {
            Self::Cave => true,
            Self::DryCave => !flooded,
            Self::FloodedCave => flooded,
            Self::River => false,
        }
    }

    // A shaft may extend above the bed of a river. Keep the underground
    // part only and check the actual material where passages overlap.
    pub(super) fn passage(self, v: &Voxels, cell: Cell) -> Option<Passage> {
        let [mx, my] = context::centre(cell).map(f64::from);
        let col = v.column(mx, my, true);
        col.voids
            .iter()
            .filter_map(|&(lo, hi, wet)| {
                let hi = hi.min(col.ground);
                if lo >= hi || !self.accepts(wet) {
                    return None;
                }
                let mid = (hi + lo) / 2.;
                let material = if wet { FRESH } else { AIR };
                (v.mat_in(&col, mid) == material).then_some(Passage { lo, hi, wet })
            })
            .max_by(|a, b| (a.hi - a.lo).total_cmp(&(b.hi - b.lo)))
    }
}

pub(super) struct Passage {
    lo: f64,
    hi: f64,
    wet: bool,
}

impl Passage {
    pub(super) fn floor(&self, width: i32) -> i32 {
        ((self.lo + self.hi) / 2.).round() as i32 - width / 2
    }

    pub(super) fn describe(&self, cell: Cell) -> Value {
        let [x, y] = context::centre(cell);
        json!({"floor_m":self.lo,"ceiling_m":self.hi,"flooded":self.wet,
               "point_m":[x,y,(self.lo+self.hi)/2.]})
    }
}

#[derive(Default, Clone, Copy)]
struct Site {
    river: bool,
    dry: bool,
    flooded: bool,
}

impl Site {
    fn has(self, feature: Feature) -> bool {
        match feature {
            Feature::River => self.river,
            Feature::Cave => self.dry || self.flooded,
            Feature::DryCave => self.dry,
            Feature::FloodedCave => self.flooded,
        }
    }
}

fn sites(v: &Voxels) -> Vec<Site> {
    index(&v.s, v.caves.iter().map(|p| &p.cave))
}

// Store row-major cell indices in the offline atlas. Keep the existing
// 11-field cell layout intact, including for older atlas readers.
pub(in crate::cartography) fn atlas_features(s: &Settings) -> Value {
    let cells = index(s, &Fluids::of(s).caves);
    let indices = |feature| {
        cells
            .iter()
            .enumerate()
            .filter_map(|(i, site)| site.has(feature).then_some(i))
            .collect::<Vec<_>>()
    };
    json!({"river":indices(Feature::River), "dry_cave":indices(Feature::DryCave),
        "flooded_cave":indices(Feature::FloodedCave)})
}

fn index<'a>(s: &Settings, caves: impl IntoIterator<Item = &'a Cave>) -> Vec<Site> {
    let mut cells: Vec<_> = s
        .cells
        .iter()
        .map(|c| Site {
            river: c.water != Water::Sea && i64::from(c.river) >= STREAM,
            ..Site::default()
        })
        .collect();
    for cave in caves {
        let (x, y) = cave.at;
        let cell = &mut cells[at(x, y)];
        if cave.flooded {
            cell.flooded = true;
        } else {
            cell.dry = true;
        }
    }
    cells
}

pub(super) fn find(
    v: &Voxels,
    biome: Option<&str>,
    feature: Option<Feature>,
    near: Option<Cell>,
) -> Result<Vec<Cell>> {
    if biome.is_none() && feature.is_none() {
        return Err("select a biome or feature".into());
    }
    let [a, b] = valid(near.unwrap_or([MAP_W / 2, MAP_H / 2]))?;
    let index = feature.map(|f| (f, sites(v)));
    let mut matches: Vec<_> =
        v.s.cells
            .iter()
            .enumerate()
            .filter_map(|(i, c)| {
                if biome.is_some_and(|name| !name.eq_ignore_ascii_case(c.cover.name()))
                    || index.as_ref().is_some_and(|(f, cells)| !cells[i].has(*f))
                {
                    return None;
                }
                let (x, y) = xy(i);
                Some([x, y])
            })
            .collect();
    matches.sort_unstable_by_key(|&[x, y]| ((x - a).pow(2) + (y - b).pow(2), y, x));
    if matches.is_empty() {
        return Err("no matching cells; use biomes to list available features by biome".into());
    }
    Ok(matches)
}

pub(super) fn summary(v: &Voxels) -> Value {
    let mut counts = BTreeMap::new();
    let mut features = BTreeMap::new();
    for (cell, site) in v.s.cells.iter().zip(sites(v)) {
        let name = cell.cover.name();
        *counts.entry(name).or_insert(0usize) += 1;
        let entries = features.entry(name).or_insert_with(BTreeMap::new);
        for (key, f) in [
            ("river", Feature::River),
            ("cave", Feature::Cave),
            ("dry_cave", Feature::DryCave),
            ("flooded_cave", Feature::FloodedCave),
        ] {
            *entries.entry(key).or_insert(0usize) += usize::from(site.has(f));
        }
    }
    json!({"world":context::world(&v.s),"biome_cells":counts,
           "feature_cells":features, "cave_networks":v.caves.len()})
}

#[cfg(test)]
mod tests {
    use super::*;
    use world_physics::world::voxel::Spec;

    #[test]
    fn reported_cave_targets_are_below_ground_and_have_the_requested_material() {
        let v = Voxels::new(Settings::of(22), Spec::default());
        let counts = summary(&v);
        let atlas = atlas_features(&v.s);
        for (feature, name) in [
            (Feature::River, "river"),
            (Feature::DryCave, "dry_cave"),
            (Feature::FloodedCave, "flooded_cave"),
        ] {
            let mut indices: Vec<_> = find(&v, None, Some(feature), None)
                .unwrap()
                .into_iter()
                .map(|[x, y]| at(x, y))
                .collect();
            indices.sort_unstable();
            assert_eq!(atlas[name], json!(indices));
        }
        for (feature, name, material) in [
            (Feature::DryCave, "dry_cave", AIR),
            (Feature::FloodedCave, "flooded_cave", FRESH),
        ] {
            let cells = find(&v, None, Some(feature), None).unwrap();
            let total: u64 = counts["feature_cells"]
                .as_object()
                .unwrap()
                .values()
                .map(|c| c[name].as_u64().unwrap())
                .sum();
            assert_eq!(cells.len() as u64, total);
            for cell in cells {
                let passage = feature.passage(&v, cell).unwrap();
                let [x, y] = context::centre(cell).map(f64::from);
                let column = v.column(x, y, true);
                let z = (passage.lo + passage.hi) * 0.5;
                assert!(z <= column.ground);
                assert_eq!(v.mat_in(&column, z), material, "{cell:?}");
                let bottom = f64::from(passage.floor(32));
                assert!((bottom..bottom + 32.).contains(&z));
            }
        }
    }
}
