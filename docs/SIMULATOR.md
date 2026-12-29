# How the world is built

## One seed, several views

The regional builder runs [geology](../src/world/geology.rs) and [ecology](../src/world/ecology.rs) once. It then locks the results with [Settings::cut](../src/world/settings.rs). The interactive atlas and JSON describe those same cells. The PNG sheet also shows the history, plates, geological rainfall field and two cuts through the ground. Climate readings in the interactive atlas come from ecology.

A seed determines the starting conditions. The 16-digit world seal identifies the saved settings. The viewer checks both before adding places from a saved gazetteer. Naming a place only changes the gazetteer. Store the binary with it to preserve the exact simulated terrain if the generator changes.

## Read the atlas

The `world-physics-atlas-1` JSON format stores cells in rows, starting in the northwest. The cell index is `y * width + x`. Use the top-level `fields` list for the order of the entries in each cell. Temperature is recorded in tenths of a degree Celsius. Annual outflow is in thousands of cubic metres. The downstream index is null at an outlet or where the chain ends.

Cover, soil, province and rock numbers reference the corresponding lookup lists. The six rock readings are samples taken at `depths_m` below the surface. The boundary between two layers can fall between readings. For the full column use the Rust library.

```rust
use world_physics::world::settings::Settings;

fn main() {
    let bytes = std::fs::read("world-22/world.bin").unwrap();
    let world = Settings::open(&bytes).unwrap();
    let cell = world.cell(54, 171);
    println!("{} m, {}", cell.height, cell.cover.name());
    println!("{}", world.rock_under(54, 171, 2000).name());
}
```

The landmark finder uses local relief, ice erosion, stream flow, rock and climate. Gem sites and the fantasy lodes inherited from Delve are listed separately in the viewer. Lode names are fictional world-building elements.

## Rivers and catchments

![World 41 showing the 7,484 square kilometre catchment draining to the northern coast at 205, 20](rivers-41.png)

Choose **Rivers** and select a land or inland water cell. The [river explorer](../src/cartography/rivers.js) works backwards from the selected cell along the saved drainage links. Gold marks the entire upstream area, including the cell itself. A lake bed can rise along the route because water drains over the filled surface. Blue lines show reaches with mean outflow of at least 1 m³/s. Wider lines mark reaches at 5 and 20 m³/s.

The pale path starts at the most distant upstream cell measured along those links, passes through the selection and ends at the last cell before the sea or the edge of the map. Distances run between cell centres, with a diagonal worth √2 times a straight step. A drainage path can include dry cells. The viewer stops at the coast even where the underlying terrain model continues to route across the seabed. Rivers reaching the same sea cell keep separate catchments.

The annual water balance sums rain over all upstream cells and subtracts the outflow of the **selected cell**. The remainder is water returned to the air across that catchment, including evaporation from lakes and pans. Summing every cell's outflow would count water repeatedly along its path. On the current 1 km² grid, a millimetre of rain adds 1,000 m³. Mean flow uses the same 31,557,600-second reference year as the ecology model, independent of the planet's orbital period. These annual means do not predict seasonal flow or navigability.

**Save catchment** writes a `world-physics-catchment-1` JSON file. Match its seed, seal and grid with `world.json`. Each index uses the same row-major numbering as the atlas.

| Field | Meaning |
|---|---|
| `selected`, `outlet`, `exit` | The cell being inspected, the final inland cell and its destination (`sea` or `map_edge`). |
| `cell_indices`, `area_km2` | All cells draining through the selection, including the selection, and their total area. |
| `course_indices` | The ordered route from the farthest headwater through the selection to the outlet. Cells beyond the selection lie outside its catchment. |
| `upstream_m`, `downstream_m` | Distances from the headwater to the selection and from there to the outlet, rounded to metres. |
| `rain_thousand_m3_year`, `outflow_thousand_m3_year`, `to_air_thousand_m3_year` | Annual volumes in thousands of cubic metres. The viewer divides by 1,000 for its display in millions. |

To count the habitats in World 22's largest catchment, save it into the directory containing the matching `world.json`. Run this Python snippet there.

```python
from collections import Counter
import json
from pathlib import Path

world = json.loads(Path("world.json").read_text())
basin = json.loads(Path("catchment-22-20342.json").read_text())
assert all(world[k] == basin[k] for k in ("seed", "seal", "width", "height", "cell_m"))
cover = world["fields"].index("cover")
habitats = Counter(world["cover"][world["cells"][i][cover]] for i in basin["cell_indices"])
print(habitats.most_common(3))
# [('scrub', 1309), ('forest', 1298), ('open woodland', 657)]
```

## Elevation history

The [history exporter](../src/cartography/history.rs) observes the simulation for the chosen seed and geological roll. It records 24 tectonic epochs, three glacial stages and the settled world after the final silt deposits and sea-level adjustment. The atlas embeds the same stages as `history.json`, so it works offline.

In `world-physics-history-1`, match the seed and seal with `world.json` before joining files. Use the same row-major cell index in each stage's `elevation_m` array. This value is the signed height of the ground relative to the sea at that stage. Add `sea_relative_to_today_m` to express the same height relative to today's sea. The last elevation grid matches the saved settings exactly.

The first 24 stages use the sea levels applied to erosion, including the lower mean level of the last epoch. The three glacial stages use the shoreline calculation's lowstand, 130 m below today's sea. Dates in ka indicate thousands of years ago. The graph spaces stages evenly for inspection. The time intervals between them differ.

History tracks a fixed position on the grid. A blue cell is below sea level and might be in an enclosed basin. Current vegetation, waterways, soil and rainfall appear only on the present-day layers. The place selector and saved pins identify present-day coordinates.

## Other scales

The [planet viewer](../examples/planet_view.rs) places the region on the larger globe. Its slice arguments after the seed and grid resolution specify width in kilometres, depth in kilometres, metres per pixel, horizontal offset in kilometres and filename.

The [chemical atlas](CHEMISTRY.md) exposes individual beds, their element inventories and solid fractions. The [chemistry generator](../src/cartography/chemistry.rs) runs the [chemical realm](../src/world/chem/realm.rs) at a configurable column spacing. Each surface trace reading comes from the top bed's element inventory and mass. For each bed the mineral fractions give the mass of each mineral divided by that bed's solid mass. The exporter preserves the chemical run's own elevation and drainage history. Its output is a separate simulation with its own grid. Matching seed numbers alone do not establish a point-by-point correspondence to the atlas.

[Surface sample](realm-22.png) from a 660-column chemical run with seed 22 and 8 km spacing.

## Scientific provenance

The source preserves citations, numerical inputs, approximations and validation targets beside the algorithms. Some comments cite the developers' source notes and earlier experiment paths. Those research notebooks and external files are outside the distribution.

- [End-member thermodynamics](../src/world/chem/thermo.rs) draws on Holland & Powell (2011), ds62. [Solution parameters](../src/world/chem/thermo/ss_data.rs) identify the igneous and metabasite activity-composition sets and datasets ds636 and ds62. See [HPx-eos and THERMOCALC downloads](https://hpxeosandthermocalc.org/downloads/) for the upstream resources.
- [Primary melts](../src/world/chem/primary.rs) and [crust validation](../tests/world/chem/crust__tests.rs) identify the experimental runs and their source papers. [Process recipes](../src/world/makeup/process/recipes.txt) document the material transformations.
- The project license covers the project's code. The embedded scientific coefficients and observations retain their source attributions. There has been no independent review of rights in the upstream datasets. No external simulation executable, model weights or research papers are bundled.

## Chemical atlas checks for v0.5.0

The published chemical survey uses seed 22 and 24 km spacing. Across its 24 epochs both `book_ok` and `thermostat_book_ok` stayed true. We checked all 70 surface assays and the names, types, thicknesses and epoch indices of all 177 bed entries against `realm.json`. We also compared the displayed climate readings with the engine's epoch records and every row in the CSV with its source bed. The underground readings use the same per-bed calculation as the surface. These checks cover data export and navigation. They provide no independent measurements of underground chemistry.

A repeat run reproduced the chemical profiles, offline atlas and surface image byte for byte. The realm files agreed after excluding the water solver’s runtime field (`one_water.secs`) in each epoch. The offline chemical atlas was tested at widths from 320 to 1280 pixels in Chromium. The regional atlases for seeds 22 and 41 match the previous release byte for byte. Additional chemical runs at 8 km and 12 km spacing were interrupted before export. The time to generate a survey depends on the seed and can vary significantly between epochs.

## Validation status for v0.1.0

The physical research tests compare predictions against reference measurements. The atlas export and saved-world tests check consistency between representations. These are different questions.

The broad Rust research suite was interrupted after 202 passes and four reported failures. All four failures reproduced in focused runs on the development machine. Additional failures may exist. The original thresholds remain in place.

| Test area | Measured discrepancy |
|---|---|
| [Atmosphere](../tests/world/atmos__tests.rs), warming over a ridge | Windward precipitation rose from 35.64 to 44.20 mm, a factor of 1.24 against the test's 1.36 minimum. |
| [Crust](../tests/world/chem/crust__tests.rs), Nandedkar 2014 | At F 92.3, predicted MgO was 9.87 against 8.63 wt%, exceeding the 0.8 tolerance. |
| Crust, Ulmer 2018 | Mean absolute CaO difference of 0.763 exceeded 0.5. |
| Crust, Muntener and Ulmer 2006 | One feldspar-rich cumulate returned 2.718 g/cm³ below the accepted range. |

Treat these maps as simulated environments. These validation gaps limit any interpretation of the numbers as physical predictions.
