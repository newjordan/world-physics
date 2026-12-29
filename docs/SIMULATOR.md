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

## Elevation history

The [history exporter](../src/cartography/history.rs) observes the simulation for the chosen seed and geological roll. It records 24 tectonic epochs, three glacial stages and the settled world after the final silt deposits and sea-level adjustment. The atlas embeds the same stages as `history.json`, so it works offline.

In `world-physics-history-1`, match the seed and seal with `world.json` before joining files. Use the same row-major cell index in each stage's `elevation_m` array. This value is the signed height of the ground relative to the sea at that stage. Add `sea_relative_to_today_m` to express the same height relative to today's sea. The last elevation grid matches the saved settings exactly.

The first 24 stages use the sea levels applied to erosion, including the lower mean level of the last epoch. The three glacial stages use the shoreline calculation's lowstand, 130 m below today's sea. Dates in ka indicate thousands of years ago. The graph spaces stages evenly for inspection. The time intervals between them differ.

History tracks a fixed position on the grid. A blue cell is below sea level and might be in an enclosed basin. Current vegetation, waterways, soil and rainfall appear only on the present-day layers. The place selector and saved pins identify present-day coordinates.

## Other scales

The [planet viewer](../examples/planet_view.rs) places the region on the larger globe. Its slice arguments after the seed and grid resolution specify width in kilometres, depth in kilometres, metres per pixel, horizontal offset in kilometres and filename.

The [chemistry generator](../examples/generate.rs) runs the [chemical realm](../src/world/chem/realm.rs) at a configurable column spacing. Each surface trace reading comes from the top bed's element inventory and mass. The mineral fractions give the mass of each mineral divided by the top bed's solid mass. The exporter preserves the chemical run's own elevation and drainage history. Its output is a separate simulation with its own grid. Matching seed numbers alone do not establish a point-by-point correspondence to the atlas.

[Surface sample](realm-22.png) from a 660-column chemical run with seed 22 and 8 km spacing.

## Scientific provenance

The source preserves citations, numerical inputs, approximations and validation targets beside the algorithms. Some comments cite the developers' source notes and earlier experiment paths. Those research notebooks and external files are outside the distribution.

- [End-member thermodynamics](../src/world/chem/thermo.rs) draws on Holland & Powell (2011), ds62. [Solution parameters](../src/world/chem/thermo/ss_data.rs) identify the igneous and metabasite activity-composition sets and datasets ds636 and ds62. See [HPx-eos and THERMOCALC downloads](https://hpxeosandthermocalc.org/downloads/) for the upstream resources.
- [Primary melts](../src/world/chem/primary.rs) and [crust validation](../tests/world/chem/crust__tests.rs) identify the experimental runs and their source papers. [Process recipes](../src/world/makeup/process/recipes.txt) document the material transformations.
- The project license covers the project's code. The embedded scientific coefficients and observations retain their source attributions. There has been no independent review of rights in the upstream datasets. No external simulation executable, model weights or research papers are bundled.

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
