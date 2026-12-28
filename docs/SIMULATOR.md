# Simulator and data

The independent Rust library retains the physical systems and tests from the original MIT-licensed project. The project code carries its original attribution in [LICENSE](../LICENSE). The generator needs no game installation, renderer, model server or parent workspace.

## Follow a sample

1. [The generator](../examples/generate.rs) builds a seeded world and evolves [the realm](../src/world/chem/realm.rs) for 24 epochs. The model tracks crust, rock layers, elevation, drainage, erosion and chemical inventories across columns.
2. The realm exporter computes surface trace concentrations from the upper bed's elements and mass. The standalone generator additionally divides each mineral's mass by the top bed's solid mass. The field harness reads that fraction for the iron mission.
3. [The game](../worldeval/game.py) chooses three land sites and a base, reads the physics data, then applies explicit game rules. The player samples a representative load. It does not deplete the simulated planet or re-run geology each turn.
4. The Python reactor tracks integer moles using two fixed reactions. It assumes perfect separation and ignores process energy, temperature, impurities and kinetics. The separate [Rust reaction lab](../examples/first_iron.rs) uses the [recipe engine](../src/world/makeup/process.rs) directly. Run `cargo run --release --locked --example first_iron` for paired east/west assays, a fixed-choice control and an overdraw control. The lab uses stylized one-tonne loads and five turns. Its scores are separate from the eight-turn field mission.

## Bundled maps

| Map | Columns | Spacing | Origin |
|---|---:|---:|---|
| [Default field](../worldeval/fixtures/realm-22-n24.json) | 70 | 24 km | Generated with this standalone crate, seed 22. Includes surface mineral fractions. |
| [Survey](../worldeval/fixtures/realm-22.json) | 660 | 8 km | Saved realm v1.7 from the earlier simulator, seed 22. [Surface preview](realm-22.png). Lacks mineral fractions. |

Both are public development maps. Their JSON includes the history and the selected site attributes. They are two resolutions of one seed. The default command took about seven minutes on the development machine after compilation. Use the supplied files for exact replays. New builds and different floating-point environments can change output bytes.

## Scientific provenance

The source preserves citations, numerical inputs, approximations and validation targets beside the algorithms. Some comments cite the developers' source notes and earlier experiment paths. Those research notebooks and external files are outside the distribution.

- [End-member thermodynamics](../src/world/chem/thermo.rs) draws on Holland & Powell (2011), ds62. [Solution parameters](../src/world/chem/thermo/ss_data.rs) identify the igneous and metabasite activity-composition sets and datasets ds636 and ds62. See [HPx-eos and THERMOCALC downloads](https://hpxeosandthermocalc.org/downloads/) for the upstream resources.
- [Primary melts](../src/world/chem/primary.rs) and [crust validation](../tests/world/chem/crust__tests.rs) identify the experimental runs and their source papers. [Process recipes](../src/world/makeup/process/recipes.txt) document the material transformations.
- The project license covers the project's code. The embedded scientific coefficients and observations retain their source attributions. There has been no independent review of rights in the upstream datasets. No external simulation executable, model weights or research papers are bundled.

## Validation status for v0.1.0

The eval loader checks column counts, unique locations, finite geometry, nonnegative trace readings, mineral fraction bounds and the two reported balance flags in every recorded epoch. It does not independently prove that the physical predictions match observed planets.

The broad Rust research suite was interrupted after 202 passes and four reported failures. All four failures reproduced in focused runs on the development machine. Additional failures may exist. The original thresholds remain in place.

| Test area | Measured discrepancy |
|---|---|
| [Atmosphere](../tests/world/atmos__tests.rs), warming over a ridge | Windward precipitation rose from 35.64 to 44.20 mm, a factor of 1.24 against the test's 1.36 minimum. |
| [Crust](../tests/world/chem/crust__tests.rs), Nandedkar 2014 | At F 92.3, predicted MgO was 9.87 against 8.63 wt%, exceeding the 0.8 tolerance. |
| Crust, Ulmer 2018 | Mean absolute CaO difference of 0.763 exceeded 0.5. |
| Crust, Muntener and Ulmer 2006 | One feldspar-rich cumulate returned 2.718 g/cm³ below the accepted range. |

Treat these maps as simulated environments. These validation gaps limit any interpretation of the numbers as physical predictions.
