# Working on World Physics

Start with a seed and a place you want to understand. Include the seed, coordinates, command and before/after measurements when changing how a world forms. Keep physical predictions, fictional resources and display choices distinct.

- [Geology](src/world/geology.rs) creates the realm's physical history. [Ecology](src/world/ecology.rs) computes the living surface.
- [World settings](src/world/settings.rs) retain that landscape for repeat visits. Keep the saved format and its version in sync.
- [Cartography](src/cartography/mod.rs) builds the map from those settings. The viewer has no server or external runtime dependency. Keep it usable when opened from disk.
- [The chemical realm](src/world/chem/realm.rs) follows sampled columns and their element budgets.
- [The globe](src/world/globe.rs) and [voxel planet](src/world/voxel_planet.rs) connect the detailed region to a planet.

## Focused checks

```sh
cargo check --locked --tests --examples
cargo test --locked --release --bin world-physics
cargo test --locked --release --lib world::settings::tests::
cargo run --locked --release -- build 22 sample-22
```

Open the generated atlas. Verify that the layers switch, navigation changes the selected cell and saved names reload on this world. Repeat with another seed and check that an unrelated places file is refused. The exporter test compares every cell with the locked binary. In History, use the slider and the arrow buttons, switch coordinates and compare the final stage with the current elevation. Check that returning to Terrain restores the drainage option and rock samples.

The **Rivers** layer uses the locked drainage graph and climate. With Node installed, run `node --test tests/rivers.cjs` to check its catchment calculations. Pass one or more exports with `node tests/rivers.cjs sample-22/world.json` to compare every catchment with a separate walk downstream. No Node installation is needed to build or open the atlas. In World 22, compare the first outlets by area and outflow. Save each catchment and check that its annual rain equals outflow plus water returned to the air. Check that a sea cell has no catchment and that the outlet at 149, 0 in World 41 drains off the map. The Rust tests compare the atlas conventions with the simulation's annual totals for both worlds.

For [chemical atlas](docs/CHEMISTRY.md) changes, run `node --test tests/cores.cjs`. With a generated directory, `node tests/cores.cjs chemistry-22/cores.json` compares the bed names, thicknesses, ages, rock types and surface readings with the matching realm file. You can also run `node tests/cores.cjs cores-22-24.json` with both JSON files from the release in the same directory. Rebuild the viewer quickly with `cargo run --release --locked -- cores chemistry-22/cores.json preview.html`. Check both peak buttons, contacts, zero readings and depths below the deepest bed. Download a single core and reopen it with the same command. Keep unsampled rock distinct from a zero concentration.

## World and slice checks

Build the release CLI, then test actual JSON Lines requests and reopen the same saved simulation in a second process.

```sh
cargo build --release --locked
python3 tests/test_agent.py
python3 tests/test_godot_pack.py
```

For the optional [MCP adapter](docs/AGENT.md#connect-an-mcp-client), run `uv run --python 3.13 --script tests/test_world_mcp.py`. A local SDK client opens the printed configuration from a different directory and checks read-only access, concurrent calls, a contextual cave export and a standalone chemical survey. No model credentials are needed.

To compare the agent with the chemical atlas, run `node tests/agent-cores.cjs world-22/chemistry-24/cores.json` with a survey from the [agent guide](docs/AGENT.md#query-a-chemical-survey). You can also supply a downloaded core file. This checks every bed, the peaks of every available element and phase, and three depth maps per metric.

For a visual check, follow the [agent guide](docs/AGENT.md) and compare the requested coordinates against the map, the slice context, the saved seal and the raw voxel order. Try a dry and a flooded passage. Run the [site checks](site/README.md) when changing web controls or the atlas.

The optional loaders in `tests/*-import.mjs` take one or more export folders. Copy the scripts to a scratch directory under `target` and install `three`, `gltf-validator` and `pngjs` there. Run `planet-import.mjs` on a planet directory, `voxel-import.mjs` on a slice and `surface-import.mjs` on a slice with surface output.

Use the [Godot integration](integrations/godot/README.md) for local collision and input checks.

## Research tests

The broader Rust suite contains long research experiments. See [the validation record](docs/SIMULATOR.md) before interpreting a failure. Retain numerical thresholds and report changes to outcomes. Some ignored experiments create large files.

Keep generated working directories out of commits. Small reviewed examples belong under `docs/`. Work on model clients, missions and scores in [Planet Evals](https://github.com/newjordan/planet-evals).
