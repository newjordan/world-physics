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

## Voxel exports

The [voxel guide](docs/VOXELS.md) describes the source materials and display colours. The Rust tests check a full aligned volume against the simulator, face winding and scale, water interfaces and VOX palette indexing. Rebuild the sample pack in a fresh directory with Python 3.10 or newer.

```sh
cargo build --release --locked
python3 tools/voxel_pack.py target/landscapes
```

Open `target/landscapes/index.html` from disk. Exercise drag, keyboard rotation, zoom and reset. Verify the water toggle on Emerald Inlet and the dry tile behaviour on Cloud Ridge. Compare exported files with the sample directories and check that the static previews work without WebGL.

For optional interoperability checks with Node and npm, install two readers in a scratch directory. The test loads both formats, verifies every occupied voxel and compares every unit face of the imported meshes with the VOX volumes. It also checks triangle winding, scale, palette colours and the Khronos validator report.

```sh
mkdir -p target/voxel-import
cp tests/voxel-import.mjs target/voxel-import/
npm install --prefix target/voxel-import --no-save --ignore-scripts three@0.188.0 gltf-validator@2.0.0-dev.3.10
node target/voxel-import/voxel-import.mjs target/landscapes/*/
```

## Fine terrain

Build the release binary first. The [surface guide](docs/SURFACES.md) explains both the quick regional export and the 16 m solver. Use a fresh pack directory each time. Reusing the optional cache avoids solving the same terrain again.

```sh
cargo build --release --locked
python3 tools/voxel_pack.py target/fine-pack --fine --cache target/erosion
mkdir -p target/fine-import
cp tests/voxel-import.mjs tests/surface-import.mjs tests/browser/voxel-gallery.cjs target/fine-import/
npm install --prefix target/fine-import --no-save --ignore-scripts three@0.188.0 gltf-validator@2.0.0-dev.3.10 pngjs@7.0.0 playwright@1.66.1
node target/fine-import/voxel-import.mjs target/fine-pack/*/
node target/fine-import/surface-import.mjs target/fine-pack/*/
```

The second import test decodes the 16-bit PNG independently and checks every value against R16 and the GLB. It verifies ground and water triangles, outward-facing cut sides, normals, UV coordinates, vertex colours and correspondence with the underlying voxel grid. The Rust tests exercise shared boundaries and terrain below sea level.

For the offline gallery, set `CHROMIUM_PATH` to a local Chromium executable or install the Playwright browser with `target/fine-import/node_modules/.bin/playwright install chromium`. Run `node target/fine-import/voxel-gallery.cjs target/fine-pack`. The same test accepts the eight regional landscapes. It checks four screen sizes, actual rendered pixels, keyboard controls, display modes, downloads and the fallback without WebGL. No browser or npm packages are needed to generate the assets.

## Whole planets

Build the release binary and use the optional dependencies and Chromium setup from the fine terrain checks. The [planet guide](docs/PLANETS.md) explains the global maps, material grid and regional settings. Use a new directory for each pack.

```sh
cargo test --release --locked --lib -- world::voxel_planet::tests:: world::globe::tests::columns_follow_the_supported_and_flexed_shelf
python3 tests/test_planet_pack.py
python3 tools/planet_pack.py target/planets
cp tests/planet-import.mjs tests/browser/planet-gallery.cjs target/fine-import/
node target/fine-import/planet-import.mjs target/planets/*/
node target/fine-import/voxel-import.mjs target/planets/*/landing
node target/fine-import/surface-import.mjs target/planets/*/landing
node target/fine-import/planet-gallery.cjs target/planets
```

The planet test checks the GLB textures and UVs, triangle winding, VOX models and cut faces, the planetary layers, every height and cell address, and the area-weighted water fraction. The browser test opens the explorer from disk, checks both meshes and the plate overlay, saves sites and regional locations and compares downloads to the originals. For a quicker run use `--seeds 41 --face 16`. Compare with a second export using `GLOBE_CACHE=0` on the same toolchain.

## Voxel props and habitat layers

Build the release binary and use the optional reader and browser dependencies from the fine terrain checks above. The [kit guide](docs/PROPS.md) describes the two heights recorded for each model.

```sh
python3 tools/prop_pack.py target/props --scenes
cp tests/props-import.mjs tests/browser/prop-gallery.cjs target/fine-import/
node target/fine-import/props-import.mjs target/props
node target/fine-import/voxel-import.mjs target/props/tiles/*/
node target/fine-import/surface-import.mjs target/props/tiles/*/
node target/fine-import/prop-gallery.cjs target/props
```

The model test compares every exposed unit face and colour with the VOX, checks the underlying blocks and water mask, and recomputes the height and slope of each root. It checks mesh sharing and transforms in the standalone layers and the combined scenes. The browser test checks filters, keyboard rotation, WebGL rendering, fallback previews and downloaded bytes. For a second seed, build another kit with `--seed 41`. Repeat with the first seed in a fresh folder to compare ZIPs on the same toolchain.

## Godot starter

Run `python3 tests/test_godot_pack.py` to check packaging, the file list, required inputs and repeatability. From the source checkout and an unpacked terrain pack, build and check the example with Godot 4.5.1.

```sh
python3 tools/godot_pack.py target/fine-pack target/terrain-example
godot --headless --path target/terrain-example --import
godot --headless --path target/terrain-example --fixed-fps 60 --script check.gd
```

Repeat with `target/landscapes` and a new output directory for the original voxel files. The test uses the imported GLBs, actual ground collision, the height rasters and raw blocks. In the rendered example, check a shore, a dry ridge, water toggling, both cameras and a jump. [See the starter guide](integrations/godot/README.md) for controls, exporting and adding new sites. Check a PCK with `godot --headless --main-pack terrain-explorer.pck --fixed-fps 60 --script res://check.gd`. Keep local import caches out of the ZIP.

## World kit

The [world kit guide](integrations/godot/WORLD.md) describes the two archives and Godot controls. Start with a cached planet or a smaller regional example. Build the release binary first. The optional import checks use the Node dependencies from the fine terrain section.

```sh
python3 tests/test_world_pack.py
python3 tools/world_pack.py target/kit --seed 41 --face 32 --site Mesa 138 130 25 64 --models
cp tests/{planet,props,surface,voxel}-import.mjs target/fine-import/
node target/fine-import/planet-import.mjs target/kit/planet
node target/fine-import/props-import.mjs target/kit
node target/fine-import/voxel-import.mjs target/kit/tiles/*/
node target/fine-import/surface-import.mjs target/kit/tiles/*/
```

For the release build use `python3 tools/world_pack.py target/world-22 --fine --cache target/erosion --models`. Unpack the project ZIP in an empty directory before importing in Godot. Run the guide’s terrain and world checks on the imported project and exported PCK. For example, `godot --main-pack world-22.pck --disable-render-loop --fixed-fps 60 --script res://check_world.gd` compares every uploaded instance transform using a graphics driver. The headless check tests the CPU transforms, batch counts and terrain contacts. Check morning and afternoon shadows, map pins, a landing in each view, and the return to the map from flight. Keep import metadata and generated caches out of the archives.

## Blender library

Use [the Blender guide](docs/BLENDER.md) to build a library from either unpacked world kit. Check the result in a new background process. With Blender 5.3.1's Python module installed, try

```sh
python tools/blender_library.py target/kit target/library
python tests/check_blender.py target/library target/kit
```

The check opens the saved file, verifies catalog membership, packed textures, custom thumbnails, geometry, paired placements and the license, then appends a collection into an empty scene. Include the optional second path to compare every Blender instance with its matching `placements.json` record, including north, height, heading, scale and mesh sharing. Omit it for a standalone library check. Compare `guide.png` to the individual assets. For the five-site release expect 24 assets and one additional guide scene. Keep the GLBs and the Blender library in release archives.

## Research tests

The broader Rust suite contains long research experiments. See [the validation record](docs/SIMULATOR.md) before interpreting a failure. Retain numerical thresholds and report changes to outcomes. Some ignored experiments create large files.

Keep generated working directories out of commits. Small reviewed examples belong under `docs/`. Work on model clients, missions and scores in [Planet Evals](https://github.com/newjordan/planet-evals).
