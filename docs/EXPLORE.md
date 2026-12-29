# A field guide to World Physics

[Start with World 22](../README.md) · [Explore in your browser](https://newjordan.github.io/world-physics/) · [Get the complete World 22 kit](../integrations/godot/WORLD.md)

The earlier collections are still available. Use these examples to explore different planets, generate terrain, follow rivers through a catchment or look for copper underground. Each download link points to the release that introduced or updated that collection.

## Choose a project

- [Three planets with editable interiors](#take-a-planet-from-orbit-to-the-core)
- [Plants, rocks and six habitats](#plant-a-forest-or-take-a-single-tree)
- [A terrain starter for Godot](#walk-on-the-terrain-in-godot)
- [Smooth and voxel landscapes](#take-a-landscape-into-your-project)
- [Rivers, regional maps and geological history](#explore-the-regional-atlases)
- [Generating a new world](#make-your-own-world)
- [Chemistry and mineral layers](#chemistry)

## Take a planet from orbit to the core

**[Download the three planets](https://github.com/newjordan/world-physics/releases/download/v0.10.1/world-physics-planets.zip)** · **[Open the explorer offline](https://github.com/newjordan/world-physics/releases/download/v0.10.1/planet-explorer.html)** · **[Import and generation guide](PLANETS.md)**

Drop `22/planet.glb` into a scene, carve into the filled `22/planet.vox` or start on the coast in `22/landing/surface.glb`. Each world comes with a textured globe, a [cutaway](planet-cutaway.png), editable voxels, 16-bit elevation maps, crust chemistry and a landscape at human scale. The kit includes the MIT license.

[![The offline planet explorer showing World 22, its coastline, crust and source melt](planet-explorer.png)](PLANETS.md)

Open `index.html` from the ZIP to rotate a world and trace a plate boundary. Click **Choose terrain** to [pick a cell](planet-region.png) in its detailed 240 × 176 km region. Use the included landscape or copy the command to generate another one.

```sh
cargo run --release --locked -- planet 22 target/my-planet 64
cargo run --release --locked -- voxels 22 169 27 target/my-coast 32 64 --surface
```

## Plant a forest or take a single tree

**[Download the voxel kit](https://github.com/newjordan/world-physics/releases/download/v0.9.0/world-physics-props.zip)** · **[Offline field guide](https://github.com/newjordan/world-physics/releases/download/v0.9.0/voxel-field-guide.html)** · **[Import and generation guide](PROPS.md)**

Import `scenes/forest/smooth.glb` for a whole forest or take `models/maple.vox` into your voxel editor. The kit has 12 seeded plants and rock formations, each with a GLB mesh, an editable VOX and a transparent PNG. Use the offline guide to rotate them and save individual files. [Preview the guide](voxel-field-guide.png).

[![A Three.js view of the generated firs, maples and oaks on the forest tile](forest.png)](PROPS.md)

Explore six habitats from a tropical shore to a cold hillside. Each comes with smooth and stepped scenes, separate terrain and scenery, and a list of transforms for instancing. The scenery uses the world's climate and exposed ground to place stylised models. Generate your own kit or add a layer to a tile you already have.

```sh
cargo run --release --locked -- props 22 target/my-kit
cargo run --release --locked -- voxels 22 133 113 target/my-forest 8 64 --surface
cargo run --release --locked -- habitat target/my-forest target/my-plants 22
```

## Walk on the terrain in Godot

**[Download the editable Godot project](https://github.com/newjordan/world-physics/releases/download/v0.8.0/world-physics-godot.zip)** · **[Starter guide](../integrations/godot/README.md)** · **[Run the PCK with Godot](https://github.com/newjordan/world-physics/releases/download/v0.8.0/terrain-explorer.pck)**

Unzip, open `project.godot` in Godot 4.5.1 and press **F5** after import. Fly over four landscapes or walk along the shore. Click anywhere on the terrain and hover over the core to inspect rock and water below that spot. The reusable [WorldTerrain script](../integrations/godot/world_terrain.gd) loads the models, builds ground collision and answers height and material queries.

[![Bluewater Cove running in Godot with a terrain sample and its material column](godot-terrain.png)](../integrations/godot/README.md)

## Take a landscape into your project

**[Four fine terrain samples](https://github.com/newjordan/world-physics/releases/download/v0.7.0/world-physics-fine-terrain.zip)** · **[Offline 3D gallery](https://github.com/newjordan/world-physics/releases/download/v0.7.0/fine-terrain.html)** · **[Import guide](SURFACES.md)**

Open Bluewater Cove, hide the lake and switch between smooth terrain and voxels. Each landscape includes both GLB meshes, editable VOX, 16-bit height maps in PNG and R16, ground colour, a water mask and the underlying grid of rock, water and air. Download the ZIP and open `index.html` to explore offline. The assets include the MIT license.

[Preview the offline gallery](fine-terrain.png)

The generator can model erosion on a 16 m grid. This command recreates Bluewater Cove from World 22. The first run can take minutes. Replace `--fine --cache target/erosion` with `--surface` for a quick version using the regional heights.

```sh
cargo run --release --locked -- voxels 22 51 171 tile-cove 12 --fine --cache target/erosion
```

For more places, [download eight regional voxel landscapes](https://github.com/newjordan/world-physics/releases/download/v0.6.0/world-physics-voxels.zip) or [browse the original gallery](https://github.com/newjordan/world-physics/releases/download/v0.6.0/voxel-gallery.html). The [voxel guide](VOXELS.md) covers custom crops, material IDs and working with the raw blocks in Python.

## Explore the regional atlases

**[Explore World 22](https://github.com/newjordan/world-physics/releases/download/v0.5.0/world-22.html)** · **[Explore World 41](https://github.com/newjordan/world-physics/releases/download/v0.5.0/world-41.html)** · **[Explore underground chemistry](#chemistry)**

Download either regional atlas and open it in a browser. Everything runs offline. Switch between terrain, land cover, rainfall, surface rock, history and rivers. Click a cell or choose a landmark, then give it a name. Save your places to a file and load them again when you reopen the same world.

[![World 22 showing an ice-cut valley with terrain, drainage, annual rain and rock by depth](field-atlas.png)](https://github.com/newjordan/world-physics/releases/download/v0.5.0/world-22.html)

## Which river carries more water?

Open **World 22** and choose **Rivers**. Under **River outlets**, pick the first entry in **Largest catchments**. The river reaches the coast at **182, 84**. The gold area covers 3,652 km² and the river carries an average of 25.92 m³/s.

Now pick the first entry in **Highest outflows**. The river at **60, 136** carries 54.79 m³/s from just 1,391 km². Its catchment gets more rain per square kilometre and a larger share reaches the coast. Follow **Headwaters** and **Step downstream** to see where the two rivers gather their water. Switch to **Land cover** at any stop to see what grows there.

Use **Save catchment** to take the upstream cells, drainage path and annual water balance into your own project. [See the river map and file format](SIMULATOR.md#rivers-and-catchments).

## When did this place rise above the sea?

Open **World 41**, choose **History** and leave the map on the first landmark, mesa country at **138, 130**. At epoch 3 the ground lay 279 metres below sea level. Step from epoch 13 to 14 to see it rise from 5 metres below to 66 metres above. Today it stands 138 metres above sea level.

Select any other cell to trace its elevation through 24 geological epochs, three glacial stages and the present. The graph follows a fixed map location. The five present-day layers let you return to the same place to inspect its climate, surface rock and drainage.

## Make your own world

Use Rust 1.95 or newer and an unused output directory.

```sh
git clone https://github.com/newjordan/world-physics.git
cd world-physics
cargo run --release --locked -- build 22 world-22
```

Open `world-22/atlas.html`. Try a different number to change the sky, continent, water and ecology. A realm covers 240 × 176 kilometres, with one square kilometre per cell.

| File | What you can do with it |
|---|---|
| `atlas.html` | Explore, export catchments and name places. This single file is shareable. |
| `atlas.png` | Print six maps and two geological sections. [See the World 22 sheet](geology-22.png). |
| `world.json` | Import land, climate, soils, waterways, rocks and landmarks into your own tools. |
| `history.json` | Read 28 elevation grids and their sea levels in order. |
| `world.bin` | Reopen the locked settings and their world seal in Rust. |

## Start with a place

In World 22, the ice-cut valley at **54, 171** lies 780 m above sea level in the Crystal Massif. It gets 3,465 mm of rain a year. There is breccia at the surface and marble two kilometres below. Trace its history or inspect the 256 local plots that make up its cell.

```sh
cargo run --release --locked -- site 22 54 171
cargo run --release --locked -- nest 22 54 171
```

Coordinates start at the northwest corner. Use `survey 10` to compare seeds 1 through 10, `wonders 10` to look for natural landmarks or `film 22 frames-22` to see the stages of formation as PNGs. The history includes 24 tectonic epochs and three late glacial stages.

## Pull back to the globe

[![Relief of the planet around the region in World 22](globe-22.png)](globe-22.png)

The square at the centre marks the detailed region on a larger simulated globe. Render a view from above it or a cut through its interior. The globe simulation can take several minutes on its first run. These renders use a 32-cell face. Use 64 to match the planet kit's tectonic history and region location.

```sh
cargo run --release --locked --example planet_view -- globe 22 32 720 globe.png
cargo run --release --locked --example planet_view -- slice 22 32 240 20 100 0 section.png
```

## Chemistry

**[Open the chemical atlas of World 22](https://github.com/newjordan/world-physics/releases/download/v0.5.0/chemistry-22-24.html)** · [How to read a core](CHEMISTRY.md)

Download the file and choose **Peak in all beds** for copper. A layer just 1.21 m thick sits 136.47 m below the surface at **180, 12 km**. It contains 508.9427 ppm copper. Choose **Surface** to compare it with the rock above.

Map 14 elements, mineral fractions and glass at any sampled depth. Select a bed to see the planet’s temperature and atmospheric CO₂ at the end of the epoch when it was laid. Move along a section, save a core or export every bed to a spreadsheet with **Export CSV**. To simulate the chemistry over 24 epochs yourself, use a new output directory.

```sh
cargo run --release --locked -- chemistry 22 24 chemistry-22
```

Open `chemistry-22/chemistry.html`. The command also writes `cores.json`, `realm.json` and `surface.png`. It can take many minutes.

The detailed terrain, planetary globe and chemical columns operate at different resolutions and use different physical approximations. See [simulator notes](SIMULATOR.md) for their relationship and the known scientific validation gaps.
