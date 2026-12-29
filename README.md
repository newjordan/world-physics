[![World Physics — A planet you can take apart. A cutaway of World 22 above the maples and firs of Amber Wood.](docs/world-22.jpg)](https://newjordan.github.io/world-physics/)

<p align="center">
  <strong><a href="https://newjordan.github.io/world-physics/">Explore in 3D</a> &nbsp; · &nbsp; <a href="#download-world-22">Download World 22</a> &nbsp; · &nbsp; <a href="#make-your-own-world">Make your own world</a></strong>
</p>

**World Physics is a free, open-source planet generator and 3D asset library.** Take [a single maple](https://newjordan.github.io/world-physics/nature.html#maple), a whole forest or the planet beneath it into your game, animation or illustration.

[Spin World 22 in your browser](https://newjordan.github.io/world-physics/), switch to **Cutaway** to see its core, then pick a landscape and compare smooth ground with voxel blocks. No account or installation needed.

**Try one scene first.** [Download Amber Wood (1 MiB)](https://newjordan.github.io/world-physics/amber_wood.zip), then unzip it. In Blender, choose **File → Import → glTF 2.0** and select `smooth.glb`. All 549 plants and stones are in place. Import `voxels.glb` for the block version, or reshape the ground in `terrain.vox`.

## Download World 22

Each kit includes the globe, its cutaway, five landscapes in both styles and twelve individual plants and rock formations. Choose the one that fits your project.

| Download | First step |
|---|---|
| [GLB + VOX · 12 MiB](https://github.com/newjordan/world-physics/releases/download/v0.11.0/world-22-models.zip) | Use 24 ready-made models and 19 editable voxel files in your own tools. [Import guide](integrations/godot/WORLD.md#take-a-single-asset) |
| [Blender library · 21 MiB](https://github.com/newjordan/world-physics/releases/download/v0.11.0/world-22-blender.zip) | Open `world.blend` and press **F12**, or [add the library to your Asset Browser](docs/BLENDER.md). |
| [Godot project · 22 MiB](https://github.com/newjordan/world-physics/releases/download/v0.11.0/world-22.zip) | Import `project.godot` in Godot 4.5.1 and press **F5**. [Controls and setup](integrations/godot/WORLD.md#run-the-full-project-in-godot) |

Free for personal and commercial projects under the [MIT license](LICENSE). Keep the license and both copyright notices with redistributed assets.

[![The Blender collection showing all five landscapes side by side in smooth and stepped forms, the planet, its cutaway and twelve individual models.](docs/world-library.png)](https://newjordan.github.io/world-physics/#landscapes)

**Plants and rocks.** [Browse the 12 models in 3D](https://newjordan.github.io/world-physics/nature.html) and take just the ones you need, or [download the set (584 KiB)](https://newjordan.github.io/world-physics/nature.zip). Each comes with a GLB, editable voxels and a transparent PNG.

**Landscapes.** Pick a place for a 3D preview, a ZIP and tips for opening the scene. Use **Copy link** to share the smooth or voxel view.

[Amber Wood](https://newjordan.github.io/world-physics/amber-wood.html) · [Bluewater Cove](https://newjordan.github.io/world-physics/bluewater-cove.html) · [High Divide](https://newjordan.github.io/world-physics/high-divide.html) · [Snowline](https://newjordan.github.io/world-physics/snowline.html) · [Sunlit Bay](https://newjordan.github.io/world-physics/sunlit-bay.html)

## Watch a 54-hour day

[![Evening shadows stretch across the forest at Amber Wood in the playable Godot project.](docs/world-light.png)](integrations/godot/WORLD.md)

In the Godot project, [pick a landing](docs/world-atlas.png) and press **Enter**. Press **F** to fly, **P** to watch the shadows move and **V** to [switch to voxels](docs/world-voxels.png). **G** returns to the planet. You can also [download the demo pack](https://github.com/newjordan/world-physics/releases/download/v0.11.0/world-22.pck) and run `godot --main-pack world-22.pck` with Godot 4.5.1.

The five locations are separate scenes within one detailed 240 × 176 km region. The globe exaggerates relief. The ground has collision. Water and scenery are decorative.

## Explore the regional atlases

- [Follow a river](https://newjordan.github.io/world-physics/world-22.html) from its headwaters to the coast. Compare the rain falling in two valleys or name a place on the map.
- [Look underground](https://newjordan.github.io/world-physics/chemistry-22-24.html) to map 14 elements. Choose copper and **Peak in all beds** to find a thin layer 136 metres below the surface.
- [Visit two more planets](docs/PLANETS.md) or [browse the field guide](docs/EXPLORE.md) for six habitats, more terrain, offline maps and step-by-step projects.

The globe, detailed region and chemistry survey use different scales and physical approximations. The [simulator notes](docs/SIMULATOR.md) explain their relationship, data sources and known validation gaps.

## Make your own world

With Rust 1.95 or newer, start with a regional atlas. Change `22` and the output folder to try a different seed.

```sh
git clone https://github.com/newjordan/world-physics.git
cd world-physics
cargo run --release --locked -- build 22 world-22
```

Open `world-22/atlas.html` in your browser. For a playable project and a portable model pack, add Python 3.10 or newer and run the following from the same directory. The first simulation can take several minutes.

```sh
python3 tools/world_pack.py target/mesa --seed 41 --face 32 --site Mesa 138 130 25 64 --models
```

[Choose your own sites](integrations/godot/WORLD.md#generate-a-new-kit) · [Build a Blender library](docs/BLENDER.md#build-another-library) · [Read raw voxel data](docs/VOXELS.md) · [Contribute](CONTRIBUTING.md)

---

[Release notes and checksums](https://github.com/newjordan/world-physics/releases/tag/v0.11.0) · [Media kit](docs/PRESS.md) · [Report an issue](https://github.com/newjordan/world-physics/issues) · [License](LICENSE)

Looking for the model experiments? [Planet Evals](https://github.com/newjordan/planet-evals) is a separate project. The [original combined release](https://github.com/newjordan/world-physics/releases/tag/v0.1.0) remains available.
