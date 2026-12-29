# Voxel plants, rocks and habitats

[Download the kit](https://github.com/newjordan/world-physics/releases/download/v0.9.0/world-physics-props.zip) or [save the offline field guide](https://github.com/newjordan/world-physics/releases/download/v0.9.0/voxel-field-guide.html). The guide works by itself. Open it locally, select a model, drag to rotate and save the GLB, VOX or transparent PNG. Without WebGL, the stills and downloads remain available.

## Start with one file

Unzip the kit. Import `scenes/forest/smooth.glb` into a glTF 2.0 editor, viewer or game engine. Frame the selection if the camera starts below ground. Switch off the **Habitat** group to see the underlying terrain. Try `voxels.glb` for a stepped version of the same place. Choose one version per scene.

For a single prop, drag `models/maple.glb` into a project or open `models/maple.vox` in a voxel editor. GLB meshes use metres, positive Y up, X east and Z south. The pivot is the centre of the grid at ground level. The faces use linear vertex colours (`COLOR_0`) and a single rough, nonmetallic material. If the object looks white, enable vertex colours on its material. The meshes have no textures, UVs, wind rig, colliders or baked lighting. Supply a light and a camera.

Each VOX contains one 32 × 32 × 32 grid with an sRGB palette, X east, Y north and Z up. Its block size varies by model. Use `step_m` from `models.json` to match the GLB. For example, the centre of voxel `(i,j,k)` in the VOX maps to `(i-15.5, k+0.5, 15.5-j) * step_m` in the mesh. Palette indices are colours for editing scenery. Use the terrain's `blocks.bin` for geology.

## Six example sites

The samples use regional terrain and prop seed 22. The 64³ landscapes span 512 m each, except the marsh which spans 256 m. Each directory under `tiles/` is a complete terrain export, including a separate editable terrain VOX, raw blocks, heights and a water mask.

| Folder in `scenes/` | World | Cell X, Y | Block size | Look for |
| --- | ---: | --- | ---: | --- |
| forest | 22 | 133, 113 | 8 m | Amber maples among firs and oaks |
| lagoon | 57 | 157, 2 | 8 m | Palms above a tropical shoreline |
| arid | 41 | 196, 110 | 8 m | Flowering cacti and layered spires |
| frost | 22 | 75, 106 | 8 m | Snow firs on a cold slope |
| marsh | 41 | 181, 165 | 4 m | Reeds and berry bushes by the water |
| savanna | 57 | 95, 133 | 8 m | Flat crowns and basalt columns |

The combined GLBs retain one mesh per distinct prop and a node per occurrence. Engines can still issue one draw per node. To batch in your renderer, group the records in `placements.json` by `model`, load each model once and use your engine's instanced drawing API.

## Make another kit

Build the Rust CLI with Rust 1.95 or newer from the [source](https://github.com/newjordan/world-physics/tree/v0.9.0). All output directories must be new.

```sh
cargo build --release --locked
target/release/world-physics props 22 target/my-kit
target/release/world-physics voxels 22 133 113 target/my-forest 8 64 --surface
target/release/world-physics habitat target/my-forest target/my-plants 22
```

Change the number after `props` to vary the silhouettes. Pass the same number as the last argument of `habitat` for matching models. If omitted, habitat uses the terrain's world seed. The prop seed affects the models and scatter. It leaves the simulation, material grid and terrain untouched. The standalone `props` command needs no world simulation.

Import the following pairs with identical transforms. Each habitat file contains its own meshes and needs no external references. The two combined scenes in the kit already contain these layers.

| Terrain | Add this layer | Instance height |
| --- | --- | --- |
| `surface.glb` | `habitat.glb` | `smooth_y` |
| `terrain.glb` | `habitat-voxels.glb` | `voxel_y` |

The command accepts regional, fine and voxel-only tile directories. Keep `tile.json`, `blocks.bin` and, for tiles with a surface, `height.r16` and `water.png` together. It checks the world seal by regenerating the regional settings. It does not rerun fine erosion. A voxel-only tile gets just the stepped overlay and null smooth heights. Empty or submerged sites can yield an empty instance list and no GLBs.

To rebuild the gallery and ZIP with Python 3.10 or newer, run `python3 tools/prop_pack.py target/my-pack --scenes --seed 22`. Omit `--scenes` for the small model library and gallery alone.

## Place the models yourself

Read `instances` in `placements.json`. Each record gives a model ID, a translation in local GLB metres, a positive uniform scale and a right-handed rotation in radians around Y. This example uses Three.js with a map of already loaded meshes and the JSON object.

```js
for (const p of placements.instances) {
  const object = models.get(p.model).clone();
  object.position.set(p.x, p.voxel_y, p.z);
  object.rotation.y = p.yaw_radians;
  object.scale.setScalar(p.scale);
  scene.add(object);
}
```

Use `smooth_y` with the smooth surface. To move between tiles, their local origins are given by `glb_origin_m` in each `tile.json`, ordered east, south, altitude. Swap the last two components when converting an offset to GLB coordinates. The optional `root_radius_m` in the model catalog bounds the ground-contact voxels before scaling. Crowns can extend further.

## What the scenery represents

The distribution is an art rule. It uses the simulated kilometre-scale cover, growth, warmth and rain, the exposed voxel material and local relief. The `cover` and `material` fields report the underlying inputs. A model's name is illustrative and does not establish the presence of a particular species or mineral. A dry block at the edge of a lake can still belong to a regional lake cell.

The scatter skips exposed water and columns clipped at the top of the volume. It samples the same triangle diagonal as the smooth mesh, rejects quads touching the water mask and embeds the roots slightly on slopes. Resolution affects density and scale. Small terrain steps shrink props so their bases fit on one block. Crowns can intersect and the uphill and downhill sides of a wide base may need hand adjustment. The layers are static and never change underground samples or terrain collision.

The code and exported kit include the MIT license. Retain the supplied copyright and permission notices when redistributing. The offline guide has a license download at the bottom.
