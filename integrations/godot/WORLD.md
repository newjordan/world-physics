# World Physics · World kit

[Models](https://github.com/newjordan/world-physics/releases/download/v0.11.0/world-22-models.zip) · [Full project](https://github.com/newjordan/world-physics/releases/download/v0.11.0/world-22.zip) · [Godot PCK](https://github.com/newjordan/world-physics/releases/download/v0.11.0/world-22.pck) · [Source](https://github.com/newjordan/world-physics/tree/v0.11.0)

## Take a single asset

Start with `scenes/amber_wood/smooth.glb`. Import it as glTF 2.0, frame the selection and add a light. The trees and stones are already placed. Select the **Habitat** group to hide or edit them. Try `voxels.glb` for the same scene on stepped ground. Both files work alone. Each contains a shared mesh per kind of prop and a node per instance. Keep vertex colours enabled.

| I want to use | Open in the models ZIP or the full project |
|---|---|
| A planet in a sky or star system | `planet/planet.glb` with embedded textures |
| A section through the core | `planet/cutaway.glb` or `planet/cutaway.vox` |
| An editable filled globe | `planet/planet.vox` |
| A single tree, plant or rock | A GLB or VOX under `props/models/` |
| Editable terrain | `tiles/amber_wood/terrain.vox` with the original ground and water |
| The scenery transforms for your own models | `tiles/amber_wood/placements.json` |

The full ZIP also includes separate ground meshes, 16-bit heights, water masks, subsurface grids, planetary geology, the Godot source and the terrain guide. The models ZIP keeps the finished scenes, individual models, editable VOX volumes, previews and scale information. It leaves out the engine project and raw simulation grids.

### Five landings in World 22

The release uses a single simulated region with five crops. Each terrain uses the 16 m erosion solver. The smooth mesh samples at half the block spacing. Finer sample spacing interpolates the underlying simulation. These names are labels for the example scenes.

| Scene | Cell X, Y | Span | Block | Look for |
|---|---|---:|---:|---|
| `amber_wood` | 133, 113 | 512 m | 8 m | Red maples, oaks and firs |
| `bluewater_cove` | 51, 171 | 1,152 m | 12 m | A ridge between two stretches of lake |
| `high_divide` | 179, 132 | 2,304 m | 24 m | Exposed rock above the treeline |
| `snowline` | 75, 106 | 512 m | 8 m | Snow firs on a cold hillside |
| `sunlit_bay` | 157, 48 | 800 m | 10 m | Open woodland beside a sandy shore |

## Use another engine

Read `catalog.json` for the actual seed, face size, world seal and relative asset paths. This example lists all the ready-to-import scenes from either ZIP.

```python
import json
from pathlib import Path

catalog = json.loads(Path("catalog.json").read_bytes())
for site in catalog["sites"]:
    print(site["id"], site["width_m"], "m", site["instance_count"], "props")
    for key in ("smooth", "stepped", "terrain_vox"):
        assert Path(site[key]).is_file()
        print(" ", site[key])
```

- **Landscapes** use metres, with X east, Y up, Z south and the origin at the centre of the voxel floor. To position one landscape relative to another, subtract their `origin_east_up_south_m` arrays. A crop close to the map edge can have its centre shifted inward from the requested cell. The samples are separate locations.
- **Props** pivot at ground level. Each placement gives X and Z, `yaw_radians` around Y and a uniform `scale`. Use `smooth_y` or `voxel_y` for the terrain you are rendering. The VOX grids are Z up, Y north. For terrain use `step_m` from the catalog. For each prop read `step_m` from `props/models.json`. The editable terrain VOX contains the ground and water alone. Add the separate props or use the composed GLBs.
- **Globe** GLBs have a radius of one unit at sea level, north along +Y and prime meridian along +Z. Its surface displays 24× relief. The VOX has 55 blocks per sea radius. Use `planet/planet.json` for physical scales. The globe and the detailed 240 × 176 km region use separate physical approximations. The map pins mark the requested regional cells. Each landing opens a local scene.

For detailed formats see the [planet guide](https://github.com/newjordan/world-physics/blob/v0.11.0/docs/PLANETS.md), [terrain guide](https://github.com/newjordan/world-physics/blob/v0.11.0/docs/SURFACES.md) and [prop guide](https://github.com/newjordan/world-physics/blob/v0.11.0/docs/PROPS.md).

## Run the full project in Godot

Unzip `world-22.zip` into an empty folder and import `project.godot` in Godot 4.5.1. Wait for asset imports to finish and press **F5**. For a quick tour with the engine installed, download only the PCK and run `godot --main-pack world-22.pck`.

| Action | Controls |
|---|---|
| Rotate the planet, open the cutaway, recenter | Drag, C, R |
| Choose a site and open it | Click a map pin or row, then **Explore**. The arrow keys and Enter also work. |
| Inspect the terrain | Drag to orbit, scroll to zoom, click the ground and hover over the core |
| Switch mesh, water or scenery | V, M, T |
| Change solar time | Drag the time bar. Press P to play or pause. Comma and period step by one hour. |
| Fly or walk | F or Enter, then WASD and the mouse. Shift speeds up. Q and E change flight height. Space jumps. |
| Change location | [ and ] or number keys 1 through 9 |
| Return to the tile overview or the planet | Esc or G |
| Hide or restore the instruments | H |

A day in World 22 lasts 54 hours. Start the clock at Sunlit Bay and watch the tree shadows move across the sand. Playback advances one local hour per second. The sun angle uses the selected cell’s latitude, the planet’s tilt and a fixed season. The demo holds weather and terrain constant.

Only the ground has collision. The scenery is decorative, and water has no swimming physics. A walker may need to fly over high voxel steps. The atlas reports climate and surface rock from a kilometre cell. The ground probe reports the local terrain and block column, which can differ.

### Reuse the Godot nodes

Copy the scripts with their `.uid` files. Let Godot import the corresponding GLBs. The project’s `scenes/.gdignore` keeps Godot from importing redundant combined models. Copy a GLB out of that folder to use it alone in another Godot project.

- `WorldTerrain` loads the separate terrain mesh, collider and material grid. See `TERRAIN.md` in the full ZIP for the height, block and ray queries.
- `WorldHabitat` groups the placements into one MultiMesh per model. Attach it to the terrain and call `populate` after each terrain load. It checks the world seal, scale, placement origin and prop seed. Toggle `visible` to hide it. `WorldHabitat.placement_transform(record, voxels)` also works with individual placement records.
- `WorldDaylight.sun_direction(latitude, tilt, season, phase)` gives the direction to the sun in local terrain axes. Pass angles in radians, season as a fraction of a circular orbit starting at the northward equinox, and phase as a fraction of the day from midnight. The demo uses 0.75 for season and an illustrative colour palette.
- `WorldGlobe` loads both planetary meshes. Toggle `show_interior` to see the core. Use `direction_at` to place a marker, passing east and south metres from the northwest corner. It returns a local unit vector inside the region and zero outside it.

```gdscript
extends Node3D

func _ready() -> void:
    var terrain := WorldTerrain.new()
    add_child(terrain)
    if terrain.load_tile("res://tiles/amber_wood") != OK:
        return
    var scenery := WorldHabitat.new()
    terrain.add_child(scenery)
    if scenery.populate(terrain, "res://props") != OK:
        return
    print(scenery.count, " props in ", scenery.get_child_count(), " batches")
    var globe := WorldGlobe.new()
    add_child(globe)
    globe.visible = false
    if globe.load_planet("res://planet") == OK:
        var p := terrain.map_position(Vector3.ZERO)
        print(globe.direction_at(Vector2(p.x, p.z)))
```

## Generate a new kit

Use Rust 1.95 or newer and Python 3.10 or newer from a [source checkout](https://github.com/newjordan/world-physics/tree/v0.11.0). No engine is needed to generate the files. To reproduce the release, use a new output directory and run

```sh
cargo build --release --locked
python3 tools/world_pack.py target/world-22 --fine --cache target/erosion --models
```

The first planet and erosion runs can take many minutes. The folder and project ZIP have the same content. `--models` adds a second ZIP of portable models. Omit `--fine --cache target/erosion` for faster regional terrain. A face size of 64 matches the release. Changing it changes the planet’s history.

To pick new sites use `--site NAME X Y BLOCK_METRES SIDE` once for each crop. Use a short, distinct name, a cell in the range X 0–239 and Y 0–175, a block size of 1–100 m and an even side of 16–192 blocks. Use the [regional atlas](https://github.com/newjordan/world-physics/tree/v0.11.0#explore-the-regional-atlases) to pick locations with solid ground.

```sh
python3 tools/world_pack.py target/mesa --seed 41 --face 32 --site Mesa 138 130 25 64
```

To reuse existing exports, point `--planet` to a planet directory and repeat `--tile NAME DIRECTORY` for landscape directories with `--surface` or `--fine` data. The generator checks that each tile belongs to the same seed and region. This example uses the unpacked full ZIP.

```sh
python3 tools/world_pack.py target/small --planet world-22/planet --tile Snowline world-22/tiles/snowline --models
```

### Test or export from a populated project

```sh
godot --headless --import
godot --headless --fixed-fps 60 --script check.gd
godot --headless --fixed-fps 60 --script check_world.gd
godot --disable-render-loop --fixed-fps 60 --script check_world.gd
godot --headless --export-pack Terrain ../world-22.pck
```

The first checks compare collision with the raw samples, test walking, traverse the globe and compare placement transforms. The fourth command needs a display and checks the uploaded instance transforms with an active renderer. The Linux export preset includes the data files.

Keep the MIT license and both project copyright notices with redistributed copies. The [simulator notes](https://github.com/newjordan/world-physics/blob/v0.11.0/docs/SIMULATOR.md) document data sources, assumptions and validation limits.
