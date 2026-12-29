# Load your world in Godot

From the repository root, generate a region and request a slice. This example uses Bash and Godot 4.5.1.

```sh
cargo build --locked --release
target/release/world-physics agent world-22 <<'JSON'
{"op":"create","seed":22}
{"op":"slice","biome":"forest","out":"survey","surface":true}
JSON
python3 tools/godot_pack.py world-22/survey target/my-terrain
```

Open `target/my-terrain/project.godot`, wait for import and press **F5**. Supply your own models and materials. The loader reads the ground, water and block data. The original coordinates, biome, world seal and map travel with the slice in `context.json` and `locator.png`.

## Explore the ground

Click a point on the ground. The HUD shows elevation and the sampled material.

| Control | Action |
|---|---|
| Drag / wheel / click | Orbit, zoom and select a ground sample |
| Arrows beside the title, `[` and `]` | Previous or next tile |
| 1–9 | Select a tile by folder order |
| V / M | Switch mesh / hide or show water |
| F / Enter | Fly / land near the selected point |
| WASD / Shift | Move / move faster |
| Mouse / Q and E | Look around / descend and climb while flying |
| Space | Jump while walking |
| Esc / R | Return to orbit and release the pointer / reset the camera |
| H | Hide or restore the instruments |

The walker looks for a gentle landing spot near the marker. It can hide water when no dry ground is available. Water is visual and has no collision or swimming physics. The player uses demo movement settings. At a 12 m voxel size, many steps are too high to jump. Fly to move between them.

## Reuse the loader

Copy `world_terrain.gd` and its UID into your project. Add the tile files under `res://tiles/` and let Godot import the GLBs. Attach the script to a **Node3D** and set **Tile Directory**, or call it from another node.

```gdscript
extends Node3D

func _ready() -> void:
    var land := WorldTerrain.new()
    add_child(land)
    var result := land.load_tile("res://tiles/survey")
    if result != OK:
        push_error(error_string(result))
        return

    # Query local metres without waiting for a physics frame.
    var height := land.ground_height(Vector2.ZERO)
    if is_nan(height):
        return
    var point := Vector3(0, height, 0)
    print("Map metres ", land.map_position(point))
    print("Scene position ", land.to_global(point))
    var core := land.core_at(point)
    for z in range(core.size() - 1, -1, -1):
        if core[z] > 2:
            print("Top solid material ", land.palette[core[z]].name)
            break
```

- **Coordinates** use X east, Y up and Z south. The origin is the centre of the voxel floor. Pass local positions to queries. Convert a world-space hit with `land.to_local(hit.position)`. For multiple tiles, set each node’s position to its `map_origin` minus a common reference point.
- **Elevation** comes from the height raster using the mesh triangle diagonal, or from the top solid block in voxel mode. `ground_height(Vector2(x, z))` returns local Y in metres. Outside the tile, above a missing solid column or without the smooth raster it returns `NAN`. The eastern and southern boundaries belong to the next tile.
- **Material data** uses `land.block_at(point)` to convert a local position to east, south, up indices. `land.material_id(index)` returns −1 outside, 0 for air, 1 for sea and 2 for fresh water. Read names and RGB values from `land.palette[id]`. `core_at` returns the whole column bottom first. The material at the smooth surface and the nearest sampled solid can differ.
- **Collision** uses a static triangle mesh from Ground or Terrain. Set `build_collision` and `ground_layer` before loading. The smooth cut sides are decorative. Imported vertices can differ slightly from the raw elevation samples. For exact contact with rendered geometry, raycast in a physics frame. Use `load_tile(path, true)` for a block mesh, or omit the second argument to prefer smooth ground.
- **Appearance** uses embedded GLB colours by default. Set `water_visible` or `sides_visible` to hide water or smooth cut sides. The example assigns the optional `ground.gdshader` and `water.gdshader` through ShaderMaterial resources in `main.tscn`. Their grain and moving highlights leave geometry and material IDs unchanged.

## Test and export

The supplied Linux preset includes the raw files. In another export preset include `*.json,*.bin,*.r16,LICENSE,*/LICENSE` alongside all resources. From the populated project folder, run

```sh
godot --headless --import
godot --headless --fixed-fps 60 --script check.gd
godot --headless --export-pack Terrain ../terrain-explorer.pck
```

The check compares terrain rays with independent height queries, verifies the raw block indexing, switches meshes, hides water and tests landing. The published ZIP and PCK were tested with Godot 4.5.1 on Linux. Keep the MIT license and both project copyright notices with redistributed copies.
