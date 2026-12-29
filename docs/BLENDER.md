# World Physics in Blender

[Download the World 22 library](https://github.com/newjordan/world-physics/releases/download/v0.11.0/world-22-blender.zip) and extract it into its own folder. Open `guide.png` for a visual index. Open `world.blend` for the editable scenes. Textures, materials, the guide scene and the license are inside the file. The library was built and checked with Blender 5.3.1 on Linux.

## Put a landscape in your scene

1. In **Edit → Preferences → File Paths → Asset Libraries**, add the folder containing `world.blend` and `blender_assets.cats.txt`. Keep these files together.
2. In a new project change an editor to **Asset Browser** and choose the library. Open **Smooth** and drag **Amber Wood · Smooth** into the viewport. This tile spans 512 metres. Increase the viewport clipping distance for wide views.
3. Use **Material Preview** or **Rendered** to see both vertex colours and textures. The globe can look plain in Solid mode. Add your own light and camera. The imported collection contains the model alone.

For direct editing, use **File → Append**, open `world.blend`, choose **Collection** and pick the asset. In a landscape, the **Habitat** empty parents the plants and stones when present. Copies of a species share one mesh within the tile. Make a mesh single-user before reshaping just one tree.

## Pick a collection

| Catalog | World 22 assets | Scale in Blender |
|---|---|---|
| Orbit | Textured planet and a cutaway showing the interior | One unit at sea radius, north along +Z, relief exaggerated 24× |
| Smooth | Five landscapes with scenery on smooth ground | One unit per metre |
| Stepped | The same five locations with block terrain | One unit per metre |
| Props | Twelve individual plant and rock models | One unit per metre, pivot at the base |

The landscape origin sits at the centre of the voxel floor. +X points east, +Y north and +Z up. They are separate crops from one 240 × 176 km region. Each collection records its source GLB path and seed in custom properties. Landscape properties include the cell, width, block size and number of props. The guide scales each model to fit its own space.

For a ready-lit render, open the library file, choose an asset in the **Scene** selector and press **F12**. Each has a studio camera and sunlight outside the collection. Render **Collection Guide** to refresh the index after editing. The presentations use Cycles. Save your edits in a new file to keep an original copy of the library.

Need individual GLB meshes or editable VOX grids? The [portable models ZIP](https://github.com/newjordan/world-physics/releases/download/v0.11.0/world-22-models.zip) includes both. See the [world kit guide](https://github.com/newjordan/world-physics/blob/v0.11.0/integrations/godot/WORLD.md) for coordinates and raw terrain data.

## Build another library

From the [source tree](https://github.com/newjordan/world-physics/tree/v0.11.0), use an unpacked models ZIP or full world kit. In this example the input directory is `world-22-models`. Choose a fresh output name.

```sh
blender --background --factory-startup --python-exit-code 1 --python tools/blender_library.py -- world-22-models target/library
blender --background --factory-startup --python-exit-code 1 --python tests/check_blender.py -- target/library
```

Alternatively, in a Python environment with `bpy==5.3.1` and the bundled glTF importer, run these commands in separate fresh processes.

```sh
python tools/blender_library.py world-22-models target/library
python tests/check_blender.py target/library
```

The script loads factory settings in a background process, imports the GLBs, renders previews, packs the textures and writes both a folder and a ZIP. The input meshes determine the geometry. Preview rendering and Blender file metadata can vary between builds. Check the license and saved workspace paths before sharing a custom build.

The MIT license is in `LICENSE` and the Blender Text Editor. Keep both copyright notices and the license with redistributed assets.
