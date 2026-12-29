"""Make small, attributed scene downloads from the verified portable ZIP."""

import json
import sys
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

with ZipFile(sys.argv[1]) as package:
    data = json.loads(package.read("catalog.json"))
    for site in data["sites"]:
        name = site["id"]
        description = f"""# {name.replace("_", " ").title()} · World Physics

Open smooth.glb in a glTF 2.0 viewer, or use voxels.glb for stepped terrain.
Both models include {site["instance_count"]} plants and rocks. Enable vertex colours.
The scene spans {site["width_m"]} metres. X is east, Y up and Z south.

Open terrain.vox in a voxel editor to reshape the ground and water.
Each block spans {site["step_m"]} metres. The VOX leaves out the scenery.
Use placements.json for individual positions, scales and rotations.

Generated from World {data["seed"]}, cell {site["cell"][0]}, {site["cell"][1]}.
Get the individual models, source data and import guide at
https://github.com/newjordan/world-physics/releases/tag/v0.11.0

Keep the included MIT license and both notices when sharing copies.
"""
        with ZipFile(Path(sys.argv[2]) / (name + ".zip"), "w") as archive:
            for key in ["smooth", "stepped", "terrain_vox", "placements"]:
                source = site[key]
                archive.writestr(
                    ZipInfo(Path(source).name), package.read(source), ZIP_DEFLATED
                )
            archive.writestr(ZipInfo("README.md"), description, ZIP_DEFLATED)
            archive.writestr(ZipInfo("LICENSE"), package.read("LICENSE"), ZIP_DEFLATED)

    props = json.loads(package.read(data["props"]))
    output = Path(sys.argv[2])
    guide = """Import the .glb in a glTF 2.0 viewer or a game engine. In Blender, choose
File → Import → glTF 2.0 and switch to Material Preview for the colours.
The GLB uses metres with Y up and the origin at the centre of the base.

Open the matching .vox in a voxel editor to change the shape or colours.
The transparent .png is a ready-to-use still.

Browse the collection at https://newjordan.github.io/world-physics/nature.html
Keep the included MIT license and both notices when sharing copies.
"""
    with ZipFile(output / "nature.zip", "w") as collection:
        collection.writestr(ZipInfo("models.json"), package.read(data["props"]), ZIP_DEFLATED)
        collection.writestr(ZipInfo("LICENSE"), package.read("props/LICENSE"), ZIP_DEFLATED)
        collection.writestr(
            ZipInfo("README.md"),
            "# World 22 · Plants and rocks\n\n"
            "Find the assets in models/ and their block sizes in models.json (step_m).\n\n"
            + guide,
            ZIP_DEFLATED,
        )
        for prop in props["models"]:
            key = prop["id"]
            with ZipFile(output / (key + ".zip"), "w") as sample:
                for ext in ["glb", "vox", "png"]:
                    filename = f"{key}.{ext}"
                    content = package.read("props/models/" + filename)
                    sample.writestr(ZipInfo(filename), content, ZIP_DEFLATED)
                    collection.writestr(ZipInfo("models/" + filename), content, ZIP_DEFLATED)
                sample.writestr(ZipInfo("LICENSE"), package.read("props/LICENSE"), ZIP_DEFLATED)
                sample.writestr(
                    ZipInfo("README.md"),
                    f"# {prop['name']} · World Physics\n\n"
                    f"World 22 · {prop['blocks']:,} voxels · {prop['step_m']} m per block.\n\n"
                    + guide,
                    ZIP_DEFLATED,
                )
