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
