"""Build a complete world library and offline planet explorer."""

import argparse
import json
import shutil
import subprocess
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from voxel_pack import FILES as TILE_FILES
from voxel_pack import ROOT, SURFACE_FILES, packed

FILES = (
    "planet.glb",
    "cutaway.glb",
    "planet.vox",
    "cutaway.vox",
    "height.r16",
    "cells.r16",
    "crust.json",
    "materials.bin",
    "water.png",
    "preview.png",
    "planet.json",
    "region.png",
    "region.json",
    "LICENSE",
    "albedo.png",
    "metallic-roughness.png",
    "height.png",
)
SAMPLES = {22: (169, 27), 4: (122, 11), 6: (98, 102)}
LANDING = ("preview.png", "surface.glb", "terrain.glb", "terrain.vox")


def gallery(folder, seeds, face):
    worlds = []
    for seed in seeds:
        site = folder / str(seed)
        info = json.loads((site / "planet.json").read_bytes())
        if (
            info["format"] != "world-physics-planet-1"
            or info["seed"] != seed
            or info["face"] != face
        ):
            raise ValueError(f"Unexpected planet in {site}")
        region = json.loads((site / "region.json").read_bytes())
        tile = json.loads((site / "landing/tile.json").read_bytes())
        if not (
            region["seed"] == tile["seed"] == seed
            and region["seal"] == tile["seal"] == info["realm"]["seal"]
        ):
            raise ValueError(f"Different regional settings in {site}")
        if (
            tuple(tile["requested_cell"]) != SAMPLES.get(seed, (120, 88))
            or tile["step_m"] != 32
            or tile["side"] != 64
            or tile["surface"]["model"] != "regional"
        ):
            raise ValueError(f"Unexpected landing coordinates or scale in {site}")
        files = {name: packed(site / name) for name in FILES}
        for name in LANDING:
            files["landing/" + name] = packed(site / "landing" / name)
        worlds.append({"info": info, "files": files, "landing": tile["requested_cell"]})
    template = (ROOT / "tools/planet_gallery.html").read_text(encoding="utf-8")
    payload = json.dumps(worlds, separators=(",", ":")).replace("<", "\\u003c")
    (folder / "index.html").write_text(
        template.replace("__PLANETS__", payload), encoding="utf-8"
    )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="New output folder")
    parser.add_argument("--seeds", nargs="+", type=int, default=list(SAMPLES))
    parser.add_argument(
        "--face", type=int, default=64, help="Cube face edge, 16 to 96 cells"
    )
    parser.add_argument(
        "--binary", type=Path, default=ROOT / "target/release/world-physics"
    )
    args = parser.parse_args(argv)
    archive = args.folder.with_name(args.folder.name + ".zip")
    if archive.exists() or args.folder.exists():
        parser.error("Choose a new directory and archive name")
    if not 16 <= args.face <= 96 or any(not 0 <= s <= 0xFFFFFFFF for s in args.seeds):
        parser.error("Use a face edge from 16 to 96 and unsigned 32-bit seeds")
    if len(set(args.seeds)) != len(args.seeds):
        parser.error("Each seed needs its own folder")
    args.folder.mkdir()
    for seed in args.seeds:
        subprocess.run(
            [
                args.binary.resolve(),
                "planet",
                str(seed),
                args.folder / str(seed),
                str(args.face),
            ],
            check=True,
        )
        x, y = SAMPLES.get(seed, (120, 88))
        subprocess.run(
            [
                args.binary.resolve(),
                "voxels",
                str(seed),
                str(x),
                str(y),
                args.folder / str(seed) / "landing",
                "32",
                "64",
                "--surface",
            ],
            check=True,
        )
    gallery(args.folder, args.seeds, args.face)
    shutil.copyfile(ROOT / "LICENSE", args.folder / "LICENSE")
    shutil.copyfile(ROOT / "docs/PLANETS.md", args.folder / "README.md")
    names = ["LICENSE", "README.md", "index.html"]
    names.extend(f"{seed}/{name}" for seed in args.seeds for name in FILES)
    names.extend(
        f"{seed}/landing/{name}"
        for seed in args.seeds
        for name in TILE_FILES + SURFACE_FILES
    )
    with ZipFile(archive, "x") as out:
        for name in names:
            out.writestr(ZipInfo(name), (args.folder / name).read_bytes(), ZIP_DEFLATED)


if __name__ == "__main__":
    main()
