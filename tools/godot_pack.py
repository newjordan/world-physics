"""Make an editable Godot project and ZIP from one or more voxel slices."""

import argparse
import json
import re
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

ROOT = Path(__file__).resolve().parents[1]

STARTER = ROOT / "integrations/godot"
PROJECT = [
    "README.md",
    "project.godot",
    "main.tscn",
    "export_presets.cfg",
    "check.gd",
    "explore.gd",
    "survey.gd",
    "world_terrain.gd",
    "water.gdshader",
    "ground.gdshader",
]
TILE = ["tile.json", "blocks.bin", "terrain.glb", "LICENSE"]


def project_files():
    # The starter needs no local import caches or editor state. Copy only
    # the distributable project sources and the assets the loader reads.
    files = {name: STARTER / name for name in PROJECT}
    for name in PROJECT:
        if name.endswith((".gd", ".gdshader")):
            files[name + ".uid"] = STARTER / (name + ".uid")
    files["LICENSE"] = ROOT / "LICENSE"
    return files


def sources(source):
    files = project_files()
    folders = (
        [source]
        if (source / "tile.json").is_file()
        else [manifest.parent for manifest in sorted(source.glob("*/tile.json"))]
    )
    if not folders:
        raise ValueError(f"No tile.json in {source} or its immediate subfolders")
    for folder in folders:
        info = json.loads((folder / "tile.json").read_text(encoding="utf-8"))
        if info.get("format") != "world-physics-voxel-1":
            raise ValueError(f"Unsupported tile format in {folder}")
        n = info["side"]
        if not isinstance(n, int) or not 16 <= n <= 192 or n % 2:
            raise ValueError(f"Unexpected voxel dimensions in {folder}")
        if (folder / "blocks.bin").stat().st_size != n**3:
            raise ValueError(f"Incorrect raw block count in {folder}")
        assets = TILE.copy()
        if "surface" in info:
            if (folder / "height.r16").stat().st_size != 2 * (2 * n + 1) ** 2:
                raise ValueError(f"Incorrect height field dimensions in {folder}")
            assets.extend(["surface.glb", "height.r16"])
        # Preserve the connection to the source world in exported projects.
        if (folder / "context.json").is_file():
            context = json.loads((folder / "context.json").read_bytes())
            if (context["world"]["seal"] != info["seal"]
                    or context["anchor"]["cell"] != info["requested_cell"]
                    or context.get("anchor_m") != info.get("anchor_m")
                    or context["min_m"] != info["origin_m"]
                    or context["side"] != n or context["step_m"] != info["step_m"]):
                raise ValueError(f"Slice context does not match {folder}")
            assets.extend(["context.json", "locator.png"])
        slug = re.sub(r"[^\w]+", "_", folder.name).strip("_").lower() or "terrain"
        for name in assets:
            path = folder / name
            if not path.is_file():
                raise ValueError(f"Missing {path}")
            relative = f"tiles/{slug}/{name}"
            if relative in files:
                raise ValueError(f"Two tiles map to the same folder {slug}")
            files[relative] = path
    return files


def build(source, destination):
    archive = destination.with_name(destination.name + ".zip")
    if destination.exists() or archive.exists():
        raise FileExistsError("Choose a new project directory and ZIP name")
    files = sources(source)
    destination.mkdir()
    with ZipFile(archive, "x") as out:
        for name, path in files.items():
            data = path.read_bytes()
            file = destination / name
            file.parent.mkdir(parents=True, exist_ok=True)
            file.write_bytes(data)
            out.writestr(ZipInfo(name), data, compress_type=ZIP_DEFLATED)
    return archive


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Slice directory or world folder containing slices")
    parser.add_argument("destination", type=Path, help="New project directory")
    args = parser.parse_args()
    try:
        print(build(args.source, args.destination))
    except (OSError, KeyError, ValueError) as exc:
        parser.error(str(exc))
