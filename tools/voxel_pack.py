"""Rebuild the voxel or fine terrain samples and a portable offline gallery."""

import argparse
import base64
import gzip
import json
import shutil
import subprocess
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

ROOT = Path(__file__).resolve().parents[1]
SAMPLES = [
    ("inlet", "Emerald Inlet", 22, 88, 32, 40),
    ("peaks", "Cloud Ridge", 22, 179, 131, 40),
    ("coast", "Copper Coast", 22, 119, 117, 40),
    ("mesa", "Mesa Country", 41, 138, 130, 25),
    ("lake", "Highland Lakes", 22, 78, 104, 40),
    ("valley", "Ice-cut Valley", 22, 54, 171, 20),
    ("cliff", "Western Bluffs", 41, 134, 134, 40),
    ("basin", "Stone Basin", 41, 181, 134, 40),
]
FINE_SAMPLES = [
    ("cove", "Bluewater Cove", 22, 51, 171, 12),
    ("hills", "Folded Hills", 22, 59, 139, 16),
    ("ridge", "High Divide", 22, 179, 132, 24),
    ("sands", "Amber Sands", 22, 92, 35, 16),
]
SURFACE_FILES = ("surface.glb", "height.png", "height.r16", "color.png", "water.png")
FILES = (
    "terrain.glb",
    "terrain.vox",
    "blocks.bin",
    "preview.png",
    "tile.json",
    "LICENSE",
)


def packed(path):
    content = path.read_bytes()
    if path.suffix != ".png":
        content = gzip.compress(content, compresslevel=6, mtime=0)
    return base64.b64encode(content).decode("ascii")


def gallery(folder, fine=False):
    samples = FINE_SAMPLES if fine else SAMPLES
    files = FILES + SURFACE_FILES if fine else FILES
    tiles = []
    for slug, name, seed, x, y, step in samples:
        sample = folder / slug
        info = json.loads((sample / "tile.json").read_text())
        if (info["seed"], info["requested_cell"], info["step_m"], info["side"]) != (
            seed,
            [x, y],
            step,
            128,
        ):
            raise ValueError(f"Unexpected coordinates or scale in {slug}")
        if fine and info.get("surface", {}).get("model") != "fine":
            raise ValueError(f"Missing fine terrain in {slug}")
        tiles.append(
            {
                "slug": slug,
                "name": name,
                "preview": packed(sample / "preview.png"),
                "files": {
                    key: packed(sample / key) for key in files if key != "preview.png"
                },
                "meta": info,
            }
        )
    html = (ROOT / "tools/voxel_gallery.html").read_text(encoding="utf-8")
    title = "Fine terrain" if fine else "Voxel landscapes"
    html = html.replace("__TITLE__", title).replace("__COUNT__", str(len(samples)))
    payload = json.dumps(tiles, separators=(",", ":")).replace("<", "\\u003c")
    (folder / "index.html").write_text(
        html.replace("__TILES__", payload), encoding="utf-8"
    )
    shutil.copyfile(ROOT / "LICENSE", folder / "LICENSE")
    guide = "SURFACES.md" if fine else "VOXELS.md"
    shutil.copyfile(ROOT / "docs" / guide, folder / "README.md")


def archive(folder, fine=False):
    # Keep the list explicit. Local logs or unrelated files never enter the pack.
    files = ["index.html", "README.md", "LICENSE"]
    samples = FINE_SAMPLES if fine else SAMPLES
    assets = FILES + SURFACE_FILES if fine else FILES
    files += [f"{slug}/{file}" for slug, *_ in samples for file in assets]
    with ZipFile(folder.parent / (folder.name + ".zip"), "x") as out:
        for name in files:
            out.writestr(
                ZipInfo(name), (folder / name).read_bytes(), compress_type=ZIP_DEFLATED
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="New directory for the assets")
    parser.add_argument(
        "--binary", type=Path, default=ROOT / "target/release/world-physics"
    )
    parser.add_argument(
        "--fine", action="store_true", help="Build four erosion samples and height maps"
    )
    parser.add_argument("--cache", type=Path, help="Reuse fine terrain across runs")
    args = parser.parse_args()
    if args.cache and not args.fine:
        parser.error("Use --cache with --fine")
    options = ["--fine"] if args.fine else []
    if args.cache:
        if args.cache.resolve().is_relative_to(args.folder.resolve()):
            parser.error("Keep the cache outside the pack")
        options += ["--cache", str(args.cache)]
    if args.folder.with_name(args.folder.name + ".zip").exists():
        parser.error("Choose a new archive name")
    args.folder.mkdir()
    for slug, _, seed, x, y, step in FINE_SAMPLES if args.fine else SAMPLES:
        subprocess.run(
            [
                args.binary.resolve(),
                "voxels",
                str(seed),
                str(x),
                str(y),
                args.folder / slug,
                str(step),
                *options,
            ],
            check=True,
        )
    gallery(args.folder, args.fine)
    archive(args.folder, args.fine)


if __name__ == "__main__":
    main()
