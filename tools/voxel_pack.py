"""Rebuild the eight public terrain samples and a portable offline gallery."""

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


def gallery(folder):
    tiles = []
    for slug, name, seed, x, y, step in SAMPLES:
        sample = folder / slug
        info = json.loads((sample / "tile.json").read_text())
        if (info["seed"], info["requested_cell"], info["step_m"], info["side"]) != (
            seed,
            [x, y],
            step,
            128,
        ):
            raise ValueError(f"Unexpected coordinates or scale in {slug}")
        tiles.append(
            {
                "slug": slug,
                "name": name,
                "preview": packed(sample / "preview.png"),
                "files": {
                    key: packed(sample / key) for key in FILES if key != "preview.png"
                },
                "meta": info,
            }
        )
    html = (ROOT / "tools/voxel_gallery.html").read_text(encoding="utf-8")
    payload = json.dumps(tiles, separators=(",", ":")).replace("<", "\\u003c")
    (folder / "index.html").write_text(
        html.replace("__TILES__", payload), encoding="utf-8"
    )
    shutil.copyfile(ROOT / "LICENSE", folder / "LICENSE")
    shutil.copyfile(ROOT / "docs/VOXELS.md", folder / "README.md")


def archive(folder):
    # Keep the list explicit. Local logs or unrelated files never enter the pack.
    files = ["index.html", "README.md", "LICENSE"]
    files += [f"{slug}/{file}" for slug, *_ in SAMPLES for file in FILES]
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
    args = parser.parse_args()
    args.folder.mkdir()
    for slug, _, seed, x, y, step in SAMPLES:
        subprocess.run(
            [
                args.binary.resolve(),
                "voxels",
                str(seed),
                str(x),
                str(y),
                args.folder / slug,
                str(step),
            ],
            check=True,
        )
    gallery(args.folder)
    archive(args.folder)


if __name__ == "__main__":
    main()
