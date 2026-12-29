"""Publish a small collection of real renders with credits and captions."""

from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

root = Path(__file__).resolve().parents[1]
out = root / "target/showcase"
images = [out / f"world-22{suffix}.jpg" for suffix in ("", "-square", "-vertical")]
images += [
    root / "docs" / name
    for name in (
        "world-atlas.png",
        "world-library.png",
        "world-light.png",
        "world-voxels.png",
    )
]
with ZipFile(out / "world-physics-media.zip", "w") as media:
    for path in [*images, root / "docs/PRESS.md", root / "LICENSE"]:
        media.writestr(ZipInfo(path.name), path.read_bytes(), ZIP_DEFLATED)
