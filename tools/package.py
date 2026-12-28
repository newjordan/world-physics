"""Build a reproducible Python zipapp from an explicit file list."""

from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

root = Path(__file__).resolve().parents[1]
dest = root / "dist/worldeval.pyz"
dest.parent.mkdir(exist_ok=True)
files = [
    "LICENSE",
    "worldeval/__init__.py",
    "worldeval/__main__.py",
    "worldeval/game.py",
    "worldeval/runner.py",
    "worldeval/fixtures/realm-22-n24.json",
    "worldeval/fixtures/realm-22.json",
]
with ZipFile(dest, "w") as archive:
    archive.writestr(
        ZipInfo("__main__.py"), "from worldeval.__main__ import main\nmain()\n"
    )
    for name in files:
        archive.writestr(
            ZipInfo(name), (root / name).read_bytes(), compress_type=ZIP_DEFLATED
        )
print(dest)
