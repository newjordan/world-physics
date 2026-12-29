"""Make a playable planet, matching landscapes and standalone scenery."""

import argparse
import json
import re
import shutil
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from godot_pack import STARTER, project_files
from planet_pack import FILES as PLANET_FILES
from prop_pack import join_scene
from voxel_pack import FILES as TILE_FILES
from voxel_pack import ROOT, SURFACE_FILES

# Descriptive labels for the five seed 22 samples. Each fits the map panel.
SITES = [
    ("amber_wood", 133, 113, 8, 64),
    ("bluewater_cove", 51, 171, 12, 96),
    ("high_divide", 179, 132, 24, 96),
    ("snowline", 75, 106, 8, 64),
    ("sunlit_bay", 157, 48, 10, 80),
]


def slug(label):
    value = re.sub("[^a-z0-9]+", "_", label.lower()).strip("_")
    if not value or len(value) > 24:
        raise ValueError("Use a short site name with letters or numbers")
    return value


def check_planet(folder, seed):
    planet = json.loads((folder / "planet.json").read_bytes())
    region = json.loads((folder / "region.json").read_bytes())
    if (
        planet["format"] != "world-physics-planet-1"
        or region["format"] != "world-physics-region-1"
        or planet["seed"] != seed
        or region["seed"] != seed
        or region["seal"] != planet["realm"]["seal"]
    ):
        raise ValueError("Planet and region must belong to the selected world")
    return planet["realm"]["seal"]


def check_tile(tile, seed, seal):
    info = json.loads((tile / "tile.json").read_bytes())
    if info["seed"] != seed or info["seal"] != seal:
        raise ValueError(f"{tile} does not belong to this planet")
    if info["format"] != "world-physics-voxel-1" or "surface" not in info:
        raise ValueError("Include --surface or --fine when making a landing")
    n = info["side"]
    if not 16 <= n <= 192 or n % 2 or (tile / "blocks.bin").stat().st_size != n**3:
        raise ValueError(f"Invalid voxel volume in {tile}")
    if (tile / "height.r16").stat().st_size != 2 * (2 * n + 1) ** 2:
        raise ValueError(f"Invalid height field in {tile}")


def copy_files(source, target, names):
    for name in names:
        new = target / name
        new.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source / name, new)


def project(folder):
    for name, path in project_files().items():
        shutil.copyfile(path, folder / name)
    for name in [
        "journey",
        "world_habitat",
        "world_globe",
        "world_daylight",
        "check_world",
    ]:
        copy_files(STARTER, folder, [name + ".gd", name + ".gd.uid"])
    copy_files(STARTER, folder, ["journey.tscn"])
    (folder / "README.md").rename(folder / "TERRAIN.md")
    shutil.copyfile(STARTER / "WORLD.md", folder / "README.md")
    config = folder / "project.godot"
    data = config.read_text(encoding="utf-8").replace(
        "World Physics Terrain", "World Physics"
    )
    config.write_text(
        data.replace("res://main.tscn", "res://journey.tscn"), encoding="utf-8"
    )
    # The combined models are for direct import in other projects. In Godot
    # we render just the individual models in batches, avoiding a second import.
    (folder / "scenes").mkdir()
    (folder / "scenes/.gdignore").touch()


def write_catalog(folder, tiles):
    """Keep the same scene paths in the full project and the smaller model ZIP."""
    info = json.loads((folder / "planet/planet.json").read_bytes())
    catalog = {
        "format": "world-physics-kit-1",
        "seed": info["seed"],
        "face": info["face"],
        "seal": info["realm"]["seal"],
        "planet": "planet/planet.glb",
        "cutaway": "planet/cutaway.glb",
        "props": "props/models.json",
        "sites": [],
    }
    for name in sorted(tiles):
        tile = folder / "tiles" / name
        data = json.loads((tile / "tile.json").read_bytes())
        placements = json.loads((tile / "placements.json").read_bytes())
        origin = data["glb_origin_m"]
        catalog["sites"].append(
            {
                "id": name,
                "cell": data["requested_cell"],
                "origin_east_up_south_m": [origin[0], origin[2], origin[1]],
                "width_m": data["step_m"] * data["side"],
                "step_m": data["step_m"],
                "terrain_model": data["surface"]["model"],
                "instance_count": len(placements["instances"]),
                "smooth": f"scenes/{name}/smooth.glb",
                "stepped": f"scenes/{name}/voxels.glb",
                "terrain_vox": f"tiles/{name}/terrain.vox",
                "preview": f"tiles/{name}/preview.png",
                "placements": f"tiles/{name}/placements.json",
            }
        )
    (folder / "catalog.json").write_text(
        json.dumps(catalog, indent=2) + "\n", encoding="utf-8"
    )


def include_model(path):
    if path.name == "LICENSE" or path.suffix == ".vox":
        return True
    if path.parts[0] == "props":
        return True
    if path.parts[0] in ("scenes", "planet") and path.suffix == ".glb":
        return True
    return path.name in (
        "README.md",
        "catalog.json",
        "planet.json",
        "preview.png",
        "placements.json",
    )


def archive_kit(folder, dest, models_only=False):
    with ZipFile(dest, "x") as out:
        for path in sorted(folder.rglob("*")):
            key = path.relative_to(folder)
            if path.is_file() and (not models_only or include_model(key)):
                out.writestr(ZipInfo(key.as_posix()), path.read_bytes(), ZIP_DEFLATED)


def build(args):
    dest = args.folder
    archive = dest.with_name(dest.name + ".zip")
    models_zip = dest.with_name(dest.name + "-models.zip")
    if dest.exists() or archive.exists() or (args.models and models_zip.exists()):
        raise ValueError("Choose a new project directory and ZIP name")
    if args.cache and (
        not args.fine or args.cache.resolve().is_relative_to(dest.resolve())
    ):
        raise ValueError("Use --cache with --fine and outside the project")
    if not 0 <= args.seed <= 0xFFFFFFFF or not 16 <= args.face <= 96:
        raise ValueError(
            "Choose an unsigned 32-bit seed and 16 to 96 cells per face edge"
        )

    sites = [(slug(label), *map(int, values)) for label, *values in args.site]
    tiles = {slug(label): Path(path) for label, path in args.tile}
    names = {s[0] for s in sites} | set(tiles)
    if len(names) != len(args.site) + len(args.tile):
        raise ValueError("Give each site a distinct name")
    if not names:
        if args.seed != 22:
            raise ValueError("Choose a --site or --tile from this seed's region")
        sites = SITES
    for _, x, y, step, n in sites:
        if (
            not 0 <= x < 240
            or not 0 <= y < 176
            or not 1 <= step <= 100
            or not 16 <= n <= 192
            or n % 2
        ):
            raise ValueError(
                "Use a regional cell, 1 to 100 m blocks and an even side from 16 to 192"
            )

    def run(*words):
        subprocess.run([args.binary.resolve(), *map(str, words)], check=True)

    # A failed bake leaves no half-built project at the requested destination.
    with TemporaryDirectory(dir=dest.parent) as scratch:
        work = Path(scratch)
        output = work / "world"
        output.mkdir()
        project(output)
        planet = args.planet
        if planet is None:
            planet = work / "planet"
            run("planet", args.seed, planet, args.face)
        seal = check_planet(planet, args.seed)
        copy_files(planet, output / "planet", PLANET_FILES)
        for tile in tiles.values():
            check_tile(tile, args.seed, seal)

        kit = work / "library"
        run("props", args.seed, kit)
        models = json.loads((kit / "models.json").read_bytes())["models"]
        names = ["models.json", "LICENSE"]
        for m in models:
            names.extend(f"models/{m['id']}.{ext}" for ext in ("png", "glb", "vox"))
        copy_files(kit, output / "props", names)
        options = ["--fine"] if args.fine else ["--surface"]
        if args.cache:
            options.extend(["--cache", args.cache])
        for name, x, y, step, side in sites:
            tile = work / "generated" / name
            tile.parent.mkdir(exist_ok=True)
            run("voxels", args.seed, x, y, tile, step, side, *options)
            check_tile(tile, args.seed, seal)
            tiles[name] = tile

        for name, tile in sorted(tiles.items()):
            folder = output / "tiles" / name
            copy_files(tile, folder, TILE_FILES + SURFACE_FILES)
            habitat = work / "layers" / name
            habitat.parent.mkdir(exist_ok=True)
            run("habitat", folder, habitat, args.seed)
            copy_files(habitat, folder, ["placements.json"])
            combined = output / "scenes" / name
            copy_files(tile, combined, ["LICENSE"])
            for mesh, overlay, result in [
                ("surface.glb", "habitat.glb", "smooth.glb"),
                ("terrain.glb", "habitat-voxels.glb", "voxels.glb"),
            ]:
                if (habitat / overlay).exists():
                    join_scene(folder / mesh, habitat / overlay, combined / result)
                else:
                    shutil.copyfile(folder / mesh, combined / result)

        write_catalog(output, tiles)
        archive_kit(output, work / "kit.zip")
        if args.models:
            archive_kit(output, work / "models.zip", models_only=True)
            (work / "models.zip").rename(models_zip)
        output.rename(dest)
        (work / "kit.zip").rename(archive)
    return archive


def parser():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path, help="New output directory")
    cli.add_argument(
        "--binary", type=Path, default=ROOT / "target/release/world-physics"
    )
    cli.add_argument(
        "--seed", type=int, default=22, help="Planet, terrain and model seed"
    )
    group = cli.add_mutually_exclusive_group()
    group.add_argument(
        "--face", type=int, default=64, help="Cells per face edge for a new planet"
    )
    group.add_argument(
        "--planet", type=Path, help="Existing planet folder for this seed"
    )
    cli.add_argument(
        "--site",
        action="append",
        nargs=5,
        default=[],
        metavar=("NAME", "X", "Y", "STEP", "SIDE"),
        help="Generate a landscape, repeat for more",
    )
    cli.add_argument(
        "--tile",
        action="append",
        nargs=2,
        default=[],
        metavar=("NAME", "DIRECTORY"),
        help="Reuse an existing surface crop from the same world",
    )
    cli.add_argument("--fine", action="store_true", help="Solve erosion on a 16 m grid")
    cli.add_argument("--cache", type=Path, help="Reuse erosion results across runs")
    cli.add_argument(
        "--models",
        action="store_true",
        help="Also make a compact model ZIP for other engines",
    )
    return cli


if __name__ == "__main__":
    cli = parser()
    try:
        print(build(cli.parse_args()))
    except (OSError, KeyError, ValueError, subprocess.CalledProcessError) as exc:
        cli.error(str(exc))
