"""Package a seeded model library and optional one-file habitat scenes."""

import argparse
import base64
import json
import shutil
import struct
import subprocess
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from voxel_pack import FILES, ROOT, SURFACE_FILES

# Each site is in a different cover class. All six share the same model kit.
SITES = [
    ("forest", 22, 133, 113, 8),
    ("lagoon", 57, 157, 2, 8),
    ("arid", 41, 196, 110, 8),
    ("frost", 22, 75, 106, 8),
    ("marsh", 41, 181, 165, 4),
    ("savanna", 57, 95, 133, 8),
]


def read_mesh(path):
    # Only the exporter's own two-chunk GLBs, flat nodes, no external resources.
    data = path.read_bytes()
    magic, version, total, size, kind = struct.unpack_from("<4sIII4s", data)
    length, body = struct.unpack_from("<I4s", data, 20 + size)
    doc = json.loads(data[20 : 20 + size])
    if (
        (magic, version, total, kind, body)
        != (b"glTF", 2, len(data), b"JSON", b"BIN\0")
        or length + 28 + size != total
        or length % 4
        or doc["buffers"] != [{"byteLength": length}]
        or doc["scenes"] != [{"nodes": list(range(len(doc["nodes"])))}]
        or any("children" in node for node in doc["nodes"])
    ):
        raise ValueError(f"Unexpected GLB layout in {path}")
    return doc, data[28 + size :]


def join_scene(terrain, habitat, output):
    """Keep instancing and materials intact. Group all props for easy removal."""
    doc, ground = read_mesh(terrain)
    extra, scenery = read_mesh(habitat)
    for view in extra["bufferViews"]:
        view["byteOffset"] += len(ground)
    for accessor in extra["accessors"]:
        accessor["bufferView"] += len(doc["bufferViews"])
    for mesh in extra["meshes"]:
        for part in mesh["primitives"]:
            part["indices"] += len(doc["accessors"])
            for key in part["attributes"]:
                part["attributes"][key] += len(doc["accessors"])
            part["material"] += len(doc["materials"])
    for node in extra["nodes"]:
        node["mesh"] += len(doc["meshes"])
    start = len(doc["nodes"])
    for key in ["bufferViews", "accessors", "materials", "meshes", "nodes"]:
        doc[key].extend(extra[key])
    doc["scenes"][0]["nodes"].append(len(doc["nodes"]))
    doc["nodes"].append(
        {"name": "Habitat", "children": list(range(start, len(doc["nodes"])))}
    )
    body = ground + scenery
    doc["buffers"][0]["byteLength"] = len(body)
    header = json.dumps(doc, separators=(",", ":")).encode()
    header += b" " * (-len(header) % 4)
    with output.open("xb") as out:
        out.write(struct.pack("<4sII", b"glTF", 2, 28 + len(header) + len(body)))
        out.write(struct.pack("<I4s", len(header), b"JSON"))
        out.write(header)
        out.write(struct.pack("<I4s", len(body), b"BIN\0"))
        out.write(body)


def gallery(folder):
    info = json.loads((folder / "models.json").read_bytes())
    assets = ["LICENSE", "models.json", "index.html", "README.md"]
    for model in info["models"]:
        for ext in ("png", "glb", "vox"):
            name = f"models/{model['id']}.{ext}"
            assets.append(name)
            model[ext] = base64.b64encode((folder / name).read_bytes()).decode()
    info["license"] = (folder / "LICENSE").read_text(encoding="utf-8")
    payload = json.dumps(info, separators=(",", ":")).replace("<", "\\u003c")
    html = (ROOT / "tools/prop_gallery.html").read_text(encoding="utf-8")
    (folder / "index.html").write_text(
        html.replace("__KIT__", payload), encoding="utf-8"
    )
    shutil.copyfile(ROOT / "docs/PROPS.md", folder / "README.md")
    return assets


def scenes(folder, binary, seed):
    tiles = folder / "tiles"
    ready = folder / "scenes"
    tiles.mkdir()
    ready.mkdir()
    for slug, world, x, y, step in SITES:
        tile, scene = tiles / slug, ready / slug
        subprocess.run(
            [
                binary,
                "voxels",
                str(world),
                str(x),
                str(y),
                tile,
                str(step),
                "64",
                "--surface",
            ],
            check=True,
        )
        subprocess.run([binary, "habitat", tile, scene, str(seed)], check=True)
        for ground, layer, joined in [
            ("surface.glb", "habitat.glb", "smooth.glb"),
            ("terrain.glb", "habitat-voxels.glb", "voxels.glb"),
        ]:
            join_scene(tile / ground, scene / layer, scene / joined)
            yield f"scenes/{slug}/{joined}"
            yield f"scenes/{slug}/{layer}"
        for name in ("placements.json", "LICENSE"):
            yield f"scenes/{slug}/{name}"
        for name in FILES + SURFACE_FILES:
            yield f"tiles/{slug}/{name}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="New directory for the assets")
    parser.add_argument("--scenes", action="store_true", help="Include six habitats")
    parser.add_argument("--seed", type=int, default=22, help="Seed for all prop models")
    parser.add_argument(
        "--binary", type=Path, default=ROOT / "target/release/world-physics"
    )
    args = parser.parse_args()
    archive = args.folder.with_name(args.folder.name + ".zip")
    if archive.exists() or args.folder.exists():
        parser.error("Choose a new folder and archive name")
    binary = args.binary.resolve()
    subprocess.run([binary, "props", str(args.seed), args.folder], check=True)
    files = gallery(args.folder)
    if args.scenes:
        files.extend(scenes(args.folder, binary, args.seed))
    with ZipFile(archive, "x") as out:
        for name in files:
            out.writestr(ZipInfo(name), (args.folder / name).read_bytes(), ZIP_DEFLATED)


if __name__ == "__main__":
    main()
