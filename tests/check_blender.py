"""Check a standalone World Physics library in Blender background mode."""

import json
import math
import sys
from collections import Counter
from pathlib import Path
from uuid import UUID

import bpy
from mathutils import Vector


def check_placements(assets, kit):
    """Verify the imported Z-up scene against the generator's Y-up transforms."""
    catalog = json.loads((kit / "catalog.json").read_bytes())
    sources = {a["source_glb"]: a for a in assets.values()}
    models = json.loads((kit / catalog["props"]).read_bytes())["models"]
    paths = {catalog["planet"], catalog["cutaway"]}
    paths.update(f"props/models/{m['id']}.glb" for m in models)
    paths.update(site[k] for site in catalog["sites"] for k in ("smooth", "stepped"))
    assert paths == set(sources)
    assert all(a["world_seed"] == str(catalog["seed"]) for a in assets.values())
    count = 0
    for site in catalog["sites"]:
        rows = json.loads((kit / site["placements"]).read_bytes())["instances"]
        assert len(rows) == site["instance_count"]
        for view, height in [("smooth", "smooth_y"), ("stepped", "voxel_y")]:
            asset = sources[site[view]]
            assert list(asset["cell"]) == site["cell"]
            bpy.context.window.scene = bpy.data.scenes[asset.name]
            bpy.context.view_layer.update()
            expected = {f"{p['model']}_{i}": p for i, p in enumerate(rows)}
            shared = {}
            for obj in asset.all_objects:
                if not obj.parent:
                    continue
                # Identical names in different scenes get .001, .002, etc.
                p = expected.pop(obj.name.partition(".")[0])
                assert shared.setdefault(p["model"], obj.data) == obj.data
                pos, rot, scale = obj.matrix_world.decompose()
                target = Vector((p["x"], -p["z"], p[height]))
                angle = p["yaw_radians"]
                east = Vector((math.cos(angle), math.sin(angle), 0))
                up = Vector((0, 0, 1))
                assert (pos - target).length < 0.001, (
                    asset.name,
                    obj.name,
                    pos,
                    target,
                )
                assert (rot @ Vector((1, 0, 0)) - east).length < 1e-5, obj.name
                assert (rot @ up - up).length < 1e-5, obj.name
                assert all(abs(s - p["scale"]) < 1e-5 for s in scale), obj.name
                count += 1
            assert not expected, asset.name
    print(f"Verified {count} Blender transforms against the world kit.")


def check(folder, kit=None):
    path = str(folder / "world.blend")
    if not bpy.app.background or bpy.data.filepath or bpy.data.is_dirty:
        raise ValueError("Run in a fresh background process")
    catalogs = {}
    for line in (folder / "blender_assets.cats.txt").read_text().splitlines():
        if line and not line.startswith(("#", "VERSION")):
            uid, group, name = line.split(":")
            assert str(UUID(uid)) == uid and group == name
            catalogs[uid] = group
    assert set(catalogs.values()) == {"Orbit", "Smooth", "Stepped", "Props"}
    assert (folder / "guide.png").read_bytes().startswith(b"\x89PNG\r\n\x1a\n")
    bpy.ops.wm.open_mainfile(filepath=path, load_ui=False, use_scripts=False)
    assert not bpy.data.libraries
    for name in ("LICENSE", "README.md"):
        text = (folder / name).read_text(encoding="utf-8")
        assert bpy.data.texts[name].as_string().strip() == text.strip()
    images = [i for i in bpy.data.images if i.type == "IMAGE"]
    assert images and all(i.packed_file and min(i.size) > 0 for i in images)

    assets = {c.name: c for c in bpy.data.collections if c.asset_data}
    gallery = bpy.data.scenes["Collection Guide"]
    models = [
        o.instance_collection.name for o in gallery.objects if o.instance_collection
    ]
    assert sorted(models) == sorted(assets)
    assert len(bpy.data.scenes) == len(assets) + 1
    assert len({a["source_glb"] for a in assets.values()}) == len(assets)
    assert len({a["world_seed"] for a in assets.values()}) == 1
    groups = Counter()
    sites = {}
    for name, asset in assets.items():
        group = catalogs[asset.asset_data.catalog_id]
        groups[group] += 1
        assert asset.asset_data.license == "MIT"
        assert "angelX" in asset.asset_data.copyright
        assert asset.preview.is_image_custom
        assert tuple(asset.preview.image_size) == (256, 256)
        assert len(set(asset.preview.image_pixels[:])) > 64
        scene = bpy.data.scenes[name]
        assert scene.camera and asset.name in scene.collection.children
        assert any(obj.type == "LIGHT" for obj in scene.objects)
        objects = list(asset.all_objects)
        assert objects and all(obj.type in ("MESH", "EMPTY") for obj in objects)
        meshes = {obj.data for obj in objects if obj.type == "MESH"}
        assert meshes and all(len(m.polygons) and len(m.materials) for m in meshes)
        if group in ("Props", "Smooth") or name == "Cutaway":
            assert all(m.color_attributes for m in meshes)
        if group in ("Smooth", "Stepped"):
            props = [obj for obj in objects if obj.parent]
            assert len(props) == asset["prop_count"]
            assert all(obj.parent.name.startswith("Habitat") for obj in props)
            assert len({obj.data for obj in props}) <= 12
            ground = next(
                obj for obj in objects if obj.name.startswith(("Ground", "Terrain"))
            )
            assert abs(ground.dimensions.x - asset["width_m"]) < 0.01
            key = name.rsplit(" · ", 1)[0]
            sites.setdefault(key, {})[group] = (tuple(asset["cell"]), len(props))
    assert groups["Orbit"] == 2 and groups["Props"] == 12
    assert sites and all(site["Smooth"] == site["Stepped"] for site in sites.values())

    if kit is not None:
        check_placements(assets, kit)

    # Ask Blender's library reader for assets, then append one into a blank scene.
    sample = next(iter(sites)) + " · Smooth"
    total = len(assets)
    bpy.ops.wm.read_factory_settings(use_empty=True)
    with bpy.data.libraries.load(path, link=False, assets_only=True) as (src, dst):
        assert sorted(src.collections) == sorted(assets)
        dst.collections = [sample]
    bpy.context.scene.collection.children.link(dst.collections[0])
    # Blender retains an origin record even for appended, local data.
    assert not dst.collections[0].library and bpy.context.scene.objects
    for obj in bpy.context.scene.objects:
        assert not obj.library
        if obj.data:
            assert not obj.data.library and all(
                not m.library for m in obj.data.materials
            )
    assert not any(o.type in ("LIGHT", "CAMERA") for o in bpy.context.scene.objects)
    print(
        f"Verified {total} Blender assets and {len(sites)} site pairs. Appended {sample}."
    )


if __name__ == "__main__":
    args = sys.argv[sys.argv.index("--") + 1 :] if "--" in sys.argv else sys.argv[1:]
    if len(args) not in (1, 2):
        raise SystemExit(
            "Supply a Blender library folder and optionally its source kit"
        )
    check(*(Path(arg).resolve() for arg in args))
