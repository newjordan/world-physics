"""Build a Blender Asset Browser library from an unpacked world kit.

Run in a fresh background process with Blender's Python API and no file open.
See docs/BLENDER.md for invocations using Blender or the bpy module.
"""

import argparse
import json
import os
import shutil
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

import bpy
from mathutils import Vector

ROOT = Path(__file__).resolve().parents[1]
CATALOGS = {
    "Orbit": "608d2deb-0ab3-4796-bfa1-dadd55e2152b",
    "Smooth": "200b5012-1c30-4717-b45f-91ec721e5380",
    "Stepped": "ccea0137-5ab7-4555-928c-48bdfe81628c",
    "Props": "8ba6ac0d-179d-44ac-a7c7-0be629ae1eb0",
}


def read(path):
    return json.loads(path.read_bytes())


def assets(root, kit):
    # Orbit uses unit radius. All other imports already have metre scale.
    globe = read(root / "planet/planet.json")
    x, y, z = globe["realm"]["glb_centre"]
    for key in ("planet", "cutaway"):
        direction = (x, -z, y) if key == "planet" else (1, -1, 0.77)
        yield (
            key.capitalize(),
            "Orbit",
            kit[key],
            direction,
            {"radius_m": globe["radius_m"]},
        )
    for site in kit["sites"]:
        for view in ("smooth", "stepped"):
            title = site["id"].replace("_", " ").title() + " · " + view.title()
            yield (
                title,
                view.title(),
                site[view],
                (1, -1, 1.05),
                {
                    "cell": site["cell"],
                    "width_m": site["width_m"],
                    "block_m": site["step_m"],
                    "prop_count": site["instance_count"],
                },
            )
    for model in read(root / kit["props"])["models"]:
        yield (
            model["name"].title(),
            "Props",
            f"props/models/{model['id']}.glb",
            (1, -1, 0.6),
            {"block_m": model["step_m"], "model_id": model["id"]},
        )


def studio(scene, asset, direction):
    # The camera and key light live outside the asset collection.
    sun = bpy.data.lights.new("Daylight", "SUN")
    sun.energy = 2.55
    sun.angle = 0.085
    lamp = bpy.data.objects.new("Daylight", sun)
    scene.collection.objects.link(lamp)
    cam = bpy.data.cameras.new("Overview")
    cam.type = "ORTHO"
    camera = bpy.data.objects.new("Overview", cam)
    scene.collection.objects.link(camera)
    scene.camera = camera
    axis = Vector(direction).normalized()
    view = (-axis).to_track_quat("-Z", "Y")
    camera.rotation_euler = view.to_euler()
    ray = view @ Vector((-0.68, 0.82, 1.0))
    lamp.rotation_euler = (-ray).to_track_quat("-Z", "Y").to_euler()
    inverse = view.inverted()
    corners = [
        inverse @ (obj.matrix_world @ Vector(c))
        for obj in asset.all_objects
        if obj.type == "MESH"
        for c in obj.bound_box
    ]
    low = Vector(min(p[i] for p in corners) for i in range(3))
    high = Vector(max(p[i] for p in corners) for i in range(3))
    mid = view @ ((high + low) * 0.5)
    span = max(high.x - low.x, high.y - low.y)
    if span <= 0:
        raise ValueError(f"Empty mesh for {asset.name}")
    cam.ortho_scale = 2.28 if asset.name in ("Planet", "Cutaway") else span * 1.13
    cam.clip_end = span * 10
    camera.location = mid + axis * span * 3
    lamp.location = mid + ray * span
    env = bpy.data.worlds.new("Sky")
    bg = env.node_tree.nodes.get("Background")
    bg.inputs["Color"].default_value = (0.78, 0.88, 1.0, 1.0)
    bg.inputs["Strength"].default_value = 0.55
    scene.world = env
    scene.render.engine = "CYCLES"
    scene.render.film_transparent = True
    scene.render.resolution_percentage = 100
    scene.render.image_settings.file_format = "PNG"
    scene.render.image_settings.color_mode = "RGBA"
    scene.view_settings.view_transform = "Standard"


def preview(scene, asset, index):
    scene.render.resolution_x = scene.render.resolution_y = 256
    scene.cycles.samples = 20
    scene.cycles.use_denoising = True
    scene.cycles.max_bounces = 2
    scene.render.threads_mode = "FIXED"
    scene.render.threads = min(6, os.cpu_count() or 1)
    scene.render.filepath = f"preview-{index}.png"
    bpy.ops.render.render(write_still=True, scene=scene.name)
    with bpy.context.temp_override(id=asset):
        result = bpy.ops.ed.lib_id_load_custom_preview(
            filepath=str(Path(scene.render.filepath).resolve())
        )
    if result != {"FINISHED"} or tuple(asset.preview.image_size) != (256, 256):
        raise ValueError(f"Missing preview for {asset.name}")
    scene.render.filepath = "//renders/"
    scene.render.resolution_x = scene.render.resolution_y = 1280
    scene.render.threads_mode = "AUTO"
    scene.cycles.samples = 32
    scene.cycles.max_bounces = 6


def gallery(kit, groups, output):
    """Render the asset index using the library's own collection instances."""
    scene = bpy.data.scenes.new("Collection Guide")
    bpy.context.window.scene = scene
    scene.render.engine = "CYCLES"
    scene.cycles.samples = 24
    scene.cycles.max_bounces = 3
    scene.cycles.use_denoising = True
    scene.view_settings.view_transform = "Standard"
    scene.world = bpy.data.scenes["Planet"].world
    scene.render.resolution_percentage = 100
    width = 1680
    rows = []
    for globe, terrain in zip(groups["Orbit"], ("Smooth", "Stepped")):
        assets = [globe, *groups[terrain]]
        rows.extend(assets[i : i + 6] for i in range(0, len(assets), 6))
    height = 323 + len(rows) * 284
    scene.render.resolution_x, scene.render.resolution_y = width, height

    def place(name, data, x, y, z):
        obj = bpy.data.objects.new(name, data)
        scene.collection.objects.link(obj)
        obj.location = (x, y, z)
        return obj

    cam = bpy.data.cameras.new("Sheet")
    cam.type, cam.clip_end = "ORTHO", 4000
    cam.ortho_scale = max(width, height)
    scene.camera = place("Sheet", cam, width / 2, height / 2, 1600)
    light = bpy.data.lights.new("Studio", "SUN")
    light.energy, light.angle = 2.3, 0.09
    sun = place("Studio", light, 0, 0, 900)
    sun.rotation_euler = Vector((0.44, -0.6, -1)).to_track_quat("-Z", "Y").to_euler()

    def ink(name, rgb):
        mat = bpy.data.materials.new(name)
        mat.diffuse_color = (*rgb, 1)
        nodes = mat.node_tree.nodes
        emission = nodes.new("ShaderNodeEmission")
        emission.inputs["Color"].default_value = (*rgb, 1)
        mat.node_tree.links.new(
            emission.outputs[0], nodes["Material Output"].inputs["Surface"]
        )
        mat.cycles.emission_sampling = "NONE"
        return mat

    white = ink("Ivory", (0.87, 0.93, 0.94))
    accent = ink("Sea glass", (0.31, 0.81, 0.7))
    back = bpy.data.meshes.new("Paper")
    back.from_pydata(
        [
            (-2, -2, 0),
            (width + 2, -2, 0),
            (width + 2, height + 2, 0),
            (-2, height + 2, 0),
        ],
        [],
        [(0, 1, 2, 3)],
    )
    back.materials.append(ink("Ink", (0.006, 0.016, 0.025)))
    panel = place("Paper", back, 0, 0, -400)
    panel.visible_diffuse = panel.visible_glossy = False

    def label(body, x, y, size, align="CENTER", material=white, limit=None):
        font = bpy.data.curves.new(body, "FONT")
        font.body, font.size, font.align_x = body, size, align
        font.materials.append(material)
        tag = place(body, font, x, y, 400)
        tag.visible_shadow = False
        if limit:
            bpy.context.view_layer.update()
            if tag.dimensions.x > limit:
                font.size *= limit / tag.dimensions.x

    count = sum(map(len, groups.values()))
    label(f"World {kit['seed']}", 42, height - 69, 54, "LEFT")
    label(
        f"BLENDER ASSET LIBRARY     /     {count} COLLECTIONS",
        width - 42,
        height - 61,
        23,
        "RIGHT",
        accent,
    )
    for r, row in enumerate([*rows, groups["Props"]]):
        small = r == len(rows)
        pitch = 134 if small else 268
        y = height - 224 - r * 284 + (40 if small else 0)
        for i, asset in enumerate(row):
            x = width / 2 + (i - (len(row) - 1) / 2) * pitch
            camera = bpy.data.scenes[asset.name].camera
            scale = (130 if small else 242) / camera.data.ortho_scale
            rot = camera.rotation_euler.to_quaternion().inverted()
            model = place(asset.name, None, x, y, 0)
            model.instance_type = "COLLECTION"
            model.instance_collection = asset
            model.rotation_euler = rot.to_euler()
            model.scale = (scale,) * 3
            centre = rot @ camera.location
            model.location.x -= centre.x * scale
            model.location.y -= centre.y * scale
            label(
                asset.name,
                x,
                y - (91 if small else 135),
                17 if small else 21,
                limit=pitch - 10,
            )
    scene.render.filepath = (output / "guide.png").as_posix()
    bpy.ops.render.render(write_still=True, scene=scene.name)
    scene.render.filepath = "//renders/"


def build(root, output):
    kit = read(root / "catalog.json")
    if kit["format"] != "world-physics-kit-1" or not kit["sites"]:
        raise ValueError("Expected an unpacked World Physics world kit")
    if not bpy.app.background or bpy.data.filepath or bpy.data.is_dirty:
        raise ValueError(
            "Start Blender in a fresh background process with no file open"
        )
    bpy.ops.wm.read_factory_settings(use_empty=True)
    groups = {name: [] for name in CATALOGS}
    for i, (label, group, path, direction, properties) in enumerate(assets(root, kit)):
        model = (root / path).resolve()
        if (
            not model.is_relative_to(root)
            or model.suffix != ".glb"
            or not model.is_file()
        ):
            raise ValueError(f"Missing GLB in kit for {label}")
        scene = bpy.data.scenes.new(label) if i else bpy.context.scene
        scene.name = label
        bpy.context.window.scene = scene
        collection = bpy.data.collections.new(label)
        scene.collection.children.link(collection)
        layer = bpy.context.view_layer.layer_collection
        bpy.context.view_layer.active_layer_collection = layer.children[collection.name]
        result = bpy.ops.import_scene.gltf(
            filepath=str(model), import_pack_images=True, merge_vertices=False
        )
        if result != {"FINISHED"} or not collection.all_objects:
            raise ValueError(f"Import failed for {label}")
        bpy.context.view_layer.update()
        bpy.ops.object.select_all(action="DESELECT")
        bpy.context.view_layer.objects.active = None
        collection.asset_mark()
        entry = collection.asset_data
        entry.author = "World Physics contributors"
        entry.license = "MIT"
        entry.copyright = "2026 angelX contributors and World Physics contributors"
        entry.catalog_id = CATALOGS[group]
        entry.tags.new("World Physics")
        entry.tags.new(group)
        entry.description = f"World {kit['seed']} · {label} · " + (
            "Unit sea radius" if group == "Orbit" else "One Blender unit per metre"
        )
        collection["source_glb"] = path
        collection["world_seed"] = str(kit["seed"])
        for key, value in properties.items():
            collection[key] = value
        studio(scene, collection, direction)
        preview(scene, collection, i)
        groups[group].append(collection)
        print(f"Added {label} ({len(collection.all_objects)} objects)", flush=True)
    gallery(kit, groups, output)
    bpy.context.window.scene = bpy.data.scenes[groups["Smooth"][0].name]
    for screen in bpy.data.screens:
        for area in screen.areas:
            for space in area.spaces:
                if space.type == "VIEW_3D":
                    space.clip_end = 100000
                    space.shading.color_type = "VERTEX"
                    space.region_3d.view_perspective = "CAMERA"
                    space.overlay.show_overlays = False
                if space.type == "FILE_BROWSER" and space.params:
                    space.params.directory = b"."
    for img in bpy.data.images:
        if img.type != "RENDER_RESULT" and not img.packed_file:
            raise ValueError(f"External image dependency {img.name}")
    for source, name in (
        (root / "LICENSE", "LICENSE"),
        (ROOT / "docs/BLENDER.md", "README.md"),
    ):
        shutil.copyfile(source, output / name)
        note = bpy.data.texts.new(name)
        note.write(source.read_text(encoding="utf-8"))
        note.use_fake_user = True
    lines = [
        "VERSION 1",
        *(f"{uid}:{group}:{group}" for group, uid in CATALOGS.items()),
    ]
    (output / "blender_assets.cats.txt").write_text(
        "\n".join(lines) + "\n", encoding="utf-8"
    )
    bpy.ops.wm.save_as_mainfile(filepath=str(output / "world.blend"), compress=False)


def main(argv):
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("kit", type=Path, help="Unpacked model ZIP or full project")
    cli.add_argument("folder", type=Path, help="New asset library folder")
    args = cli.parse_args(argv)
    dest = args.folder.resolve()
    archive = dest.with_name(dest.name + ".zip")
    if dest.exists() or archive.exists():
        cli.error("Use a new folder and ZIP name")
    root = args.kit.resolve()
    dest.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=dest.parent) as stage:
        start = Path.cwd()
        try:
            os.chdir(stage)
            output = Path("library")
            output.mkdir()
            build(root, output)
            with ZipFile("assets.zip", "x") as z:
                for p in sorted(output.iterdir()):
                    z.writestr(ZipInfo(p.name), p.read_bytes(), ZIP_DEFLATED)
            output.rename(dest)
            Path("assets.zip").rename(archive)
        finally:
            os.chdir(start)


if __name__ == "__main__":
    main(sys.argv[sys.argv.index("--") + 1 :] if "--" in sys.argv else sys.argv[1:])
