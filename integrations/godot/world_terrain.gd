class_name WorldTerrain
extends Node3D
## Drop this script onto a Node3D to load an imported World Physics tile.
## All queries take coordinates local to this node. One unit is one metre.

@export_dir var tile_directory := ""
@export var prefer_voxels := false
@export var build_collision := true
@export var smooth_ground_material: Material
@export var smooth_water_material: Material
@export_flags_3d_physics var ground_layer := 1
@export var water_visible := true:
	set(value):
		water_visible = value
		_update_visibility()
@export var sides_visible := true:
	set(value):
		sides_visible = value
		_update_visibility()

var metadata: Dictionary
var blocks: PackedByteArray
var heights: PackedByteArray
var palette: Dictionary
var model: Node3D
var ground_body: StaticBody3D
var bounds: AABB
var side: int
var step_m: float
var width_m: float
var map_origin: Vector3
var has_surface: bool
var has_water: bool
var is_voxel: bool


func _ready() -> void:
	if not tile_directory.is_empty() and model == null:
		var result := load_tile(tile_directory, prefer_voxels)
		if result != OK:
			push_error("Cannot open terrain %s (%s)" % [tile_directory, error_string(result)])


## A failed change leaves the current terrain intact. An ordinary voxel export
## automatically falls back to the block mesh when there is no smooth mesh.
func load_tile(directory: String, voxels := false) -> Error:
	var manifest := directory.path_join("tile.json")
	var raw := directory.path_join("blocks.bin")
	if not FileAccess.file_exists(manifest) or not FileAccess.file_exists(raw):
		return ERR_FILE_NOT_FOUND
	var info = JSON.parse_string(FileAccess.get_file_as_string(manifest))
	if not info is Dictionary or info.get("format") != "world-physics-voxel-1":
		return ERR_FILE_UNRECOGNIZED
	if not info.get("requested_cell") is Array or info.requested_cell.size() != 2 or not info.has("seed"):
		return ERR_INVALID_DATA
	if info.get("axis") != ["east", "south", "up"] or info.get("type") != "u8":
		return ERR_INVALID_DATA
	var n := int(info.get("side", 0))
	var step := float(info.get("step_m", 0))
	if n < 16 or n > 192 or n % 2 or step < 1 or step > 100:
		return ERR_INVALID_DATA
	var origin = info.get("glb_origin_m")
	if not origin is Array or origin.size() != 3 or not info.get("palette") is Array:
		return ERR_INVALID_DATA
	for value in origin:
		if typeof(value) not in [TYPE_INT, TYPE_FLOAT]:
			return ERR_INVALID_DATA
	var data := FileAccess.get_file_as_bytes(raw)
	if data.size() != n * n * n:
		return ERR_FILE_CORRUPT
	var colors := {}
	for entry in info.palette:
		if not entry is Dictionary or not entry.has_all(["id", "name", "srgb"]):
			return ERR_INVALID_DATA
		if not entry.srgb is Array or entry.srgb.size() != 3:
			return ERR_INVALID_DATA
		colors[int(entry.id)] = entry
	var surface_path := directory.path_join("surface.glb")
	var smooth: bool = info.has("surface") and ResourceLoader.exists(surface_path)
	var raster := PackedByteArray()
	var raster_path := directory.path_join("height.r16")
	if smooth and FileAccess.file_exists(raster_path):
		if not info.surface is Dictionary or not info.surface.has_all(["side", "height_base_m", "height_range_m"]):
			return ERR_INVALID_DATA
		var count := 2 * n + 1
		raster = FileAccess.get_file_as_bytes(raster_path)
		if info.surface.side != count or raster.size() != 2 * count * count:
			return ERR_FILE_CORRUPT
	var use_blocks: bool = voxels or not smooth
	var path := directory.path_join("terrain.glb") if use_blocks else surface_path
	if not ResourceLoader.exists(path):
		return ERR_FILE_NOT_FOUND
	var scene := load(path) as PackedScene
	if scene == null:
		return ERR_CANT_OPEN
	var instance := scene.instantiate() as Node3D
	if instance == null:
		return ERR_INVALID_DATA
	var solid := instance.get_node_or_null("Terrain" if use_blocks else "Ground") as MeshInstance3D
	if solid == null or solid.mesh == null:
		instance.free()
		return ERR_INVALID_DATA

	if not use_blocks:
		solid.material_override = smooth_ground_material
		var lake := instance.get_node_or_null("Water") as MeshInstance3D
		if lake:
			lake.material_override = smooth_water_material

	# Keep collision on the actual rendered ground. The cut walls of the
	# smooth view and the decorative water are separate mesh instances.
	var body: StaticBody3D
	if build_collision:
		body = StaticBody3D.new()
		body.name = "GroundCollision"
		body.collision_layer = ground_layer
		var shape := CollisionShape3D.new()
		shape.shape = solid.mesh.create_trimesh_shape()
		body.add_child(shape)
		solid.add_child(body)
	# Thin banks and water must stay aligned when viewed from a distance.
	for mesh in instance.find_children("*", "MeshInstance3D", true, false):
		mesh.lod_bias = 128.0
	if model != null:
		remove_child(model)
		model.queue_free()
	model = instance
	add_child(model)
	ground_body = body
	bounds = solid.get_aabb()
	tile_directory = directory
	metadata = info
	blocks = data
	heights = raster
	palette = colors
	side = n
	step_m = step
	width_m = n * step
	map_origin = Vector3(origin[0], origin[2], origin[1])
	is_voxel = use_blocks
	has_surface = smooth
	has_water = model.has_node("Water")
	_update_visibility()
	return OK


func _update_visibility() -> void:
	if model == null:
		return
	for part in ["Water", "GroundSides", "WaterSides"]:
		var mesh := model.get_node_or_null(part) as Node3D
		if mesh != null:
			var wet: bool = part.begins_with("Water")
			var side_wall: bool = part.ends_with("Sides")
			mesh.visible = (not wet or water_visible) and (not side_wall or sides_visible)
			# A hidden lake should not leave its shadow over the exposed bed.
			if mesh is MeshInstance3D and wet:
				mesh.cast_shadow = GeometryInstance3D.SHADOW_CASTING_SETTING_OFF


## Convert local metres to the raw array's east, south, up indexing.
func block_at(point: Vector3) -> Vector3i:
	if side == 0:
		return Vector3i(-1, -1, -1)
	var half := width_m / 2.0
	return Vector3i(floori((point.x + half) / step_m),
			floori((point.z + half) / step_m), floori(point.y / step_m))


## Returns -1 outside this tile. Zero is air, 1 sea and 2 fresh water.
func material_id(index: Vector3i) -> int:
	if index.x < 0 or index.y < 0 or index.z < 0:
		return -1
	if index.x >= side or index.y >= side or index.z >= side:
		return -1
	return blocks[index.x + side * (index.y + side * index.z)]


## Map metres in Godot order (east, elevation above sea level, south).
func map_position(point: Vector3) -> Vector3:
	return point + map_origin


## Local ground elevation without a physics query. Uses the same triangle
## diagonal as surface.glb. An omitted height field or missing ground returns NAN.
func ground_height(xz: Vector2) -> float:
	if side == 0:
		return NAN
	var u := (xz + Vector2.ONE * width_m / 2.0) / step_m
	if u.x < 0 or u.y < 0 or u.x >= side or u.y >= side:
		return NAN
	if is_voxel:
		var offset := floori(u.x) + floori(u.y) * side
		for z in range(side - 1, -1, -1):
			if blocks[offset + side * side * z] > 2:
				return (z + 1) * step_m
		return NAN
	if heights.is_empty():
		return NAN
	u *= 2.0
	var row := 2 * side + 1
	var a := floori(u.x) + row * floori(u.y)
	var f := u - u.floor()
	var ne := float(heights.decode_u16((a + 1) * 2))
	var sw := float(heights.decode_u16((a + row) * 2))
	var value: float
	if f.x + f.y <= 1.0:
		var nw := float(heights.decode_u16(a * 2))
		value = nw + (ne - nw) * f.x + (sw - nw) * f.y
	else:
		var se := float(heights.decode_u16((a + row + 1) * 2))
		value = se + (sw - se) * (1 - f.x) + (ne - se) * (1 - f.y)
	var surface: Dictionary = metadata.surface
	return surface.height_base_m + value * surface.height_range_m / 65535.0 - map_origin.y


## Read all materials from the bottom up, including buried rock and voids.
func core_at(point: Vector3) -> PackedByteArray:
	var cell := block_at(point)
	cell.z = 0
	var core := PackedByteArray()
	if material_id(cell) < 0:
		return core
	for z in side:
		core.append(blocks[cell.x + side * (cell.y + side * z)])
	return core
