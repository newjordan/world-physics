class_name WorldHabitat
extends Node3D
## Attach as a child of WorldTerrain. Each species shares one mesh and one
## MultiMeshInstance3D. The placements never change terrain or collision.

var count := 0
var _parts: Array[MultiMeshInstance3D] = []


func _mesh(path: String) -> Mesh:
	if not ResourceLoader.exists(path):
		return null
	var scene := load(path) as PackedScene
	if scene == null:
		return null
	var root := scene.instantiate()
	var part := root as MeshInstance3D
	if not part:
		var children := root.find_children("*", "MeshInstance3D", true, false)
		if children.size() == 1:
			part = children[0] as MeshInstance3D
	var result := part.mesh if part else null
	root.free()
	return result


## The same local transform can place an individual prop, character obstacle
## or custom replacement at a validated placement without GPU readback.
static func placement_transform(p: Dictionary, voxels: bool) -> Transform3D:
	var basis_y := Basis(Vector3.UP, p.yaw_radians).scaled(Vector3.ONE * p.scale)
	return Transform3D(basis_y, Vector3(p.x, p.voxel_y if voxels else p.smooth_y, p.z))


## Load a matching set of root positions. Call again after switching the
## terrain representation. Invalid input leaves the current layer intact.
func populate(terrain: WorldTerrain, library := "res://props") -> Error:
	var path := terrain.tile_directory.path_join("placements.json")
	var catalog := library.path_join("models.json")
	if not FileAccess.file_exists(path) or not FileAccess.file_exists(catalog):
		return ERR_FILE_NOT_FOUND
	var layer = JSON.parse_string(FileAccess.get_file_as_string(path))
	var kit = JSON.parse_string(FileAccess.get_file_as_string(catalog))
	if not layer is Dictionary or layer.get("format") != "world-physics-habitat-1":
		return ERR_FILE_UNRECOGNIZED
	if not kit is Dictionary or kit.get("format") != "world-physics-props-1":
		return ERR_FILE_UNRECOGNIZED
	var t := terrain.metadata
	if layer.get("seal") != t.get("seal") or layer.get("world_seed") != t.get("seed") \
			or layer.get("side") != terrain.side or layer.get("step_m") != terrain.step_m \
			or layer.get("origin_m") != t.get("origin_m") or layer.get("prop_seed") != kit.get("seed"):
		return ERR_INVALID_DATA
	if not kit.get("models") is Array or not layer.get("instances") is Array:
		return ERR_INVALID_DATA
	var groups := {}
	for entry in kit.models:
		if not entry is Dictionary or not entry.get("id") is String or not entry.id.is_valid_identifier():
			return ERR_INVALID_DATA
		groups[entry.id] = []
	for p in layer.instances:
		if not p is Dictionary or not groups.has(p.get("model")):
			return ERR_INVALID_DATA
		var height := "voxel_y" if terrain.is_voxel else "smooth_y"
		for field in ["x", "z", height, "scale", "yaw_radians"]:
			if typeof(p.get(field)) not in [TYPE_INT, TYPE_FLOAT] or not is_finite(p[field]):
				return ERR_INVALID_DATA
		if p.scale <= 0 or maxf(absf(p.x), absf(p.z)) >= terrain.width_m * 0.5:
			return ERR_INVALID_DATA
		groups[p.model].append(placement_transform(p, terrain.is_voxel))
	var batches := {}
	for id in groups:
		var transforms: Array = groups[id]
		if transforms.is_empty():
			continue
		var mesh := _mesh(library.path_join("models/%s.glb" % id))
		if not mesh:
			return ERR_CANT_OPEN
		var batch := MultiMesh.new()
		batch.transform_format = MultiMesh.TRANSFORM_3D
		batch.mesh = mesh
		batch.instance_count = transforms.size()
		for i in transforms.size():
			batch.set_instance_transform(i, transforms[i])
		batches[id] = batch

	clear_layer()
	for id in batches:
		var part := MultiMeshInstance3D.new()
		part.name = id
		part.multimesh = batches[id]
		add_child(part)
		_parts.append(part)
	count = layer.instances.size()
	return OK


func clear_layer() -> void:
	for part in _parts:
		if is_instance_valid(part) and part.get_parent() == self:
			remove_child(part)
			part.queue_free()
	_parts.clear()
	count = 0
