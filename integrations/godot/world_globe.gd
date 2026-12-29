class_name WorldGlobe
extends Node3D
## A GLB planet with sea radius 1 and north along +Y. All directions are
## local. Use global_transform * (direction * radius) for a world-space pin.

var info: Dictionary
var planet: Node3D
var cutaway: Node3D
var show_interior := false:
	set(value):
		show_interior = value
		if planet and cutaway:
			planet.visible = not value
			cutaway.visible = value


func load_planet(directory: String) -> Error:
	var path := directory.path_join("planet.json")
	if not FileAccess.file_exists(path):
		return ERR_FILE_NOT_FOUND
	var data = JSON.parse_string(FileAccess.get_file_as_string(path))
	if not data is Dictionary or data.get("format") != "world-physics-planet-1":
		return ERR_FILE_UNRECOGNIZED
	if not data.get("realm") is Dictionary or data.get("radius_m", 0) <= 0:
		return ERR_INVALID_DATA
	for key in ["glb_centre", "glb_east", "glb_north"]:
		var axis = data.realm.get(key)
		if not axis is Array or axis.size() != 3:
			return ERR_INVALID_DATA
		for component in axis:
			if typeof(component) not in [TYPE_INT, TYPE_FLOAT]:
				return ERR_INVALID_DATA
	for key in ["width_m", "height_m"]:
		if data.realm.get(key, 0) <= 0:
			return ERR_INVALID_DATA
	var parts: Array[PackedScene] = []
	for name_glb in ["planet.glb", "cutaway.glb"]:
		var file := directory.path_join(name_glb)
		if not ResourceLoader.exists(file):
			return ERR_FILE_NOT_FOUND
		var scene := load(file) as PackedScene
		if not scene:
			return ERR_CANT_OPEN
		parts.append(scene)
	if planet:
		for node in [planet, cutaway]:
			remove_child(node)
			node.queue_free()
	info = data
	planet = parts[0].instantiate()
	cutaway = parts[1].instantiate()
	add_child(planet)
	add_child(cutaway)
	show_interior = false
	return OK


func _axis(key: String) -> Vector3:
	var v: Array = info.realm[key]
	return Vector3(v[0], v[1], v[2])


## East and south metres from the northwest corner of the detailed map.
## Use terrain.map_position(point) and pass its X and Z components.
func direction_at(east_south: Vector2) -> Vector3:
	if info.is_empty():
		return Vector3.ZERO
	var r: Dictionary = info.realm
	if not Rect2(0, 0, r.width_m, r.height_m).has_point(east_south):
		return Vector3.ZERO
	var east: float = east_south.x - 0.5 * r.width_m
	var north: float = 0.5 * r.height_m - east_south.y
	var centre := _axis("glb_centre")
	var distance := Vector2(east, north).length()
	if is_zero_approx(distance):
		return centre
	var arc: float = distance / info.radius_m
	var across := _axis("glb_east") * east + _axis("glb_north") * north
	return (centre * cos(arc) + across * (sin(arc) / distance)).normalized()
