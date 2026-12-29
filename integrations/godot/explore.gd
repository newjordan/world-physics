extends Node3D
## Demo controls are kept separate from the reusable terrain loader.

signal site_loaded

## Override the initial tile when entering from a planet map.
var start_directory := "res://tiles/bluewater_cove"

@onready var terrain: WorldTerrain = $Terrain
@onready var camera: Camera3D = $Camera
@onready var walker: CharacterBody3D = $Walker
@onready var hud = $Overlay/Survey
@onready var light: DirectionalLight3D = $Sun

var directories := PackedStringArray()
var current := -1
var mode := "orbit"
var focus := Vector3.ZERO
var probe := Vector3.ZERO
var distance := 0.0
var yaw := 0.0
var pitch := 0.0
var dragging := false
var travel := 0.0
var pending_click := Vector2.INF
var pending_drop := false
var probe_dirty := false


func _ready() -> void:
	hud.action.connect(command)
	for folder in DirAccess.get_directories_at("res://tiles"):
		var path := "res://tiles".path_join(folder)
		if FileAccess.file_exists(path.path_join("tile.json")):
			directories.append(path)
	directories.sort()
	if directories.is_empty():
		hud.show_message("Add a generated landscape to the tiles folder and reimport the project.\nThe starter guide includes a one-command example. The release ZIP includes four landscapes.")
		return
	var first := directories.find(start_directory)
	open_site(maxi(first, 0))


func open_site(index: int, voxel := false) -> void:
	var directory := directories[index]
	var error := terrain.load_tile(directory, voxel)
	if error != OK:
		hud.show_message("Cannot open %s (%s).\nCheck the tile files and let Godot finish importing the GLBs." % [directory, error_string(error)])
		return
	current = index
	probe = Vector3.ZERO
	probe_dirty = true
	pending_click = Vector2.INF
	reset_view()
	site_loaded.emit()


func reset_view() -> void:
	var box := terrain.bounds
	var floor_y := minf(box.position.y, 0.0)
	if box.position.y > terrain.width_m:
		floor_y = box.position.y - terrain.width_m * 0.16
	focus = Vector3(0, (box.end.y + floor_y) * 0.5 - terrain.width_m * 0.115, 0)
	distance = maxf(terrain.width_m * 2.12, (box.end.y - floor_y) * 2.0)
	yaw = PI * 0.25
	pitch = -0.64
	_set_mode("orbit")


func _status() -> void:
	var title := directories[current].get_file().capitalize()
	hud.update_site(terrain, title, directories.size(), mode)


func _set_mode(next: String) -> void:
	dragging = false
	walker.velocity = Vector3.ZERO
	var previous := mode
	mode = next
	pending_drop = mode == "walk"
	if mode == "orbit":
		Input.mouse_mode = Input.MOUSE_MODE_VISIBLE
		pitch = clampf(pitch, -1.49, -0.15)
		camera.near = maxf(0.1, terrain.width_m * 0.001)
		light.directional_shadow_max_distance = terrain.width_m * 3.5
		_orbit()
	else:
		Input.mouse_mode = Input.MOUSE_MODE_CAPTURED
		if mode == "fly" and previous == "orbit":
			camera.position = probe + Vector3.UP * terrain.width_m * 0.23
			pitch = -0.56
		camera.near = 0.1 if mode == "fly" else 0.04
		light.directional_shadow_max_distance = 1800.0 if mode == "fly" else 550.0
	camera.far = maxf(2000.0, terrain.width_m * 8.0)
	camera.fov = 43.0 if mode == "orbit" else 73.0
	_status()


func _orbit() -> void:
	camera.rotation = Vector3(pitch, yaw, 0)
	camera.position = focus + camera.basis.z * distance
	_update_marker()


func _update_marker() -> void:
	hud.heading = yaw
	if camera.is_position_behind(probe):
		hud.marker = Vector2(-1, -1)
	else:
		hud.marker = camera.unproject_position(probe)
	hud.queue_redraw()


func command(id: String) -> void:
	if current < 0:
		return
	match id:
		"prev", "next":
			var step := 1 if id == "next" else -1
			open_site(posmod(current + step, directories.size()), terrain.is_voxel)
		"voxel", "smooth":
			if (id == "voxel") == terrain.is_voxel or not terrain.has_surface:
				return
			var error := terrain.load_tile(directories[current], id == "voxel")
			if error != OK:
				hud.show_message("Cannot change terrain representation. Check the imported meshes.")
				return
			probe_dirty = true
			_set_mode("orbit")
			site_loaded.emit()
		"water":
			terrain.water_visible = not terrain.water_visible
			_status()
		"orbit", "fly", "walk":
			if id == "orbit" and mode != "orbit":
				reset_view()
			elif mode != id:
				_set_mode(id)


func _unhandled_input(event: InputEvent) -> void:
	if current < 0:
		return
	if event is InputEventKey and event.pressed and not event.echo:
		match event.keycode:
			KEY_ESCAPE: command("orbit")
			KEY_R: reset_view()
			KEY_V: command("smooth" if terrain.is_voxel else "voxel")
			KEY_M: command("water")
			KEY_F: command("fly")
			KEY_ENTER: command("walk")
			KEY_H: hud.visible = not hud.visible
			KEY_BRACKETLEFT: command("prev")
			KEY_BRACKETRIGHT: command("next")
			KEY_SPACE:
				if mode == "walk" and walker.is_on_floor():
					walker.velocity.y = 6
			_:
				var index: int = event.keycode - KEY_1
				if index >= 0 and index < mini(9, directories.size()):
					open_site(index, terrain.is_voxel)
	if event is InputEventMouseButton and mode == "orbit":
		if event.button_index == MOUSE_BUTTON_LEFT:
			if event.pressed:
				travel = 0.0
			elif dragging and travel < 5.0:
				pending_click = event.position
			dragging = event.pressed
		if event.pressed and event.button_index in [MOUSE_BUTTON_WHEEL_UP, MOUSE_BUTTON_WHEEL_DOWN]:
			var factor := 0.90 if event.button_index == MOUSE_BUTTON_WHEEL_UP else 1.0 / 0.90
			distance = clampf(distance * factor, terrain.width_m * 0.35, terrain.width_m * 4)
			_orbit()
	if event is InputEventMouseMotion and (mode != "orbit" or dragging):
		travel += event.relative.length()
		yaw -= event.relative.x * 0.004
		if mode == "orbit":
			pitch = clampf(pitch - event.relative.y * 0.004, -1.49, -0.10)
			_orbit()
		else:
			pitch = clampf(pitch - event.relative.y * 0.003, -1.53, 1.53)


func _ray(a: Vector3, b: Vector3) -> Dictionary:
	var query := PhysicsRayQueryParameters3D.create(a, b, terrain.ground_layer)
	return get_world_3d().direct_space_state.intersect_ray(query)


func _below(p: Vector3) -> Dictionary:
	var bounds := terrain.bounds
	return _ray(Vector3(p.x, bounds.end.y + 5, p.z), Vector3(p.x, bounds.position.y - 5, p.z))


func _pin(point: Vector3) -> void:
	var half := terrain.width_m / 2 - 0.01
	probe = point.clamp(Vector3(-half, -INF, -half), Vector3(half, INF, half))
	hud.sample(terrain, probe)
	_update_marker()


func _drop() -> void:
	# First try the selected point. If it's steep, under water or close to
	# the boundary, search a deterministic set of nearby dry landing sites.
	var best := Vector3.INF
	var score := -INF
	for i in 65:
		var r := terrain.width_m * 0.012 * i
		var a := i * 2.4
		var p := probe + Vector3(cos(a), 0, sin(a)) * r
		if maxf(absf(p.x), absf(p.z)) > terrain.width_m * 0.485:
			continue
		var hit := _below(p)
		if hit.is_empty() or hit.normal.y < 0.72:
			continue
		var core := terrain.core_at(hit.position)
		var top := core.size() - 1
		while top >= 0 and core[top] == 0:
			top -= 1
		var wet := top >= 0 and core[top] in [1, 2]
		var rank: float = hit.normal.y - 0.004 * i - (2.0 if wet else 0.0)
		if rank > score:
			score = rank
			best = hit.position
		if i == 0 and not wet:
			break
	if best == Vector3.INF:
		reset_view()
		return
	if score < 0:
		terrain.water_visible = false
		_status()
	walker.position = best + Vector3.UP * 0.6
	walker.velocity = Vector3.ZERO
	yaw = atan2(best.x, best.z)
	pitch = -0.15


func _physics_process(delta: float) -> void:
	if current < 0:
		return
	if probe_dirty:
		probe_dirty = false
		var hit := _below(probe)
		_pin(terrain.bounds.get_center() if hit.is_empty() else hit.position)
	if mode == "orbit":
		if dragging and not Input.is_mouse_button_pressed(MOUSE_BUTTON_LEFT):
			dragging = false
		if pending_click != Vector2.INF:
			var origin := camera.project_ray_origin(pending_click)
			var dir := camera.project_ray_normal(pending_click)
			pending_click = Vector2.INF
			var hit := _ray(origin, origin + dir * camera.far)
			if not hit.is_empty():
				_pin(hit.position)
		return
	if pending_drop:
		pending_drop = false
		_drop()
		if mode != "walk":
			return
	camera.rotation = Vector3(pitch, yaw, 0)
	var axis := Vector3(
		int(Input.is_physical_key_pressed(KEY_D)) - int(Input.is_physical_key_pressed(KEY_A)),
		0, int(Input.is_physical_key_pressed(KEY_S)) - int(Input.is_physical_key_pressed(KEY_W)))
	var fast := Input.is_key_pressed(KEY_SHIFT)
	if mode == "fly":
		axis.y = int(Input.is_physical_key_pressed(KEY_E)) - int(Input.is_physical_key_pressed(KEY_Q))
		var speed := terrain.width_m * (0.36 if fast else 0.09)
		camera.position += camera.basis * axis.normalized() * speed * delta
		var limit := terrain.width_m * 0.499
		camera.position.x = clampf(camera.position.x, -limit, limit)
		camera.position.z = clampf(camera.position.z, -limit, limit)
		var hit := _below(camera.position)
		if not hit.is_empty():
			camera.position.y = clampf(camera.position.y, hit.position.y + 1.8, terrain.bounds.end.y + terrain.width_m)
			_pin(hit.position)
	else:
		var speed := 18.0 if fast else 6.0
		var motion := Basis(Vector3.UP, yaw) * axis.normalized() * speed
		walker.velocity = Vector3(motion.x, walker.velocity.y - 18.0 * delta, motion.z)
		walker.move_and_slide()
		if walker.position.y < terrain.bounds.position.y - 10 or maxf(absf(walker.position.x), absf(walker.position.z)) >= terrain.width_m * 0.5:
			reset_view()
			return
		camera.position = walker.position + Vector3.UP * 1.65
		var hit := _below(walker.position)
		if not hit.is_empty():
			_pin(hit.position)


func _notification(what: int) -> void:
	if what == NOTIFICATION_APPLICATION_FOCUS_OUT and mode != "orbit":
		reset_view()
