extends SceneTree
## Test the actual atlas scene, batched model transforms and return journeys.
## Run check.gd too for the terrain ray and ground-contact checks.

var journey
var failures := 0
var checked := 0


func _initialize() -> void:
	call_deferred("_run")


func _check(ok: bool, description: String) -> void:
	if not ok:
		if failures < 10:
			printerr("FAIL ", description)
		failures += 1


func _settle() -> void:
	await physics_frame
	await physics_frame


func _batches() -> void:
	var tile: WorldTerrain = journey.app.terrain
	var layer: WorldHabitat = journey.habitat
	var path := tile.tile_directory.path_join("placements.json")
	var entries: Array = JSON.parse_string(FileAccess.get_file_as_string(path)).instances
	var counts := {}
	_check(entries.size() == layer.count, "instance count")
	for p in entries:
		var part := layer.get_node_or_null(p.model) as MultiMeshInstance3D
		_check(part != null and part.multimesh.mesh != null, "missing batch")
		if not part:
			continue
		var i: int = counts.get(p.model, 0)
		var t := WorldHabitat.placement_transform(p, tile.is_voxel)
		# Headless Godot uses a dummy renderer that returns identity for
		# every instance. Also verify the uploaded data with a renderer.
		if DisplayServer.get_name() != "headless":
			var uploaded := part.multimesh.get_instance_transform(i)
			_check(t.is_equal_approx(uploaded), "uploaded transform")
		var expected := Vector3(p.x, p.voxel_y if tile.is_voxel else p.smooth_y, p.z)
		_check(t.origin.distance_to(expected) < 0.001, "instance root")
		_check(absf(t.basis.x.length() - p.scale) < 0.0001, "scale")
		var facing := Vector3(sin(p.yaw_radians), 0, cos(p.yaw_radians))
		_check(t.basis.z.normalized().distance_to(facing) < 0.0001, "spin")
		var h := tile.ground_height(Vector2(t.origin.x, t.origin.z))
		if tile.is_voxel:
			_check(absf(h - t.origin.y) < 0.001, "block contact")
		else:
			_check(h >= t.origin.y - 0.001 and h - t.origin.y < tile.step_m, "smooth contact")
		counts[p.model] = i + 1
		checked += 1
	_check(layer.get_child_count() == counts.size(), "one batch per distinct mesh")
	for model in counts:
		_check(layer.get_node(model).multimesh.instance_count == counts[model], "batch size")
	var before := layer.count
	_check(layer.populate(tile, "res://missing") == ERR_FILE_NOT_FOUND, "missing library")
	_check(layer.count == before, "failed load changed the layer")
	print(tile.tile_directory, " / ", layer.count, " roots in ", counts.size(), " batches")


func _sun() -> void:
	# An equatorial observer at equinox sees sunrise due east, the sun
	# directly overhead at noon and sunset due west.
	for i in 4:
		var d := WorldDaylight.sun_direction(0, 0, 0, i * 0.25)
		_check(d.distance_to([Vector3.DOWN, Vector3.RIGHT, Vector3.UP, Vector3.LEFT][i]) < 0.00001, "equatorial day")
	var tilt := deg_to_rad(23.5)
	var north := WorldDaylight.sun_direction(PI * 0.5, tilt, 0.25, 0)
	var south := WorldDaylight.sun_direction(PI * 0.5, tilt, 0.75, 0.5)
	_check(absf(north.y - sin(tilt)) < 0.00001 and absf(south.y + sin(tilt)) < 0.00001, "polar seasons")


func _run() -> void:
	_sun()
	journey = load("res://journey.tscn").instantiate()
	root.add_child(journey)
	await _settle()
	if not journey.problem.is_empty() or journey.sites.is_empty():
		printerr("No world. Import a populated world kit first.")
		quit(1)
		return
	print("Checking CPU placements" if DisplayServer.get_name() == "headless" else "Checking CPU placements and uploaded transforms")
	var globe: WorldGlobe = journey.globe
	var radius: float = globe.info.radius_m
	_check(globe.direction_at(Vector2.LEFT) == Vector3.ZERO, "map edge")
	_check(globe.load_planet("res://missing") == ERR_FILE_NOT_FOUND, "missing planet")
	journey.show_cutaway()
	_check(globe.cutaway.visible and not globe.planet.visible, "cutaway")
	var centre := globe.direction_at(Vector2(120000, 88000))
	var r: Dictionary = globe.info.realm
	_check(centre.distance_to(Vector3(r.glb_centre[0], r.glb_centre[1], r.glb_centre[2])) < 0.00001, "centre")
	for i in journey.sites.size():
		journey.select_site(i)
		_check(globe.planet.visible and not globe.cutaway.visible, "surface")
		var site: Dictionary = journey.sites[i]
		var pos := (Vector2(site.cell) + Vector2(0.5, 0.5)) * 1000
		var distance := pos.distance_to(Vector2(120000, 88000))
		var d := globe.direction_at(pos)
		_check(absf(d.angle_to(centre) * radius - distance) < 2.0, "regional projection")
		_check(journey.camera.basis.z.distance_to(d) < 0.00001, "centred globe")
		var hit: String = journey._hit(journey._pin(i))
		_check(hit.is_valid_int() and journey.sites[hit.to_int()].cell == site.cell, "pin")
		journey.land()
		await _settle()
		if not journey.app:
			printerr("No landscape at ", site.path)
			quit(1)
			return
		_check(journey.app.terrain.tile_directory == site.path, "landing directory")
		var clock: WorldDaylight = journey.daylight
		_check(absf(sin(clock.latitude) - d.y) < 0.00001, "local latitude")
		_check(clock.day_hours == globe.info.day_hours, "day length")
		clock.set_time(0.5)
		var midday := clock.sun.basis.z.y
		clock.set_time(1.0)
		_check(clock.phase == 0 and clock.sun.basis.z.y <= midday + 0.00001, "midnight")
		clock.playing = true
		clock._process(clock.day_hours * 0.25)
		clock.playing = false
		_check(absf(clock.phase - 0.25) < 0.00001, "clock rate")
		_batches()
		journey.app.hud.action.emit("scenery")
		_check(not journey.habitat.visible, "hide scenery")
		journey.app.command("voxel")
		await _settle()
		_check(journey.app.terrain.is_voxel and not journey.habitat.visible, "voxel mode")
		journey.app.hud.action.emit("scenery")
		_check(journey.habitat.visible, "restore scenery")
		_batches()
		journey.app.command("next")
		await _settle()
		_check(journey.selected == (i + 1) % journey.sites.size(), "next site")
		journey.app.command("fly")
		journey.app.hud.action.emit("planet")
		await _settle()
		_check(not journey.app and Input.mouse_mode == Input.MOUSE_MODE_VISIBLE, "return to map")
		_check(journey.sites[journey.selected].path == journey.sites[(i + 1) % journey.sites.size()].path, "return selection")
	print("World checks / ", journey.sites.size(), " sites / ", checked, " transforms / ", failures, " failures")
	quit(1 if failures else 0)
