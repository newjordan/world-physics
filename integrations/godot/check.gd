extends SceneTree
## Run after the editor has imported meshes. No window or GPU required.

var failures := 0
var samples := 0
var app


func _initialize() -> void:
	call_deferred("_run")


func _check(ok: bool, label: String) -> void:
	if not ok:
		if failures < 10:
			printerr("FAIL ", label)
		failures += 1


func _physics() -> void:
	await physics_frame
	await physics_frame


func _verify_tile() -> void:
	var tile: WorldTerrain = app.terrain
	var n := tile.side
	var w := tile.width_m
	var origin: Array = tile.metadata.origin_m
	_check(tile.ground_body != null, "missing collision")
	_check(tile.get_child_count() == 1, "previous mesh retained")
	_check(tile.material_id(Vector3i(-1, 0, 0)) == -1, "west boundary")
	_check(tile.material_id(Vector3i(0, 0, n)) == -1, "upper boundary")
	_check(is_nan(tile.ground_height(Vector2(w * 0.5, 0))), "east boundary")
	_check(tile.map_position(Vector3(-w / 2, 0, -w / 2)) == Vector3(origin[0], origin[2], origin[1]), "origin")
	var worst := 0.0
	var tested := 0
	for y in 11:
		for x in 11:
			# Avoid edges and exact voxel boundaries. Both halves of each
			# raster quad and both north and south rows are exercised.
			var a := int((x + 0.11) * n / 11.0)
			var b := int((y + 0.37) * n / 11.0)
			var px := 0.17 if y % 2 else 0.45
			var p := Vector3(a + px, 0, b + 0.59) * tile.step_m - Vector3(w / 2, 0, w / 2)
			var core := tile.core_at(p)
			_check(core.size() == n, "wrong core length")
			for z in range(0, n, 7):
				p.y = (z + 0.5) * tile.step_m
				_check(tile.block_at(p) == Vector3i(a, b, z), "block axes")
				_check(core[z] == tile.blocks[a + n * (b + n * z)], "core stride")
				_check(tile.palette.has(core[z]), "unknown material")
			var hit: Dictionary = app._below(p)
			var h := tile.ground_height(Vector2(p.x, p.z))
			if is_nan(h):
				_check(hit.is_empty(), "missing height above collision")
				continue
			_check(not hit.is_empty(), "missing collision")
			if hit.is_empty():
				continue
			worst = maxf(worst, absf(hit.position.y - h))
			_check(hit.collider == tile.ground_body, "stale collider")
			tested += 1
	# The imported GLB can have compressed vertices. The software height
	# query uses the original 16-bit samples and is independent of physics.
	_check(tested > 0, "empty tile")
	_check(worst < 0.01 + w / 15000.0, "collision height error %f" % worst)
	samples += tested
	print(tile.tile_directory, " ", "voxels" if tile.is_voxel else "smooth",
			" / ", tested, " rays / max difference ", worst, " m")
	if tile.has_water:
		app.command("water")
		_check(not tile.model.get_node("Water").visible, "hidden water")
		app.command("water")
		_check(tile.model.get_node("Water").visible, "restored water")
	tile.sides_visible = false
	for part in ["GroundSides", "WaterSides"]:
		if tile.model.has_node(part):
			_check(not tile.model.get_node(part).visible, "hidden sides")
	tile.sides_visible = true


func _run() -> void:
	app = load("res://main.tscn").instantiate()
	root.add_child(app)
	await _physics()
	if app.current < 0:
		printerr("No usable tile. Import a populated project first.")
		quit(1)
		return
	for i in app.directories.size():
		app.open_site(i)
		await _physics()
		_check(app.current == i, "tile selection")
		_verify_tile()
		if app.terrain.has_surface:
			app.command("voxel")
			await _physics()
			_check(app.terrain.is_voxel, "switch to voxels")
			_verify_tile()
			app.command("smooth")
			await _physics()
			_check(not app.terrain.is_voxel, "return to smooth")
		var previous = app.terrain.model
		_check(app.terrain.load_tile("res://missing") == ERR_FILE_NOT_FOUND, "missing input")
		_check(previous == app.terrain.model, "failed load changed the scene")
		app.command("fly")
		await _physics()
		_check(app.mode == "fly" and app.camera.position.y > app.probe.y, "fly clearance")
		app.command("walk")
		for tick in 55:
			await physics_frame
		_check(app.mode == "walk" and app.walker.is_on_floor(), "walker did not land")
		app.command("orbit")
		_check(Input.mouse_mode == Input.MOUSE_MODE_VISIBLE, "release pointer")
		app.terrain.water_visible = true
	print("Terrain checks / ", samples, " ray comparisons / ", failures, " failures")
	quit(1 if failures else 0)
