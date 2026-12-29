extends Control
## The globe has its own render target and units. Terrain scenes stay close
## to a local origin in metres, with their own lights and collision world.

const DISK := Rect2(36, 117, 612, 544)
const MAP := Rect2(700, 151, 345, 253)
const FLIGHT := Rect2(700, 695, 514, 51)
const OUTSIDE := Rect2(382, 86, 118, 38)
const INSIDE := Rect2(502, 86, 118, 38)
const INK := Color("e9f3f5")
const SOFT := Color("9cb8c5")
const MINT := Color("89ecd0")
const PANEL := Color("102432")
const GOLD := Color("ffca73")
const DARK := Color("07141f")
const NUM_ROWS := 5

var regular := ThemeDB.fallback_font
var bold := FontVariation.new()
var globe := WorldGlobe.new()
var viewport := SubViewport.new()
var camera := Camera3D.new()
var light := DirectionalLight3D.new()
var region_map: Texture2D
var sites: Array[Dictionary] = []
var selected := 0
var app
var habitat: WorldHabitat
var scenery := true
var daylight: WorldDaylight
var local_time := 0.64
var longitude := 0.0
var latitude := 0.0
var dragging := false
var hover := ""
var problem := ""


func _ready() -> void:
	bold.base_font = regular
	bold.variation_embolden = 0.7
	mouse_filter = Control.MOUSE_FILTER_STOP
	viewport.own_world_3d = true
	viewport.transparent_bg = true
	viewport.size = Vector2i(DISK.size * 2.0)
	viewport.render_target_update_mode = SubViewport.UPDATE_ONCE
	add_child(viewport)
	var env := Environment.new()
	env.background_mode = Environment.BG_COLOR
	env.ambient_light_source = Environment.AMBIENT_SOURCE_COLOR
	env.ambient_light_color = Color(0.89, 0.93, 1.0)
	env.ambient_light_energy = 0.52
	camera.environment = env
	camera.projection = Camera3D.PROJECTION_ORTHOGONAL
	camera.size = 2.25
	viewport.add_child(camera)
	light.light_color = Color(1.0, 0.98, 0.94)
	light.light_energy = 1.02
	viewport.add_child(light)
	viewport.add_child(globe)
	if not _read_world():
		problem = "Open the populated world project after importing its models. See the world kit guide."
		return
	select_site(0)


func _read_world() -> bool:
	if globe.load_planet("res://planet") != OK:
		return false
	var region = JSON.parse_string(FileAccess.get_file_as_string("res://planet/region.json"))
	if not region is Dictionary or region.get("seal") != globe.info.realm.seal or region.seed != globe.info.seed:
		return false
	region_map = load("res://planet/region.png")
	if not region_map:
		return false
	for folder in DirAccess.get_directories_at("res://tiles"):
		var path := "res://tiles".path_join(folder)
		if not FileAccess.file_exists(path.path_join("tile.json")):
			continue
		var t = JSON.parse_string(FileAccess.get_file_as_string(path.path_join("tile.json")))
		if not t is Dictionary or t.get("seal") != region.seal or t.get("seed") != region.seed:
			return false
		var cell := Vector2i(t.requested_cell[0], t.requested_cell[1])
		if not Rect2i(0, 0, region.width, region.height).has_point(cell):
			return false
		var col: Array = region.cells[int(region.width) * cell.y + cell.x]
		var centre := (Vector2(cell) + Vector2(0.5, 0.5)) * float(region.cell_m)
		sites.append({
			"path": path, "title": folder.capitalize(), "cell": cell, "direction": globe.direction_at(centre),
			"uv": centre / Vector2(globe.info.realm.width_m, globe.info.realm.height_m),
			"cover": region.covers[int(col[1])], "rock": region.rocks[int(col[2])],
			"rain": col[3], "temperature": col[4] / 10.0, "width_m": t.step_m * t.side,
		})
	sites.sort_custom(func(a, b): return a.path < b.path)
	return not sites.is_empty()


func select_site(index: int) -> void:
	selected = posmod(index, sites.size())
	globe.show_interior = false
	var d: Vector3 = sites[selected].direction
	longitude = atan2(d.x, d.z)
	latitude = asin(d.y)
	_view()


func _view() -> void:
	var frame := Basis(Vector3.UP, longitude) * Basis(Vector3.RIGHT, -latitude)
	camera.transform = Transform3D(frame, frame.z * 4)
	light.basis = frame * Basis.from_euler(Vector3(-0.45, -0.61, 0))
	viewport.render_target_update_mode = SubViewport.UPDATE_ONCE
	queue_redraw()


func show_cutaway() -> void:
	globe.show_interior = true
	longitude = 0.82
	latitude = 0.48
	_view()


func land() -> void:
	if app or sites.is_empty():
		return
	dragging = false
	hover = ""
	mouse_default_cursor_shape = Control.CURSOR_ARROW
	mouse_filter = Control.MOUSE_FILTER_IGNORE
	app = load("res://main.tscn").instantiate()
	app.start_directory = sites[selected].path
	app.site_loaded.connect(_load_scenery)
	add_child(app)
	if app.current < 0:
		return_to_world()
		problem = "Terrain import failed. Check the tile files and reopen the editor."
		return
	app.hud.action.connect(_action)
	queue_redraw()


func _load_scenery() -> void:
	if not is_instance_valid(habitat):
		habitat = WorldHabitat.new()
		app.terrain.add_child(habitat)
		app.hud.enable_world()
		daylight = WorldDaylight.new()
		daylight.phase = local_time
		app.hud.add_child(daylight)
	daylight.configure(app.light, app.get_node("WorldEnvironment").environment,
			app.terrain.smooth_water_material, globe.info, sites[app.current].direction)
	var error := habitat.populate(app.terrain)
	if error != OK:
		habitat.clear_layer()
		push_warning("Scenery unavailable for this tile (%s)." % error_string(error))
	habitat.visible = scenery
	app.hud.update_scenery(habitat.count, scenery)
	selected = app.current


func return_to_world() -> void:
	if not app:
		return
	Input.mouse_mode = Input.MOUSE_MODE_VISIBLE
	if daylight:
		local_time = daylight.phase
	daylight = null
	remove_child(app)
	app.queue_free()
	app = null
	habitat = null
	mouse_filter = Control.MOUSE_FILTER_STOP
	select_site(selected)


func _action(id: String) -> void:
	match id:
		"planet":
			return_to_world.call_deferred()
		"scenery":
			scenery = not scenery
			habitat.visible = scenery
			app.hud.update_scenery(habitat.count, scenery)


func _unhandled_input(event: InputEvent) -> void:
	if not event is InputEventKey or not event.pressed or event.echo or not problem.is_empty():
		return
	if app:
		match event.keycode:
			KEY_G: _action("planet")
			KEY_T: _action("scenery")
		return
	match event.keycode:
		KEY_DOWN, KEY_RIGHT, KEY_BRACKETRIGHT: select_site(selected + 1)
		KEY_UP, KEY_LEFT, KEY_BRACKETLEFT: select_site(selected - 1)
		KEY_ENTER, KEY_KP_ENTER: land()
		KEY_C:
			if globe.show_interior:
				select_site(selected)
			else:
				show_cutaway()
		KEY_R, KEY_HOME: select_site(selected)
		_:
			var index: int = event.keycode - KEY_1
			if index >= 0 and index < mini(9, sites.size()):
				select_site(index)


func _first() -> int:
	return clampi(selected - 2, 0, maxi(sites.size() - NUM_ROWS, 0))


func _row(index: int) -> Rect2:
	return Rect2(700, 456 + 45 * (index - _first()), 514, 41)


func _pin(i: int) -> Vector2:
	return MAP.position + sites[i].uv * MAP.size


func _hit(point: Vector2) -> String:
	if FLIGHT.has_point(point): return "land"
	if INSIDE.has_point(point): return "cut"
	if OUTSIDE.has_point(point): return "reset"
	if MAP.grow(10).has_point(point):
		var nearest := 22.0
		var label := ""
		for i in sites.size():
			var distance := point.distance_to(_pin(i))
			if distance < nearest:
				nearest = distance
				label = str(i)
		return label
	for i in range(_first(), mini(_first() + NUM_ROWS, sites.size())):
		if _row(i).has_point(point):
			return str(i)
	if DISK.has_point(point): return "drag"
	return ""


func _gui_input(event: InputEvent) -> void:
	if app or not problem.is_empty():
		return
	if event is InputEventMouseMotion:
		if dragging and event.button_mask & MOUSE_BUTTON_MASK_LEFT:
			longitude -= event.relative.x * 0.005
			latitude = clampf(latitude + event.relative.y * 0.005, -1.54, 1.54)
			_view()
		else:
			dragging = false
			var id := _hit(event.position)
			if id != hover:
				hover = id
				mouse_default_cursor_shape = Control.CURSOR_ARROW if id.is_empty() else Control.CURSOR_POINTING_HAND
				queue_redraw()
	if event is InputEventMouseButton:
		if event.pressed and event.button_index in [MOUSE_BUTTON_WHEEL_UP, MOUSE_BUTTON_WHEEL_DOWN]:
			select_site(selected + (1 if event.button_index == MOUSE_BUTTON_WHEEL_DOWN else -1))
		if event.button_index != MOUSE_BUTTON_LEFT:
			return
		if not event.pressed:
			dragging = false
			return
		match _hit(event.position):
			"land": land()
			"drag": dragging = true
			"reset": select_site(selected)
			"cut": show_cutaway()
			var id:
				if id.is_valid_int():
					select_site(id.to_int())


func _text(x: float, y: float, label: String, pixels := 16, color := INK, strong := false, w := -1.0) -> void:
	draw_string(bold if strong else regular, Vector2(x, y), label, HORIZONTAL_ALIGNMENT_LEFT, w, pixels, color)


func _box(rect: Rect2, color: Color, radius := 9) -> void:
	var style := StyleBoxFlat.new()
	style.bg_color = color
	style.set_corner_radius_all(radius)
	draw_style_box(style, rect)


func _stat(x: int, y: int, label: String, value: String) -> void:
	_text(x, y, label, 12, SOFT, true)
	_text(x, y + 26, value, 19, INK, true)


func _draw_planet() -> void:
	var centre := DISK.get_center()
	var radius := DISK.size.y / camera.size
	for i in range(42, 0, -1):
		draw_circle(centre, radius + i, Color(0.15, 0.55, 0.9, 0.014 * exp(-0.071 * i)))
	draw_texture_rect(viewport.get_texture(), DISK, false)
	var data := globe.info
	_text(44, 118, "World %d" % int(data.seed), 37, INK, true)
	for row in [[OUTSIDE, "Surface", "reset", not globe.show_interior], [INSIDE, "Cutaway", "cut", globe.show_interior]]:
		var r: Rect2 = row[0]
		_box(r, MINT if row[3] else (Color("284250") if hover == row[2] else PANEL))
		_text(r.position.x + 24, 111, row[1], 16, DARK if row[3] else INK, true)
	if not globe.show_interior:
		var d: Vector3 = camera.basis.inverse() * sites[selected].direction
		if d.z > 0.0:
			var pin := centre + Vector2(d.x, -d.y) * radius
			draw_circle(pin, 11, Color("07141faa"))
			draw_arc(pin, 9, 0, TAU, 40, Color.WHITE, 1.6, true)
			draw_circle(pin, 4, GOLD, true, -1, true)
		_stat(44, 715, "RADIUS", "%d km" % roundi(data.radius_m / 1000.0))
		_stat(207, 715, "WATER", "%.1f%%" % (100.0 * data.maps.water_area_fraction))
		_stat(356, 715, "GRAVITY", "%.2f g" % data.gravity_earth)
		_stat(512, 715, "DAY", "%d hours" % int(data.day_hours))
	else:
		_stat(44, 715, "INNER CORE RADIUS", "%d km" % roundi(data.inner_core_radius_m / 1000.0))
		_stat(268, 715, "CORE RADIUS", "%d km" % roundi(data.core_radius_m / 1000.0))
		_stat(467, 715, "VOXEL SIZE", "%.1f km" % (data.voxels.step_m / 1000.0))
	_text(156, 669, "Drag to rotate     ·     C  Cutaway     ·     R  Recenter", 15, SOFT)


func _draw_sites() -> void:
	_box(Rect2(674, 82, 566, 690), PANEL, 18)
	_text(700, 124, "Choose a landing", 25, INK, true)
	_text(1079, 121, "240 × 176 km", 16, MINT, true)
	draw_texture_rect(region_map, MAP, false)
	for i in sites.size():
		if i != selected:
			var p := _pin(i)
			draw_circle(p, 9, DARK, true, -1, true)
			draw_circle(p, 6, GOLD if hover == str(i) else INK, true, -1, true)
	draw_circle(_pin(selected), 13, DARK, true, -1, true)
	draw_circle(_pin(selected), 10, GOLD, true, -1, true)
	draw_circle(_pin(selected), 4, DARK, true, -1, true)
	var s: Dictionary = sites[selected]
	_stat(1067, 168, "CELL   X, Y", "%d, %d" % [s.cell.x, s.cell.y])
	_stat(1067, 228, "SURFACE ROCK", s.rock.capitalize())
	_stat(1067, 288, "TEMPERATURE", "%.1f °C" % s.temperature)
	_stat(1067, 348, "ANNUAL RAIN", "%d mm" % int(s.rain))
	_text(716, 440, "SITE", 12, SOFT, true)
	_text(935, 440, "COVER", 12, SOFT, true)
	_text(1122, 440, "SPAN", 12, SOFT, true)
	for i in range(_first(), mini(sites.size(), _first() + NUM_ROWS)):
		var row := _row(i)
		var y := row.position.y + 27
		var item: Dictionary = sites[i]
		var active := i == selected
		if active or hover == str(i):
			_box(row, Color("1e4749") if active else Color("1a3544"), 7)
		_text(716, y, "%02d" % (i + 1), 15, GOLD if active else SOFT, true)
		var font_size := 17
		while font_size > 12 and bold.get_string_size(item.title, HORIZONTAL_ALIGNMENT_LEFT, -1, font_size).x > 173:
			font_size -= 1
		_text(755, y, item.title, font_size, MINT if active else INK, true, 173)
		_text(935, y, item.cover.capitalize(), 15, INK if active else SOFT, false, 178)
		_text(1122, y, "%d m" % int(item.width_m), 15, INK if active else SOFT)
	_box(FLIGHT, Color("b2f6e3") if hover == "land" else MINT)
	_text(720, 727, "Explore " + s.title, 19, DARK, true, 370)
	_text(1130, 726, "ENTER", 14, DARK, true)


func _draw() -> void:
	if app:
		return
	draw_rect(Rect2(Vector2.ZERO, size), DARK)
	if not problem.is_empty():
		_text(55, 390, problem, 19)
		return
	var rng := RandomNumberGenerator.new()
	rng.seed = 11
	for i in 420:
		draw_circle(Vector2(rng.randf_range(0, 670), rng.randf_range(70, 685)),
				rng.randf_range(0.3, 1.45), Color(0.7, 0.82, 1.0, rng.randf_range(0.17, 0.55)))
	draw_arc(Vector2(56, 41), 14, 0, TAU, 40, MINT, 2, true)
	draw_line(Vector2(37, 52), Vector2(75, 30), MINT, 2, true)
	draw_circle(Vector2(70, 29), 3, MINT)
	_text(87, 48, "World Physics", 21, INK, true)
	_text(271, 47, "Planet atlas", 17, SOFT)
	_text(886, 46, "Select a pin or use the arrow keys to change sites", 14, SOFT)
	_draw_planet()
	_draw_sites()
