extends Control
## Screen-space instruments. The core is sampled from the raw block raster,
## independently of the colour of the ground and the selected mesh.

signal action(command: String)

const PAPER := Color("fafaf4f5")
const INK := Color("183a36")
const MUTE := Color("4d6963")
const GREEN := Color("006757")
const GOLD := Color("ffbf58")
const CORE := Rect2(46, 738, 355, 14)
const LEFT := Rect2(24, 642, 399, 134)
const RIGHT := Rect2(824, 669, 432, 107)
const LABELS := {
	"planet": ["World", "Return to the world map (G)"],
	"scenery": ["Scenery", "Show trees and rocks (T)"],
	"prev": ["‹", "Previous landscape"],
	"next": ["›", "Next landscape"],
	"smooth": ["Smooth", "Use the smooth surface (V)"],
	"voxel": ["Voxels", "Use the voxel mesh (V)"],
	"water": ["Water", "Toggle water visibility (M)"],
	"orbit": ["Orbit", "Return to the overview (Esc)"],
	"fly": ["Fly", "Free flight (F)"],
	"walk": ["Walk", "Land near the selected location (Enter)"],
}

var buttons := {}
var site := ""
var region := ""
var mode := "orbit"
var heading := 0.0
var marker := Vector2(-1, -1)
var core := PackedByteArray()
var palette: Dictionary
var pitch_m := 0.0
var location := ""
var heights := ""
var message := ""
var hover := -1
var regular := ThemeDB.fallback_font
var bold := FontVariation.new()


func _ready() -> void:
	bold.base_font = regular
	bold.variation_embolden = 0.65
	_button("prev", Rect2(345, 43, 35, 39))
	_button("next", Rect2(384, 43, 35, 39))
	_button("smooth", Rect2(936, 32, 105, 40))
	_button("voxel", Rect2(1044, 32, 98, 40))
	_button("water", Rect2(1157, 32, 91, 40))
	for i in 3:
		_button(["orbit", "fly", "walk"][i], Rect2(838 + i * 137, 681, 132, 37))


func enable_world() -> void:
	_button("planet", Rect2(454, 32, 92, 40))
	_button("scenery", Rect2(801, 32, 112, 40))


func update_scenery(count: int, enabled: bool) -> void:
	buttons.scenery.disabled = count == 0
	buttons.scenery.tooltip_text = "Show trees and rocks (T) · %d instances" % count
	_select("scenery", count > 0 and enabled)


func _box(color: Color, radius := 7) -> StyleBoxFlat:
	var box := StyleBoxFlat.new()
	box.bg_color = color
	box.set_corner_radius_all(radius)
	return box


func _button(id: String, rect: Rect2) -> void:
	var b := Button.new()
	b.position = rect.position
	b.size = rect.size
	b.text = LABELS[id][0]
	b.tooltip_text = LABELS[id][1]
	b.focus_mode = Control.FOCUS_NONE
	b.add_theme_font_override("font", bold)
	b.add_theme_font_size_override("font_size", 24 if id in ["prev", "next"] else 16)
	b.add_theme_color_override("font_disabled_color", Color("98aca7"))
	b.add_theme_color_override("font_pressed_color", Color.WHITE)
	b.add_theme_stylebox_override("pressed", _box(INK))
	b.add_theme_stylebox_override("disabled", _box(Color("eef0e9")))
	b.pressed.connect(func(): action.emit(id))
	add_child(b)
	buttons[id] = b
	_select(id, false)


func _select(id: String, active: bool) -> void:
	var b: Button = buttons[id]
	b.add_theme_color_override("font_color", Color.WHITE if active else INK)
	b.add_theme_color_override("font_hover_color", Color.WHITE if active else INK)
	b.add_theme_stylebox_override("normal", _box(GREEN if active else Color("e7eee6")))
	b.add_theme_stylebox_override("hover", _box(INK if active else Color("d4e3da")))


func show_message(text: String) -> void:
	message = text
	for b in buttons.values():
		b.visible = message.is_empty()
	queue_redraw()


func update_site(terrain: WorldTerrain, title: String, count: int, camera_mode: String) -> void:
	show_message("")
	site = title
	var cell: Array = terrain.metadata.requested_cell
	region = "WORLD  %s    /    CELL  %s, %s    /    %s M  BLOCKS" % [
		int(terrain.metadata.seed), int(cell[0]), int(cell[1]), int(terrain.step_m)]
	pitch_m = terrain.step_m
	palette = terrain.palette
	mode = camera_mode
	buttons.prev.disabled = count < 2
	buttons.next.disabled = count < 2
	buttons.smooth.disabled = not terrain.has_surface
	buttons.water.disabled = not terrain.has_water
	_select("smooth", not terrain.is_voxel)
	_select("voxel", terrain.is_voxel)
	_select("water", terrain.has_water and terrain.water_visible)
	for id in ["orbit", "fly", "walk"]:
		_select(id, mode == id)
	queue_redraw()


func sample(terrain: WorldTerrain, point: Vector3) -> void:
	var p := terrain.map_position(point)
	location = "%.0f m E    /    %.0f m S" % [p.x, p.z]
	heights = "%.1f m" % p.y
	core = terrain.core_at(point)
	queue_redraw()


func _process(_delta: float) -> void:
	var pointer := get_local_mouse_position()
	var index := -1
	if mode == "orbit" and CORE.grow(6).has_point(pointer) and not core.is_empty():
		index = clampi(int((pointer.x - CORE.position.x) * core.size() / CORE.size.x), 0, core.size() - 1)
	if index != hover:
		hover = index
		queue_redraw()


func _text(p: Vector2, text: String, pixels: int, ink := INK, strong := false, width := -1.0) -> void:
	draw_string(bold if strong else regular, p, text, HORIZONTAL_ALIGNMENT_LEFT, width, pixels, ink)


func _card(rect: Rect2) -> void:
	var box := _box(PAPER, 12)
	box.shadow_color = Color(0.05, 0.14, 0.14, 0.12)
	box.shadow_size = 10
	box.shadow_offset = Vector2(0, 3)
	draw_style_box(box, rect)


func _draw_core() -> void:
	_card(LEFT)
	_text(Vector2(46, 668), "GROUND ELEVATION", 12, GREEN, true)
	_text(Vector2(46, 696), heights, 24, INK, true)
	_text(Vector2(202, 694), location, 14, MUTE)
	if core.is_empty():
		_text(Vector2(46, 734), "Select a point on the terrain", 14, MUTE)
		return
	var top := core.size() - 1
	while top >= 0 and core[top] < 3:
		top -= 1
	var k := hover if hover >= 0 else top
	var label := "No solid block in this column"
	if k >= 0:
		var material := str(palette.get(core[k], {}).get("name", "Unknown")).capitalize()
		label = "Top solid   ·   " + material
		if hover >= 0:
			label = "Layer %d   ·   %s   ·   %.0f m above base" % [k, material, (k + 0.5) * pitch_m]
	_text(Vector2(46, 726), label, 15, INK, true, CORE.size.x)
	var dx := CORE.size.x / core.size()
	for i in core.size():
		var rgb: Array = palette.get(core[i], {}).get("srgb", [128, 128, 128])
		var color := Color8(int(rgb[0]), int(rgb[1]), int(rgb[2])) if core[i] else Color("e1e7df")
		draw_rect(Rect2(CORE.position.x + dx * i, CORE.position.y, dx + 0.5, CORE.size.y), color)
	if k >= 0:
		var x := CORE.position.x + (k + 0.5) * dx
		draw_line(Vector2(x, CORE.position.y - 2), Vector2(x, CORE.end.y + 2), INK, 3)
		draw_line(Vector2(x, CORE.position.y - 2), Vector2(x, CORE.end.y + 2), GOLD, 1)
	_text(Vector2(46, 767), "BASE", 10, MUTE, true)
	_text(Vector2(358, 767), "SKY", 10, MUTE, true)


func _draw() -> void:
	if not message.is_empty():
		_card(Rect2(180, 300, 920, 174))
		_text(Vector2(210, 340), "WORLD PHYSICS   /   TERRAIN STARTER", 16, GREEN, true)
		draw_multiline_string(regular, Vector2(210, 383), message, HORIZONTAL_ALIGNMENT_LEFT, 860, 18, -1, INK)
		return
	if mode == "orbit" and marker.x >= 0:
		draw_circle(marker, 12, Color("163833af"))
		draw_arc(marker, 9, 0, TAU, 32, Color.WHITE, 2, true)
		draw_circle(marker, 5, GOLD, true, -1, true)
	_card(Rect2(24, 24, 408, 78))
	_text(Vector2(44, 49), region, 12, GREEN, true)
	_text(Vector2(44, 82), site, 26, INK, true, 293)
	_card(Rect2(928, 24, 328, 56))
	var centre := Vector2(640, 56)
	draw_circle(centre, 28, PAPER, true, -1, true)
	var north := Vector2.UP.rotated(heading)
	var across := north.orthogonal() * 5
	draw_colored_polygon([centre + across, centre - across, centre + north * 14], GREEN)
	draw_colored_polygon([centre + across, centre - across, centre - north * 14], Color("adbbb2"))
	_text(centre + north * 20 + Vector2(-4, 4), "N", 11, GREEN, true)
	_draw_core()
	_card(RIGHT)
	var lines := ["Drag to orbit    ·    Scroll to zoom    ·    Click to sample", "Hover over the core to read a layer    ·    R to reset"]
	if mode != "orbit":
		lines = ["WASD to move    ·    Mouse to look    ·    Shift for speed",
			("Space to jump" if mode == "walk" else "Q / E to descend or climb") + "    ·    Esc to orbit"]
	_text(Vector2(842, 742), lines[0], 14, INK)
	_text(Vector2(842, 762), lines[1], 14, MUTE)
