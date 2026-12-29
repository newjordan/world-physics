class_name WorldDaylight
extends Control
## Local solar time for a terrain demo. The sun follows a circular orbit at
## a fixed season. Lighting colours and playback speed are artistic choices.

const INK := Color("193832")
const GREEN := Color("006757")
const SLIDER := Rect2(22, 51, 314, 8)
const PLAY := Rect2(269, 9, 75, 30)

var phase := 0.64
var playing := false
var day_hours := 24.0
var latitude := 0.0
var tilt := 0.0
var season := 0.75
var dragging := false
var sun: DirectionalLight3D
var sky: ProceduralSkyMaterial
var env: Environment
var water: ShaderMaterial


## Unit vector to the sun in east, up, south order. Angles in radians.
## Day fraction starts at midnight. Season starts at the northward equinox.
static func sun_direction(lat: float, obliquity: float, year_fraction: float, day_fraction: float) -> Vector3:
	var hour := TAU * (day_fraction - 0.5)
	var declination := asin(sin(obliquity) * sin(TAU * year_fraction))
	var along := cos(declination) * cos(hour)
	return Vector3(-cos(declination) * sin(hour),
			sin(lat) * sin(declination) + cos(lat) * along,
			sin(lat) * along - cos(lat) * sin(declination))


func _ready() -> void:
	position = Vector2(445, 698)
	size = Vector2(358, 78)
	mouse_filter = Control.MOUSE_FILTER_STOP
	mouse_default_cursor_shape = Control.CURSOR_POINTING_HAND
	tooltip_text = "Drag to set local time. Press P to play. Comma and period step one hour."


func configure(light: DirectionalLight3D, environment: Environment, lake: ShaderMaterial,
		info: Dictionary, direction: Vector3) -> void:
	sun = light
	env = environment
	sky = env.sky.sky_material as ProceduralSkyMaterial
	water = lake
	day_hours = maxf(1, info.day_hours)
	latitude = asin(clampf(direction.y, -1, 1))
	tilt = deg_to_rad(info.tilt_deg)
	set_time(phase)


func set_time(fraction: float) -> void:
	phase = fposmod(fraction, 1.0)
	var d := sun_direction(latitude, tilt, season, phase)
	var pole := Vector3(0, sin(latitude), -cos(latitude))
	var up := pole if absf(d.dot(pole)) < 0.999 else Vector3.RIGHT
	sun.basis = Basis.looking_at(-d, up)
	var daylight := smoothstep(-0.18, 0.39, d.y)
	var direct := smoothstep(-0.02, 0.24, d.y)
	var gold := smoothstep(-0.2, 0.0, d.y) * (1.0 - smoothstep(0.0, 0.48, d.y))
	sun.light_energy = direct * 0.92 + gold * smoothstep(-0.01, 0.05, d.y) * 0.37
	sun.light_color = Color("fff9e4").lerp(Color("ff9a58"), gold)
	sun.visible = d.y > -0.02
	env.ambient_light_energy = lerpf(0.32, 0.67, daylight)
	env.ambient_light_color = Color("6290cd").lerp(Color("dbe8f5"), daylight)
	var horizon := Color("233854").lerp(Color("e6eee8"), daylight).lerp(Color("ffc28b"), gold)
	sky.sky_top_color = Color("061326").lerp(Color("4587b8"), daylight)
	sky.ground_bottom_color = Color("12243d").lerp(Color("e2e9db"), daylight)
	sky.sky_horizon_color = horizon
	sky.ground_horizon_color = horizon
	sky.sun_angle_max = 3.5
	if water:
		var tint := Vector3(0.055, 0.11, 0.21).lerp(Vector3.ONE, daylight)
		water.set_shader_parameter("illumination", tint.lerp(Vector3(0.86, 0.52, 0.40), gold))
	queue_redraw()


func _process(delta: float) -> void:
	if playing and sun:
		set_time(phase + delta / day_hours)


func _unhandled_input(event: InputEvent) -> void:
	if event is InputEventKey and event.pressed and not event.echo:
		match event.keycode:
			KEY_P:
				playing = not playing
				queue_redraw()
			KEY_COMMA, KEY_PERIOD:
				playing = false
				set_time(phase + (-1 if event.keycode == KEY_COMMA else 1) / day_hours)


func _gui_input(event: InputEvent) -> void:
	if event is InputEventMouseButton and event.button_index == MOUSE_BUTTON_LEFT:
		dragging = event.pressed and SLIDER.grow(12).has_point(event.position)
		if event.pressed and PLAY.has_point(event.position):
			playing = not playing
			queue_redraw()
	if dragging and (event is InputEventMouseMotion or event is InputEventMouseButton):
		playing = false
		set_time(clampf((event.position.x - SLIDER.position.x) / SLIDER.size.x, 0.0, 0.9999))


func _draw() -> void:
	var panel := StyleBoxFlat.new()
	panel.set_corner_radius_all(12)
	panel.bg_color = Color("fafaf4f5")
	draw_style_box(panel, Rect2(Vector2.ZERO, size))
	var font := ThemeDB.fallback_font
	var label := "Local time     %.1f / %d h" % [day_hours * phase, int(day_hours)]
	draw_string(font, Vector2(21, 30), label, HORIZONTAL_ALIGNMENT_LEFT, 238, 16, INK)
	panel = StyleBoxFlat.new()
	panel.set_corner_radius_all(6)
	panel.bg_color = GREEN
	draw_style_box(panel, PLAY)
	draw_string(font, Vector2(269, 30), "Pause" if playing else "Play", HORIZONTAL_ALIGNMENT_CENTER, 75, 15, Color.WHITE)
	for i in 104:
		var elevation := sun_direction(latitude, tilt, season, i / 104.0).y
		var color := Color("203b60").lerp(Color("ed9d6c"), smoothstep(-0.26, 0.0, elevation))
		color = color.lerp(Color("f7d665"), smoothstep(0.0, 0.48, elevation))
		draw_rect(Rect2(SLIDER.position.x + SLIDER.size.x * i / 104.0, SLIDER.position.y, 3.1, 8), color)
	var knob := SLIDER.position + Vector2(SLIDER.size.x * phase, 4)
	draw_circle(knob, 8, INK, true, -1, true)
	draw_circle(knob, 5, Color.WHITE, true, -1, true)
