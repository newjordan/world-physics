shader_type spatial;
render_mode specular_disabled;

// Use this on the smooth Ground mesh. The GLB carries linear vertex colours.
// Procedural detail is in metres and fades when the pattern gets subpixel.
uniform float grain : hint_range(0.0, 1.0) = 0.46;
varying vec3 map_position;

float random_value(vec2 cell) {
	vec3 p = fract(vec3(cell.xyx) * vec3(0.1031, 0.11369, 0.13787));
	p += dot(p, p.yzx + 19.19);
	return fract((p.x + p.y) * p.z);
}

float octave(vec2 point) {
	vec2 f = fract(point);
	vec2 u = f * f * (3.0 - 2.0 * f);
	vec2 p = floor(point);
	float a = mix(random_value(p), random_value(p + vec2(1.0, 0.0)), u.x);
	float b = mix(random_value(p + vec2(0.0, 1.0)), random_value(p + vec2(1.0)), u.x);
	float attenuation = 1.0 - smoothstep(0.32, 1.35, length(fwidth(point)));
	return (mix(a, b, u.y) - 0.5) * attenuation;
}

void vertex() {
	map_position = (MODEL_MATRIX * vec4(VERTEX, 1.0)).xyz;
}

void fragment() {
	vec2 p = map_position.xz + map_position.y * vec2(0.17, 0.24);
	vec2 q = mat2(vec2(0.8, 0.6), vec2(-0.6, 0.8)) * p;
	float d = octave(p * 0.18) * 0.56 + octave(q * 0.65) * 0.67
			+ octave(p * 2.77) * 0.65 + octave(q * 11.0) * 0.52;
	vec3 pigment = mix(vec3(0.12, 0.14, 0.10), COLOR.rgb, 0.94);
	pigment *= 0.68 * (1.0 + grain * d);
	ALBEDO = OUTPUT_IS_SRGB ? pow(max(pigment, vec3(0.0)), vec3(0.51)) : pigment;
	ROUGHNESS = 0.94;
}
