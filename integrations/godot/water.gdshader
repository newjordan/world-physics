shader_type spatial;
render_mode unshaded;

// Animated light on the exported water surface. No geometry displacement,
// depth texture, screen-space reflections or external noise assets.
uniform float speed : hint_range(0.0, 2.0) = 0.74;
uniform float ripples : hint_range(0.0, 1.0) = 0.36;
uniform vec3 illumination = vec3(1.0);
varying vec2 metres;

void vertex() {
	metres = (MODEL_MATRIX * vec4(VERTEX, 1.0)).xz;
}

float wave(vec2 direction, float phase) {
	float t = dot(metres, direction) + phase;
	return sin(t) * (1.0 - smoothstep(0.4, 2.5, fwidth(t)));
}

void fragment() {
	float t = TIME * speed;
	float swell = wave(vec2(0.11, 0.08), t) + wave(vec2(-0.08, 0.24), -1.3*t);
	float crest = wave(vec2(0.43, 1.9), -t*2.9 + swell) * 0.6
			+ wave(vec2(-1.1, 3.4), t*3.8 + swell) * 0.4;
	float fresnel = pow(1.0 - max(0.0, dot(NORMAL, VIEW)), 3.0);
	vec3 blue = mix(COLOR.rgb, vec3(0.016, 0.18, 0.29), 0.26);
	vec3 sky = vec3(0.62, 0.83, 0.9);
	vec3 paint = mix(blue, sky, fresnel * 0.39);
	paint *= 0.87 + ripples * (swell * 0.065 + crest * 0.24);
	paint += ripples * pow(max(0.0, crest), 8.0) * 0.23;
	paint *= illumination;
	ALBEDO = OUTPUT_IS_SRGB ? pow(paint, vec3(1.0 / 2.2)) : paint;
}
