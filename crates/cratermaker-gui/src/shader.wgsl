struct SceneUniforms {
    view_proj: mat4x4<f32>,
    sun_dir_ambient: vec4<f32>,   // xyz = sun direction, w = ambient strength
    eye_pos_hillshade: vec4<f32>, // xyz = eye pos, w = hillshade strength (0..1)
    scalar_range: vec4<f32>,      // x = vmin, y = inv_span, z = show_ring (0/1), w = ring_thickness_rad
    cap_center_angle: vec4<f32>,  // xyz = cap unit dir, w = cap angular radius (rad)
};

@group(0) @binding(0)
var<uniform> u: SceneUniforms;

@group(0) @binding(1)
var lut_tex: texture_2d<f32>;

@group(0) @binding(2)
var lut_sampler: sampler;

struct VertexInput {
    @location(0) position: vec3<f32>,
    @location(1) normal: vec3<f32>,
    @location(2) unit_dir: vec3<f32>,
    @location(3) scalar: f32,
};

struct VertexOutput {
    @builtin(position) clip_pos: vec4<f32>,
    @location(0) world_pos: vec3<f32>,
    @location(1) normal: vec3<f32>,
    @location(2) unit_dir: vec3<f32>,
    @location(3) scalar: f32,
};

@vertex
fn vs_main(in: VertexInput) -> VertexOutput {
    var out: VertexOutput;
    out.clip_pos = u.view_proj * vec4<f32>(in.position, 1.0);
    out.world_pos = in.position;
    out.normal = in.normal;
    out.unit_dir = in.unit_dir;
    out.scalar = in.scalar;
    return out;
}

@fragment
fn fs_main(in: VertexOutput) -> @location(0) vec4<f32> {
    var base_rgb: vec3<f32>;
    if (in.scalar < -1.0e34) {
        // Reference globe (`REF_GLOBE_SENTINEL_SCALAR`).
        base_rgb = vec3<f32>(0.18, 0.18, 0.18);
    } else if (in.scalar < -1.0e30) {
        // No data (`NO_DATA_SCALAR`): shaded, uncoloured surface.
        base_rgb = vec3<f32>(0.62, 0.62, 0.62);
    } else {
        let t = clamp((in.scalar - u.scalar_range.x) * u.scalar_range.y, 0.0, 1.0);
        base_rgb = textureSampleLevel(lut_tex, lut_sampler, vec2<f32>(t, 0.5), 0.0).rgb;
    }

    var n = normalize(in.normal);
    let v = normalize(u.eye_pos_hillshade.xyz - in.world_pos);
    if (dot(n, v) < 0.0) {
        n = -n;
    }

    // CratermakerTheme purely diffuse matte lighting (zero specular, `roughness = 1.0`):
    // primary sun/key light + subtle opposing fill light (`0.10`) + low ambient (`0.05`).
    let l = normalize(u.sun_dir_ambient.xyz);
    let ndotl = max(dot(n, l), 0.0);
    let fill_raw = vec3<f32>(-l.x, -l.y, 0.0);
    let fill_len = length(fill_raw);
    var fill = 0.0;
    if (fill_len > 1.0e-4) {
        fill = 0.10 * max(dot(n, fill_raw / fill_len), 0.0);
    }
    let ambient = u.sun_dir_ambient.w;
    let diffuse = clamp(ambient + (1.0 - ambient) * (ndotl + fill), 0.0, 1.0);

    let shade = mix(1.0, diffuse, u.eye_pos_hillshade.w);
    var color = base_rgb * shade;

    if (u.scalar_range.z > 0.5) {
        let dir = normalize(in.unit_dir);
        let cap_dir = normalize(u.cap_center_angle.xyz);
        let cos_ang = clamp(dot(dir, cap_dir), -1.0, 1.0);
        let ang = acos(cos_ang);
        let target_ang = u.cap_center_angle.w;
        let ring_w = max(u.scalar_range.w, 0.0015);
        let dist_to_ring = abs(ang - target_ang);

        if (ang < target_ang) {
            color = mix(color, color * vec3<f32>(0.90, 1.06, 1.14) + vec3<f32>(0.02, 0.05, 0.08), 0.22);
        }
        let ring_alpha = 1.0 - smoothstep(ring_w * 0.45, ring_w, dist_to_ring);
        if (ring_alpha > 0.001) {
            color = mix(color, vec3<f32>(0.15, 0.88, 1.0), ring_alpha * 0.92);
        }
    }

    return vec4<f32>(clamp(color, vec3<f32>(0.0), vec3<f32>(1.0)), 1.0);
}

struct LineVertexInput {
    @location(0) position: vec3<f32>,
    @location(1) color: vec4<f32>,
};

struct LineVertexOutput {
    @builtin(position) clip_pos: vec4<f32>,
    @location(0) color: vec4<f32>,
};

@vertex
fn vs_line(in: LineVertexInput) -> LineVertexOutput {
    var out: LineVertexOutput;
    var clip = u.view_proj * vec4<f32>(in.position, 1.0);
    // Slight negative Z bias in [0, 1] clip space so vector lines sit cleanly above terrain triangles
    clip.z = max(clip.z - 0.00045 * clip.w, 0.0);
    out.clip_pos = clip;
    out.color = in.color;
    return out;
}

@fragment
fn fs_line(in: LineVertexOutput) -> @location(0) vec4<f32> {
    return in.color;
}
