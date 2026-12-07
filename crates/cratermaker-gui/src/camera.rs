//! Orbit / trackball camera for Global View, turntable terrain camera for Local ENU View,
//! and ray-sphere / ray-plane picking for interactive region selection.

use cratermaker_core::surface::{
    LocalTangentFrame, lonlat_deg_to_unit_xyz, unit_xyz_to_lonlat_deg,
};
use std::f32::consts::PI;

const DEFAULT_GLOBAL_LON_DEG: f32 = 20.0;
const DEFAULT_GLOBAL_LAT_DEG: f32 = 18.0;
const DEFAULT_GLOBAL_DISTANCE: f32 = 3.15;
const DEFAULT_LOCAL_YAW_DEG: f32 = -35.0;
const DEFAULT_LOCAL_PITCH_DEG: f32 = 48.0;
const DEFAULT_LOCAL_DISTANCE: f32 = 2.35;
const DEFAULT_FOV_Y_DEG: f32 = 38.0;

const GLOBAL_FOCUS_LAT_LIMIT_DEG: f32 = 89.0;
const GLOBAL_ORBIT_LAT_LIMIT_DEG: f32 = 89.2;
const LOCAL_PITCH_MIN_DEG: f32 = 6.0;
const LOCAL_PITCH_MAX_DEG: f32 = 89.5;
const ORBIT_DEGREES_PER_VIEWPORT: f32 = 180.0;
const MIN_ORBIT_VIEWPORT_HEIGHT_PX: f32 = 200.0;
const MIN_PAN_VIEWPORT_HEIGHT_PX: f32 = 100.0;
const MIN_PICK_VIEWPORT_PX: f32 = 1.0;

const GLOBAL_ZOOM_REF_ALTITUDE: f32 = 1.85;
const GLOBAL_ORBIT_ZOOM_MIN: f32 = 0.08;
const GLOBAL_ORBIT_ZOOM_MAX: f32 = 1.5;
const LOCAL_PAN_XY_LIMIT: f32 = 1.5;
const LOCAL_PAN_Z_LIMIT: f32 = 0.8;

const ZOOM_SCROLL_EXPONENT: f32 = 0.10;
const GLOBAL_DISTANCE_MIN: f32 = 1.04;
const GLOBAL_DISTANCE_MAX: f32 = 12.0;
const GLOBAL_MIN_ALTITUDE: f32 = 0.03;
const LOCAL_DISTANCE_MIN: f32 = 0.18;
const LOCAL_DISTANCE_MAX: f32 = 10.0;

const GLOBAL_NEAR_OFFSET: f32 = 1.15;
const GLOBAL_NEAR_MIN: f32 = 0.005;
const GLOBAL_NEAR_MAX: f32 = 0.2;
const GLOBAL_FAR_PADDING: f32 = 6.0;
const LOCAL_NEAR_FRAC: f32 = 0.01;
const LOCAL_NEAR_MIN: f32 = 0.002;
const LOCAL_NEAR_MAX: f32 = 0.1;
const LOCAL_FAR_PADDING: f32 = 12.0;
const MIN_ASPECT_RATIO: f32 = 0.05;

const GLOBAL_HORIZON_DOT_MIN: f32 = 0.985;
const MIN_GLOBAL_RADIAL_SCALE: f64 = 0.05;
const MIN_CLIP_W: f32 = 1.0e-4;
const CLIP_NDC_Z_MIN: f32 = -0.15;
const CLIP_NDC_Z_MAX: f32 = 1.05;
const RAY_PLANE_DZ_EPS: f32 = 1.0e-5;
const SUN_ELEVATION_MIN_DEG: f32 = 1.0;
const SUN_ELEVATION_MAX_DEG: f32 = 90.0;
const FOV_CLAMP_MARGIN_RAD: f32 = 0.05;

/// Viewing projection mode of the 3D viewport.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ViewMode {
    /// Whole-body unit-sphere projection (`superdomain` / planetary globe).
    Global,
    /// Horizon-flattened East-North-Up (`ENU`) tangent-plane patch projection.
    Local,
}

/// Spherical cap specification (`lon_deg`, `lat_deg`, `radius_m`) on the target body.
pub type RegionCap = cratermaker_core::surface::vtksz::BoundingCap;

/// Dual-mode camera state preserving independent Global and Local camera poses so toggling
/// between Global (`superdomain`) and Local View feels instantaneous and remembers the user's angle.
#[derive(Debug, Clone, Copy)]
pub struct ViewportCamera {
    /// Active viewport projection mode.
    pub mode: ViewMode,
    /// Sub-camera longitude (degrees) in `ViewMode::Global`.
    pub global_lon_deg: f32,
    /// Sub-camera latitude (degrees) in `ViewMode::Global`.
    pub global_lat_deg: f32,
    /// Camera distance from sphere center in unit-radius coordinates in `ViewMode::Global`.
    pub global_distance: f32,
    /// Screen-plane pan offset `[right, up]` in `ViewMode::Global`.
    pub global_pan: [f32; 2],
    /// Turntable azimuth yaw angle (degrees) in `ViewMode::Local`.
    pub local_yaw_deg: f32,
    /// Turntable pitch angle above horizontal (degrees) in `ViewMode::Local`.
    pub local_pitch_deg: f32,
    /// Camera distance from `local_target` in normalized patch units in `ViewMode::Local`.
    pub local_distance: f32,
    /// Look-at target `[east, north, up]` in normalized patch units in `ViewMode::Local`.
    pub local_target: [f32; 3],
    /// Vertical field-of-view angle in radians.
    pub fov_y_rad: f32,
}

impl Default for ViewportCamera {
    fn default() -> Self {
        Self {
            mode: ViewMode::Global,
            global_lon_deg: DEFAULT_GLOBAL_LON_DEG,
            global_lat_deg: DEFAULT_GLOBAL_LAT_DEG,
            global_distance: DEFAULT_GLOBAL_DISTANCE,
            global_pan: [0.0, 0.0],
            local_yaw_deg: DEFAULT_LOCAL_YAW_DEG,
            local_pitch_deg: DEFAULT_LOCAL_PITCH_DEG,
            local_distance: DEFAULT_LOCAL_DISTANCE,
            local_target: [0.0, 0.0, 0.0],
            fov_y_rad: DEFAULT_FOV_Y_DEG.to_radians(),
        }
    }
}

impl ViewportCamera {
    /// Reset distance, pan, and turntable angles for the currently active [`ViewMode`].
    pub fn reset_active(&mut self) {
        match self.mode {
            ViewMode::Global => {
                self.global_distance = DEFAULT_GLOBAL_DISTANCE;
                self.global_pan = [0.0, 0.0];
            }
            ViewMode::Local => {
                self.local_yaw_deg = DEFAULT_LOCAL_YAW_DEG;
                self.local_pitch_deg = DEFAULT_LOCAL_PITCH_DEG;
                self.local_distance = DEFAULT_LOCAL_DISTANCE;
                self.local_target = [0.0, 0.0, 0.0];
            }
        }
    }

    /// Center the Global orbit camera over `(lon_deg, lat_deg)` and clear any lateral pan.
    pub fn focus_global_on(&mut self, lon_deg: f64, lat_deg: f64) {
        self.global_lon_deg = lon_deg as f32;
        self.global_lat_deg =
            (lat_deg as f32).clamp(-GLOBAL_FOCUS_LAT_LIMIT_DEG, GLOBAL_FOCUS_LAT_LIMIT_DEG);
        self.global_pan = [0.0, 0.0];
    }

    /// Apply cursor orbit drag `(dx_px, dy_px)` normalized by `viewport_height`.
    pub fn orbit_drag(&mut self, dx_px: f32, dy_px: f32, viewport_height: f32) {
        let scale = ORBIT_DEGREES_PER_VIEWPORT / viewport_height.max(MIN_ORBIT_VIEWPORT_HEIGHT_PX);
        match self.mode {
            ViewMode::Global => {
                let zoom_scale = ((self.global_distance - 1.0).max(0.05)
                    / GLOBAL_ZOOM_REF_ALTITUDE)
                    .clamp(GLOBAL_ORBIT_ZOOM_MIN, GLOBAL_ORBIT_ZOOM_MAX);
                self.global_lon_deg =
                    (self.global_lon_deg - dx_px * scale * zoom_scale).rem_euclid(360.0);
                if self.global_lon_deg >= 180.0 {
                    self.global_lon_deg -= 360.0;
                }
                self.global_lat_deg = (self.global_lat_deg + dy_px * scale * zoom_scale)
                    .clamp(-GLOBAL_ORBIT_LAT_LIMIT_DEG, GLOBAL_ORBIT_LAT_LIMIT_DEG);
            }
            ViewMode::Local => {
                self.local_yaw_deg = (self.local_yaw_deg - dx_px * scale).rem_euclid(360.0);
                self.local_pitch_deg = (self.local_pitch_deg + dy_px * scale)
                    .clamp(LOCAL_PITCH_MIN_DEG, LOCAL_PITCH_MAX_DEG);
            }
        }
    }

    /// Apply screen-plane pan drag `(dx_px, dy_px)` normalized by `viewport_height`.
    pub fn pan_drag(&mut self, dx_px: f32, dy_px: f32, viewport_height: f32) {
        let h = viewport_height.max(MIN_PAN_VIEWPORT_HEIGHT_PX);
        match self.mode {
            ViewMode::Global => {
                let world_per_px = 2.0 * self.global_distance * (0.5 * self.fov_y_rad).tan() / h;
                self.global_pan[0] -= dx_px * world_per_px;
                self.global_pan[1] += dy_px * world_per_px;
            }
            ViewMode::Local => {
                let world_per_px = 2.0 * self.local_distance * (0.5 * self.fov_y_rad).tan() / h;
                let yaw = self.local_yaw_deg.to_radians();
                let pitch = self.local_pitch_deg.to_radians();
                let right = [yaw.cos(), yaw.sin(), 0.0];
                let up_plane = [
                    -pitch.sin() * yaw.sin(),
                    pitch.sin() * yaw.cos(),
                    pitch.cos(),
                ];
                for i in 0..3 {
                    self.local_target[i] +=
                        (-dx_px * right[i] + dy_px * up_plane[i]) * world_per_px;
                }
                self.local_target[0] =
                    self.local_target[0].clamp(-LOCAL_PAN_XY_LIMIT, LOCAL_PAN_XY_LIMIT);
                self.local_target[1] =
                    self.local_target[1].clamp(-LOCAL_PAN_XY_LIMIT, LOCAL_PAN_XY_LIMIT);
                self.local_target[2] =
                    self.local_target[2].clamp(-LOCAL_PAN_Z_LIMIT, LOCAL_PAN_Z_LIMIT);
            }
        }
    }

    /// Zoom camera distance smoothly in response to `scroll_lines` wheel input.
    pub fn zoom(&mut self, scroll_lines: f32) {
        let factor = (-scroll_lines * ZOOM_SCROLL_EXPONENT).exp();
        match self.mode {
            ViewMode::Global => {
                let altitude = (self.global_distance - 1.0).max(GLOBAL_MIN_ALTITUDE) * factor;
                self.global_distance =
                    (1.0 + altitude).clamp(GLOBAL_DISTANCE_MIN, GLOBAL_DISTANCE_MAX);
            }
            ViewMode::Local => {
                self.local_distance =
                    (self.local_distance * factor).clamp(LOCAL_DISTANCE_MIN, LOCAL_DISTANCE_MAX);
            }
        }
    }

    /// Compute camera `(eye, target, up)` vectors in normalized world space.
    pub fn eye_target_up(&self) -> ([f32; 3], [f32; 3], [f32; 3]) {
        match self.mode {
            ViewMode::Global => {
                let dir64 =
                    lonlat_deg_to_unit_xyz(self.global_lon_deg as f64, self.global_lat_deg as f64);
                let dir = [dir64[0] as f32, dir64[1] as f32, dir64[2] as f32];
                let world_up = [0.0, 0.0, 1.0];
                let right = normalize3(cross3(world_up, dir));
                let cam_up = normalize3(cross3(dir, right));
                let pan_offset = [
                    right[0] * self.global_pan[0] + cam_up[0] * self.global_pan[1],
                    right[1] * self.global_pan[0] + cam_up[1] * self.global_pan[1],
                    right[2] * self.global_pan[0] + cam_up[2] * self.global_pan[1],
                ];
                let eye = [
                    dir[0] * self.global_distance + pan_offset[0],
                    dir[1] * self.global_distance + pan_offset[1],
                    dir[2] * self.global_distance + pan_offset[2],
                ];
                (eye, pan_offset, cam_up)
            }
            ViewMode::Local => {
                let yaw = self.local_yaw_deg.to_radians();
                let pitch = self.local_pitch_deg.to_radians();
                let offset = [
                    self.local_distance * pitch.cos() * yaw.sin(),
                    -self.local_distance * pitch.cos() * yaw.cos(),
                    self.local_distance * pitch.sin(),
                ];
                let eye = [
                    self.local_target[0] + offset[0],
                    self.local_target[1] + offset[1],
                    self.local_target[2] + offset[2],
                ];
                let forward = normalize3([-offset[0], -offset[1], -offset[2]]);
                let right = normalize3([yaw.cos(), yaw.sin(), 0.0]);
                let up = normalize3(cross3(right, forward));
                (eye, self.local_target, up)
            }
        }
    }

    /// Construct a world-space ray `(eye, ray_dir)` through cursor pixel `(px_x, px_y)` inside `(width, height)`.
    fn camera_ray(
        &self,
        px_x: f32,
        px_y: f32,
        width: f32,
        height: f32,
    ) -> Option<([f32; 3], [f32; 3])> {
        if width <= MIN_PICK_VIEWPORT_PX || height <= MIN_PICK_VIEWPORT_PX {
            return None;
        }
        let ndc_x = 2.0 * (px_x / width) - 1.0;
        let ndc_y = 1.0 - 2.0 * (px_y / height);
        let aspect = width / height;
        let tan_half = (0.5 * self.fov_y_rad).tan();

        let (eye, target, up) = self.eye_target_up();
        let forward = normalize3([target[0] - eye[0], target[1] - eye[1], target[2] - eye[2]]);
        let right = normalize3(cross3(forward, up));
        let cam_up = normalize3(cross3(right, forward));
        let ray_dir = normalize3([
            forward[0] + ndc_x * aspect * tan_half * right[0] + ndc_y * tan_half * cam_up[0],
            forward[1] + ndc_x * aspect * tan_half * right[1] + ndc_y * tan_half * cam_up[1],
            forward[2] + ndc_x * aspect * tan_half * right[2] + ndc_y * tan_half * cam_up[2],
        ]);
        Some((eye, ray_dir))
    }

    /// Column-major 4x4 `Proj * View` matrix (`wgpu` `[0, 1]` Z convention) and camera eye position.
    pub fn view_proj_and_eye(&self, aspect: f32) -> ([[f32; 4]; 4], [f32; 3]) {
        let (eye, target, up) = self.eye_target_up();
        let view = look_at_rh(eye, target, up);
        let (z_near, z_far) = match self.mode {
            ViewMode::Global => {
                let near = (self.global_distance - GLOBAL_NEAR_OFFSET)
                    .clamp(GLOBAL_NEAR_MIN, GLOBAL_NEAR_MAX);
                (near, self.global_distance + GLOBAL_FAR_PADDING)
            }
            ViewMode::Local => {
                let near =
                    (self.local_distance * LOCAL_NEAR_FRAC).clamp(LOCAL_NEAR_MIN, LOCAL_NEAR_MAX);
                (near, self.local_distance + LOCAL_FAR_PADDING)
            }
        };
        let proj = perspective_rh_zo(self.fov_y_rad, aspect.max(MIN_ASPECT_RATIO), z_near, z_far);
        (mul_mat4(proj, view), eye)
    }

    /// Intersect a cursor pixel `(px_x, px_y)` inside viewport `(width, height)` with the unit
    /// target sphere in `ViewMode::Global`, returning `(lon_deg, lat_deg)`.
    pub fn pick_sphere_lonlat(
        &self,
        px_x: f32,
        px_y: f32,
        width: f32,
        height: f32,
    ) -> Option<(f64, f64)> {
        if self.mode != ViewMode::Global {
            return None;
        }
        let (eye, ray_dir) = self.camera_ray(px_x, px_y, width, height)?;

        let b = dot3(eye, ray_dir);
        let c = dot3(eye, eye) - 1.0;
        let disc = b * b - c;
        if disc < 0.0 {
            return None;
        }
        let t = -b - disc.sqrt();
        if t <= 0.0 {
            return None;
        }
        let hit = normalize3([
            eye[0] + t * ray_dir[0],
            eye[1] + t * ray_dir[1],
            eye[2] + t * ray_dir[2],
        ]);
        Some(unit_xyz_to_lonlat_deg([
            hit[0] as f64,
            hit[1] as f64,
            hit[2] as f64,
        ]))
    }

    /// Intersect a cursor pixel `(px_x, px_y)` with either the unit sphere (`ViewMode::Global`)
    /// or the local ENU horizontal plane `z = 0` (`ViewMode::Local`), returning `(lon_deg, lat_deg)`.
    pub fn pick_lonlat(
        &self,
        px_x: f32,
        px_y: f32,
        width: f32,
        height: f32,
        local_cap: Option<RegionCap>,
        body_radius_m: f64,
    ) -> Option<(f64, f64)> {
        match self.mode {
            ViewMode::Global => self.pick_sphere_lonlat(px_x, px_y, width, height),
            ViewMode::Local => {
                let cap = local_cap?;
                let (eye, ray_dir) = self.camera_ray(px_x, px_y, width, height)?;
                if ray_dir[2].abs() < RAY_PLANE_DZ_EPS {
                    return None;
                }
                let t = -eye[2] / ray_dir[2];
                if t <= 0.0 {
                    return None;
                }
                let x_norm = (eye[0] + t * ray_dir[0]) as f64;
                let y_norm = (eye[1] + t * ray_dir[1]) as f64;
                let frame =
                    LocalTangentFrame::new(cap.lon_deg, cap.lat_deg, cap.radius_m, body_radius_m);
                frame.unproject_xy_norm(x_norm, y_norm)
            }
        }
    }

    /// Project a planetary `(lon_deg, lat_deg, elev_m)` point onto 2D viewport screen pixels
    /// `(px_x, px_y)` if it lies on the visible front hemisphere or active local patch.
    #[allow(clippy::too_many_arguments)]
    pub fn project_lonlat_to_screen(
        &self,
        lon_deg: f64,
        lat_deg: f64,
        elev_m: f64,
        mean_elev_m: f64,
        vertical_exag: f32,
        local_cap: Option<RegionCap>,
        body_radius_m: f64,
        width: f32,
        height: f32,
    ) -> Option<(f32, f32)> {
        if width <= MIN_PICK_VIEWPORT_PX || height <= MIN_PICK_VIEWPORT_PX {
            return None;
        }
        let r0 = body_radius_m.max(1.0);
        let exag = vertical_exag.max(0.0) as f64;

        let (vp, eye) = self.view_proj_and_eye(width / height);
        let pos = match self.mode {
            ViewMode::Global => {
                let u = lonlat_deg_to_unit_xyz(lon_deg, lat_deg);
                let u32f = [u[0] as f32, u[1] as f32, u[2] as f32];
                if dot3(eye, u32f) < GLOBAL_HORIZON_DOT_MIN {
                    return None;
                }
                let scale = ((r0 + exag * elev_m) / r0).max(MIN_GLOBAL_RADIAL_SCALE) as f32;
                [u32f[0] * scale, u32f[1] * scale, u32f[2] * scale]
            }
            ViewMode::Local => {
                let cap = local_cap?;
                let frame = LocalTangentFrame::new(cap.lon_deg, cap.lat_deg, cap.radius_m, r0);
                frame.project_lonlat_norm(lon_deg, lat_deg, elev_m, mean_elev_m, exag)?
            }
        };

        let [px, py, pz] = pos;
        let clip_x = vp[0][0] * px + vp[1][0] * py + vp[2][0] * pz + vp[3][0];
        let clip_y = vp[0][1] * px + vp[1][1] * py + vp[2][1] * pz + vp[3][1];
        let clip_z = vp[0][2] * px + vp[1][2] * py + vp[2][2] * pz + vp[3][2];
        let clip_w = vp[0][3] * px + vp[1][3] * py + vp[2][3] * pz + vp[3][3];
        if clip_w <= MIN_CLIP_W {
            return None;
        }
        let ndc_x = clip_x / clip_w;
        let ndc_y = clip_y / clip_w;
        let ndc_z = clip_z / clip_w;
        if !(CLIP_NDC_Z_MIN..=CLIP_NDC_Z_MAX).contains(&ndc_z) {
            return None;
        }
        let sx = 0.5 * (ndc_x + 1.0) * width;
        let sy = 0.5 * (1.0 - ndc_y) * height;
        Some((sx, sy))
    }

    /// Directional sun vector in world space for the current mode given `sun_azimuth_deg`
    /// (`0°` = North, `90°` = East) and `sun_elevation_deg` (`0°..90°` above horizon).
    pub fn sun_direction(&self, sun_azimuth_deg: f32, sun_elevation_deg: f32) -> [f32; 3] {
        let az = sun_azimuth_deg.to_radians();
        let el = sun_elevation_deg
            .clamp(SUN_ELEVATION_MIN_DEG, SUN_ELEVATION_MAX_DEG)
            .to_radians();
        match self.mode {
            ViewMode::Local => normalize3([el.cos() * az.sin(), el.cos() * az.cos(), el.sin()]),
            ViewMode::Global => {
                let (eye, target, up) = self.eye_target_up();
                let to_cam =
                    normalize3([eye[0] - target[0], eye[1] - target[1], eye[2] - target[2]]);
                let right = normalize3(cross3(up, to_cam));
                let north = normalize3(cross3(to_cam, right));
                let horiz_e = el.cos() * az.sin();
                let horiz_n = el.cos() * az.cos();
                let vert = el.sin();
                normalize3([
                    right[0] * horiz_e + north[0] * horiz_n + to_cam[0] * vert,
                    right[1] * horiz_e + north[1] * horiz_n + to_cam[1] * vert,
                    right[2] * horiz_e + north[2] * horiz_n + to_cam[2] * vert,
                ])
            }
        }
    }
}

#[inline]
pub(crate) fn dot3(a: [f32; 3], b: [f32; 3]) -> f32 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
pub(crate) fn cross3(a: [f32; 3], b: [f32; 3]) -> [f32; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline]
pub(crate) fn normalize3(v: [f32; 3]) -> [f32; 3] {
    let len2 = dot3(v, v);
    if len2 > 1e-20 {
        let inv = len2.sqrt().recip();
        [v[0] * inv, v[1] * inv, v[2] * inv]
    } else {
        [0.0, 0.0, 1.0]
    }
}

fn look_at_rh(eye: [f32; 3], center: [f32; 3], up: [f32; 3]) -> [[f32; 4]; 4] {
    let f = normalize3([center[0] - eye[0], center[1] - eye[1], center[2] - eye[2]]);
    let s = normalize3(cross3(f, up));
    let u = cross3(s, f);
    [
        [s[0], u[0], -f[0], 0.0],
        [s[1], u[1], -f[1], 0.0],
        [s[2], u[2], -f[2], 0.0],
        [-dot3(s, eye), -dot3(u, eye), dot3(f, eye), 1.0],
    ]
}

fn perspective_rh_zo(fov_y_rad: f32, aspect: f32, z_near: f32, z_far: f32) -> [[f32; 4]; 4] {
    let f = (0.5 * fov_y_rad.clamp(FOV_CLAMP_MARGIN_RAD, PI - FOV_CLAMP_MARGIN_RAD))
        .tan()
        .recip();
    let inv = 1.0 / (z_near - z_far);
    [
        [f / aspect, 0.0, 0.0, 0.0],
        [0.0, f, 0.0, 0.0],
        [0.0, 0.0, z_far * inv, -1.0],
        [0.0, 0.0, z_near * z_far * inv, 0.0],
    ]
}

fn mul_mat4(a: [[f32; 4]; 4], b: [[f32; 4]; 4]) -> [[f32; 4]; 4] {
    let mut out = [[0.0_f32; 4]; 4];
    for c in 0..4 {
        for r in 0..4 {
            out[c][r] =
                a[0][r] * b[c][0] + a[1][r] * b[c][1] + a[2][r] * b[c][2] + a[3][r] * b[c][3];
        }
    }
    out
}
