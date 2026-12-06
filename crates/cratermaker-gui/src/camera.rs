//! Orbit / trackball camera for Global View, turntable terrain camera for Local ENU View,
//! and ray-sphere / ray-plane picking for interactive region selection.

use std::f32::consts::PI;

/// Viewing projection mode of the 3D viewport.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ViewMode {
    Global,
    Local,
}

/// Spherical cap specification on the target body.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RegionCap {
    pub lon_deg: f64,
    pub lat_deg: f64,
    pub radius_m: f64,
}

impl RegionCap {
    pub fn unit_dir(&self) -> [f32; 3] {
        let lon = self.lon_deg.to_radians();
        let lat = self.lat_deg.to_radians();
        let clat = lat.cos();
        [
            (clat * lon.cos()) as f32,
            (clat * lon.sin()) as f32,
            lat.sin() as f32,
        ]
    }
}

/// Dual-mode camera state preserving independent Global and Local camera poses so toggling
/// between Global (`superdomain`) and Local View feels instantaneous and remembers your angle.
#[derive(Debug, Clone, Copy)]
pub struct ViewportCamera {
    pub mode: ViewMode,
    // Global sphere orbit state
    pub global_lon_deg: f32,
    pub global_lat_deg: f32,
    pub global_distance: f32,
    pub global_pan: [f32; 2],
    // Local ENU turntable state
    pub local_yaw_deg: f32,
    pub local_pitch_deg: f32,
    pub local_distance: f32,
    pub local_target: [f32; 3],
    pub fov_y_rad: f32,
}

impl Default for ViewportCamera {
    fn default() -> Self {
        Self {
            mode: ViewMode::Global,
            global_lon_deg: 20.0,
            global_lat_deg: 18.0,
            global_distance: 3.15,
            global_pan: [0.0, 0.0],
            local_yaw_deg: -35.0,
            local_pitch_deg: 48.0,
            local_distance: 2.35,
            local_target: [0.0, 0.0, 0.0],
            fov_y_rad: 38.0_f32.to_radians(),
        }
    }
}

impl ViewportCamera {
    pub fn reset_active(&mut self) {
        match self.mode {
            ViewMode::Global => {
                self.global_distance = 3.15;
                self.global_pan = [0.0, 0.0];
            }
            ViewMode::Local => {
                self.local_yaw_deg = -35.0;
                self.local_pitch_deg = 48.0;
                self.local_distance = 2.35;
                self.local_target = [0.0, 0.0, 0.0];
            }
        }
    }

    pub fn focus_global_on(&mut self, lon_deg: f64, lat_deg: f64) {
        self.global_lon_deg = lon_deg as f32;
        self.global_lat_deg = (lat_deg as f32).clamp(-89.0, 89.0);
        self.global_pan = [0.0, 0.0];
    }

    pub fn orbit_drag(&mut self, dx_px: f32, dy_px: f32, viewport_height: f32) {
        let scale = 180.0 / viewport_height.max(200.0);
        match self.mode {
            ViewMode::Global => {
                let zoom_scale = ((self.global_distance - 1.0).max(0.05) / 1.85).clamp(0.08, 1.5);
                self.global_lon_deg =
                    (self.global_lon_deg - dx_px * scale * zoom_scale).rem_euclid(360.0);
                if self.global_lon_deg >= 180.0 {
                    self.global_lon_deg -= 360.0;
                }
                self.global_lat_deg =
                    (self.global_lat_deg + dy_px * scale * zoom_scale).clamp(-89.2, 89.2);
            }
            ViewMode::Local => {
                self.local_yaw_deg = (self.local_yaw_deg - dx_px * scale).rem_euclid(360.0);
                self.local_pitch_deg = (self.local_pitch_deg + dy_px * scale).clamp(6.0, 89.5);
            }
        }
    }

    pub fn pan_drag(&mut self, dx_px: f32, dy_px: f32, viewport_height: f32) {
        let h = viewport_height.max(100.0);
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
                // Camera looks from (cos_p*sin_yaw, -cos_p*cos_yaw, sin_p) toward target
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
                self.local_target[0] = self.local_target[0].clamp(-1.5, 1.5);
                self.local_target[1] = self.local_target[1].clamp(-1.5, 1.5);
                self.local_target[2] = self.local_target[2].clamp(-0.8, 0.8);
            }
        }
    }

    pub fn zoom(&mut self, scroll_lines: f32) {
        let factor = (-scroll_lines * 0.10).exp();
        match self.mode {
            ViewMode::Global => {
                // Allow zooming smoothly down toward the unit sphere surface (radius = 1.0)
                let altitude = (self.global_distance - 1.0).max(0.03) * factor;
                self.global_distance = (1.0 + altitude).clamp(1.04, 12.0);
            }
            ViewMode::Local => {
                self.local_distance = (self.local_distance * factor).clamp(0.18, 10.0);
            }
        }
    }

    /// Compute camera eye, target, and up vectors in normalized world space.
    pub fn eye_target_up(&self) -> ([f32; 3], [f32; 3], [f32; 3]) {
        match self.mode {
            ViewMode::Global => {
                let lon = self.global_lon_deg.to_radians();
                let lat = self.global_lat_deg.to_radians();
                let dir = [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()];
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
                // ENU coordinates: +X = East, +Y = North, +Z = Up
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

    /// Column-major 4x4 `Proj * View` matrix (`wgpu` `[0, 1]` Z convention) and camera eye position.
    pub fn view_proj_and_eye(&self, aspect: f32) -> ([[f32; 4]; 4], [f32; 3]) {
        let (eye, target, up) = self.eye_target_up();
        let view = look_at_rh(eye, target, up);
        let (z_near, z_far) = match self.mode {
            ViewMode::Global => {
                let near = (self.global_distance - 1.15).clamp(0.005, 0.2);
                (near, self.global_distance + 6.0)
            }
            ViewMode::Local => {
                let near = (self.local_distance * 0.01).clamp(0.002, 0.1);
                (near, self.local_distance + 12.0)
            }
        };
        let proj = perspective_rh_zo(self.fov_y_rad, aspect.max(0.05), z_near, z_far);
        (mul_mat4(proj, view), eye)
    }

    /// Intersect a cursor pixel `(px_x, px_y)` inside a viewport `(width, height)` with the unit
    /// target sphere in Global mode, returning `(lon_deg, lat_deg)`.
    pub fn pick_sphere_lonlat(
        &self,
        px_x: f32,
        px_y: f32,
        width: f32,
        height: f32,
    ) -> Option<(f64, f64)> {
        if self.mode != ViewMode::Global || width <= 1.0 || height <= 1.0 {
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

        // Ray: P(t) = eye + t * ray_dir, |P(t)|^2 = 1.0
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
        let lat_deg = (hit[2].clamp(-1.0, 1.0) as f64).asin().to_degrees();
        let lon_deg = (hit[1] as f64).atan2(hit[0] as f64).to_degrees();
        Some((lon_deg, lat_deg))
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
                if width <= 1.0 || height <= 1.0 {
                    return None;
                }
                let ndc_x = 2.0 * (px_x / width) - 1.0;
                let ndc_y = 1.0 - 2.0 * (px_y / height);
                let aspect = width / height;
                let tan_half = (0.5 * self.fov_y_rad).tan();

                let (eye, target, up) = self.eye_target_up();
                let forward =
                    normalize3([target[0] - eye[0], target[1] - eye[1], target[2] - eye[2]]);
                let right = normalize3(cross3(forward, up));
                let cam_up = normalize3(cross3(right, forward));
                let ray_dir = normalize3([
                    forward[0]
                        + ndc_x * aspect * tan_half * right[0]
                        + ndc_y * tan_half * cam_up[0],
                    forward[1]
                        + ndc_x * aspect * tan_half * right[1]
                        + ndc_y * tan_half * cam_up[1],
                    forward[2]
                        + ndc_x * aspect * tan_half * right[2]
                        + ndc_y * tan_half * cam_up[2],
                ]);
                if ray_dir[2].abs() < 1.0e-5 {
                    return None;
                }
                let t = -eye[2] / ray_dir[2];
                if t <= 0.0 {
                    return None;
                }
                let x_norm = (eye[0] + t * ray_dir[0]) as f64;
                let y_norm = (eye[1] + t * ray_dir[1]) as f64;
                if x_norm.hypot(y_norm) > 2.2 {
                    return None;
                }

                let r0 = body_radius_m.max(1.0);
                let cap_scale_m = cap.radius_m.max(10.0);
                let lon0 = cap.lon_deg.to_radians();
                let lat0 = cap.lat_deg.to_radians();
                let (sin_lon, cos_lon) = lon0.sin_cos();
                let (sin_lat, cos_lat) = lat0.sin_cos();
                let east = [-sin_lon, cos_lon, 0.0];
                let north = [-sin_lat * cos_lon, -sin_lat * sin_lon, cos_lat];
                let up_vec = [cos_lat * cos_lon, cos_lat * sin_lon, sin_lat];

                let dx_m = x_norm * cap_scale_m;
                let dy_m = y_norm * cap_scale_m;
                let vx = up_vec[0] + (dx_m * east[0] + dy_m * north[0]) / r0;
                let vy = up_vec[1] + (dx_m * east[1] + dy_m * north[1]) / r0;
                let vz = up_vec[2] + (dx_m * east[2] + dy_m * north[2]) / r0;
                let norm = (vx * vx + vy * vy + vz * vz).sqrt();
                if norm <= 1e-12 {
                    return None;
                }
                let lat_deg = (vz / norm).clamp(-1.0, 1.0).asin().to_degrees();
                let lon_deg = (vy / norm).atan2(vx / norm).to_degrees();
                Some((lon_deg, lat_deg))
            }
        }
    }

    /// Directional sun vector in world space for the current mode given `sun_azimuth_deg`
    /// (`0°` = North, `90°` = East) and `sun_elevation_deg` (`0°..90°` above horizon).
    pub fn sun_direction(&self, sun_azimuth_deg: f32, sun_elevation_deg: f32) -> [f32; 3] {
        let az = sun_azimuth_deg.to_radians();
        let el = sun_elevation_deg.clamp(1.0, 90.0).to_radians();
        match self.mode {
            ViewMode::Local => {
                // ENU: +X = East, +Y = North, +Z = Up
                normalize3([el.cos() * az.sin(), el.cos() * az.cos(), el.sin()])
            }
            ViewMode::Global => {
                // Anchor directional light relative to the camera frame so rotating the globe
                // keeps consistent relief illumination across both hemispheres while responding
                // to the Sun Azimuth & Elevation sliders.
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

/// Great-circle distance (meters) between two `(lon_deg, lat_deg)` points on a sphere of `radius_m`.
pub fn spherical_distance_m(a: (f64, f64), b: (f64, f64), radius_m: f64) -> f64 {
    let (lon1, lat1) = (a.0.to_radians(), a.1.to_radians());
    let (lon2, lat2) = (b.0.to_radians(), b.1.to_radians());
    let dlat = lat2 - lat1;
    let dlon = lon2 - lon1;
    let h = (0.5 * dlat).sin().powi(2) + lat1.cos() * lat2.cos() * (0.5 * dlon).sin().powi(2);
    2.0 * radius_m * h.clamp(0.0, 1.0).sqrt().asin()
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
    let f = (0.5 * fov_y_rad.clamp(0.05, PI - 0.05)).tan().recip();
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
