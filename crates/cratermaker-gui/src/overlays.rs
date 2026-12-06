//! 3D GPU vector line overlays (`LineList`) projected onto either the Global Sphere
//! or the Local ENU terrain patch: Observed & Emplaced crater rims, Protected Zones,
//! Subsurface deposit boundaries, Active Analysis / Drawing regions, and Lat/Lon Graticule.

use crate::camera::{RegionCap, ViewMode};
use cratermaker_components::gis::geodesic_ellipse_lonlat;
use cratermaker_components::simulation::{
    ProtectedZoneSpec, RegionShape, SimCraterRecord, SubsurfaceDepositSpec,
};
use std::f64::consts::PI;

/// GPU line vertex (`28` bytes, `Pod + Zeroable`).
#[repr(C)]
#[derive(Copy, Clone, Debug, bytemuck::Pod, bytemuck::Zeroable)]
pub struct LineVertex {
    pub position: [f32; 3],
    pub color: [f32; 4],
}

/// User-controlled vector overlay visibility & filter settings (`Right Sidebar -> Vector Overlays`).
#[derive(Clone, Debug)]
pub struct OverlaySettings {
    pub show_observed_craters: bool,
    pub min_observed_diam_km: f32,
    pub show_emplaced_craters: bool,
    pub show_protected_zones: bool,
    pub show_material_regions: bool,
    pub show_analysis_region: bool,
    pub show_graticule: bool,
}

impl Default for OverlaySettings {
    fn default() -> Self {
        Self {
            show_observed_craters: true,
            min_observed_diam_km: 0.0,
            show_emplaced_craters: false,
            show_protected_zones: true,
            show_material_regions: true,
            show_analysis_region: true,
            show_graticule: false,
        }
    }
}

/// Inputs for constructing a frame's 3D vector line overlay buffer.
pub struct OverlayBuildContext<'a> {
    pub mode: ViewMode,
    pub local_cap: Option<RegionCap>,
    pub body_radius_m: f64,
    pub vertical_exag: f32,
    pub mean_elev_m: f64,
    pub settings: &'a OverlaySettings,
    pub observed_craters: &'a [SimCraterRecord],
    pub emplaced_craters: &'a [SimCraterRecord],
    pub selected_crater_id: Option<u64>,
    pub protected_zones: &'a [ProtectedZoneSpec],
    pub deposits: &'a [SubsurfaceDepositSpec],
    pub analysis_region: &'a RegionShape,
    /// Live cap being dragged (`Draw Cap` or `Emplace Crater` preview).
    pub live_cap_preview: Option<(RegionCap, [f32; 4])>,
    /// Live polygon vertices being clicked (`Draw Polygon` preview).
    pub live_polygon_vertices: &'a [(f64, f64)],
    pub cursor_lonlat: Option<(f64, f64)>,
    pub sample_elev: &'a dyn Fn(f64, f64) -> f64,
}

/// Build `LineList` vertex pairs (`2 * N_segments` vertices) for all enabled 3D overlays.
pub fn build_overlay_lines(ctx: &OverlayBuildContext<'_>) -> Vec<LineVertex> {
    let mut out = Vec::new();
    let r0 = ctx.body_radius_m.max(1.0);
    let exag = ctx.vertical_exag.max(0.0) as f64;

    let local_frame = match (ctx.mode, ctx.local_cap) {
        (ViewMode::Local, Some(cap)) => {
            let lon = cap.lon_deg.to_radians();
            let lat = cap.lat_deg.to_radians();
            let (slon, clon) = lon.sin_cos();
            let (slat, clat) = lat.sin_cos();
            let east = [-slon, clon, 0.0];
            let north = [-slat * clon, -slat * slon, clat];
            let up = [clat * clon, clat * slon, slat];
            let cos_thresh = ((cap.radius_m / r0) * 1.12).min(PI).cos();
            Some((east, north, up, cap.radius_m.max(10.0), cos_thresh))
        }
        _ => None,
    };

    let project = |lon_deg: f64, lat_deg: f64, lift_frac: f64| -> Option<[f32; 3]> {
        let lon = lon_deg.to_radians();
        let lat = lat_deg.to_radians();
        let (slat, clat) = lat.sin_cos();
        let (slon, clon) = lon.sin_cos();
        let u = [clat * clon, clat * slon, slat];

        if let Some((east, north, up, cap_scale_m, cos_thresh)) = local_frame {
            let dot = u[0] * up[0] + u[1] * up[1] + u[2] * up[2];
            if dot < cos_thresh {
                return None;
            }
            let elev = (ctx.sample_elev)(lon_deg, lat_deg);
            let dx = (u[0] - up[0]) * r0;
            let dy = (u[1] - up[1]) * r0;
            let dz = (u[2] - up[2]) * r0;
            let x = (dx * east[0] + dy * east[1] + dz * east[2]) / cap_scale_m;
            let y = (dx * north[0] + dy * north[1] + dz * north[2]) / cap_scale_m;
            let z = ((elev - ctx.mean_elev_m) * exag) / cap_scale_m + lift_frac;
            Some([x as f32, y as f32, z as f32])
        } else {
            let elev = (ctx.sample_elev)(lon_deg, lat_deg);
            let scale = ((r0 + exag * elev) / r0).max(0.05) + lift_frac;
            Some([
                (u[0] * scale) as f32,
                (u[1] * scale) as f32,
                (u[2] * scale) as f32,
            ])
        }
    };

    let push_polyline = |buf: &mut Vec<LineVertex>,
                         pts: &[(f64, f64)],
                         color: [f32; 4],
                         lift: f64,
                         closed: bool| {
        if pts.len() < 2 {
            return;
        }
        let n_seg = if closed { pts.len() } else { pts.len() - 1 };
        for i in 0..n_seg {
            let a = pts[i];
            let b = pts[(i + 1) % pts.len()];
            if let (Some(pa), Some(pb)) = (project(a.0, a.1, lift), project(b.0, b.1, lift)) {
                buf.push(LineVertex {
                    position: pa,
                    color,
                });
                buf.push(LineVertex {
                    position: pb,
                    color,
                });
            }
        }
    };

    // 1. Optional Lat/Lon Graticule (`30°` spacing)
    if ctx.settings.show_graticule {
        for lat_i in (-60..=60).step_by(30) {
            let lat = lat_i as f64;
            let color = if lat_i == 0 {
                [0.45, 0.62, 0.85, 0.55]
            } else {
                [0.35, 0.45, 0.62, 0.35]
            };
            let pts: Vec<(f64, f64)> = (0..120).map(|k| (-180.0 + 3.0 * (k as f64), lat)).collect();
            push_polyline(&mut out, &pts, color, 0.0012, true);
        }
        for lon_i in (-180..180).step_by(30) {
            let lon = lon_i as f64;
            let color = if lon_i == 0 {
                [0.45, 0.62, 0.85, 0.55]
            } else {
                [0.35, 0.45, 0.62, 0.35]
            };
            let pts: Vec<(f64, f64)> = (0..=60)
                .map(|k| (lon, -88.5 + (177.0 * (k as f64) / 60.0)))
                .collect();
            push_polyline(&mut out, &pts, color, 0.0012, false);
        }
    }

    let ellipse_pts = |lon: f64, lat: f64, a: f64, b: f64, ori: f64, n: usize| -> Vec<(f64, f64)> {
        let (lons, lats) = geodesic_ellipse_lonlat(lon, lat, a, b, ori, r0, n);
        lons.into_iter().zip(lats).collect()
    };

    // 2. Protected Zones (emerald green)
    if ctx.settings.show_protected_zones {
        for z in ctx.protected_zones {
            let ring = ellipse_pts(z.lon_deg, z.lat_deg, z.radius_m, z.radius_m, 0.0, 64);
            push_polyline(&mut out, &ring, [0.22, 0.90, 0.55, 0.88], 0.0020, true);
        }
    }

    // 3. Subsurface Material Regions (violet)
    if ctx.settings.show_material_regions {
        for dep in ctx.deposits {
            match &dep.shape {
                RegionShape::SphericalCap {
                    lon_deg,
                    lat_deg,
                    radius_m,
                } => {
                    let ring = ellipse_pts(*lon_deg, *lat_deg, *radius_m, *radius_m, 0.0, 64);
                    push_polyline(&mut out, &ring, [0.74, 0.48, 0.98, 0.85], 0.0020, true);
                }
                RegionShape::SphericalPolygon { vertices_lonlat } => {
                    let sub = subdivide_geodesic_polygon(vertices_lonlat, 12, true);
                    push_polyline(&mut out, &sub, [0.74, 0.48, 0.98, 0.85], 0.0020, true);
                }
                _ => {}
            }
        }
    }

    // 4. Emplaced Craters (coral/magenta)
    if ctx.settings.show_emplaced_craters {
        let min_d_m = (ctx.settings.min_observed_diam_km.max(0.0) as f64) * 1_000.0;
        for c in ctx.emplaced_craters.iter().take(1_500) {
            if c.diameter < min_d_m {
                continue;
            }
            let ring = ellipse_pts(
                c.longitude,
                c.latitude,
                c.semimajor_axis,
                c.semiminor_axis,
                c.orientation,
                36,
            );
            push_polyline(&mut out, &ring, [0.96, 0.42, 0.68, 0.78], 0.0018, true);
        }
    }

    // 5. Observed Craters (amber/gold; highlighted bright white-cyan when inspected)
    if ctx.settings.show_observed_craters {
        let min_d_m = (ctx.settings.min_observed_diam_km.max(0.0) as f64) * 1_000.0;
        for c in ctx.observed_craters.iter().take(2_500) {
            let d = c.effective_diameter_m();
            if d < min_d_m {
                continue;
            }
            let (lon, lat) = c.effective_lonlat();
            let sma = c.measured_semimajor_axis.unwrap_or(0.5 * d);
            let smi = c.measured_semiminor_axis.unwrap_or(0.5 * d);
            let ori = c.measured_orientation.unwrap_or(c.orientation);
            let is_sel = ctx.selected_crater_id == Some(c.id);
            let n_seg = if d > 0.08 * r0 || is_sel { 48 } else { 28 };
            let ring = ellipse_pts(lon, lat, sma, smi, ori, n_seg);
            let color = if is_sel {
                [0.25, 1.0, 0.95, 1.0]
            } else {
                [0.98, 0.78, 0.22, 0.85]
            };
            let lift = if is_sel { 0.0032 } else { 0.0020 };
            push_polyline(&mut out, &ring, color, lift, true);
        }
    }

    // 6. Active Analysis Region (cyan)
    if ctx.settings.show_analysis_region {
        match ctx.analysis_region {
            RegionShape::SphericalCap {
                lon_deg,
                lat_deg,
                radius_m,
            } => {
                let ring = ellipse_pts(*lon_deg, *lat_deg, *radius_m, *radius_m, 0.0, 72);
                push_polyline(&mut out, &ring, [0.18, 0.90, 1.0, 0.95], 0.0026, true);
            }
            RegionShape::SphericalPolygon { vertices_lonlat } => {
                let sub = subdivide_geodesic_polygon(vertices_lonlat, 14, true);
                push_polyline(&mut out, &sub, [0.18, 0.90, 1.0, 0.95], 0.0026, true);
            }
            _ => {}
        }
    }

    // 7. Live Cap / Crater Emplace Drag Preview
    if let Some((cap, color)) = ctx.live_cap_preview {
        let ring = ellipse_pts(
            cap.lon_deg,
            cap.lat_deg,
            cap.radius_m,
            cap.radius_m,
            0.0,
            72,
        );
        push_polyline(&mut out, &ring, color, 0.0032, true);
    }

    // 8. Live Spherical Polygon Drawing Preview (with cursor rubberband!)
    if !ctx.live_polygon_vertices.is_empty() {
        let mut preview_pts = ctx.live_polygon_vertices.to_vec();
        if let Some(cur) = ctx.cursor_lonlat {
            preview_pts.push(cur);
        }
        let closed = preview_pts.len() >= 3;
        let sub = subdivide_geodesic_polygon(&preview_pts, 12, closed);
        push_polyline(&mut out, &sub, [0.20, 0.96, 0.72, 0.96], 0.0034, closed);
    }

    out
}

/// Subdivide great-circle edges of a `(lon_deg, lat_deg)` polyline/polygon via slerp so edges curve
/// smoothly across the sphere rather than cutting chords through the interior.
fn subdivide_geodesic_polygon(
    verts: &[(f64, f64)],
    substeps: usize,
    closed: bool,
) -> Vec<(f64, f64)> {
    if verts.len() < 2 {
        return verts.to_vec();
    }
    let to_xyz = |(lo, la): (f64, f64)| -> [f64; 3] {
        let lo_r = lo.to_radians();
        let la_r = la.to_radians();
        let (sla, cla) = la_r.sin_cos();
        let (slo, clo) = lo_r.sin_cos();
        [cla * clo, cla * slo, sla]
    };
    let to_ll = |v: [f64; 3]| -> (f64, f64) {
        let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt().max(1e-15);
        (
            (v[1] / n).atan2(v[0] / n).to_degrees(),
            (v[2] / n).clamp(-1.0, 1.0).asin().to_degrees(),
        )
    };

    let n_seg = if closed { verts.len() } else { verts.len() - 1 };
    let steps = substeps.max(1);
    let mut out = Vec::with_capacity(n_seg * steps + 1);
    for i in 0..n_seg {
        let a = to_xyz(verts[i]);
        let b = to_xyz(verts[(i + 1) % verts.len()]);
        for s in 0..steps {
            let t = (s as f64) / (steps as f64);
            let p = [
                (1.0 - t) * a[0] + t * b[0],
                (1.0 - t) * a[1] + t * b[1],
                (1.0 - t) * a[2] + t * b[2],
            ];
            out.push(to_ll(p));
        }
    }
    if !closed && let Some(&last) = verts.last() {
        out.push(last);
    }
    out
}
