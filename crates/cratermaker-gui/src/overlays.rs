//! 3D GPU vector line overlays (`LineList`) projected onto either the Global Sphere
//! or the Local ENU terrain patch: Observed & Emplaced crater rims, Protected Zones,
//! Subsurface deposit boundaries, User Caps & Polygons, Borehole markers, Selection
//! highlights, and the live `Emplace` crater circle pointer.

use crate::SelectedItem;
use crate::camera::{RegionCap, ViewMode};
use cratermaker_core::gis::geodesic_ellipse_lonlat;
use cratermaker_core::simulation::{
    ProtectedZoneSpec, RegionShape, SimCraterRecord, SubsurfaceDepositSpec,
};
use cratermaker_core::surface::{
    LocalTangentFrame, lonlat_deg_to_unit_xyz, subdivide_geodesic_polygon,
};

const LOCAL_OVERLAY_HORIZON_MARGIN: f64 = 1.15;
const MIN_GLOBAL_RADIAL_SCALE: f64 = 0.05;

const LIFT_GRATICULE: f64 = 0.0012;
const LIFT_SUBTLE: f64 = 0.0018;
const LIFT_STANDARD: f64 = 0.0020;
const LIFT_ANALYSIS: f64 = 0.0024;
const LIFT_USER_SHAPE: f64 = 0.0026;
const LIFT_PREVIEW: f64 = 0.0036;
const LIFT_BOREHOLE: f64 = 0.0038;
const LIFT_SELECTED_RING: f64 = 0.0040;
const LIFT_HIGHLIGHT_OUTER: f64 = 0.0042;
const LIFT_HIGHLIGHT_POLY: f64 = 0.0043;
const LIFT_HIGHLIGHT_INNER: f64 = 0.0044;
const LIFT_HIGHLIGHT_CROSSHAIR: f64 = 0.0045;

const GRATICULE_STEP_DEG: i32 = 30;
const GRATICULE_MAX_LAT_DEG: i32 = 60;
const GRATICULE_LON_SAMPLES: usize = 120;
const GRATICULE_MERIDIAN_SAMPLES: usize = 60;
const GRATICULE_POLE_LIMIT_DEG: f64 = 88.5;

const CAP_HIGHLIGHT_SEGMENTS: usize = 72;
const CAP_RING_SEGMENTS: usize = 64;
const BOREHOLE_RING_SEGMENTS: usize = 32;
const EMPLACED_CRATER_SEGMENTS: usize = 36;
const LARGE_CRATER_SEGMENTS: usize = 48;
const SMALL_CRATER_SEGMENTS: usize = 28;
const POLYGON_EDGE_SUBSTEPS: usize = 12;
const USER_POLYGON_SUBSTEPS: usize = 14;

const MAX_RENDERED_EMPLACED_CRATERS: usize = 1_500;
const MAX_RENDERED_OBSERVED_CRATERS: usize = 2_500;

const COLOR_SELECTION_GOLD: [f32; 4] = [1.0, 0.94, 0.22, 1.0];
const COLOR_SELECTION_WHITE: [f32; 4] = [1.0, 1.0, 1.0, 0.92];
const COLOR_GRATICULE_PRIMARY: [f32; 4] = [0.45, 0.62, 0.85, 0.55];
const COLOR_GRATICULE_SECONDARY: [f32; 4] = [0.35, 0.45, 0.62, 0.35];
const COLOR_NATIVE_LOCAL_CAP: [f32; 4] = [0.45, 0.78, 1.0, 0.65];
const COLOR_PROTECTED_ZONE: [f32; 4] = [0.22, 0.90, 0.55, 0.88];
const COLOR_MATERIAL_REGION: [f32; 4] = [0.74, 0.48, 0.98, 0.85];
const COLOR_EMPLACED_CRATER: [f32; 4] = [0.96, 0.42, 0.68, 0.78];
const COLOR_OBSERVED_CRATER: [f32; 4] = [0.98, 0.78, 0.22, 0.85];
const COLOR_USER_CAP: [f32; 4] = [0.18, 0.88, 1.0, 0.92];
const COLOR_USER_POLYGON: [f32; 4] = [0.20, 0.94, 0.76, 0.92];
const COLOR_ANALYSIS_REGION: [f32; 4] = [0.18, 0.90, 1.0, 0.85];
const COLOR_BOREHOLE_IDLE: [f32; 4] = [1.0, 0.56, 0.18, 0.95];
const COLOR_EMPLACE_RETICLE: [f32; 4] = [0.98, 0.26, 0.26, 0.98];
const COLOR_EMPLACE_CROSSHAIR: [f32; 4] = [1.0, 0.72, 0.72, 0.96];
const COLOR_LIVE_POLYGON: [f32; 4] = [0.20, 0.96, 0.72, 0.96];

/// GPU line vertex (`28` bytes, `Pod + Zeroable`).
#[repr(C)]
#[derive(Copy, Clone, Debug, bytemuck::Pod, bytemuck::Zeroable)]
pub struct LineVertex {
    /// 3D world-space position (`[x, y, z]`).
    pub position: [f32; 3],
    /// Linear/sRGB RGBA vertex color (`[r, g, b, a]`).
    pub color: [f32; 4],
}

/// User-controlled vector overlay visibility and filter settings (`Right Sidebar -> Vector Overlays`).
#[derive(Clone, Debug)]
pub struct OverlaySettings {
    /// Whether observed crater rim ellipses are rendered.
    pub show_observed_craters: bool,
    /// Minimum crater diameter threshold in kilometers for crater rim overlays.
    pub min_observed_diam_km: f32,
    /// Whether newly emplaced crater rim ellipses are rendered.
    pub show_emplaced_craters: bool,
    /// Whether protected exclusion zone circles are rendered.
    pub show_protected_zones: bool,
    /// Whether subsurface deposit cap/polygon boundaries are rendered.
    pub show_material_regions: bool,
    /// Whether the active CSFD analysis region boundary is rendered.
    pub show_analysis_region: bool,
    /// Whether the 30-degree latitude/longitude graticule is rendered.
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
    /// Active Global or Local projection mode.
    pub mode: ViewMode,
    /// Active spherical cap defining the Local ENU patch, if any.
    pub local_cap: Option<RegionCap>,
    /// Native `"local"` cap of a `HiResLocal` or `DataSurface` mesh, if any.
    pub native_local_cap: Option<RegionCap>,
    /// Mean target body radius in meters.
    pub body_radius_m: f64,
    /// Vertical relief exaggeration factor.
    pub vertical_exag: f32,
    /// Mean terrain elevation in meters of the active mesh patch.
    pub mean_elev_m: f64,
    /// Visibility toggles and diameter filter settings.
    pub settings: &'a OverlaySettings,
    /// Observable craters at the active interval.
    pub observed_craters: &'a [SimCraterRecord],
    /// Newly emplaced craters at the active interval.
    pub emplaced_craters: &'a [SimCraterRecord],
    /// Configured Quasi-MC protected zones.
    pub protected_zones: &'a [ProtectedZoneSpec],
    /// Configured regional subsurface deposits.
    pub deposits: &'a [SubsurfaceDepositSpec],
    /// User-drawn selection/analysis caps.
    pub user_caps: &'a [RegionCap],
    /// User-drawn spherical polygons.
    pub user_polygons: &'a [Vec<(f64, f64)>],
    /// Currently inspected surface borehole coordinates `(lon_deg, lat_deg)`.
    pub borehole_lonlat: Option<(f64, f64)>,
    /// Currently selected 3D viewport items.
    pub selected_items: &'a [SelectedItem],
    /// Active CSFD counting region shape.
    pub analysis_region: &'a RegionShape,
    /// Live cap being dragged (`Draw Cap` preview).
    pub live_cap_preview: Option<(RegionCap, [f32; 4])>,
    /// Live `Emplace` targeting circle pointer tracking cursor / manual crater parameters.
    pub emplace_cursor_cap: Option<RegionCap>,
    /// Live polygon vertices being clicked (`Draw Polygon` preview).
    pub live_polygon_vertices: &'a [(f64, f64)],
    /// Current hovered surface `(lon_deg, lat_deg)`, if any.
    pub cursor_lonlat: Option<(f64, f64)>,
    /// Terrain elevation sampler `(lon_deg, lat_deg) -> elev_m`.
    pub sample_elev: &'a dyn Fn(f64, f64) -> f64,
}

/// Build `LineList` vertex pairs (`2 * N_segments` vertices) for all enabled 3D overlays.
pub fn build_overlay_lines(ctx: &OverlayBuildContext<'_>) -> Vec<LineVertex> {
    let mut out = Vec::new();
    let r0 = ctx.body_radius_m.max(1.0);
    let exag = ctx.vertical_exag.max(0.0) as f64;

    let local_frame = match (ctx.mode, ctx.local_cap) {
        (ViewMode::Local, Some(cap)) => {
            let frame = LocalTangentFrame::new(cap.lon_deg, cap.lat_deg, cap.radius_m, r0);
            let cos_thresh = frame.cos_horizon_threshold(LOCAL_OVERLAY_HORIZON_MARGIN);
            Some((frame, cos_thresh))
        }
        _ => None,
    };

    let project = |lon_deg: f64, lat_deg: f64, lift_frac: f64| -> Option<[f32; 3]> {
        let u = lonlat_deg_to_unit_xyz(lon_deg, lat_deg);
        if let Some((ref frame, cos_thresh)) = local_frame {
            let dot = u[0] * frame.up[0] + u[1] * frame.up[1] + u[2] * frame.up[2];
            if dot < cos_thresh {
                return None;
            }
            let elev = (ctx.sample_elev)(lon_deg, lat_deg);
            let mut p = frame.project_lonlat_norm(lon_deg, lat_deg, elev, ctx.mean_elev_m, exag)?;
            p[2] += lift_frac as f32;
            Some(p)
        } else {
            let elev = (ctx.sample_elev)(lon_deg, lat_deg);
            let scale = ((r0 + exag * elev) / r0).max(MIN_GLOBAL_RADIAL_SCALE) + lift_frac;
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

    let ellipse_pts = |lon: f64, lat: f64, a: f64, b: f64, ori: f64, n: usize| -> Vec<(f64, f64)> {
        let (lons, lats) = geodesic_ellipse_lonlat(lon, lat, a, b, ori, r0, n);
        lons.into_iter().zip(lats).collect()
    };

    let push_crosshair =
        |buf: &mut Vec<LineVertex>, lon: f64, lat: f64, arm_m: f64, color: [f32; 4], lift: f64| {
            let dlat = (arm_m / r0).to_degrees().clamp(0.02, 12.0);
            let cos_lat = lat.to_radians().cos().abs().max(0.08);
            let dlon = (dlat / cos_lat).clamp(0.02, 25.0);
            let ns = [
                (lon, (lat - dlat).clamp(-89.8, 89.8)),
                (lon, (lat + dlat).clamp(-89.8, 89.8)),
            ];
            let ew = [(lon - dlon, lat), (lon + dlon, lat)];
            push_polyline(buf, &ns, color, lift, false);
            push_polyline(buf, &ew, color, lift, false);
        };

    let push_selected_cap_highlight = |buf: &mut Vec<LineVertex>, cap: RegionCap| {
        let outer = ellipse_pts(
            cap.lon_deg,
            cap.lat_deg,
            cap.radius_m,
            cap.radius_m,
            0.0,
            CAP_HIGHLIGHT_SEGMENTS,
        );
        let inner_r = (cap.radius_m * 0.965).max(50.0);
        let inner = ellipse_pts(
            cap.lon_deg,
            cap.lat_deg,
            inner_r,
            inner_r,
            0.0,
            CAP_HIGHLIGHT_SEGMENTS,
        );
        push_polyline(
            buf,
            &outer,
            COLOR_SELECTION_GOLD,
            LIFT_HIGHLIGHT_OUTER,
            true,
        );
        push_polyline(
            buf,
            &inner,
            COLOR_SELECTION_WHITE,
            LIFT_HIGHLIGHT_INNER,
            true,
        );
        push_crosshair(
            buf,
            cap.lon_deg,
            cap.lat_deg,
            (cap.radius_m * 0.14).max(0.004 * r0),
            COLOR_SELECTION_GOLD,
            LIFT_HIGHLIGHT_CROSSHAIR,
        );
    };

    let is_selected = |item: SelectedItem| ctx.selected_items.contains(&item);

    // 1. Optional Lat/Lon Graticule (`30°` spacing)
    if ctx.settings.show_graticule {
        let lon_step_deg = 360.0 / (GRATICULE_LON_SAMPLES as f64);
        for lat_i in
            (-GRATICULE_MAX_LAT_DEG..=GRATICULE_MAX_LAT_DEG).step_by(GRATICULE_STEP_DEG as usize)
        {
            let lat = lat_i as f64;
            let color = if lat_i == 0 {
                COLOR_GRATICULE_PRIMARY
            } else {
                COLOR_GRATICULE_SECONDARY
            };
            let pts: Vec<(f64, f64)> = (0..GRATICULE_LON_SAMPLES)
                .map(|k| (-180.0 + lon_step_deg * (k as f64), lat))
                .collect();
            push_polyline(&mut out, &pts, color, LIFT_GRATICULE, true);
        }
        let span_lat = 2.0 * GRATICULE_POLE_LIMIT_DEG;
        for lon_i in (-180..180).step_by(GRATICULE_STEP_DEG as usize) {
            let lon = lon_i as f64;
            let color = if lon_i == 0 {
                COLOR_GRATICULE_PRIMARY
            } else {
                COLOR_GRATICULE_SECONDARY
            };
            let pts: Vec<(f64, f64)> = (0..=GRATICULE_MERIDIAN_SAMPLES)
                .map(|k| {
                    (
                        lon,
                        -GRATICULE_POLE_LIMIT_DEG
                            + span_lat * (k as f64) / (GRATICULE_MERIDIAN_SAMPLES as f64),
                    )
                })
                .collect();
            push_polyline(&mut out, &pts, color, LIFT_GRATICULE, false);
        }
    }

    // 1b. Native Local Region outline in Global view (when present)
    if ctx.mode == ViewMode::Global
        && let Some(ncap) = ctx.native_local_cap
    {
        let ring = ellipse_pts(
            ncap.lon_deg,
            ncap.lat_deg,
            ncap.radius_m,
            ncap.radius_m,
            0.0,
            CAP_RING_SEGMENTS,
        );
        push_polyline(&mut out, &ring, COLOR_NATIVE_LOCAL_CAP, LIFT_SUBTLE, true);
        if is_selected(SelectedItem::NativeLocalCap) {
            push_selected_cap_highlight(&mut out, ncap);
        }
    }

    // 2. Protected Zones (emerald green)
    if ctx.settings.show_protected_zones {
        for (idx, z) in ctx.protected_zones.iter().enumerate() {
            let ring = ellipse_pts(
                z.lon_deg,
                z.lat_deg,
                z.radius_m,
                z.radius_m,
                0.0,
                CAP_RING_SEGMENTS,
            );
            push_polyline(&mut out, &ring, COLOR_PROTECTED_ZONE, LIFT_STANDARD, true);
            if is_selected(SelectedItem::ProtectedZone(idx)) {
                push_selected_cap_highlight(
                    &mut out,
                    RegionCap {
                        lon_deg: z.lon_deg,
                        lat_deg: z.lat_deg,
                        radius_m: z.radius_m,
                    },
                );
            }
        }
    }

    // 3. Subsurface Material Regions (violet)
    if ctx.settings.show_material_regions {
        for (idx, dep) in ctx.deposits.iter().enumerate() {
            let sel = is_selected(SelectedItem::MaterialDeposit(idx));
            match &dep.shape {
                RegionShape::SphericalCap {
                    lon_deg,
                    lat_deg,
                    radius_m,
                } => {
                    let ring = ellipse_pts(
                        *lon_deg,
                        *lat_deg,
                        *radius_m,
                        *radius_m,
                        0.0,
                        CAP_RING_SEGMENTS,
                    );
                    push_polyline(&mut out, &ring, COLOR_MATERIAL_REGION, LIFT_STANDARD, true);
                    if sel {
                        push_selected_cap_highlight(
                            &mut out,
                            RegionCap {
                                lon_deg: *lon_deg,
                                lat_deg: *lat_deg,
                                radius_m: *radius_m,
                            },
                        );
                    }
                }
                RegionShape::SphericalPolygon { vertices_lonlat } => {
                    let sub =
                        subdivide_geodesic_polygon(vertices_lonlat, POLYGON_EDGE_SUBSTEPS, true);
                    push_polyline(&mut out, &sub, COLOR_MATERIAL_REGION, LIFT_STANDARD, true);
                    if sel {
                        push_polyline(
                            &mut out,
                            &sub,
                            COLOR_SELECTION_GOLD,
                            LIFT_HIGHLIGHT_POLY,
                            true,
                        );
                    }
                }
                _ => {}
            }
        }
    }

    // 4. Emplaced Craters (coral/magenta; highlighted gold-white if selected and not already drawn in Observed)
    if ctx.settings.show_emplaced_craters {
        let min_d_m = (ctx.settings.min_observed_diam_km.max(0.0) as f64) * 1_000.0;
        for c in ctx
            .emplaced_craters
            .iter()
            .take(MAX_RENDERED_EMPLACED_CRATERS)
        {
            if c.diameter < min_d_m {
                continue;
            }
            let is_sel = is_selected(SelectedItem::Crater(c.id))
                && !(ctx.settings.show_observed_craters
                    && ctx.observed_craters.iter().any(|o| o.id == c.id));
            let n_seg = if is_sel {
                LARGE_CRATER_SEGMENTS
            } else {
                EMPLACED_CRATER_SEGMENTS
            };
            let ring = ellipse_pts(
                c.longitude,
                c.latitude,
                c.semimajor_axis,
                c.semiminor_axis,
                c.orientation,
                n_seg,
            );
            if is_sel {
                push_polyline(
                    &mut out,
                    &ring,
                    [1.0, 0.96, 0.28, 1.0],
                    LIFT_SELECTED_RING,
                    true,
                );
                push_crosshair(
                    &mut out,
                    c.longitude,
                    c.latitude,
                    (0.18 * c.diameter).max(500.0),
                    [1.0, 1.0, 1.0, 0.95],
                    LIFT_HIGHLIGHT_OUTER,
                );
            } else {
                push_polyline(&mut out, &ring, COLOR_EMPLACED_CRATER, LIFT_SUBTLE, true);
            }
        }
    }

    // 5. Observed Craters (amber/gold; highlighted bright gold-white when selected)
    if ctx.settings.show_observed_craters {
        let min_d_m = (ctx.settings.min_observed_diam_km.max(0.0) as f64) * 1_000.0;
        for c in ctx
            .observed_craters
            .iter()
            .take(MAX_RENDERED_OBSERVED_CRATERS)
        {
            let d = c.effective_diameter_m();
            if d < min_d_m {
                continue;
            }
            let (lon, lat) = c.effective_lonlat();
            let sma = c.measured_semimajor_axis.unwrap_or(0.5 * d);
            let smi = c.measured_semiminor_axis.unwrap_or(0.5 * d);
            let ori = c.measured_orientation.unwrap_or(c.orientation);
            let is_sel = is_selected(SelectedItem::Crater(c.id));
            let n_seg = if d > 0.08 * r0 || is_sel {
                LARGE_CRATER_SEGMENTS
            } else {
                SMALL_CRATER_SEGMENTS
            };
            let ring = ellipse_pts(lon, lat, sma, smi, ori, n_seg);
            if is_sel {
                push_polyline(
                    &mut out,
                    &ring,
                    [1.0, 0.96, 0.28, 1.0],
                    LIFT_SELECTED_RING,
                    true,
                );
                push_crosshair(
                    &mut out,
                    lon,
                    lat,
                    (0.18 * d).max(500.0),
                    [1.0, 1.0, 1.0, 0.95],
                    LIFT_HIGHLIGHT_OUTER,
                );
            } else {
                push_polyline(&mut out, &ring, COLOR_OBSERVED_CRATER, LIFT_STANDARD, true);
            }
        }
    }

    // 6. User-Drawn Caps & Polygons
    for (idx, &cap) in ctx.user_caps.iter().enumerate() {
        let ring = ellipse_pts(
            cap.lon_deg,
            cap.lat_deg,
            cap.radius_m,
            cap.radius_m,
            0.0,
            CAP_HIGHLIGHT_SEGMENTS,
        );
        push_polyline(&mut out, &ring, COLOR_USER_CAP, LIFT_USER_SHAPE, true);
        if is_selected(SelectedItem::UserCap(idx)) {
            push_selected_cap_highlight(&mut out, cap);
        }
    }

    for (idx, verts) in ctx.user_polygons.iter().enumerate() {
        let sub = subdivide_geodesic_polygon(verts, USER_POLYGON_SUBSTEPS, true);
        push_polyline(&mut out, &sub, COLOR_USER_POLYGON, LIFT_USER_SHAPE, true);
        if is_selected(SelectedItem::UserPolygon(idx)) {
            push_polyline(
                &mut out,
                &sub,
                COLOR_SELECTION_GOLD,
                LIFT_HIGHLIGHT_POLY,
                true,
            );
            for &(vlon, vlat) in verts {
                push_crosshair(
                    &mut out,
                    vlon,
                    vlat,
                    (0.008 * r0).max(400.0),
                    [1.0, 1.0, 1.0, 0.96],
                    LIFT_HIGHLIGHT_CROSSHAIR,
                );
            }
        }
    }

    // 6b. Active Analysis Region (if distinct from user_caps / user_polygons)
    if ctx.settings.show_analysis_region {
        match ctx.analysis_region {
            RegionShape::SphericalCap {
                lon_deg,
                lat_deg,
                radius_m,
            } => {
                let already_drawn = ctx.user_caps.iter().any(|c| {
                    (c.lon_deg - lon_deg).abs() < 1e-4
                        && (c.lat_deg - lat_deg).abs() < 1e-4
                        && (c.radius_m - radius_m).abs() < 1.0
                });
                if !already_drawn {
                    let ring = ellipse_pts(
                        *lon_deg,
                        *lat_deg,
                        *radius_m,
                        *radius_m,
                        0.0,
                        CAP_HIGHLIGHT_SEGMENTS,
                    );
                    push_polyline(&mut out, &ring, COLOR_ANALYSIS_REGION, LIFT_ANALYSIS, true);
                }
            }
            RegionShape::SphericalPolygon { vertices_lonlat }
                if !ctx.user_polygons.contains(vertices_lonlat) =>
            {
                let sub = subdivide_geodesic_polygon(vertices_lonlat, USER_POLYGON_SUBSTEPS, true);
                push_polyline(&mut out, &sub, COLOR_ANALYSIS_REGION, LIFT_ANALYSIS, true);
            }
            _ => {}
        }
    }

    // 7. Borehole / Inspected Surface Point Marker
    if let Some((blon, blat)) = ctx.borehole_lonlat {
        let marker_r = match (ctx.mode, ctx.local_cap) {
            (ViewMode::Local, Some(cap)) => (cap.radius_m * 0.028).max(50.0),
            _ => (0.014 * r0).max(500.0),
        };
        let sel = is_selected(SelectedItem::Borehole)
            || ctx
                .selected_items
                .iter()
                .any(|s| matches!(s, SelectedItem::Face(_)));
        let ring = ellipse_pts(blon, blat, marker_r, marker_r, 0.0, BOREHOLE_RING_SEGMENTS);
        let col = if sel {
            COLOR_SELECTION_GOLD
        } else {
            COLOR_BOREHOLE_IDLE
        };
        push_polyline(&mut out, &ring, col, LIFT_BOREHOLE, true);
        push_crosshair(
            &mut out,
            blon,
            blat,
            marker_r * 1.45,
            col,
            LIFT_SELECTED_RING,
        );
    }

    // 8. Live Cap Drag Preview (`Draw Cap`)
    if let Some((cap, color)) = ctx.live_cap_preview {
        let ring = ellipse_pts(
            cap.lon_deg,
            cap.lat_deg,
            cap.radius_m,
            cap.radius_m,
            0.0,
            CAP_HIGHLIGHT_SEGMENTS,
        );
        push_polyline(&mut out, &ring, color, LIFT_PREVIEW, true);
        push_crosshair(
            &mut out,
            cap.lon_deg,
            cap.lat_deg,
            (cap.radius_m * 0.12).max(200.0),
            color,
            LIFT_BOREHOLE,
        );
    }

    // 9. Special `Emplace` Circle Pointer Reticle (red targeting circle + crosshair)
    if let Some(ecap) = ctx.emplace_cursor_cap {
        let ring = ellipse_pts(
            ecap.lon_deg,
            ecap.lat_deg,
            ecap.radius_m,
            ecap.radius_m,
            0.0,
            CAP_HIGHLIGHT_SEGMENTS,
        );
        push_polyline(
            &mut out,
            &ring,
            COLOR_EMPLACE_RETICLE,
            LIFT_HIGHLIGHT_OUTER,
            true,
        );
        push_crosshair(
            &mut out,
            ecap.lon_deg,
            ecap.lat_deg,
            (ecap.radius_m * 0.18).max(150.0),
            COLOR_EMPLACE_CROSSHAIR,
            LIFT_HIGHLIGHT_INNER,
        );
    }

    // 10. Live Spherical Polygon Drawing Preview (with cursor rubberband)
    if !ctx.live_polygon_vertices.is_empty() {
        let mut preview_pts = ctx.live_polygon_vertices.to_vec();
        if let Some(cur) = ctx.cursor_lonlat {
            preview_pts.push(cur);
        }
        let closed = preview_pts.len() >= 3;
        let sub = subdivide_geodesic_polygon(&preview_pts, POLYGON_EDGE_SUBSTEPS, closed);
        push_polyline(&mut out, &sub, COLOR_LIVE_POLYGON, LIFT_PREVIEW, closed);
    }

    out
}
