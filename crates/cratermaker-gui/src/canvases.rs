//! 2D telemetry canvases (`iced::widget::canvas`) for the Right Sidebar:
//! 1. **1D Borehole Stratigraphy Column** ([`BoreholeViewData`] + [`borehole_canvas_widget`]).
//! 2. **Quick-Look Log-Log CSFD / R-Plot** ([`CsfdStats`] + [`csfd_canvas_widget`]).

use crate::camera::RegionCap;
use cratermaker_core::counting::sfd::{SfdSummaryMode, compute_sfd_summary};
use cratermaker_core::simulation::{
    RegionShape, SimCraterRecord, Simulation, spherical_cap_area_m2, spherical_polygon_area_m2,
};
use cratermaker_core::subsurface::{
    DEFAULT_REGOLITH_THRESHOLD, extract_regolith_fallback_borehole,
};
use cratermaker_core::target::surface_area;
use iced::mouse;
use iced::widget::canvas::{self, Canvas, Frame, Geometry, Path, Stroke};
use iced::{Color, Element, Length, Point, Rectangle, Renderer, Size, Theme};

const DEFAULT_BEDROCK_COLOR_RGB: [f32; 3] = [0.46, 0.48, 0.54];
const BOREHOLE_CANVAS_HEIGHT: f32 = 138.0;
const BOREHOLE_TOP_PAD: f32 = 14.0;
const BOREHOLE_BASEMENT_HEIGHT: f32 = 24.0;
const BOREHOLE_BOTTOM_PAD: f32 = 10.0;
const BOREHOLE_MIN_COLUMN_HEIGHT: f32 = 32.0;
const BOREHOLE_COL_X: f32 = 46.0;
const BOREHOLE_COL_WIDTH: f32 = 42.0;
const BOREHOLE_LABEL_GAP: f32 = 8.0;
const BOREHOLE_MIN_LABEL_STEP_Y: f32 = 12.0;
const BOREHOLE_STIPPLE_STEP_Y: f32 = 5.0;
const BOREHOLE_BASEMENT_SHADE: f32 = 0.82;
const FALLBACK_SCALE_DEPTH_M: f64 = 10.0;

const CSFD_CANVAS_HEIGHT: f32 = 152.0;
const CSFD_PAD_LEFT: f32 = 44.0;
const CSFD_PAD_RIGHT: f32 = 10.0;
const CSFD_PAD_TOP: f32 = 12.0;
const CSFD_PAD_BOTTOM: f32 = 26.0;
const CSFD_MIN_PLOT_SIZE: f32 = 20.0;
const CSFD_MARKER_RADIUS: f32 = 2.7;

/// Single stratigraphic layer (ordered top-down from `0 m` surface) for 1D borehole display.
#[derive(Clone, Debug)]
pub struct BoreholeLayerItem {
    /// Dominant material label (including percentage when mixed).
    pub material_name: String,
    /// Layer thickness in meters.
    pub thickness_m: f64,
    /// Depth of layer top below surface in meters.
    pub depth_top_m: f64,
    /// Depth of layer base below surface in meters.
    pub depth_bottom_m: f64,
    /// Fragmented regolith/breccia fraction (`0.0..=1.0`).
    pub fragmented: f64,
    /// Blended display RGB color (`0.0..=1.0`).
    pub color_rgb: [f32; 3],
}

/// Extracted 1D borehole stratigraphic column at an inspected mesh face.
#[derive(Clone, Debug)]
pub struct BoreholeViewData {
    /// Mesh face index.
    pub face_idx: usize,
    /// Face centroid longitude in degrees.
    pub lon_deg: f64,
    /// Face centroid latitude in degrees.
    pub lat_deg: f64,
    /// Surface elevation in meters.
    pub elevation_m: f64,
    /// Surficial regolith thickness in meters.
    pub regolith_m: f64,
    /// Total explicit layer depth above basement in meters.
    pub total_depth_m: f64,
    /// Underlying semi-infinite basement material name.
    pub basement_name: String,
    /// Fragmented fraction of the basement lithology.
    pub basement_fragmented: f64,
    /// Display RGB color of the basement block.
    pub basement_color_rgb: [f32; 3],
    /// Explicit stratigraphic layers ordered from surface downward.
    pub layers_top_down: Vec<BoreholeLayerItem>,
}

/// Deterministic geological palette color for named materials.
pub fn material_color_rgb(name: &str, idx_hint: usize) -> [f32; 3] {
    let lower = name.to_ascii_lowercase();
    if lower.contains("mare") || lower.contains("basalt") {
        [0.34, 0.38, 0.50]
    } else if lower.contains("highland") || lower.contains("anorth") {
        [0.76, 0.75, 0.70]
    } else if lower.contains("melt") || lower.contains("glass") {
        [0.92, 0.44, 0.24]
    } else if lower.contains("breccia") {
        [0.68, 0.54, 0.38]
    } else if lower.contains("ejecta") || lower.contains("regolith") {
        [0.62, 0.66, 0.52]
    } else if lower.contains("ice") || lower.contains("water") {
        [0.44, 0.78, 0.94]
    } else {
        const PALETTE: [[f32; 3]; 6] = [
            [0.48, 0.72, 0.88],
            [0.86, 0.68, 0.34],
            [0.54, 0.82, 0.58],
            [0.78, 0.52, 0.84],
            [0.90, 0.52, 0.56],
            [0.50, 0.82, 0.78],
        ];
        PALETTE[idx_hint % PALETTE.len()]
    }
}

/// Extract a 1D borehole stratigraphic column at `face_idx` from a live [`Simulation`]
/// by adapting `cratermaker_core::subsurface::BoreholeSummary` to UI palette colors.
pub fn extract_borehole_from_sim(sim: &Simulation, face_idx: usize) -> Option<BoreholeViewData> {
    if face_idx >= sim.grid.n_face {
        return None;
    }
    let lon_deg = sim.grid.face_lon[face_idx];
    let lat_deg = sim.grid.face_lat[face_idx];
    let elevation_m = sim
        .face_elevation_slice()
        .get(face_idx)
        .copied()
        .unwrap_or(0.0);
    let regolith_m = sim
        .regolith_thickness_slice()
        .get(face_idx)
        .copied()
        .unwrap_or(0.0);

    let summary = sim
        .composition
        .as_ref()
        .and_then(|stack| stack.extract_borehole(face_idx))
        .unwrap_or_else(|| {
            extract_regolith_fallback_borehole(face_idx, regolith_m, &sim.config.target.material)
        });

    let basement_fragmented = sim
        .composition
        .as_ref()
        .and_then(|stack| stack.columns.get(face_idx))
        .map_or(0.0, |col| col.basement_fragmented);

    let basement_color_rgb = match summary.basement_material_index {
        Some(idx) => material_color_rgb(&summary.basement_name, idx),
        None => DEFAULT_BEDROCK_COLOR_RGB,
    };

    let layers_top_down = summary
        .layers
        .into_iter()
        .map(|layer| {
            let color_rgb = if let Some(ref stack) = sim.composition
                && layer.material_fractions.len() == stack.materials.len()
            {
                let mut rgb = [0.0_f32; 3];
                for (m_i, &frac) in layer.material_fractions.iter().enumerate() {
                    let w = frac.max(0.0) as f32;
                    let c = material_color_rgb(&stack.materials[m_i].name, m_i);
                    rgb[0] += c[0] * w;
                    rgb[1] += c[1] * w;
                    rgb[2] += c[2] * w;
                }
                rgb
            } else {
                material_color_rgb(
                    &layer.material_name,
                    layer.dominant_material_index.unwrap_or(0),
                )
            };
            BoreholeLayerItem {
                material_name: layer.material_name,
                thickness_m: layer.thickness_m,
                depth_top_m: layer.depth_top_m,
                depth_bottom_m: layer.depth_bottom_m,
                fragmented: layer.fragmented,
                color_rgb,
            }
        })
        .collect();

    Some(BoreholeViewData {
        face_idx,
        lon_deg,
        lat_deg,
        elevation_m,
        regolith_m,
        total_depth_m: summary.total_depth_m,
        basement_name: summary.basement_name,
        basement_fragmented,
        basement_color_rgb,
        layers_top_down,
    })
}

/// Build the `iced::widget::Canvas` element rendering a 1D borehole core column.
pub fn borehole_canvas_widget<'a, Message: 'a>(data: &BoreholeViewData) -> Element<'a, Message> {
    Canvas::new(BoreholeCanvasProgram { data: data.clone() })
        .width(Length::Fill)
        .height(Length::Fixed(BOREHOLE_CANVAS_HEIGHT))
        .into()
}

struct BoreholeCanvasProgram {
    data: BoreholeViewData,
}

impl<Message> canvas::Program<Message> for BoreholeCanvasProgram {
    type State = ();

    fn draw(
        &self,
        _state: &Self::State,
        renderer: &Renderer,
        theme: &Theme,
        bounds: Rectangle,
        _cursor: mouse::Cursor,
    ) -> Vec<Geometry> {
        let mut frame = Frame::new(renderer, bounds.size());
        let w = bounds.width;
        let h = bounds.height;
        let ext = theme.extended_palette();

        frame.fill_rectangle(Point::ORIGIN, Size::new(w, h), ext.background.base.color);
        frame.stroke(
            &Path::rectangle(Point::ORIGIN, Size::new(w, h)),
            Stroke::default()
                .with_color(ext.background.weak.color)
                .with_width(1.0),
        );

        let top_y = BOREHOLE_TOP_PAD;
        let basement_h = BOREHOLE_BASEMENT_HEIGHT;
        let avail_h =
            (h - top_y - basement_h - BOREHOLE_BOTTOM_PAD).max(BOREHOLE_MIN_COLUMN_HEIGHT);
        let col_x = BOREHOLE_COL_X;
        let col_w = BOREHOLE_COL_WIDTH;
        let label_x = col_x + col_w + BOREHOLE_LABEL_GAP;

        let total_d = self.data.total_depth_m.max(0.0);
        let scale_depth = if total_d > 1.0e-4 {
            total_d
        } else {
            FALLBACK_SCALE_DEPTH_M
        };

        let mut cur_y = top_y;
        if self.data.layers_top_down.is_empty() {
            let full_h = avail_h + basement_h;
            let [r, g, b] = self.data.basement_color_rgb;
            frame.fill_rectangle(
                Point::new(col_x, top_y),
                Size::new(col_w, full_h),
                Color::from_rgb(r, g, b),
            );
            frame.stroke(
                &Path::rectangle(Point::new(col_x, top_y), Size::new(col_w, full_h)),
                Stroke::default()
                    .with_color(ext.background.strong.color)
                    .with_width(1.0),
            );
            frame.fill_text(canvas::Text {
                content: "0 m".to_string(),
                position: Point::new(6.0, top_y - 4.0),
                color: ext.secondary.base.color,
                size: 10.0.into(),
                ..canvas::Text::default()
            });
            frame.fill_text(canvas::Text {
                content: format!("{} (bedrock)", self.data.basement_name),
                position: Point::new(label_x, top_y + 12.0),
                color: ext.background.base.text,
                size: 11.0.into(),
                ..canvas::Text::default()
            });
            return vec![frame.into_geometry()];
        }

        frame.fill_text(canvas::Text {
            content: "0 m".to_string(),
            position: Point::new(6.0, top_y - 5.0),
            color: ext.secondary.base.color,
            size: 10.0.into(),
            ..canvas::Text::default()
        });

        let mut last_label_y = -20.0_f32;
        for layer in &self.data.layers_top_down {
            let frac_h = ((layer.thickness_m / scale_depth) as f32 * avail_h).max(2.0);
            let draw_h = frac_h.min((top_y + avail_h - cur_y).max(2.0));
            let [r, g, b] = layer.color_rgb;
            frame.fill_rectangle(
                Point::new(col_x, cur_y),
                Size::new(col_w, draw_h),
                Color::from_rgb(r, g, b),
            );

            let is_regolith = layer.fragmented >= DEFAULT_REGOLITH_THRESHOLD;
            if is_regolith && draw_h >= 6.0 {
                let mut sy = cur_y + 3.0;
                while sy < cur_y + draw_h - 1.5 {
                    let seg = Path::line(
                        Point::new(col_x + 5.0, sy),
                        Point::new(col_x + col_w - 5.0, sy),
                    );
                    frame.stroke(
                        &seg,
                        Stroke::default()
                            .with_color(Color::from_rgba(0.95, 0.95, 0.95, 0.30))
                            .with_width(1.0),
                    );
                    sy += BOREHOLE_STIPPLE_STEP_Y;
                }
            }

            frame.stroke(
                &Path::rectangle(Point::new(col_x, cur_y), Size::new(col_w, draw_h)),
                Stroke::default()
                    .with_color(Color::from_rgba(0.15, 0.15, 0.15, 0.65))
                    .with_width(1.0),
            );

            let mid_y = cur_y + 0.5 * draw_h - 5.5;
            if mid_y - last_label_y >= BOREHOLE_MIN_LABEL_STEP_Y {
                let content = if is_regolith {
                    format!(
                        "{} ({}, fragmented)",
                        layer.material_name,
                        format_depth_m(layer.thickness_m)
                    )
                } else {
                    format!(
                        "{} ({})",
                        layer.material_name,
                        format_depth_m(layer.thickness_m)
                    )
                };
                frame.fill_text(canvas::Text {
                    content,
                    position: Point::new(label_x, mid_y.max(top_y - 2.0)),
                    color: ext.background.base.text,
                    size: 10.0.into(),
                    ..canvas::Text::default()
                });
                last_label_y = mid_y;
            }
            cur_y += draw_h;
        }

        frame.fill_text(canvas::Text {
            content: format_depth_m(total_d),
            position: Point::new(4.0, cur_y - 5.0),
            color: ext.secondary.base.color,
            size: 10.0.into(),
            ..canvas::Text::default()
        });

        let [br, bg, bb] = self.data.basement_color_rgb;
        frame.fill_rectangle(
            Point::new(col_x, cur_y),
            Size::new(col_w, basement_h),
            Color::from_rgb(
                br * BOREHOLE_BASEMENT_SHADE,
                bg * BOREHOLE_BASEMENT_SHADE,
                bb * BOREHOLE_BASEMENT_SHADE,
            ),
        );
        frame.stroke(
            &Path::rectangle(
                Point::new(col_x, top_y),
                Size::new(col_w, cur_y - top_y + basement_h),
            ),
            Stroke::default()
                .with_color(ext.background.strong.color)
                .with_width(1.2),
        );
        frame.fill_text(canvas::Text {
            content: format!("{} (basement)", self.data.basement_name),
            position: Point::new(label_x, cur_y + 6.0),
            color: ext.secondary.base.color,
            size: 10.5.into(),
            ..canvas::Text::default()
        });

        vec![frame.into_geometry()]
    }
}

fn format_depth_m(d: f64) -> String {
    if d >= 1000.0 {
        format!("{:.2} km", d * 1e-3)
    } else if d >= 10.0 {
        format!("{d:.1} m")
    } else {
        format!("{d:.2} m")
    }
}

/// Quick-look CSFD y-axis mode (`Right Sidebar -> Region Analysis & Quick-Look CSFD`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CsfdPlotMode {
    /// Cumulative number density `N(>D)` (`km^-2`).
    Cumulative,
    /// Relative R-plot density `R(D)`.
    RPlot,
}

impl CsfdPlotMode {
    /// All selectable quick-look plot modes.
    pub const ALL: [CsfdPlotMode; 2] = [Self::Cumulative, Self::RPlot];
}

impl std::fmt::Display for CsfdPlotMode {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Cumulative => f.write_str("Cumulative CSFD"),
            Self::RPlot => f.write_str("Relative R-Plot"),
        }
    }
}

/// Single plotted bin/point on the quick-look CSFD / R-plot canvas.
#[derive(Clone, Copy, Debug)]
pub struct CsfdPoint {
    /// Crater diameter in kilometers.
    pub d_km: f64,
    /// Central SFD density value.
    pub y: f64,
    /// Lower 1-sigma Michael (2013) Poisson credible bound.
    pub y_lo: f64,
    /// Upper 1-sigma Michael (2013) Poisson credible bound.
    pub y_hi: f64,
}

/// Region-filtered crater statistics and binned SFD points for quick-look display & script export.
#[derive(Clone, Debug)]
pub struct CsfdStats {
    /// Human-readable summary of the active counting region.
    pub region_label: String,
    /// Counting region surface area in `km^2`.
    pub area_km2: f64,
    /// Number of valid craters inside the region.
    pub crater_count: usize,
    /// Cumulative density `N(D >= 1 km)` per `10^6 km^2`.
    pub n1_per_1e6km2: f64,
    /// Cumulative density `N(D >= 10 km)` per `10^6 km^2`.
    pub n10_per_1e6km2: f64,
    /// Cumulative density `N(D >= 20 km)` per `10^6 km^2`.
    pub n20_per_1e6km2: f64,
    /// Active SFD presentation mode.
    pub mode: CsfdPlotMode,
    /// Binned SFD curve points with credible bounds.
    pub points: Vec<CsfdPoint>,
}

/// Resolve `RegionShape::LocalRegion` against `local_cap` when available.
pub(crate) fn resolve_effective_region(
    shape: &RegionShape,
    local_cap: Option<RegionCap>,
) -> RegionShape {
    match (shape, local_cap) {
        (RegionShape::LocalRegion, Some(cap)) => RegionShape::SphericalCap {
            lon_deg: cap.lon_deg,
            lat_deg: cap.lat_deg,
            radius_m: cap.radius_m,
        },
        _ => shape.clone(),
    }
}

/// Compute surface area (`m^2`) of a resolved [`RegionShape`] on a sphere of `body_radius_m`.
pub(crate) fn region_area_m2(shape: &RegionShape, body_radius_m: f64) -> f64 {
    let r0 = body_radius_m.max(1.0);
    match shape {
        RegionShape::FullDomain | RegionShape::LocalRegion => surface_area(r0),
        RegionShape::SphericalCap { radius_m, .. } => spherical_cap_area_m2(*radius_m, r0),
        RegionShape::SphericalPolygon { vertices_lonlat } => {
            spherical_polygon_area_m2(vertices_lonlat, r0)
        }
    }
}

/// Filter `craters` to `shape` and delegate SFD binning and Michael (2013) credible bounds
/// to `cratermaker_core::counting::sfd::compute_sfd_summary`.
pub fn compute_region_csfd(
    craters: &[SimCraterRecord],
    shape: &RegionShape,
    local_cap: Option<RegionCap>,
    body_radius_m: f64,
    mode: CsfdPlotMode,
) -> CsfdStats {
    let r0 = body_radius_m.max(1.0);
    let effective_shape = resolve_effective_region(shape, local_cap);
    let area_m2 = region_area_m2(&effective_shape, r0);

    let diameters_m: Vec<f64> = craters
        .iter()
        .filter(|c| {
            let (lon, lat) = c.effective_lonlat();
            effective_shape.contains_lonlat(lon, lat, r0)
        })
        .map(SimCraterRecord::effective_diameter_m)
        .collect();

    let summary_mode = match mode {
        CsfdPlotMode::Cumulative => SfdSummaryMode::Cumulative,
        CsfdPlotMode::RPlot => SfdSummaryMode::Relative,
    };
    let summary = compute_sfd_summary(&diameters_m, area_m2, summary_mode);

    let points = summary
        .points
        .into_iter()
        .map(|pt| CsfdPoint {
            d_km: pt.diameter_km,
            y: pt.y,
            y_lo: pt.y_lo,
            y_hi: pt.y_hi,
        })
        .collect();

    CsfdStats {
        region_label: shape.summary_label(),
        area_km2: summary.area_km2,
        crater_count: summary.crater_count,
        n1_per_1e6km2: summary.n1_per_1e6km2,
        n10_per_1e6km2: summary.n10_per_1e6km2,
        n20_per_1e6km2: summary.n20_per_1e6km2,
        mode,
        points,
    }
}

/// Build the `iced::widget::Canvas` element rendering the quick-look log-log CSFD / R-plot.
pub fn csfd_canvas_widget<'a, Message: 'a>(stats: &CsfdStats) -> Element<'a, Message> {
    Canvas::new(CsfdCanvasProgram {
        stats: stats.clone(),
    })
    .width(Length::Fill)
    .height(Length::Fixed(CSFD_CANVAS_HEIGHT))
    .into()
}

struct CsfdCanvasProgram {
    stats: CsfdStats,
}

impl<Message> canvas::Program<Message> for CsfdCanvasProgram {
    type State = ();

    fn draw(
        &self,
        _state: &Self::State,
        renderer: &Renderer,
        theme: &Theme,
        bounds: Rectangle,
        _cursor: mouse::Cursor,
    ) -> Vec<Geometry> {
        let mut frame = Frame::new(renderer, bounds.size());
        let w = bounds.width;
        let h = bounds.height;
        let ext = theme.extended_palette();

        frame.fill_rectangle(Point::ORIGIN, Size::new(w, h), ext.background.base.color);
        frame.stroke(
            &Path::rectangle(Point::ORIGIN, Size::new(w, h)),
            Stroke::default()
                .with_color(ext.background.weak.color)
                .with_width(1.0),
        );

        let pad_l = CSFD_PAD_LEFT;
        let pad_r = CSFD_PAD_RIGHT;
        let pad_t = CSFD_PAD_TOP;
        let pad_b = CSFD_PAD_BOTTOM;
        let pw = (w - pad_l - pad_r).max(CSFD_MIN_PLOT_SIZE);
        let ph = (h - pad_t - pad_b).max(CSFD_MIN_PLOT_SIZE);

        frame.stroke(
            &Path::rectangle(Point::new(pad_l, pad_t), Size::new(pw, ph)),
            Stroke::default()
                .with_color(ext.background.strong.color)
                .with_width(1.0),
        );

        if self.stats.points.is_empty() {
            frame.fill_text(canvas::Text {
                content: "No observed craters in region yet".to_string(),
                position: Point::new(pad_l + 12.0, pad_t + 0.45 * ph),
                color: ext.secondary.base.color,
                size: 11.0.into(),
                ..canvas::Text::default()
            });
            return vec![frame.into_geometry()];
        }

        let mut x_min = f64::INFINITY;
        let mut x_max = f64::NEG_INFINITY;
        let mut y_min = f64::INFINITY;
        let mut y_max = f64::NEG_INFINITY;
        for pt in &self.stats.points {
            let lx = pt.d_km.log10();
            let ly_lo = if pt.y_lo > 0.0 {
                pt.y_lo.min(pt.y).log10()
            } else {
                pt.y.log10()
            };
            let ly_hi = pt.y_hi.max(pt.y).log10();
            x_min = x_min.min(lx);
            x_max = x_max.max(lx);
            y_min = y_min.min(ly_lo);
            y_max = y_max.max(ly_hi);
        }
        let lx0 = (x_min - 0.15).floor().min(x_min - 0.12);
        let lx1 = (x_max + 0.15).ceil().max(lx0 + 0.8);
        let ly0 = (y_min - 0.2).floor().min(y_min - 0.15);
        let ly1 = (y_max + 0.2).ceil().max(ly0 + 1.0);

        let map_x = |lx: f64| -> f32 { pad_l + (((lx - lx0) / (lx1 - lx0)) as f32) * pw };
        let map_y = |ly: f64| -> f32 { pad_t + ph - (((ly - ly0) / (ly1 - ly0)) as f32) * ph };

        let grid_color = Color {
            a: 0.35,
            ..ext.background.strong.color
        };

        let gx_start = lx0.ceil() as i32;
        let gx_end = lx1.floor() as i32;
        for kx in gx_start..=gx_end {
            let px = map_x(kx as f64);
            if px >= pad_l && px <= pad_l + pw {
                frame.stroke(
                    &Path::line(Point::new(px, pad_t), Point::new(px, pad_t + ph)),
                    Stroke::default().with_color(grid_color).with_width(1.0),
                );
                let lbl = if (-2..=3).contains(&kx) {
                    format!("{}", 10.0_f64.powi(kx))
                } else {
                    format!("1e{kx}")
                };
                frame.fill_text(canvas::Text {
                    content: lbl,
                    position: Point::new((px - 10.0).max(2.0), pad_t + ph + 3.0),
                    color: ext.secondary.base.color,
                    size: 9.5.into(),
                    ..canvas::Text::default()
                });
            }
        }

        let gy_start = ly0.ceil() as i32;
        let gy_end = ly1.floor() as i32;
        let gy_step = ((gy_end - gy_start).max(1) / 4).max(1);
        let mut ky = gy_start;
        while ky <= gy_end {
            let py = map_y(ky as f64);
            if py >= pad_t && py <= pad_t + ph {
                frame.stroke(
                    &Path::line(Point::new(pad_l, py), Point::new(pad_l + pw, py)),
                    Stroke::default().with_color(grid_color).with_width(1.0),
                );
                frame.fill_text(canvas::Text {
                    content: format!("1e{ky}"),
                    position: Point::new(4.0, (py - 6.0).max(1.0)),
                    color: ext.secondary.base.color,
                    size: 9.5.into(),
                    ..canvas::Text::default()
                });
            }
            ky += gy_step;
        }

        frame.fill_text(canvas::Text {
            content: "Diameter (km)".to_string(),
            position: Point::new(pad_l + 0.34 * pw, h - 13.0),
            color: ext.background.base.text,
            size: 10.0.into(),
            ..canvas::Text::default()
        });
        let y_label = match self.stats.mode {
            CsfdPlotMode::Cumulative => "N(>D) / km²",
            CsfdPlotMode::RPlot => "R(D)",
        };
        frame.fill_text(canvas::Text {
            content: y_label.to_string(),
            position: Point::new(pad_l + 4.0, pad_t + 2.0),
            color: ext.primary.base.color,
            size: 9.5.into(),
            ..canvas::Text::default()
        });

        let err_color = Color {
            a: 0.65,
            ..ext.warning.base.color
        };
        let line_color = Color {
            a: 0.90,
            ..ext.primary.base.color
        };
        let mut pts_screen = Vec::with_capacity(self.stats.points.len());
        for pt in &self.stats.points {
            let sx = map_x(pt.d_km.log10()).clamp(pad_l, pad_l + pw);
            let sy = map_y(pt.y.log10()).clamp(pad_t, pad_t + ph);
            let lo_log = if pt.y_lo > 0.0 { pt.y_lo.log10() } else { ly0 };
            let sy_lo = map_y(lo_log).clamp(pad_t, pad_t + ph);
            let sy_hi = map_y(pt.y_hi.log10()).clamp(pad_t, pad_t + ph);
            frame.stroke(
                &Path::line(Point::new(sx, sy_hi), Point::new(sx, sy_lo)),
                Stroke::default().with_color(err_color).with_width(1.2),
            );
            pts_screen.push(Point::new(sx, sy));
        }

        for w_pair in pts_screen.windows(2) {
            frame.stroke(
                &Path::line(w_pair[0], w_pair[1]),
                Stroke::default().with_color(line_color).with_width(1.5),
            );
        }
        for p in pts_screen {
            frame.fill(&Path::circle(p, CSFD_MARKER_RADIUS), ext.warning.base.color);
        }

        vec![frame.into_geometry()]
    }
}
