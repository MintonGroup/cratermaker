//! 2D scientific telemetry canvases (`iced::widget::canvas`) for the Right Sidebar:
//! 1. **1D Borehole Stratigraphy Column** (`BoreholeViewData` + `borehole_canvas_widget`).
//! 2. **Quick-Look Log-Log CSFD / R-Plot** (`CsfdStats` + `csfd_canvas_widget`).

use crate::camera::RegionCap;
use cratermaker_components::counting::sfd::{
    KdeBandwidth, SashConfig, compute_cumulative, compute_relative,
};
use cratermaker_components::simulation::{
    RegionShape, SimCraterRecord, Simulation, spherical_cap_area_m2, spherical_polygon_area_m2,
};
use iced::mouse;
use iced::widget::canvas::{self, Canvas, Frame, Geometry, Path, Stroke};
use iced::{Color, Element, Length, Point, Rectangle, Renderer, Size, Theme};
use std::f64::consts::PI;

/// Single stratigraphic layer (ordered top-down from `0 m` surface) for 1D borehole display.
#[derive(Clone, Debug)]
pub struct BoreholeLayerItem {
    pub material_name: String,
    pub thickness_m: f64,
    pub depth_top_m: f64,
    pub depth_bottom_m: f64,
    pub fragmented: f64,
    pub color_rgb: [f32; 3],
}

/// Extracted 1D borehole stratigraphic column at an inspected mesh face.
#[derive(Clone, Debug)]
pub struct BoreholeViewData {
    pub face_idx: usize,
    pub lon_deg: f64,
    pub lat_deg: f64,
    pub elevation_m: f64,
    pub regolith_m: f64,
    pub total_depth_m: f64,
    pub basement_name: String,
    pub basement_fragmented: f64,
    pub basement_color_rgb: [f32; 3],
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

/// Extract a 1D borehole stratigraphic column at `face_idx` from a live [`Simulation`].
pub fn extract_borehole_from_sim(sim: &Simulation, face_idx: usize) -> Option<BoreholeViewData> {
    if face_idx >= sim.grid.n_face {
        return None;
    }
    let lon_deg = sim.grid.face_lon[face_idx];
    let lat_deg = sim.grid.face_lat[face_idx];
    let elevation_m = sim.face_elevation[face_idx];
    let regolith_m = sim.regolith_thickness[face_idx];

    if let Some(ref stack) = sim.composition
        && face_idx < stack.columns.len()
    {
        let col = &stack.columns[face_idx];
        let b_name = stack
            .materials
            .get(col.basement_id)
            .map(|m| m.name.clone())
            .unwrap_or_else(|| "basement".to_string());
        let b_color = material_color_rgb(&b_name, col.basement_id);

        let mut layers_top_down = Vec::with_capacity(col.layers.len());
        let mut cursor_depth = 0.0_f64;
        for layer in col.layers.iter().rev() {
            if layer.thickness <= 1.0e-6 {
                continue;
            }
            // Pick dominant material name & blend RGB by volume fractions
            let mut dom_idx = 0usize;
            let mut dom_frac = -1.0_f64;
            let mut rgb = [0.0_f32; 3];
            for (m_i, &frac) in layer.fractions.iter().enumerate() {
                let f = frac.max(0.0);
                if f > dom_frac {
                    dom_frac = f;
                    dom_idx = m_i;
                }
                let m_name = stack
                    .materials
                    .get(m_i)
                    .map(|m| m.name.as_str())
                    .unwrap_or("unit");
                let c = material_color_rgb(m_name, m_i);
                rgb[0] += c[0] * (f as f32);
                rgb[1] += c[1] * (f as f32);
                rgb[2] += c[2] * (f as f32);
            }
            let mat_label = stack
                .materials
                .get(dom_idx)
                .map(|m| {
                    if dom_frac < 0.92 {
                        format!("{} ({:.0}%)", m.name, dom_frac * 100.0)
                    } else {
                        m.name.clone()
                    }
                })
                .unwrap_or_else(|| "mixed".to_string());

            let next_depth = cursor_depth + layer.thickness;
            layers_top_down.push(BoreholeLayerItem {
                material_name: mat_label,
                thickness_m: layer.thickness,
                depth_top_m: cursor_depth,
                depth_bottom_m: next_depth,
                fragmented: layer.fragmented_fraction,
                color_rgb: rgb,
            });
            cursor_depth = next_depth;
        }

        return Some(BoreholeViewData {
            face_idx,
            lon_deg,
            lat_deg,
            elevation_m,
            regolith_m,
            total_depth_m: cursor_depth,
            basement_name: b_name,
            basement_fragmented: col.basement_fragmented,
            basement_color_rgb: b_color,
            layers_top_down,
        });
    }

    // Fallback two-unit column (`Regolith` over `Bedrock`) when `CompositionStack` is disabled
    let mut layers = Vec::new();
    if regolith_m > 1.0e-3 {
        layers.push(BoreholeLayerItem {
            material_name: "regolith".to_string(),
            thickness_m: regolith_m,
            depth_top_m: 0.0,
            depth_bottom_m: regolith_m,
            fragmented: 1.0,
            color_rgb: material_color_rgb("regolith", 0),
        });
    }
    Some(BoreholeViewData {
        face_idx,
        lon_deg,
        lat_deg,
        elevation_m,
        regolith_m,
        total_depth_m: regolith_m.max(0.0),
        basement_name: sim.config.target.material.clone(),
        basement_fragmented: 0.0,
        basement_color_rgb: [0.46, 0.48, 0.54],
        layers_top_down: layers,
    })
}

/// Build the `iced::widget::Canvas` element rendering a 1D borehole core column.
pub fn borehole_canvas_widget<'a, Message: 'a>(data: &BoreholeViewData) -> Element<'a, Message> {
    Canvas::new(BoreholeCanvasProgram { data: data.clone() })
        .width(Length::Fill)
        .height(Length::Fixed(138.0))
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

        // Semantic plot box background & subtle border
        frame.fill_rectangle(Point::ORIGIN, Size::new(w, h), ext.background.base.color);
        frame.stroke(
            &Path::rectangle(Point::ORIGIN, Size::new(w, h)),
            Stroke::default()
                .with_color(ext.background.weak.color)
                .with_width(1.0),
        );

        let top_y = 14.0_f32;
        let basement_h = 24.0_f32;
        let avail_h = (h - top_y - basement_h - 10.0).max(32.0);
        let col_x = 46.0_f32;
        let col_w = 42.0_f32;
        let label_x = col_x + col_w + 8.0;

        let total_d = self.data.total_depth_m.max(0.0);
        let scale_depth = if total_d > 1.0e-4 { total_d } else { 10.0 };

        // Draw explicit layers top-down
        let mut cur_y = top_y;
        if self.data.layers_top_down.is_empty() {
            // Pure basement from surface `0 m`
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

            // Fragmented regolith stipple lines if `fragmented >= 0.45`
            if layer.fragmented >= 0.45 && draw_h >= 6.0 {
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
                    sy += 5.0;
                }
            }

            frame.stroke(
                &Path::rectangle(Point::new(col_x, cur_y), Size::new(col_w, draw_h)),
                Stroke::default()
                    .with_color(Color::from_rgba(0.15, 0.15, 0.15, 0.65))
                    .with_width(1.0),
            );

            let mid_y = cur_y + 0.5 * draw_h - 5.5;
            if mid_y - last_label_y >= 12.0 {
                let content = if layer.fragmented >= 0.5 {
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

        // Depth label at contact with basement
        frame.fill_text(canvas::Text {
            content: format_depth_m(total_d),
            position: Point::new(4.0, cur_y - 5.0),
            color: ext.secondary.base.color,
            size: 10.0.into(),
            ..canvas::Text::default()
        });

        // Semi-infinite basement block at bottom
        let [br, bg, bb] = self.data.basement_color_rgb;
        frame.fill_rectangle(
            Point::new(col_x, cur_y),
            Size::new(col_w, basement_h),
            Color::from_rgb(br * 0.82, bg * 0.82, bb * 0.82),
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
    Cumulative,
    RPlot,
}

impl CsfdPlotMode {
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
    pub d_km: f64,
    pub y: f64,
    pub y_lo: f64,
    pub y_hi: f64,
}

/// Region-filtered crater statistics and binned SFD points for quick-look display & script export.
#[derive(Clone, Debug)]
pub struct CsfdStats {
    pub region_label: String,
    pub area_km2: f64,
    pub crater_count: usize,
    pub n1_per_1e6km2: f64,
    pub n10_per_1e6km2: f64,
    pub n20_per_1e6km2: f64,
    pub mode: CsfdPlotMode,
    pub points: Vec<CsfdPoint>,
}

/// Filter `craters` to `shape` and compute cumulative $N(1), N(10), N(20)$ plus binned CSFD or R-plot points.
pub fn compute_region_csfd(
    craters: &[SimCraterRecord],
    shape: &RegionShape,
    local_cap: Option<RegionCap>,
    body_radius_m: f64,
    mode: CsfdPlotMode,
) -> CsfdStats {
    let r0 = body_radius_m.max(1.0);
    let effective_shape = match (shape, local_cap) {
        (RegionShape::LocalRegion, Some(cap)) => RegionShape::SphericalCap {
            lon_deg: cap.lon_deg,
            lat_deg: cap.lat_deg,
            radius_m: cap.radius_m,
        },
        _ => shape.clone(),
    };

    let area_m2 = match &effective_shape {
        RegionShape::FullDomain | RegionShape::LocalRegion => 4.0 * PI * r0 * r0,
        RegionShape::SphericalCap { radius_m, .. } => spherical_cap_area_m2(*radius_m, r0),
        RegionShape::SphericalPolygon { vertices_lonlat } => {
            spherical_polygon_area_m2(vertices_lonlat, r0)
        }
    }
    .max(1.0);
    let area_km2 = area_m2 * 1.0e-6;

    let mut diams_m = Vec::new();
    for c in craters {
        let (lon, lat) = c.effective_lonlat();
        let d = c.effective_diameter_m();
        if d > 0.0 && d.is_finite() && effective_shape.contains_lonlat(lon, lat, r0) {
            diams_m.push(d);
        }
    }

    let crater_count = diams_m.len();
    let norm_1e6 = 1.0e6 / area_km2;
    let n1_per_1e6km2 = (diams_m.iter().filter(|&&d| d >= 1_000.0).count() as f64) * norm_1e6;
    let n10_per_1e6km2 = (diams_m.iter().filter(|&&d| d >= 10_000.0).count() as f64) * norm_1e6;
    let n20_per_1e6km2 = (diams_m.iter().filter(|&&d| d >= 20_000.0).count() as f64) * norm_1e6;

    let sfd_res = match mode {
        CsfdPlotMode::Cumulative => compute_cumulative(
            &diams_m,
            area_km2,
            "binned",
            "pseudo-log",
            Some("gamma_log"),
            None,
            None,
            false,
        ),
        CsfdPlotMode::RPlot => compute_relative(
            &diams_m,
            area_m2,
            "binned",
            "root-2",
            Some("gamma_log"),
            None,
            None,
            KdeBandwidth::Silverman,
            &SashConfig::default(),
        ),
    };

    let mut points = Vec::new();
    if let Ok(sfd) = sfd_res {
        let y_lo = sfd.y_lo.unwrap_or_default();
        let y_hi = sfd.y_hi.unwrap_or_default();
        for i in 0..sfd.x.len().min(sfd.y.len()) {
            let d_km = sfd.x[i] * 1.0e-3;
            let y = sfd.y[i];
            if d_km > 0.0 && y > 0.0 && d_km.is_finite() && y.is_finite() {
                let lo = y_lo.get(i).copied().filter(|&v| v > 0.0).unwrap_or(y * 0.7);
                let hi = y_hi.get(i).copied().filter(|&v| v > 0.0).unwrap_or(y * 1.3);
                points.push(CsfdPoint {
                    d_km,
                    y,
                    y_lo: lo,
                    y_hi: hi,
                });
            }
        }
    }

    CsfdStats {
        region_label: shape.summary_label(),
        area_km2,
        crater_count,
        n1_per_1e6km2,
        n10_per_1e6km2,
        n20_per_1e6km2,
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
    .height(Length::Fixed(152.0))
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

        let pad_l = 44.0_f32;
        let pad_r = 10.0_f32;
        let pad_t = 12.0_f32;
        let pad_b = 26.0_f32;
        let pw = (w - pad_l - pad_r).max(20.0);
        let ph = (h - pad_t - pad_b).max(20.0);

        // Plot border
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
            let ly_lo = pt.y_lo.min(pt.y).log10();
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

        // Decade gridlines & tick labels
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

        // Axis titles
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

        // Connect points + draw error bars & markers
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
            let sy_lo = map_y(pt.y_lo.log10()).clamp(pad_t, pad_t + ph);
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
            frame.fill(&Path::circle(p, 2.7), ext.warning.base.color);
        }

        vec![frame.into_geometry()]
    }
}
