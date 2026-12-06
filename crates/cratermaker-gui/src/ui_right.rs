//! Collapsible Right Sidebar (`ui_right.rs`):
//! 1. **Surface Layer, Subsurface Sensing Depth, Colormap & Hillshade**
//! 2. **3D Vector Overlays**
//! 3. **Click-to-Inspect Face / Crater / 1D Borehole Stratigraphy Canvas**
//! 4. **Region Analysis & Quick-Look Log-Log CSFD / R-Plot Canvas**
//! 5. **Phase 3 Scientific, GIS, VTK, and Matplotlib Script Exports**

use crate::app::{CratermakerApp, Message};
use crate::canvases::{CsfdPlotMode, borehole_canvas_widget, csfd_canvas_widget};
use crate::colormap::Colormap;
use crate::exporters::{CraterExportFormat, SurfaceExportFormat};
use crate::viewport::{CapTarget, PolygonTarget, ViewportTool};
use iced::widget::{
    Column, Space, button, checkbox, column, container, pick_list, row, scrollable, slider, text,
    text_input, toggler,
};
use iced::{Alignment, Border, Color, Element, Length};

/// Messages emitted by the Right Visualization, Interrogation & Export Sidebar.
#[derive(Debug, Clone)]
pub enum RightMsg {
    ScalarSelected(String),
    SensingDepthChanged(f32),
    ColormapSelected(Colormap),
    ToggleAutoRange(bool),
    ManualVminInput(String),
    ManualVmaxInput(String),
    VerticalExagChanged(f32),
    SunAzimuthChanged(f32),
    SunElevationChanged(f32),
    HillshadeChanged(f32),

    ToggleObservedOverlay(bool),
    MinObservedDiamChanged(f32),
    ToggleEmplacedOverlay(bool),
    ToggleProtectedOverlay(bool),
    ToggleMaterialRegionsOverlay(bool),
    ToggleAnalysisOverlay(bool),
    ToggleGraticuleOverlay(bool),

    SelectAnalysisFullDomain,
    SelectAnalysisLocalRegion,
    ClearAnalysisRegion,
    CsfdModeSelected(CsfdPlotMode),

    ExportCraters(CraterExportFormat),
    ExportSurface(SurfaceExportFormat),
    ExportScreenshotPng,
    ExportCsfdScript,
    ExportBoreholeScript,
    ExportReproScripts,
}

pub fn build_right_sidebar(app: &CratermakerApp) -> Element<'_, Message> {
    let v = &app.viewer;

    // ---- 1. SURFACE LAYER & LIGHTING ----
    let active_scalar = v.scene.current_scalar_name().to_string();
    let mut layer_sec = column![
        section_title("SURFACE LAYER & LIGHTING"),
        row![
            text("Layer")
                .size(11)
                .width(Length::Fixed(64.0))
                .color(Color::from_rgb(0.74, 0.80, 0.90)),
            pick_list(
                v.scene.scalar_names.as_slice(),
                Some(active_scalar.clone()),
                |s| Message::Right(RightMsg::ScalarSelected(s)),
            )
            .width(Length::Fill)
            .text_size(11.5),
        ]
        .spacing(6)
        .align_y(Alignment::Center),
        row![
            text("Colormap")
                .size(11)
                .width(Length::Fixed(64.0))
                .color(Color::from_rgb(0.74, 0.80, 0.90)),
            pick_list(&Colormap::ALL[..], Some(v.colormap), |cm| {
                Message::Right(RightMsg::ColormapSelected(cm))
            })
            .width(Length::Fill)
            .text_size(11.5),
        ]
        .spacing(6)
        .align_y(Alignment::Center),
    ]
    .spacing(5);

    if v.config.subsurface.enabled
        && (active_scalar.starts_with("material:") || active_scalar == "surface_albedo")
    {
        layer_sec = layer_sec.push(compact_slider(
            "Sensing Depth",
            format!("{:.1} m", v.sensing_depth_m),
            0.1..=200.0,
            v.sensing_depth_m as f32,
            0.5,
            |d| Message::Right(RightMsg::SensingDepthChanged(d)),
        ));
    }

    layer_sec = layer_sec.push(
        row![
            toggler(v.auto_scalar_range)
                .label("Auto Range")
                .on_toggle(|b| Message::Right(RightMsg::ToggleAutoRange(b)))
                .text_size(11),
            Space::new().width(Length::Fill),
            text(format!(
                "[{:.2e}, {:.2e}]",
                v.mesh().scalar_min,
                v.mesh().scalar_max
            ))
            .size(10.5)
            .color(Color::from_rgb(0.62, 0.70, 0.82)),
        ]
        .align_y(Alignment::Center),
    );

    if !v.auto_scalar_range {
        layer_sec = layer_sec.push(
            row![
                text_input("vmin", &app.inputs.manual_vmin)
                    .on_input(|s| Message::Right(RightMsg::ManualVminInput(s)))
                    .size(11)
                    .padding(4)
                    .width(Length::FillPortion(1)),
                text_input("vmax", &app.inputs.manual_vmax)
                    .on_input(|s| Message::Right(RightMsg::ManualVmaxInput(s)))
                    .size(11)
                    .padding(4)
                    .width(Length::FillPortion(1)),
            ]
            .spacing(6),
        );
    }

    layer_sec = layer_sec
        .push(compact_slider(
            "Vertical Exag.",
            format!("{:.1}x", v.vertical_exag),
            0.2..=15.0,
            v.vertical_exag,
            0.1,
            |x| Message::Right(RightMsg::VerticalExagChanged(x)),
        ))
        .push(compact_slider(
            "Sun Azimuth",
            format!("{:.0}°", v.sun_azimuth_deg),
            0.0..=360.0,
            v.sun_azimuth_deg,
            2.0,
            |az| Message::Right(RightMsg::SunAzimuthChanged(az)),
        ))
        .push(compact_slider(
            "Sun Elevation",
            format!("{:.0}°", v.sun_elevation_deg),
            3.0..=90.0,
            v.sun_elevation_deg,
            1.0,
            |el| Message::Right(RightMsg::SunElevationChanged(el)),
        ))
        .push(compact_slider(
            "Hillshade",
            format!("{:.0}%", v.hillshade_strength * 100.0),
            0.0..=1.0,
            v.hillshade_strength,
            0.02,
            |hs| Message::Right(RightMsg::HillshadeChanged(hs)),
        ));

    // ---- 2. VECTOR OVERLAYS ----
    let ov = &v.overlay_settings;
    let mut overlay_sec = column![
        section_title("3D VECTOR OVERLAYS"),
        row![
            checkbox(ov.show_observed_craters)
                .label(format!("Observed ({})", v.cached_observed_craters.len()))
                .on_toggle(|b| Message::Right(RightMsg::ToggleObservedOverlay(b)))
                .text_size(11)
                .size(14),
            checkbox(ov.show_emplaced_craters)
                .label(format!("Emplaced ({})", v.cached_emplaced_craters.len()))
                .on_toggle(|b| Message::Right(RightMsg::ToggleEmplacedOverlay(b)))
                .text_size(11)
                .size(14),
        ]
        .spacing(10),
    ]
    .spacing(5);

    if ov.show_observed_craters || ov.show_emplaced_craters {
        overlay_sec = overlay_sec.push(compact_slider(
            "Min Crater D",
            format!("{:.1} km", ov.min_observed_diam_km),
            0.0..=200.0,
            ov.min_observed_diam_km,
            1.0,
            |d| Message::Right(RightMsg::MinObservedDiamChanged(d)),
        ));
    }

    overlay_sec = overlay_sec
        .push(
            row![
                checkbox(ov.show_protected_zones)
                    .label("Protected Zones")
                    .on_toggle(|b| Message::Right(RightMsg::ToggleProtectedOverlay(b)))
                    .text_size(11)
                    .size(14),
                checkbox(ov.show_material_regions)
                    .label("Material Caps/Polys")
                    .on_toggle(|b| Message::Right(RightMsg::ToggleMaterialRegionsOverlay(b)))
                    .text_size(11)
                    .size(14),
            ]
            .spacing(10),
        )
        .push(
            row![
                checkbox(ov.show_analysis_region)
                    .label("Analysis Region")
                    .on_toggle(|b| Message::Right(RightMsg::ToggleAnalysisOverlay(b)))
                    .text_size(11)
                    .size(14),
                checkbox(ov.show_graticule)
                    .label("30° Graticule")
                    .on_toggle(|b| Message::Right(RightMsg::ToggleGraticuleOverlay(b)))
                    .text_size(11)
                    .size(14),
            ]
            .spacing(10),
        );

    // ---- 3. POINT, CRATER & BOREHOLE INSPECTOR ----
    let mut inspect_sec = column![section_title("INSPECTOR & 1D BOREHOLE")].spacing(5);
    if let Some(pt) = v.inspected_point {
        inspect_sec = inspect_sec.push(
            text(format!(
                "Face #{} at ({:+.2}°, {:+.2}°) • Elev {:+.1} m • Val {:.3e}",
                pt.face_idx, pt.lon_deg, pt.lat_deg, pt.elevation_m, pt.scalar_val
            ))
            .size(11)
            .color(Color::from_rgb(0.84, 0.90, 0.98)),
        );
    } else {
        inspect_sec = inspect_sec.push(
            text("Click any point on the 3D surface to inspect face, crater & borehole.")
                .size(11)
                .color(Color::from_rgb(0.56, 0.64, 0.76)),
        );
    }

    if let Some(ref c) = v.inspected_crater {
        let d_km = c.effective_diameter_m() * 1e-3;
        let d0_km = c.diameter * 1e-3;
        let depth_str = c
            .depth
            .map(|dp| format!("{dp:.0} m (d/D={:.3})", dp / c.effective_diameter_m().max(1.0)))
            .unwrap_or_else(|| "n/a".into());
        let kdeg_str = c
            .degradation_state
            .map(|k| {
                if k == 0.0 {
                    "0 m²".into()
                } else {
                    format!("{k:.2e} m²")
                }
            })
            .unwrap_or_else(|| "0 m²".into());
        let age_str = c
            .time
            .map(|t| format!("{t:.1} Ma"))
            .unwrap_or_else(|| "n/a".into());
        inspect_sec = inspect_sec.push(
            container(
                column![
                    text(format!(
                        "Crater #{} ({}) • Age {}",
                        c.id, c.morphology_type, age_str
                    ))
                    .size(11)
                    .color(Color::from_rgb(0.98, 0.84, 0.34)),
                    text(format!(
                        "D_meas = {d_km:.2} km (D_init = {d0_km:.2} km) • Depth = {depth_str} • K_deg = {kdeg_str}"
                    ))
                    .size(10.5)
                    .color(Color::from_rgb(0.76, 0.84, 0.94)),
                ]
                .spacing(2),
            )
            .padding([5, 7])
            .width(Length::Fill)
            .style(|_| container::Style {
                background: Some(Color::from_rgb(0.11, 0.13, 0.18).into()),
                border: Border {
                    color: Color::from_rgb(0.32, 0.42, 0.56),
                    width: 1.0,
                    radius: 4.0.into(),
                },
                ..Default::default()
            }),
        );
    }

    if let Some(ref bh) = v.inspected_borehole {
        inspect_sec = inspect_sec.push(borehole_canvas_widget(bh));
    }

    // ---- 4. REGION ANALYSIS & QUICK-LOOK CSFD ----
    let csfd = &v.csfd_stats;
    let csfd_sec = column![
        section_title("REGION ANALYSIS & QUICK-LOOK CSFD"),
        row![
            button(text("Global").size(11))
                .padding([3, 7])
                .style(button::secondary)
                .on_press(Message::Right(RightMsg::SelectAnalysisFullDomain)),
            button(text("Local").size(11))
                .padding([3, 7])
                .style(button::secondary)
                .on_press(Message::Right(RightMsg::SelectAnalysisLocalRegion)),
            button(text("Draw Cap").size(11))
                .padding([3, 7])
                .style(button::secondary)
                .on_press(Message::SetViewportTool(ViewportTool::DrawCap(
                    CapTarget::AnalysisFocus
                ))),
            button(text("Draw Poly").size(11))
                .padding([3, 7])
                .style(button::secondary)
                .on_press(Message::SetViewportTool(ViewportTool::DrawPolygon(
                    PolygonTarget::AnalysisRegion
                ))),
            button(text("Clear").size(11))
                .padding([3, 7])
                .style(button::secondary)
                .on_press(Message::Right(RightMsg::ClearAnalysisRegion)),
        ]
        .spacing(4),
        text(format!(
            "{} • Area = {:.2e} km² • Craters = {}",
            csfd.region_label, csfd.area_km2, csfd.crater_count
        ))
        .size(11)
        .color(Color::from_rgb(0.62, 0.86, 0.98)),
        text(format!(
            "Per 10⁶ km²: N(1)={:.1} • N(10)={:.1} • N(20)={:.1}",
            csfd.n1_per_1e6km2, csfd.n10_per_1e6km2, csfd.n20_per_1e6km2
        ))
        .size(10.5)
        .color(Color::from_rgb(0.74, 0.80, 0.90)),
        pick_list(&CsfdPlotMode::ALL[..], Some(v.csfd_mode), |m| {
            Message::Right(RightMsg::CsfdModeSelected(m))
        })
        .width(Length::Fill)
        .text_size(11.5),
        csfd_canvas_widget(csfd),
    ]
    .spacing(5);

    // ---- 5. PHASE 3 SCIENTIFIC & GIS EXPORTS ----
    let export_sec = column![
        section_title("PHASE 3 EXPORTS (ACTIVE REGION)"),
        text("Crater Catalogs & GIS Rim Polygons:")
            .size(10.5)
            .color(Color::from_rgb(0.68, 0.76, 0.88)),
        row![
            export_btn("CSV", Message::Right(RightMsg::ExportCraters(CraterExportFormat::Csv))),
            export_btn(
                "Parquet",
                Message::Right(RightMsg::ExportCraters(CraterExportFormat::Parquet))
            ),
            export_btn("SCC", Message::Right(RightMsg::ExportCraters(CraterExportFormat::Scc))),
        ]
        .spacing(5),
        row![
            export_btn(
                "GeoJSON",
                Message::Right(RightMsg::ExportCraters(CraterExportFormat::GeoJson))
            ),
            export_btn(
                "GPKG",
                Message::Right(RightMsg::ExportCraters(CraterExportFormat::Gpkg))
            ),
            export_btn(
                "Shapefile",
                Message::Right(RightMsg::ExportCraters(CraterExportFormat::Shapefile))
            ),
        ]
        .spacing(5),
        text("Surface DEM, 3D Mesh & Matplotlib Scripts:")
            .size(10.5)
            .color(Color::from_rgb(0.68, 0.76, 0.88)),
        row![
            export_btn(
                "GeoTIFF DEM",
                Message::Right(RightMsg::ExportSurface(SurfaceExportFormat::GeoTiffDem))
            ),
            export_btn(
                "VTP Mesh",
                Message::Right(RightMsg::ExportSurface(SurfaceExportFormat::Vtp))
            ),
            export_btn(
                "VTKSZ",
                Message::Right(RightMsg::ExportSurface(SurfaceExportFormat::Vtksz))
            ),
        ]
        .spacing(5),
        row![
            export_btn("3D PNG", Message::Right(RightMsg::ExportScreenshotPng)),
            export_btn("plot_csfd.py", Message::Right(RightMsg::ExportCsfdScript)),
            export_btn(
                "plot_borehole.py",
                Message::Right(RightMsg::ExportBoreholeScript)
            ),
        ]
        .spacing(5),
        button(text("Export cratermaker.yaml + run_simulation.py...").size(11))
            .padding([5, 8])
            .width(Length::Fill)
            .style(button::secondary)
            .on_press(Message::Right(RightMsg::ExportReproScripts)),
    ]
    .spacing(5);

    container(
        scrollable(
            column![
                panel_card(layer_sec),
                panel_card(overlay_sec),
                panel_card(inspect_sec),
                panel_card(csfd_sec),
                panel_card(export_sec),
            ]
            .spacing(9)
            .padding([10, 10]),
        )
        .height(Length::Fill),
    )
    .width(Length::Fixed(336.0))
    .height(Length::Fill)
    .style(|_| container::Style {
        background: Some(Color::from_rgb(0.072, 0.082, 0.114).into()),
        ..Default::default()
    })
    .into()
}

fn panel_card<'a>(content: Column<'a, Message>) -> Element<'a, Message> {
    container(content)
        .padding([8, 10])
        .width(Length::Fill)
        .style(|_| container::Style {
            background: Some(Color::from_rgb(0.095, 0.108, 0.148).into()),
            border: Border {
                color: Color::from_rgb(0.20, 0.25, 0.35),
                width: 1.0,
                radius: 6.0.into(),
            },
            ..Default::default()
        })
        .into()
}

fn section_title(label: &str) -> Element<'_, Message> {
    text(label)
        .size(11)
        .color(Color::from_rgb(0.50, 0.78, 0.98))
        .into()
}

fn export_btn(label: &str, msg: Message) -> Element<'_, Message> {
    button(text(label).size(11))
        .padding([4, 6])
        .width(Length::FillPortion(1))
        .style(button::secondary)
        .on_press(msg)
        .into()
}

fn compact_slider<'a>(
    label: &'a str,
    val_text: String,
    range: std::ops::RangeInclusive<f32>,
    current: f32,
    step: f32,
    on_change: impl Fn(f32) -> Message + 'a,
) -> Element<'a, Message> {
    column![
        row![
            text(label).size(11),
            Space::new().width(Length::Fill),
            text(val_text)
                .size(11)
                .color(Color::from_rgb(0.68, 0.80, 0.94)),
        ],
        slider(range, current, on_change).step(step),
    ]
    .spacing(2)
    .into()
}
