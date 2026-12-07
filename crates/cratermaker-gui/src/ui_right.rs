//! Collapsible Right Sidebar (`ui_right.rs`):
//! 1. **Surface Layer, Subsurface Sensing Depth, Colormap & Hillshade**
//! 2. **3D Vector Overlays**
//! 3. **Click-to-Inspect Face / Crater / 1D Borehole Stratigraphy Canvas**
//! 4. **Region Analysis & Quick-Look Log-Log CSFD / R-Plot Canvas**
//! 5. **Scientific, GIS, VTK, and Matplotlib Script Exports**

use crate::app::{CratermakerApp, Message, UiThemeChoice};
use crate::canvases::{CsfdPlotMode, borehole_canvas_widget, csfd_canvas_widget};
use crate::colormap::Colormap;
use crate::exporters::{CraterExportFormat, SurfaceExportFormat};
use crate::viewport::{CapTarget, PolygonTarget, ViewportTool};
use iced::widget::{
    Column, Space, button, checkbox, column, container, pick_list, row, scrollable, slider, text,
    text_input, toggler,
};
use iced::{Alignment, Element, Length};

const RIGHT_SIDEBAR_WIDTH: f32 = 336.0;
const RIGHT_LABEL_COL_WIDTH: f32 = 64.0;

/// Messages emitted by the Right Visualization, Interrogation & Export Sidebar.
#[derive(Debug, Clone)]
pub enum RightMsg {
    /// Select active scalar field name (or `"none"`).
    ScalarSelected(String),
    /// Change subsurface compositional sensing depth (`m`).
    SensingDepthChanged(f32),
    /// Select scalar colormap LUT.
    ColormapSelected(Colormap),
    /// Toggle automatic `1%..99%` scalar range scaling.
    ToggleAutoRange(bool),
    /// Manual minimum scalar range input.
    ManualVminInput(String),
    /// Manual maximum scalar range input.
    ManualVmaxInput(String),
    /// Adjust vertical terrain exaggeration factor.
    VerticalExagChanged(f32),
    /// Adjust directional sun azimuth (`0°..=360°`).
    SunAzimuthChanged(f32),
    /// Adjust directional sun elevation (`3°..=90°`).
    SunElevationChanged(f32),
    /// Adjust hillshade intensity (`0.0..=1.0`).
    HillshadeChanged(f32),

    /// Toggle observed crater rim overlays.
    ToggleObservedOverlay(bool),
    /// Filter crater rim overlays by minimum diameter (`km`).
    MinObservedDiamChanged(f32),
    /// Toggle newly emplaced crater rim overlays.
    ToggleEmplacedOverlay(bool),
    /// Toggle protected exclusion zone overlays.
    ToggleProtectedOverlay(bool),
    /// Toggle subsurface deposit region overlays.
    ToggleMaterialRegionsOverlay(bool),
    /// Toggle active CSFD analysis region boundary overlay.
    ToggleAnalysisOverlay(bool),
    /// Toggle `30°` latitude/longitude graticule overlay.
    ToggleGraticuleOverlay(bool),

    /// Set CSFD counting region to the full target sphere.
    SelectAnalysisFullDomain,
    /// Set CSFD counting region to the active local cap/region.
    SelectAnalysisLocalRegion,
    /// Clear custom CSFD region selection back to `FullDomain`.
    ClearAnalysisRegion,
    /// Switch between Cumulative CSFD and Relative R-plot.
    CsfdModeSelected(CsfdPlotMode),

    /// Export region-filtered craters in `CraterExportFormat`.
    ExportCraters(CraterExportFormat),
    /// Export surface DEM or 3D mesh in `SurfaceExportFormat`.
    ExportSurface(SurfaceExportFormat),
    /// Export a high-resolution offscreen 3D viewport PNG.
    ExportScreenshotPng,
    /// Export a standalone Python + Matplotlib CSFD script bundle.
    ExportCsfdScript,
    /// Export a standalone Python + Matplotlib 1D borehole script bundle.
    ExportBoreholeScript,
    /// Export reproducible `cratermaker.yaml` + `run_simulation.py` scripts.
    ExportReproScripts,
}

/// Build the collapsible Right Visualization, Inspector, CSFD, and Export Sidebar.
pub fn build_right_sidebar(app: &CratermakerApp) -> Element<'_, Message> {
    let v = &app.viewer;

    let mut layer_options = Vec::with_capacity(v.scene.scalar_names.len() + 1);
    layer_options.push("none".to_string());
    layer_options.extend(v.scene.scalar_names.iter().cloned());

    let active_scalar = if v.show_scalar_layer {
        v.scene.current_scalar_name().to_string()
    } else {
        "none".to_string()
    };

    let mut layer_sec = column![
        section_title("APPEARANCE & LIGHTING"),
        row![
            text("Theme")
                .size(11)
                .width(Length::Fixed(RIGHT_LABEL_COL_WIDTH))
                .style(text::secondary),
            pick_list(
                UiThemeChoice::all(),
                Some(app.ui_theme.clone()),
                Message::ThemeSelected,
            )
            .width(Length::Fill)
            .text_size(11.5),
            button(text("Updates...").size(11))
                .padding([4, 7])
                .style(button::secondary)
                .on_press(Message::OpenUpdateDialog),
        ]
        .spacing(6)
        .align_y(Alignment::Center),
        row![
            text("Layer")
                .size(11)
                .width(Length::Fixed(RIGHT_LABEL_COL_WIDTH))
                .style(text::secondary),
            pick_list(layer_options, Some(active_scalar.clone()), |s| {
                Message::Right(RightMsg::ScalarSelected(s))
            })
            .width(Length::Fill)
            .text_size(11.5),
        ]
        .spacing(6)
        .align_y(Alignment::Center),
        row![
            text("Colormap")
                .size(11)
                .width(Length::Fixed(RIGHT_LABEL_COL_WIDTH))
                .style(text::secondary),
            pick_list(&Colormap::ALL[..], Some(v.effective_colormap()), |cm| {
                Message::Right(RightMsg::ColormapSelected(cm))
            })
            .width(Length::Fill)
            .text_size(11.5),
        ]
        .spacing(6)
        .align_y(Alignment::Center),
    ]
    .spacing(5);

    if v.show_scalar_layer
        && v.config.subsurface.enabled
        && (active_scalar.starts_with("material:") || active_scalar == "surface_albedo")
    {
        layer_sec = layer_sec.push(compact_slider(
            "Sensing depth",
            format!("{:.1} m", v.sensing_depth_m),
            0.1..=200.0,
            v.sensing_depth_m as f32,
            0.5,
            |d| Message::Right(RightMsg::SensingDepthChanged(d)),
        ));
    }

    if v.show_scalar_layer {
        layer_sec = layer_sec.push(
            row![
                toggler(v.auto_scalar_range)
                    .label("Auto range")
                    .on_toggle(|b| Message::Right(RightMsg::ToggleAutoRange(b)))
                    .text_size(11),
                Space::new().width(Length::Fill),
                text(format!(
                    "[{:.2e}, {:.2e}]",
                    v.mesh().scalar_min,
                    v.mesh().scalar_max
                ))
                .size(10.5)
                .style(text::secondary),
            ]
            .align_y(Alignment::Center),
        );

        if !v.auto_scalar_range {
            layer_sec = layer_sec.push(
                row![
                    text_input("Minimum", &app.inputs.manual_vmin)
                        .on_input(|s| Message::Right(RightMsg::ManualVminInput(s)))
                        .size(11)
                        .padding(4)
                        .width(Length::FillPortion(1)),
                    text_input("Maximum", &app.inputs.manual_vmax)
                        .on_input(|s| Message::Right(RightMsg::ManualVmaxInput(s)))
                        .size(11)
                        .padding(4)
                        .width(Length::FillPortion(1)),
                ]
                .spacing(6),
            );
        }
    }

    layer_sec = layer_sec
        .push(compact_slider(
            "Vertical exaggeration",
            format!("{:.1}x", v.vertical_exag),
            0.2..=15.0,
            v.vertical_exag,
            0.1,
            |x| Message::Right(RightMsg::VerticalExagChanged(x)),
        ))
        .push(compact_slider(
            "Sun azimuth",
            format!("{:.0}°", v.sun_azimuth_deg),
            0.0..=360.0,
            v.sun_azimuth_deg,
            2.0,
            |az| Message::Right(RightMsg::SunAzimuthChanged(az)),
        ))
        .push(compact_slider(
            "Sun elevation",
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
            "Minimum crater diameter",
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
                    .label("Protected zones")
                    .on_toggle(|b| Message::Right(RightMsg::ToggleProtectedOverlay(b)))
                    .text_size(11)
                    .size(14),
                checkbox(ov.show_material_regions)
                    .label("Material regions")
                    .on_toggle(|b| Message::Right(RightMsg::ToggleMaterialRegionsOverlay(b)))
                    .text_size(11)
                    .size(14),
            ]
            .spacing(10),
        )
        .push(
            row![
                checkbox(ov.show_analysis_region)
                    .label("Analysis region")
                    .on_toggle(|b| Message::Right(RightMsg::ToggleAnalysisOverlay(b)))
                    .text_size(11)
                    .size(14),
                checkbox(ov.show_graticule)
                    .label("30° graticule")
                    .on_toggle(|b| Message::Right(RightMsg::ToggleGraticuleOverlay(b)))
                    .text_size(11)
                    .size(14),
            ]
            .spacing(10),
        );

    let mut inspect_sec = column![section_title("SELECTION, INSPECTOR & BOREHOLE")].spacing(5);

    if let Some(sel_desc) = v.selection_summary() {
        let mut act_row = row![].spacing(5).align_y(Alignment::Center);
        if v.selected_cap().is_some() {
            act_row = act_row.push(
                button(text("Create Local View").size(11))
                    .padding([3, 7])
                    .style(button::primary)
                    .on_press(Message::CreateLocalViewFromSelection),
            );
        }
        if v.has_deletable_selection() {
            act_row = act_row.push(
                button(text("Delete (⌫)").size(11))
                    .padding([3, 7])
                    .style(button::danger)
                    .on_press(Message::DeleteSelectedItems),
            );
        }
        if !v.undo_stack.is_empty() {
            act_row = act_row.push(
                button(text("Undo").size(11))
                    .padding([3, 7])
                    .style(button::secondary)
                    .on_press(Message::UndoAction),
            );
        }
        act_row = act_row.push(
            button(text("Clear").size(11))
                .padding([3, 7])
                .style(button::subtle)
                .on_press(Message::ClearSelection),
        );

        inspect_sec = inspect_sec.push(
            container(column![text(format!("Selected: {sel_desc}")).size(11), act_row,].spacing(4))
                .padding([6, 8])
                .width(Length::Fill)
                .style(container::rounded_box),
        );
    } else if !v.undo_stack.is_empty() {
        inspect_sec = inspect_sec.push(
            row![
                text("No item selected (click or drag a box in Select mode).")
                    .size(10.5)
                    .style(text::secondary),
                Space::new().width(Length::Fill),
                button(text("Undo").size(10.5))
                    .padding([2, 6])
                    .style(button::secondary)
                    .on_press(Message::UndoAction),
            ]
            .align_y(Alignment::Center),
        );
    }

    if let Some(pt) = v.inspected_point {
        inspect_sec = inspect_sec.push(
            text(format!(
                "Face #{} at ({:+.2}°, {:+.2}°) • Elevation {:+.1} m • Value {:.3e}",
                pt.face_idx, pt.lon_deg, pt.lat_deg, pt.elevation_m, pt.scalar_val
            ))
            .size(11),
        );
    } else if v.selected_items.is_empty() {
        inspect_sec = inspect_sec.push(
            text("Use Select mode to click or drag a box over caps, polygons, craters, boreholes, or faces.")
                .size(11)
                .style(text::secondary),
        );
    }

    if let Some(ref c) = v.inspected_crater {
        let d_km = c.effective_diameter_m() * 1e-3;
        let d0_km = c.diameter * 1e-3;
        let depth_str = c
            .depth
            .map(|dp| {
                format!(
                    "{dp:.0} m (depth/diameter = {:.3})",
                    dp / c.effective_diameter_m().max(1.0)
                )
            })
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
                    .size(11),
                    text(format!(
                        "Measured diameter: {d_km:.2} km (initial: {d0_km:.2} km)"
                    ))
                    .size(10.5)
                    .style(text::secondary),
                    text(format!("Depth: {depth_str} • Degradation: {kdeg_str}"))
                        .size(10.5)
                        .style(text::secondary),
                ]
                .spacing(2),
            )
            .padding([5, 7])
            .width(Length::Fill)
            .style(container::rounded_box),
        );
    }

    if let Some(ref bh) = v.inspected_borehole {
        inspect_sec = inspect_sec.push(borehole_canvas_widget(bh));
    }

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
            button(text("Draw Polygon").size(11))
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
        .size(11),
        text(format!(
            "Per 10⁶ km²: N(1)={:.1} • N(10)={:.1} • N(20)={:.1}",
            csfd.n1_per_1e6km2, csfd.n10_per_1e6km2, csfd.n20_per_1e6km2
        ))
        .size(10.5)
        .style(text::secondary),
        pick_list(&CsfdPlotMode::ALL[..], Some(v.csfd_mode), |m| {
            Message::Right(RightMsg::CsfdModeSelected(m))
        })
        .width(Length::Fill)
        .text_size(11.5),
        csfd_canvas_widget(csfd),
    ]
    .spacing(5);

    let export_sec = column![
        section_title("EXPORTS (ACTIVE REGION)"),
        text("Crater catalogs & GIS rim polygons:")
            .size(10.5)
            .style(text::secondary),
        row![
            export_btn(
                "CSV",
                Message::Right(RightMsg::ExportCraters(CraterExportFormat::Csv))
            ),
            export_btn(
                "Parquet",
                Message::Right(RightMsg::ExportCraters(CraterExportFormat::Parquet))
            ),
            export_btn(
                "SCC",
                Message::Right(RightMsg::ExportCraters(CraterExportFormat::Scc))
            ),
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
        text("Surface DEM, 3D mesh & Matplotlib scripts:")
            .size(10.5)
            .style(text::secondary),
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
            export_btn("CSFD Script", Message::Right(RightMsg::ExportCsfdScript)),
            export_btn(
                "Borehole Script",
                Message::Right(RightMsg::ExportBoreholeScript)
            ),
        ]
        .spacing(5),
        button(text("Export Configuration & Python Script...").size(11))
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
    .width(Length::Fixed(RIGHT_SIDEBAR_WIDTH))
    .height(Length::Fill)
    .into()
}

fn panel_card<'a>(content: Column<'a, Message>) -> Element<'a, Message> {
    container(content)
        .padding([8, 10])
        .width(Length::Fill)
        .style(container::bordered_box)
        .into()
}

fn section_title(label: &str) -> Element<'_, Message> {
    text(label).size(11).into()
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
            text(label).size(11).style(text::secondary),
            Space::new().width(Length::Fill),
            text(val_text).size(11),
        ],
        slider(range, current, on_change).step(step),
    ]
    .spacing(2)
    .into()
}
