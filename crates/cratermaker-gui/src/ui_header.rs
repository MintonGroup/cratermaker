//! Top Header Bar (`ui_header.rs`): workspace/file actions, presets, HPC & Reset dropdowns,
//! active 3D Viewport Tool selector, Global/Local ENU projection toggle, and sidebar toggles.

use crate::app::{CratermakerApp, Message};
use crate::camera::ViewMode;
use crate::viewport::{CapTarget, PolygonTarget, ViewportTool};
use iced::widget::{Space, button, container, pick_list, row, text};
use iced::{Alignment, Color, Element, Length};

/// Actions in the `HPC ▾` header menu.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HpcAction {
    ExportBundle,
    WatchSimDir,
    StopWatching,
}

impl HpcAction {
    pub const MENU_IDLE: [HpcAction; 2] = [Self::ExportBundle, Self::WatchSimDir];
    pub const MENU_WATCHING: [HpcAction; 3] =
        [Self::ExportBundle, Self::WatchSimDir, Self::StopWatching];
}

impl std::fmt::Display for HpcAction {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::ExportBundle => f.write_str("Export HPC Bundle..."),
            Self::WatchSimDir => f.write_str("Watch sim_dir..."),
            Self::StopWatching => f.write_str("Stop Watching sim_dir"),
        }
    }
}

/// Two-tier Reset actions in the `Reset ▾` header menu.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ResetAction {
    KeepGrid,
    UnlockFullRegrid,
}

impl ResetAction {
    pub const ALL: [ResetAction; 2] = [Self::KeepGrid, Self::UnlockFullRegrid];
}

impl std::fmt::Display for ResetAction {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::KeepGrid => f.write_str("Reset Craters & Data (Keep Grid)"),
            Self::UnlockFullRegrid => f.write_str("Unlock Target & Surface (Full Regrid)"),
        }
    }
}

pub fn build_header(app: &CratermakerApp) -> Element<'_, Message> {
    let v = &app.viewer;
    let busy = app.worker.is_some();

    let left_toggle = button(text(if app.left_open { "◂ Config" } else { "▸ Config" }).size(12))
        .padding([4, 8])
        .style(if app.left_open {
            button::primary
        } else {
            button::secondary
        })
        .on_press(Message::ToggleLeftSidebar);

    let new_btn = button(text("New").size(12))
        .padding([4, 8])
        .style(button::secondary)
        .on_press_maybe((!busy).then_some(Message::NewSimulation));

    let open_btn = button(text("Open...").size(12))
        .padding([4, 8])
        .style(button::secondary)
        .on_press_maybe((!busy).then_some(Message::OpenDatasetDialog));

    let simdir_btn = button(text("Set sim_dir...").size(12))
        .padding([4, 8])
        .style(button::secondary)
        .on_press_maybe((!busy && !v.grid_locked).then_some(Message::SetSimDirDialog));

    let selected_preset = v
        .selected_preset_idx
        .and_then(|idx| v.presets.get(idx).cloned());
    let preset_picker = pick_list(
        v.presets.as_slice(),
        selected_preset,
        Message::PresetSelected,
    )
    .placeholder("Presets ▾")
    .width(Length::Fixed(185.0))
    .text_size(12);

    let hpc_slice: &[HpcAction] = if app.watch_monitor.is_some() {
        &HpcAction::MENU_WATCHING
    } else {
        &HpcAction::MENU_IDLE
    };
    let hpc_picker = pick_list(hpc_slice, None::<HpcAction>, Message::HpcActionSelected)
        .placeholder(if app.watch_monitor.is_some() {
            "HPC (Watching) ▾"
        } else {
            "HPC ▾"
        })
        .width(Length::Fixed(118.0))
        .text_size(12);

    let reset_picker = pick_list(
        &ResetAction::ALL[..],
        None::<ResetAction>,
        Message::ResetActionSelected,
    )
    .placeholder("Reset ▾")
    .width(Length::Fixed(92.0))
    .text_size(12);

    // Viewport Tool selector
    let tool = app.active_tool;
    let orbit_active = matches!(tool, ViewportTool::OrbitInspect);
    let cap_active = matches!(tool, ViewportTool::DrawCap(_));
    let poly_active = matches!(tool, ViewportTool::DrawPolygon(_));
    let emplace_active = matches!(tool, ViewportTool::EmplaceCrater);

    let orbit_btn = button(text("Orbit/Inspect").size(12))
        .padding([4, 7])
        .style(if orbit_active {
            button::primary
        } else {
            button::secondary
        })
        .on_press(Message::SetViewportTool(ViewportTool::OrbitInspect));

    let draw_cap_btn = button(text("Draw Cap").size(12))
        .padding([4, 7])
        .style(if cap_active {
            button::primary
        } else {
            button::secondary
        })
        .on_press(Message::SetViewportTool(ViewportTool::DrawCap(
            CapTarget::AnalysisFocus,
        )));

    let draw_poly_btn = button(text("Draw Poly").size(12))
        .padding([4, 7])
        .style(if poly_active {
            button::primary
        } else {
            button::secondary
        })
        .on_press(Message::SetViewportTool(ViewportTool::DrawPolygon(
            PolygonTarget::AnalysisRegion,
        )));

    let emplace_btn = button(text("Emplace").size(12))
        .padding([4, 7])
        .style(if emplace_active {
            button::primary
        } else {
            button::secondary
        })
        .on_press_maybe(
            (v.sim.is_some() && !busy).then_some(Message::SetViewportTool(ViewportTool::EmplaceCrater)),
        );

    let is_global = v.camera.mode == ViewMode::Global;
    let global_btn = button(text("Global").size(12))
        .padding([4, 8])
        .style(if is_global {
            button::primary
        } else {
            button::secondary
        })
        .on_press(Message::SetViewMode(ViewMode::Global));

    let local_btn = button(text("Local ENU").size(12))
        .padding([4, 8])
        .style(if !is_global {
            button::primary
        } else {
            button::secondary
        })
        .on_press(Message::SetViewMode(ViewMode::Local));

    let reset_cam_btn = button(text("Reset Cam").size(12))
        .padding([4, 7])
        .style(button::secondary)
        .on_press(Message::ResetCamera);

    let right_toggle = button(
        text(if app.right_open {
            "Inspector ▸"
        } else {
            "Inspector ◂"
        })
        .size(12),
    )
    .padding([4, 8])
    .style(if app.right_open {
        button::primary
    } else {
        button::secondary
    })
    .on_press(Message::ToggleRightSidebar);

    let mut bar = row![
        left_toggle,
        text("CRATERMAKER")
            .size(14)
            .color(Color::from_rgb(0.45, 0.78, 1.0)),
        new_btn,
        open_btn,
        simdir_btn,
        preset_picker,
        hpc_picker,
        reset_picker,
        Space::new().width(Length::Fill),
        orbit_btn,
        draw_cap_btn,
        draw_poly_btn,
        emplace_btn,
    ]
    .spacing(5)
    .align_y(Alignment::Center);

    if let ViewportTool::DrawPolygon(target) = tool
        && v.live_polygon_vertices.len() >= 3
    {
        bar = bar.push(
            button(text("Close Poly").size(12))
                .padding([4, 7])
                .style(button::success)
                .on_press(Message::CloseActivePolygon(target)),
        );
    }

    bar = bar
        .push(global_btn)
        .push(local_btn)
        .push(reset_cam_btn)
        .push(right_toggle);

    container(bar)
        .padding([6, 10])
        .width(Length::Fill)
        .style(|_| container::Style {
            background: Some(Color::from_rgb(0.085, 0.098, 0.135).into()),
            ..Default::default()
        })
        .into()
}
