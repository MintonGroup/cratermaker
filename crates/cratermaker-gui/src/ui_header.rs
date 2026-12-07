//! Top Header Bar (`ui_header.rs`): workspace/file actions, `Target & Surface...` setup launcher,
//! presets, HPC & Reset dropdowns, active 3D Viewport Tool selector (`Navigate`, `Select`,
//! `Draw Cap`, `Draw Polygon`), contextual `Create Local View` & `Default View` navigation buttons,
//! Global/Local projection toggle, and sidebar toggles.

use crate::ExecutionMode;
use crate::app::{CratermakerApp, Message};
use crate::camera::ViewMode;
use crate::viewport::{CapTarget, PolygonTarget, ViewportTool};
use iced::widget::{Space, button, container, pick_list, row, text};
use iced::{Alignment, Element, Length, Theme};

const PRESET_PICKER_WIDTH: f32 = 168.0;
const HPC_PICKER_WIDTH: f32 = 96.0;
const RESET_PICKER_WIDTH: f32 = 82.0;

/// Actions in the `HPC` header menu.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HpcAction {
    /// Export `cratermaker.yaml`, `run_simulation.py`, and `submit_rcac.slurm`.
    ExportBundle,
    /// Watch a local or `rsync`-mirrored simulation directory for completed intervals.
    WatchSimDir,
    /// Stop active simulation directory polling.
    StopWatching,
}

impl HpcAction {
    /// Menu entries when no directory watcher is active.
    pub const MENU_IDLE: [HpcAction; 2] = [Self::ExportBundle, Self::WatchSimDir];
    /// Menu entries when a directory watcher is active.
    pub const MENU_WATCHING: [HpcAction; 3] =
        [Self::ExportBundle, Self::WatchSimDir, Self::StopWatching];
}

impl std::fmt::Display for HpcAction {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::ExportBundle => f.write_str("Export HPC bundle..."),
            Self::WatchSimDir => f.write_str("Watch simulation directory..."),
            Self::StopWatching => f.write_str("Stop watching directory"),
        }
    }
}

/// Two-tier Reset actions in the `Reset` header menu.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ResetAction {
    /// Reset craters and history back to pristine `Interval 0` while keeping the mesh.
    KeepGrid,
    /// Reopen the `Target & Surface Setup` dialog to rebuild the surface mesh.
    RebuildSurface,
}

impl ResetAction {
    /// All selectable reset actions.
    pub const ALL: [ResetAction; 2] = [Self::KeepGrid, Self::RebuildSurface];
}

impl std::fmt::Display for ResetAction {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::KeepGrid => f.write_str("Reset Craters & Data (Keep Grid)"),
            Self::RebuildSurface => f.write_str("Rebuild Target & Surface..."),
        }
    }
}

/// Build the top workbench toolbar header element.
pub fn build_header(app: &CratermakerApp) -> Element<'_, Message> {
    let v = &app.viewer;
    let busy = app.worker.is_some();

    let left_toggle = button(
        text(if app.left_open {
            "◂ Model"
        } else {
            "▸ Model"
        })
        .size(12),
    )
    .padding([4, 8])
    .style(if app.left_open {
        button::secondary
    } else {
        button::subtle
    })
    .on_press(Message::ToggleLeftSidebar);

    let new_btn = button(text("New").size(12))
        .padding([4, 8])
        .style(button::subtle)
        .on_press_maybe((!busy).then_some(Message::NewSimulation));

    let open_btn = button(text("Open...").size(12))
        .padding([4, 8])
        .style(button::subtle)
        .on_press_maybe((!busy).then_some(Message::OpenDatasetDialog));

    let surface_setup_btn = button(text("Target & Surface...").size(12))
        .padding([4, 8])
        .style(if app.show_surface_setup {
            button::primary
        } else {
            button::secondary
        })
        .on_press_maybe((!busy).then_some(Message::OpenSurfaceSetupDialog));

    let selected_preset = v
        .selected_preset_idx
        .and_then(|idx| v.presets.get(idx).cloned());
    let preset_picker = pick_list(
        v.presets.as_slice(),
        selected_preset,
        Message::PresetSelected,
    )
    .placeholder("Presets")
    .width(Length::Fixed(PRESET_PICKER_WIDTH))
    .text_size(12);

    let hpc_slice: &[HpcAction] = if app.watch_monitor.is_some() {
        &HpcAction::MENU_WATCHING
    } else {
        &HpcAction::MENU_IDLE
    };
    let hpc_picker = pick_list(hpc_slice, None::<HpcAction>, Message::HpcActionSelected)
        .placeholder(if app.watch_monitor.is_some() {
            "HPC (Watching)"
        } else {
            "HPC"
        })
        .width(Length::Fixed(HPC_PICKER_WIDTH))
        .text_size(12);

    let reset_picker = pick_list(
        &ResetAction::ALL[..],
        None::<ResetAction>,
        Message::ResetActionSelected,
    )
    .placeholder("Reset")
    .width(Length::Fixed(RESET_PICKER_WIDTH))
    .text_size(12);

    let tool = app.active_tool;
    let nav_active = matches!(tool, ViewportTool::Navigate);
    let sel_active = matches!(tool, ViewportTool::Select);
    let cap_active = matches!(tool, ViewportTool::DrawCap(_));
    let poly_active = matches!(tool, ViewportTool::DrawPolygon(_));
    let emplace_active = matches!(tool, ViewportTool::EmplaceCrater);

    let nav_btn = button(text("Navigate").size(12))
        .padding([4, 8])
        .style(if nav_active {
            button::primary
        } else {
            button::subtle
        })
        .on_press(Message::SetViewportTool(ViewportTool::Navigate));

    let select_btn = button(text("Select").size(12))
        .padding([4, 8])
        .style(if sel_active {
            button::primary
        } else {
            button::subtle
        })
        .on_press(Message::SetViewportTool(ViewportTool::Select));

    let draw_cap_btn = button(text("Draw Cap").size(12))
        .padding([4, 7])
        .style(if cap_active {
            button::primary
        } else {
            button::subtle
        })
        .on_press(Message::SetViewportTool(ViewportTool::DrawCap(
            CapTarget::AnalysisFocus,
        )));

    let draw_poly_btn = button(text("Draw Polygon").size(12))
        .padding([4, 7])
        .style(if poly_active {
            button::primary
        } else {
            button::subtle
        })
        .on_press(Message::SetViewportTool(ViewportTool::DrawPolygon(
            PolygonTarget::AnalysisRegion,
        )));

    let is_global = v.camera.mode == ViewMode::Global;
    let global_btn = button(text("Global").size(12))
        .padding([4, 8])
        .style(if is_global {
            button::primary
        } else {
            button::subtle
        })
        .on_press(Message::SetViewMode(ViewMode::Global));

    let local_btn = button(text("Local").size(12))
        .padding([4, 8])
        .style(if !is_global {
            button::primary
        } else {
            button::subtle
        })
        .on_press(Message::SetViewMode(ViewMode::Local));

    let reset_cam_btn = button(text("Reset Camera").size(12))
        .padding([4, 7])
        .style(button::subtle)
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
        button::secondary
    } else {
        button::subtle
    })
    .on_press(Message::ToggleRightSidebar);

    let mut bar = row![
        left_toggle,
        text("CRATERMAKER").size(13),
        new_btn,
        open_btn,
        surface_setup_btn,
        preset_picker,
        hpc_picker,
        reset_picker,
        Space::new().width(Length::Fill),
        nav_btn,
        select_btn,
        draw_cap_btn,
        draw_poly_btn,
    ]
    .spacing(5)
    .align_y(Alignment::Center);

    if v.execution_mode == ExecutionMode::Emplace || emplace_active {
        bar = bar.push(
            button(text("Emplace Pointer").size(12))
                .padding([4, 7])
                .style(if emplace_active {
                    button::danger
                } else {
                    button::subtle
                })
                .on_press(Message::SetViewportTool(ViewportTool::EmplaceCrater)),
        );
    }

    if let ViewportTool::DrawPolygon(target) = tool
        && v.live_polygon_vertices.len() >= 3
    {
        bar = bar.push(
            button(text("Close Polygon").size(12))
                .padding([4, 7])
                .style(button::success)
                .on_press(Message::CloseActivePolygon(target)),
        );
    }

    if v.selected_cap().is_some() {
        bar = bar.push(
            button(text("Create Local View").size(12))
                .padding([4, 8])
                .style(button::success)
                .on_press(Message::CreateLocalViewFromSelection),
        );
    }

    if v.local_view_cap_override.is_some() {
        bar = bar.push(
            button(text("Default View").size(12))
                .padding([4, 8])
                .style(button::secondary)
                .on_press(Message::ResetToDefaultView),
        );
    }

    if let Some(ver) = app.updater.badge_version() {
        bar = bar.push(
            button(text(format!("Update v{ver}")).size(12))
                .padding([4, 8])
                .style(button::success)
                .on_press(Message::OpenUpdateDialog),
        );
    }

    if let Some(ref worker) = app.worker {
        let cancelling = worker.is_cancelling();
        bar = bar.push(
            button(
                text(if cancelling {
                    "Cancelling..."
                } else {
                    "✕ Cancel"
                })
                .size(11.5),
            )
            .padding([4, 8])
            .style(button::danger)
            .on_press_maybe((!cancelling).then_some(Message::CancelActiveWorker)),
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
        .style(|theme: &Theme| {
            let ext = theme.extended_palette();
            container::Style {
                background: Some(ext.background.weakest.color.into()),
                text_color: Some(ext.background.weakest.text),
                ..Default::default()
            }
        })
        .into()
}
