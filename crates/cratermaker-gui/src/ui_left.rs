//! Collapsible Left Sidebar & Floating `Target & Surface Setup` Viewport Dialog (`ui_left.rs`):
//! 1. **Floating Viewport Dialog (`build_target_surface_dialog`)**: Active only when building or
//!    rebuilding a surface grid, positioned over the central 3D viewport to indicate that building
//!    a surface replaces any existing surface.
//! 2. **Left Sidebar (`build_left_sidebar`)**:
//!    - Top collapsible card: `Subsurface & Counting`
//!    - Second collapsible card: `Impactors & Cratering` (`Projectile`, `Scaling`, `Production`, `Morphology`)
//!    - Bottom execution card: **3-Way Slider Toggle (`Emplace` | `Populate` | `Run`)** with the
//!      red circular trigger button, `N > D` vs `Time range`, `Number of intervals` vs `Time interval`,
//!      and Pause / Resume controls.

use crate::app::{CratermakerApp, Message};
use crate::viewport::{CapTarget, PolygonTarget, ViewportTool};
use crate::{EmplaceSizeMode, ExecutionMode};
use cratermaker_core::counting::sfd::STANDARD_REF_DIAMETERS_M;
use cratermaker_core::scaling::MATERIAL_CATALOGUE;
use cratermaker_core::simulation::{
    GridResourceEstimate, GridResourceSeverity, IntervalSubdivisionMode, MAX_SAFE_GRID_FACES,
    MorphologyModelKind, ProductionModelKind, ProjectileModelKind, RayModel, RunScheduleMode,
    ScalingModelKind, SurfaceModelKind, format_byte_size, format_element_count,
};
use cratermaker_core::subsurface::TransportMode;
use cratermaker_core::target::TARGET_CATALOGUE;
use iced::widget::{
    Column, Space, button, center, checkbox, column, container, opaque, pick_list, progress_bar,
    row, rule, scrollable, slider, text, text_input, toggler,
};
use iced::{Alignment, Border, Color, Element, Length, Theme};

const LEFT_SIDEBAR_WIDTH: f32 = 336.0;
const SETUP_DIALOG_WIDTH: f32 = 640.0;
const SETUP_BACKDROP_ALPHA: f32 = 0.62;
const LABEL_COL_WIDTH: f32 = 94.0;
const EXEC_TOGGLE_LABEL_WIDTH: f32 = 52.0;
const ZAHNLE_CASE_PICKER_WIDTH: f32 = 90.0;
const TRIGGER_BUTTON_SIZE: f32 = 36.0;
const PROGRESS_BAR_GIRTH: f32 = 6.0;

/// Standard reference diameters `D` for `N > D` selection (`Populate` and `Run` modes),
/// backed by [`STANDARD_REF_DIAMETERS_M`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RefDiameterChoice {
    /// `D = 0.1 km` (`100 m`).
    M100,
    /// `D = 1 km` (`1,000 m`).
    Km1,
    /// `D = 4 km` (`4,000 m`).
    Km4,
    /// `D = 10 km` (`10,000 m`).
    Km10,
    /// `D = 20 km` (`20,000 m`).
    Km20,
    /// `D = 64 km` (`64,000 m`).
    Km64,
    /// Custom user-specified reference diameter `D` (`km`).
    Custom,
}

impl RefDiameterChoice {
    const STANDARD_VARIANTS: [Self; 6] = [
        Self::M100,
        Self::Km1,
        Self::Km4,
        Self::Km10,
        Self::Km20,
        Self::Km64,
    ];

    /// All selectable reference diameter choices in dropdown order.
    pub const ALL: [Self; 7] = [
        Self::M100,
        Self::Km1,
        Self::Km4,
        Self::Km10,
        Self::Km20,
        Self::Km64,
        Self::Custom,
    ];

    /// Match `d_m` (meters) against [`STANDARD_REF_DIAMETERS_M`], falling back to [`Self::Custom`].
    pub fn from_meters(d_m: f64) -> Self {
        for (variant, &std_m) in Self::STANDARD_VARIANTS
            .into_iter()
            .zip(STANDARD_REF_DIAMETERS_M.iter())
        {
            if (d_m - std_m).abs() <= 1.0e-3 * std_m {
                return variant;
            }
        }
        Self::Custom
    }

    /// Standard reference diameter in meters from [`STANDARD_REF_DIAMETERS_M`], or `None` for [`Self::Custom`].
    pub fn meters(self) -> Option<f64> {
        Self::STANDARD_VARIANTS
            .iter()
            .position(|&v| v == self)
            .map(|idx| STANDARD_REF_DIAMETERS_M[idx])
    }
}

impl std::fmt::Display for RefDiameterChoice {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self.meters() {
            Some(d_m) if d_m < 1_000.0 => write!(f, "D = {:.1} km ({:.0} m)", d_m * 1e-3, d_m),
            Some(d_m) => write!(f, "D = {:.0} km", d_m * 1e-3),
            None => f.write_str("Custom D (km)"),
        }
    }
}

/// Messages emitted by the Left Sidebar & Floating Target/Surface Setup Dialog.
#[derive(Debug, Clone)]
pub enum LeftMsg {
    ToggleTopCard,
    ToggleBottomCard,

    // Target & Surface Setup (in floating viewport dialog)
    TargetBodySelected(String),
    TargetRadiusKmInput(String),
    TargetMassKgInput(String),
    TargetMaterialSelected(String),
    TargetTransitionSelected(String),
    TargetDensityInput(String),

    SurfaceModelSelected(SurfaceModelKind),
    SurfaceGridLevelChanged(f32),
    SurfacePixInput(String),
    SurfaceLocalLonInput(String),
    SurfaceLocalLatInput(String),
    SurfaceLocalRadiusKmInput(String),
    SurfaceSuperdomainScaleInput(String),
    SurfaceArbitraryFacesInput(String),
    AddDemDialog,
    ClearDemFiles,
    RemoveDemFile(usize),
    DemUrlInput(String),
    AddDemUrl,
    SuperdomainDemInput(String),
    BuildSurfaceGrid,

    // Subsurface (always editable)
    ToggleSubsurface(bool),
    TransportModeSelected(String),
    InitialRegolithInput(String),
    SecondaryMixingInput(String),
    MaxLayersInput(String),
    NewMaterialNameInput(String),
    NewMaterialDensityInput(String),
    NewMaterialAlbedoInput(String),
    AddMaterial,
    DepositMaterialSelected(String),
    DepositThicknessInput(String),
    DepositFragmentedInput(String),
    DepositAgeInput(String),
    DepositAddElevToggled(bool),
    ApplyUniformDeposit,
    ApplyShapedDeposit,

    // Raster data (files or URLs) sampled onto elevation or a data layer
    RasterSourceInput(String),
    BrowseRaster,
    RasterToDataLayer(bool),
    RasterNameInput(String),
    RasterLongNameInput(String),
    RasterUnitsInput(String),
    RasterOrderSelected(u8),
    RasterOverwriteToggled(bool),
    RasterRegionLocal,
    RasterRegionWhole,
    ApplyRaster,

    // Counting (always editable)
    ToggleCounting(bool),
    ToggleSaveObserved(bool),
    ToggleSaveEmplaced(bool),
    ToggleCountSuperdomain(bool),
    CutoffInput(String),
    ShardSizeInput(String),

    // Projectile (always editable)
    ProjectileModelSelected(ProjectileModelKind),
    ProjectileMonteCarloToggled(bool),
    ProjectileVelocityInput(String),
    ProjectileAngleInput(String),
    ProjectileDirectionInput(String),
    ProjectileDensityInput(String),

    // Scaling (always editable)
    ScalingModelSelected(ScalingModelKind),
    ScalingMaterialSelected(String),
    ScalingK1Input(String),
    ScalingMuInput(String),
    ScalingYbarInput(String),
    ScalingSimpleEnlInput(String),
    ScalingComplexEnlInput(String),
    ScalingFinalExpInput(String),

    // Production (always editable)
    ProductionModelSelected(ProductionModelKind),
    ProductionVersionInput(String),
    ProductionZahnleCaseSelected(String),
    ProductionDecayToggled(bool),
    ProductionPowerlawN1Input(String),
    ProductionPowerlawSlopeInput(String),
    SmallestCraterInput(String),
    LargestCraterInput(String),
    LoadQuasiMcDialog,
    ClearQuasiMc,
    ZoneMaxDiamKmInput(String),
    ZoneStandoffInput(String),
    ClearProtectedZones,

    // Morphology (always editable)
    MorphologyModelSelected(MorphologyModelKind),
    RayModelSelected(RayModel),
    ToggleRays(bool),
    ToggleSlopeCollapse(bool),
    ToggleSubpixelDeg(bool),
    ToggleConserveVolume(bool),
    MorphFeInput(String),
    MorphEjectaSoftenInput(String),
    MorphDegFactorInput(String),
    MorphDegRbInput(String),
    MorphDegPsi1Input(String),
    MorphDegPsi2Input(String),
    MorphDegDeltaInput(String),
    ToggleRegEjecta(bool),
    ToggleRegBreccia(bool),
    ToggleRegDiffusion(bool),
    ToggleRegSlope(bool),

    // 3-Way Execution Card (`Emplace` | `Populate` | `Run`)
    ExecutionModeSelected(ExecutionMode),

    // Emplace mode controls
    EmplaceSizeModeSelected(EmplaceSizeMode),
    ManualDiamKmInput(String),
    ManualVelocityKmsInput(String),
    ManualAngleInput(String),
    ManualDirectionInput(String),
    ManualLonInput(String),
    ManualLatInput(String),
    ManualMorphOverrideSelected(String),
    EmplaceManualNow,

    // Populate mode controls
    PopulateModeSelected(RunScheduleMode),
    PopulateDChoiceSelected(RefDiameterChoice),
    PopulateCustomDKmInput(String),
    PopulateNInput(String),
    PopulateTimeStartInput(String),
    PopulateTimeEndInput(String),
    ExecutePopulateNow,

    // Run mode controls
    RunnerModeSelected(RunScheduleMode),
    RunnerSubdivisionSelected(IntervalSubdivisionMode),
    RunnerDChoiceSelected(RefDiameterChoice),
    RunnerCustomDKmInput(String),
    RunnerTimeStartInput(String),
    RunnerTimeEndInput(String),
    RunnerNStartInput(String),
    RunnerNEndInput(String),
    RunnerNIntervalInput(String),
    RunnerTimeIntervalInput(String),
    RunnerSeedInput(String),
    RunnerToggleBranch(bool),
    RunnerToggleLiveIntra(bool),
    StartRunNow,
    PauseSimulation,
    ResumeSimulation,
    DiscardPausedRun,
}

const TRANSITION_TYPES: [&str; 2] = ["silicate", "ice"];
const TRANSPORT_MODES: [&str; 2] = ["inverted_stratigraphy", "well_mixed"];
const ZAHNLE_CASES: [&str; 2] = ["A", "B"];
const MORPH_OVERRIDES: [&str; 5] = ["auto", "normal", "flat", "concentric", "multiring"];

/// Build the collapsible Left Sidebar (`Subsurface & Counting`, `Impactors & Cratering`,
/// and the pinned 3-Way `Emplace | Populate | Run` execution card).
pub fn build_left_sidebar(app: &CratermakerApp) -> Element<'_, Message> {
    let top_card = build_subsurface_counting_card(app);
    let bottom_card = build_impactors_cratering_card(app);
    let exec_card = build_three_way_execution_card(app);

    container(
        column![
            scrollable(column![top_card, bottom_card].spacing(10).padding([10, 10]),)
                .height(Length::Fill),
            rule::horizontal(1),
            container(exec_card).padding([8, 10]),
        ]
        .height(Length::Fill),
    )
    .width(Length::Fixed(LEFT_SIDEBAR_WIDTH))
    .height(Length::Fill)
    .into()
}

/// Floating `Target & Surface Setup` dialog rendered directly over the central 3D viewport
/// when creating or rebuilding a surface mesh.
pub fn build_target_surface_dialog(app: &CratermakerApp) -> Element<'_, Message> {
    let v = &app.viewer;
    let busy = app.worker.is_some();

    // If user clicked "Pick Local Cap on Globe", step aside into a compact top prompt banner
    // so the globe underneath is unobstructed for clicking and dragging!
    if app.active_tool == ViewportTool::DrawCap(CapTarget::SurfaceLocal) {
        return container(
            container(
                row![
                    text("Click center and drag outward on the globe to size the Local Surface Cap...")
                        .size(12),
                    Space::new().width(Length::Fill),
                    button(text("Back to Setup").size(11.5))
                        .padding([4, 10])
                        .style(button::secondary)
                        .on_press(Message::SetViewportTool(ViewportTool::Navigate)),
                ]
                .spacing(10)
                .align_y(Alignment::Center),
            )
            .padding([8, 14])
            .width(Length::Fill)
            .style(container::bordered_box),
        )
        .padding([12, 20])
        .width(Length::Fill)
        .into();
    }

    let mut body_names: Vec<String> = TARGET_CATALOGUE
        .iter()
        .map(|e| e.name.to_string())
        .collect();
    body_names.push("Custom".to_string());
    let current_body = if TARGET_CATALOGUE
        .iter()
        .any(|e| e.name.eq_ignore_ascii_case(&v.config.target.name))
    {
        v.config.target.name.clone()
    } else {
        "Custom".to_string()
    };
    let mat_names: Vec<String> = MATERIAL_CATALOGUE.iter().map(|m| m.0.to_string()).collect();
    let trans_opts: Vec<String> = TRANSITION_TYPES.iter().map(|s| (*s).to_string()).collect();

    let g_ms2 = v.config.target.gravity();
    let vesc_kms = v.config.target.escape_velocity() * 1.0e-3;

    let target_col = column![
        section_header("TARGET BODY"),
        labeled_control(
            "Body",
            pick_list(body_names, Some(current_body), |s| {
                Message::Left(LeftMsg::TargetBodySelected(s))
            })
            .width(Length::Fill)
            .text_size(12)
            .into(),
        ),
        two_col_inputs(
            "Radius (km)",
            &app.inputs.target_radius_km,
            !busy,
            |s| Message::Left(LeftMsg::TargetRadiusKmInput(s)),
            "Mass (kg)",
            &app.inputs.target_mass_kg,
            !busy,
            |s| Message::Left(LeftMsg::TargetMassKgInput(s)),
        ),
        text(format!(
            "Gravity: {g_ms2:.3} m/s² • Escape velocity: {vesc_kms:.2} km/s"
        ))
        .size(11)
        .style(text::secondary),
        labeled_control(
            "Material",
            pick_list(mat_names, Some(v.config.target.material.clone()), |s| {
                Message::Left(LeftMsg::TargetMaterialSelected(s))
            },)
            .width(Length::Fill)
            .text_size(12)
            .into(),
        ),
        row![
            column![
                text("Transition type").size(10.5).style(text::secondary),
                pick_list(
                    trans_opts,
                    Some(v.config.target.transition_scale_type.clone()),
                    |s| Message::Left(LeftMsg::TargetTransitionSelected(s)),
                )
                .width(Length::Fill)
                .text_size(12),
            ]
            .spacing(2)
            .width(Length::FillPortion(1)),
            column![
                text("Density (kg/m³)").size(10.5).style(text::secondary),
                num_input(&app.inputs.target_density, !busy, |s| {
                    Message::Left(LeftMsg::TargetDensityInput(s))
                }),
            ]
            .spacing(2)
            .width(Length::FillPortion(1)),
        ]
        .spacing(6),
    ]
    .spacing(6)
    .width(Length::FillPortion(1));

    let mut surf_col = column![
        section_header("SURFACE MESH"),
        labeled_control(
            "Mesh type",
            pick_list(
                &SurfaceModelKind::ALL[..],
                Some(v.config.surface.model),
                |m| Message::Left(LeftMsg::SurfaceModelSelected(m)),
            )
            .width(Length::Fill)
            .text_size(12)
            .into(),
        ),
    ]
    .spacing(6)
    .width(Length::FillPortion(1));

    let est = v.config.estimate_grid_resources();

    match v.config.surface.model {
        SurfaceModelKind::Icosphere => {
            let gl = v.config.surface.grid_level;
            let nf_str = format_element_count(est.total_faces);
            let px_str = format_resolution_m(est.effective_pix_m);
            surf_col = surf_col
                .push(
                    text(format!("Grid level: {gl} ({nf_str} faces, ~{px_str}/cell)"))
                        .size(11)
                        .style(text::secondary),
                )
                .push(
                    slider(1.0..=12.0, gl as f32, |val| {
                        Message::Left(LeftMsg::SurfaceGridLevelChanged(val))
                    })
                    .step(1.0_f32),
                );
        }
        SurfaceModelKind::HiResLocal | SurfaceModelKind::DataSurface => {
            surf_col = surf_col
                .push(two_col_inputs(
                    "Pixel size (m)",
                    &app.inputs.surface_pix_m,
                    !busy,
                    |s| Message::Left(LeftMsg::SurfacePixInput(s)),
                    "Cap radius (km)",
                    &app.inputs.surface_local_rad_km,
                    !busy,
                    |s| Message::Left(LeftMsg::SurfaceLocalRadiusKmInput(s)),
                ))
                .push(two_col_inputs(
                    "Center longitude (°)",
                    &app.inputs.surface_local_lon,
                    !busy,
                    |s| Message::Left(LeftMsg::SurfaceLocalLonInput(s)),
                    "Center latitude (°)",
                    &app.inputs.surface_local_lat,
                    !busy,
                    |s| Message::Left(LeftMsg::SurfaceLocalLatInput(s)),
                ))
                .push(single_col_input(
                    "Superdomain scale (-1 = auto)",
                    &app.inputs.surface_super_scale,
                    !busy,
                    |s| Message::Left(LeftMsg::SurfaceSuperdomainScaleInput(s)),
                ))
                .push(
                    button(text("Pick Local Cap on Globe").size(11.5))
                        .padding([4, 8])
                        .width(Length::Fill)
                        .style(button::secondary)
                        .on_press(Message::SetViewportTool(ViewportTool::DrawCap(
                            CapTarget::SurfaceLocal,
                        ))),
                );
            if v.config.surface.model == SurfaceModelKind::DataSurface {
                surf_col = surf_col.push(datasurface_dem_controls(app, busy));
            }
        }
        SurfaceModelKind::Arbitrary => {
            surf_col = surf_col.push(single_col_input(
                "Target face count",
                &app.inputs.surface_arb_faces,
                !busy,
                |s| Message::Left(LeftMsg::SurfaceArbitraryFacesInput(s)),
            ));
        }
    }

    let warning_banner: Element<'_, Message> = if v.grid_locked {
        container(
            text(
                "Warning: Building a new surface grid will replace the active surface and delete existing simulation intervals in the target directory.",
            )
            .size(11.5)
            .style(text::danger),
        )
        .padding([7, 10])
        .width(Length::Fill)
        .style(container::rounded_box)
        .into()
    } else {
        container(
            text(
                "Configure the target body and surface mesh below, then build the surface grid to begin modeling.",
            )
            .size(11.5)
            .style(text::secondary),
        )
        .padding([7, 10])
        .width(Length::Fill)
        .style(container::rounded_box)
        .into()
    };

    let simdir_row = row![
        text(format!(
            "Simulation directory: {}",
            v.config.sim_dir.display()
        ))
        .size(11.5)
        .style(text::secondary),
        Space::new().width(Length::Fill),
        button(text("Browse...").size(11.5))
            .padding([4, 9])
            .style(button::secondary)
            .on_press_maybe((!busy).then_some(Message::SetSimDirDialog)),
    ]
    .spacing(8)
    .align_y(Alignment::Center);

    let estimate_panel = build_grid_resource_estimate_box(&est);
    let blocked_by_limits = est.pix_below_precision_limit || est.total_faces > MAX_SAFE_GRID_FACES;
    let cancelling = app.worker.as_ref().is_some_and(|w| w.is_cancelling());

    let action_row = if busy {
        row![
            text(&v.status_text).size(11.5).style(text::secondary),
            Space::new().width(Length::Fill),
            button(
                text(if cancelling {
                    "Cancelling..."
                } else {
                    "✕  Cancel Build"
                })
                .size(12.5),
            )
            .padding([7, 16])
            .style(button::danger)
            .on_press_maybe((!cancelling).then_some(Message::CancelActiveWorker)),
        ]
        .spacing(10)
        .align_y(Alignment::Center)
    } else {
        let mut r = row![Space::new().width(Length::Fill)]
            .spacing(8)
            .align_y(Alignment::Center);
        if v.grid_locked {
            r = r.push(
                button(text("Close").size(12))
                    .padding([6, 12])
                    .style(button::secondary)
                    .on_press(Message::CloseSurfaceSetupDialog),
            );
        }
        let build_label = if v.grid_locked {
            "Replace Existing & Build Surface Grid"
        } else {
            "Build Surface Grid"
        };
        r.push(
            button(text(build_label).size(12.5))
                .padding([7, 16])
                .style(if v.grid_locked {
                    button::danger
                } else {
                    button::primary
                })
                .on_press_maybe(
                    (!blocked_by_limits).then_some(Message::Left(LeftMsg::BuildSurfaceGrid)),
                ),
        )
    };

    let mut card_col = column![
        row![
            text("Target & Surface Setup").size(15.5),
            Space::new().width(Length::Fill),
            text(if v.grid_locked {
                "[Rebuilding Destroys Current Surface]"
            } else {
                "[Initial Surface Setup]"
            })
            .size(11)
            .style(if v.grid_locked {
                text::warning
            } else {
                text::secondary
            }),
        ]
        .align_y(Alignment::Center),
        warning_banner,
        simdir_row,
        rule::horizontal(1),
        row![target_col, rule::vertical(1), surf_col]
            .spacing(14)
            .height(Length::Shrink),
        rule::horizontal(1),
        estimate_panel,
        action_row,
    ]
    .spacing(10);

    if busy {
        card_col = card_col
            .push(progress_bar(0.0..=1.0, app.worker_progress_frac).girth(PROGRESS_BAR_GIRTH));
    }

    opaque(
        container(center(
            container(card_col)
                .width(Length::Fixed(SETUP_DIALOG_WIDTH))
                .padding(18)
                .style(|theme: &Theme| {
                    let ext = theme.extended_palette();
                    container::Style {
                        background: Some(ext.background.weakest.color.into()),
                        text_color: Some(ext.background.weakest.text),
                        border: Border {
                            color: ext.background.strong.color,
                            width: 1.5,
                            radius: 9.0.into(),
                        },
                        ..Default::default()
                    }
                }),
        ))
        .width(Length::Fill)
        .height(Length::Fill)
        .style(|_| container::Style {
            background: Some(
                Color {
                    a: SETUP_BACKDROP_ALPHA,
                    ..Color::BLACK
                }
                .into(),
            ),
            ..Default::default()
        }),
    )
}

fn build_subsurface_counting_card(app: &CratermakerApp) -> Element<'_, Message> {
    let v = &app.viewer;
    let busy = app.worker.is_some();

    let header_btn = button(
        row![
            text(if app.left_top_expanded {
                "▼ DATA, SUBSURFACE & COUNTING"
            } else {
                "▶ DATA, SUBSURFACE & COUNTING"
            })
            .size(12),
            Space::new().width(Length::Fill),
            text("[Live Editable]").size(11).style(text::secondary),
        ]
        .align_y(Alignment::Center),
    )
    .width(Length::Fill)
    .padding([7, 10])
    .style(button::subtle)
    .on_press(Message::Left(LeftMsg::ToggleTopCard));

    if !app.left_top_expanded {
        return card_box(column![header_btn]);
    }

    // ---- SUBSURFACE ----
    let tmode_str = match v.config.subsurface.transport_mode {
        TransportMode::InvertedStratigraphy => "inverted_stratigraphy".to_string(),
        TransportMode::WellMixed => "well_mixed".to_string(),
    };
    let tmode_opts: Vec<String> = TRANSPORT_MODES.iter().map(|s| (*s).to_string()).collect();
    let tracked_mats: Vec<String> = v
        .config
        .subsurface
        .materials
        .iter()
        .map(|m| m.name.clone())
        .collect();

    let mut sub_sec = column![
        section_header("SUBSURFACE"),
        toggler(v.config.subsurface.enabled)
            .label("Enable stratigraphic composition")
            .on_toggle(|b| Message::Left(LeftMsg::ToggleSubsurface(b)))
            .text_size(12),
    ]
    .spacing(5);

    if v.config.subsurface.enabled {
        sub_sec = sub_sec
            .push(labeled_control(
                "Transport",
                pick_list(tmode_opts, Some(tmode_str), |s| {
                    Message::Left(LeftMsg::TransportModeSelected(s))
                })
                .width(Length::Fill)
                .text_size(11)
                .into(),
            ))
            .push(two_col_inputs(
                "Initial regolith (m)",
                &app.inputs.sub_init_regolith,
                true,
                |s| Message::Left(LeftMsg::InitialRegolithInput(s)),
                "Secondary mixing",
                &app.inputs.sub_sec_mixing,
                true,
                |s| Message::Left(LeftMsg::SecondaryMixingInput(s)),
            ))
            .push(single_col_input(
                "Maximum layers per face",
                &app.inputs.sub_max_layers,
                true,
                |s| Message::Left(LeftMsg::MaxLayersInput(s)),
            ))
            .push(
                text(format!(
                    "Tracked materials ({}): {}",
                    tracked_mats.len(),
                    tracked_mats.join(", ")
                ))
                .size(11)
                .style(text::secondary),
            )
            .push(
                row![
                    text_input("Material name", &app.inputs.new_mat_name)
                        .on_input(|s| Message::Left(LeftMsg::NewMaterialNameInput(s)))
                        .size(11)
                        .padding(4)
                        .width(Length::FillPortion(2)),
                    text_input("Density", &app.inputs.new_mat_density)
                        .on_input(|s| Message::Left(LeftMsg::NewMaterialDensityInput(s)))
                        .size(11)
                        .padding(4)
                        .width(Length::FillPortion(1)),
                    text_input("Albedo", &app.inputs.new_mat_albedo)
                        .on_input(|s| Message::Left(LeftMsg::NewMaterialAlbedoInput(s)))
                        .size(11)
                        .padding(4)
                        .width(Length::FillPortion(1)),
                    button(text("Add").size(11))
                        .padding([4, 6])
                        .style(button::secondary)
                        .on_press(Message::Left(LeftMsg::AddMaterial)),
                ]
                .spacing(4),
            )
            .push(
                text(format!(
                    "Material sources ({} active):",
                    v.config.subsurface.deposits.len()
                ))
                .size(11)
                .style(text::secondary),
            )
            .push(labeled_control(
                "Deposit material",
                pick_list(
                    tracked_mats,
                    Some(v.pending_deposit.material_name.clone()),
                    |s| Message::Left(LeftMsg::DepositMaterialSelected(s)),
                )
                .width(Length::Fill)
                .text_size(11)
                .into(),
            ))
            .push(two_col_inputs(
                "Thickness (m)",
                &app.inputs.dep_thickness_m,
                true,
                |s| Message::Left(LeftMsg::DepositThicknessInput(s)),
                "Fragmented (0–1)",
                &app.inputs.dep_fragmented,
                true,
                |s| Message::Left(LeftMsg::DepositFragmentedInput(s)),
            ))
            .push(
                row![
                    column![
                        text("Age (Ma)").size(11).style(text::secondary),
                        num_input(&app.inputs.dep_age_ma, true, |s| {
                            Message::Left(LeftMsg::DepositAgeInput(s))
                        }),
                    ]
                    .spacing(2)
                    .width(Length::FillPortion(1)),
                    checkbox(v.pending_deposit.add_to_surface_elevation)
                        .label("Add to elevation")
                        .on_toggle(|b| Message::Left(LeftMsg::DepositAddElevToggled(b)))
                        .text_size(11)
                        .size(14),
                ]
                .spacing(8)
                .align_y(Alignment::End),
            )
            .push(
                text(format!(
                    "Shape: {}",
                    v.pending_deposit.shape.summary_label()
                ))
                .size(10.5)
                .style(text::secondary),
            )
            .push(
                row![
                    button(text("Draw Cap").size(11))
                        .padding([4, 6])
                        .width(Length::FillPortion(1))
                        .style(button::secondary)
                        .on_press(Message::SetViewportTool(ViewportTool::DrawCap(
                            CapTarget::SubsurfaceDeposit
                        ))),
                    button(text("Draw Polygon").size(11))
                        .padding([4, 6])
                        .width(Length::FillPortion(1))
                        .style(button::secondary)
                        .on_press(Message::SetViewportTool(ViewportTool::DrawPolygon(
                            PolygonTarget::SubsurfaceDeposit
                        ))),
                ]
                .spacing(5),
            )
            .push(
                row![
                    button(text("Apply to Region").size(11))
                        .padding([4, 6])
                        .width(Length::FillPortion(1))
                        .style(button::primary)
                        .on_press_maybe(
                            (!busy).then_some(Message::Left(LeftMsg::ApplyShapedDeposit))
                        ),
                    button(text("Apply Globally").size(11))
                        .padding([4, 6])
                        .width(Length::FillPortion(1))
                        .style(button::secondary)
                        .on_press_maybe(
                            (!busy).then_some(Message::Left(LeftMsg::ApplyUniformDeposit))
                        ),
                ]
                .spacing(5),
            );
    }

    // ---- COUNTING ----
    let raster_sec = raster_data_section(app, busy);

    let count_sec = column![
        section_header("COUNTING"),
        toggler(v.config.counting.enabled)
            .label("Enable crater counting")
            .on_toggle(|b| Message::Left(LeftMsg::ToggleCounting(b)))
            .text_size(12),
        row![
            checkbox(v.config.counting.save_observed)
                .label("Observed")
                .on_toggle(|b| Message::Left(LeftMsg::ToggleSaveObserved(b)))
                .text_size(11)
                .size(14),
            checkbox(v.config.counting.save_emplaced)
                .label("Emplaced")
                .on_toggle(|b| Message::Left(LeftMsg::ToggleSaveEmplaced(b)))
                .text_size(11)
                .size(14),
            checkbox(v.config.counting.count_superdomain)
                .label("Superdomain")
                .on_toggle(|b| Message::Left(LeftMsg::ToggleCountSuperdomain(b)))
                .text_size(11)
                .size(14),
        ]
        .spacing(8),
        two_col_inputs(
            "Depth/diameter cutoff",
            &app.inputs.count_cutoff,
            true,
            |s| Message::Left(LeftMsg::CutoffInput(s)),
            "Shard size",
            &app.inputs.count_shard,
            true,
            |s| Message::Left(LeftMsg::ShardSizeInput(s)),
        ),
    ]
    .spacing(5);

    card_box(
        column![
            header_btn,
            container(
                column![
                    raster_sec,
                    rule::horizontal(1),
                    sub_sec,
                    rule::horizontal(1),
                    count_sec
                ]
                .spacing(9)
            )
            .padding([8, 10]),
        ]
        .spacing(2),
    )
}

fn build_impactors_cratering_card(app: &CratermakerApp) -> Element<'_, Message> {
    let v = &app.viewer;

    let header_btn = button(
        row![
            text(if app.left_bottom_expanded {
                "▼ IMPACTORS & CRATERING"
            } else {
                "▶ IMPACTORS & CRATERING"
            })
            .size(12),
            Space::new().width(Length::Fill),
            text("[Live Editable]").size(11).style(text::secondary),
        ]
        .align_y(Alignment::Center),
    )
    .width(Length::Fill)
    .padding([7, 10])
    .style(button::subtle)
    .on_press(Message::Left(LeftMsg::ToggleBottomCard));

    if !app.left_bottom_expanded {
        return card_box(column![header_btn]);
    }

    // ---- PROJECTILE ----
    let mut proj_sec = column![
        section_header("PROJECTILE"),
        labeled_control(
            "Population",
            pick_list(
                &ProjectileModelKind::ALL[..],
                Some(v.config.projectile.model),
                |m| Message::Left(LeftMsg::ProjectileModelSelected(m)),
            )
            .width(Length::Fill)
            .text_size(12)
            .into(),
        ),
        toggler(v.config.projectile.monte_carlo)
            .label("Monte Carlo velocity & angle")
            .on_toggle(|b| Message::Left(LeftMsg::ProjectileMonteCarloToggled(b)))
            .text_size(11),
        two_col_inputs(
            if v.config.projectile.monte_carlo {
                "Mean velocity (m/s)"
            } else {
                "Velocity (m/s)"
            },
            &app.inputs.proj_velocity,
            true,
            |s| Message::Left(LeftMsg::ProjectileVelocityInput(s)),
            "Density (kg/m³)",
            &app.inputs.proj_density,
            true,
            |s| Message::Left(LeftMsg::ProjectileDensityInput(s)),
        ),
    ]
    .spacing(5);

    if !v.config.projectile.monte_carlo {
        proj_sec = proj_sec.push(two_col_inputs(
            "Impact angle (°)",
            &app.inputs.proj_angle,
            true,
            |s| Message::Left(LeftMsg::ProjectileAngleInput(s)),
            "Bearing (°)",
            &app.inputs.proj_direction,
            true,
            |s| Message::Left(LeftMsg::ProjectileDirectionInput(s)),
        ));
    }

    // ---- SCALING ----
    let mat_names: Vec<String> = MATERIAL_CATALOGUE.iter().map(|m| m.0.to_string()).collect();
    let scal_sec = column![
        section_header("SCALING"),
        labeled_control(
            "Model",
            pick_list(
                &ScalingModelKind::ALL[..],
                Some(v.config.scaling.model),
                |m| Message::Left(LeftMsg::ScalingModelSelected(m)),
            )
            .width(Length::Fill)
            .text_size(12)
            .into(),
        ),
        labeled_control(
            "Material preset",
            pick_list(mat_names, Some(v.config.scaling.material.clone()), |s| {
                Message::Left(LeftMsg::ScalingMaterialSelected(s))
            })
            .width(Length::Fill)
            .text_size(12)
            .into(),
        ),
        two_col_inputs(
            "Scaling K1",
            &app.inputs.scal_k1,
            true,
            |s| Message::Left(LeftMsg::ScalingK1Input(s)),
            "Exponent mu",
            &app.inputs.scal_mu,
            true,
            |s| Message::Left(LeftMsg::ScalingMuInput(s)),
        ),
        two_col_inputs(
            "Target strength (Pa)",
            &app.inputs.scal_ybar,
            true,
            |s| Message::Left(LeftMsg::ScalingYbarInput(s)),
            "Simple enlargement",
            &app.inputs.scal_simple_enl,
            true,
            |s| Message::Left(LeftMsg::ScalingSimpleEnlInput(s)),
        ),
        two_col_inputs(
            "Complex enlargement",
            &app.inputs.scal_complex_enl,
            true,
            |s| Message::Left(LeftMsg::ScalingComplexEnlInput(s)),
            "Collapse exponent",
            &app.inputs.scal_final_exp,
            true,
            |s| Message::Left(LeftMsg::ScalingFinalExpInput(s)),
        ),
    ]
    .spacing(5);

    // ---- PRODUCTION ----
    let mut prod_sec = column![
        section_header("PRODUCTION"),
        labeled_control(
            "Chronology",
            pick_list(
                &ProductionModelKind::ALL[..],
                Some(v.config.production.model),
                |m| Message::Left(LeftMsg::ProductionModelSelected(m)),
            )
            .width(Length::Fill)
            .text_size(12)
            .into(),
        ),
    ]
    .spacing(5);

    match v.config.production.model {
        ProductionModelKind::Neukum | ProductionModelKind::Robbins => {
            prod_sec = prod_sec.push(labeled_control(
                "Version",
                num_input(&app.inputs.prod_version, true, |s| {
                    Message::Left(LeftMsg::ProductionVersionInput(s))
                }),
            ));
        }
        ProductionModelKind::Zahnle => {
            let zcases: Vec<String> = ZAHNLE_CASES.iter().map(|s| (*s).to_string()).collect();
            prod_sec = prod_sec
                .push(labeled_control(
                    "Body",
                    num_input(&app.inputs.prod_version, true, |s| {
                        Message::Left(LeftMsg::ProductionVersionInput(s))
                    }),
                ))
                .push(
                    row![
                        pick_list(zcases, Some(v.config.production.zahnle_case.clone()), |s| {
                            Message::Left(LeftMsg::ProductionZahnleCaseSelected(s))
                        })
                        .width(Length::Fixed(ZAHNLE_CASE_PICKER_WIDTH))
                        .text_size(11),
                        checkbox(v.config.production.decay)
                            .label("Flux decay")
                            .on_toggle(|b| Message::Left(LeftMsg::ProductionDecayToggled(b)))
                            .text_size(11)
                            .size(14),
                    ]
                    .spacing(8)
                    .align_y(Alignment::Center),
                );
        }
        ProductionModelKind::KuiperBelt => {
            prod_sec = prod_sec
                .push(labeled_control(
                    "Body",
                    num_input(&app.inputs.prod_version, true, |s| {
                        Message::Left(LeftMsg::ProductionVersionInput(s))
                    }),
                ))
                .push(
                    checkbox(v.config.production.decay)
                        .label("Flux decay")
                        .on_toggle(|b| Message::Left(LeftMsg::ProductionDecayToggled(b)))
                        .text_size(11)
                        .size(14),
                );
        }
        ProductionModelKind::PowerLaw => {
            prod_sec = prod_sec.push(two_col_inputs(
                "Reference density (m⁻²)",
                &app.inputs.prod_pl_n1,
                true,
                |s| Message::Left(LeftMsg::ProductionPowerlawN1Input(s)),
                "Slope",
                &app.inputs.prod_pl_slope,
                true,
                |s| Message::Left(LeftMsg::ProductionPowerlawSlopeInput(s)),
            ));
        }
    }

    prod_sec = prod_sec
        .push(
            row![
                column![
                    text("Min diameter (m)").size(10.5).style(text::secondary),
                    text_input("Auto", &app.inputs.smallest_crater_m)
                        .on_input(|s| Message::Left(LeftMsg::SmallestCraterInput(s)))
                        .size(11.5)
                        .padding([3, 6])
                        .width(Length::Fill),
                ]
                .spacing(2)
                .width(Length::FillPortion(1)),
                column![
                    text("Max diameter (m)").size(10.5).style(text::secondary),
                    text_input("Auto", &app.inputs.largest_crater_m)
                        .on_input(|s| Message::Left(LeftMsg::LargestCraterInput(s)))
                        .size(11.5)
                        .padding([3, 6])
                        .width(Length::Fill),
                ]
                .spacing(2)
                .width(Length::FillPortion(1)),
            ]
            .spacing(6),
        )
        .push(
            row![
                text(format!(
                    "Quasi-Monte Carlo: {} craters",
                    v.config.production.quasimc_craters.len()
                ))
                .size(11)
                .style(text::secondary),
                Space::new().width(Length::Fill),
                button(text("Load CSV...").size(11))
                    .padding([3, 7])
                    .style(button::secondary)
                    .on_press(Message::Left(LeftMsg::LoadQuasiMcDialog)),
                button(text("Clear").size(11))
                    .padding([3, 7])
                    .style(button::secondary)
                    .on_press(Message::Left(LeftMsg::ClearQuasiMc)),
            ]
            .spacing(4)
            .align_y(Alignment::Center),
        )
        .push(two_col_inputs(
            "Max zone crater (km)",
            &app.inputs.zone_max_diam_km,
            true,
            |s| Message::Left(LeftMsg::ZoneMaxDiamKmInput(s)),
            "Standoff (radii)",
            &app.inputs.zone_standoff,
            true,
            |s| Message::Left(LeftMsg::ZoneStandoffInput(s)),
        ))
        .push(
            row![
                text(format!(
                    "Protected zones: {}",
                    v.config.production.protected_zones.len()
                ))
                .size(11)
                .style(text::secondary),
                Space::new().width(Length::Fill),
                button(text("Draw Cap").size(11))
                    .padding([3, 7])
                    .style(button::secondary)
                    .on_press(Message::SetViewportTool(ViewportTool::DrawCap(
                        CapTarget::ProtectedZone
                    ))),
                button(text("Clear").size(11))
                    .padding([3, 7])
                    .style(button::secondary)
                    .on_press(Message::Left(LeftMsg::ClearProtectedZones)),
            ]
            .spacing(4)
            .align_y(Alignment::Center),
        );

    // ---- MORPHOLOGY ----
    let morph_sec = column![
        section_header("MORPHOLOGY"),
        labeled_control(
            "Model",
            pick_list(
                &MorphologyModelKind::ALL[..],
                Some(v.config.morphology.model),
                |m| Message::Left(LeftMsg::MorphologyModelSelected(m)),
            )
            .width(Length::Fill)
            .text_size(12)
            .into(),
        ),
        labeled_control(
            "Ray model",
            pick_list(
                &RayModel::ALL[..],
                Some(v.config.morphology.ray_model),
                |m| Message::Left(LeftMsg::RayModelSelected(m)),
            )
            .width(Length::Fill)
            .text_size(12)
            .into(),
        ),
        row![
            checkbox(v.config.morphology.do_rays)
                .label("Rays")
                .on_toggle(|b| Message::Left(LeftMsg::ToggleRays(b)))
                .text_size(11)
                .size(14),
            checkbox(v.config.morphology.do_slope_collapse)
                .label("Slope collapse")
                .on_toggle(|b| Message::Left(LeftMsg::ToggleSlopeCollapse(b)))
                .text_size(11)
                .size(14),
        ]
        .spacing(10),
        row![
            checkbox(v.config.morphology.do_subpixel_degradation)
                .label("Subpixel degradation")
                .on_toggle(|b| Message::Left(LeftMsg::ToggleSubpixelDeg(b)))
                .text_size(11)
                .size(14),
            checkbox(v.config.morphology.conserve_volume)
                .label("Conserve volume")
                .on_toggle(|b| Message::Left(LeftMsg::ToggleConserveVolume(b)))
                .text_size(11)
                .size(14),
        ]
        .spacing(10),
        two_col_inputs(
            "Ejecta extent factor",
            &app.inputs.morph_fe,
            true,
            |s| Message::Left(LeftMsg::MorphFeInput(s)),
            "Ejecta softening",
            &app.inputs.morph_soften,
            true,
            |s| Message::Left(LeftMsg::MorphEjectaSoftenInput(s)),
        ),
        two_col_inputs(
            "Degradation factor",
            &app.inputs.morph_deg_factor,
            true,
            |s| Message::Left(LeftMsg::MorphDegFactorInput(s)),
            "Break radius rb (m)",
            &app.inputs.morph_deg_rb,
            true,
            |s| Message::Left(LeftMsg::MorphDegRbInput(s)),
        ),
        two_col_inputs(
            "Slope psi_1 (< rb)",
            &app.inputs.morph_deg_psi_1,
            true,
            |s| Message::Left(LeftMsg::MorphDegPsi1Input(s)),
            "Slope psi_2 (> rb)",
            &app.inputs.morph_deg_psi_2,
            true,
            |s| Message::Left(LeftMsg::MorphDegPsi2Input(s)),
        ),
        single_col_input(
            "Break width delta",
            &app.inputs.morph_deg_delta,
            true,
            |s| Message::Left(LeftMsg::MorphDegDeltaInput(s)),
        ),
        text("Regolith sources:").size(11).style(text::secondary),
        row![
            checkbox(v.config.morphology.regolith_ejecta)
                .label("Ejecta")
                .on_toggle(|b| Message::Left(LeftMsg::ToggleRegEjecta(b)))
                .text_size(11)
                .size(13),
            checkbox(v.config.morphology.regolith_breccia_lens)
                .label("Breccia lens")
                .on_toggle(|b| Message::Left(LeftMsg::ToggleRegBreccia(b)))
                .text_size(11)
                .size(13),
        ]
        .spacing(10),
        row![
            checkbox(v.config.morphology.regolith_diffusion)
                .label("Diffusion")
                .on_toggle(|b| Message::Left(LeftMsg::ToggleRegDiffusion(b)))
                .text_size(11)
                .size(13),
            checkbox(v.config.morphology.regolith_slope_collapse)
                .label("Slope collapse")
                .on_toggle(|b| Message::Left(LeftMsg::ToggleRegSlope(b)))
                .text_size(11)
                .size(13),
        ]
        .spacing(10),
    ]
    .spacing(5);

    card_box(
        column![
            header_btn,
            container(
                column![
                    proj_sec,
                    rule::horizontal(1),
                    scal_sec,
                    rule::horizontal(1),
                    prod_sec,
                    rule::horizontal(1),
                    morph_sec,
                ]
                .spacing(9),
            )
            .padding([8, 10]),
        ]
        .spacing(2),
    )
}

/// Pinned bottom execution card featuring the **3-way slider toggle (`Emplace` | `Populate` | `Run`)**,
/// red circular trigger button, and mid-run Pause / Resume controls.
fn build_three_way_execution_card(app: &CratermakerApp) -> Element<'_, Message> {
    let v = &app.viewer;
    let running = app.worker.is_some();
    let paused_counts = v.sim.as_ref().and_then(|s| s.paused_status_counts());
    let is_paused = paused_counts.is_some();
    let read_only_watch = app.watch_monitor.is_some();

    let three_way_slider = container(
        row![
            slider_segment_btn(
                "Emplace",
                v.execution_mode == ExecutionMode::Emplace,
                Message::Left(LeftMsg::ExecutionModeSelected(ExecutionMode::Emplace)),
            ),
            slider_segment_btn(
                "Populate",
                v.execution_mode == ExecutionMode::Populate,
                Message::Left(LeftMsg::ExecutionModeSelected(ExecutionMode::Populate)),
            ),
            slider_segment_btn(
                "Run",
                v.execution_mode == ExecutionMode::Run,
                Message::Left(LeftMsg::ExecutionModeSelected(ExecutionMode::Run)),
            ),
        ]
        .spacing(3),
    )
    .padding(3)
    .width(Length::Fill)
    .style(container::rounded_box);

    let mut body = column![three_way_slider].spacing(6);

    match v.execution_mode {
        ExecutionMode::Emplace => {
            let is_proj = v.emplace_size_mode == EmplaceSizeMode::Projectile;
            let size_toggle = row![
                text("Size by")
                    .size(10.5)
                    .width(Length::Fixed(EXEC_TOGGLE_LABEL_WIDTH))
                    .style(text::secondary),
                container(
                    row![
                        slider_segment_btn(
                            "Crater",
                            !is_proj,
                            Message::Left(LeftMsg::EmplaceSizeModeSelected(
                                EmplaceSizeMode::Crater,
                            )),
                        ),
                        slider_segment_btn(
                            "Projectile",
                            is_proj,
                            Message::Left(LeftMsg::EmplaceSizeModeSelected(
                                EmplaceSizeMode::Projectile,
                            )),
                        ),
                    ]
                    .spacing(2),
                )
                .padding(2)
                .width(Length::Fill)
                .style(container::rounded_box),
            ]
            .spacing(6)
            .align_y(Alignment::Center);

            let morph_override_opts: Vec<String> =
                MORPH_OVERRIDES.iter().map(|s| (*s).to_string()).collect();
            let cur_morph_ov = v
                .manual_crater
                .morphology_override
                .clone()
                .unwrap_or_else(|| "auto".to_string());

            let diam_label = if is_proj {
                "Projectile D (km)"
            } else {
                "Crater D (km)"
            };
            let est_crater_km = v.current_emplace_crater_diameter_m() * 1e-3;

            body = body
                .push(size_toggle)
                .push(two_col_inputs(
                    diam_label,
                    &app.inputs.manual_diam_km,
                    !running,
                    |s| Message::Left(LeftMsg::ManualDiamKmInput(s)),
                    "Velocity (km/s)",
                    &app.inputs.manual_velocity_kms,
                    !running,
                    |s| Message::Left(LeftMsg::ManualVelocityKmsInput(s)),
                ))
                .push(two_col_inputs(
                    "Longitude (°)",
                    &app.inputs.manual_lon,
                    !running,
                    |s| Message::Left(LeftMsg::ManualLonInput(s)),
                    "Latitude (°)",
                    &app.inputs.manual_lat,
                    !running,
                    |s| Message::Left(LeftMsg::ManualLatInput(s)),
                ))
                .push(two_col_inputs(
                    "Impact angle (°)",
                    &app.inputs.manual_angle,
                    !running,
                    |s| Message::Left(LeftMsg::ManualAngleInput(s)),
                    "Bearing (°)",
                    &app.inputs.manual_direction,
                    !running,
                    |s| Message::Left(LeftMsg::ManualDirectionInput(s)),
                ))
                .push(labeled_control(
                    "Morphology",
                    pick_list(morph_override_opts, Some(cur_morph_ov), |s| {
                        Message::Left(LeftMsg::ManualMorphOverrideSelected(s))
                    })
                    .width(Length::Fill)
                    .text_size(11.5)
                    .into(),
                ))
                .push(
                    text(format!(
                        "Footprint D ≈ {est_crater_km:.2} km • Drag globe = size • Wheel = velocity • Click = emplace"
                    ))
                    .size(10)
                    .style(text::secondary),
                );
            if running {
                let cancelling = app.worker.as_ref().is_some_and(|w| w.is_cancelling());
                body = body.push(
                    column![
                        button(
                            text(if cancelling {
                                "Cancelling..."
                            } else {
                                "✕  Cancel Operation"
                            })
                            .size(12),
                        )
                        .padding([6, 12])
                        .width(Length::Fill)
                        .style(button::danger)
                        .on_press_maybe((!cancelling).then_some(Message::CancelActiveWorker)),
                        progress_bar(0.0..=1.0, app.worker_progress_frac).girth(PROGRESS_BAR_GIRTH),
                    ]
                    .spacing(5),
                );
            } else {
                body = body.push(
                    row![
                        red_circle_action_button(
                            (!read_only_watch).then_some(Message::Left(LeftMsg::EmplaceManualNow)),
                        ),
                        column![
                            text("Emplace Crater").size(12),
                            text("Forms crater & advances interval +1")
                                .size(10)
                                .style(text::secondary),
                        ]
                        .spacing(1),
                    ]
                    .spacing(10)
                    .align_y(Alignment::Center),
                );
            }
        }

        ExecutionMode::Populate => {
            let is_nd = v.populate_spec.mode == RunScheduleMode::NumberDensity;
            let mode_toggle = row![
                text("Draw by")
                    .size(10.5)
                    .width(Length::Fixed(EXEC_TOGGLE_LABEL_WIDTH))
                    .style(text::secondary),
                container(
                    row![
                        slider_segment_btn(
                            "N > D",
                            is_nd,
                            Message::Left(LeftMsg::PopulateModeSelected(
                                RunScheduleMode::NumberDensity,
                            )),
                        ),
                        slider_segment_btn(
                            "Time range",
                            !is_nd,
                            Message::Left(LeftMsg::PopulateModeSelected(RunScheduleMode::Time)),
                        ),
                    ]
                    .spacing(2),
                )
                .padding(2)
                .width(Length::Fill)
                .style(container::rounded_box),
            ]
            .spacing(6)
            .align_y(Alignment::Center);

            body = body.push(mode_toggle);

            if is_nd {
                body = body.push(labeled_control(
                    "Reference D",
                    pick_list(&RefDiameterChoice::ALL[..], Some(app.pop_d_choice), |ch| {
                        Message::Left(LeftMsg::PopulateDChoiceSelected(ch))
                    })
                    .width(Length::Fill)
                    .text_size(11.5)
                    .into(),
                ));
                if app.pop_d_choice == RefDiameterChoice::Custom {
                    body = body.push(two_col_inputs(
                        "Diameter D (km)",
                        &app.inputs.pop_custom_d_km,
                        !running,
                        |s| Message::Left(LeftMsg::PopulateCustomDKmInput(s)),
                        "Count N (/10⁶ km²)",
                        &app.inputs.pop_n_val,
                        !running,
                        |s| Message::Left(LeftMsg::PopulateNInput(s)),
                    ));
                } else {
                    body = body.push(single_col_input(
                        "Cumulative density N > D (/10⁶ km²)",
                        &app.inputs.pop_n_val,
                        !running,
                        |s| Message::Left(LeftMsg::PopulateNInput(s)),
                    ));
                }
            } else {
                body = body.push(two_col_inputs(
                    "Start time (Ma)",
                    &app.inputs.pop_time_start,
                    !running,
                    |s| Message::Left(LeftMsg::PopulateTimeStartInput(s)),
                    "End time (Ma)",
                    &app.inputs.pop_time_end,
                    !running,
                    |s| Message::Left(LeftMsg::PopulateTimeEndInput(s)),
                ));
            }

            body = body.push(
                checkbox(v.live_intra_interval)
                    .label("Live surface updates")
                    .on_toggle(|b| Message::Left(LeftMsg::RunnerToggleLiveIntra(b)))
                    .text_size(11)
                    .size(14),
            );

            body = body.push(build_run_or_pause_controls(
                app,
                running,
                is_paused,
                paused_counts,
                read_only_watch,
                "Generate Population",
                "Applies population & advances interval +1",
                Message::Left(LeftMsg::ExecutePopulateNow),
            ));
        }

        ExecutionMode::Run => {
            let is_nd = v.schedule.mode == RunScheduleMode::NumberDensity;
            let span_toggle = row![
                text("Span")
                    .size(10.5)
                    .width(Length::Fixed(EXEC_TOGGLE_LABEL_WIDTH))
                    .style(text::secondary),
                container(
                    row![
                        slider_segment_btn(
                            "N > D",
                            is_nd,
                            Message::Left(LeftMsg::RunnerModeSelected(
                                RunScheduleMode::NumberDensity,
                            )),
                        ),
                        slider_segment_btn(
                            "Time range",
                            !is_nd,
                            Message::Left(LeftMsg::RunnerModeSelected(RunScheduleMode::Time)),
                        ),
                    ]
                    .spacing(2),
                )
                .padding(2)
                .width(Length::Fill)
                .style(container::rounded_box),
            ]
            .spacing(6)
            .align_y(Alignment::Center);

            body = body.push(span_toggle);

            if is_nd {
                body = body.push(labeled_control(
                    "Reference D",
                    pick_list(&RefDiameterChoice::ALL[..], Some(app.run_d_choice), |ch| {
                        Message::Left(LeftMsg::RunnerDChoiceSelected(ch))
                    })
                    .width(Length::Fill)
                    .text_size(11.5)
                    .into(),
                ));
                if app.run_d_choice == RefDiameterChoice::Custom {
                    body = body.push(single_col_input(
                        "Diameter D (km)",
                        &app.inputs.sched_d_ref_km,
                        !running,
                        |s| Message::Left(LeftMsg::RunnerCustomDKmInput(s)),
                    ));
                }
                body = body.push(two_col_inputs(
                    "Start N (/10⁶ km²)",
                    &app.inputs.sched_n_start,
                    !running,
                    |s| Message::Left(LeftMsg::RunnerNStartInput(s)),
                    "End N (/10⁶ km²)",
                    &app.inputs.sched_n_end,
                    !running,
                    |s| Message::Left(LeftMsg::RunnerNEndInput(s)),
                ));
            } else {
                body = body.push(two_col_inputs(
                    "Start time (Ma)",
                    &app.inputs.sched_time_start,
                    !running,
                    |s| Message::Left(LeftMsg::RunnerTimeStartInput(s)),
                    "End time (Ma)",
                    &app.inputs.sched_time_end,
                    !running,
                    |s| Message::Left(LeftMsg::RunnerTimeEndInput(s)),
                ));
            }

            let is_time_step = v.schedule.subdivision == IntervalSubdivisionMode::TimeInterval;
            let subdiv_toggle = row![
                text("Step by")
                    .size(10.5)
                    .width(Length::Fixed(EXEC_TOGGLE_LABEL_WIDTH))
                    .style(text::secondary),
                container(
                    row![
                        slider_segment_btn(
                            "Intervals",
                            !is_time_step,
                            Message::Left(LeftMsg::RunnerSubdivisionSelected(
                                IntervalSubdivisionMode::Count,
                            )),
                        ),
                        slider_segment_btn(
                            "Time interval",
                            is_time_step,
                            Message::Left(LeftMsg::RunnerSubdivisionSelected(
                                IntervalSubdivisionMode::TimeInterval,
                            )),
                        ),
                    ]
                    .spacing(2),
                )
                .padding(2)
                .width(Length::Fill)
                .style(container::rounded_box),
            ]
            .spacing(6)
            .align_y(Alignment::Center);

            body = body.push(subdiv_toggle).push(
                row![
                    if is_time_step {
                        column![
                            text("Time interval (Ma)").size(10.5).style(text::secondary),
                            num_input(&app.inputs.sched_time_interval, !running, |s| {
                                Message::Left(LeftMsg::RunnerTimeIntervalInput(s))
                            }),
                        ]
                        .spacing(2)
                        .width(Length::FillPortion(1))
                    } else {
                        column![
                            text("Intervals").size(10.5).style(text::secondary),
                            num_input(&app.inputs.sched_ninterval, !running, |s| {
                                Message::Left(LeftMsg::RunnerNIntervalInput(s))
                            }),
                        ]
                        .spacing(2)
                        .width(Length::FillPortion(1))
                    },
                    column![
                        text("Random seed").size(10.5).style(text::secondary),
                        text_input("Random", &app.inputs.seed_str)
                            .on_input_maybe(
                                (!running)
                                    .then_some(|s| Message::Left(LeftMsg::RunnerSeedInput(s))),
                            )
                            .size(11.5)
                            .padding([3, 6])
                            .width(Length::Fill),
                    ]
                    .spacing(2)
                    .width(Length::FillPortion(1)),
                ]
                .spacing(6),
            );

            body = body.push(
                row![
                    button(
                        text(if v.branch_on_run {
                            "⑂ Branch: On"
                        } else {
                            "⑂ Branch: Off"
                        })
                        .size(11),
                    )
                    .padding([3, 8])
                    .style(if v.branch_on_run {
                        button::success
                    } else {
                        button::secondary
                    })
                    .on_press(Message::Left(LeftMsg::RunnerToggleBranch(!v.branch_on_run))),
                    Space::new().width(Length::Fill),
                    checkbox(v.live_intra_interval)
                        .label("Live updates")
                        .on_toggle(|b| Message::Left(LeftMsg::RunnerToggleLiveIntra(b)))
                        .text_size(11)
                        .size(14),
                ]
                .align_y(Alignment::Center),
            );

            body = body.push(build_run_or_pause_controls(
                app,
                running,
                is_paused,
                paused_counts,
                read_only_watch,
                "Run Simulation",
                "Tracks chronology & saves intervals",
                Message::Left(LeftMsg::StartRunNow),
            ));
        }
    }

    card_box(column![container(body).padding([8, 10])])
}

#[allow(clippy::too_many_arguments)]
fn build_run_or_pause_controls<'a>(
    app: &'a CratermakerApp,
    running: bool,
    is_paused: bool,
    paused_counts: Option<(usize, usize, usize)>,
    read_only_watch: bool,
    action_title: &'a str,
    action_subtitle: &'a str,
    start_msg: Message,
) -> Element<'a, Message> {
    if running {
        let cancelling = app.worker.as_ref().is_some_and(|w| w.is_cancelling());
        let supports_pause = app.worker.as_ref().is_some_and(|w| w.supports_pause());
        let controls_row = if supports_pause {
            row![
                button(text("||  Pause").size(12))
                    .padding([6, 10])
                    .width(Length::FillPortion(3))
                    .style(button::warning)
                    .on_press_maybe(
                        (!cancelling).then_some(Message::Left(LeftMsg::PauseSimulation)),
                    ),
                button(
                    text(if cancelling {
                        "Cancelling..."
                    } else {
                        "✕  Cancel"
                    })
                    .size(12),
                )
                .padding([6, 10])
                .width(Length::FillPortion(2))
                .style(button::danger)
                .on_press_maybe((!cancelling).then_some(Message::CancelActiveWorker)),
            ]
            .spacing(6)
        } else {
            row![
                button(
                    text(if cancelling {
                        "Cancelling..."
                    } else {
                        "✕  Cancel Operation"
                    })
                    .size(12),
                )
                .padding([6, 12])
                .width(Length::Fill)
                .style(button::danger)
                .on_press_maybe((!cancelling).then_some(Message::CancelActiveWorker)),
            ]
        };
        column![
            controls_row,
            progress_bar(0.0..=1.0, app.worker_progress_frac).girth(PROGRESS_BAR_GIRTH),
        ]
        .spacing(5)
        .into()
    } else if is_paused {
        let detail = if let Some((done, total, rem_iv)) = paused_counts {
            if total > 0 {
                format!("Paused in memory ({done}/{total} craters, {rem_iv} interval(s) left)")
            } else {
                format!("Paused in memory ({rem_iv} interval(s) left)")
            }
        } else {
            "Paused in memory".to_string()
        };
        column![
            text(detail).size(10.5).style(text::warning),
            row![
                button(text("|>  Resume").size(12))
                    .padding([6, 12])
                    .width(Length::FillPortion(2))
                    .style(button::success)
                    .on_press(Message::Left(LeftMsg::ResumeSimulation)),
                button(text("Discard").size(11.5))
                    .padding([6, 10])
                    .width(Length::FillPortion(1))
                    .style(button::secondary)
                    .on_press(Message::Left(LeftMsg::DiscardPausedRun)),
            ]
            .spacing(6),
        ]
        .spacing(4)
        .into()
    } else {
        row![
            red_circle_action_button((!read_only_watch).then_some(start_msg)),
            column![
                text(action_title).size(12),
                text(action_subtitle).size(10).style(text::secondary),
            ]
            .spacing(1),
        ]
        .spacing(10)
        .align_y(Alignment::Center)
        .into()
    }
}

fn slider_segment_btn(label: &str, active: bool, msg: Message) -> Element<'_, Message> {
    button(
        container(text(label).size(11.5))
            .width(Length::Fill)
            .align_x(Alignment::Center),
    )
    .padding([4, 6])
    .width(Length::FillPortion(1))
    .style(move |theme: &Theme, status| {
        let mut st = if active {
            button::primary(theme, status)
        } else {
            button::subtle(theme, status)
        };
        st.border.radius = 5.0.into();
        st
    })
    .on_press(msg)
    .into()
}

/// Tactile circular red button icon (`●`) used to trigger `Emplace`, `Populate`, and `Run`.
fn red_circle_action_button(on_press: Option<Message>) -> Element<'static, Message> {
    button(center(text("●").size(15)))
        .width(Length::Fixed(TRIGGER_BUTTON_SIZE))
        .height(Length::Fixed(TRIGGER_BUTTON_SIZE))
        .padding(0)
        .style(|theme: &Theme, status| {
            let mut st = button::danger(theme, status);
            st.border = Border {
                color: Color::from_rgba(1.0, 0.82, 0.82, 0.55),
                width: 1.5,
                radius: (0.5 * TRIGGER_BUTTON_SIZE).into(),
            };
            st
        })
        .on_press_maybe(on_press)
        .into()
}

fn format_resolution_m(pix_m: f64) -> String {
    if pix_m >= 1_000.0 {
        format!("{:.2} km", pix_m * 1e-3)
    } else if pix_m >= 10.0 {
        format!("{pix_m:.1} m")
    } else {
        format!("{pix_m:.2} m")
    }
}

fn build_grid_resource_estimate_box(est: &GridResourceEstimate) -> Element<'static, Message> {
    let (badge_label, badge_style): (&'static str, fn(&Theme) -> text::Style) = match est.severity {
        GridResourceSeverity::Nominal => ("Nominal", text::success),
        GridResourceSeverity::Moderate => ("Moderate", text::primary),
        GridResourceSeverity::Heavy => ("Heavy — High RAM/CPU", text::warning),
        GridResourceSeverity::Extreme => ("Extreme / Exceeds Limit", text::danger),
    };

    let cell_str = format_resolution_m(est.effective_pix_m);
    let topology_line = if let (Some(loc), Some(sup)) = (est.local_faces, est.superdomain_faces) {
        format!(
            "Topology: {} faces ({} local + {} superdomain)  •  {} nodes  •  cell ≈ {cell_str}",
            format_element_count(est.total_faces),
            format_element_count(loc),
            format_element_count(sup),
            format_element_count(est.total_nodes),
        )
    } else {
        format!(
            "Topology: {} faces  •  {} nodes  •  {} edges  •  cell ≈ {cell_str}",
            format_element_count(est.total_faces),
            format_element_count(est.total_nodes),
            format_element_count(est.total_edges),
        )
    };

    let ram_line = format!(
        "Memory (RAM): ~{} active  •  ~{} peak during grid build",
        format_byte_size(est.steady_ram_bytes),
        format_byte_size(est.peak_build_ram_bytes),
    );
    let disk_line = format!(
        "Disk (Zarr):  ~{} initial (grid + Interval 0)  •  +~{} / saved interval",
        format_byte_size(est.initial_disk_bytes),
        format_byte_size(est.per_interval_disk_bytes),
    );

    let mut col = column![
        row![
            text("ESTIMATED GRID RESOURCES").size(10.5),
            Space::new().width(Length::Fill),
            text(badge_label).size(11).style(badge_style),
        ]
        .align_y(Alignment::Center),
        text(topology_line).size(11).style(text::secondary),
        text(ram_line).size(11).style(text::secondary),
        text(disk_line).size(11).style(text::secondary),
    ]
    .spacing(3);

    if let Some(warn) = est.warning_message() {
        let warn_style: fn(&Theme) -> text::Style = if est.severity == GridResourceSeverity::Extreme
        {
            text::danger
        } else {
            text::warning
        };
        col = col.push(text(warn).size(11).style(warn_style));
    }

    let severity = est.severity;
    container(col)
        .padding([8, 11])
        .width(Length::Fill)
        .style(move |theme: &Theme| {
            let ext = theme.extended_palette();
            let border_color = match severity {
                GridResourceSeverity::Nominal | GridResourceSeverity::Moderate => {
                    ext.background.strong.color
                }
                GridResourceSeverity::Heavy => ext.warning.base.color,
                GridResourceSeverity::Extreme => ext.danger.base.color,
            };
            container::Style {
                background: Some(ext.background.weak.color.into()),
                border: Border {
                    color: border_color,
                    width: 1.0,
                    radius: 6.0.into(),
                },
                ..Default::default()
            }
        })
        .into()
}

fn card_box<'a>(content: Column<'a, Message>) -> Element<'a, Message> {
    container(content)
        .width(Length::Fill)
        .style(container::bordered_box)
        .into()
}

/// DataSurface DEM sources in the setup dialog: local DEM files or URLs (or the LOLA/SLDEM2015
/// defaults for the Moon) and the superdomain DEM.
fn datasurface_dem_controls(app: &CratermakerApp, busy: bool) -> Element<'_, Message> {
    let v = &app.viewer;
    let files = &v.config.surface.dem_files;
    let heading = if files.is_empty() {
        "Local DEMs: none given — on the Moon, LOLA/SLDEM2015 DEMs near the pixel size are fetched when the grid is built".to_string()
    } else if v.dem_files_auto {
        format!("Local DEMs: {} chosen from LOLA/SLDEM2015", files.len())
    } else {
        format!("Local DEMs: {}", files.len())
    };
    let mut col = column![text(heading).size(11).style(text::secondary)].spacing(5);
    for (i, src) in files.iter().enumerate() {
        col = col.push(
            row![
                text(short_source_name(src)).size(10.5).width(Length::Fill),
                button(text("✕").size(10))
                    .padding([1, 6])
                    .style(button::text)
                    .on_press_maybe((!busy).then_some(Message::Left(LeftMsg::RemoveDemFile(i)))),
            ]
            .spacing(4)
            .align_y(Alignment::Center),
        );
    }
    col.push(
        row![
            text_input("https://… DEM URL", &app.inputs.dem_url)
                .on_input_maybe((!busy).then_some(|s| Message::Left(LeftMsg::DemUrlInput(s))))
                .on_submit(Message::Left(LeftMsg::AddDemUrl))
                .size(11)
                .padding([3, 6])
                .width(Length::Fill),
            button(text("Add URL").size(11))
                .padding([4, 8])
                .style(button::secondary)
                .on_press_maybe((!busy).then_some(Message::Left(LeftMsg::AddDemUrl))),
        ]
        .spacing(6),
    )
    .push(
        row![
            button(text("Add DEM Files...").size(11))
                .padding([4, 8])
                .width(Length::FillPortion(1))
                .style(button::secondary)
                .on_press_maybe((!busy).then_some(Message::Left(LeftMsg::AddDemDialog))),
            button(text("Clear DEMs").size(11))
                .padding([4, 8])
                .width(Length::FillPortion(1))
                .style(button::secondary)
                .on_press_maybe((!busy).then_some(Message::Left(LeftMsg::ClearDemFiles))),
        ]
        .spacing(6),
    )
    .push(
        text("Superdomain DEM (file or URL)")
            .size(10.5)
            .style(text::secondary),
    )
    .push(
        text_input(
            "Default: global LOLA DEM (Moon); flat elsewhere",
            &app.inputs.superdomain_dem,
        )
        .on_input_maybe((!busy).then_some(|s| Message::Left(LeftMsg::SuperdomainDemInput(s))))
        .size(11)
        .padding([3, 6])
        .width(Length::Fill),
    )
    .into()
}

/// The last path or URL segment of a raster source, for lists.
fn short_source_name(src: &str) -> &str {
    src.trim_end_matches(['/', '\\'])
        .rsplit(['/', '\\'])
        .next()
        .unwrap_or(src)
}

/// Resampling choices for rasters: B-spline orders 0 to 5.
const RASTER_ORDERS: [&str; 6] = [
    "0 (nearest)",
    "1 (bilinear)",
    "2 (quadratic)",
    "3 (cubic)",
    "4 (quartic)",
    "5 (quintic)",
];

/// Sidebar section that samples a raster file or URL onto elevation or a named data layer.
fn raster_data_section(app: &CratermakerApp, busy: bool) -> Column<'_, Message> {
    let v = &app.viewer;
    let pr = &v.pending_raster;
    let targets = vec!["Elevation".to_string(), "Data layer".to_string()];
    let target = targets[usize::from(pr.to_data_layer)].clone();
    let orders: Vec<String> = RASTER_ORDERS.iter().map(|s| (*s).to_string()).collect();
    let order = orders[usize::from(pr.resampling_order).min(orders.len() - 1)].clone();

    let mut sec = column![
        section_header("RASTER DATA"),
        text("Sample a georeferenced raster (a file, or an http(s) URL read in ranges) onto the surface.")
            .size(10.5)
            .style(text::secondary),
        row![
            text_input("File path or URL", &app.inputs.raster_source)
                .on_input(|s| Message::Left(LeftMsg::RasterSourceInput(s)))
                .size(11)
                .padding([3, 6])
                .width(Length::Fill),
            button(text("Browse...").size(11))
                .padding([4, 8])
                .style(button::secondary)
                .on_press(Message::Left(LeftMsg::BrowseRaster)),
        ]
        .spacing(6),
        labeled_control(
            "Write to",
            pick_list(targets, Some(target), |s| {
                Message::Left(LeftMsg::RasterToDataLayer(s == "Data layer"))
            })
            .width(Length::Fill)
            .text_size(11)
            .into(),
        ),
    ]
    .spacing(5);

    if pr.to_data_layer {
        sec = sec
            .push(two_col_inputs(
                "Layer name",
                &app.inputs.raster_name,
                true,
                |s| Message::Left(LeftMsg::RasterNameInput(s)),
                "Units",
                &app.inputs.raster_units,
                true,
                |s| Message::Left(LeftMsg::RasterUnitsInput(s)),
            ))
            .push(single_col_input(
                "Long name",
                &app.inputs.raster_long_name,
                true,
                |s| Message::Left(LeftMsg::RasterLongNameInput(s)),
            ));
    }

    sec.push(labeled_control(
        "Resampling",
        pick_list(orders, Some(order), |s| {
            let o = s.chars().next().and_then(|c| c.to_digit(10)).unwrap_or(0);
            Message::Left(LeftMsg::RasterOrderSelected(o as u8))
        })
        .width(Length::Fill)
        .text_size(11)
        .into(),
    ))
    .push(
        checkbox(pr.overwrite)
            .label("Replace existing values (off: add to them)")
            .on_toggle(|b| Message::Left(LeftMsg::RasterOverwriteToggled(b)))
            .text_size(11)
            .size(14),
    )
    .push(
        text(format!("Region: {}", pr.region.summary_label()))
            .size(10.5)
            .style(text::secondary),
    )
    .push(
        row![
            button(text("Local Region").size(11))
                .padding([4, 6])
                .width(Length::FillPortion(1))
                .style(button::secondary)
                .on_press(Message::Left(LeftMsg::RasterRegionLocal)),
            button(text("Whole Surface").size(11))
                .padding([4, 6])
                .width(Length::FillPortion(1))
                .style(button::secondary)
                .on_press(Message::Left(LeftMsg::RasterRegionWhole)),
        ]
        .spacing(5),
    )
    .push(
        row![
            button(text("Draw Cap").size(11))
                .padding([4, 6])
                .width(Length::FillPortion(1))
                .style(button::secondary)
                .on_press(Message::SetViewportTool(ViewportTool::DrawCap(
                    CapTarget::RasterRegion
                ))),
            button(text("Draw Polygon").size(11))
                .padding([4, 6])
                .width(Length::FillPortion(1))
                .style(button::secondary)
                .on_press(Message::SetViewportTool(ViewportTool::DrawPolygon(
                    PolygonTarget::RasterRegion
                ))),
        ]
        .spacing(5),
    )
    .push(
        button(text("Apply Raster").size(11))
            .padding([4, 6])
            .width(Length::Fill)
            .style(button::primary)
            .on_press_maybe((!busy).then_some(Message::Left(LeftMsg::ApplyRaster))),
    )
}

fn section_header(label: &str) -> Element<'_, Message> {
    row![text(label).size(11), Space::new().width(Length::Fill)]
        .align_y(Alignment::Center)
        .into()
}

fn labeled_control<'a>(label: &'a str, widget: Element<'a, Message>) -> Element<'a, Message> {
    row![
        text(label)
            .size(11)
            .width(Length::Fixed(LABEL_COL_WIDTH))
            .style(text::secondary),
        widget,
    ]
    .spacing(6)
    .align_y(Alignment::Center)
    .into()
}

fn single_col_input<'a>(
    label: &'a str,
    val: &'a str,
    enabled: bool,
    on_change: impl Fn(String) -> Message + 'a,
) -> Element<'a, Message> {
    column![
        text(label).size(10.5).style(text::secondary),
        num_input(val, enabled, on_change)
    ]
    .spacing(2)
    .width(Length::Fill)
    .into()
}

fn num_input<'a>(
    value: &'a str,
    enabled: bool,
    on_change: impl Fn(String) -> Message + 'a,
) -> Element<'a, Message> {
    text_input("", value)
        .on_input_maybe(enabled.then_some(on_change))
        .size(11.5)
        .padding([3, 6])
        .width(Length::Fill)
        .into()
}

#[allow(clippy::too_many_arguments)]
fn two_col_inputs<'a>(
    label1: &'a str,
    val1: &'a str,
    en1: bool,
    f1: impl Fn(String) -> Message + 'a,
    label2: &'a str,
    val2: &'a str,
    en2: bool,
    f2: impl Fn(String) -> Message + 'a,
) -> Element<'a, Message> {
    row![
        column![
            text(label1).size(10.5).style(text::secondary),
            num_input(val1, en1, f1)
        ]
        .spacing(2)
        .width(Length::FillPortion(1)),
        column![
            text(label2).size(10.5).style(text::secondary),
            num_input(val2, en2, f2)
        ]
        .spacing(2)
        .width(Length::FillPortion(1)),
    ]
    .spacing(6)
    .into()
}
