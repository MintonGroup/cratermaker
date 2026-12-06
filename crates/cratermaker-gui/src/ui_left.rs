//! Collapsible Left Sidebar (`ui_left.rs`):
//! Organized into **two main collapsible group cards** per user specification:
//! 1. **Top Collapsible Card (`Domain & Surface`)**: Non-collapsible sections for
//!    `Target`, `Surface`, `Subsurface`, and `Counting` (`Target` & `Surface` lock once a grid exists).
//! 2. **Bottom Collapsible Card (`Impactors & Cratering`)**: Non-collapsible sections for
//!    `Projectile`, `Scaling`, `Production`, and `Morphology` (remain editable between intervals).

use crate::app::{CratermakerApp, Message};
use crate::viewport::{CapTarget, PolygonTarget, ViewportTool};
use cratermaker_components::scaling::MATERIAL_CATALOGUE;
use cratermaker_components::simulation::{
    MorphologyModelKind, ProductionModelKind, ProjectileModelKind, RunScheduleMode,
    ScalingModelKind, SurfaceModelKind,
};
use cratermaker_components::subsurface::TransportMode;
use cratermaker_components::target::TARGET_CATALOGUE;
use iced::widget::{
    Column, Space, button, checkbox, column, container, pick_list, progress_bar, row, rule,
    scrollable, slider, text, text_input, toggler,
};
use iced::{Alignment, Element, Length, Theme};

/// Messages emitted by the Left Component Configuration Sidebar.
#[derive(Debug, Clone)]
pub enum LeftMsg {
    ToggleTopCard,
    ToggleBottomCard,

    // Target (locked when grid_locked)
    TargetBodySelected(String),
    TargetRadiusKmInput(String),
    TargetMassKgInput(String),
    TargetMaterialSelected(String),
    TargetTransitionSelected(String),
    TargetDensityInput(String),

    // Surface (locked when grid_locked)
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

    // Morphology & Manual Emplace (always editable)
    MorphologyModelSelected(MorphologyModelKind),
    ToggleRays(bool),
    ToggleSlopeCollapse(bool),
    ToggleSubpixelDeg(bool),
    ToggleConserveVolume(bool),
    MorphFeInput(String),
    MorphEjectaSoftenInput(String),
    ToggleRegEjecta(bool),
    ToggleRegBreccia(bool),
    ToggleRegDiffusion(bool),
    ToggleRegSlope(bool),
    ManualDiamKmInput(String),
    ManualLonInput(String),
    ManualLatInput(String),
    ManualMorphOverrideSelected(String),
    EmplaceManualNow,

    // Simulation Runner (Phase 2 execution controls)
    ToggleRunnerCard,
    RunnerModeSelected(RunScheduleMode),
    RunnerTimeStartInput(String),
    RunnerTimeEndInput(String),
    RunnerDRefInput(String),
    RunnerNStartInput(String),
    RunnerNEndInput(String),
    RunnerNIntervalInput(String),
    RunnerSeedInput(String),
    RunnerToggleBranch(bool),
    RunnerToggleLiveIntra(bool),
    RunOrStopSimulation,
    AdvanceOneInterval,
    SampleOneCrater,
}

const TRANSITION_TYPES: [&str; 2] = ["silicate", "ice"];
const TRANSPORT_MODES: [&str; 2] = ["inverted_stratigraphy", "well_mixed"];
const ZAHNLE_CASES: [&str; 2] = ["A", "B"];
const MORPH_OVERRIDES: [&str; 5] = ["auto", "normal", "flat", "concentric", "multiring"];
const RUN_MODES: [RunScheduleMode; 2] = [RunScheduleMode::Time, RunScheduleMode::NumberDensity];

pub fn build_left_sidebar(app: &CratermakerApp) -> Element<'_, Message> {
    let top_card = build_domain_surface_card(app);
    let bottom_card = build_impactors_cratering_card(app);
    let runner_card = build_simulation_runner_card(app);

    container(
        column![
            scrollable(column![top_card, bottom_card].spacing(10).padding([10, 10]),)
                .height(Length::Fill),
            rule::horizontal(1),
            container(runner_card).padding([8, 10]),
        ]
        .height(Length::Fill),
    )
    .width(Length::Fixed(334.0))
    .height(Length::Fill)
    .into()
}

fn build_domain_surface_card(app: &CratermakerApp) -> Element<'_, Message> {
    let v = &app.viewer;
    let locked = v.grid_locked;
    let busy = app.worker.is_some();
    let badge: Element<'_, Message> = if locked {
        text("[Locked Grid]").size(11).style(text::warning).into()
    } else {
        text("[Setup Mode]").size(11).style(text::secondary).into()
    };

    let header_btn = button(
        row![
            text(if app.left_top_expanded {
                "▼ DOMAIN & SURFACE"
            } else {
                "▶ DOMAIN & SURFACE"
            })
            .size(12),
            Space::new().width(Length::Fill),
            badge,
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

    // ---- 1. TARGET (non-collapsible section) ----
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

    let body_selector: Element<'_, Message> = if locked {
        locked_value_pill(&v.config.target.name)
    } else {
        pick_list(body_names, Some(current_body), |s| {
            Message::Left(LeftMsg::TargetBodySelected(s))
        })
        .width(Length::Fill)
        .text_size(12)
        .into()
    };

    let mat_selector: Element<'_, Message> = if locked {
        locked_value_pill(&v.config.target.material)
    } else {
        pick_list(
            mat_names.clone(),
            Some(v.config.target.material.clone()),
            |s| Message::Left(LeftMsg::TargetMaterialSelected(s)),
        )
        .width(Length::Fill)
        .text_size(12)
        .into()
    };

    let trans_opts: Vec<String> = TRANSITION_TYPES.iter().map(|s| (*s).to_string()).collect();
    let trans_selector: Element<'_, Message> = if locked {
        locked_value_pill(&v.config.target.transition_scale_type)
    } else {
        pick_list(
            trans_opts,
            Some(v.config.target.transition_scale_type.clone()),
            |s| Message::Left(LeftMsg::TargetTransitionSelected(s)),
        )
        .width(Length::Fill)
        .text_size(12)
        .into()
    };

    let g_ms2 = v.config.target.gravity();
    let vesc_kms = v.config.target.escape_velocity() * 1.0e-3;

    let target_sec = column![
        section_header("1. TARGET", locked),
        labeled_control("Body", body_selector),
        two_col_inputs(
            "Radius (km)",
            &app.inputs.target_radius_km,
            !locked,
            |s| Message::Left(LeftMsg::TargetRadiusKmInput(s)),
            "Mass (kg)",
            &app.inputs.target_mass_kg,
            !locked,
            |s| Message::Left(LeftMsg::TargetMassKgInput(s)),
        ),
        text(format!(
            "Gravity: {g_ms2:.3} m/s² • Escape velocity: {vesc_kms:.2} km/s"
        ))
        .size(11)
        .style(text::secondary),
        labeled_control("Material", mat_selector),
        row![
            column![text("Transition type").size(11), trans_selector]
                .spacing(2)
                .width(Length::FillPortion(1)),
            column![
                text("Density (kg/m³)").size(11),
                num_input(&app.inputs.target_density, !locked, |s| {
                    Message::Left(LeftMsg::TargetDensityInput(s))
                }),
            ]
            .spacing(2)
            .width(Length::FillPortion(1)),
        ]
        .spacing(6),
    ]
    .spacing(5);

    // ---- 2. SURFACE (non-collapsible section) ----
    let surf_model_el: Element<'_, Message> = if locked {
        locked_value_pill(v.config.surface.model.as_str())
    } else {
        pick_list(
            &SurfaceModelKind::ALL[..],
            Some(v.config.surface.model),
            |m| Message::Left(LeftMsg::SurfaceModelSelected(m)),
        )
        .width(Length::Fill)
        .text_size(12)
        .into()
    };

    let mut surf_sec = column![
        section_header("2. SURFACE", locked),
        text(format!(
            "Simulation directory: {}",
            v.config
                .sim_dir
                .file_name()
                .and_then(|s| s.to_str())
                .unwrap_or("workspace")
        ))
        .size(11)
        .style(text::secondary),
        labeled_control("Mesh type", surf_model_el),
    ]
    .spacing(5);

    match v.config.surface.model {
        SurfaceModelKind::Icosphere => {
            let gl = v.config.surface.grid_level;
            let nf = v.config.surface.estimated_faces(v.config.target.radius_m);
            let px_km = v.config.surface.estimated_pix_m(v.config.target.radius_m) * 1e-3;
            surf_sec = surf_sec.push(
                text(format!("Grid level: {gl} ({nf} faces, ~{px_km:.1} km/px)"))
                    .size(11)
                    .style(text::secondary),
            );
            if !locked {
                surf_sec = surf_sec.push(
                    slider(1.0..=12.0, gl as f32, |val| {
                        Message::Left(LeftMsg::SurfaceGridLevelChanged(val))
                    })
                    .step(1.0),
                );
            }
        }
        SurfaceModelKind::HiResLocal | SurfaceModelKind::DataSurface => {
            surf_sec = surf_sec
                .push(two_col_inputs(
                    "Pixel size (m)",
                    &app.inputs.surface_pix_m,
                    !locked,
                    |s| Message::Left(LeftMsg::SurfacePixInput(s)),
                    "Cap radius (km)",
                    &app.inputs.surface_local_rad_km,
                    !locked,
                    |s| Message::Left(LeftMsg::SurfaceLocalRadiusKmInput(s)),
                ))
                .push(two_col_inputs(
                    "Center longitude (°)",
                    &app.inputs.surface_local_lon,
                    !locked,
                    |s| Message::Left(LeftMsg::SurfaceLocalLonInput(s)),
                    "Center latitude (°)",
                    &app.inputs.surface_local_lat,
                    !locked,
                    |s| Message::Left(LeftMsg::SurfaceLocalLatInput(s)),
                ))
                .push(single_col_input(
                    "Superdomain scale (-1 = auto)",
                    &app.inputs.surface_super_scale,
                    !locked,
                    |s| Message::Left(LeftMsg::SurfaceSuperdomainScaleInput(s)),
                ));
            if !locked {
                surf_sec = surf_sec.push(
                    button(text("Pick Local Cap on Globe").size(11))
                        .padding([4, 8])
                        .width(Length::Fill)
                        .style(button::secondary)
                        .on_press(Message::SetViewportTool(ViewportTool::DrawCap(
                            CapTarget::SurfaceLocal,
                        ))),
                );
            }
            if v.config.surface.model == SurfaceModelKind::DataSurface {
                surf_sec = surf_sec.push(
                    text(format!(
                        "Elevation rasters: {} selected",
                        v.config.surface.dem_files.len()
                    ))
                    .size(11)
                    .style(text::secondary),
                );
                if !locked {
                    surf_sec = surf_sec.push(
                        row![
                            button(text("Add DEM...").size(11))
                                .padding([4, 8])
                                .width(Length::FillPortion(1))
                                .style(button::secondary)
                                .on_press(Message::Left(LeftMsg::AddDemDialog)),
                            button(text("Clear DEMs").size(11))
                                .padding([4, 8])
                                .width(Length::FillPortion(1))
                                .style(button::secondary)
                                .on_press(Message::Left(LeftMsg::ClearDemFiles)),
                        ]
                        .spacing(6),
                    );
                }
            }
        }
        SurfaceModelKind::Arbitrary => {
            surf_sec = surf_sec.push(single_col_input(
                "Target face count",
                &app.inputs.surface_arb_faces,
                !locked,
                |s| Message::Left(LeftMsg::SurfaceArbitraryFacesInput(s)),
            ));
        }
    }

    if !locked {
        surf_sec = surf_sec.push(
            button(text("Build Surface Grid").size(12))
                .padding([6, 10])
                .width(Length::Fill)
                .style(button::primary)
                .on_press_maybe((!busy).then_some(Message::Left(LeftMsg::BuildSurfaceGrid))),
        );
    } else {
        surf_sec = surf_sec.push(
            text(format!(
                "Active mesh: {} vertices • Use Reset menu to unlock & regrid",
                v.scene.n_vertices()
            ))
            .size(10.5)
            .style(text::secondary),
        );
    }

    // ---- 3. SUBSURFACE (non-collapsible section, always editable) ----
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
        section_header("3. SUBSURFACE", false),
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
                text("Regional / uniform material deposit:")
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
                        text("Age (Ma)").size(11),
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

    // ---- 4. COUNTING (non-collapsible section, always editable) ----
    let count_sec = column![
        section_header("4. COUNTING", false),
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
                    target_sec,
                    rule::horizontal(1),
                    surf_sec,
                    rule::horizontal(1),
                    sub_sec,
                    rule::horizontal(1),
                    count_sec,
                ]
                .spacing(9),
            )
            .padding([8, 10]),
        ]
        .spacing(2),
    )
}

fn build_impactors_cratering_card(app: &CratermakerApp) -> Element<'_, Message> {
    let v = &app.viewer;
    let busy = app.worker.is_some();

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

    // ---- 5. PROJECTILE ----
    let mut proj_sec = column![
        section_header("5. PROJECTILE", false),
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

    // ---- 6. SCALING ----
    let mat_names: Vec<String> = MATERIAL_CATALOGUE.iter().map(|m| m.0.to_string()).collect();
    let scal_sec = column![
        section_header("6. SCALING", false),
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

    // ---- 7. PRODUCTION ----
    let mut prod_sec = column![
        section_header("7. PRODUCTION", false),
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
                        },)
                        .width(Length::Fixed(90.0))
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
                    text("Min diameter (m)").size(10.5),
                    text_input("Auto", &app.inputs.smallest_crater_m)
                        .on_input(|s| Message::Left(LeftMsg::SmallestCraterInput(s)))
                        .size(11.5)
                        .padding([3, 6])
                        .width(Length::Fill),
                ]
                .spacing(2)
                .width(Length::FillPortion(1)),
                column![
                    text("Max diameter (m)").size(10.5),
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

    // ---- 8. MORPHOLOGY & SINGLE-CRATER EMPLACEMENT ----
    let morph_override_opts: Vec<String> =
        MORPH_OVERRIDES.iter().map(|s| (*s).to_string()).collect();
    let cur_morph_ov = v
        .manual_crater
        .morphology_override
        .clone()
        .unwrap_or_else(|| "auto".to_string());

    let morph_sec = column![
        section_header("8. MORPHOLOGY", false),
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
        text("Manual crater emplacement:")
            .size(11)
            .style(text::secondary),
        row![
            column![
                text("Diameter (km)").size(10.5),
                num_input(&app.inputs.manual_diam_km, true, |s| {
                    Message::Left(LeftMsg::ManualDiamKmInput(s))
                }),
            ]
            .spacing(2)
            .width(Length::FillPortion(1)),
            column![
                text("Longitude (°)").size(10.5),
                num_input(&app.inputs.manual_lon, true, |s| {
                    Message::Left(LeftMsg::ManualLonInput(s))
                }),
            ]
            .spacing(2)
            .width(Length::FillPortion(1)),
            column![
                text("Latitude (°)").size(10.5),
                num_input(&app.inputs.manual_lat, true, |s| {
                    Message::Left(LeftMsg::ManualLatInput(s))
                }),
            ]
            .spacing(2)
            .width(Length::FillPortion(1)),
        ]
        .spacing(5),
        labeled_control(
            "Morphology",
            pick_list(morph_override_opts, Some(cur_morph_ov), |s| {
                Message::Left(LeftMsg::ManualMorphOverrideSelected(s))
            })
            .width(Length::Fill)
            .text_size(11)
            .into(),
        ),
        row![
            button(text("Emplace Now").size(11))
                .padding([5, 8])
                .width(Length::FillPortion(1))
                .style(button::primary)
                .on_press_maybe(
                    (v.sim.is_some() && !busy).then_some(Message::Left(LeftMsg::EmplaceManualNow))
                ),
            button(text("Click/Drag Globe").size(11))
                .padding([5, 8])
                .width(Length::FillPortion(1))
                .style(button::secondary)
                .on_press_maybe(
                    (v.sim.is_some() && !busy)
                        .then_some(Message::SetViewportTool(ViewportTool::EmplaceCrater))
                ),
        ]
        .spacing(6),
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

fn build_simulation_runner_card(app: &CratermakerApp) -> Element<'_, Message> {
    let v = &app.viewer;
    let running = app.worker.is_some();
    let read_only_watch = app.watch_monitor.is_some();

    let badge: Element<'_, Message> = if running {
        text("[Computing...]").size(11).style(text::warning).into()
    } else if read_only_watch {
        text("[Watching]").size(11).style(text::secondary).into()
    } else {
        text("[Ready]").size(11).style(text::secondary).into()
    };

    let header_btn = button(
        row![
            text(if app.left_runner_expanded {
                "▼ SIMULATION RUNNER"
            } else {
                "▶ SIMULATION RUNNER"
            })
            .size(12),
            Space::new().width(Length::Fill),
            badge,
        ]
        .align_y(Alignment::Center),
    )
    .width(Length::Fill)
    .padding([7, 10])
    .style(button::subtle)
    .on_press(Message::Left(LeftMsg::ToggleRunnerCard));

    if !app.left_runner_expanded {
        return card_box(column![header_btn]);
    }

    let mut body = column![labeled_control(
        "Schedule",
        pick_list(&RUN_MODES[..], Some(v.schedule.mode), |m| {
            Message::Left(LeftMsg::RunnerModeSelected(m))
        })
        .width(Length::Fill)
        .text_size(11.5)
        .into(),
    )]
    .spacing(5);

    match v.schedule.mode {
        RunScheduleMode::Time => {
            body = body.push(two_col_inputs(
                "Start age (Ma)",
                &app.inputs.sched_time_start,
                !running,
                |s| Message::Left(LeftMsg::RunnerTimeStartInput(s)),
                "End age (Ma)",
                &app.inputs.sched_time_end,
                !running,
                |s| Message::Left(LeftMsg::RunnerTimeEndInput(s)),
            ));
        }
        RunScheduleMode::NumberDensity => {
            body = body
                .push(single_col_input(
                    "Reference diameter (m)",
                    &app.inputs.sched_d_ref,
                    !running,
                    |s| Message::Left(LeftMsg::RunnerDRefInput(s)),
                ))
                .push(two_col_inputs(
                    "Start density (/10⁶ km²)",
                    &app.inputs.sched_n_start,
                    !running,
                    |s| Message::Left(LeftMsg::RunnerNStartInput(s)),
                    "End density (/10⁶ km²)",
                    &app.inputs.sched_n_end,
                    !running,
                    |s| Message::Left(LeftMsg::RunnerNEndInput(s)),
                ));
        }
    }

    body = body
        .push(
            row![
                column![
                    text("Intervals").size(10.5),
                    num_input(&app.inputs.sched_ninterval, !running, |s| {
                        Message::Left(LeftMsg::RunnerNIntervalInput(s))
                    }),
                ]
                .spacing(2)
                .width(Length::FillPortion(1)),
                column![
                    text("Random seed").size(10.5),
                    text_input("Random", &app.inputs.seed_str)
                        .on_input_maybe(
                            (!running)
                                .then_some(|s| { Message::Left(LeftMsg::RunnerSeedInput(s)) })
                        )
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
                button(
                    text(if v.branch_on_run {
                        "⑂ Branch: On"
                    } else {
                        "⑂ Branch: Off"
                    })
                    .size(11),
                )
                .padding([4, 8])
                .style(if v.branch_on_run {
                    button::success
                } else {
                    button::secondary
                })
                .on_press(Message::Left(LeftMsg::RunnerToggleBranch(!v.branch_on_run))),
                Space::new().width(Length::Fill),
                checkbox(v.live_intra_interval)
                    .label("Live surface updates")
                    .on_toggle(|b| Message::Left(LeftMsg::RunnerToggleLiveIntra(b)))
                    .text_size(11)
                    .size(14),
            ]
            .align_y(Alignment::Center),
        );

    let run_btn = if running {
        button(text("Stop Simulation").size(12))
            .padding([6, 10])
            .width(Length::Fill)
            .style(button::danger)
            .on_press(Message::Left(LeftMsg::RunOrStopSimulation))
    } else {
        button(text("Run Simulation").size(12))
            .padding([6, 10])
            .width(Length::Fill)
            .style(button::primary)
            .on_press_maybe(
                (!read_only_watch).then_some(Message::Left(LeftMsg::RunOrStopSimulation)),
            )
    };

    body = body.push(run_btn).push(
        row![
            button(text("Advance +1 Interval").size(11))
                .padding([4, 6])
                .width(Length::FillPortion(1))
                .style(button::secondary)
                .on_press_maybe(
                    (!running && !read_only_watch)
                        .then_some(Message::Left(LeftMsg::AdvanceOneInterval))
                ),
            button(text("Sample +1 Crater").size(11))
                .padding([4, 6])
                .width(Length::FillPortion(1))
                .style(button::secondary)
                .on_press_maybe(
                    (!running && !read_only_watch)
                        .then_some(Message::Left(LeftMsg::SampleOneCrater))
                ),
        ]
        .spacing(6),
    );

    if running {
        body = body.push(progress_bar(0.0..=1.0, app.worker_progress_frac).girth(7.0));
    }

    card_box(column![header_btn, container(body).padding([8, 10])].spacing(2))
}

fn card_box<'a>(content: Column<'a, Message>) -> Element<'a, Message> {
    container(content)
        .width(Length::Fill)
        .style(container::bordered_box)
        .into()
}

fn section_header<'a>(label: &'a str, locked: bool) -> Element<'a, Message> {
    let mut r =
        row![text(label).size(11), Space::new().width(Length::Fill),].align_y(Alignment::Center);
    if locked {
        r = r.push(text("LOCKED").size(10).style(text::warning));
    }
    r.into()
}

fn locked_value_pill(val: &str) -> Element<'static, Message> {
    container(text(val.to_string()).size(12).style(text::secondary))
        .padding([4, 8])
        .width(Length::Fill)
        .style(|theme: &Theme| container::rounded_box(theme))
        .into()
}

fn labeled_control<'a>(label: &'a str, widget: Element<'a, Message>) -> Element<'a, Message> {
    row![
        text(label)
            .size(11)
            .width(Length::Fixed(98.0))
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
