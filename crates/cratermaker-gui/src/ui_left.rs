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
    MorphologyModelKind, ProductionModelKind, ProjectileModelKind, ScalingModelKind,
    SurfaceModelKind,
};
use cratermaker_components::subsurface::TransportMode;
use cratermaker_components::target::TARGET_CATALOGUE;
use iced::widget::{
    Column, Space, button, checkbox, column, container, pick_list, row, rule, scrollable, slider,
    text, text_input, toggler,
};
use iced::{Alignment, Border, Color, Element, Length};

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
}

const TRANSITION_TYPES: [&str; 2] = ["silicate", "ice"];
const TRANSPORT_MODES: [&str; 2] = ["inverted_stratigraphy", "well_mixed"];
const ZAHNLE_CASES: [&str; 2] = ["A", "B"];
const MORPH_OVERRIDES: [&str; 5] = ["auto", "normal", "flat", "concentric", "multiring"];

pub fn build_left_sidebar(app: &CratermakerApp) -> Element<'_, Message> {
    let top_card = build_domain_surface_card(app);
    let bottom_card = build_impactors_cratering_card(app);

    container(
        scrollable(
            column![top_card, bottom_card]
                .spacing(10)
                .padding([10, 10]),
        )
        .height(Length::Fill),
    )
    .width(Length::Fixed(334.0))
    .height(Length::Fill)
    .style(|_| container::Style {
        background: Some(Color::from_rgb(0.072, 0.082, 0.114).into()),
        ..Default::default()
    })
    .into()
}

fn build_domain_surface_card(app: &CratermakerApp) -> Element<'_, Message> {
    let v = &app.viewer;
    let locked = v.grid_locked;
    let busy = app.worker.is_some();
    let badge = if locked { "[Locked Grid]" } else { "[Setup Mode]" };
    let badge_color = if locked {
        Color::from_rgb(0.96, 0.74, 0.30)
    } else {
        Color::from_rgb(0.42, 0.90, 0.64)
    };

    let header_btn = button(
        row![
            text(if app.left_top_expanded {
                "▼ DOMAIN & SURFACE"
            } else {
                "▶ DOMAIN & SURFACE"
            })
            .size(12)
            .color(Color::from_rgb(0.55, 0.82, 1.0)),
            Space::new().width(Length::Fill),
            text(badge).size(11).color(badge_color),
        ]
        .align_y(Alignment::Center),
    )
    .width(Length::Fill)
    .padding([7, 10])
    .style(button::secondary)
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

    let mat_names: Vec<String> = MATERIAL_CATALOGUE
        .iter()
        .map(|m| m.0.to_string())
        .collect();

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
        pick_list(mat_names.clone(), Some(v.config.target.material.clone()), |s| {
            Message::Left(LeftMsg::TargetMaterialSelected(s))
        })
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
        text(format!("Derived: g = {g_ms2:.3} m/s² • v_esc = {vesc_kms:.2} km/s"))
            .size(11)
            .color(Color::from_rgb(0.60, 0.76, 0.90)),
        labeled_control("Material", mat_selector),
        row![
            column![text("Crust Regime").size(11), trans_selector].spacing(2).width(Length::FillPortion(1)),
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
            "sim_dir: {}",
            v.config
                .sim_dir
                .file_name()
                .and_then(|s| s.to_str())
                .unwrap_or("workspace")
        ))
        .size(11)
        .color(Color::from_rgb(0.58, 0.66, 0.78)),
        labeled_control("Mesh Type", surf_model_el),
    ]
    .spacing(5);

    match v.config.surface.model {
        SurfaceModelKind::Icosphere => {
            let gl = v.config.surface.grid_level;
            let nf = v.config.surface.estimated_faces(v.config.target.radius_m);
            let px_km = v.config.surface.estimated_pix_m(v.config.target.radius_m) * 1e-3;
            surf_sec = surf_sec.push(
                text(format!("grid_level = {gl} ({nf} faces, ~{px_km:.1} km/px)"))
                    .size(11)
                    .color(Color::from_rgb(0.66, 0.78, 0.92)),
            );
            if !locked {
                surf_sec = surf_sec.push(
                    slider(3.0..=8.0, gl as f32, |val| {
                        Message::Left(LeftMsg::SurfaceGridLevelChanged(val))
                    })
                    .step(1.0),
                );
            }
        }
        SurfaceModelKind::HiResLocal | SurfaceModelKind::DataSurface => {
            surf_sec = surf_sec
                .push(two_col_inputs(
                    "Local pix (m)",
                    &app.inputs.surface_pix_m,
                    !locked,
                    |s| Message::Left(LeftMsg::SurfacePixInput(s)),
                    "Cap Radius (km)",
                    &app.inputs.surface_local_rad_km,
                    !locked,
                    |s| Message::Left(LeftMsg::SurfaceLocalRadiusKmInput(s)),
                ))
                .push(two_col_inputs(
                    "Center Lon (°)",
                    &app.inputs.surface_local_lon,
                    !locked,
                    |s| Message::Left(LeftMsg::SurfaceLocalLonInput(s)),
                    "Center Lat (°)",
                    &app.inputs.surface_local_lat,
                    !locked,
                    |s| Message::Left(LeftMsg::SurfaceLocalLatInput(s)),
                ))
                .push(labeled_control(
                    "Superdomain Scale (-1=auto)",
                    num_input(&app.inputs.surface_super_scale, !locked, |s| {
                        Message::Left(LeftMsg::SurfaceSuperdomainScaleInput(s))
                    }),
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
                        "DEM tiles: {} selected",
                        v.config.surface.dem_files.len()
                    ))
                    .size(11)
                    .color(Color::from_rgb(0.68, 0.80, 0.92)),
                );
                if !locked {
                    surf_sec = surf_sec.push(
                        row![
                            button(text("+ Add DEM...").size(11))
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
            surf_sec = surf_sec.push(labeled_control(
                "Target Face Count (n_face)",
                num_input(&app.inputs.surface_arb_faces, !locked, |s| {
                    Message::Left(LeftMsg::SurfaceArbitraryFacesInput(s))
                }),
            ));
        }
    }

    if !locked {
        surf_sec = surf_sec.push(
            button(text("Build / Apply Surface Grid").size(12))
                .padding([6, 10])
                .width(Length::Fill)
                .style(button::primary)
                .on_press_maybe((!busy).then_some(Message::Left(LeftMsg::BuildSurfaceGrid))),
        );
    } else {
        surf_sec = surf_sec.push(
            text(format!(
                "Active Mesh: {} vertices • Use Reset ▾ to unlock & regrid",
                v.scene.n_vertices()
            ))
            .size(10.5)
            .color(Color::from_rgb(0.56, 0.64, 0.76)),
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
            .label("Enable Stratigraphic Composition")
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
                "Init Regolith (m)",
                &app.inputs.sub_init_regolith,
                true,
                |s| Message::Left(LeftMsg::InitialRegolithInput(s)),
                "2nd Mixing",
                &app.inputs.sub_sec_mixing,
                true,
                |s| Message::Left(LeftMsg::SecondaryMixingInput(s)),
            ))
            .push(labeled_control(
                "Max Layers / Face",
                num_input(&app.inputs.sub_max_layers, true, |s| {
                    Message::Left(LeftMsg::MaxLayersInput(s))
                }),
            ))
            .push(
                text(format!(
                    "Tracked Materials ({}): {}",
                    tracked_mats.len(),
                    tracked_mats.join(", ")
                ))
                .size(11)
                .color(Color::from_rgb(0.68, 0.78, 0.90)),
            )
            .push(
                row![
                    text_input("name", &app.inputs.new_mat_name)
                        .on_input(|s| Message::Left(LeftMsg::NewMaterialNameInput(s)))
                        .size(11)
                        .padding(4)
                        .width(Length::FillPortion(2)),
                    text_input("ρ", &app.inputs.new_mat_density)
                        .on_input(|s| Message::Left(LeftMsg::NewMaterialDensityInput(s)))
                        .size(11)
                        .padding(4)
                        .width(Length::FillPortion(1)),
                    text_input("alb", &app.inputs.new_mat_albedo)
                        .on_input(|s| Message::Left(LeftMsg::NewMaterialAlbedoInput(s)))
                        .size(11)
                        .padding(4)
                        .width(Length::FillPortion(1)),
                    button(text("+Mat").size(11))
                        .padding([4, 6])
                        .style(button::secondary)
                        .on_press(Message::Left(LeftMsg::AddMaterial)),
                ]
                .spacing(4),
            )
            .push(
                text("Regional / Uniform Material Deposit:")
                    .size(11)
                    .color(Color::from_rgb(0.76, 0.62, 0.98)),
            )
            .push(labeled_control(
                "Deposit Unit",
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
                "Fragmented (0-1)",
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
                        .label("+Elev")
                        .on_toggle(|b| Message::Left(LeftMsg::DepositAddElevToggled(b)))
                        .text_size(11)
                        .size(14),
                ]
                .spacing(8)
                .align_y(Alignment::End),
            )
            .push(
                text(format!("Shape: {}", v.pending_deposit.shape.summary_label()))
                    .size(10.5)
                    .color(Color::from_rgb(0.65, 0.74, 0.86)),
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
                    button(text("Draw Poly").size(11))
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
                    button(text("Apply Shaped").size(11))
                        .padding([4, 6])
                        .width(Length::FillPortion(1))
                        .style(button::primary)
                        .on_press_maybe(
                            (!busy).then_some(Message::Left(LeftMsg::ApplyShapedDeposit))
                        ),
                    button(text("Apply Global").size(11))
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
            .label("Enable DepthCount Rim Tally")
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
            "d/D Cutoff",
            &app.inputs.count_cutoff,
            true,
            |s| Message::Left(LeftMsg::CutoffInput(s)),
            "Shard Size",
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
            .size(12)
            .color(Color::from_rgb(0.55, 0.82, 1.0)),
            Space::new().width(Length::Fill),
            text("[Live Editable]")
                .size(11)
                .color(Color::from_rgb(0.48, 0.86, 0.96)),
        ]
        .align_y(Alignment::Center),
    )
    .width(Length::Fill)
    .padding([7, 10])
    .style(button::secondary)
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
            .label("Monte Carlo Velocity & Angle")
            .on_toggle(|b| Message::Left(LeftMsg::ProjectileMonteCarloToggled(b)))
            .text_size(11),
        two_col_inputs(
            if v.config.projectile.monte_carlo {
                "Mean Vel (m/s)"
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
            "Impact Angle (°)",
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
    let mat_names: Vec<String> = MATERIAL_CATALOGUE
        .iter()
        .map(|m| m.0.to_string())
        .collect();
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
            "Preset",
            pick_list(mat_names, Some(v.config.scaling.material.clone()), |s| {
                Message::Left(LeftMsg::ScalingMaterialSelected(s))
            })
            .width(Length::Fill)
            .text_size(12)
            .into(),
        ),
        two_col_inputs(
            "K1",
            &app.inputs.scal_k1,
            true,
            |s| Message::Left(LeftMsg::ScalingK1Input(s)),
            "mu",
            &app.inputs.scal_mu,
            true,
            |s| Message::Left(LeftMsg::ScalingMuInput(s)),
        ),
        two_col_inputs(
            "Ybar (Pa)",
            &app.inputs.scal_ybar,
            true,
            |s| Message::Left(LeftMsg::ScalingYbarInput(s)),
            "Simple Enl.",
            &app.inputs.scal_simple_enl,
            true,
            |s| Message::Left(LeftMsg::ScalingSimpleEnlInput(s)),
        ),
        two_col_inputs(
            "Complex Enl.",
            &app.inputs.scal_complex_enl,
            true,
            |s| Message::Left(LeftMsg::ScalingComplexEnlInput(s)),
            "Final Exp.",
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
                        pick_list(
                            zcases,
                            Some(v.config.production.zahnle_case.clone()),
                            |s| Message::Left(LeftMsg::ProductionZahnleCaseSelected(s)),
                        )
                        .width(Length::Fixed(90.0))
                        .text_size(11),
                        checkbox(v.config.production.decay)
                            .label("Flux Decay")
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
                        .label("Flux Decay")
                        .on_toggle(|b| Message::Left(LeftMsg::ProductionDecayToggled(b)))
                        .text_size(11)
                        .size(14),
                );
        }
        ProductionModelKind::PowerLaw => {
            prod_sec = prod_sec.push(two_col_inputs(
                "N1 (m^-2)",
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
        .push(two_col_inputs(
            "D_min (m, blank=auto)",
            &app.inputs.smallest_crater_m,
            true,
            |s| Message::Left(LeftMsg::SmallestCraterInput(s)),
            "D_max (m, blank=auto)",
            &app.inputs.largest_crater_m,
            true,
            |s| Message::Left(LeftMsg::LargestCraterInput(s)),
        ))
        .push(
            row![
                text(format!(
                    "QuasiMC: {} craters",
                    v.config.production.quasimc_craters.len()
                ))
                .size(11)
                .color(Color::from_rgb(0.68, 0.78, 0.90)),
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
            "Zone Max D (km)",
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
                    "Protected Zones: {}",
                    v.config.production.protected_zones.len()
                ))
                .size(11)
                .color(Color::from_rgb(0.55, 0.88, 0.68)),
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
    let morph_override_opts: Vec<String> = MORPH_OVERRIDES.iter().map(|s| (*s).to_string()).collect();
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
                .label("Slope Collapse")
                .on_toggle(|b| Message::Left(LeftMsg::ToggleSlopeCollapse(b)))
                .text_size(11)
                .size(14),
        ]
        .spacing(10),
        row![
            checkbox(v.config.morphology.do_subpixel_degradation)
                .label("Subpixel Deg.")
                .on_toggle(|b| Message::Left(LeftMsg::ToggleSubpixelDeg(b)))
                .text_size(11)
                .size(14),
            checkbox(v.config.morphology.conserve_volume)
                .label("Conserve Vol.")
                .on_toggle(|b| Message::Left(LeftMsg::ToggleConserveVolume(b)))
                .text_size(11)
                .size(14),
        ]
        .spacing(10),
        two_col_inputs(
            "Degradation fe",
            &app.inputs.morph_fe,
            true,
            |s| Message::Left(LeftMsg::MorphFeInput(s)),
            "Ejecta Soften",
            &app.inputs.morph_soften,
            true,
            |s| Message::Left(LeftMsg::MorphEjectaSoftenInput(s)),
        ),
        text("Regolith Sources:")
            .size(11)
            .color(Color::from_rgb(0.66, 0.74, 0.86)),
        row![
            checkbox(v.config.morphology.regolith_ejecta)
                .label("Ejecta")
                .on_toggle(|b| Message::Left(LeftMsg::ToggleRegEjecta(b)))
                .text_size(11)
                .size(13),
            checkbox(v.config.morphology.regolith_breccia_lens)
                .label("Breccia")
                .on_toggle(|b| Message::Left(LeftMsg::ToggleRegBreccia(b)))
                .text_size(11)
                .size(13),
            checkbox(v.config.morphology.regolith_diffusion)
                .label("Diff.")
                .on_toggle(|b| Message::Left(LeftMsg::ToggleRegDiffusion(b)))
                .text_size(11)
                .size(13),
            checkbox(v.config.morphology.regolith_slope_collapse)
                .label("Slope")
                .on_toggle(|b| Message::Left(LeftMsg::ToggleRegSlope(b)))
                .text_size(11)
                .size(13),
        ]
        .spacing(6),
        text("Manual Single-Crater Emplacement:")
            .size(11)
            .color(Color::from_rgb(0.98, 0.72, 0.42)),
        row![
            column![
                text("D (km)").size(10.5),
                num_input(&app.inputs.manual_diam_km, true, |s| {
                    Message::Left(LeftMsg::ManualDiamKmInput(s))
                }),
            ]
            .spacing(2)
            .width(Length::FillPortion(1)),
            column![
                text("Lon (°)").size(10.5),
                num_input(&app.inputs.manual_lon, true, |s| {
                    Message::Left(LeftMsg::ManualLonInput(s))
                }),
            ]
            .spacing(2)
            .width(Length::FillPortion(1)),
            column![
                text("Lat (°)").size(10.5),
                num_input(&app.inputs.manual_lat, true, |s| {
                    Message::Left(LeftMsg::ManualLatInput(s))
                }),
            ]
            .spacing(2)
            .width(Length::FillPortion(1)),
        ]
        .spacing(5),
        labeled_control(
            "MorphType",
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

fn card_box<'a>(content: Column<'a, Message>) -> Element<'a, Message> {
    container(content)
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

fn section_header<'a>(label: &'a str, locked: bool) -> Element<'a, Message> {
    let mut r = row![
        text(label)
            .size(11)
            .color(Color::from_rgb(0.50, 0.78, 0.98)),
        Space::new().width(Length::Fill),
    ]
    .align_y(Alignment::Center);
    if locked {
        r = r.push(
            text("LOCKED")
                .size(10)
                .color(Color::from_rgb(0.95, 0.72, 0.32)),
        );
    }
    r.into()
}

fn locked_value_pill(val: &str) -> Element<'static, Message> {
    button(text(val.to_string()).size(12))
        .padding([4, 8])
        .width(Length::Fill)
        .into()
}

fn labeled_control<'a>(label: &'a str, widget: Element<'a, Message>) -> Element<'a, Message> {
    row![
        text(label)
            .size(11)
            .width(Length::Fixed(88.0))
            .color(Color::from_rgb(0.74, 0.80, 0.90)),
        widget,
    ]
    .spacing(6)
    .align_y(Alignment::Center)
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
        column![text(label1).size(10.5), num_input(val1, en1, f1)]
            .spacing(2)
            .width(Length::FillPortion(1)),
        column![text(label2).size(10.5), num_input(val2, en2, f2)]
            .spacing(2)
            .width(Length::FillPortion(1)),
    ]
    .spacing(6)
    .into()
}
