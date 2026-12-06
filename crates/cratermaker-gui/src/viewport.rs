//! Interactive 3D `iced::widget::Shader` viewport wrapping [`TerrainGpuRenderer`]
//! and dispatching pointer tools (`Orbit/Inspect`, `Draw Cap`, `Draw Polygon`, `Emplace Crater`).

use crate::ViewerState;
use crate::camera::ViewportCamera;
use crate::colormap::Colormap;
use crate::overlays::LineVertex;
use crate::scene::RenderMesh;
use crate::wgpu_renderer::{FrameLightingParams, SceneUniforms, TerrainGpuRenderer};

use iced::mouse;
use iced::wgpu;
use iced::widget::{Shader, container};
use iced::{Color, Element, Event, Length, Point, Rectangle};
use std::sync::Arc;
use std::time::Instant;

/// Consumer destination when drawing a Spherical Cap on the 3D viewport.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CapTarget {
    /// Phase 3 Analysis & Local ENU Focus region.
    AnalysisFocus,
    /// `Surface` (`HiResLocal` / `DataSurface`) local mesh cap.
    SurfaceLocal,
    /// `Production` Protected Zone exclusion cap.
    ProtectedZone,
    /// `Subsurface` regional deposit cap.
    SubsurfaceDeposit,
}

impl CapTarget {
    pub fn label(self) -> &'static str {
        match self {
            Self::AnalysisFocus => "Analysis / Focus Cap",
            Self::SurfaceLocal => "Surface Local Cap",
            Self::ProtectedZone => "Protected Zone Cap",
            Self::SubsurfaceDeposit => "Material Deposit Cap",
        }
    }
}

/// Consumer destination when drawing a Spherical Polygon on the 3D viewport.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PolygonTarget {
    /// Phase 3 Analysis region.
    AnalysisRegion,
    /// `Subsurface` regional deposit polygon.
    SubsurfaceDeposit,
}

impl PolygonTarget {
    pub fn label(self) -> &'static str {
        match self {
            Self::AnalysisRegion => "Analysis Polygon",
            Self::SubsurfaceDeposit => "Material Deposit Polygon",
        }
    }
}

/// Active pointer tool in the 3D viewport (`Header Bar -> Viewport Tool`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ViewportTool {
    /// Surface navigation (`Grab` / `Grabbing` hand cursor): Left-drag orbits, Right-drag pans, Scroll zooms.
    Navigate,
    /// Item picking/selection (`Idle` standard wedge arrow cursor): Left-click selects face, crater & borehole.
    Select,
    /// Click center + drag radius to define a Spherical Cap (`Crosshair` cursor).
    DrawCap(CapTarget),
    /// Click vertices on globe/ENU to build a closed Spherical Polygon (`Crosshair` cursor; double-click to close).
    DrawPolygon(PolygonTarget),
    /// Click (or click-drag radius) on globe/ENU to immediately form a crater (`Crosshair` cursor).
    EmplaceCrater,
}

/// Pointer interaction events emitted by the 3D viewport widget.
#[derive(Debug, Clone, Copy)]
pub enum ViewportInteraction {
    Orbit {
        dx: f32,
        dy: f32,
        height: f32,
    },
    Pan {
        dx: f32,
        dy: f32,
        height: f32,
    },
    Zoom(f32),
    Hover {
        x: f32,
        y: f32,
        w: f32,
        h: f32,
    },
    InspectClick {
        x: f32,
        y: f32,
        w: f32,
        h: f32,
    },
    CapDragStart {
        target: CapTarget,
        x: f32,
        y: f32,
        w: f32,
        h: f32,
    },
    CapDragMove {
        x: f32,
        y: f32,
        w: f32,
        h: f32,
    },
    CapDragEnd {
        target: CapTarget,
    },
    PolygonVertexClick {
        target: PolygonTarget,
        x: f32,
        y: f32,
        w: f32,
        h: f32,
    },
    PolygonClose {
        target: PolygonTarget,
    },
    EmplaceStart {
        x: f32,
        y: f32,
        w: f32,
        h: f32,
    },
    EmplaceMove {
        x: f32,
        y: f32,
        w: f32,
        h: f32,
    },
    EmplaceEnd {
        x: f32,
        y: f32,
        w: f32,
        h: f32,
    },
}

/// Construct the interactive 3D planetary viewport element.
pub fn terrain_viewport<'a, Message: 'a>(
    viewer: &ViewerState,
    tool: ViewportTool,
    shift_held: bool,
    map_msg: fn(ViewportInteraction) -> Message,
) -> Element<'a, Message> {
    let effective_tool = match tool {
        ViewportTool::Navigate | ViewportTool::Select if shift_held => {
            ViewportTool::DrawCap(CapTarget::AnalysisFocus)
        }
        other => other,
    };

    let program = ViewportShaderProgram {
        mesh: viewer.mesh().clone(),
        mesh_rev: viewer.mesh_revision(),
        overlay_lines: viewer.overlay_lines().clone(),
        lines_rev: viewer.overlay_revision(),
        colormap: viewer.effective_colormap(),
        camera: viewer.camera,
        lighting: viewer.lighting_params(),
        tool: effective_tool,
        map_msg,
    };

    container(
        Shader::new(program)
            .width(Length::Fill)
            .height(Length::Fill),
    )
    .width(Length::Fill)
    .height(Length::Fill)
    .style(|_| container::Style {
        background: Some(Color::BLACK.into()),
        ..Default::default()
    })
    .into()
}

#[derive(Default)]
pub struct ViewportPointerState {
    orbiting: bool,
    panning: bool,
    dragging_cap: Option<CapTarget>,
    emplacing: bool,
    last_pos: Option<Point>,
    last_click_instant: Option<Instant>,
}

struct ViewportShaderProgram<Message> {
    mesh: Arc<RenderMesh>,
    mesh_rev: u64,
    overlay_lines: Arc<Vec<LineVertex>>,
    lines_rev: u64,
    colormap: Colormap,
    camera: ViewportCamera,
    lighting: FrameLightingParams,
    tool: ViewportTool,
    map_msg: fn(ViewportInteraction) -> Message,
}

impl<Message> iced::widget::shader::Program<Message> for ViewportShaderProgram<Message> {
    type State = ViewportPointerState;
    type Primitive = TerrainPrimitive;

    fn update(
        &self,
        state: &mut Self::State,
        event: &Event,
        bounds: Rectangle,
        cursor: mouse::Cursor,
    ) -> Option<iced::widget::shader::Action<Message>> {
        use iced::widget::shader::Action;
        let emit = self.map_msg;

        match event {
            Event::Mouse(mouse::Event::ButtonPressed(mouse::Button::Left)) => {
                if let Some(pos) = cursor.position_in(bounds) {
                    state.last_pos = Some(pos);
                    match self.tool {
                        ViewportTool::Navigate => {
                            state.orbiting = true;
                            return Some(Action::capture());
                        }
                        ViewportTool::Select => {
                            return Some(
                                Action::publish(emit(ViewportInteraction::InspectClick {
                                    x: pos.x,
                                    y: pos.y,
                                    w: bounds.width,
                                    h: bounds.height,
                                }))
                                .and_capture(),
                            );
                        }
                        ViewportTool::DrawCap(target) => {
                            state.dragging_cap = Some(target);
                            return Some(
                                Action::publish(emit(ViewportInteraction::CapDragStart {
                                    target,
                                    x: pos.x,
                                    y: pos.y,
                                    w: bounds.width,
                                    h: bounds.height,
                                }))
                                .and_capture(),
                            );
                        }
                        ViewportTool::DrawPolygon(target) => {
                            let now = Instant::now();
                            let is_double = state
                                .last_click_instant
                                .is_some_and(|prev| now.duration_since(prev).as_millis() < 340);
                            state.last_click_instant = Some(now);
                            if is_double {
                                return Some(
                                    Action::publish(emit(ViewportInteraction::PolygonClose {
                                        target,
                                    }))
                                    .and_capture(),
                                );
                            }
                            return Some(
                                Action::publish(emit(ViewportInteraction::PolygonVertexClick {
                                    target,
                                    x: pos.x,
                                    y: pos.y,
                                    w: bounds.width,
                                    h: bounds.height,
                                }))
                                .and_capture(),
                            );
                        }
                        ViewportTool::EmplaceCrater => {
                            state.emplacing = true;
                            return Some(
                                Action::publish(emit(ViewportInteraction::EmplaceStart {
                                    x: pos.x,
                                    y: pos.y,
                                    w: bounds.width,
                                    h: bounds.height,
                                }))
                                .and_capture(),
                            );
                        }
                    }
                }
            }
            Event::Mouse(mouse::Event::ButtonPressed(
                mouse::Button::Right | mouse::Button::Middle,
            )) => {
                if let Some(pos) = cursor.position_in(bounds) {
                    state.panning = true;
                    state.last_pos = Some(pos);
                    return Some(Action::capture());
                }
            }
            Event::Mouse(mouse::Event::ButtonReleased(mouse::Button::Left)) => {
                if let Some(target) = state.dragging_cap.take() {
                    return Some(
                        Action::publish(emit(ViewportInteraction::CapDragEnd { target }))
                            .and_capture(),
                    );
                }
                if state.emplacing {
                    state.emplacing = false;
                    let rel = state.last_pos.unwrap_or(Point::ORIGIN);
                    return Some(
                        Action::publish(emit(ViewportInteraction::EmplaceEnd {
                            x: rel.x,
                            y: rel.y,
                            w: bounds.width,
                            h: bounds.height,
                        }))
                        .and_capture(),
                    );
                }
                if state.orbiting {
                    state.orbiting = false;
                }
            }
            Event::Mouse(mouse::Event::ButtonReleased(
                mouse::Button::Right | mouse::Button::Middle,
            )) => {
                state.panning = false;
            }
            Event::Mouse(mouse::Event::CursorMoved { position }) => {
                let rel = Point::new(position.x - bounds.x, position.y - bounds.y);
                if state.dragging_cap.is_some() {
                    state.last_pos = Some(rel);
                    return Some(
                        Action::publish(emit(ViewportInteraction::CapDragMove {
                            x: rel.x,
                            y: rel.y,
                            w: bounds.width,
                            h: bounds.height,
                        }))
                        .and_capture(),
                    );
                }
                if state.emplacing {
                    state.last_pos = Some(rel);
                    return Some(
                        Action::publish(emit(ViewportInteraction::EmplaceMove {
                            x: rel.x,
                            y: rel.y,
                            w: bounds.width,
                            h: bounds.height,
                        }))
                        .and_capture(),
                    );
                }
                if state.orbiting {
                    if let Some(prev) = state.last_pos.replace(rel) {
                        let dx = rel.x - prev.x;
                        let dy = rel.y - prev.y;
                        if dx.abs() > 0.01 || dy.abs() > 0.01 {
                            return Some(
                                Action::publish(emit(ViewportInteraction::Orbit {
                                    dx,
                                    dy,
                                    height: bounds.height,
                                }))
                                .and_capture(),
                            );
                        }
                    }
                    return None;
                }
                if state.panning {
                    if let Some(prev) = state.last_pos.replace(rel) {
                        let dx = rel.x - prev.x;
                        let dy = rel.y - prev.y;
                        if dx.abs() > 0.01 || dy.abs() > 0.01 {
                            return Some(
                                Action::publish(emit(ViewportInteraction::Pan {
                                    dx,
                                    dy,
                                    height: bounds.height,
                                }))
                                .and_capture(),
                            );
                        }
                    }
                    return None;
                }
                if cursor.is_over(bounds) {
                    state.last_pos = Some(rel);
                    return Some(Action::publish(emit(ViewportInteraction::Hover {
                        x: rel.x,
                        y: rel.y,
                        w: bounds.width,
                        h: bounds.height,
                    })));
                }
            }
            Event::Mouse(mouse::Event::WheelScrolled { delta }) if cursor.is_over(bounds) => {
                let lines = match delta {
                    mouse::ScrollDelta::Lines { y, .. } => *y,
                    mouse::ScrollDelta::Pixels { y, .. } => *y / 36.0,
                };
                if lines.abs() > 1.0e-4 {
                    return Some(
                        Action::publish(emit(ViewportInteraction::Zoom(lines))).and_capture(),
                    );
                }
            }
            _ => {}
        }
        None
    }

    fn draw(
        &self,
        _state: &Self::State,
        _cursor: mouse::Cursor,
        bounds: Rectangle,
    ) -> Self::Primitive {
        let aspect = bounds.width.max(1.0) / bounds.height.max(1.0);
        let uniforms = SceneUniforms::build(&self.camera, aspect, &self.mesh, &self.lighting);
        TerrainPrimitive {
            mesh: self.mesh.clone(),
            mesh_rev: self.mesh_rev,
            overlay_lines: self.overlay_lines.clone(),
            lines_rev: self.lines_rev,
            colormap: self.colormap,
            uniforms,
        }
    }

    fn mouse_interaction(
        &self,
        state: &Self::State,
        bounds: Rectangle,
        cursor: mouse::Cursor,
    ) -> mouse::Interaction {
        if !cursor.is_over(bounds)
            && !state.orbiting
            && !state.panning
            && state.dragging_cap.is_none()
            && !state.emplacing
        {
            return mouse::Interaction::default();
        }
        if state.orbiting || state.panning {
            return mouse::Interaction::Grabbing;
        }
        if state.dragging_cap.is_some() || state.emplacing {
            return mouse::Interaction::Crosshair;
        }
        match self.tool {
            ViewportTool::Navigate => mouse::Interaction::Grab,
            ViewportTool::Select => mouse::Interaction::Idle,
            ViewportTool::DrawCap(_)
            | ViewportTool::DrawPolygon(_)
            | ViewportTool::EmplaceCrater => mouse::Interaction::Crosshair,
        }
    }
}

pub struct IcedTerrainPipeline {
    gpu: TerrainGpuRenderer,
    phys_rect: (u32, u32, u32, u32),
}

impl iced::widget::shader::Pipeline for IcedTerrainPipeline {
    fn new(device: &wgpu::Device, queue: &wgpu::Queue, format: wgpu::TextureFormat) -> Self {
        Self {
            gpu: TerrainGpuRenderer::new(device, queue, format),
            phys_rect: (0, 0, 1, 1),
        }
    }
}

#[derive(Debug)]
pub struct TerrainPrimitive {
    mesh: Arc<RenderMesh>,
    mesh_rev: u64,
    overlay_lines: Arc<Vec<LineVertex>>,
    lines_rev: u64,
    colormap: Colormap,
    uniforms: SceneUniforms,
}

impl iced::widget::shader::Primitive for TerrainPrimitive {
    type Pipeline = IcedTerrainPipeline;

    fn prepare(
        &self,
        pipeline: &mut Self::Pipeline,
        device: &wgpu::Device,
        queue: &wgpu::Queue,
        bounds: &Rectangle,
        viewport: &iced::widget::shader::Viewport,
    ) {
        let scale = viewport.scale_factor();
        let attach_w = viewport.physical_width().max(1);
        let attach_h = viewport.physical_height().max(1);

        let px_x = (bounds.x * scale).max(0.0).round() as u32;
        let px_y = (bounds.y * scale).max(0.0).round() as u32;
        let px_w = ((bounds.width * scale).max(1.0).round() as u32)
            .min(attach_w.saturating_sub(px_x))
            .max(1);
        let px_h = ((bounds.height * scale).max(1.0).round() as u32)
            .min(attach_h.saturating_sub(px_y))
            .max(1);

        pipeline.phys_rect = (px_x, px_y, px_w, px_h);
        pipeline.gpu.prepare_frame(
            device,
            queue,
            &self.mesh,
            self.mesh_rev,
            &self.overlay_lines,
            self.lines_rev,
            self.colormap,
            &self.uniforms,
            (attach_w, attach_h),
        );
    }

    fn render(
        &self,
        pipeline: &Self::Pipeline,
        encoder: &mut wgpu::CommandEncoder,
        target: &wgpu::TextureView,
        clip_bounds: &Rectangle<u32>,
    ) {
        let (vx, vy, vw, vh) = pipeline.phys_rect;
        let sx = vx.max(clip_bounds.x);
        let sy = vy.max(clip_bounds.y);
        let right = (vx + vw).min(clip_bounds.x + clip_bounds.width);
        let bottom = (vy + vh).min(clip_bounds.y + clip_bounds.height);
        if right <= sx || bottom <= sy {
            return;
        }
        pipeline
            .gpu
            .encode_render_pass(encoder, target, None, (vx, vy, vw, vh));
    }
}
