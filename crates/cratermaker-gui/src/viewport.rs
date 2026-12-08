//! Interactive 3D `iced::widget::Shader` viewport wrapping [`TerrainGpuRenderer`]
//! and dispatching pointer tools (`Navigate`, `Select` with click + 2D marquee box,
//! `Draw Cap`, `Draw Polygon`, and the `Emplace` circle pointer with click/drag/scroll).

use crate::ViewerState;
use crate::camera::ViewportCamera;
use crate::colormap::Colormap;
use crate::overlays::LineVertex;
use crate::scene::RenderMesh;
use crate::wgpu_renderer::{FrameLightingParams, SceneUniforms, TerrainGpuRenderer};

use iced::mouse;
use iced::wgpu;
use iced::widget::canvas::{self, Frame, Path, Stroke};
use iced::widget::{Canvas, Shader, container, stack};
use iced::{Color, Element, Event, Length, Point, Rectangle, Renderer, Size, Theme};
use std::sync::Arc;
use std::time::Instant;

const DOUBLE_CLICK_MAX_MS: u128 = 340;
const DRAG_THRESHOLD_PX: f32 = 5.0;
const WHEEL_PIXELS_PER_LINE: f32 = 36.0;
const MARQUEE_FILL_ALPHA: f32 = 0.16;
const MARQUEE_STROKE_ALPHA: f32 = 0.95;

/// Consumer destination when drawing a Spherical Cap on the 3D viewport.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CapTarget {
    /// Selectable user cap region (for analysis or optional Local View creation).
    AnalysisFocus,
    /// `Surface` (`HiResLocal` / `DataSurface`) local mesh cap in Setup dialog.
    SurfaceLocal,
    /// `Production` Protected Zone exclusion cap.
    ProtectedZone,
    /// `Subsurface` regional deposit cap.
    SubsurfaceDeposit,
    /// Region a raster is sampled onto.
    RasterRegion,
}

impl CapTarget {
    /// Human-readable label shown in the status bar while dragging.
    pub fn label(self) -> &'static str {
        match self {
            Self::AnalysisFocus => "Selection Cap",
            Self::SurfaceLocal => "Surface Local Cap",
            Self::ProtectedZone => "Protected Zone Cap",
            Self::SubsurfaceDeposit => "Material Deposit Cap",
            Self::RasterRegion => "Raster Region Cap",
        }
    }
}

/// Consumer destination when drawing a Spherical Polygon on the 3D viewport.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PolygonTarget {
    /// Selectable user polygon region.
    AnalysisRegion,
    /// `Subsurface` regional deposit polygon.
    SubsurfaceDeposit,
    /// Region a raster is sampled onto.
    RasterRegion,
}

impl PolygonTarget {
    /// Human-readable label shown in the status bar while clicking polygon vertices.
    pub fn label(self) -> &'static str {
        match self {
            Self::AnalysisRegion => "Selection Polygon",
            Self::SubsurfaceDeposit => "Material Deposit Polygon",
            Self::RasterRegion => "Raster Region Polygon",
        }
    }
}

/// Active pointer tool in the 3D viewport.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ViewportTool {
    /// Surface navigation (`Grab` / `Grabbing` hand cursor): Left-drag orbits, Right-drag pans, Scroll zooms.
    Navigate,
    /// Item picking & marquee box selection (`Idle` standard wedge arrow cursor).
    Select,
    /// Click center + drag radius to define a Spherical Cap (`Crosshair` cursor).
    DrawCap(CapTarget),
    /// Click vertices on globe/ENU to build a closed Spherical Polygon (`Crosshair` cursor; double-click to close).
    DrawPolygon(PolygonTarget),
    /// Special `Emplace` circle pointer: hover positions circle, click emplaces (+1 interval),
    /// click-drag resizes diameter, mouse wheel adjusts impactor velocity, right-drag orbits.
    EmplaceCrater,
}

/// Pointer interaction events emitted by the 3D viewport widget.
#[derive(Debug, Clone, Copy)]
pub enum ViewportInteraction {
    /// Orbit camera drag delta.
    Orbit {
        /// Horizontal pixel delta.
        dx: f32,
        /// Vertical pixel delta.
        dy: f32,
        /// Viewport height in logical pixels.
        height: f32,
    },
    /// Pan camera drag delta.
    Pan {
        /// Horizontal pixel delta.
        dx: f32,
        /// Vertical pixel delta.
        dy: f32,
        /// Viewport height in logical pixels.
        height: f32,
    },
    /// Mouse wheel zoom delta in lines.
    Zoom(f32),
    /// Cursor hover position inside the viewport.
    Hover {
        /// Cursor X inside viewport.
        x: f32,
        /// Cursor Y inside viewport.
        y: f32,
        /// Viewport width.
        w: f32,
        /// Viewport height.
        h: f32,
    },
    /// Single-click selection inside `Select` mode.
    SelectClick {
        /// Click X inside viewport.
        x: f32,
        /// Click Y inside viewport.
        y: f32,
        /// Viewport width.
        w: f32,
        /// Viewport height.
        h: f32,
        /// Whether `Shift` was held for additive toggle selection.
        additive: bool,
    },
    /// Live marquee selection rectangle update.
    SelectBoxMove {
        /// Drag start X.
        start_x: f32,
        /// Drag start Y.
        start_y: f32,
        /// Current cursor X.
        cur_x: f32,
        /// Current cursor Y.
        cur_y: f32,
    },
    /// Completed marquee selection rectangle release.
    SelectBoxEnd {
        /// Drag start X.
        start_x: f32,
        /// Drag start Y.
        start_y: f32,
        /// Drag end X.
        end_x: f32,
        /// Drag end Y.
        end_y: f32,
        /// Viewport width.
        w: f32,
        /// Viewport height.
        h: f32,
        /// Whether `Shift` was held for additive selection.
        additive: bool,
    },
    /// Begin dragging a spherical cap center.
    CapDragStart {
        /// Cap consumer target.
        target: CapTarget,
        /// Anchor X.
        x: f32,
        /// Anchor Y.
        y: f32,
        /// Viewport width.
        w: f32,
        /// Viewport height.
        h: f32,
    },
    /// Update spherical cap radius while dragging.
    CapDragMove {
        /// Current X.
        x: f32,
        /// Current Y.
        y: f32,
        /// Viewport width.
        w: f32,
        /// Viewport height.
        h: f32,
    },
    /// Finish spherical cap drag.
    CapDragEnd {
        /// Cap consumer target.
        target: CapTarget,
    },
    /// Append a spherical polygon vertex at the clicked point.
    PolygonVertexClick {
        /// Polygon consumer target.
        target: PolygonTarget,
        /// Click X.
        x: f32,
        /// Click Y.
        y: f32,
        /// Viewport width.
        w: f32,
        /// Viewport height.
        h: f32,
    },
    /// Close and commit the active spherical polygon.
    PolygonClose {
        /// Polygon consumer target.
        target: PolygonTarget,
    },
    /// Press down in `EmplaceCrater` mode.
    EmplacePress {
        /// Press X.
        x: f32,
        /// Press Y.
        y: f32,
        /// Viewport width.
        w: f32,
        /// Viewport height.
        h: f32,
    },
    /// Drag to resize crater/projectile diameter in `EmplaceCrater` mode.
    EmplaceDragDiameter {
        /// Current X.
        x: f32,
        /// Current Y.
        y: f32,
        /// Horizontal step delta.
        dx: f32,
        /// Vertical step delta.
        dy: f32,
        /// Viewport width.
        w: f32,
        /// Viewport height.
        h: f32,
    },
    /// Finish resizing diameter in `EmplaceCrater` mode without emplacing.
    EmplaceDragFinish,
    /// Single-click in `EmplaceCrater` mode to form a crater immediately.
    EmplaceSingleClick {
        /// Click X.
        x: f32,
        /// Click Y.
        y: f32,
        /// Viewport width.
        w: f32,
        /// Viewport height.
        h: f32,
    },
    /// Scroll wheel adjustment of impactor velocity in `EmplaceCrater` mode.
    EmplaceVelocityScroll(f32),
}

/// Construct the interactive 3D planetary viewport element (with optional 2D selection marquee overlay).
pub fn terrain_viewport<'a, Message: 'a>(
    viewer: &ViewerState,
    tool: ViewportTool,
    shift_held: bool,
    map_msg: fn(ViewportInteraction) -> Message,
) -> Element<'a, Message> {
    let program = ViewportShaderProgram {
        mesh: viewer.mesh().clone(),
        mesh_rev: viewer.mesh_revision(),
        overlay_lines: viewer.overlay_lines().clone(),
        lines_rev: viewer.overlay_revision(),
        colormap: viewer.effective_colormap(),
        camera: viewer.camera,
        lighting: viewer.lighting_params(),
        tool,
        shift_held,
        map_msg,
    };

    let shader_layer: Element<'a, Message> = container(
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
    .into();

    if let Some((x0, y0, x1, y1)) = viewer.select_marquee_rect {
        let marquee: Element<'a, Message> = Canvas::new(MarqueeCanvas { x0, y0, x1, y1 })
            .width(Length::Fill)
            .height(Length::Fill)
            .into();
        stack![shader_layer, marquee]
            .width(Length::Fill)
            .height(Length::Fill)
            .into()
    } else {
        shader_layer
    }
}

struct MarqueeCanvas {
    x0: f32,
    y0: f32,
    x1: f32,
    y1: f32,
}

impl<Message> canvas::Program<Message> for MarqueeCanvas {
    type State = ();

    fn draw(
        &self,
        _state: &Self::State,
        renderer: &Renderer,
        theme: &Theme,
        bounds: Rectangle,
        _cursor: mouse::Cursor,
    ) -> Vec<canvas::Geometry> {
        let mut frame = Frame::new(renderer, bounds.size());
        let min_x = self.x0.min(self.x1).clamp(0.0, bounds.width);
        let min_y = self.y0.min(self.y1).clamp(0.0, bounds.height);
        let max_x = self.x0.max(self.x1).clamp(0.0, bounds.width);
        let max_y = self.y0.max(self.y1).clamp(0.0, bounds.height);
        let w = (max_x - min_x).max(1.0);
        let h = (max_y - min_y).max(1.0);

        let accent = theme.extended_palette().primary.strong.color;
        let rect = Path::rectangle(Point::new(min_x, min_y), Size::new(w, h));
        frame.fill(
            &rect,
            Color {
                a: MARQUEE_FILL_ALPHA,
                ..accent
            },
        );
        frame.stroke(
            &rect,
            Stroke::default().with_width(1.5).with_color(Color {
                a: MARQUEE_STROKE_ALPHA,
                ..accent
            }),
        );
        vec![frame.into_geometry()]
    }
}

/// Transient pointer drag/gesture state owned by `ViewportShaderProgram`.
#[derive(Default)]
pub struct ViewportPointerState {
    orbiting: bool,
    panning: bool,
    selecting_start: Option<Point>,
    selecting_box_active: bool,
    dragging_cap: Option<CapTarget>,
    emplace_start: Option<Point>,
    emplace_dragged: bool,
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
    shift_held: bool,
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
                            state.selecting_start = Some(pos);
                            state.selecting_box_active = false;
                            return Some(Action::capture());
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
                            let is_double = state.last_click_instant.is_some_and(|prev| {
                                now.duration_since(prev).as_millis() < DOUBLE_CLICK_MAX_MS
                            });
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
                            state.emplace_start = Some(pos);
                            state.emplace_dragged = false;
                            return Some(
                                Action::publish(emit(ViewportInteraction::EmplacePress {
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
            Event::Mouse(mouse::Event::ButtonPressed(mouse::Button::Right)) => {
                if let Some(pos) = cursor.position_in(bounds) {
                    state.last_pos = Some(pos);
                    if self.tool == ViewportTool::EmplaceCrater || self.tool == ViewportTool::Select
                    {
                        state.orbiting = true;
                    } else {
                        state.panning = true;
                    }
                    return Some(Action::capture());
                }
            }
            Event::Mouse(mouse::Event::ButtonPressed(mouse::Button::Middle)) => {
                if let Some(pos) = cursor.position_in(bounds) {
                    state.panning = true;
                    state.last_pos = Some(pos);
                    return Some(Action::capture());
                }
            }
            Event::Mouse(mouse::Event::ButtonReleased(mouse::Button::Left)) => {
                if let Some(start) = state.selecting_start.take() {
                    let end = state.last_pos.unwrap_or(start);
                    let was_box =
                        state.selecting_box_active || start.distance(end) >= DRAG_THRESHOLD_PX;
                    state.selecting_box_active = false;
                    if was_box {
                        return Some(
                            Action::publish(emit(ViewportInteraction::SelectBoxEnd {
                                start_x: start.x,
                                start_y: start.y,
                                end_x: end.x,
                                end_y: end.y,
                                w: bounds.width,
                                h: bounds.height,
                                additive: self.shift_held,
                            }))
                            .and_capture(),
                        );
                    } else {
                        return Some(
                            Action::publish(emit(ViewportInteraction::SelectClick {
                                x: end.x,
                                y: end.y,
                                w: bounds.width,
                                h: bounds.height,
                                additive: self.shift_held,
                            }))
                            .and_capture(),
                        );
                    }
                }
                if let Some(target) = state.dragging_cap.take() {
                    return Some(
                        Action::publish(emit(ViewportInteraction::CapDragEnd { target }))
                            .and_capture(),
                    );
                }
                if let Some(start) = state.emplace_start.take() {
                    let end = state.last_pos.unwrap_or(start);
                    let was_drag =
                        state.emplace_dragged || start.distance(end) >= DRAG_THRESHOLD_PX;
                    state.emplace_dragged = false;
                    if was_drag {
                        return Some(
                            Action::publish(emit(ViewportInteraction::EmplaceDragFinish))
                                .and_capture(),
                        );
                    } else {
                        return Some(
                            Action::publish(emit(ViewportInteraction::EmplaceSingleClick {
                                x: end.x,
                                y: end.y,
                                w: bounds.width,
                                h: bounds.height,
                            }))
                            .and_capture(),
                        );
                    }
                }
                if state.orbiting {
                    state.orbiting = false;
                }
            }
            Event::Mouse(mouse::Event::ButtonReleased(
                mouse::Button::Right | mouse::Button::Middle,
            )) => {
                state.orbiting = false;
                state.panning = false;
            }
            Event::Mouse(mouse::Event::CursorMoved { position }) => {
                let rel = Point::new(position.x - bounds.x, position.y - bounds.y);
                if let Some(start) = state.selecting_start {
                    state.last_pos = Some(rel);
                    if state.selecting_box_active || start.distance(rel) >= DRAG_THRESHOLD_PX {
                        state.selecting_box_active = true;
                        return Some(
                            Action::publish(emit(ViewportInteraction::SelectBoxMove {
                                start_x: start.x,
                                start_y: start.y,
                                cur_x: rel.x,
                                cur_y: rel.y,
                            }))
                            .and_capture(),
                        );
                    }
                    return None;
                }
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
                if let Some(start) = state.emplace_start {
                    let prev = state.last_pos.replace(rel).unwrap_or(start);
                    if state.emplace_dragged || start.distance(rel) >= DRAG_THRESHOLD_PX {
                        state.emplace_dragged = true;
                        return Some(
                            Action::publish(emit(ViewportInteraction::EmplaceDragDiameter {
                                x: rel.x,
                                y: rel.y,
                                dx: rel.x - prev.x,
                                dy: rel.y - prev.y,
                                w: bounds.width,
                                h: bounds.height,
                            }))
                            .and_capture(),
                        );
                    }
                    return None;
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
                    mouse::ScrollDelta::Pixels { y, .. } => *y / WHEEL_PIXELS_PER_LINE,
                };
                if lines.abs() > 1.0e-4 {
                    if self.tool == ViewportTool::EmplaceCrater && !self.shift_held {
                        return Some(
                            Action::publish(emit(ViewportInteraction::EmplaceVelocityScroll(
                                lines,
                            )))
                            .and_capture(),
                        );
                    }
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
            && state.selecting_start.is_none()
            && state.dragging_cap.is_none()
            && state.emplace_start.is_none()
        {
            return mouse::Interaction::default();
        }
        if state.orbiting || state.panning {
            return mouse::Interaction::Grabbing;
        }
        if state.dragging_cap.is_some() || state.emplace_start.is_some() {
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

/// Iced shader pipeline wrapper around [`TerrainGpuRenderer`].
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

/// Per-frame GPU draw primitive submitted by [`terrain_viewport`].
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
