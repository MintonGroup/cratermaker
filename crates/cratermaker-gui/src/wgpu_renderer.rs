//! `wgpu` 3D terrain & vector-overlay rendering pipeline, uniform packing, colormap LUT texture
//! management, depth-buffered viewport rendering, and headless offscreen PNG capture.

use crate::ViewerState;
use crate::camera::{RegionCap, ViewMode, ViewportCamera};
use crate::colormap::Colormap;
use crate::overlays::LineVertex;
use crate::scene::{RenderMesh, TerrainVertex};
use iced::wgpu;
use std::path::Path;

/// WGSL source code of the 3D terrain, hillshade, and vector line shader.
pub const TERRAIN_SHADER_WGSL: &str = include_str!("shader.wgsl");

/// GPU uniform block matching `struct SceneUniforms` in `shader.wgsl` (`144` bytes).
#[repr(C)]
#[derive(Copy, Clone, Debug, bytemuck::Pod, bytemuck::Zeroable)]
pub struct SceneUniforms {
    pub view_proj: [[f32; 4]; 4],
    pub sun_dir_ambient: [f32; 4],
    pub eye_pos_hillshade: [f32; 4],
    pub scalar_range: [f32; 4],
    pub cap_center_angle: [f32; 4],
}

/// Camera, lighting, and scalar-range parameters required to build [`SceneUniforms`] for a frame.
#[derive(Copy, Clone, Debug)]
pub struct FrameLightingParams {
    pub sun_azimuth_deg: f32,
    pub sun_elevation_deg: f32,
    pub ambient: f32,
    pub hillshade: f32,
    pub body_radius_m: f64,
    pub highlight_cap: Option<RegionCap>,
    pub scalar_range_override: Option<(f32, f32)>,
}

impl SceneUniforms {
    pub fn build(
        camera: &ViewportCamera,
        aspect: f32,
        mesh: &RenderMesh,
        params: &FrameLightingParams,
    ) -> Self {
        let (view_proj, eye) = camera.view_proj_and_eye(aspect);
        let sun = camera.sun_direction(params.sun_azimuth_deg, params.sun_elevation_deg);
        let (smin, smax) = params
            .scalar_range_override
            .unwrap_or((mesh.scalar_min, mesh.scalar_max));
        let span = (smax - smin).abs().max(1.0e-6);

        let (show_ring, ring_w, cap_vec) = match (camera.mode, params.highlight_cap) {
            (ViewMode::Global, Some(cap)) => {
                let ang = (cap.radius_m / params.body_radius_m.max(1.0)).clamp(0.002, 3.10) as f32;
                let dir = cap.unit_dir();
                let zoom_factor = ((camera.global_distance - 1.0) / 1.85).clamp(0.15, 2.0);
                let rw = 0.0055 * zoom_factor;
                (1.0_f32, rw, [dir[0], dir[1], dir[2], ang])
            }
            _ => (0.0_f32, 0.004_f32, [1.0, 0.0, 0.0, 0.1]),
        };

        Self {
            view_proj,
            sun_dir_ambient: [sun[0], sun[1], sun[2], params.ambient.clamp(0.0, 1.0)],
            eye_pos_hillshade: [eye[0], eye[1], eye[2], params.hillshade.clamp(0.0, 1.0)],
            scalar_range: [smin, 1.0 / span, show_ring, ring_w],
            cap_center_angle: cap_vec,
        }
    }
}

/// GPU state and render pipelines for drawing planetary 3D meshes and 3D vector line overlays.
pub struct TerrainGpuRenderer {
    pipeline: wgpu::RenderPipeline,
    line_pipeline: wgpu::RenderPipeline,
    bind_group: wgpu::BindGroup,
    uniform_buf: wgpu::Buffer,
    lut_texture: wgpu::Texture,
    vertex_buf: Option<wgpu::Buffer>,
    index_buf: Option<wgpu::Buffer>,
    index_count: u32,
    uploaded_mesh_rev: u64,
    line_buf: Option<wgpu::Buffer>,
    line_buf_capacity: u64,
    line_vertex_count: u32,
    uploaded_lines_rev: u64,
    uploaded_colormap_idx: usize,
    depth_view: Option<wgpu::TextureView>,
    depth_size: (u32, u32),
}

impl TerrainGpuRenderer {
    pub fn new(
        device: &wgpu::Device,
        queue: &wgpu::Queue,
        target_format: wgpu::TextureFormat,
    ) -> Self {
        let shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("cratermaker_terrain_shader"),
            source: wgpu::ShaderSource::Wgsl(TERRAIN_SHADER_WGSL.into()),
        });

        let bind_group_layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("cratermaker_scene_bgl"),
            entries: &[
                wgpu::BindGroupLayoutEntry {
                    binding: 0,
                    visibility: wgpu::ShaderStages::VERTEX | wgpu::ShaderStages::FRAGMENT,
                    ty: wgpu::BindingType::Buffer {
                        ty: wgpu::BufferBindingType::Uniform,
                        has_dynamic_offset: false,
                        min_binding_size: None,
                    },
                    count: None,
                },
                wgpu::BindGroupLayoutEntry {
                    binding: 1,
                    visibility: wgpu::ShaderStages::FRAGMENT,
                    ty: wgpu::BindingType::Texture {
                        sample_type: wgpu::TextureSampleType::Float { filterable: true },
                        view_dimension: wgpu::TextureViewDimension::D2,
                        multisampled: false,
                    },
                    count: None,
                },
                wgpu::BindGroupLayoutEntry {
                    binding: 2,
                    visibility: wgpu::ShaderStages::FRAGMENT,
                    ty: wgpu::BindingType::Sampler(wgpu::SamplerBindingType::Filtering),
                    count: None,
                },
            ],
        });
        let pipeline_layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("cratermaker_scene_pl"),
            bind_group_layouts: &[&bind_group_layout],
            push_constant_ranges: &[],
        });

        let vertex_buffers = [wgpu::VertexBufferLayout {
            array_stride: std::mem::size_of::<TerrainVertex>() as u64,
            step_mode: wgpu::VertexStepMode::Vertex,
            attributes: &[
                wgpu::VertexAttribute {
                    format: wgpu::VertexFormat::Float32x3,
                    offset: 0,
                    shader_location: 0,
                },
                wgpu::VertexAttribute {
                    format: wgpu::VertexFormat::Float32x3,
                    offset: 12,
                    shader_location: 1,
                },
                wgpu::VertexAttribute {
                    format: wgpu::VertexFormat::Float32x3,
                    offset: 24,
                    shader_location: 2,
                },
                wgpu::VertexAttribute {
                    format: wgpu::VertexFormat::Float32,
                    offset: 36,
                    shader_location: 3,
                },
            ],
        }];

        let pipeline = device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
            label: Some("cratermaker_terrain_pipeline"),
            layout: Some(&pipeline_layout),
            vertex: wgpu::VertexState {
                module: &shader,
                entry_point: Some("vs_main"),
                compilation_options: wgpu::PipelineCompilationOptions::default(),
                buffers: &vertex_buffers,
            },
            primitive: wgpu::PrimitiveState {
                topology: wgpu::PrimitiveTopology::TriangleList,
                front_face: wgpu::FrontFace::Ccw,
                cull_mode: None,
                ..Default::default()
            },
            depth_stencil: Some(wgpu::DepthStencilState {
                format: wgpu::TextureFormat::Depth32Float,
                depth_write_enabled: true,
                depth_compare: wgpu::CompareFunction::LessEqual,
                stencil: wgpu::StencilState::default(),
                bias: wgpu::DepthBiasState::default(),
            }),
            multisample: wgpu::MultisampleState::default(),
            fragment: Some(wgpu::FragmentState {
                module: &shader,
                entry_point: Some("fs_main"),
                compilation_options: wgpu::PipelineCompilationOptions::default(),
                targets: &[Some(wgpu::ColorTargetState {
                    format: target_format,
                    blend: Some(wgpu::BlendState::REPLACE),
                    write_mask: wgpu::ColorWrites::ALL,
                })],
            }),
            multiview: None,
            cache: None,
        });

        let line_buffers = [wgpu::VertexBufferLayout {
            array_stride: std::mem::size_of::<LineVertex>() as u64,
            step_mode: wgpu::VertexStepMode::Vertex,
            attributes: &[
                wgpu::VertexAttribute {
                    format: wgpu::VertexFormat::Float32x3,
                    offset: 0,
                    shader_location: 0,
                },
                wgpu::VertexAttribute {
                    format: wgpu::VertexFormat::Float32x4,
                    offset: 12,
                    shader_location: 1,
                },
            ],
        }];

        let line_pipeline = device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
            label: Some("cratermaker_overlay_line_pipeline"),
            layout: Some(&pipeline_layout),
            vertex: wgpu::VertexState {
                module: &shader,
                entry_point: Some("vs_line"),
                compilation_options: wgpu::PipelineCompilationOptions::default(),
                buffers: &line_buffers,
            },
            primitive: wgpu::PrimitiveState {
                topology: wgpu::PrimitiveTopology::LineList,
                ..Default::default()
            },
            depth_stencil: Some(wgpu::DepthStencilState {
                format: wgpu::TextureFormat::Depth32Float,
                depth_write_enabled: false,
                depth_compare: wgpu::CompareFunction::LessEqual,
                stencil: wgpu::StencilState::default(),
                bias: wgpu::DepthBiasState::default(),
            }),
            multisample: wgpu::MultisampleState::default(),
            fragment: Some(wgpu::FragmentState {
                module: &shader,
                entry_point: Some("fs_line"),
                compilation_options: wgpu::PipelineCompilationOptions::default(),
                targets: &[Some(wgpu::ColorTargetState {
                    format: target_format,
                    blend: Some(wgpu::BlendState::ALPHA_BLENDING),
                    write_mask: wgpu::ColorWrites::ALL,
                })],
            }),
            multiview: None,
            cache: None,
        });

        let uniform_buf = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("terrain_uniform_buffer"),
            size: std::mem::size_of::<SceneUniforms>() as u64,
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });

        let lut_format = if target_format.is_srgb() {
            wgpu::TextureFormat::Rgba8UnormSrgb
        } else {
            wgpu::TextureFormat::Rgba8Unorm
        };
        let lut_texture = device.create_texture(&wgpu::TextureDescriptor {
            label: Some("terrain_colormap_lut"),
            size: wgpu::Extent3d {
                width: 256,
                height: 1,
                depth_or_array_layers: 1,
            },
            mip_level_count: 1,
            sample_count: 1,
            dimension: wgpu::TextureDimension::D2,
            format: lut_format,
            usage: wgpu::TextureUsages::TEXTURE_BINDING | wgpu::TextureUsages::COPY_DST,
            view_formats: &[],
        });
        let lut_view = lut_texture.create_view(&wgpu::TextureViewDescriptor::default());
        let lut_sampler = device.create_sampler(&wgpu::SamplerDescriptor {
            label: Some("terrain_lut_sampler"),
            address_mode_u: wgpu::AddressMode::ClampToEdge,
            address_mode_v: wgpu::AddressMode::ClampToEdge,
            mag_filter: wgpu::FilterMode::Linear,
            min_filter: wgpu::FilterMode::Linear,
            ..Default::default()
        });

        let bind_group = device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("terrain_bind_group"),
            layout: &bind_group_layout,
            entries: &[
                wgpu::BindGroupEntry {
                    binding: 0,
                    resource: uniform_buf.as_entire_binding(),
                },
                wgpu::BindGroupEntry {
                    binding: 1,
                    resource: wgpu::BindingResource::TextureView(&lut_view),
                },
                wgpu::BindGroupEntry {
                    binding: 2,
                    resource: wgpu::BindingResource::Sampler(&lut_sampler),
                },
            ],
        });

        let mut renderer = Self {
            pipeline,
            line_pipeline,
            bind_group,
            uniform_buf,
            lut_texture,
            vertex_buf: None,
            index_buf: None,
            index_count: 0,
            uploaded_mesh_rev: 0,
            line_buf: None,
            line_buf_capacity: 0,
            line_vertex_count: 0,
            uploaded_lines_rev: 0,
            uploaded_colormap_idx: usize::MAX,
            depth_view: None,
            depth_size: (0, 0),
        };
        renderer.upload_lut(queue, Colormap::MatteGrey);
        renderer
    }

    pub fn upload_lut(&mut self, queue: &wgpu::Queue, colormap: Colormap) {
        let idx = colormap.index();
        if self.uploaded_colormap_idx == idx {
            return;
        }
        let lut = colormap.lut_rgba8();
        queue.write_texture(
            wgpu::TexelCopyTextureInfo {
                texture: &self.lut_texture,
                mip_level: 0,
                origin: wgpu::Origin3d::ZERO,
                aspect: wgpu::TextureAspect::All,
            },
            bytemuck::cast_slice(&lut),
            wgpu::TexelCopyBufferLayout {
                offset: 0,
                bytes_per_row: Some(256 * 4),
                rows_per_image: Some(1),
            },
            wgpu::Extent3d {
                width: 256,
                height: 1,
                depth_or_array_layers: 1,
            },
        );
        self.uploaded_colormap_idx = idx;
    }

    #[allow(clippy::too_many_arguments)]
    pub fn prepare_frame(
        &mut self,
        device: &wgpu::Device,
        queue: &wgpu::Queue,
        mesh: &RenderMesh,
        mesh_rev: u64,
        overlay_lines: &[LineVertex],
        lines_rev: u64,
        colormap: Colormap,
        uniforms: &SceneUniforms,
        attachment_size: (u32, u32),
    ) {
        self.upload_lut(queue, colormap);
        queue.write_buffer(&self.uniform_buf, 0, bytemuck::bytes_of(uniforms));

        if self.uploaded_mesh_rev != mesh_rev || self.vertex_buf.is_none() {
            let vbytes: &[u8] = bytemuck::cast_slice(&mesh.vertices);
            let ibytes: &[u8] = bytemuck::cast_slice(&mesh.indices);

            let vbuf = device.create_buffer(&wgpu::BufferDescriptor {
                label: Some("terrain_vertex_buf"),
                size: (vbytes.len() as u64).max(64),
                usage: wgpu::BufferUsages::VERTEX | wgpu::BufferUsages::COPY_DST,
                mapped_at_creation: false,
            });
            if !vbytes.is_empty() {
                queue.write_buffer(&vbuf, 0, vbytes);
            }

            let ibuf = device.create_buffer(&wgpu::BufferDescriptor {
                label: Some("terrain_index_buf"),
                size: (ibytes.len() as u64).max(16),
                usage: wgpu::BufferUsages::INDEX | wgpu::BufferUsages::COPY_DST,
                mapped_at_creation: false,
            });
            if !ibytes.is_empty() {
                queue.write_buffer(&ibuf, 0, ibytes);
            }

            self.vertex_buf = Some(vbuf);
            self.index_buf = Some(ibuf);
            self.index_count = mesh.indices.len() as u32;
            self.uploaded_mesh_rev = mesh_rev;
        }

        if self.uploaded_lines_rev != lines_rev
            || (self.line_buf.is_none() && !overlay_lines.is_empty())
        {
            let lbytes: &[u8] = bytemuck::cast_slice(overlay_lines);
            let needed = (lbytes.len() as u64).max(64);
            if self.line_buf.is_none() || needed > self.line_buf_capacity {
                let cap = needed.next_power_of_two().max(4096);
                let lbuf = device.create_buffer(&wgpu::BufferDescriptor {
                    label: Some("overlay_line_vertex_buf"),
                    size: cap,
                    usage: wgpu::BufferUsages::VERTEX | wgpu::BufferUsages::COPY_DST,
                    mapped_at_creation: false,
                });
                self.line_buf = Some(lbuf);
                self.line_buf_capacity = cap;
            }
            if !lbytes.is_empty()
                && let Some(ref lbuf) = self.line_buf
            {
                queue.write_buffer(lbuf, 0, lbytes);
            }
            self.line_vertex_count = overlay_lines.len() as u32;
            self.uploaded_lines_rev = lines_rev;
        }

        let w_px = attachment_size.0.max(1);
        let h_px = attachment_size.1.max(1);
        if self.depth_size != (w_px, h_px) || self.depth_view.is_none() {
            let depth_tex = device.create_texture(&wgpu::TextureDescriptor {
                label: Some("terrain_depth_texture"),
                size: wgpu::Extent3d {
                    width: w_px,
                    height: h_px,
                    depth_or_array_layers: 1,
                },
                mip_level_count: 1,
                sample_count: 1,
                dimension: wgpu::TextureDimension::D2,
                format: wgpu::TextureFormat::Depth32Float,
                usage: wgpu::TextureUsages::RENDER_ATTACHMENT,
                view_formats: &[],
            });
            self.depth_view = Some(depth_tex.create_view(&wgpu::TextureViewDescriptor::default()));
            self.depth_size = (w_px, h_px);
        }
    }

    pub fn encode_render_pass(
        &self,
        encoder: &mut wgpu::CommandEncoder,
        target_view: &wgpu::TextureView,
        clear_bg: Option<[f64; 4]>,
        viewport_rect: (u32, u32, u32, u32),
    ) {
        let Some(depth_view) = &self.depth_view else {
            return;
        };
        let (vx, vy, vw, vh) = viewport_rect;
        if vw == 0 || vh == 0 {
            return;
        }
        let load_op = match clear_bg {
            Some([r, g, b, a]) => wgpu::LoadOp::Clear(wgpu::Color { r, g, b, a }),
            None => wgpu::LoadOp::Load,
        };
        let mut rpass = encoder.begin_render_pass(&wgpu::RenderPassDescriptor {
            label: Some("terrain_render_pass"),
            color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                view: target_view,
                resolve_target: None,
                ops: wgpu::Operations {
                    load: load_op,
                    store: wgpu::StoreOp::Store,
                },
                depth_slice: None,
            })],
            depth_stencil_attachment: Some(wgpu::RenderPassDepthStencilAttachment {
                view: depth_view,
                depth_ops: Some(wgpu::Operations {
                    load: wgpu::LoadOp::Clear(1.0),
                    store: wgpu::StoreOp::Store,
                }),
                stencil_ops: None,
            }),
            ..Default::default()
        });

        rpass.set_viewport(vx as f32, vy as f32, vw as f32, vh as f32, 0.0, 1.0);
        rpass.set_scissor_rect(vx, vy, vw, vh);

        if self.index_count > 0
            && let (Some(vbuf), Some(ibuf)) = (&self.vertex_buf, &self.index_buf)
        {
            rpass.set_pipeline(&self.pipeline);
            rpass.set_bind_group(0, &self.bind_group, &[]);
            rpass.set_vertex_buffer(0, vbuf.slice(..));
            rpass.set_index_buffer(ibuf.slice(..), wgpu::IndexFormat::Uint32);
            rpass.draw_indexed(0..self.index_count, 0, 0..1);
        }

        if self.line_vertex_count >= 2
            && let Some(ref lbuf) = self.line_buf
        {
            rpass.set_pipeline(&self.line_pipeline);
            rpass.set_bind_group(0, &self.bind_group, &[]);
            rpass.set_vertex_buffer(0, lbuf.slice(..));
            rpass.draw(0..self.line_vertex_count, 0..1);
        }
    }

    /// Headless offscreen render (terrain + vector overlays) to an RGBA8 PNG file.
    pub fn render_headless_png(
        state: &mut ViewerState,
        width: u32,
        height: u32,
        out_path: &Path,
    ) -> Result<(), String> {
        let width = width.max(64);
        let height = height.max(64);

        let instance = wgpu::Instance::default();
        let adapter = pollster::block_on(instance.request_adapter(&wgpu::RequestAdapterOptions {
            power_preference: wgpu::PowerPreference::HighPerformance,
            ..Default::default()
        }))
        .map_err(|e| format!("Failed to request GPU adapter: {e}"))?;

        let (device, queue) =
            pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor::default()))
                .map_err(|e| format!("Failed to request GPU device: {e}"))?;

        let format = wgpu::TextureFormat::Rgba8UnormSrgb;
        let mut renderer = Self::new(&device, &queue, format);

        let color_tex = device.create_texture(&wgpu::TextureDescriptor {
            label: Some("headless_color_tex"),
            size: wgpu::Extent3d {
                width,
                height,
                depth_or_array_layers: 1,
            },
            mip_level_count: 1,
            sample_count: 1,
            dimension: wgpu::TextureDimension::D2,
            format,
            usage: wgpu::TextureUsages::RENDER_ATTACHMENT | wgpu::TextureUsages::COPY_SRC,
            view_formats: &[],
        });
        let color_view = color_tex.create_view(&wgpu::TextureViewDescriptor::default());

        let uniforms = state.build_uniforms(width as f32, height as f32);
        let mesh = state.mesh().clone();
        let lines = state.overlay_lines().clone();
        renderer.prepare_frame(
            &device,
            &queue,
            &mesh,
            state.mesh_revision(),
            &lines,
            state.overlay_revision(),
            state.effective_colormap(),
            &uniforms,
            (width, height),
        );

        let bytes_per_row_unaligned = width * 4;
        let align = wgpu::COPY_BYTES_PER_ROW_ALIGNMENT;
        let padded_bytes_per_row = bytes_per_row_unaligned.div_ceil(align) * align;
        let readback_buf = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("headless_readback_buf"),
            size: (padded_bytes_per_row * height) as u64,
            usage: wgpu::BufferUsages::COPY_DST | wgpu::BufferUsages::MAP_READ,
            mapped_at_creation: false,
        });

        let mut encoder = device.create_command_encoder(&wgpu::CommandEncoderDescriptor {
            label: Some("headless_encoder"),
        });
        renderer.encode_render_pass(
            &mut encoder,
            &color_view,
            Some([0.0, 0.0, 0.0, 1.0]),
            (0, 0, width, height),
        );
        encoder.copy_texture_to_buffer(
            wgpu::TexelCopyTextureInfo {
                texture: &color_tex,
                mip_level: 0,
                origin: wgpu::Origin3d::ZERO,
                aspect: wgpu::TextureAspect::All,
            },
            wgpu::TexelCopyBufferInfo {
                buffer: &readback_buf,
                layout: wgpu::TexelCopyBufferLayout {
                    offset: 0,
                    bytes_per_row: Some(padded_bytes_per_row),
                    rows_per_image: Some(height),
                },
            },
            wgpu::Extent3d {
                width,
                height,
                depth_or_array_layers: 1,
            },
        );
        queue.submit(Some(encoder.finish()));

        let slice = readback_buf.slice(..);
        let (tx, rx) = std::sync::mpsc::channel();
        slice.map_async(wgpu::MapMode::Read, move |res| {
            let _ = tx.send(res);
        });
        let _ = device.poll(wgpu::PollType::wait_indefinitely());
        rx.recv()
            .map_err(|e| format!("GPU readback channel error: {e}"))?
            .map_err(|e| format!("GPU buffer map error: {e}"))?;

        let mapped = slice.get_mapped_range();
        let mut pixels = Vec::with_capacity((width * height * 4) as usize);
        for row in 0..height {
            let start = (row * padded_bytes_per_row) as usize;
            let end = start + (width * 4) as usize;
            pixels.extend_from_slice(&mapped[start..end]);
        }
        drop(mapped);
        readback_buf.unmap();

        crate::save_rgba8_png(out_path, width, height, &pixels)
    }
}
