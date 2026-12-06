//! Unified 3D planetary scene loader and Global / Local ENU mesh builder.
//!
//! Supports:
//! 1. Pre-rendered VTK.js `.vtksz` ZIP archives (`docs/_prerendered/.../*.vtksz`).
//! 2. Native Cratermaker `sim_dir` directories (`data/grid.zarr` + `data/surface.zarr`, or
//!    mesh-only `grid.zarr`), with multi-interval Zarr v3 scrubbing and scalar field switching.
//! 3. Built-in pure-Rust multi-interval Moon icosphere demonstration scene.

use crate::camera::{RegionCap, ViewMode};
use base64::Engine as _;
use cratermaker_components::surface::grid::{
    INT_FILL_VALUE, SurfaceGrid, read_grid_region, read_grid_store,
};
use cratermaker_components::surface::meshgen::build_icosphere_voronoi;
use cratermaker_components::surface::storage::{SurfaceStore, VarData};
use cratermaker_components::target::lookup_target_entry;
use ndarray::{Array1, Array2};
use rayon::prelude::*;
use serde_json::Value;
use std::fs::{self, File};
use std::io::Read;
use std::path::{Path, PathBuf};

/// Interleaved GPU vertex (`40` bytes, `Pod + Zeroable`).
#[repr(C)]
#[derive(Copy, Clone, Debug, bytemuck::Pod, bytemuck::Zeroable)]
pub struct TerrainVertex {
    pub position: [f32; 3],
    pub normal: [f32; 3],
    pub unit_dir: [f32; 3],
    pub scalar: f32,
}

/// Extracted GPU-ready mesh and summary telemetry for the active view mode & region.
#[derive(Clone, Debug)]
pub struct RenderMesh {
    pub vertices: Vec<TerrainVertex>,
    pub indices: Vec<u32>,
    pub scalar_min: f32,
    pub scalar_max: f32,
    pub elev_min_m: f64,
    pub elev_max_m: f64,
    pub mean_elev_m: f64,
    pub active_faces: usize,
}

/// Preset entry discovered for quick selection in the GUI dropdown.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PresetEntry {
    pub label: String,
    pub path: Option<PathBuf>,
}

impl std::fmt::Display for PresetEntry {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.label)
    }
}

/// Discover pre-rendered `.vtksz` gallery scenes, local benchmark `sim_dir`s, and the built-in Rust demo.
pub fn discover_presets() -> Vec<PresetEntry> {
    let mut presets = Vec::new();

    if let Some(repo_root) = find_repo_root() {
        let prerender_dir = repo_root
            .join("docs")
            .join("_prerendered")
            .join("01-simulation_and_visualization")
            .join("images");
        if let Ok(entries) = fs::read_dir(&prerender_dir) {
            let mut vtksz_paths: Vec<PathBuf> = entries
                .flatten()
                .map(|e| e.path())
                .filter(|p| p.extension().and_then(|s| s.to_str()) == Some("vtksz"))
                .collect();
            vtksz_paths.sort();
            for p in vtksz_paths {
                presets.push(PresetEntry {
                    label: friendly_vtksz_label(&p),
                    path: Some(p),
                });
            }
        }
    }

    if let Ok(home) = std::env::var("HOME") {
        let bench_runs = PathBuf::from(home)
            .join(".cache")
            .join("cratermaker-bench")
            .join("runs")
            .join("current");
        if let Ok(entries) = fs::read_dir(&bench_runs) {
            let mut dirs: Vec<PathBuf> = entries
                .flatten()
                .map(|e| e.path())
                .filter(|p| p.is_dir() && resolve_sim_dir_paths(p).is_some())
                .collect();
            dirs.sort();
            for dir in dirs {
                let name = dir
                    .file_name()
                    .and_then(|s| s.to_str())
                    .unwrap_or("sim_dir");
                presets.push(PresetEntry {
                    label: format!("SimDir: {name}"),
                    path: Some(dir),
                });
            }
        }
    }

    presets.push(PresetEntry {
        label: "Built-in Rust Demo: Moon Multi-Interval".to_string(),
        path: None,
    });

    presets
}

fn find_repo_root() -> Option<PathBuf> {
    let candidates = [
        std::env::current_dir().ok(),
        Some(PathBuf::from(env!("CARGO_MANIFEST_DIR"))),
        std::env::current_exe()
            .ok()
            .and_then(|p| p.parent().map(Path::to_path_buf)),
    ];
    for start in candidates.into_iter().flatten() {
        let mut cur: Option<&Path> = Some(start.as_path());
        while let Some(dir) = cur {
            if dir.join("docs").join("_prerendered").is_dir() {
                return Some(dir.to_path_buf());
            }
            cur = dir.parent();
        }
    }
    None
}

fn friendly_vtksz_label(path: &Path) -> String {
    let raw_stem = path
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("scene");
    let stem = raw_stem.strip_prefix("sphx_glr_").unwrap_or(raw_stem);
    match stem.to_ascii_lowercase().as_str() {
        "1.1-visualize_one_crater_001" => "1.1 Visualize One Crater (Moon)".into(),
        "1.2-moon_simulation_pyvista_001" => "1.2 Moon Global Simulation (4.31 Ga)".into(),
        "1.3-mars_simulation_pyvista_001" => "1.3 Mars Local Simulation".into(),
        "1.5-kepler_crater_datasurface_001" => "1.5a Kepler Crater LOLA DEM".into(),
        "1.5-kepler_crater_datasurface_002" => "1.5b Kepler Crater Subregion".into(),
        "1.6-emplace_crater_at_distance_001" => "1.6 Emplace Crater at Distance".into(),
        "1.7-load_phobos_dem_001" => "1.7 Phobos Global Shape DEM".into(),
        "1.8-moon_quasimc_001" | "1.8-moon_simulation_quasimc_001" => {
            "1.8 Moon QuasiMC Global Simulation".into()
        }
        "1.9-paint_with_pds_001" => "1.9 Paint Crater with PDS Thermal".into(),
        _ => stem.replace('_', " "),
    }
}

struct ReferenceGlobe {
    dirs: Vec<[f32; 3]>,
    tris: Vec<[u32; 3]>,
}

enum SceneBackend {
    StaticMesh,
    SimStore {
        grid: Box<SurfaceGrid>,
        store: Option<Box<SurfaceStore>>,
    },
    DemoIntervals {
        per_interval_elev_m: Vec<Vec<f64>>,
        per_interval_regolith_m: Vec<Vec<f32>>,
    },
}

/// Loaded planetary 3D dataset capable of extracting Global or Local ENU meshes on demand.
pub struct LoadedScene {
    pub title: String,
    pub source_path: Option<PathBuf>,
    pub body_name: String,
    pub body_radius_m: f64,
    pub is_global_coverage: bool,
    pub native_local_cap: Option<RegionCap>,

    pub intervals: Vec<i64>,
    pub current_interval_idx: usize,
    pub time_ma_by_interval: Vec<Option<f64>>,

    pub scalar_names: Vec<String>,
    pub current_scalar_idx: usize,

    // Active per-vertex geometric state (`n_verts`)
    unit_dirs: Vec<[f64; 3]>,
    elevations_m: Vec<f64>,
    scalars: Vec<f32>,
    named_static_scalars: Vec<(String, Vec<f32>)>,
    triangles: Vec<[u32; 3]>,
    tri_centers: Vec<[f32; 3]>,

    // Optional cached low-res reference globe for local patches in Global (`superdomain`) view
    ref_globe: Option<ReferenceGlobe>,

    backend: SceneBackend,
}

impl LoadedScene {
    /// Load either a `.vtksz` archive or a Cratermaker `sim_dir` directory (or file inside one).
    pub fn load_path(path: &Path) -> Result<Self, String> {
        if path.is_file() {
            if path.extension().and_then(|s| s.to_str()) == Some("vtksz") {
                return Self::load_vtksz(path);
            }
            if let Some(parent) = path.parent()
                && resolve_sim_dir_paths(parent).is_some()
            {
                return Self::load_sim_dir(parent);
            }
            return Err(format!(
                "Unsupported file '{}': expected a .vtksz archive or Cratermaker simulation directory",
                path.display()
            ));
        }
        if path.is_dir() {
            return Self::load_sim_dir(path);
        }
        Err(format!("Path does not exist: {}", path.display()))
    }

    /// Load a PresetEntry (`path: None` builds the pure-Rust Moon demo scene).
    pub fn load_preset(preset: &PresetEntry) -> Result<Self, String> {
        match &preset.path {
            Some(path) => {
                let mut scene = Self::load_path(path)?;
                scene.title = preset.label.clone();
                Ok(scene)
            }
            None => Ok(Self::builtin_demo()),
        }
    }

    /// Current simulation interval number (if any).
    pub fn current_interval(&self) -> i64 {
        self.intervals
            .get(self.current_interval_idx)
            .copied()
            .unwrap_or(0)
    }

    /// Current geological age/time in Ma if recorded in `SurfaceStore`.
    pub fn current_time_ma(&self) -> Option<f64> {
        self.time_ma_by_interval
            .get(self.current_interval_idx)
            .copied()
            .flatten()
    }

    /// Active scalar variable name.
    pub fn current_scalar_name(&self) -> &str {
        self.scalar_names
            .get(self.current_scalar_idx)
            .map(String::as_str)
            .unwrap_or("elevation")
    }

    /// Recommended initial `ViewMode` when opening this scene (`Local` for local patches/surfaces, `Global` otherwise).
    pub fn default_view_mode(&self) -> ViewMode {
        if self.native_local_cap.is_some() {
            ViewMode::Local
        } else {
            ViewMode::Global
        }
    }

    /// Switch to another saved simulation interval (`0..intervals.len()`) and refresh vertex elevations & scalars.
    pub fn set_interval_index(&mut self, idx: usize) -> Result<(), String> {
        if self.intervals.is_empty() {
            return Ok(());
        }
        let clamped = idx.min(self.intervals.len() - 1);
        if clamped == self.current_interval_idx {
            return Ok(());
        }
        self.current_interval_idx = clamped;
        self.reload_dynamic_state()
    }

    /// Switch active scalar variable (`0..scalar_names.len()`) and refresh vertex scalars.
    pub fn set_scalar_index(&mut self, idx: usize) -> Result<(), String> {
        if self.scalar_names.is_empty() {
            return Ok(());
        }
        let clamped = idx.min(self.scalar_names.len() - 1);
        if clamped == self.current_scalar_idx {
            return Ok(());
        }
        self.current_scalar_idx = clamped;
        self.reload_dynamic_state()
    }

    fn reload_dynamic_state(&mut self) -> Result<(), String> {
        let var_name = self
            .scalar_names
            .get(self.current_scalar_idx)
            .cloned()
            .unwrap_or_default();
        match &self.backend {
            SceneBackend::StaticMesh => {
                if let Some((_, vals)) = self
                    .named_static_scalars
                    .iter()
                    .find(|(k, _)| k == &var_name)
                {
                    self.scalars.clone_from(vals);
                }
                Ok(())
            }
            SceneBackend::DemoIntervals {
                per_interval_elev_m,
                per_interval_regolith_m,
            } => {
                let iv = self.current_interval_idx.min(per_interval_elev_m.len() - 1);
                self.elevations_m.clone_from(&per_interval_elev_m[iv]);
                if var_name == "regolith_thickness" {
                    self.scalars.clone_from(&per_interval_regolith_m[iv]);
                } else {
                    self.scalars = self.elevations_m.iter().map(|&e| e as f32).collect();
                }
                Ok(())
            }
            SceneBackend::SimStore { grid, store } => {
                let Some(store) = store else {
                    return Ok(());
                };
                let iv = self.intervals[self.current_interval_idx];
                let vars = store
                    .load_interval(iv, None, true)
                    .map_err(|e| format!("Failed to load interval {iv}: {e}"))?;

                if let Some(elev_payload) = vars.get("face_elevation") {
                    let fvals = var_data_to_f64(&elev_payload.data);
                    if fvals.len() == grid.n_face {
                        self.elevations_m = fvals;
                    }
                } else if let Some(node_elev) = vars.get("node_elevation") {
                    let nvals = var_data_to_f64(&node_elev.data);
                    if nvals.len() == grid.n_node {
                        self.elevations_m = average_nodes_to_faces(grid, &nvals);
                    }
                }

                if let Some(payload) = vars.get(&var_name) {
                    let vals = var_data_to_f64(&payload.data);
                    if vals.len() == grid.n_face {
                        self.scalars = vals.into_iter().map(|v| v as f32).collect();
                    } else if vals.len() == grid.n_node {
                        self.scalars = average_nodes_to_faces(grid, &vals)
                            .into_iter()
                            .map(|v| v as f32)
                            .collect();
                    }
                }
                Ok(())
            }
        }
    }

    /// Extract a GPU-ready `RenderMesh` for either `ViewMode::Global` or `ViewMode::Local`.
    pub fn build_render_mesh(
        &self,
        mode: ViewMode,
        region_override: Option<RegionCap>,
        vertical_exag: f32,
    ) -> RenderMesh {
        let exag = vertical_exag.max(0.0) as f64;
        let active_cap = region_override.or(self.native_local_cap);

        match mode {
            ViewMode::Global => self.build_global_mesh(exag),
            ViewMode::Local => {
                let cap = active_cap.unwrap_or(RegionCap {
                    lon_deg: 0.0,
                    lat_deg: 0.0,
                    radius_m: (0.18 * self.body_radius_m).max(1_000.0),
                });
                self.build_local_enu_mesh(cap, exag)
            }
        }
    }

    fn build_global_mesh(&self, exag: f64) -> RenderMesh {
        let n_verts = self.unit_dirs.len();
        let r0 = self.body_radius_m.max(1.0);

        let positions: Vec<[f32; 3]> = (0..n_verts)
            .into_par_iter()
            .map(|i| {
                let u = self.unit_dirs[i];
                let scale = ((r0 + exag * self.elevations_m[i]) / r0).max(0.05);
                [
                    (u[0] * scale) as f32,
                    (u[1] * scale) as f32,
                    (u[2] * scale) as f32,
                ]
            })
            .collect();

        let normals = compute_vertex_normals(&positions, &self.triangles, Some(&self.unit_dirs));

        let (smin, smax) = robust_scalar_range(&self.scalars);
        let (emin, emax) = min_max_f64(&self.elevations_m);

        let extra_verts = self.ref_globe.as_ref().map_or(0, |g| g.dirs.len());
        let extra_tris = self.ref_globe.as_ref().map_or(0, |g| g.tris.len());

        let mut vertices = Vec::with_capacity(n_verts + extra_verts);
        for i in 0..n_verts {
            let u = self.unit_dirs[i];
            vertices.push(TerrainVertex {
                position: positions[i],
                normal: normals[i],
                unit_dir: [u[0] as f32, u[1] as f32, u[2] as f32],
                scalar: self.scalars[i],
            });
        }

        let mut indices = Vec::with_capacity((self.triangles.len() + extra_tris) * 3);
        for tri in &self.triangles {
            indices.extend_from_slice(tri);
        }

        // For local-only `.vtksz` patches in Global (`superdomain`) view, append a smooth
        // dark-slate reference globe at radius 0.995 so the user sees the patch on the planet!
        if let Some(globe) = &self.ref_globe {
            let base_idx = vertices.len() as u32;
            for &d in &globe.dirs {
                vertices.push(TerrainVertex {
                    position: [d[0] * 0.995, d[1] * 0.995, d[2] * 0.995],
                    normal: d,
                    unit_dir: d,
                    scalar: -1.0e32,
                });
            }
            for &[a, b, c] in &globe.tris {
                indices.push(base_idx + a);
                indices.push(base_idx + b);
                indices.push(base_idx + c);
            }
        }

        RenderMesh {
            vertices,
            indices,
            scalar_min: smin,
            scalar_max: smax,
            elev_min_m: emin,
            elev_max_m: emax,
            mean_elev_m: 0.0,
            active_faces: self.triangles.len(),
        }
    }

    fn build_local_enu_mesh(&self, cap: RegionCap, exag: f64) -> RenderMesh {
        let r0 = self.body_radius_m.max(1.0);
        let cap_rad = (cap.radius_m / r0).clamp(1.0e-5, std::f64::consts::PI);
        // Include a slight margin (1.03x) so boundary triangles clip cleanly around the cap rim
        let cos_thresh = (cap_rad * 1.03).min(std::f64::consts::PI).cos() as f32;
        let cap_dir_f32 = cap.unit_dir();

        // Filter triangles inside spherical cap (unless this is already a native local `.vtksz`
        // patch and the requested cap matches the native cap, in which case keep all triangles)
        let keep_all = !self.is_global_coverage
            && self
                .native_local_cap
                .is_some_and(|nc| nc == cap);

        let selected_tris: Vec<[u32; 3]> = if keep_all {
            self.triangles.clone()
        } else {
            self.triangles
                .par_iter()
                .zip(self.tri_centers.par_iter())
                .filter_map(|(&tri, &c)| {
                    let dot = c[0] * cap_dir_f32[0] + c[1] * cap_dir_f32[1] + c[2] * cap_dir_f32[2];
                    if dot >= cos_thresh {
                        Some(tri)
                    } else {
                        None
                    }
                })
                .collect()
        };

        // Fallback if cap was tiny and missed every triangle center: pick closest triangle
        let active_tris = if selected_tris.is_empty() && !self.triangles.is_empty() {
            let (best_idx, _) = self
                .tri_centers
                .iter()
                .enumerate()
                .max_by(|(_, a), (_, b)| {
                    let da = a[0] * cap_dir_f32[0] + a[1] * cap_dir_f32[1] + a[2] * cap_dir_f32[2];
                    let db = b[0] * cap_dir_f32[0] + b[1] * cap_dir_f32[1] + b[2] * cap_dir_f32[2];
                    da.total_cmp(&db)
                })
                .unwrap();
            vec![self.triangles[best_idx]]
        } else {
            selected_tris
        };

        // Compact referenced vertices
        let mut remap = vec![u32::MAX; self.unit_dirs.len()];
        let mut orig_verts = Vec::new();
        let mut indices = Vec::with_capacity(active_tris.len() * 3);
        let mut local_tris = Vec::with_capacity(active_tris.len());

        for [a, b, c] in active_tris {
            let mut mapped = [0u32; 3];
            for (slot, old_idx) in [a, b, c].into_iter().enumerate() {
                let old_u = old_idx as usize;
                let new_idx = if remap[old_u] != u32::MAX {
                    remap[old_u]
                } else {
                    let id = orig_verts.len() as u32;
                    remap[old_u] = id;
                    orig_verts.push(old_u);
                    id
                };
                mapped[slot] = new_idx;
            }
            local_tris.push(mapped);
            indices.extend_from_slice(&mapped);
        }

        // Construct exact f64 East-North-Up tangent frame at `(cap.lon_deg, cap.lat_deg)`
        let lon = cap.lon_deg.to_radians();
        let lat = cap.lat_deg.to_radians();
        let (sin_lon, cos_lon) = lon.sin_cos();
        let (sin_lat, cos_lat) = lat.sin_cos();

        let east = [-sin_lon, cos_lon, 0.0];
        let north = [-sin_lat * cos_lon, -sin_lat * sin_lon, cos_lat];
        let up = [cos_lat * cos_lon, cos_lat * sin_lon, sin_lat];

        let mut elev_sum = 0.0_f64;
        let mut emin = f64::INFINITY;
        let mut emax = f64::NEG_INFINITY;
        let mut local_scalars = Vec::with_capacity(orig_verts.len());
        for &old_u in &orig_verts {
            let h = self.elevations_m[old_u];
            elev_sum += h;
            emin = emin.min(h);
            emax = emax.max(h);
            local_scalars.push(self.scalars[old_u]);
        }
        let mean_elev = if orig_verts.is_empty() {
            0.0
        } else {
            elev_sum / orig_verts.len() as f64
        };
        if !emin.is_finite() {
            emin = 0.0;
            emax = 0.0;
        }

        // Normalize horizontal coordinates by `cap_scale_m` so the extracted patch always spans `~[-1, +1]`
        // in GPU world space with full f32 precision regardless of whether the patch is 2 km or 2000 km wide!
        let cap_scale_m = cap.radius_m.max(10.0);

        // Project in f64 into local horizon-flattened ENU coordinates:
        // Horizontal `(east, north)` uses gnomonic/orthographic chord projection in meters divided by `cap_scale_m`,
        // while vertical `z` uses radial elevation `(h_i - mean_elev) * exag / cap_scale_m` so regional terrain
        // sits flat on the horizon (matching Cratermaker's local tangent-plane view) without planetary-curvature sag.
        let positions: Vec<[f32; 3]> = orig_verts
            .par_iter()
            .map(|&old_u| {
                let u = self.unit_dirs[old_u];
                // Surface chord relative to cap center on sphere of radius `r0`
                let dx = (u[0] - up[0]) * r0;
                let dy = (u[1] - up[1]) * r0;
                let dz = (u[2] - up[2]) * r0;
                let x_east = (dx * east[0] + dy * east[1] + dz * east[2]) / cap_scale_m;
                let y_north = (dx * north[0] + dy * north[1] + dz * north[2]) / cap_scale_m;
                let z_up = ((self.elevations_m[old_u] - mean_elev) * exag) / cap_scale_m;
                [x_east as f32, y_north as f32, z_up as f32]
            })
            .collect();

        let normals = compute_vertex_normals(&positions, &local_tris, None);
        let (smin, smax) = robust_scalar_range(&local_scalars);

        let vertices: Vec<TerrainVertex> = (0..orig_verts.len())
            .map(|i| {
                let u = self.unit_dirs[orig_verts[i]];
                TerrainVertex {
                    position: positions[i],
                    normal: normals[i],
                    unit_dir: [u[0] as f32, u[1] as f32, u[2] as f32],
                    scalar: local_scalars[i],
                }
            })
            .collect();

        RenderMesh {
            vertices,
            indices,
            scalar_min: smin,
            scalar_max: smax,
            elev_min_m: emin,
            elev_max_m: emax,
            mean_elev_m: mean_elev,
            active_faces: local_tris.len(),
        }
    }

    /// Parse a VTK.js `.vtksz` ZIP archive into a `LoadedScene`.
    pub fn load_vtksz(path: &Path) -> Result<Self, String> {
        let file =
            File::open(path).map_err(|e| format!("Failed to open {}: {e}", path.display()))?;
        let mut archive = zip::ZipArchive::new(file)
            .map_err(|e| format!("Invalid .vtksz ZIP archive {}: {e}", path.display()))?;

        let mut json_str = String::new();
        archive
            .by_name("index.json")
            .map_err(|e| format!("Missing index.json in {}: {e}", path.display()))?
            .read_to_string(&mut json_str)
            .map_err(|e| format!("Failed reading index.json: {e}"))?;

        let root: Value = serde_json::from_str(&json_str)
            .map_err(|e| format!("Invalid JSON in index.json: {e}"))?;

        let hashes = root
            .get("hashes")
            .and_then(Value::as_object)
            .ok_or_else(|| "Missing 'hashes' dictionary in .vtksz index.json".to_string())?;

        let poly = find_first_polydata(&root)
            .ok_or_else(|| "No vtkPolyData node found in .vtksz scene".to_string())?;

        let pts_hash = poly
            .pointer("/points/hash")
            .and_then(Value::as_str)
            .ok_or_else(|| "Missing points hash in vtkPolyData".to_string())?;
        let pts_f64 = decode_hash_as_f64(hashes, pts_hash)?;
        if pts_f64.len() < 9 || !pts_f64.len().is_multiple_of(3) {
            return Err(format!("Invalid vtkPoints length: {}", pts_f64.len()));
        }
        let n_verts = pts_f64.len() / 3;

        let polys_hash = poly
            .pointer("/polys/hash")
            .and_then(Value::as_str)
            .ok_or_else(|| "Missing polys hash in vtkPolyData".to_string())?;
        let polys_i32 = decode_hash_as_i32(hashes, polys_hash)?;

        // Fan-triangulate VTK cell array `[k, v0, v1, ..., v_{k-1}, ...]`
        let mut triangles = Vec::with_capacity(polys_i32.len() / 4);
        let mut cursor = 0usize;
        while cursor < polys_i32.len() {
            let k = polys_i32[cursor] as isize;
            cursor += 1;
            if k < 3 || cursor + (k as usize) > polys_i32.len() {
                break;
            }
            let k_u = k as usize;
            let v0 = polys_i32[cursor] as u32;
            for j in 1..(k_u - 1) {
                let v1 = polys_i32[cursor + j] as u32;
                let v2 = polys_i32[cursor + j + 1] as u32;
                if (v0 as usize) < n_verts && (v1 as usize) < n_verts && (v2 as usize) < n_verts {
                    triangles.push([v0, v1, v2]);
                }
            }
            cursor += k_u;
        }

        // Convert Cartesian `(x, y, z)` into unit sphere directions + radial distances
        let mut radii = Vec::with_capacity(n_verts);
        let mut unit_dirs = Vec::with_capacity(n_verts);
        let mut sum_dir = [0.0_f64; 3];
        for c in pts_f64.chunks_exact(3) {
            let r = (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt().max(1.0e-9);
            let u = [c[0] / r, c[1] / r, c[2] / r];
            radii.push(r);
            unit_dirs.push(u);
            sum_dir[0] += u[0];
            sum_dir[1] += u[1];
            sum_dir[2] += u[2];
        }

        let mut sorted_r = radii.clone();
        sorted_r.sort_by(f64::total_cmp);
        let median_r = sorted_r[sorted_r.len() / 2];

        // Infer known solar system body name from median radius if close, else report radius
        let body_name = infer_body_name_from_radius(median_r);

        // Decode point-data scalar arrays (`numberOfComponents == 1`, `size == n_verts`)
        let mut named_scalars: Vec<(String, Vec<f32>)> = Vec::new();
        let mut face_elev_f64: Option<Vec<f64>> = None;
        if let Some(fields) = poly.get("fields").and_then(Value::as_array) {
            for field in fields {
                let name = field.get("name").and_then(Value::as_str).unwrap_or("");
                let ncomp = field
                    .get("numberOfComponents")
                    .and_then(Value::as_u64)
                    .unwrap_or(1);
                let hash = field.get("hash").and_then(Value::as_str).unwrap_or("");
                if ncomp == 1
                    && !name.is_empty()
                    && !hash.is_empty()
                    && let Ok(vals) = decode_hash_as_f64(hashes, hash)
                    && vals.len() == n_verts
                {
                    if name == "face_elevation" {
                        face_elev_f64 = Some(vals.clone());
                    }
                    named_scalars.push((
                        name.to_string(),
                        vals.into_iter().map(|v| v as f32).collect(),
                    ));
                }
            }
        }

        let elevations_m: Vec<f64> = if let Some(fe) = face_elev_f64 {
            fe
        } else {
            radii.iter().map(|&r| r - median_r).collect()
        };

        if named_scalars.is_empty() {
            named_scalars.push((
                "radial_relief".to_string(),
                elevations_m.iter().map(|&e| e as f32).collect(),
            ));
        }

        // Detect whether this `.vtksz` covers the full globe or is a local regional patch
        let dir_norm =
            (sum_dir[0] * sum_dir[0] + sum_dir[1] * sum_dir[1] + sum_dir[2] * sum_dir[2]).sqrt();
        let (is_global_coverage, native_local_cap) = if dir_norm > 1.0e-9 {
            let center = [
                sum_dir[0] / dir_norm,
                sum_dir[1] / dir_norm,
                sum_dir[2] / dir_norm,
            ];
            let min_dot = unit_dirs
                .iter()
                .map(|u| u[0] * center[0] + u[1] * center[1] + u[2] * center[2])
                .fold(1.0_f64, f64::min);
            // Angular radius < ~72 degrees (`cos(72°) ≈ 0.309`) => local regional surface
            if min_dot > 0.30 {
                let max_ang = min_dot.clamp(-1.0, 1.0).acos();
                let lat_deg = center[2].clamp(-1.0, 1.0).asin().to_degrees();
                let lon_deg = center[1].atan2(center[0]).to_degrees();
                (
                    false,
                    Some(RegionCap {
                        lon_deg,
                        lat_deg,
                        radius_m: (max_ang * median_r).max(50.0),
                    }),
                )
            } else {
                (true, None)
            }
        } else {
            (true, None)
        };

        let tri_centers = compute_tri_unit_centers(&unit_dirs, &triangles);
        let ref_globe = if !is_global_coverage {
            Some(build_reference_globe(4))
        } else {
            None
        };

        let scalar_names: Vec<String> = named_scalars.iter().map(|(k, _)| k.clone()).collect();
        let scalars = named_scalars[0].1.clone();

        Ok(Self {
            title: friendly_vtksz_label(path),
            source_path: Some(path.to_path_buf()),
            body_name,
            body_radius_m: median_r,
            is_global_coverage,
            native_local_cap,
            intervals: vec![0],
            current_interval_idx: 0,
            time_ma_by_interval: vec![None],
            scalar_names,
            current_scalar_idx: 0,
            unit_dirs,
            elevations_m,
            scalars,
            named_static_scalars: named_scalars,
            triangles,
            tri_centers,
            ref_globe,
            backend: SceneBackend::StaticMesh,
        })
    }

    /// Load a native Cratermaker `sim_dir` containing `data/grid.zarr` (and optional `data/surface.zarr`).
    pub fn load_sim_dir(sim_dir: &Path) -> Result<Self, String> {
        let (grid_path, surf_path_opt) = resolve_sim_dir_paths(sim_dir).ok_or_else(|| {
            format!(
                "No Cratermaker grid.zarr found inside '{}'",
                sim_dir.display()
            )
        })?;

        let topo = read_grid_store(&grid_path)
            .map_err(|e| format!("Failed reading {}: {e}", grid_path.display()))?;
        let grid = SurfaceGrid::from_topology(
            topo.node_lon,
            topo.node_lat,
            topo.face_node_connectivity,
        )
        .map_err(|e| format!("Invalid grid topology in {}: {e}", grid_path.display()))?;

        let (body_name, body_radius_m) = detect_sim_dir_target(sim_dir);

        // Check for a `"local"` region (`HiResLocalSurface` or `DataSurface`)
        let native_local_cap = match read_grid_region(&grid_path, "local") {
            Ok(Some(region)) if !region.face_indices.is_empty() => {
                compute_region_cap_from_faces(&grid, region.face_indices.as_slice().unwrap_or(&[]), body_radius_m)
            }
            _ => None,
        };

        // Build watertight dual Delaunay mesh whose vertices are the `n_face` face centroids
        let (unit_dirs, triangles) = build_dual_mesh_from_grid(&grid);
        let tri_centers = compute_tri_unit_centers(&unit_dirs, &triangles);

        let mut store_opt = None;
        let mut intervals = vec![0i64];
        let mut time_ma_by_interval = vec![None];
        let mut scalar_names = Vec::new();
        let mut elevations_m = vec![0.0_f64; grid.n_face];
        let mut scalars = vec![0.0_f32; grid.n_face];

        if let Some(surf_path) = surf_path_opt {
            let store = SurfaceStore::open_or_create(&surf_path, None, None)
                .map_err(|e| format!("Failed opening {}: {e}", surf_path.display()))?;
            let saved = store.get_saved_interval_numbers();
            if !saved.is_empty() {
                let time_map = store.get_time_variables(None);
                time_ma_by_interval = saved
                    .iter()
                    .map(|iv| time_map.get(iv).and_then(|m| m.get("time").copied()))
                    .collect();
                let last_idx = saved.len() - 1;
                let last_iv = saved[last_idx];
                let vars = store
                    .load_interval(last_iv, None, true)
                    .map_err(|e| format!("Failed loading interval {last_iv}: {e}"))?;

                for (name, payload) in &vars {
                    let len = payload.data.len();
                    if (len == grid.n_face || len == grid.n_node) && !name.starts_with("is_local_") {
                        scalar_names.push(name.clone());
                    }
                }
                // Put `face_elevation` first if present
                if let Some(pos) = scalar_names.iter().position(|s| s == "face_elevation") {
                    scalar_names.swap(0, pos);
                }
                intervals = saved;
                store_opt = Some(Box::new(store));
            }
        }

        if scalar_names.is_empty() {
            // Mesh-only `sim_dir` (e.g., `mesh_icosphere9` or `mesh_hireslocal` before craters):
            // expose effective cell resolution (`sqrt(area)`) in meters so mesh grading is visible!
            scalar_names.push("cell_size_m".to_string());
            scalars = grid
                .face_area
                .iter()
                .map(|&a| (a.max(0.0).sqrt() * body_radius_m) as f32)
                .collect();
        }

        let start_iv_idx = intervals.len().saturating_sub(1);
        let dir_label = sim_dir
            .file_name()
            .and_then(|s| s.to_str())
            .unwrap_or("sim_dir");

        let mut scene = Self {
            title: format!("SimDir: {dir_label}"),
            source_path: Some(sim_dir.to_path_buf()),
            body_name,
            body_radius_m,
            is_global_coverage: true,
            native_local_cap,
            intervals,
            current_interval_idx: start_iv_idx,
            time_ma_by_interval,
            scalar_names,
            current_scalar_idx: 0,
            unit_dirs,
            elevations_m: std::mem::take(&mut elevations_m),
            scalars,
            named_static_scalars: Vec::new(),
            triangles,
            tri_centers,
            ref_globe: None,
            backend: SceneBackend::SimStore {
                grid: Box::new(grid),
                store: store_opt,
            },
        };
        if matches!(scene.backend, SceneBackend::SimStore { store: Some(_), .. }) {
            // Force initial load of `start_iv_idx`
            let target_idx = scene.current_interval_idx;
            scene.current_interval_idx = usize::MAX;
            let _ = scene.set_interval_index(target_idx);
        }
        Ok(scene)
    }

    /// Generate a pure-Rust multi-interval Moon icosphere scene with synthetic impact craters.
    pub fn builtin_demo() -> Self {
        let moon = lookup_target_entry("Moon").expect("Moon in TARGET_CATALOGUE");
        let r0 = moon.radius;
        let mesh = build_icosphere_voronoi(5, INT_FILL_VALUE);
        let fnc = Array2::from_shape_vec((mesh.n_face, 6), mesh.face_node_connectivity)
            .expect("icosphere connectivity shape");
        let grid = SurfaceGrid::from_topology(
            Array1::from(mesh.node_lon),
            Array1::from(mesh.node_lat),
            fnc,
        )
        .expect("valid icosphere grid");

        let (unit_dirs, triangles) = build_dual_mesh_from_grid(&grid);
        let tri_centers = compute_tri_unit_centers(&unit_dirs, &triangles);

        // Deterministic sequence of 24 craters emplaced across 3 intervals
        let craters: [(f64, f64, f64); 24] = [
            (18.0, 14.0, 520e3),
            (-32.0, -18.0, 680e3),
            (65.0, 28.0, 440e3),
            (-85.0, 22.0, 590e3),
            (135.0, -35.0, 740e3),
            (-145.0, 42.0, 500e3),
            (10.0, -48.0, 380e3),
            (44.0, -12.0, 310e3),
            (-12.0, 36.0, 340e3),
            (25.0, 20.0, 190e3),
            (8.0, 8.0, 150e3),
            (-24.0, -10.0, 220e3),
            (95.0, 12.0, 410e3),
            (-60.0, -44.0, 360e3),
            (168.0, 15.0, 460e3),
            (-115.0, -25.0, 330e3),
            (21.0, 16.0, 95e3),
            (14.0, 11.0, 85e3),
            (-30.0, -22.0, 130e3),
            (52.0, 33.0, 165e3),
            (-5.0, -15.0, 260e3),
            (78.0, -28.0, 290e3),
            (-165.0, -12.0, 390e3),
            (32.0, 58.0, 280e3),
        ];

        let mut elev = vec![0.0_f64; grid.n_face];
        let mut regolith = vec![5.0_f32; grid.n_face];
        let mut per_interval_elev_m = Vec::with_capacity(4);
        let mut per_interval_regolith_m = Vec::with_capacity(4);

        per_interval_elev_m.push(elev.clone());
        per_interval_regolith_m.push(regolith.clone());

        for (stage, chunk) in craters.chunks(8).enumerate() {
            for &(lon_deg, lat_deg, diam_m) in chunk {
                let rad_m = 0.5 * diam_m;
                let depth_m = 0.045 * diam_m.powf(0.82);
                let rim_h = 0.22 * depth_m;
                let lon = lon_deg.to_radians();
                let lat = lat_deg.to_radians();
                let c = [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()];
                let max_ang = (3.2 * rad_m / r0).min(std::f64::consts::PI);
                let cos_lim = max_ang.cos();

                for (i, u) in unit_dirs.iter().enumerate() {
                    let dot = (u[0] * c[0] + u[1] * c[1] + u[2] * c[2]).clamp(-1.0, 1.0);
                    if dot < cos_lim {
                        continue;
                    }
                    let dist = dot.acos() * r0;
                    let rn = dist / rad_m;
                    if rn < 1.0 {
                        let bowl = -depth_m * (1.0 - rn * rn) + rim_h * rn.powi(4);
                        // Slight central peak for large complex basins
                        let peak = if diam_m > 300e3 && rn < 0.24 {
                            0.28 * depth_m * (1.0 - (rn / 0.24).powi(2))
                        } else {
                            0.0
                        };
                        elev[i] = 0.35 * elev[i] + bowl + peak;
                        regolith[i] = (regolith[i] * 0.4 + 12.0) as f32;
                    } else if rn < 3.0 {
                        let ejecta = rim_h * rn.powf(-3.0) * (1.0 - ((rn - 1.0) / 2.0).powi(2)).max(0.0);
                        elev[i] += ejecta;
                        regolith[i] += (ejecta.max(0.0) * 0.65) as f32;
                    }
                }
            }
            let _ = stage;
            per_interval_elev_m.push(elev.clone());
            per_interval_regolith_m.push(regolith.clone());
        }

        let last = per_interval_elev_m.len() - 1;
        let elevations_m = per_interval_elev_m[last].clone();
        let scalars: Vec<f32> = elevations_m.iter().map(|&e| e as f32).collect();

        Self {
            title: "Built-in Rust Demo: Moon Multi-Interval".to_string(),
            source_path: None,
            body_name: "Moon".to_string(),
            body_radius_m: r0,
            is_global_coverage: true,
            native_local_cap: None,
            intervals: vec![0, 1, 2, 3],
            current_interval_idx: last,
            time_ma_by_interval: vec![Some(4000.0), Some(3850.0), Some(3200.0), Some(0.0)],
            scalar_names: vec![
                "face_elevation".to_string(),
                "regolith_thickness".to_string(),
            ],
            current_scalar_idx: 0,
            unit_dirs,
            elevations_m,
            scalars,
            named_static_scalars: Vec::new(),
            triangles,
            tri_centers,
            ref_globe: None,
            backend: SceneBackend::DemoIntervals {
                per_interval_elev_m,
                per_interval_regolith_m,
            },
        }
    }
}

fn resolve_sim_dir_paths(dir: &Path) -> Option<(PathBuf, Option<PathBuf>)> {
    let candidates = [
        (
            dir.join("data").join("grid.zarr"),
            dir.join("data").join("surface.zarr"),
        ),
        (
            dir.join("surface").join("grid.zarr"),
            dir.join("surface").join("surface.zarr"),
        ),
        (dir.join("grid.zarr"), dir.join("surface.zarr")),
    ];
    for (grid_p, surf_p) in candidates {
        if grid_p.join("zarr.json").exists() {
            let surf_opt = surf_p
                .join("cratermaker_index.json")
                .exists()
                .then_some(surf_p);
            return Some((grid_p, surf_opt));
        }
    }
    None
}

fn detect_sim_dir_target(sim_dir: &Path) -> (String, f64) {
    let yaml_path = sim_dir.join("cratermaker.yaml");
    if let Ok(text) = fs::read_to_string(&yaml_path) {
        for line in text.lines() {
            let trimmed = line.trim();
            if let Some(rest) = trimmed.strip_prefix("name:") {
                let candidate = rest.trim().trim_matches('"').trim_matches('\'');
                if let Some(entry) = lookup_target_entry(candidate) {
                    return (entry.name.to_string(), entry.radius);
                }
            }
            if let Some(rest) = trimmed.strip_prefix("target:") {
                let candidate = rest.trim().trim_matches('"').trim_matches('\'');
                if let Some(entry) = lookup_target_entry(candidate) {
                    return (entry.name.to_string(), entry.radius);
                }
            }
        }
    }
    let moon = lookup_target_entry("Moon").expect("Moon in TARGET_CATALOGUE");
    (moon.name.to_string(), moon.radius)
}

fn infer_body_name_from_radius(r_m: f64) -> String {
    let candidates = ["Moon", "Mars", "Mercury", "Venus", "Earth", "Phobos", "Ceres", "Vesta", "Europa", "Callisto", "Ganymede", "Titan", "Pluto"];
    for name in candidates {
        if let Some(entry) = lookup_target_entry(name) {
            let rel = (r_m - entry.radius).abs() / entry.radius;
            if rel < 0.08 {
                return entry.name.to_string();
            }
        }
    }
    format!("Body (R={:.1} km)", r_m * 1e-3)
}

fn compute_region_cap_from_faces(
    grid: &SurfaceGrid,
    face_indices: &[i64],
    body_radius_m: f64,
) -> Option<RegionCap> {
    let mut sum = [0.0_f64; 3];
    let mut count = 0usize;
    for &fi in face_indices {
        if let Ok(u) = usize::try_from(fi)
            && u < grid.n_face
        {
            sum[0] += grid.face_x[u];
            sum[1] += grid.face_y[u];
            sum[2] += grid.face_z[u];
            count += 1;
        }
    }
    if count == 0 {
        return None;
    }
    let norm = (sum[0] * sum[0] + sum[1] * sum[1] + sum[2] * sum[2]).sqrt();
    if norm < 1.0e-12 {
        return None;
    }
    let center = [sum[0] / norm, sum[1] / norm, sum[2] / norm];
    let mut min_dot = 1.0_f64;
    for &fi in face_indices {
        if let Ok(u) = usize::try_from(fi)
            && u < grid.n_face
        {
            let d = grid.face_x[u] * center[0]
                + grid.face_y[u] * center[1]
                + grid.face_z[u] * center[2];
            min_dot = min_dot.min(d);
        }
    }
    let ang_rad = min_dot.clamp(-1.0, 1.0).acos();
    let lat_deg = center[2].clamp(-1.0, 1.0).asin().to_degrees();
    let lon_deg = center[1].atan2(center[0]).to_degrees();
    Some(RegionCap {
        lon_deg,
        lat_deg,
        radius_m: (ang_rad * body_radius_m).max(50.0),
    })
}

/// Build the dual Delaunay triangulation of a `SurfaceGrid` where vertices are the `n_face` face
/// centroids and each Voronoi node connects its incident faces in outward counter-clockwise order.
fn build_dual_mesh_from_grid(grid: &SurfaceGrid) -> (Vec<[f64; 3]>, Vec<[u32; 3]>) {
    let unit_dirs: Vec<[f64; 3]> = (0..grid.n_face)
        .map(|f| [grid.face_x[f], grid.face_y[f], grid.face_z[f]])
        .collect();

    let mut triangles = Vec::with_capacity(grid.n_node);
    let mut incident: Vec<usize> = Vec::with_capacity(grid.n_max_node_faces);

    for node in 0..grid.n_node {
        incident.clear();
        for &f in grid.node_face_connectivity.row(node) {
            if f != INT_FILL_VALUE && f >= 0 && (f as usize) < grid.n_face {
                incident.push(f as usize);
            }
        }
        if incident.len() < 3 {
            continue;
        }
        let n_dir = [grid.node_x[node], grid.node_y[node], grid.node_z[node]];
        if incident.len() == 3 {
            let (f0, mut f1, mut f2) = (incident[0], incident[1], incident[2]);
            let a = unit_dirs[f0];
            let b = unit_dirs[f1];
            let c = unit_dirs[f2];
            let ab = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
            let ac = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
            let cross = [
                ab[1] * ac[2] - ab[2] * ac[1],
                ab[2] * ac[0] - ab[0] * ac[2],
                ab[0] * ac[1] - ab[1] * ac[0],
            ];
            if cross[0] * n_dir[0] + cross[1] * n_dir[1] + cross[2] * n_dir[2] < 0.0 {
                std::mem::swap(&mut f1, &mut f2);
            }
            triangles.push([f0 as u32, f1 as u32, f2 as u32]);
        } else {
            // Sort >= 4 incident faces CCW in tangent plane of `n_dir`
            let ref_ax = if n_dir[2].abs() < 0.9 {
                [0.0, 0.0, 1.0]
            } else {
                [1.0, 0.0, 0.0]
            };
            let mut e1 = [
                ref_ax[1] * n_dir[2] - ref_ax[2] * n_dir[1],
                ref_ax[2] * n_dir[0] - ref_ax[0] * n_dir[2],
                ref_ax[0] * n_dir[1] - ref_ax[1] * n_dir[0],
            ];
            let inv = (e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2])
                .sqrt()
                .max(1e-30)
                .recip();
            e1[0] *= inv;
            e1[1] *= inv;
            e1[2] *= inv;
            let e2 = [
                n_dir[1] * e1[2] - n_dir[2] * e1[1],
                n_dir[2] * e1[0] - n_dir[0] * e1[2],
                n_dir[0] * e1[1] - n_dir[1] * e1[0],
            ];
            incident.sort_by(|&fa, &fb| {
                let pa = unit_dirs[fa];
                let pb = unit_dirs[fb];
                let ang_a = (pa[0] * e2[0] + pa[1] * e2[1] + pa[2] * e2[2])
                    .atan2(pa[0] * e1[0] + pa[1] * e1[1] + pa[2] * e1[2]);
                let ang_b = (pb[0] * e2[0] + pb[1] * e2[1] + pb[2] * e2[2])
                    .atan2(pb[0] * e1[0] + pb[1] * e1[1] + pb[2] * e1[2]);
                ang_a.total_cmp(&ang_b)
            });
            let f0 = incident[0] as u32;
            for j in 1..(incident.len() - 1) {
                triangles.push([f0, incident[j] as u32, incident[j + 1] as u32]);
            }
        }
    }

    (unit_dirs, triangles)
}

fn build_reference_globe(level: u32) -> ReferenceGlobe {
    let m = build_icosphere_voronoi(level as usize, INT_FILL_VALUE);
    let fnc = Array2::from_shape_vec((m.n_face, 6), m.face_node_connectivity)
        .expect("ref globe connectivity");
    let grid = SurfaceGrid::from_topology(
        Array1::from(m.node_lon),
        Array1::from(m.node_lat),
        fnc,
    )
    .expect("ref globe topology");
    let (dirs, tris) = build_dual_mesh_from_grid(&grid);
    let dirs_f32 = dirs
        .into_iter()
        .map(|d| [d[0] as f32, d[1] as f32, d[2] as f32])
        .collect();
    ReferenceGlobe {
        dirs: dirs_f32,
        tris,
    }
}

fn compute_tri_unit_centers(unit_dirs: &[[f64; 3]], triangles: &[[u32; 3]]) -> Vec<[f32; 3]> {
    triangles
        .par_iter()
        .map(|&[a, b, c]| {
            let ua = unit_dirs[a as usize];
            let ub = unit_dirs[b as usize];
            let uc = unit_dirs[c as usize];
            let sx = ua[0] + ub[0] + uc[0];
            let sy = ua[1] + ub[1] + uc[1];
            let sz = ua[2] + ub[2] + uc[2];
            let inv = (sx * sx + sy * sy + sz * sz).sqrt().max(1e-20).recip();
            [(sx * inv) as f32, (sy * inv) as f32, (sz * inv) as f32]
        })
        .collect()
}

fn compute_vertex_normals(
    positions: &[[f32; 3]],
    triangles: &[[u32; 3]],
    outward_refs: Option<&[[f64; 3]]>,
) -> Vec<[f32; 3]> {
    let mut accum = vec![[0.0_f32; 3]; positions.len()];
    for &[ia, ib, ic] in triangles {
        let a = positions[ia as usize];
        let b = positions[ib as usize];
        let c = positions[ic as usize];
        let ab = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        let ac = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
        let mut n = [
            ab[1] * ac[2] - ab[2] * ac[1],
            ab[2] * ac[0] - ab[0] * ac[2],
            ab[0] * ac[1] - ab[1] * ac[0],
        ];
        // Orient face normal outward (`+Z` in Local ENU, `unit_dir` on Global sphere)
        let orient_dot = if let Some(refs) = outward_refs {
            let r = refs[ia as usize];
            n[0] * (r[0] as f32) + n[1] * (r[1] as f32) + n[2] * (r[2] as f32)
        } else {
            n[2]
        };
        if orient_dot < 0.0 {
            n = [-n[0], -n[1], -n[2]];
        }
        for idx in [ia as usize, ib as usize, ic as usize] {
            accum[idx][0] += n[0];
            accum[idx][1] += n[1];
            accum[idx][2] += n[2];
        }
    }

    accum
        .into_par_iter()
        .map(|n| {
            let len2 = n[0] * n[0] + n[1] * n[1] + n[2] * n[2];
            if len2 > 1.0e-24 {
                let inv = len2.sqrt().recip();
                [n[0] * inv, n[1] * inv, n[2] * inv]
            } else {
                [0.0, 0.0, 1.0]
            }
        })
        .collect()
}

fn robust_scalar_range(vals: &[f32]) -> (f32, f32) {
    let mut finite: Vec<f32> = vals.iter().copied().filter(|v| v.is_finite()).collect();
    if finite.is_empty() {
        return (-1.0, 1.0);
    }
    finite.sort_unstable_by(f32::total_cmp);
    // Use 1%..99% percentile if enough samples to avoid extreme single-vertex spikes washing out contrast,
    // falling back to exact min..max when constant.
    let n = finite.len();
    let (mut lo, mut hi) = if n >= 200 {
        (finite[n / 100], finite[(n * 99) / 100])
    } else {
        (finite[0], finite[n - 1])
    };
    if (hi - lo).abs() < 1.0e-6 {
        lo = finite[0];
        hi = finite[n - 1];
    }
    if (hi - lo).abs() < 1.0e-6 {
        lo -= 1.0;
        hi += 1.0;
    }
    (lo, hi)
}

fn min_max_f64(vals: &[f64]) -> (f64, f64) {
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for &v in vals {
        if v.is_finite() {
            lo = lo.min(v);
            hi = hi.max(v);
        }
    }
    if !lo.is_finite() {
        (0.0, 0.0)
    } else {
        (lo, hi)
    }
}

fn var_data_to_f64(data: &VarData) -> Vec<f64> {
    match data {
        VarData::F64(v) => v.clone(),
        VarData::F32(v) => v.iter().map(|&x| x as f64).collect(),
        VarData::I64(v) => v.iter().map(|&x| x as f64).collect(),
        VarData::U64(v) => v.iter().map(|&x| x as f64).collect(),
        VarData::I32(v) => v.iter().map(|&x| x as f64).collect(),
        VarData::U32(v) => v.iter().map(|&x| x as f64).collect(),
        VarData::Bool(v) => v.iter().map(|&x| x as f64).collect(),
    }
}

fn average_nodes_to_faces(grid: &SurfaceGrid, node_vals: &[f64]) -> Vec<f64> {
    (0..grid.n_face)
        .map(|f| {
            let mut sum = 0.0;
            let mut cnt = 0usize;
            for &ni in grid.face_node_connectivity.row(f) {
                if ni != INT_FILL_VALUE && ni >= 0 && (ni as usize) < node_vals.len() {
                    sum += node_vals[ni as usize];
                    cnt += 1;
                }
            }
            if cnt > 0 { sum / cnt as f64 } else { 0.0 }
        })
        .collect()
}

fn find_first_polydata(node: &Value) -> Option<&Value> {
    match node {
        Value::Object(map) => {
            if map.get("type").and_then(Value::as_str) == Some("vtkPolyData")
                && let Some(props) = map.get("properties")
                && props.is_object()
            {
                return Some(props);
            }
            for v in map.values() {
                if let Some(found) = find_first_polydata(v) {
                    return Some(found);
                }
            }
            None
        }
        Value::Array(arr) => {
            for v in arr {
                if let Some(found) = find_first_polydata(v) {
                    return Some(found);
                }
            }
            None
        }
        _ => None,
    }
}

fn decode_hash_bytes(
    hashes: &serde_json::Map<String, Value>,
    hash: &str,
) -> Result<(String, Vec<u8>), String> {
    let entry = hashes
        .get(hash)
        .and_then(Value::as_object)
        .ok_or_else(|| format!("Hash '{hash}' missing in .vtksz archive"))?;
    let dtype = entry
        .get("type")
        .and_then(Value::as_str)
        .unwrap_or("")
        .to_string();
    let b64 = entry
        .get("content")
        .and_then(Value::as_str)
        .ok_or_else(|| format!("Hash '{hash}' missing base64 content"))?;
    let raw = base64::engine::general_purpose::STANDARD
        .decode(b64.trim())
        .map_err(|e| format!("Base64 decode error for hash '{hash}': {e}"))?;
    Ok((dtype, raw))
}

fn decode_hash_as_f64(
    hashes: &serde_json::Map<String, Value>,
    hash: &str,
) -> Result<Vec<f64>, String> {
    let (dtype, raw) = decode_hash_bytes(hashes, hash)?;
    match dtype.as_str() {
        "Float64Array" => Ok(raw
            .chunks_exact(8)
            .map(|b| f64::from_le_bytes(b.try_into().unwrap()))
            .collect()),
        "Float32Array" => Ok(raw
            .chunks_exact(4)
            .map(|b| f32::from_le_bytes(b.try_into().unwrap()) as f64)
            .collect()),
        "Int32Array" => Ok(raw
            .chunks_exact(4)
            .map(|b| i32::from_le_bytes(b.try_into().unwrap()) as f64)
            .collect()),
        "Uint8Array" => Ok(raw.into_iter().map(|b| b as f64).collect()),
        other => Err(format!("Unsupported numeric array type '{other}'")),
    }
}

fn decode_hash_as_i32(
    hashes: &serde_json::Map<String, Value>,
    hash: &str,
) -> Result<Vec<i32>, String> {
    let (dtype, raw) = decode_hash_bytes(hashes, hash)?;
    match dtype.as_str() {
        "Int32Array" | "Uint32Array" => Ok(raw
            .chunks_exact(4)
            .map(|b| i32::from_le_bytes(b.try_into().unwrap()))
            .collect()),
        "Int64Array" => Ok(raw
            .chunks_exact(8)
            .map(|b| i64::from_le_bytes(b.try_into().unwrap()) as i32)
            .collect()),
        other => Err(format!("Unsupported index array type '{other}'")),
    }
}

impl LoadedScene {
    /// Build a lightweight unlocked preview globe directly from a `SimulationConfig` (no disk writes).
    pub fn from_preview_config(cfg: &cratermaker_components::simulation::SimulationConfig) -> Self {
        let level = cfg.surface.grid_level.clamp(3, 5);
        let mesh = build_icosphere_voronoi(level, INT_FILL_VALUE);
        let fnc = Array2::from_shape_vec((mesh.n_face, 6), mesh.face_node_connectivity)
            .expect("icosphere shape");
        let grid = SurfaceGrid::from_topology(
            Array1::from_vec(mesh.node_lon),
            Array1::from_vec(mesh.node_lat),
            fnc,
        )
        .expect("icosphere topology");
        let (unit_dirs, triangles) = build_dual_mesh_from_grid(&grid);
        let tri_centers = compute_tri_unit_centers(&unit_dirs, &triangles);
        let r0 = cfg.target.radius_m.max(1.0);
        let native_local_cap = match cfg.surface.model {
            cratermaker_components::simulation::SurfaceModelKind::HiResLocal
            | cratermaker_components::simulation::SurfaceModelKind::DataSurface => Some(RegionCap {
                lon_deg: cfg.surface.local_location.0,
                lat_deg: cfg.surface.local_location.1,
                radius_m: cfg.surface.local_radius.max(100.0),
            }),
            _ => None,
        };
        let cell_sizes: Vec<f32> = grid
            .face_area
            .iter()
            .map(|&sr| (sr.max(0.0).sqrt() * r0) as f32)
            .collect();
        Self {
            title: format!("Setup Preview: {}", cfg.target.name),
            source_path: None,
            body_name: cfg.target.name.clone(),
            body_radius_m: r0,
            is_global_coverage: true,
            native_local_cap,
            intervals: vec![0],
            current_interval_idx: 0,
            time_ma_by_interval: vec![Some(cfg.time_ma)],
            scalar_names: vec!["face_elevation".to_string(), "cell_size_m".to_string()],
            current_scalar_idx: 0,
            unit_dirs,
            elevations_m: vec![0.0; grid.n_face],
            scalars: vec![0.0; grid.n_face],
            named_static_scalars: vec![
                ("face_elevation".to_string(), vec![0.0; grid.n_face]),
                ("cell_size_m".to_string(), cell_sizes),
            ],
            triangles,
            tri_centers,
            ref_globe: None,
            backend: SceneBackend::StaticMesh,
        }
    }

    /// Build a `LoadedScene` directly from an active pure-Rust [`Simulation`](cratermaker_components::simulation::Simulation).
    pub fn from_simulation(
        sim: &cratermaker_components::simulation::Simulation,
        sensing_depth_m: f64,
    ) -> Self {
        let (unit_dirs, triangles) = build_dual_mesh_from_grid(&sim.grid);
        let tri_centers = compute_tri_unit_centers(&unit_dirs, &triangles);
        let r0 = sim.config.target.radius_m.max(1.0);
        let native_local_cap = sim.local_region.as_ref().and_then(|reg| {
            compute_region_cap_from_faces(&sim.grid, reg.face_indices.as_slice().unwrap_or(&[]), r0)
        });
        let mut scene = Self {
            title: format!(
                "{} ({})",
                sim.config.target.name,
                sim.config
                    .sim_dir
                    .file_name()
                    .and_then(|s| s.to_str())
                    .unwrap_or("sim_dir")
            ),
            source_path: Some(sim.config.sim_dir.clone()),
            body_name: sim.config.target.name.clone(),
            body_radius_m: r0,
            is_global_coverage: true,
            native_local_cap,
            intervals: vec![0],
            current_interval_idx: 0,
            time_ma_by_interval: vec![Some(sim.config.time_ma)],
            scalar_names: Vec::new(),
            current_scalar_idx: 0,
            unit_dirs,
            elevations_m: vec![0.0; sim.grid.n_face],
            scalars: vec![0.0; sim.grid.n_face],
            named_static_scalars: Vec::new(),
            triangles,
            tri_centers,
            ref_globe: None,
            backend: SceneBackend::StaticMesh,
        };
        scene.sync_from_simulation(sim, sensing_depth_m);
        scene
    }

    /// Synchronize scalar layers, elevations, and timeline intervals from `sim` without rebuilding
    /// mesh connectivity (fast O(N) update after interval scrub, crater emplacement, or deposit).
    pub fn sync_from_simulation(
        &mut self,
        sim: &cratermaker_components::simulation::Simulation,
        sensing_depth_m: f64,
    ) {
        if self.unit_dirs.len() != sim.grid.n_face {
            *self = Self::from_simulation(sim, sensing_depth_m);
            return;
        }
        let prev_scalar_name = self.current_scalar_name().to_string();
        self.body_name = sim.config.target.name.clone();
        self.body_radius_m = sim.config.target.radius_m.max(1.0);
        self.source_path = Some(sim.config.sim_dir.clone());
        self.title = format!(
            "{} ({})",
            sim.config.target.name,
            sim.config
                .sim_dir
                .file_name()
                .and_then(|s| s.to_str())
                .unwrap_or("sim_dir")
        );

        let saved = sim.saved_intervals();
        let tv_map = sim.surface_store.get_time_variables(None);
        self.time_ma_by_interval = saved
            .iter()
            .map(|iv| tv_map.get(iv).and_then(|m| m.get("time").copied()))
            .collect();
        self.current_interval_idx = saved
            .iter()
            .position(|&iv| iv == sim.config.interval)
            .unwrap_or_else(|| saved.len().saturating_sub(1));
        self.intervals = saved;

        self.elevations_m.clear();
        self.elevations_m
            .extend(sim.face_elevation.iter().copied());

        let mut layers: Vec<(String, Vec<f32>)> = Vec::new();
        layers.push((
            "face_elevation".to_string(),
            sim.face_elevation.iter().map(|&v| v as f32).collect(),
        ));
        layers.push((
            "regolith_thickness".to_string(),
            sim.regolith_thickness.iter().map(|&v| v as f32).collect(),
        ));
        layers.push((
            "cell_size_m".to_string(),
            sim.face_area_m2
                .iter()
                .map(|&a| a.max(0.0).sqrt() as f32)
                .collect(),
        ));

        if let Some(ref stack) = sim.composition {
            let d = sensing_depth_m.max(1e-3);
            if let Ok(alb) = stack.surface_albedo(d, None) {
                layers.push((
                    "surface_albedo".to_string(),
                    alb.iter().map(|&v| v as f32).collect(),
                ));
            }
            for mat in &stack.materials {
                if let Ok(frac) = stack.surface_fraction(&mat.name, d, None) {
                    layers.push((
                        format!("material:{}", mat.name),
                        frac.iter().map(|&v| v as f32).collect(),
                    ));
                }
            }
        }

        self.scalar_names = layers.iter().map(|(k, _)| k.clone()).collect();
        self.current_scalar_idx = self
            .scalar_names
            .iter()
            .position(|k| k == &prev_scalar_name)
            .unwrap_or(0);
        self.scalars = layers[self.current_scalar_idx].1.clone();
        self.named_static_scalars = layers;
    }

    /// Fast intra-interval live elevation update from background worker snapshot.
    pub fn update_live_elevations(&mut self, face_elev: &[f64]) {
        if face_elev.len() == self.elevations_m.len() {
            self.elevations_m.copy_from_slice(face_elev);
            if self.current_scalar_name() == "face_elevation" {
                for (dst, &src) in self.scalars.iter_mut().zip(face_elev.iter()) {
                    *dst = src as f32;
                }
            }
        }
    }

    /// Return face elevation (`m`) at vertex/face index `idx` (`0.0` if out of bounds).
    pub fn elevation_at_face(&self, idx: usize) -> f64 {
        self.elevations_m.get(idx).copied().unwrap_or(0.0)
    }

    /// Active scalar value at vertex/face index `idx` (`0.0` if out of bounds).
    pub fn scalar_at_face(&self, idx: usize) -> f32 {
        self.scalars.get(idx).copied().unwrap_or(0.0)
    }

    /// Number of vertices/faces in the loaded scene.
    pub fn n_vertices(&self) -> usize {
        self.unit_dirs.len()
    }

    /// Find the nearest vertex/face index to `(lon_deg, lat_deg)` on the sphere.
    pub fn nearest_face_index(&self, lon_deg: f64, lat_deg: f64) -> Option<usize> {
        if self.unit_dirs.is_empty() {
            return None;
        }
        let lon = lon_deg.to_radians();
        let lat = lat_deg.to_radians();
        let (slat, clat) = lat.sin_cos();
        let (slon, clon) = lon.sin_cos();
        let q = [clat * clon, clat * slon, slat];
        let mut best_i = 0usize;
        let mut best_dot = f64::NEG_INFINITY;
        for (i, d) in self.unit_dirs.iter().enumerate() {
            let dot = d[0] * q[0] + d[1] * q[1] + d[2] * q[2];
            if dot > best_dot {
                best_dot = dot;
                best_i = i;
            }
        }
        Some(best_i)
    }

    /// Extract world-space 3D positions (`m`), triangles, and named scalar arrays for `.vtp` / `.vtksz` export.
    #[allow(clippy::type_complexity)]
    pub fn export_geometry(&self) -> (Vec<[f64; 3]>, &[[u32; 3]], Vec<(&str, &[f32])>) {
        let r0 = self.body_radius_m.max(1.0);
        let positions: Vec<[f64; 3]> = self
            .unit_dirs
            .iter()
            .zip(self.elevations_m.iter())
            .map(|(u, &z)| {
                let r = (r0 + z).max(1.0);
                [u[0] * r, u[1] * r, u[2] * r]
            })
            .collect();
        let mut scalars: Vec<(&str, &[f32])> = Vec::new();
        if !self.named_static_scalars.is_empty() {
            for (k, v) in &self.named_static_scalars {
                scalars.push((k.as_str(), v.as_slice()));
            }
        } else {
            scalars.push((self.current_scalar_name(), self.scalars.as_slice()));
        }
        (positions, self.triangles.as_slice(), scalars)
    }
}
