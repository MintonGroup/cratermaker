//! Unified 3D planetary scene adapter wrapping `cratermaker_core::surface::vtksz`.
//!
//! Supports:
//! 1. Pre-rendered VTK.js `.vtksz` ZIP archives (`docs/_prerendered/.../*.vtksz`).
//! 2. Native Cratermaker `sim_dir` directories (`data/grid.zarr` + `data/surface.zarr`, or
//!    mesh-only `grid.zarr`), with multi-interval Zarr v3 scrubbing and scalar field switching.
//! 3. Built-in pure-Rust multi-interval Moon icosphere demonstration scene.

use crate::camera::{RegionCap, ViewMode};
use cratermaker_core::counting::{
    MeasuredMorphometry, MorphometryCraterInput, MorphometryMeasureOptions,
    measure_single_crater_morphometry_on_grid,
};
use cratermaker_core::simulation::{
    SimCraterRecord, Simulation, SimulationConfig, SurfaceModelKind, TargetConfig,
};
use cratermaker_core::surface::grid::{
    GridTopology, SurfaceGrid, read_grid_region, read_grid_store,
};
use cratermaker_core::surface::kdtree::SphericalKDTree;
use cratermaker_core::surface::storage::SurfaceStore;
use cratermaker_core::surface::vtksz::{
    DEFAULT_BODY_RADIUS_REL_TOL, ExtractedSceneMesh, average_nodes_to_faces,
    build_dual_mesh_from_grid, build_face_kdtree, build_icosphere_grid, build_reference_globe,
    build_synthetic_moon_demo, compute_region_cap_from_faces, compute_tri_unit_centers,
    export_cartesian_positions_m, extract_global_mesh, extract_local_enu_mesh, load_vtksz_scene,
    query_nearest_face, var_data_to_f64,
};
use cratermaker_core::target::infer_body_name_from_radius;
use std::fs;
use std::path::{Path, PathBuf};

const DEFAULT_REF_GLOBE_LEVEL: u32 = 4;
const REF_GLOBE_RADIUS_SCALE: f32 = 0.995;
/// Scalar of the reference globe's vertices, drawn dark grey (`shader.wgsl`).
const REF_GLOBE_SENTINEL_SCALAR: f32 = -1.0e36;
/// Scalar of vertices without data (NaN), drawn neutral grey (`shader.wgsl`). Far below any real
/// value, so a triangle between such a vertex and one with data is grey almost to the latter.
const NO_DATA_SCALAR: f32 = -1.0e32;
const DEFAULT_LOCAL_CAP_RADIUS_FRAC: f64 = 0.18;
const MIN_LOCAL_CAP_RADIUS_M: f64 = 1_000.0;
const MIN_PREVIEW_LOCAL_RADIUS_M: f64 = 100.0;
const PREVIEW_MIN_GRID_LEVEL: usize = 3;
const PREVIEW_MAX_GRID_LEVEL: usize = 5;
const MIN_SENSING_DEPTH_M: f64 = 1.0e-3;

/// Interleaved GPU vertex (`40` bytes, `Pod + Zeroable`).
#[repr(C)]
#[derive(Copy, Clone, Debug, bytemuck::Pod, bytemuck::Zeroable)]
pub struct TerrainVertex {
    /// 3D world-space position (`[x, y, z]`).
    pub position: [f32; 3],
    /// Outward-oriented unit vertex normal (`[nx, ny, nz]`).
    pub normal: [f32; 3],
    /// Unit-sphere direction (`[ux, uy, uz]`) for shader spherical-cap highlighting.
    pub unit_dir: [f32; 3],
    /// Scalar field value mapped through the active colormap LUT.
    pub scalar: f32,
}

/// Extracted GPU-ready mesh and summary telemetry for the active view mode and region.
#[derive(Clone, Debug)]
pub struct RenderMesh {
    /// Interleaved GPU vertices.
    pub vertices: Vec<TerrainVertex>,
    /// Triangle index buffer (`3 * active_faces` indices).
    pub indices: Vec<u32>,
    /// Robust display lower bound (`1%` percentile or minimum) of `scalar`.
    pub scalar_min: f32,
    /// Robust display upper bound (`99%` percentile or maximum) of `scalar`.
    pub scalar_max: f32,
    /// Minimum vertex elevation in meters.
    pub elev_min_m: f64,
    /// Maximum vertex elevation in meters.
    pub elev_max_m: f64,
    /// Mean vertex elevation in meters (`0.0` in `ViewMode::Global`).
    pub mean_elev_m: f64,
    /// Number of active rendered triangles.
    pub active_faces: usize,
}

/// Preset entry discovered for quick selection in the GUI dropdown.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PresetEntry {
    /// Friendly display label shown in the Presets picker.
    pub label: String,
    /// Filesystem path to `.vtksz` or `sim_dir`, or `None` for the built-in Moon demo.
    pub path: Option<PathBuf>,
}

impl std::fmt::Display for PresetEntry {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.label)
    }
}

fn is_hydrated_zip_archive(path: &Path) -> bool {
    use std::io::Read;

    let Ok(mut f) = fs::File::open(path) else {
        return false;
    };
    let mut magic = [0u8; 4];
    if f.read_exact(&mut magic).is_err() {
        return false;
    }
    magic == *b"PK\x03\x04" || magic == *b"PK\x05\x06"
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
                .filter(|p| {
                    p.extension().and_then(|s| s.to_str()) == Some("vtksz")
                        && is_hydrated_zip_archive(p)
                })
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
                    .unwrap_or("simulation");
                presets.push(PresetEntry {
                    label: format!("Simulation: {name}"),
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
    let raw_stem = path.file_stem().and_then(|s| s.to_str()).unwrap_or("scene");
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
            "1.8 Moon Quasi-Monte Carlo Global Simulation".into()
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
    /// Scene title displayed in the window title bar.
    pub title: String,
    /// Optional source path (`.vtksz` file or `sim_dir` folder).
    pub source_path: Option<PathBuf>,
    /// Target planetary body name.
    pub body_name: String,
    /// Target planetary body mean radius in meters.
    pub body_radius_m: f64,
    /// Whether the mesh spans the full planetary sphere (`true`) or a localized patch (`false`).
    pub is_global_coverage: bool,
    /// Optional native local bounding cap (`HiResLocal`, `DataSurface`, or local `.vtksz`).
    pub native_local_cap: Option<RegionCap>,

    /// Saved interval numbers available for scrubbing.
    pub intervals: Vec<i64>,
    /// Index into `intervals` currently loaded.
    pub current_interval_idx: usize,
    /// Optional lookback age in `Ma` for each entry in `intervals`.
    pub time_ma_by_interval: Vec<Option<f64>>,

    /// Available per-face/per-vertex scalar field names.
    pub scalar_names: Vec<String>,
    /// Index into `scalar_names` currently selected.
    pub current_scalar_idx: usize,

    unit_dirs: Vec<[f64; 3]>,
    elevations_m: Vec<f64>,
    scalars: Vec<f32>,
    named_static_scalars: Vec<(String, Vec<f32>)>,
    triangles: Vec<[u32; 3]>,
    tri_centers: Vec<[f32; 3]>,
    face_kdtree: SphericalKDTree,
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

    /// Load a [`PresetEntry`] (`path: None` builds the pure-Rust Moon demo scene).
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

    /// Current geological age/time in `Ma` if recorded in `SurfaceStore`.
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

    /// Recommended initial [`ViewMode`] when opening this scene (`Local` for local patches/surfaces, `Global` otherwise).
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

    /// Extract a GPU-ready [`RenderMesh`] for either [`ViewMode::Global`] or [`ViewMode::Local`].
    pub fn build_render_mesh(
        &self,
        mode: ViewMode,
        region_override: Option<RegionCap>,
        vertical_exag: f32,
    ) -> RenderMesh {
        let exag = vertical_exag.max(0.0) as f64;
        let active_cap = region_override.or(self.native_local_cap);

        match mode {
            ViewMode::Global => {
                let extracted = extract_global_mesh(
                    &self.unit_dirs,
                    &self.elevations_m,
                    &self.scalars,
                    &self.triangles,
                    self.body_radius_m,
                    exag,
                );
                extracted_to_render_mesh(extracted, self.ref_globe.as_ref())
            }
            ViewMode::Local => {
                let cap = active_cap.unwrap_or(RegionCap {
                    lon_deg: 0.0,
                    lat_deg: 0.0,
                    radius_m: (DEFAULT_LOCAL_CAP_RADIUS_FRAC * self.body_radius_m)
                        .max(MIN_LOCAL_CAP_RADIUS_M),
                });
                let keep_all =
                    !self.is_global_coverage && self.native_local_cap.is_some_and(|nc| nc == cap);
                let extracted = extract_local_enu_mesh(
                    &self.unit_dirs,
                    &self.elevations_m,
                    &self.scalars,
                    &self.triangles,
                    &self.tri_centers,
                    cap,
                    self.body_radius_m,
                    exag,
                    keep_all,
                );
                extracted_to_render_mesh(extracted, None)
            }
        }
    }

    /// Parse a VTK.js `.vtksz` ZIP archive into a [`LoadedScene`].
    pub fn load_vtksz(path: &Path) -> Result<Self, String> {
        let poly = load_vtksz_scene(path).map_err(|e| e.to_string())?;
        let ref_globe = if !poly.is_global_coverage {
            build_reference_globe(DEFAULT_REF_GLOBE_LEVEL)
                .ok()
                .map(|(dirs, tris)| ReferenceGlobe { dirs, tris })
        } else {
            None
        };
        let scalar_names: Vec<String> = poly.named_scalars.iter().map(|(k, _)| k.clone()).collect();
        let scalars = poly.named_scalars[0].1.clone();

        Ok(Self {
            title: friendly_vtksz_label(path),
            source_path: Some(path.to_path_buf()),
            body_name: poly.body_name,
            body_radius_m: poly.body_radius_m,
            is_global_coverage: poly.is_global_coverage,
            native_local_cap: poly.native_local_cap,
            intervals: vec![0],
            current_interval_idx: 0,
            time_ma_by_interval: vec![None],
            scalar_names,
            current_scalar_idx: 0,
            unit_dirs: poly.unit_dirs,
            elevations_m: poly.elevations_m,
            scalars,
            named_static_scalars: poly.named_scalars,
            triangles: poly.triangles,
            tri_centers: poly.tri_centers,
            face_kdtree: poly.face_kdtree,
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
        let (body_name, body_radius_m) = detect_sim_dir_target(sim_dir, &topo);

        let grid =
            SurfaceGrid::from_topology(topo.node_lon, topo.node_lat, topo.face_node_connectivity)
                .map_err(|e| format!("Invalid grid topology in {}: {e}", grid_path.display()))?;

        let native_local_cap = match read_grid_region(&grid_path, "local") {
            Ok(Some(region)) if !region.face_indices.is_empty() => compute_region_cap_from_faces(
                &grid,
                region.face_indices.as_slice().unwrap_or(&[]),
                body_radius_m,
            ),
            _ => None,
        };

        let (unit_dirs, triangles) = build_dual_mesh_from_grid(&grid);
        let tri_centers = compute_tri_unit_centers(&unit_dirs, &triangles);
        let face_kdtree = build_face_kdtree(&unit_dirs);

        let mut store_opt = None;
        let mut intervals = vec![0i64];
        let mut time_ma_by_interval = vec![None];
        let mut scalar_names = Vec::new();
        let elevations_m = vec![0.0_f64; grid.n_face];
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
                    if (len == grid.n_face || len == grid.n_node) && !name.starts_with("is_local_")
                    {
                        scalar_names.push(name.clone());
                    }
                }
                if let Some(pos) = scalar_names.iter().position(|s| s == "face_elevation") {
                    scalar_names.swap(0, pos);
                }
                intervals = saved;
                store_opt = Some(Box::new(store));
            }
        }

        if scalar_names.is_empty() {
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
            elevations_m,
            scalars,
            named_static_scalars: Vec::new(),
            triangles,
            tri_centers,
            face_kdtree,
            ref_globe: None,
            backend: SceneBackend::SimStore {
                grid: Box::new(grid),
                store: store_opt,
            },
        };
        if matches!(scene.backend, SceneBackend::SimStore { store: Some(_), .. }) {
            let target_idx = scene.current_interval_idx;
            scene.current_interval_idx = usize::MAX;
            let _ = scene.set_interval_index(target_idx);
        }
        Ok(scene)
    }

    /// Build the multi-interval Moon icosphere demonstration scene via `cratermaker_core`.
    pub fn builtin_demo() -> Self {
        let demo = build_synthetic_moon_demo();
        let last = demo.per_interval_elev_m.len().saturating_sub(1);
        let elevations_m = demo.per_interval_elev_m[last].clone();
        let scalars: Vec<f32> = elevations_m.iter().map(|&e| e as f32).collect();

        Self {
            title: "Built-in Rust Demo: Moon Multi-Interval".to_string(),
            source_path: None,
            body_name: demo.body_name,
            body_radius_m: demo.body_radius_m,
            is_global_coverage: true,
            native_local_cap: None,
            intervals: demo.intervals,
            current_interval_idx: last,
            time_ma_by_interval: demo.time_ma_by_interval,
            scalar_names: vec![
                "face_elevation".to_string(),
                "regolith_thickness".to_string(),
            ],
            current_scalar_idx: 0,
            unit_dirs: demo.unit_dirs,
            elevations_m,
            scalars,
            named_static_scalars: Vec::new(),
            triangles: demo.triangles,
            tri_centers: demo.tri_centers,
            face_kdtree: demo.face_kdtree,
            ref_globe: None,
            backend: SceneBackend::DemoIntervals {
                per_interval_elev_m: demo.per_interval_elev_m,
                per_interval_regolith_m: demo.per_interval_regolith_m,
            },
        }
    }

    /// Build a lightweight unlocked preview globe directly from a [`SimulationConfig`] (no disk writes).
    pub fn from_preview_config(cfg: &SimulationConfig) -> Self {
        let level = cfg
            .surface
            .grid_level
            .clamp(PREVIEW_MIN_GRID_LEVEL, PREVIEW_MAX_GRID_LEVEL);
        let grid = build_icosphere_grid(level).expect("valid preview icosphere grid");
        let (unit_dirs, triangles) = build_dual_mesh_from_grid(&grid);
        let tri_centers = compute_tri_unit_centers(&unit_dirs, &triangles);
        let face_kdtree = build_face_kdtree(&unit_dirs);
        let r0 = cfg.target.radius_m.max(1.0);
        let native_local_cap = match cfg.surface.model {
            SurfaceModelKind::HiResLocal | SurfaceModelKind::DataSurface => Some(RegionCap {
                lon_deg: cfg.surface.local_location.0,
                lat_deg: cfg.surface.local_location.1,
                radius_m: cfg.surface.local_radius.max(MIN_PREVIEW_LOCAL_RADIUS_M),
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
            face_kdtree,
            ref_globe: None,
            backend: SceneBackend::StaticMesh,
        }
    }

    /// Build a [`LoadedScene`] directly from an active pure-Rust [`Simulation`].
    pub fn from_simulation(sim: &Simulation, sensing_depth_m: f64) -> Self {
        let (unit_dirs, triangles) = build_dual_mesh_from_grid(&sim.grid);
        let tri_centers = compute_tri_unit_centers(&unit_dirs, &triangles);
        let face_kdtree = build_face_kdtree(&unit_dirs);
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
            face_kdtree,
            ref_globe: None,
            backend: SceneBackend::StaticMesh,
        };
        scene.sync_from_simulation(sim, sensing_depth_m);
        scene
    }

    /// Synchronize scalar layers, elevations, and timeline intervals from `sim` without rebuilding
    /// mesh connectivity.
    pub fn sync_from_simulation(&mut self, sim: &Simulation, sensing_depth_m: f64) {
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

        let face_elev = sim.face_elevation_slice();
        let regolith = sim.regolith_thickness_slice();
        let face_area_m2 = sim.face_area_m2_slice();

        self.elevations_m.clear();
        self.elevations_m.extend_from_slice(face_elev);

        let mut layers: Vec<(String, Vec<f32>)> = Vec::new();
        layers.push((
            "face_elevation".to_string(),
            face_elev.iter().map(|&v| v as f32).collect(),
        ));
        layers.push((
            "regolith_thickness".to_string(),
            regolith.iter().map(|&v| v as f32).collect(),
        ));
        layers.push((
            "cell_size_m".to_string(),
            face_area_m2
                .iter()
                .map(|&a| a.max(0.0).sqrt() as f32)
                .collect(),
        ));

        for (name, layer) in &sim.data_layers {
            let vals = var_data_to_f64(&layer.data);
            let face_vals = if vals.len() == sim.grid.n_face {
                vals
            } else if vals.len() == sim.grid.n_node {
                average_nodes_to_faces(&sim.grid, &vals)
            } else {
                continue;
            };
            layers.push((name.clone(), face_vals.iter().map(|&v| v as f32).collect()));
        }

        if let Some(ref stack) = sim.composition {
            let d = sensing_depth_m.max(MIN_SENSING_DEPTH_M);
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

    /// Fast intra-interval live elevation update from a background worker snapshot.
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

    /// Query the nearest vertex/face index to `(lon_deg, lat_deg)` in `O(log N)` time via [`SphericalKDTree`].
    pub fn nearest_face_index(&self, lon_deg: f64, lat_deg: f64) -> Option<usize> {
        query_nearest_face(&self.face_kdtree, lon_deg, lat_deg)
    }

    /// Measure morphometric parameters on a read-only `SimStore` scene when no live [`Simulation`] is attached.
    pub fn measure_crater_morphometry(
        &self,
        crater: &SimCraterRecord,
        transition_diameter: f64,
    ) -> Option<Result<MeasuredMorphometry, String>> {
        let SceneBackend::SimStore { ref grid, .. } = self.backend else {
            return None;
        };
        if self.elevations_m.len() != grid.n_face {
            return None;
        }
        let r0 = self.body_radius_m.max(1.0);
        let (lon_deg, lat_deg) = crater.effective_lonlat();
        let seed_face = self.nearest_face_index(lon_deg, lat_deg).unwrap_or(0);
        let (initial, _) = crater.initial_or_nominal_morphometry(transition_diameter);
        let input = MorphometryCraterInput {
            id: (crater.id != 0).then_some(crater.id),
            lon_deg,
            lat_deg,
            initial,
            morphology_type: crater.morphology_type.clone(),
            seed_face: Some(seed_face),
        };
        Some(
            measure_single_crater_morphometry_on_grid(
                &input,
                &MorphometryMeasureOptions::default(),
                seed_face,
                &self.elevations_m,
                r0,
                grid,
                None,
            )
            .map_err(|e| e.to_string()),
        )
    }

    /// Extract world-space 3D positions (`m`), triangles, and named scalar arrays for `.vtp` / `.vtksz` export.
    #[allow(clippy::type_complexity)]
    pub fn export_geometry(&self) -> (Vec<[f64; 3]>, &[[u32; 3]], Vec<(&str, &[f32])>) {
        let positions =
            export_cartesian_positions_m(&self.unit_dirs, &self.elevations_m, self.body_radius_m);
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

fn extracted_to_render_mesh(
    extracted: ExtractedSceneMesh,
    ref_globe: Option<&ReferenceGlobe>,
) -> RenderMesh {
    let n_verts = extracted.positions.len();
    let extra_verts = ref_globe.map_or(0, |g| g.dirs.len());
    let extra_tris = ref_globe.map_or(0, |g| g.tris.len());

    let mut vertices = Vec::with_capacity(n_verts + extra_verts);
    for i in 0..n_verts {
        vertices.push(TerrainVertex {
            position: extracted.positions[i],
            normal: extracted.normals[i],
            unit_dir: extracted.unit_dirs[i],
            scalar: if extracted.scalars[i].is_finite() {
                extracted.scalars[i]
            } else {
                NO_DATA_SCALAR
            },
        });
    }

    let mut indices = extracted.indices;
    if extra_tris > 0 {
        indices.reserve(extra_tris * 3);
    }

    if let Some(globe) = ref_globe {
        let base_idx = vertices.len() as u32;
        for &d in &globe.dirs {
            vertices.push(TerrainVertex {
                position: [
                    d[0] * REF_GLOBE_RADIUS_SCALE,
                    d[1] * REF_GLOBE_RADIUS_SCALE,
                    d[2] * REF_GLOBE_RADIUS_SCALE,
                ],
                normal: d,
                unit_dir: d,
                scalar: REF_GLOBE_SENTINEL_SCALAR,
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
        scalar_min: extracted.scalar_min,
        scalar_max: extracted.scalar_max,
        elev_min_m: extracted.elev_min_m,
        elev_max_m: extracted.elev_max_m,
        mean_elev_m: extracted.mean_elev_m,
        active_faces: extracted.active_faces,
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

fn detect_sim_dir_target(sim_dir: &Path, topo: &GridTopology) -> (String, f64) {
    if let Ok(cfg) = SimulationConfig::from_yaml_file(sim_dir) {
        let r_m = cfg.target.radius_m.max(1.0);
        let name = if !cfg.target.name.trim().is_empty()
            && !cfg.target.name.eq_ignore_ascii_case("custom")
        {
            cfg.target.name
        } else {
            infer_body_name_from_radius(r_m, DEFAULT_BODY_RADIUS_REL_TOL)
                .map(str::to_string)
                .unwrap_or(cfg.target.name)
        };
        return (name, r_m);
    }

    if let Some(r_m) = topo
        .attrs
        .get("target_radius")
        .or_else(|| topo.attrs.get("radius"))
        .and_then(|v| v.as_f64())
        .filter(|&r| r > 0.0 && r.is_finite())
    {
        let name = infer_body_name_from_radius(r_m, DEFAULT_BODY_RADIUS_REL_TOL)
            .map(str::to_string)
            .unwrap_or_else(|| format!("Body (R={:.1} km)", r_m * 1e-3));
        return (name, r_m);
    }

    let default_target = TargetConfig::default();
    (default_target.name, default_target.radius_m)
}
