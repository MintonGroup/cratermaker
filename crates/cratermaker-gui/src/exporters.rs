//! Phase 3 scientific, GIS, VTK, and standalone Python+Matplotlib script exporters.

use crate::camera::RegionCap;
use crate::canvases::{BoreholeViewData, CsfdPlotMode, CsfdStats};
use crate::scene::LoadedScene;
use base64::Engine as _;
use cratermaker_components::gis::{
    ExportCraterRecord, export_craters_csv, export_craters_ogr, export_craters_parquet,
    export_craters_scc, export_local_geotiff_dem, export_mesh_vtp, geodesic_ellipse_lonlat,
};
use cratermaker_components::simulation::{
    RegionShape, RunScheduleSpec, SimCraterRecord, Simulation, SimulationConfig,
    spherical_cap_area_m2, spherical_polygon_area_m2,
};
use serde_json::json;
use std::f64::consts::PI;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use zip::write::SimpleFileOptions;

/// Crater catalog & GIS vector export formats (`Right Sidebar -> Exports`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CraterExportFormat {
    Csv,
    Parquet,
    Scc,
    GeoJson,
    Gpkg,
    Shapefile,
}

impl CraterExportFormat {
    pub fn extension(self) -> &'static str {
        match self {
            Self::Csv => "csv",
            Self::Parquet => "parquet",
            Self::Scc => "scc",
            Self::GeoJson => "geojson",
            Self::Gpkg => "gpkg",
            Self::Shapefile => "shp",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Self::Csv => "CSV Catalog",
            Self::Parquet => "Apache Parquet",
            Self::Scc => "Craterstats (.scc)",
            Self::GeoJson => "GeoJSON Polygons",
            Self::Gpkg => "GeoPackage (.gpkg)",
            Self::Shapefile => "ESRI Shapefile (.shp)",
        }
    }
}

/// Surface raster & 3D mesh export formats (`Right Sidebar -> Exports`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SurfaceExportFormat {
    GeoTiffDem,
    Vtp,
    Vtksz,
}

impl SurfaceExportFormat {
    pub fn extension(self) -> &'static str {
        match self {
            Self::GeoTiffDem => "tif",
            Self::Vtp => "vtp",
            Self::Vtksz => "vtksz",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Self::GeoTiffDem => "Projected GeoTIFF DEM (.tif)",
            Self::Vtp => "VTK PolyData (.vtp)",
            Self::Vtksz => "VTK.js Scene (.vtksz)",
        }
    }
}

/// Filter `craters` to `shape` and write to `out_path` in `format`. Returns number of exported craters.
#[allow(clippy::too_many_arguments)]
pub fn export_filtered_craters(
    out_path: &Path,
    format: CraterExportFormat,
    craters: &[SimCraterRecord],
    use_measured: bool,
    shape: &RegionShape,
    local_cap: Option<RegionCap>,
    body_name: &str,
    body_radius_m: f64,
) -> Result<usize, String> {
    let r0 = body_radius_m.max(1.0);
    let effective_shape = match (shape, local_cap) {
        (RegionShape::LocalRegion, Some(cap)) => RegionShape::SphericalCap {
            lon_deg: cap.lon_deg,
            lat_deg: cap.lat_deg,
            radius_m: cap.radius_m,
        },
        _ => shape.clone(),
    };

    let records: Vec<ExportCraterRecord> = craters
        .iter()
        .filter(|c| {
            let (lon, lat) = c.effective_lonlat();
            effective_shape.contains_lonlat(lon, lat, r0)
        })
        .map(|c| c.to_export_record(use_measured))
        .collect();

    match format {
        CraterExportFormat::Csv => {
            export_craters_csv(out_path, &records).map_err(|e| e.to_string())?;
        }
        CraterExportFormat::Parquet => {
            export_craters_parquet(out_path, &records).map_err(|e| e.to_string())?;
        }
        CraterExportFormat::Scc => {
            let (boundary_opt, area_m2) = match &effective_shape {
                RegionShape::SphericalCap {
                    lon_deg,
                    lat_deg,
                    radius_m,
                } => {
                    let (lons, lats) = geodesic_ellipse_lonlat(
                        *lon_deg, *lat_deg, *radius_m, *radius_m, 0.0, r0, 65,
                    );
                    let ring: Vec<(f64, f64)> = lons.into_iter().zip(lats).collect();
                    (Some(ring), spherical_cap_area_m2(*radius_m, r0))
                }
                RegionShape::SphericalPolygon { vertices_lonlat } => {
                    let mut ring = vertices_lonlat.clone();
                    if let Some(&first) = ring.first()
                        && ring.last() != Some(&first)
                    {
                        ring.push(first);
                    }
                    (Some(ring), spherical_polygon_area_m2(vertices_lonlat, r0))
                }
                _ => (None, 4.0 * PI * r0 * r0),
            };
            export_craters_scc(
                out_path,
                body_name,
                r0,
                boundary_opt.as_deref(),
                area_m2,
                &records,
            )
            .map_err(|e| e.to_string())?;
        }
        CraterExportFormat::GeoJson => {
            export_craters_ogr(out_path, "GeoJSON", "craters", body_name, r0, &records, 48)
                .map_err(|e| e.to_string())?;
        }
        CraterExportFormat::Gpkg => {
            export_craters_ogr(out_path, "GPKG", "craters", body_name, r0, &records, 48)
                .map_err(|e| e.to_string())?;
        }
        CraterExportFormat::Shapefile => {
            export_craters_ogr(
                out_path,
                "ESRI Shapefile",
                "craters",
                body_name,
                r0,
                &records,
                48,
            )
            .map_err(|e| e.to_string())?;
        }
    }
    Ok(records.len())
}

/// Export surface elevation / mesh data in `format` (`GeoTIFF DEM`, `.vtp`, or `.vtksz`).
pub fn export_surface_data(
    out_path: &Path,
    format: SurfaceExportFormat,
    scene: &LoadedScene,
    sim: Option<&Simulation>,
    focus_cap: RegionCap,
) -> Result<String, String> {
    match format {
        SurfaceExportFormat::GeoTiffDem => {
            let Some(sim) = sim else {
                return Err(
                    "GeoTIFF DEM export requires an active Simulation or opened sim_dir".into(),
                );
            };
            let min_pix = sim
                .face_area_m2
                .iter()
                .copied()
                .fold(f64::INFINITY, f64::min)
                .sqrt()
                .max(1.0);
            let default_pix = ((2.0 * focus_cap.radius_m) / 512.0).max(0.5 * min_pix);
            export_local_geotiff_dem(
                out_path,
                &sim.grid,
                sim.face_elevation.as_slice().unwrap_or(&[]),
                &sim.config.target.name,
                sim.config.target.radius_m,
                focus_cap.lon_deg,
                focus_cap.lat_deg,
                focus_cap.radius_m,
                default_pix,
            )
            .map_err(|e| e.to_string())?;
            Ok(format!(
                "Exported AEQD GeoTIFF DEM (pix={default_pix:.1} m) -> {}",
                out_path.display()
            ))
        }
        SurfaceExportFormat::Vtp => {
            let (positions, tris, scalars) = scene.export_geometry();
            export_mesh_vtp(out_path, &positions, tris, &scalars).map_err(|e| e.to_string())?;
            Ok(format!(
                "Exported VTK PolyData ({} pts, {} tris) -> {}",
                positions.len(),
                tris.len(),
                out_path.display()
            ))
        }
        SurfaceExportFormat::Vtksz => {
            export_scene_vtksz(out_path, scene)?;
            Ok(format!("Exported VTK.js scene -> {}", out_path.display()))
        }
    }
}

/// Write a self-contained `.vtksz` ZIP archive readable by both `cratermaker-gui` and ParaView Glance.
fn export_scene_vtksz(out_path: &Path, scene: &LoadedScene) -> Result<(), String> {
    if let Some(parent) = out_path.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent).map_err(|e| e.to_string())?;
    }
    let (positions, tris, scalars) = scene.export_geometry();

    let mut pts_bytes = Vec::with_capacity(positions.len() * 12);
    for &[x, y, z] in &positions {
        pts_bytes.extend_from_slice(&(x as f32).to_le_bytes());
        pts_bytes.extend_from_slice(&(y as f32).to_le_bytes());
        pts_bytes.extend_from_slice(&(z as f32).to_le_bytes());
    }

    let mut polys_bytes = Vec::with_capacity(tris.len() * 16);
    for &[a, b, c] in tris {
        polys_bytes.extend_from_slice(&3_i32.to_le_bytes());
        polys_bytes.extend_from_slice(&(a as i32).to_le_bytes());
        polys_bytes.extend_from_slice(&(b as i32).to_le_bytes());
        polys_bytes.extend_from_slice(&(c as i32).to_le_bytes());
    }

    let b64 = base64::engine::general_purpose::STANDARD;
    let mut hashes = serde_json::Map::new();
    hashes.insert(
        "pts_0".to_string(),
        json!({
            "type": "Float32Array",
            "content": b64.encode(&pts_bytes),
        }),
    );
    hashes.insert(
        "polys_0".to_string(),
        json!({
            "type": "Int32Array",
            "content": b64.encode(&polys_bytes),
        }),
    );

    let mut point_arrays = Vec::new();
    for (idx, &(name, vals)) in scalars.iter().enumerate() {
        let hkey = format!("sc_{idx}");
        let mut sbytes = Vec::with_capacity(vals.len() * 4);
        for &v in vals {
            sbytes.extend_from_slice(&v.to_le_bytes());
        }
        hashes.insert(
            hkey.clone(),
            json!({
                "type": "Float32Array",
                "content": b64.encode(&sbytes),
            }),
        );
        point_arrays.push(json!({
            "data": {
                "vtkClass": "vtkDataArray",
                "name": name,
                "numberOfComponents": 1,
                "size": vals.len(),
                "dataType": "Float32Array",
                "values": hkey,
            }
        }));
    }

    let root = json!({
        "version": 1.0,
        "cratermaker_body": scene.body_name,
        "cratermaker_radius_m": scene.body_radius_m,
        "hashes": hashes,
        "scene": [{
            "type": "vtkPolyData",
            "properties": {
                "points": {
                    "vtkClass": "vtkPoints",
                    "numberOfComponents": 3,
                    "size": positions.len() * 3,
                    "dataType": "Float32Array",
                    "values": "pts_0",
                },
                "polys": {
                    "vtkClass": "vtkCellArray",
                    "size": tris.len() * 4,
                    "dataType": "Int32Array",
                    "values": "polys_0",
                },
                "pointData": {
                    "vtkClass": "vtkDataSetAttributes",
                    "activeScalars": 0,
                    "arrays": point_arrays,
                }
            }
        }]
    });

    let file = File::create(out_path).map_err(|e| e.to_string())?;
    let mut zip = zip::ZipWriter::new(BufWriter::new(file));
    let opts = SimpleFileOptions::default().compression_method(zip::CompressionMethod::Deflated);
    zip.start_file("index.json", opts)
        .map_err(|e| e.to_string())?;
    let json_bytes = serde_json::to_vec(&root).map_err(|e| e.to_string())?;
    zip.write_all(&json_bytes).map_err(|e| e.to_string())?;
    zip.finish().map_err(|e| e.to_string())?;
    Ok(())
}

/// Write a standalone Python + Matplotlib CSFD / R-plot script and companion CSV (`<stem>_csfd.csv`).
pub fn export_csfd_matplotlib_bundle(
    out_py_path: &Path,
    stats: &CsfdStats,
) -> Result<(PathBuf, PathBuf), String> {
    if let Some(parent) = out_py_path.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent).map_err(|e| e.to_string())?;
    }
    let stem = out_py_path
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("plot_csfd");
    let csv_name = format!("{stem}_data.csv");
    let csv_path = out_py_path.with_file_name(&csv_name);

    {
        let mut w = BufWriter::new(File::create(&csv_path).map_err(|e| e.to_string())?);
        writeln!(w, "diameter_km,value,lower_1sigma,upper_1sigma").map_err(|e| e.to_string())?;
        for pt in &stats.points {
            writeln!(
                w,
                "{:.8e},{:.8e},{:.8e},{:.8e}",
                pt.d_km, pt.y, pt.y_lo, pt.y_hi
            )
            .map_err(|e| e.to_string())?;
        }
        w.flush().map_err(|e| e.to_string())?;
    }

    let ylabel = match stats.mode {
        CsfdPlotMode::Cumulative => "Cumulative Crater Density N(>D) [km$^{-2}$]",
        CsfdPlotMode::RPlot => "Relative Density R(D)",
    };
    let script = format!(
        "#!/usr/bin/env python3\n\
         \"\"\"Standalone Matplotlib CSFD / R-plot generated by cratermaker-gui.\"\"\"\n\
         import csv\n\
         from pathlib import Path\n\
         import matplotlib.pyplot as plt\n\n\
         here = Path(__file__).resolve().parent\n\
         data_csv = here / \"{csv_name}\"\n\
         d_km, y, y_lo, y_hi = [], [], [], []\n\
         with data_csv.open() as fh:\n\
         \x20   for row in csv.DictReader(fh):\n\
         \x20       d_km.append(float(row[\"diameter_km\"]))\n\
         \x20       y.append(float(row[\"value\"]))\n\
         \x20       y_lo.append(float(row[\"lower_1sigma\"]))\n\
         \x20       y_hi.append(float(row[\"upper_1sigma\"]))\n\n\
         fig, ax = plt.subplots(figsize=(6.2, 5.0), dpi=180)\n\
         if d_km:\n\
         \x20   err_low = [max(0.0, v - lo) for v, lo in zip(y, y_lo)]\n\
         \x20   err_high = [max(0.0, hi - v) for v, hi in zip(y, y_hi)]\n\
         \x20   ax.errorbar(d_km, y, yerr=[err_low, err_high], fmt=\"o-\", capsize=2.5, lw=1.3, ms=4.5)\n\
         ax.set_xscale(\"log\")\n\
         ax.set_yscale(\"log\")\n\
         ax.set_xlabel(\"Crater Diameter D [km]\")\n\
         ax.set_ylabel(r\"{ylabel}\")\n\
         ax.set_title(\"{region} (Area = {area:.2e} km$^2$, n = {cnt})\")\n\
         ax.grid(True, which=\"both\", ls=\"--\", alpha=0.35)\n\
         fig.tight_layout()\n\
         out_pdf = here / \"{stem}.pdf\"\n\
         fig.savefig(out_pdf)\n\
         print(f\"Saved {{out_pdf}}\")\n",
        region = stats.region_label,
        area = stats.area_km2,
        cnt = stats.crater_count,
    );
    fs::write(out_py_path, script).map_err(|e| e.to_string())?;
    Ok((out_py_path.to_path_buf(), csv_path))
}

/// Write a standalone Python + Matplotlib 1D borehole stratigraphy script and companion CSV.
pub fn export_borehole_matplotlib_bundle(
    out_py_path: &Path,
    borehole: &BoreholeViewData,
) -> Result<(PathBuf, PathBuf), String> {
    if let Some(parent) = out_py_path.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent).map_err(|e| e.to_string())?;
    }
    let stem = out_py_path
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("plot_borehole");
    let csv_name = format!("{stem}_layers.csv");
    let csv_path = out_py_path.with_file_name(&csv_name);

    {
        let mut w = BufWriter::new(File::create(&csv_path).map_err(|e| e.to_string())?);
        writeln!(
            w,
            "material,depth_top_m,depth_bottom_m,thickness_m,fragmented,r,g,b"
        )
        .map_err(|e| e.to_string())?;
        for l in &borehole.layers_top_down {
            writeln!(
                w,
                "\"{}\",{:.4},{:.4},{:.4},{:.3},{:.3},{:.3},{:.3}",
                l.material_name,
                l.depth_top_m,
                l.depth_bottom_m,
                l.thickness_m,
                l.fragmented,
                l.color_rgb[0],
                l.color_rgb[1],
                l.color_rgb[2]
            )
            .map_err(|e| e.to_string())?;
        }
        w.flush().map_err(|e| e.to_string())?;
    }

    let script = format!(
        "#!/usr/bin/env python3\n\
         \"\"\"Standalone Matplotlib 1D borehole column generated by cratermaker-gui.\"\"\"\n\
         import csv\n\
         from pathlib import Path\n\
         import matplotlib.pyplot as plt\n\
         from matplotlib.patches import Rectangle\n\n\
         here = Path(__file__).resolve().parent\n\
         layers = list(csv.DictReader((here / \"{csv_name}\").open()))\n\
         fig, ax = plt.subplots(figsize=(3.8, 6.2), dpi=180)\n\
         max_d = 0.0\n\
         for row in layers:\n\
         \x20   top = float(row[\"depth_top_m\"])\n\
         \x20   th = float(row[\"thickness_m\"])\n\
         \x20   rgb = (float(row[\"r\"]), float(row[\"g\"]), float(row[\"b\"]))\n\
         \x20   hatch = \"..\" if float(row[\"fragmented\"]) >= 0.5 else None\n\
         \x20   ax.add_patch(Rectangle((0.0, top), 1.0, th, facecolor=rgb, edgecolor=\"#222\", hatch=hatch))\n\
         \x20   ax.text(1.06, top + 0.5 * th, f\"{{row['material']}} ({{th:.1f}} m)\", va=\"center\", fontsize=8)\n\
         \x20   max_d = max(max_d, top + th)\n\
         base_h = max(2.0, 0.15 * max(max_d, 10.0))\n\
         ax.add_patch(Rectangle((0.0, max_d), 1.0, base_h, facecolor=({br:.3}, {bg:.3}, {bb:.3}), edgecolor=\"#222\"))\n\
         ax.text(1.06, max_d + 0.5 * base_h, \"{bname} (basement)\", va=\"center\", fontsize=8)\n\
         ax.set_xlim(0.0, 2.8)\n\
         ax.set_ylim(max_d + base_h, 0.0)\n\
         ax.set_xticks([])\n\
         ax.set_ylabel(\"Depth below surface [m]\")\n\
         ax.set_title(\"Face #{fidx} ({lon:+.2}°, {lat:+.2}°)\")\n\
         for sp in (\"top\", \"right\", \"bottom\"):\n\
         \x20   ax.spines[sp].set_visible(False)\n\
         fig.tight_layout()\n\
         out_pdf = here / \"{stem}.pdf\"\n\
         fig.savefig(out_pdf)\n\
         print(f\"Saved {{out_pdf}}\")\n",
        br = borehole.basement_color_rgb[0],
        bg = borehole.basement_color_rgb[1],
        bb = borehole.basement_color_rgb[2],
        bname = borehole.basement_name,
        fidx = borehole.face_idx,
        lon = borehole.lon_deg,
        lat = borehole.lat_deg,
    );
    fs::write(out_py_path, script).map_err(|e| e.to_string())?;
    Ok((out_py_path.to_path_buf(), csv_path))
}

/// Export standalone `cratermaker.yaml` + `run_simulation.py` reproducibility files into `out_dir`.
pub fn export_repro_scripts(
    out_dir: &Path,
    config: &SimulationConfig,
    schedule: &RunScheduleSpec,
) -> Result<(PathBuf, PathBuf), String> {
    fs::create_dir_all(out_dir).map_err(|e| e.to_string())?;
    let mut cfg = config.clone();
    cfg.sim_dir = PathBuf::from(".");
    let yaml_path = cfg.save_yaml_file(out_dir).map_err(|e| e.to_string())?;
    let py_path = out_dir.join("run_simulation.py");
    let run_stmt = match schedule.mode {
        cratermaker_components::simulation::RunScheduleMode::Time => format!(
            "sim.run(time_start={}, time_end={}, ninterval={})",
            schedule.time_start_ma, schedule.time_end_ma, schedule.ninterval
        ),
        cratermaker_components::simulation::RunScheduleMode::NumberDensity => format!(
            "sim.run(N_D=({}, {}, {}), ninterval={})",
            schedule.d_ref_m,
            schedule.n_start_per_1e6km2,
            schedule.n_end_per_1e6km2,
            schedule.ninterval
        ),
    };
    let py_code = format!(
        "#!/usr/bin/env python3\n\
         from pathlib import Path\n\
         from cratermaker import Simulation\n\n\
         here = Path(__file__).resolve().parent\n\
         sim = Simulation.from_config(here / \"cratermaker.yaml\", simdir=here)\n\
         {run_stmt}\n"
    );
    fs::write(&py_path, py_code).map_err(|e| e.to_string())?;
    Ok((yaml_path, py_path))
}
