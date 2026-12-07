//! Planetary GIS raster & vector I/O powered by `georust/gdal`, plus Craterstats `.scc`,
//! CSV, and VTK XML PolyData (`.vtp`) scientific exporters.
//!
//! Provides:
//! - Planetary spherical geographic and local Azimuthal Equidistant WKT2 spatial references.
//! - Multi-tile raster warping, mosaicking, nodata filling, and bilinear sampling onto
//!   spherical `(lon, lat)` meshes (`DataSurface` and `DataComposer` PDS raster painting).
//! - Projected local GeoTIFF DEM export (`GTiff`, Float32, DEFLATE + Predictor=3) for GIS clients.
//! - OGR vector crater rim polygon export (`GeoJSON`, `GPKG`, `ESRI Shapefile`).
//! - Craterstats / OpenCraterTools `.scc`, `.csv`, `.parquet`, and `.vtp` mesh/ring exports.

use crate::storage_common::DEFAULT_ZSTD_LEVEL;
pub use crate::surface::geodesy::geodesic_ellipse_lonlat;
use crate::surface::geodesy::{compute_one_distance, point_distance_bearing_proj};
use crate::surface::grid::SurfaceGrid;
use crate::surface::kdtree::SphericalKDTree;
use crate::{CratermakerError, Result};
use gdal::raster::{Buffer, GdalDataType, RasterCreationOptions};
use gdal::spatial_ref::{AxisMappingStrategy, CoordTransform, SpatialRef};
use gdal::vector::{
    Feature, Geometry, LayerAccess, LayerOptions, OGRFieldType, OGRwkbGeometryType,
};
use gdal::{Dataset, DriverManager};
use rayon::prelude::*;
use std::borrow::Cow;
use std::f64::consts::{PI, SQRT_2};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;

/// Exact degree-to-radian conversion factor embedded in planetary WKT2 `ANGLEUNIT["degree", ...]`.
const RADIANS_PER_DEGREE_WKT: f64 = PI / 180.0;

/// Planetary spherical Geographic CRS WKT2 string (`Lon` East, `Lat` North in degrees).
pub fn planetary_geographic_wkt(body_name: &str, radius_m: f64) -> String {
    format!(
        "GEOGCS[\"GCS_{body_name}_global\",\
         DATUM[\"D_{body_name}\",\
             ELLIPSOID[\"{body_name}\",{radius_m:.6},0,\
                 LENGTHUNIT[\"metre\",1]]],\
         PRIMEM[\"Reference_Meridian\",0,\
             ANGLEUNIT[\"degree\",{RADIANS_PER_DEGREE_WKT:.16}]],\
         CS[ellipsoidal,2],\
             AXIS[\"geodetic longitude (Lon)\",east,ORDER[1],\
                 ANGLEUNIT[\"degree\",{RADIANS_PER_DEGREE_WKT:.16}]],\
             AXIS[\"geodetic latitude (Lat)\",north,ORDER[2],\
                 ANGLEUNIT[\"degree\",{RADIANS_PER_DEGREE_WKT:.16}]],\
         REMARK[\"Created by Cratermaker\"]]"
    )
}

/// Planetary local Azimuthal Equidistant (`AEQD`) WKT2 string centered at `(lon0_deg, lat0_deg)` in meters.
pub fn planetary_local_aeqd_wkt(
    body_name: &str,
    radius_m: f64,
    lon0_deg: f64,
    lat0_deg: f64,
) -> String {
    format!(
        "PROJCRS[\"Proj_{body_name}_region_location_{lon0_deg}_{lat0_deg}_Azimuthal_Equidistant\",\
         BASEGEOGCRS[\"GCS_{body_name}_global\",\
             DATUM[\"D_{body_name}\",\
                 ELLIPSOID[\"{body_name}\",{radius_m:.6},0,\
                     LENGTHUNIT[\"metre\",1]]],\
             PRIMEM[\"Reference_Meridian\",0,\
                 ANGLEUNIT[\"degree\",{RADIANS_PER_DEGREE_WKT:.16}]]],\
         CONVERSION[\"Sphere_Azimuthal_Equidistant\",\
             METHOD[\"Azimuthal Equidistant\",ID[\"EPSG\",1125]],\
             PARAMETER[\"Latitude of natural origin\",{lat0_deg},\
                 ANGLEUNIT[\"degree\",{RADIANS_PER_DEGREE_WKT:.16}],ID[\"EPSG\",8801]],\
             PARAMETER[\"Longitude of natural origin\",{lon0_deg},\
                 ANGLEUNIT[\"degree\",{RADIANS_PER_DEGREE_WKT:.16}],ID[\"EPSG\",8802]],\
             PARAMETER[\"False easting\",0,LENGTHUNIT[\"metre\",1],ID[\"EPSG\",8806]],\
             PARAMETER[\"False northing\",0,LENGTHUNIT[\"metre\",1],ID[\"EPSG\",8807]]],\
         CS[Cartesian,2],\
             AXIS[\"(E)\",east,ORDER[1],LENGTHUNIT[\"metre\",1]],\
             AXIS[\"(N)\",north,ORDER[2],LENGTHUNIT[\"metre\",1]],\
         REMARK[\"Created by Cratermaker\"]]"
    )
}

/// Build a [`SpatialRef`] with traditional `(X = Lon/East, Y = Lat/North)` GIS axis order.
pub fn spatial_ref_from_wkt(wkt: &str) -> Result<SpatialRef> {
    let mut srs = SpatialRef::from_wkt(wkt)?;
    srs.set_axis_mapping_strategy(AxisMappingStrategy::TraditionalGisOrder);
    Ok(srs)
}

/// The name GDAL opens for a raster `source`: a local path, or a URL. `http(s)://` and `ftp://` URLs
/// are read through GDAL's `/vsicurl/` network reader, which fetches only the byte ranges a read
/// needs, as rasterio does for URLs. Other names (including ones that already name a GDAL virtual
/// file system, such as `/vsicurl/...`) are passed through unchanged.
pub fn gdal_dataset_name(source: &str) -> String {
    let s = source.trim();
    let lower = s.to_ascii_lowercase();
    if lower.starts_with("http://") || lower.starts_with("https://") || lower.starts_with("ftp://")
    {
        format!("/vsicurl/{s}")
    } else {
        s.to_string()
    }
}

/// Whether `source` is read over the network.
pub fn is_remote_source(source: &str) -> bool {
    gdal_dataset_name(source).starts_with("/vsicurl")
}

/// Open the raster `source` (a path or URL, see [`gdal_dataset_name`]) read-only, with an error
/// message that names the source.
pub fn open_raster(source: &str) -> Result<Dataset> {
    Dataset::open(gdal_dataset_name(source)).map_err(|e| {
        let hint = if is_remote_source(source) {
            " Check the URL and the network connection."
        } else {
            ""
        };
        CratermakerError::Storage(format!(
            "Could not open raster '{}': {e}.{hint}",
            source.trim()
        ))
    })
}

/// What the values of a raster band are, which decides how they are converted.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RasterQuantity {
    /// Elevations, returned in metres: kilometre bands (`KILOMETER` or `km` units) are converted, and
    /// the band offset is not added (PDS DEMs store the reference radius there; elevations are
    /// relative to it). The band scale is applied.
    Elevation,
    /// Any other quantity, returned in the band's own units with its scale and offset applied.
    Data,
}

/// Most pixels [`sample_raster`] reads for a set of points: 16 per point, between 4 and 16 million.
/// A raster window larger than this is read at a reduced resolution (GDAL averages pixels, or uses
/// overviews when the file has them), which keeps memory bounded for very large rasters.
fn max_read_pixels(n_points: usize) -> usize {
    n_points.saturating_mul(16).clamp(1 << 22, 1 << 24)
}

/// Sample band 1 of the raster `source` (a path or URL) at the points `(lons_deg, lats_deg)` on a
/// spherical body.
///
/// Equivalent to Cratermaker's Python `DataComposer`: the points are transformed into the raster's
/// coordinate system, only the window of the raster covering them is read, and the values are
/// interpolated with a B-spline of `order` (0 nearest neighbour, 1 bilinear, 3 cubic, up to 5;
/// `scipy.ndimage.map_coordinates` with `mode="nearest"`). Nodata pixels are left out by
/// interpolating a validity mask alongside the values; a point whose interpolated validity is below
/// 0.5 is treated as nodata.
///
/// Returns one value per point, `NaN` for points outside the raster or on nodata.
#[allow(clippy::too_many_arguments)]
pub fn sample_raster(
    source: &str,
    lons_deg: &[f64],
    lats_deg: &[f64],
    body_name: &str,
    body_radius_m: f64,
    quantity: RasterQuantity,
    order: u8,
    cancel: Option<&std::sync::atomic::AtomicBool>,
) -> Result<Vec<f64>> {
    use crate::check_cancelled;
    use crate::spline::SplineGrid;

    if lons_deg.len() != lats_deg.len() {
        return Err(CratermakerError::DimensionMismatch(
            "lons_deg and lats_deg must have equal length".into(),
        ));
    }
    let n = lons_deg.len();
    let mut out = vec![f64::NAN; n];
    if n == 0 {
        return Ok(out);
    }
    let ds = open_raster(source)?;
    let (width, height) = ds.raster_size();
    let gt = ds.geo_transform().map_err(|e| {
        CratermakerError::InvalidInput(format!("Raster '{source}' is not georeferenced: {e}"))
    })?;
    let inv_gt = invert_geotransform(&gt).ok_or_else(|| {
        CratermakerError::InvalidInput(format!(
            "Raster '{source}' has a non-invertible geotransform"
        ))
    })?;
    let mut ds_srs = ds.spatial_ref().map_err(|e| {
        CratermakerError::InvalidInput(format!("Raster '{source}' has no coordinate system: {e}"))
    })?;
    ds_srs.set_axis_mapping_strategy(AxisMappingStrategy::TraditionalGisOrder);
    check_cancelled(cancel)?;

    // Points in the raster's coordinate system. Points the transformation cannot handle (such as
    // the far pole of a polar stereographic map) are left out.
    let mut xs = lons_deg.to_vec();
    let mut ys = lats_deg.to_vec();
    let mut ok = vec![1_i32; n];
    let geog_srs = spatial_ref_from_wkt(&planetary_geographic_wkt(body_name, body_radius_m))?;
    let ct = CoordTransform::new(&geog_srs, &ds_srs).map_err(|e| {
        CratermakerError::InvalidInput(format!(
            "Cannot transform {body_name} coordinates into the coordinate system of '{source}': {e}"
        ))
    })?;
    // SAFETY: the handle is valid for the lifetime of `ct`; the arrays hold `n` elements each and
    // `pabSuccess` receives one flag per point.
    unsafe {
        gdal_sys::OCTTransformEx(
            ct.to_c_hct(),
            n as std::ffi::c_int,
            xs.as_mut_ptr(),
            ys.as_mut_ptr(),
            std::ptr::null_mut(),
            ok.as_mut_ptr(),
        );
    }
    if ds_srs.is_geographic() {
        // Longitudes into the turn that starts at the raster's west edge, so that rasters running
        // from 0 to 360 degrees, from -180 to 180, or across either seam all find their points.
        let x_min = gt[0].min(gt[0] + width as f64 * gt[1]);
        for x in &mut xs {
            *x = x_min + (*x - x_min).rem_euclid(360.0);
        }
    }

    // Fractional pixel coordinates (cell centres at integers) of the points inside the raster.
    let mut idx = Vec::with_capacity(n);
    let mut cols = Vec::with_capacity(n);
    let mut rows = Vec::with_capacity(n);
    for i in 0..n {
        if ok[i] == 0 || !xs[i].is_finite() || !ys[i].is_finite() {
            continue;
        }
        let u = inv_gt[0] + xs[i] * inv_gt[1] + ys[i] * inv_gt[2];
        let v = inv_gt[3] + xs[i] * inv_gt[4] + ys[i] * inv_gt[5];
        // Edges included, within rounding: the poles lie on the edges of global rasters.
        const EDGE_TOL: f64 = 1e-6;
        if (-EDGE_TOL..=width as f64 + EDGE_TOL).contains(&u)
            && (-EDGE_TOL..=height as f64 + EDGE_TOL).contains(&v)
        {
            idx.push(i);
            cols.push(u - 0.5);
            rows.push(v - 0.5);
        }
    }
    if idx.is_empty() {
        return Ok(out);
    }

    // The window covering the points, with room for the spline's support and, for order 2 and up,
    // for the prefilter's edge effects to die away (they fall off by at most 0.43 per pixel, so
    // 16 pixels leave about 1e-6 of them): the result then matches interpolating the whole raster.
    let margin = if order <= 1 { i64::from(order) + 1 } else { 16 };
    let fold = |v: &[f64]| {
        v.iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &x| {
                (lo.min(x), hi.max(x))
            })
    };
    let (cmin, cmax) = fold(&cols);
    let (rmin, rmax) = fold(&rows);
    let c0 = (cmin.floor() as i64 - margin).max(0) as usize;
    let c1 = (cmax.ceil() as i64 + margin).min(width as i64 - 1) as usize;
    let r0 = (rmin.floor() as i64 - margin).max(0) as usize;
    let r1 = (rmax.ceil() as i64 + margin).min(height as i64 - 1) as usize;
    let (win_w, win_h) = (c1 - c0 + 1, r1 - r0 + 1);

    // Read size: the window itself, or a reduced resolution when it is very large.
    let budget = max_read_pixels(idx.len()) as f64;
    let shrink = ((win_w * win_h) as f64 / budget).sqrt().max(1.0);
    let buf_w = ((win_w as f64 / shrink).ceil() as usize).max(1);
    let buf_h = ((win_h as f64 / shrink).ceil() as usize).max(1);
    let alg = (shrink > 1.0).then_some(gdal::raster::ResampleAlg::Average);

    let band = ds.rasterband(1)?;
    let raw = band
        .read_as::<f32>(
            (c0 as isize, r0 as isize),
            (win_w, win_h),
            (buf_w, buf_h),
            alg,
        )
        .map_err(|e| CratermakerError::Storage(format!("Could not read raster '{source}': {e}")))?;
    check_cancelled(cancel)?;

    let nodata = band.no_data_value();
    let is_nodata = |v: f32| -> bool {
        !v.is_finite()
            || nodata.is_some_and(|nd| {
                nd.is_finite() && (f64::from(v) - nd).abs() <= 1.0e-6 * nd.abs().max(1.0)
            })
    };
    let scale = band.scale().unwrap_or(1.0);
    let (mult, offset) = match quantity {
        RasterQuantity::Elevation => {
            let unit = band.unit().to_ascii_uppercase();
            let km = unit.contains("KILOMETER") || unit == "KM";
            (scale * if km { 1000.0 } else { 1.0 }, 0.0)
        }
        RasterQuantity::Data => (scale, band.offset().unwrap_or(0.0)),
    };
    let mut values = Vec::with_capacity(buf_w * buf_h);
    let mut weights = Vec::with_capacity(buf_w * buf_h);
    for &v in raw.data() {
        if is_nodata(v) {
            values.push(0.0);
            weights.push(0.0);
        } else {
            values.push(f64::from(v) * mult + offset);
            weights.push(1.0);
        }
    }
    let all_valid = weights.iter().all(|&w| w == 1.0);
    let value_spline = SplineGrid::new(&values, buf_w, buf_h, order)?;
    let weight_spline = if all_valid {
        None
    } else {
        Some(SplineGrid::new(&weights, buf_w, buf_h, order)?)
    };
    check_cancelled(cancel)?;

    // Window pixel coordinates -> read-buffer coordinates.
    let sx = buf_w as f64 / win_w as f64;
    let sy = buf_h as f64 / win_h as f64;
    let sampled: Vec<f64> = (0..idx.len())
        .into_par_iter()
        .map(|k| {
            let bc = (cols[k] + 0.5 - c0 as f64) * sx - 0.5;
            let br = (rows[k] + 0.5 - r0 as f64) * sy - 0.5;
            let value = value_spline.sample(br, bc);
            match &weight_spline {
                None => value,
                Some(ws) => {
                    let w = ws.sample(br, bc);
                    if w >= 0.5 { value / w } else { f64::NAN }
                }
            }
        })
        .collect();
    for (k, &i) in idx.iter().enumerate() {
        out[i] = sampled[k];
    }
    Ok(out)
}

/// Warped local DEM patch in Azimuthal Equidistant coordinates with interior `(lon, lat)` samples
/// for `DataSurface` mesh construction and fast O(1) bilinear elevation lookup.
#[derive(Clone, Debug)]
pub struct LocalDemPatch {
    pub width: usize,
    pub height: usize,
    /// Pixel size in meters (`dx == -dy`).
    pub pix_m: f64,
    /// Top-left corner `(x_origin_m, y_origin_m)` in local AEQD meters.
    pub origin_xy_m: (f64, f64),
    pub center_lonlat_deg: (f64, f64),
    pub body_name: String,
    pub body_radius_m: f64,
    /// Row-major (`height * width`) elevation grid in meters, nodata-filled.
    pub grid_elev_m: Vec<f32>,
    /// Filtered interior pixel centers `(lon_deg, lat_deg)` within `local_radius_m + 0.25 * pix_m`.
    pub interior_lon_deg: Vec<f64>,
    pub interior_lat_deg: Vec<f64>,
    pub interior_elev_m: Vec<f64>,
}

impl LocalDemPatch {
    /// Bilinearly sample the warped AEQD DEM at arbitrary `(lon_deg, lat_deg)` points on the body.
    pub fn sample_lonlat(&self, lons_deg: &[f64], lats_deg: &[f64]) -> Vec<f64> {
        let n = lons_deg.len().min(lats_deg.len());
        let (lon0_deg, lat0_deg) = self.center_lonlat_deg;
        let lon0 = lon0_deg.to_radians();
        let lat0 = lat0_deg.to_radians();
        let (sin_lat0, cos_lat0) = lat0.sin_cos();
        let (x0, y0) = self.origin_xy_m;
        let inv_pix = 1.0 / self.pix_m.max(1.0e-9);
        let w = self.width;
        let h = self.height;

        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let (_dist, _bearing, x_m, y_m) = point_distance_bearing_proj(
                lon0,
                lat0,
                sin_lat0,
                cos_lat0,
                lons_deg[i],
                lats_deg[i],
                self.body_radius_m,
            );
            // Pixel centers sit at `(col + 0.5) * pix_m`
            let col_f = (x_m - x0) * inv_pix - 0.5;
            let row_f = (y0 - y_m) * inv_pix - 0.5;
            out.push(bilinear_grid_f32(&self.grid_elev_m, w, h, col_f, row_f));
        }
        out
    }
}

/// Warp and mosaic one or more DEM rasters (`GeoTIFF`, `PDS3`, `PDS4`, `ISIS3`; paths or URLs, see
/// [`gdal_dataset_name`]) into a local Azimuthal Equidistant patch centered at
/// `(center_lon_deg, center_lat_deg)`, resampled bilinearly.
///
/// Elevations are converted to metres as in [`RasterQuantity::Elevation`]. Without `target_pix_m`
/// the patch has the pixel size of the finest DEM.
pub fn extract_local_dem_patch(
    raster_sources: &[&str],
    center_lon_deg: f64,
    center_lat_deg: f64,
    local_radius_m: f64,
    target_pix_m: Option<f64>,
    body_name: &str,
    body_radius_m: f64,
) -> Result<LocalDemPatch> {
    if raster_sources.is_empty() {
        return Err(CratermakerError::InvalidInput(
            "extract_local_dem_patch requires at least one DEM file".into(),
        ));
    }

    let src_datasets = raster_sources
        .iter()
        .map(|src| open_raster(src))
        .collect::<Result<Vec<_>>>()?;

    let dst_wkt =
        planetary_local_aeqd_wkt(body_name, body_radius_m, center_lon_deg, center_lat_deg);
    let dst_srs = spatial_ref_from_wkt(&dst_wkt)?;

    // Determine effective pixel resolution in meters if not explicitly specified
    let mut inferred_res_m = f64::INFINITY;
    for ds in &src_datasets {
        if let Ok(gt) = ds.geo_transform() {
            let mut dx = gt[1].abs().max(gt[5].abs());
            if let Ok(srs) = ds.spatial_ref()
                && srs.is_geographic()
            {
                dx = dx.to_radians() * body_radius_m;
            }
            if dx > 0.0 {
                inferred_res_m = inferred_res_m.min(dx);
            }
        }
    }
    let default_pix = ((std::f64::consts::PI * local_radius_m * local_radius_m) / 1.0e6)
        .sqrt()
        .max(1.0);
    let pix_m = target_pix_m
        .unwrap_or(if inferred_res_m.is_finite() {
            inferred_res_m
        } else {
            default_pix
        })
        .max(0.05);

    let half_box_m = SQRT_2 * local_radius_m * 1.05;
    // At most 16384 x 16384 pixels: coarser pixels beyond that, so the patch still covers the region.
    const MAX_PATCH_WIDTH: f64 = 16_384.0;
    let pix_m = pix_m.max(2.0 * half_box_m / MAX_PATCH_WIDTH);
    let width = ((2.0 * half_box_m) / pix_m).ceil().max(4.0) as usize;
    let height = width;

    let mem_driver = DriverManager::get_driver_by_name("MEM")?;
    let mut dst_ds = mem_driver.create_with_band_type::<f32, _>("", width, height, 1)?;
    dst_ds.set_spatial_ref(&dst_srs)?;
    dst_ds.set_geo_transform(&[-half_box_m, pix_m, 0.0, half_box_m, 0.0, -pix_m])?;

    let nodata_f64 = -3.402_823_4e38_f64;
    {
        let mut dst_band = dst_ds.rasterband(1)?;
        dst_band.set_no_data_value(Some(nodata_f64))?;
        let fill = vec![nodata_f64 as f32; width * height];
        let mut buf = Buffer::new((width, height), fill);
        dst_band.write((0, 0), (width, height), &mut buf)?;
    }

    // Elevation conversion of the first DEM (as RasterQuantity::Elevation: the band offset, the
    // reference radius of PDS DEMs, is not added).
    let mut unit_scale = 1.0_f64;
    if let Ok(b1) = src_datasets[0].rasterband(1) {
        let unit = b1.unit().to_ascii_uppercase();
        let km = unit.contains("KILOMETER") || unit == "KM";
        unit_scale = b1.scale().unwrap_or(1.0) * if km { 1000.0 } else { 1.0 };
    }
    for (src_ds, name) in src_datasets.iter().zip(raster_sources) {
        gdal::raster::reproject(src_ds, &dst_ds)
            .map_err(|e| CratermakerError::Storage(format!("Could not read DEM '{name}': {e}")))?;
    }

    let dst_band = dst_ds.rasterband(1)?;
    let read_buf = dst_band.read_as::<f32>((0, 0), (width, height), (width, height), None)?;
    let mut grid_elev_m: Vec<f32> = read_buf
        .data()
        .iter()
        .map(|&v| {
            let vf = v as f64;
            if !vf.is_finite() || (vf - nodata_f64).abs() <= 1.0e30_f64.min(nodata_f64.abs() * 1e-5)
            {
                f32::NAN
            } else {
                (vf * unit_scale) as f32
            }
        })
        .collect();

    fill_nan_nearest_or_mean(&mut grid_elev_m, width, height);

    // Transform pixel centers `(x_m, y_m)` back to planetary `(lon_deg, lat_deg)`
    let geog_wkt = planetary_geographic_wkt(body_name, body_radius_m);
    let geog_srs = spatial_ref_from_wkt(&geog_wkt)?;
    let to_geog = CoordTransform::new(&dst_srs, &geog_srs)?;

    let total_px = width * height;
    let mut xs = Vec::with_capacity(total_px);
    let mut ys = Vec::with_capacity(total_px);
    for r in 0..height {
        let y = half_box_m - (r as f64 + 0.5) * pix_m;
        for c in 0..width {
            let x = -half_box_m + (c as f64 + 0.5) * pix_m;
            xs.push(x);
            ys.push(y);
        }
    }
    to_geog.transform_coords(&mut xs, &mut ys, &mut [])?;

    let lon0_rad = center_lon_deg.to_radians();
    let lat0_rad = center_lat_deg.to_radians();
    let r_thresh = local_radius_m + 0.25 * pix_m;

    let mut interior_lon_deg = Vec::new();
    let mut interior_lat_deg = Vec::new();
    let mut interior_elev_m = Vec::new();
    for i in 0..total_px {
        let lon_deg = ((xs[i] + 180.0).rem_euclid(360.0)) - 180.0;
        let lat_deg = ys[i].clamp(-90.0, 90.0);
        let dist = compute_one_distance(
            lon0_rad,
            lat0_rad,
            lon_deg.to_radians(),
            lat_deg.to_radians(),
            body_radius_m,
        );
        if dist <= r_thresh {
            interior_lon_deg.push(lon_deg);
            interior_lat_deg.push(lat_deg);
            interior_elev_m.push(grid_elev_m[i] as f64);
        }
    }

    Ok(LocalDemPatch {
        width,
        height,
        pix_m,
        origin_xy_m: (-half_box_m, half_box_m),
        center_lonlat_deg: (center_lon_deg, center_lat_deg),
        body_name: body_name.to_string(),
        body_radius_m,
        grid_elev_m,
        interior_lon_deg,
        interior_lat_deg,
        interior_elev_m,
    })
}

/// Export a projected North-up Azimuthal Equidistant GeoTIFF DEM (`.tif`) for a local spherical cap
/// on `grid` by nearest-cell / IDW sampling of `face_values`.
#[allow(clippy::too_many_arguments)]
pub fn export_local_geotiff_dem(
    out_path: &Path,
    grid: &SurfaceGrid,
    face_values: &[f64],
    body_name: &str,
    body_radius_m: f64,
    center_lon_deg: f64,
    center_lat_deg: f64,
    radius_m: f64,
    pixel_size_m: f64,
) -> Result<()> {
    if face_values.len() != grid.n_face {
        return Err(CratermakerError::DimensionMismatch(format!(
            "face_values length {} != grid.n_face {}",
            face_values.len(),
            grid.n_face
        )));
    }
    if let Some(parent) = out_path.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent)?;
    }
    if out_path.exists() {
        let _ = fs::remove_file(out_path);
    }

    let pix = pixel_size_m.max(1.0);
    let width = ((2.0 * radius_m) / pix).ceil().clamp(8.0, 8192.0) as usize;
    let height = width;
    let half_span = 0.5 * (width as f64) * pix;

    let dst_wkt =
        planetary_local_aeqd_wkt(body_name, body_radius_m, center_lon_deg, center_lat_deg);
    let dst_srs = spatial_ref_from_wkt(&dst_wkt)?;
    let geog_wkt = planetary_geographic_wkt(body_name, body_radius_m);
    let geog_srs = spatial_ref_from_wkt(&geog_wkt)?;
    let to_geog = CoordTransform::new(&dst_srs, &geog_srs)?;

    let kdtree = SphericalKDTree::from_xyz(
        grid.face_x.as_slice().unwrap_or(&[]),
        grid.face_y.as_slice().unwrap_or(&[]),
        grid.face_z.as_slice().unwrap_or(&[]),
        body_radius_m,
    );

    let total = width * height;
    let mut xs = Vec::with_capacity(total);
    let mut ys = Vec::with_capacity(total);
    let mut inside = Vec::with_capacity(total);
    let r2 = radius_m * radius_m;
    for r in 0..height {
        let y = half_span - (r as f64 + 0.5) * pix;
        for c in 0..width {
            let x = -half_span + (c as f64 + 0.5) * pix;
            xs.push(x);
            ys.push(y);
            inside.push(x * x + y * y <= r2 * 1.02);
        }
    }
    to_geog.transform_coords(&mut xs, &mut ys, &mut [])?;

    let nodata = -3.402_823_4e38_f32;
    let raster: Vec<f32> = (0..total)
        .into_par_iter()
        .with_min_len(512)
        .map(|i| {
            if !inside[i] || !xs[i].is_finite() || !ys[i].is_finite() {
                return nodata;
            }
            let nearest = kdtree.query_nearest(xs[i], ys[i].clamp(-90.0, 90.0));
            if nearest >= 0 {
                let val = face_values[nearest as usize];
                if val.is_finite() {
                    return val as f32;
                }
            }
            nodata
        })
        .collect();

    let gtiff = DriverManager::get_driver_by_name("GTiff")?;
    let mut opts = RasterCreationOptions::default();
    let _ = opts.add_name_value("COMPRESS", "DEFLATE");
    let _ = opts.add_name_value("PREDICTOR", "3");
    let _ = opts.add_name_value("TILED", "YES");

    let mut ds =
        gtiff.create_with_band_type_with_options::<f32, _>(out_path, width, height, 1, &opts)?;
    ds.set_spatial_ref(&dst_srs)?;
    ds.set_geo_transform(&[-half_span, pix, 0.0, half_span, 0.0, -pix])?;

    let mut band = ds.rasterband(1)?;
    band.set_no_data_value(Some(nodata as f64))?;
    let mut buf = Buffer::new((width, height), raster);
    band.write((0, 0), (width, height), &mut buf)?;
    ds.flush_cache()?;
    Ok(())
}

/// Summary record of a crater for vector, SCC, CSV, Parquet, and VTK export.
#[derive(Clone, Debug)]
pub struct ExportCraterRecord {
    pub id: u64,
    pub lon_deg: f64,
    pub lat_deg: f64,
    pub diameter_m: f64,
    pub semimajor_m: f64,
    pub semiminor_m: f64,
    pub orientation_deg: f64,
    pub depth_m: f64,
    pub degradation_state: f64,
    pub time_ma: f64,
    pub morphology_type: String,
}

impl ExportCraterRecord {
    #[allow(clippy::too_many_arguments)]
    pub fn circular(
        id: u64,
        lon_deg: f64,
        lat_deg: f64,
        diameter_m: f64,
        depth_m: f64,
        degradation_state: f64,
        time_ma: f64,
        morphology_type: impl Into<String>,
    ) -> Self {
        let r = 0.5 * diameter_m;
        Self {
            id,
            lon_deg,
            lat_deg,
            diameter_m,
            semimajor_m: r,
            semiminor_m: r,
            orientation_deg: 0.0,
            depth_m,
            degradation_state,
            time_ma,
            morphology_type: morphology_type.into(),
        }
    }
}

/// Export crater rim polygons with attributes to an OGR vector format (`"GeoJSON"`, `"GPKG"`, or `"ESRI Shapefile"`).
pub fn export_craters_ogr(
    out_path: &Path,
    driver_name: &str,
    layer_name: &str,
    body_name: &str,
    body_radius_m: f64,
    craters: &[ExportCraterRecord],
    n_vertices: usize,
) -> Result<()> {
    if let Some(parent) = out_path.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent)?;
    }
    let canonical_driver = match driver_name.to_ascii_uppercase().as_str() {
        "GEOJSON" => "GeoJSON",
        "GPKG" | "GEOPACKAGE" => "GPKG",
        "SHP" | "ESRI SHAPEFILE" | "SHAPEFILE" => "ESRI Shapefile",
        other => {
            return Err(CratermakerError::InvalidInput(format!(
                "Unsupported OGR vector driver '{other}'; expected GeoJSON, GPKG, or ESRI Shapefile"
            )));
        }
    };
    let is_shp = canonical_driver == "ESRI Shapefile";

    if out_path.exists() {
        let _ = fs::remove_file(out_path);
    }

    let wkt = planetary_geographic_wkt(body_name, body_radius_m);
    let srs = spatial_ref_from_wkt(&wkt)?;

    let drv = DriverManager::get_driver_by_name(canonical_driver)?;
    let mut ds = drv.create_vector_only(out_path)?;
    let layer = ds.create_layer(LayerOptions {
        name: layer_name,
        srs: Some(&srs),
        ty: OGRwkbGeometryType::wkbPolygon,
        options: None,
    })?;

    let f_names = if is_shp {
        [
            "ID", "LON", "LAT", "DIAM_M", "DEPTH_M", "KDEG", "TIME_MA", "MORPH",
        ]
    } else {
        [
            "id",
            "longitude",
            "latitude",
            "diameter",
            "depth",
            "degradation_state",
            "time",
            "morphology_type",
        ]
    };

    layer.create_defn_fields(&[
        (f_names[0], OGRFieldType::OFTInteger64),
        (f_names[1], OGRFieldType::OFTReal),
        (f_names[2], OGRFieldType::OFTReal),
        (f_names[3], OGRFieldType::OFTReal),
        (f_names[4], OGRFieldType::OFTReal),
        (f_names[5], OGRFieldType::OFTReal),
        (f_names[6], OGRFieldType::OFTReal),
        (f_names[7], OGRFieldType::OFTString),
    ])?;

    let n_pts = n_vertices.max(12) + 1;
    for c in craters {
        let (lons, lats) = geodesic_ellipse_lonlat(
            c.lon_deg,
            c.lat_deg,
            c.semimajor_m.max(1.0),
            c.semiminor_m.max(1.0),
            c.orientation_deg,
            body_radius_m,
            n_pts,
        );
        if lons.len() < 4 {
            continue;
        }
        let mut ring_wkt = String::from("POLYGON ((");
        for i in 0..lons.len() {
            if i > 0 {
                ring_wkt.push_str(", ");
            }
            ring_wkt.push_str(&format!("{:.8} {:.8}", lons[i], lats[i]));
        }
        // Ensure exact WKT ring closure
        if (lons[0] - lons[lons.len() - 1]).abs() > 1e-12
            || (lats[0] - lats[lats.len() - 1]).abs() > 1e-12
        {
            ring_wkt.push_str(&format!(", {:.8} {:.8}", lons[0], lats[0]));
        }
        ring_wkt.push_str("))");

        let geom = Geometry::from_wkt(&ring_wkt)?;
        let mut feat = Feature::new(layer.defn())?;
        feat.set_geometry(geom)?;
        feat.set_field_integer64(0, c.id as i64)?;
        feat.set_field_double(1, c.lon_deg)?;
        feat.set_field_double(2, c.lat_deg)?;
        feat.set_field_double(3, c.diameter_m)?;
        feat.set_field_double(4, c.depth_m)?;
        feat.set_field_double(5, c.degradation_state)?;
        feat.set_field_double(6, c.time_ma)?;
        feat.set_field_string(7, &c.morphology_type)?;
        feat.create(&layer)?;
    }

    ds.flush_cache()?;
    Ok(())
}

/// Export craters to Craterstats / OpenCraterTools `.scc` format.
pub fn export_craters_scc(
    out_path: &Path,
    body_name: &str,
    body_radius_m: f64,
    boundary_lonlat_deg: Option<&[(f64, f64)]>,
    counting_area_m2: f64,
    craters: &[ExportCraterRecord],
) -> Result<()> {
    if let Some(parent) = out_path.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent)?;
    }
    let mut w = BufWriter::new(File::create(out_path)?);
    let r_km = body_radius_m * 1e-3;
    writeln!(w, "# Spatial crater count exported by Cratermaker")?;
    writeln!(w, "#")?;
    writeln!(w, "# Ellipsoid axes")?;
    writeln!(w, "a-axis radius = {r_km:.3} <km>")?;
    writeln!(w, "b-axis radius = {r_km:.3} <km>")?;
    writeln!(w, "c-axis radius = {r_km:.3} <km>")?;
    writeln!(w, "coordinate_system_name = GCS_{body_name}_global")?;

    let default_global = [
        (-180.0, -90.0),
        (180.0, -90.0),
        (180.0, 90.0),
        (-180.0, 90.0),
        (-180.0, -90.0),
    ];
    let boundary = boundary_lonlat_deg.unwrap_or(&default_global);

    writeln!(w, "# area_shapes:")?;
    writeln!(w, "unit_boundary = {{vertex, sub_area, tag, lon, lat")?;
    for (i, &(lon, lat)) in boundary.iter().enumerate() {
        writeln!(w, "{i}\t1\text\t{lon}\t{lat}")?;
    }
    writeln!(w, "}}")?;
    writeln!(w, "#")?;
    writeln!(w, "# area_info:")?;
    writeln!(w, "Total_area = {} <km²>", counting_area_m2 * 1e-6)?;
    writeln!(w, "#")?;
    writeln!(w, "# crater_diameters")?;
    writeln!(w, "crater = {{diam, fraction, lon, lat, topo_scale_factor")?;
    for c in craters {
        let diam_km = c.diameter_m * 1e-3;
        writeln!(w, "{diam_km}\t1.0\t{}\t{}\t 1", c.lon_deg, c.lat_deg)?;
    }
    writeln!(w, "}}")?;
    w.flush()?;
    Ok(())
}

/// Quote a string field according to RFC 4180 when it contains commas, double quotes, or line breaks.
fn csv_quote_field(s: &str) -> Cow<'_, str> {
    if s.contains([',', '"', '\n', '\r']) {
        Cow::Owned(format!("\"{}\"", s.replace('"', "\"\"")))
    } else {
        Cow::Borrowed(s)
    }
}

/// Export craters to an RFC 4180 `.csv` catalog.
pub fn export_craters_csv(out_path: &Path, craters: &[ExportCraterRecord]) -> Result<()> {
    if let Some(parent) = out_path.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent)?;
    }
    let mut w = BufWriter::new(File::create(out_path)?);
    writeln!(
        w,
        "id,longitude,latitude,diameter_m,semimajor_m,semiminor_m,orientation_deg,depth_m,degradation_state,time_ma,morphology_type"
    )?;
    for c in craters {
        let morph = csv_quote_field(&c.morphology_type);
        writeln!(
            w,
            "{},{:.8},{:.8},{:.4},{:.4},{:.4},{:.3},{:.4},{:.6},{:.6},{morph}",
            c.id,
            c.lon_deg,
            c.lat_deg,
            c.diameter_m,
            c.semimajor_m,
            c.semiminor_m,
            c.orientation_deg,
            c.depth_m,
            c.degradation_state,
            c.time_ma,
        )?;
    }
    w.flush()?;
    Ok(())
}

/// Export craters to a single Apache Parquet (`.parquet`) file compressed with Zstandard.
pub fn export_craters_parquet(out_path: &Path, craters: &[ExportCraterRecord]) -> Result<()> {
    use arrow_array::{ArrayRef, Float64Array, RecordBatch, StringArray, UInt64Array};
    use arrow_schema::{DataType as ArrowDataType, Field, Schema};
    use parquet::arrow::ArrowWriter;
    use parquet::basic::{Compression, ZstdLevel};
    use parquet::file::properties::WriterProperties;
    use std::sync::Arc;

    if let Some(parent) = out_path.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent)?;
    }

    let schema = Arc::new(Schema::new(vec![
        Field::new("id", ArrowDataType::UInt64, false),
        Field::new("longitude", ArrowDataType::Float64, false),
        Field::new("latitude", ArrowDataType::Float64, false),
        Field::new("diameter_m", ArrowDataType::Float64, false),
        Field::new("semimajor_m", ArrowDataType::Float64, false),
        Field::new("semiminor_m", ArrowDataType::Float64, false),
        Field::new("orientation_deg", ArrowDataType::Float64, false),
        Field::new("depth_m", ArrowDataType::Float64, true),
        Field::new("degradation_state", ArrowDataType::Float64, false),
        Field::new("time_ma", ArrowDataType::Float64, true),
        Field::new("morphology_type", ArrowDataType::Utf8, false),
    ]));

    let ids: Vec<u64> = craters.iter().map(|c| c.id).collect();
    let lons: Vec<f64> = craters.iter().map(|c| c.lon_deg).collect();
    let lats: Vec<f64> = craters.iter().map(|c| c.lat_deg).collect();
    let diams: Vec<f64> = craters.iter().map(|c| c.diameter_m).collect();
    let smas: Vec<f64> = craters.iter().map(|c| c.semimajor_m).collect();
    let smis: Vec<f64> = craters.iter().map(|c| c.semiminor_m).collect();
    let oris: Vec<f64> = craters.iter().map(|c| c.orientation_deg).collect();
    let depths: Vec<Option<f64>> = craters
        .iter()
        .map(|c| c.depth_m.is_finite().then_some(c.depth_m))
        .collect();
    let kdegs: Vec<f64> = craters.iter().map(|c| c.degradation_state).collect();
    let times: Vec<Option<f64>> = craters
        .iter()
        .map(|c| c.time_ma.is_finite().then_some(c.time_ma))
        .collect();
    let morphs: Vec<&str> = craters.iter().map(|c| c.morphology_type.as_str()).collect();

    let columns: Vec<ArrayRef> = vec![
        Arc::new(UInt64Array::from(ids)),
        Arc::new(Float64Array::from(lons)),
        Arc::new(Float64Array::from(lats)),
        Arc::new(Float64Array::from(diams)),
        Arc::new(Float64Array::from(smas)),
        Arc::new(Float64Array::from(smis)),
        Arc::new(Float64Array::from(oris)),
        Arc::new(Float64Array::from(depths)),
        Arc::new(Float64Array::from(kdegs)),
        Arc::new(Float64Array::from(times)),
        Arc::new(StringArray::from(morphs)),
    ];

    let batch = RecordBatch::try_new(schema.clone(), columns)
        .map_err(|e| CratermakerError::Storage(format!("Arrow RecordBatch error: {e}")))?;
    let props = WriterProperties::builder()
        .set_compression(Compression::ZSTD(
            ZstdLevel::try_new(DEFAULT_ZSTD_LEVEL).unwrap_or_default(),
        ))
        .build();
    let file = File::create(out_path)?;
    let mut writer = ArrowWriter::try_new(file, schema, Some(props))
        .map_err(|e| CratermakerError::Storage(format!("Parquet writer error: {e}")))?;
    writer
        .write(&batch)
        .map_err(|e| CratermakerError::Storage(format!("Parquet write error: {e}")))?;
    writer
        .close()
        .map_err(|e| CratermakerError::Storage(format!("Parquet close error: {e}")))?;
    Ok(())
}

/// Export a 3D triangulated surface mesh and point scalar fields to VTK XML PolyData (`.vtp`).
pub fn export_mesh_vtp(
    out_path: &Path,
    positions_m: &[[f64; 3]],
    triangles: &[[u32; 3]],
    point_scalars: &[(&str, &[f32])],
) -> Result<()> {
    if let Some(parent) = out_path.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent)?;
    }
    let mut w = BufWriter::new(File::create(out_path)?);
    let n_pts = positions_m.len();
    let n_polys = triangles.len();

    writeln!(w, "<?xml version=\"1.0\"?>")?;
    writeln!(
        w,
        "<VTKFile type=\"PolyData\" version=\"0.1\" byte_order=\"LittleEndian\">"
    )?;
    writeln!(w, "  <PolyData>")?;
    writeln!(
        w,
        "    <Piece NumberOfPoints=\"{n_pts}\" NumberOfVerts=\"0\" NumberOfLines=\"0\" NumberOfStrips=\"0\" NumberOfPolys=\"{n_polys}\">"
    )?;

    if !point_scalars.is_empty() {
        let active = point_scalars[0].0;
        writeln!(w, "      <PointData Scalars=\"{active}\">")?;
        for &(name, vals) in point_scalars {
            if vals.len() == n_pts {
                writeln!(
                    w,
                    "        <DataArray type=\"Float32\" Name=\"{name}\" format=\"ascii\">"
                )?;
                for chunk in vals.chunks(8) {
                    write!(w, "         ")?;
                    for v in chunk {
                        write!(w, " {v:.6}")?;
                    }
                    writeln!(w)?;
                }
                writeln!(w, "        </DataArray>")?;
            }
        }
        writeln!(w, "      </PointData>")?;
    }

    writeln!(w, "      <Points>")?;
    writeln!(
        w,
        "        <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">"
    )?;
    for &[x, y, z] in positions_m {
        writeln!(w, "          {x:.4} {y:.4} {z:.4}")?;
    }
    writeln!(w, "        </DataArray>")?;
    writeln!(w, "      </Points>")?;

    writeln!(w, "      <Polys>")?;
    writeln!(
        w,
        "        <DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">"
    )?;
    for &[a, b, c] in triangles {
        writeln!(w, "          {a} {b} {c}")?;
    }
    writeln!(w, "        </DataArray>")?;
    writeln!(
        w,
        "        <DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">"
    )?;
    for i in 1..=n_polys {
        writeln!(w, "          {}", i * 3)?;
    }
    writeln!(w, "        </DataArray>")?;
    writeln!(w, "      </Polys>")?;

    writeln!(w, "    </Piece>")?;
    writeln!(w, "  </PolyData>")?;
    writeln!(w, "</VTKFile>")?;
    w.flush()?;
    Ok(())
}

#[inline]
fn bilinear_grid_f32(grid: &[f32], width: usize, height: usize, col_f: f64, row_f: f64) -> f64 {
    if width == 0 || height == 0 || grid.is_empty() {
        return 0.0;
    }
    let x = col_f.clamp(0.0, (width - 1) as f64);
    let y = row_f.clamp(0.0, (height - 1) as f64);
    let x0 = (x.floor() as usize).min(width - 1);
    let y0 = (y.floor() as usize).min(height - 1);
    let x1 = (x0 + 1).min(width - 1);
    let y1 = (y0 + 1).min(height - 1);
    let tx = x - x0 as f64;
    let ty = y - y0 as f64;

    let v00 = grid[y0 * width + x0] as f64;
    let v10 = grid[y0 * width + x1] as f64;
    let v01 = grid[y1 * width + x0] as f64;
    let v11 = grid[y1 * width + x1] as f64;

    let a = v00 + (v10 - v00) * tx;
    let b = v01 + (v11 - v01) * tx;
    a + (b - a) * ty
}

fn fill_nan_nearest_or_mean(grid: &mut [f32], width: usize, height: usize) {
    let mut sum = 0.0_f64;
    let mut cnt = 0usize;
    for &v in grid.iter() {
        if v.is_finite() {
            sum += v as f64;
            cnt += 1;
        }
    }
    if cnt == grid.len() {
        return;
    }
    let fallback = if cnt > 0 {
        (sum / cnt as f64) as f32
    } else {
        0.0
    };
    if cnt == 0 {
        grid.fill(0.0);
        return;
    }

    // Iterative 4-neighbor diffusion fill using two ping-pong buffers (zero per-pass allocations)
    let mut src = grid.to_vec();
    let mut dst = src.clone();
    for _ in 0..8 {
        let mut any_nan = false;
        for r in 0..height {
            for c in 0..width {
                let idx = r * width + c;
                if src[idx].is_finite() {
                    dst[idx] = src[idx];
                    continue;
                }
                let mut nsum = 0.0_f32;
                let mut ncnt = 0u32;
                if r > 0 && src[(r - 1) * width + c].is_finite() {
                    nsum += src[(r - 1) * width + c];
                    ncnt += 1;
                }
                if r + 1 < height && src[(r + 1) * width + c].is_finite() {
                    nsum += src[(r + 1) * width + c];
                    ncnt += 1;
                }
                if c > 0 && src[r * width + c - 1].is_finite() {
                    nsum += src[r * width + c - 1];
                    ncnt += 1;
                }
                if c + 1 < width && src[r * width + c + 1].is_finite() {
                    nsum += src[r * width + c + 1];
                    ncnt += 1;
                }
                if ncnt > 0 {
                    dst[idx] = nsum / (ncnt as f32);
                } else {
                    dst[idx] = f32::NAN;
                    any_nan = true;
                }
            }
        }
        std::mem::swap(&mut src, &mut dst);
        if !any_nan {
            grid.copy_from_slice(&src);
            return;
        }
    }
    for v in &mut src {
        if !v.is_finite() {
            *v = fallback;
        }
    }
    grid.copy_from_slice(&src);
}

fn invert_geotransform(gt: &[f64; 6]) -> Option<[f64; 6]> {
    let det = gt[1] * gt[5] - gt[2] * gt[4];
    if det.abs() < 1.0e-30 {
        return None;
    }
    let inv_det = 1.0 / det;
    let ig1 = gt[5] * inv_det;
    let ig2 = -gt[2] * inv_det;
    let ig4 = -gt[4] * inv_det;
    let ig5 = gt[1] * inv_det;
    let ig0 = -ig1 * gt[0] - ig2 * gt[3];
    let ig3 = -ig4 * gt[0] - ig5 * gt[3];
    Some([ig0, ig1, ig2, ig3, ig4, ig5])
}

#[allow(dead_code)]
fn _anchor_dtype() -> GdalDataType {
    GdalDataType::Float32
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::surface::grid::INT_FILL_VALUE;
    use crate::surface::meshgen::build_icosphere_voronoi;
    use ndarray::{Array1, Array2};

    #[test]
    fn geotiff_export_and_local_dem_patch_roundtrip() {
        let dir = std::env::temp_dir().join(format!("cm_gis_test_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        let m = build_icosphere_voronoi(4, INT_FILL_VALUE);
        let fnc = Array2::from_shape_vec((m.n_face, 6), m.face_node_connectivity).unwrap();
        let grid =
            SurfaceGrid::from_topology(Array1::from(m.node_lon), Array1::from(m.node_lat), fnc)
                .unwrap();

        let r_moon = 1737.53e3;
        let elev: Vec<f64> = (0..grid.n_face)
            .map(|f| {
                1000.0 * grid.face_lat[f].to_radians().sin()
                    + 500.0 * grid.face_lon[f].to_radians().cos()
            })
            .collect();

        let tif_path = dir.join("local_dem.tif");
        export_local_geotiff_dem(
            &tif_path, &grid, &elev, "Moon", r_moon, 15.0, 10.0, 250e3, 10e3,
        )
        .unwrap();
        assert!(tif_path.exists());

        // Read back via `extract_local_dem_patch` and `sample_raster`
        let tif = tif_path.to_str().unwrap();
        let patch =
            extract_local_dem_patch(&[tif], 15.0, 10.0, 180e3, Some(12e3), "Moon", r_moon).unwrap();
        assert!(!patch.interior_elev_m.is_empty());

        let sampled = sample_raster(
            tif,
            &[15.0],
            &[10.0],
            "Moon",
            r_moon,
            RasterQuantity::Elevation,
            1,
            None,
        )
        .unwrap();
        let expected = 1000.0 * 10.0_f64.to_radians().sin() + 500.0 * 15.0_f64.to_radians().cos();
        assert!(
            (sampled[0] - expected).abs() < 150.0,
            "sampled={} expected={}",
            sampled[0],
            expected
        );

        // Vector GeoJSON + GPKG + SCC + CSV + VTP exports
        let craters = vec![ExportCraterRecord::circular(
            1, 15.0, 10.0, 42_000.0, 3_100.0, 0.05, 3800.0, "complex",
        )];
        let geojson_p = dir.join("craters.geojson");
        export_craters_ogr(
            &geojson_p, "GeoJSON", "observed", "Moon", r_moon, &craters, 36,
        )
        .unwrap();
        assert!(geojson_p.exists());

        let gpkg_p = dir.join("craters.gpkg");
        export_craters_ogr(&gpkg_p, "GPKG", "observed", "Moon", r_moon, &craters, 36).unwrap();
        assert!(gpkg_p.exists());

        let scc_p = dir.join("craters.scc");
        export_craters_scc(&scc_p, "Moon", r_moon, None, 1.0e12, &craters).unwrap();
        assert!(scc_p.exists());

        let csv_p = dir.join("craters.csv");
        let special_craters = vec![
            ExportCraterRecord::circular(1, 15.0, 10.0, 42_000.0, 3_100.0, 0.05, 3800.0, "complex"),
            ExportCraterRecord::circular(
                2,
                -20.0,
                5.0,
                18_000.0,
                1_500.0,
                0.02,
                2500.0,
                "complex, \"terraced\"",
            ),
        ];
        export_craters_csv(&csv_p, &special_craters).unwrap();
        let csv_txt = fs::read_to_string(&csv_p).unwrap();
        assert!(csv_txt.contains(",complex\n"));
        assert!(csv_txt.contains(",\"complex, \"\"terraced\"\"\"\n"));

        let vtp_p = dir.join("mesh.vtp");
        export_mesh_vtp(
            &vtp_p,
            &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            &[[0, 1, 2]],
            &[("elev", &[1.0, 2.0, 3.0])],
        )
        .unwrap();
        assert!(vtp_p.exists());

        let _ = fs::remove_dir_all(&dir);
    }
}
