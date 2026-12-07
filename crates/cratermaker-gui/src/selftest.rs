//! `cratermaker-gui --self-test`: check, without opening a window, that the GDAL / PROJ runtime this
//! executable was built against is complete and that its bundled resources are found.
//!
//! The wheel and installer builds run this on clean machines, so a missing driver, data file or
//! certificate bundle fails the build instead of surfacing later in a user's session.

use std::ffi::{CStr, CString};
use std::path::Path;

use cratermaker_core::gis::{
    planetary_geographic_wkt, planetary_local_aeqd_wkt, spatial_ref_from_wkt,
};
use cratermaker_core::morphology::realmoon_texture::HfieldModel;
use gdal::spatial_ref::{CoordTransform, SpatialRef};
use gdal::{Dataset, DriverManager};

/// GDAL drivers the GUI relies on: simulation I/O and export (GTiff, MEM, VRT, GPKG, GeoJSON,
/// ESRI Shapefile), the hfield model (netCDF), planetary data products (PDS, PDS4, ISIS3,
/// JP2OpenJPEG, PNG, JPEG), and remote reads over HTTP(S) (HTTP needs GDAL built with curl).
pub const REQUIRED_DRIVERS: &[&str] = &[
    "GTiff",
    "MEM",
    "VRT",
    "GPKG",
    "GeoJSON",
    "ESRI Shapefile",
    "netCDF",
    "PDS",
    "PDS4",
    "ISIS3",
    "JP2OpenJPEG",
    "PNG",
    "JPEG",
    "HTTP",
];

/// Run every check, printing one line per check, and return an error naming the failed checks.
///
/// When `url` is given, also open that remote raster through GDAL's `/vsicurl/` reader, which
/// exercises curl, TLS and the certificate bundle.
pub fn run(url: Option<&str>) -> Result<(), String> {
    let mut report = Report::default();
    println!("cratermaker-gui {}", env!("CARGO_PKG_VERSION"));

    report.check("GDAL", Ok(gdal::version::version_info("--version")));
    report.check("PROJ", Ok(proj_version()));
    for name in REQUIRED_DRIVERS {
        report.check(
            &format!("driver {name}"),
            DriverManager::get_driver_by_name(name)
                .map(|_| "available".to_string())
                .map_err(|e| e.to_string()),
        );
    }
    report.check("GDAL data files", gdal_data_file("gdalvrt.xsd"));
    report.check("PROJ database", proj_database());
    report.check(
        "hfield model",
        HfieldModel::default_model_path()
            .ok_or_else(|| "hfield_model.nc not found".to_string())
            .and_then(|path| {
                HfieldModel::from_nc_file(&path)
                    .map(|_| format!("loaded {}", path.display()))
                    .map_err(|e| format!("{}: {e}", path.display()))
            }),
    );
    // The CA bundle settings GDAL will use for HTTPS (configuration option or environment variable).
    for key in ["GDAL_CURL_CA_BUNDLE", "CURL_CA_BUNDLE", "SSL_CERT_FILE"] {
        if let Ok(value) = gdal::config::get_config_option(key, "")
            && !value.is_empty()
        {
            println!("info {key}={value}");
        }
    }
    if let Some(url) = url {
        report.check("remote read", remote_read(url));
    }

    report.finish()
}

#[derive(Default)]
struct Report {
    failed: Vec<String>,
}

impl Report {
    fn check(&mut self, name: &str, result: Result<String, String>) {
        match result {
            Ok(detail) => println!("ok   {name}: {detail}"),
            Err(err) => {
                println!("FAIL {name}: {err}");
                self.failed.push(name.to_string());
            }
        }
    }

    fn finish(self) -> Result<(), String> {
        if self.failed.is_empty() {
            println!("All self-test checks passed.");
            Ok(())
        } else {
            Err(format!("Self-test failed: {}", self.failed.join(", ")))
        }
    }
}

fn proj_version() -> String {
    let (mut major, mut minor, mut patch) = (0, 0, 0);
    // SAFETY: OSRGetPROJVersion only writes the three integers it is given.
    unsafe { gdal_sys::OSRGetPROJVersion(&mut major, &mut minor, &mut patch) };
    format!("{major}.{minor}.{patch}")
}

/// Locate one of GDAL's data files through GDAL's own search (the `GDAL_DATA` setting first).
fn gdal_data_file(name: &str) -> Result<String, String> {
    let class = CString::new("gdal").expect("static string");
    let file = CString::new(name).map_err(|e| e.to_string())?;
    // SAFETY: both arguments are valid NUL-terminated strings; CPLFindFile returns either NULL or
    // a pointer to a string owned by GDAL, which is copied before any other GDAL call.
    let found = unsafe { gdal_sys::CPLFindFile(class.as_ptr(), file.as_ptr()) };
    if found.is_null() {
        return Err(format!(
            "{name} not found (GDAL_DATA is not set to a GDAL data directory)"
        ));
    }
    // SAFETY: non-NULL pointer to a NUL-terminated string owned by GDAL (see above).
    let path = unsafe { CStr::from_ptr(found) }
        .to_string_lossy()
        .into_owned();
    if Path::new(&path).is_file() {
        Ok(path)
    } else {
        Err(format!("GDAL reported {path}, which does not exist"))
    }
}

/// Look up an EPSG code (needs proj.db) and transform a point between planetary coordinate systems.
fn proj_database() -> Result<String, String> {
    SpatialRef::from_epsg(4326).map_err(|e| format!("EPSG:4326 lookup failed: {e}"))?;
    let radius_m = 1_737_400.0;
    let geographic = spatial_ref_from_wkt(&planetary_geographic_wkt("Moon", radius_m))
        .map_err(|e| e.to_string())?;
    let local = spatial_ref_from_wkt(&planetary_local_aeqd_wkt("Moon", radius_m, 10.0, 20.0))
        .map_err(|e| e.to_string())?;
    let transform = CoordTransform::new(&geographic, &local).map_err(|e| e.to_string())?;
    let (mut x, mut y, mut z) = ([10.0], [20.0], [0.0]);
    transform
        .transform_coords(&mut x, &mut y, &mut z)
        .map_err(|e| e.to_string())?;
    if x[0].abs() > 1e-3 || y[0].abs() > 1e-3 {
        return Err(format!(
            "projection center mapped to ({}, {}) instead of (0, 0)",
            x[0], y[0]
        ));
    }
    Ok("EPSG lookup and planetary transform succeeded".to_string())
}

fn remote_read(url: &str) -> Result<String, String> {
    let path = if url.starts_with("/vsi") {
        url.to_string()
    } else {
        format!("/vsicurl/{url}")
    };
    let dataset = Dataset::open(&path).map_err(|e| format!("{path}: {e}"))?;
    let (width, height) = dataset.raster_size();
    Ok(format!(
        "{path} ({} driver, {width} x {height})",
        dataset.driver().short_name()
    ))
}
