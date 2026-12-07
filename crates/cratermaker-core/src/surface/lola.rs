//! Selection of NASA PDS lunar DEM files (LOLA GDR and SLDEM2015) covering a region at a resolution.
//!
//! Returns the URLs of the PDS4 labels (`.xml`) of the files to read; GDAL opens them over the network
//! with `/vsicurl/` range reads. Used by `DataSurface` when no DEM files are given, by the Python
//! `DataComposer`, and by the GUI.

use crate::{CratermakerError, Result};
use std::f64::consts::PI;

/// Reference radius of the LOLA products (m).
pub const LOLA_LUNAR_RADIUS_M: f64 = 1_737_400.0;

const LOLA_CYLINDRICAL_URL: &str = "https://pds-geosciences.wustl.edu/lro/lro-l-lola-3-rdr-v1/lrolol_1xxx/data/lola_gdr/cylindrical/float_img/";
const LOLA_POLAR_URL: &str = "https://pds-geosciences.wustl.edu/lro/lro-l-lola-3-rdr-v1/lrolol_1xxx/data/lola_gdr/polar/float_img/";
const SLDEM_GLOBAL_URL: &str = "https://pds-geosciences.wustl.edu/lro/lro-l-lola-3-rdr-v1/lrolol_1xxx/data/sldem2015/global/float_img/";
const SLDEM_TILE_URL: &str = "https://pds-geosciences.wustl.edu/lro/lro-l-lola-3-rdr-v1/lrolol_1xxx/data/sldem2015/tiles/float_img/";

/// Resolutions (pixels per degree) of the cylindrical LOLA GDR and SLDEM2015 products.
const CYLINDRICAL_RESOLUTIONS: [u32; 6] = [4, 16, 64, 128, 256, 512];
/// Resolutions (m per pixel) of the polar LOLA GDR products, and the lowest latitude each covers.
const POLAR_RESOLUTIONS: [u32; 12] = [400, 240, 200, 120, 100, 80, 60, 40, 30, 20, 10, 5];
const POLAR_MIN_LAT: [f64; 12] = [
    45.0, 60.0, 45.0, 60.0, 45.0, 80.0, 60.0, 80.0, 75.0, 80.0, 85.0, 87.5,
];

/// Source of the cylindrical DEM: Kaguya/LOLA SLDEM2015 or the LOLA-only LDEM.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LolaDemSource {
    Sldem,
    Ldem,
}

/// Convert between a resolution in pixels per degree and one in metres per pixel (either way).
pub fn convert_deg2m_res(inres: f64, radius_m: f64) -> f64 {
    PI / 180.0 * radius_m / inres
}

/// Index of the first entry of `values` closest to `target` (`numpy.argmin` of the distances).
fn closest_index<T: Copy + Into<f64>>(values: &[T], target: f64) -> usize {
    let mut best = 0;
    for (i, &v) in values.iter().enumerate() {
        if (target - v.into()).abs() < (target - values[best].into()).abs() {
            best = i;
        }
    }
    best
}

/// File name part `<latlo><n|s>_<lathi><n|s>_<lonlo>_<lonhi>` of the tile containing `location`.
fn dem_file_suffix(
    pds_file_resolution: u32,
    location: (f64, f64),
    boundary_offset: (i32, i32),
    dem_src: LolaDemSource,
) -> Result<String> {
    let lon = if location.0 < 0.0 {
        location.0 + 360.0
    } else {
        location.0
    };
    let lat = location.1;
    let (dlon, dlat) = match (dem_src, pds_file_resolution) {
        (LolaDemSource::Sldem, 512) => (45.0, 30.0),
        (LolaDemSource::Sldem, 256) => (120.0, 60.0),
        (LolaDemSource::Ldem, 512) => (90.0, 45.0),
        (LolaDemSource::Ldem, 256) => (180.0, 90.0),
        _ => {
            return Err(CratermakerError::InvalidInput(format!(
                "No tiled {dem_src:?} product at {pds_file_resolution} pixels per degree"
            )));
        }
    };

    let north = lat + f64::from(boundary_offset.1) * dlat > 0.0;
    let latdir = if north { 'n' } else { 's' };
    let latval = (lat / dlat).abs() + f64::from(boundary_offset.1);
    // `as i64` truncates toward zero, like Python's int().
    let (mut latlo, mut lathi) = if north {
        let lo = ((latval - 1.0).ceil() * dlat) as i64;
        (lo, (lo as f64 + dlat) as i64)
    } else {
        let hi = ((latval + 1.0).floor() * dlat) as i64;
        ((hi as f64 - dlat) as i64, hi)
    };

    let mut lonval = (lon / dlon).abs() + f64::from(boundary_offset.0);
    // Pole crossing, so flip the longitudes by 180 degrees.
    if lathi > 90 || latlo > 90 {
        lathi = 90;
        latlo = (lathi as f64 - dlat) as i64;
        lonval += 180.0 / dlon;
    }
    let lonlo = ((lonval.floor() * dlon) as i64).rem_euclid(360);
    let lonhi = (lonlo as f64 + dlon) as i64;

    if (north && latlo > lathi) || (!north && latlo < lathi) {
        std::mem::swap(&mut latlo, &mut lathi);
    }

    Ok(
        if pds_file_resolution == 512 || dem_src == LolaDemSource::Ldem {
            format!("{latlo:02}{latdir}_{lathi:02}{latdir}_{lonlo:03}_{lonhi:03}")
        } else {
            format!("{latlo}{latdir}_{lathi}{latdir}_{lonlo:03}_{lonhi:03}")
        },
    )
}

/// URL of the cylindrical LOLA or SLDEM2015 file at `pds_file_resolution` (pixels per degree)
/// containing `location` (`(lon, lat)` in degrees), for latitudes within the product's coverage.
///
/// `boundary_offset` moves to a neighbouring tile, `(lon tiles, lat tiles)`.
pub fn lola_cylindrical_url(
    pds_file_resolution: u32,
    location: (f64, f64),
    boundary_offset: (i32, i32),
    dem_src: LolaDemSource,
) -> Result<String> {
    let res = pds_file_resolution;
    match dem_src {
        LolaDemSource::Sldem if res >= 256 => Ok(format!(
            "{SLDEM_TILE_URL}sldem2015_{res}_{}_float.xml",
            dem_file_suffix(res, location, boundary_offset, dem_src)?
        )),
        LolaDemSource::Sldem if res == 128 => Ok(format!(
            "{SLDEM_GLOBAL_URL}sldem2015_{res}_60s_60n_000_360_float.xml"
        )),
        LolaDemSource::Sldem => Err(CratermakerError::InvalidInput(format!(
            "No SLDEM2015 product at {res} pixels per degree"
        ))),
        LolaDemSource::Ldem if res >= 256 => Ok(format!(
            "{LOLA_CYLINDRICAL_URL}ldem_{res}_{}_float.xml",
            dem_file_suffix(res, location, boundary_offset, dem_src)?
        )),
        LolaDemSource::Ldem => Ok(format!("{LOLA_CYLINDRICAL_URL}ldem_{res}_float.xml")),
    }
}

/// Cylindrical LOLA/SLDEM2015 files covering `lat_range` x `lon_range` (degrees) at the available
/// resolution closest to `resolution` (pixels per degree).
///
/// Returns the file URLs and their pixel size in metres.
pub fn lola_cylindrical_files(
    resolution: f64,
    lat_range: (f64, f64),
    lon_range: (f64, f64),
) -> Result<(Vec<String>, f64)> {
    let pds_file_resolution =
        CYLINDRICAL_RESOLUTIONS[closest_index(&CYLINDRICAL_RESOLUTIONS, resolution)];
    let pix = convert_deg2m_res(f64::from(pds_file_resolution), LOLA_LUNAR_RADIUS_M);

    let (lat_min, lat_max) = lat_range;
    let (lon_min, lon_max) = lon_range;
    let center = ((lon_min + lon_max) / 2.0, (lat_min + lat_max) / 2.0);
    let dem_src = if pds_file_resolution >= 256 && lat_min.abs() <= 60.0 && lat_max.abs() <= 60.0 {
        LolaDemSource::Sldem
    } else {
        LolaDemSource::Ldem
    };

    let mut files = vec![lola_cylindrical_url(
        pds_file_resolution,
        center,
        (0, 0),
        dem_src,
    )?];
    if pds_file_resolution >= 256 {
        for corner in [
            (lon_min, lat_min),
            (lon_min, lat_max),
            (lon_max, lat_min),
            (lon_max, lat_max),
        ] {
            let url = lola_cylindrical_url(pds_file_resolution, corner, (0, 0), dem_src)?;
            if !files.contains(&url) {
                files.push(url);
            }
        }
    }
    Ok((files, pix))
}

/// The polar LOLA file covering `lat_range` (degrees; the pole is the one `lat_range.0` is nearer)
/// at the available resolution closest to `resolution` (m per pixel).
///
/// Returns the file URL and its pixel size in metres.
pub fn lola_polar_files(resolution: f64, lat_range: (f64, f64)) -> Result<(Vec<String>, f64)> {
    // In the north the lower latitude bound sets the coverage needed; in the south, the upper.
    let (pole, coverage_lat) = if lat_range.0 > 0.0 {
        ('n', lat_range.0)
    } else {
        ('s', lat_range.1)
    };
    let valid: Vec<(u32, f64)> = POLAR_RESOLUTIONS
        .iter()
        .zip(POLAR_MIN_LAT)
        .filter(|&(_, min_lat)| coverage_lat.abs() >= min_lat)
        .map(|(&res, min_lat)| (res, min_lat))
        .collect();
    if valid.is_empty() {
        return Err(CratermakerError::InvalidInput(
            "No available LOLA polar DEM files cover the requested latitude range.".into(),
        ));
    }
    let resolutions: Vec<u32> = valid.iter().map(|&(res, _)| res).collect();
    let (res, min_lat) = valid[closest_index(&resolutions, resolution)];
    let lat_label = if min_lat == 87.5 {
        "875".to_string()
    } else {
        format!("{}", min_lat as i64)
    };
    Ok((
        vec![format!(
            "{LOLA_POLAR_URL}ldem_{lat_label}{pole}_{res}m_float.xml"
        )],
        f64::from(res),
    ))
}

/// LOLA/SLDEM2015 files covering `lat_range` x `lon_range` (degrees) at about `pix` metres per pixel:
/// polar products for high-resolution regions entirely poleward of 60 degrees, cylindrical ones
/// otherwise.
///
/// Returns the file URLs and their pixel size in metres.
pub fn lola_dem_file_list(
    pix: f64,
    lat_range: (f64, f64),
    lon_range: (f64, f64),
) -> Result<(Vec<String>, f64)> {
    let target_pds_resolution = convert_deg2m_res(pix, LOLA_LUNAR_RADIUS_M);
    let (lat0, lat1) = lat_range;
    let polar = (lat0 < -60.0 && lat1 < -60.0) || (lat0 > 60.0 && lat1 > 60.0);
    if target_pds_resolution > 10.0 && polar {
        lola_polar_files(pix, lat_range)
    } else {
        lola_cylindrical_files(target_pds_resolution, lat_range, lon_range)
    }
}

/// The global LOLA DEM used for the superdomain of a `DataSurface` when none is given: about a tenth
/// of `superdomain_scale_factor * pix`, but no finer than 128 pixels per degree.
pub fn default_superdomain_dem_url(
    superdomain_scale_factor: f64,
    pix: f64,
    target_radius_m: f64,
) -> Result<String> {
    let min_global_pix = PI / 180.0 * target_radius_m / 128.0;
    let sdpix = (superdomain_scale_factor * pix / 10.0).max(min_global_pix);
    let (files, _) = lola_dem_file_list(sdpix, (-90.0, 90.0), (-180.0, 180.0))?;
    Ok(files
        .into_iter()
        .next()
        .expect("lola_dem_file_list returns at least one file"))
}

#[cfg(test)]
mod tests {
    use super::*;

    // Expected values were produced by the Python implementation this module replaced
    // (cratermaker.components.surface.composer.DataComposer, v2026.12.0).

    #[test]
    fn kepler_region_at_200m_uses_the_global_ldem_128() {
        let (files, pix) = lola_dem_file_list(200.0, (6.47, 9.77), (320.33, 323.66)).unwrap();
        assert_eq!(
            files,
            vec![format!("{LOLA_CYLINDRICAL_URL}ldem_128_float.xml")]
        );
        assert!((pix - 236.901_175_188_667_82).abs() < 1e-9, "{pix}");
    }

    #[test]
    fn bandfield_region_at_35m_uses_one_sldem_tile() {
        let (files, _) =
            lola_dem_file_list(35.449_077, (-6.054, -4.736), (90.104, 91.427)).unwrap();
        assert_eq!(
            files,
            vec![format!(
                "{SLDEM_TILE_URL}sldem2015_512_30s_00s_090_135_float.xml"
            )]
        );
    }

    #[test]
    fn polar_regions_use_polar_products() {
        let (files, pix) = lola_dem_file_list(20.0, (-89.0, -87.0), (-180.0, 180.0)).unwrap();
        assert_eq!(
            files,
            vec![format!("{LOLA_POLAR_URL}ldem_80s_20m_float.xml")]
        );
        assert_eq!(pix, 20.0);
        assert!(lola_polar_files(5.0, (10.0, 20.0)).is_err());
    }

    #[test]
    fn default_superdomain_dem_is_the_coarsest_global_ldem() {
        let url = default_superdomain_dem_url(139_709.695, 35.449, 1_737_400.0).unwrap();
        assert_eq!(url, format!("{LOLA_CYLINDRICAL_URL}ldem_4_float.xml"));
    }
}
