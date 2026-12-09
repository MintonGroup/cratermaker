//! Core crater geometry and metadata structure.

/// Core parameters and measured attributes of a single impact crater.
#[derive(Clone, Debug, Default)]
pub struct Crater {
    /// Deterministic 64-bit crater identifier ([`crater_id`]).
    pub id: u64,
    /// Geometric-mean final rim-crest diameter at formation (m).
    pub diameter: f64,
    /// Geometric-mean final rim-crest radius at formation (m).
    pub radius: f64,
    /// Rim-crest semimajor axis at formation (m).
    pub semimajor_axis: f64,
    /// Rim-crest semiminor axis at formation (m).
    pub semiminor_axis: f64,
    /// Azimuthal orientation of the semimajor axis (degrees clockwise from north).
    pub orientation: f64,
    /// Transient cavity diameter prior to gravitational collapse (m).
    pub transient_diameter: f64,
    /// Impactor diameter (m).
    pub projectile_diameter: f64,
    /// Impact velocity at the target surface (m/s).
    pub projectile_velocity: f64,
    /// Impact angle measured from the local horizontal (degrees).
    pub projectile_angle: f64,
    /// Impactor bulk density (`kg/m^3`).
    pub projectile_density: f64,
    /// Center `(longitude_deg, latitude_deg)` at formation.
    pub location: (f64, f64),
    /// Morphological regime label (e.g. `"simple"`, `"complex"`, `"peakring"`, `"multiring"`).
    pub morphology_type: String,
    /// Measured rim-crest semimajor axis on the evolved surface (m).
    pub measured_semimajor_axis: f64,
    /// Measured rim-crest semiminor axis on the evolved surface (m).
    pub measured_semiminor_axis: f64,
    /// Measured orientation of the semimajor axis (degrees).
    pub measured_orientation: f64,
    /// Measured geometric-mean rim-crest diameter on the evolved surface (m).
    pub measured_diameter: f64,
    /// Measured geometric-mean rim-crest radius on the evolved surface (m).
    pub measured_radius: f64,
    /// Measured center `(longitude_deg, latitude_deg)` on the evolved surface.
    pub measured_location: (f64, f64),
    /// Emplacement age (My before present), if assigned.
    pub time: Option<f64>,
}

/// The fields that identify a crater, in the order [`crater_id`] takes them.
pub const CRATER_ID_FIELDS: [&str; 11] = [
    "time",
    "semimajor_axis",
    "projectile_angle",
    "longitude",
    "latitude",
    "orientation",
    "transient_diameter",
    "projectile_diameter",
    "projectile_velocity",
    "projectile_mass",
    "semiminor_axis",
];

use crate::{CratermakerError, Result};
use ndarray::ArrayView2;

/// The 64-bit id of a crater: the XXH3 hash of the bit patterns of its identifying fields ([`CRATER_ID_FIELDS`]).
///
/// Each field that is set contributes its position and its little-endian bytes, so a field that is not set is not
/// confused with another. Craters with identical fields have the same id; distinct craters collide with a
/// probability of about 2^-64 per pair.
pub fn crater_id(values: &[Option<f64>]) -> u64 {
    if values.len() <= CRATER_ID_FIELDS.len() {
        let mut buf = [0u8; CRATER_ID_FIELDS.len() * 9];
        let mut len = 0usize;
        for (i, v) in values.iter().enumerate() {
            if let Some(v) = v {
                buf[len] = i as u8;
                buf[len + 1..len + 9].copy_from_slice(&v.to_le_bytes());
                len += 9;
            }
        }
        xxhash_rust::xxh3::xxh3_64(&buf[..len])
    } else {
        let mut bytes = Vec::with_capacity(values.len() * 9);
        for (i, v) in values.iter().enumerate() {
            if let Some(v) = v {
                bytes.push(i as u8);
                bytes.extend_from_slice(&v.to_le_bytes());
            }
        }
        xxhash_rust::xxh3::xxh3_64(&bytes)
    }
}

/// Compute 64-bit crater IDs for a batch of `(n_craters, CRATER_ID_FIELDS.len())` rows (`NaN` marks unset fields).
pub fn crater_ids_batch(values: ArrayView2<'_, f64>) -> Result<Vec<u64>> {
    let n_fields = CRATER_ID_FIELDS.len();
    if values.ncols() != n_fields {
        return Err(CratermakerError::DimensionMismatch(format!(
            "crater_ids needs {n_fields} columns, not {}",
            values.ncols()
        )));
    }
    let mut ids = Vec::with_capacity(values.nrows());
    let mut buf = [0u8; CRATER_ID_FIELDS.len() * 9];
    for row in values.rows() {
        let mut len = 0usize;
        for (i, &v) in row.iter().enumerate() {
            if !v.is_nan() {
                buf[len] = i as u8;
                buf[len + 1..len + 9].copy_from_slice(&v.to_le_bytes());
                len += 9;
            }
        }
        ids.push(xxhash_rust::xxh3::xxh3_64(&buf[..len]));
    }
    Ok(ids)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn crater_id_depends_on_values_and_positions() {
        let a = crater_id(&[Some(1.0), Some(2.0), None]);
        assert_eq!(a, crater_id(&[Some(1.0), Some(2.0), None]));
        assert_ne!(a, crater_id(&[Some(1.0), None, Some(2.0)]));
        assert_ne!(a, crater_id(&[Some(1.0), Some(2.0000000000000004), None]));
    }
}
