//! Core crater geometry and metadata structure.

/// Core parameters and measured attributes of a single impact crater.
#[derive(Clone, Debug)]
pub struct Crater {
    pub id: u64,
    pub diameter: f64,
    pub radius: f64,
    pub semimajor_axis: f64,
    pub semiminor_axis: f64,
    pub orientation: f64,
    pub transient_diameter: f64,
    pub projectile_diameter: f64,
    pub projectile_velocity: f64,
    pub projectile_angle: f64,
    pub projectile_density: f64,
    pub location: (f64, f64),
    pub morphology_type: String,
    pub measured_semimajor_axis: f64,
    pub measured_semiminor_axis: f64,
    pub measured_orientation: f64,
    pub measured_diameter: f64,
    pub measured_radius: f64,
    pub measured_location: (f64, f64),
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

/// The 64-bit id of a crater: the XXH3 hash of the bit patterns of its identifying fields ([`CRATER_ID_FIELDS`]).
///
/// Each field that is set contributes its position and its little-endian bytes, so a field that is not set is not
/// confused with another. Craters with identical fields have the same id; distinct craters collide with a
/// probability of about 2^-64 per pair.
pub fn crater_id(values: &[Option<f64>]) -> u64 {
    let mut bytes = Vec::with_capacity(values.len() * 9);
    for (i, v) in values.iter().enumerate() {
        if let Some(v) = v {
            bytes.push(i as u8);
            bytes.extend_from_slice(&v.to_le_bytes());
        }
    }
    xxhash_rust::xxh3::xxh3_64(&bytes)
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
