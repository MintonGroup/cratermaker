//! Area-weighted face-to-node elevation interpolation and 3-D simplex turbulence.

use super::LocalSurfaceView;
use crate::{ArrayResult, CratermakerError};
use ndarray::prelude::*;
use noise::{NoiseFn, RotatePoint, ScalePoint, SuperSimplex};
use rayon::prelude::*;

/// Computes node elevations as area-weighted averages of adjacent face elevations directly from mesh arrays.
pub fn interpolate_node_elevation(
    n_node: usize,
    node_face_connectivity: ArrayView2<'_, i64>,
    face_elevation: ArrayView1<'_, f64>,
    face_area: ArrayView1<'_, f64>,
) -> ArrayResult {
    let n_face = face_elevation.len();
    let mut result = Array1::<f64>::zeros(n_node);

    for (node_id, row) in node_face_connectivity.outer_iter().enumerate() {
        let mut weighted_sum = 0.0;
        let mut area_sum = 0.0;

        for &face_id in row.iter() {
            if face_id < 0 || face_id as usize >= n_face {
                continue;
            }
            let f = face_id as usize;
            weighted_sum += face_elevation[f] * face_area[f];
            area_sum += face_area[f];
        }

        if area_sum > 0.0 {
            result[node_id] = weighted_sum / area_sum;
        }
    }

    Ok(result)
}

/// Computes node elevations as area-weighted averages of adjacent face elevations.
///
/// # Arguments
///
/// * `region` - A LocalSurfaceView object representing the local mesh region.
///
/// # Returns
///
/// A 1D array of node elevations.
///
pub fn interpolate_node_elevation_from_faces(region: &LocalSurfaceView<'_>) -> ArrayResult {
    interpolate_node_elevation(
        region.n_node,
        region.node_face_connectivity,
        region.face_elevation,
        region.face_area,
    )
}

/// Computes 3D turbulence noise using multi-octave rotated simplex noise.
///
/// This function generates noise values over 3D positions defined by the arrays `x`, `y`, and `z`,
/// using a fractal sum of multiple noise octaves. Each octave is scaled by `freq^i` and `pers^i`,
/// and spatially rotated using the axis-angle values provided in `anchor`.
///
/// The result is normalized and scaled by `noise_height`.
///
/// # Arguments
/// * `x`, `y`, `z` - 1D arrays of the same length giving 3D positions.
/// * `noise_height` - Final amplitude scaling factor.
/// * `noise_width` - Base spatial scale (inverse frequency) of noise.
/// * `freq` - Frequency multiplier per octave (e.g., 2.0).
/// * `pers` - Amplitude multiplier per octave (e.g., 0.5).
/// * `anchor` - 2D array (num_octaves x 3) with rotation axis (x, y, z) per octave.
/// * `seed` - Seed for the noise generator.
///
/// # Returns
/// A 1D array of noise values, one per input coordinate triplet.
#[allow(clippy::too_many_arguments)]
pub fn turbulence_noise(
    x: ArrayView1<'_, f64>,
    y: ArrayView1<'_, f64>,
    z: ArrayView1<'_, f64>,
    noise_height: f64,
    noise_width: f64,
    freq: f64,
    pers: f64,
    anchor: ArrayView2<'_, f64>,
    seed: u32,
) -> ArrayResult {
    let n_points = x.len();
    if y.len() != n_points || z.len() != n_points {
        return Err(CratermakerError::DimensionMismatch(
            "x, y, and z must have the same length".into(),
        ));
    }
    if anchor.ncols() < 3 {
        return Err(CratermakerError::DimensionMismatch(
            "anchor must have shape (num_octaves, 3)".into(),
        ));
    }
    if !(noise_width > 0.0 && noise_width.is_finite()) {
        return Err(CratermakerError::InvalidInput(
            "noise_width must be positive and finite".into(),
        ));
    }
    let mut result = Array1::<f64>::zeros(n_points);
    let num_octaves = anchor.nrows();

    let mut norm = 0.5;
    for i in 0..num_octaves {
        let spatial_fac = freq.powi(i as i32) / noise_width;
        let noise_mag = pers.powi(i as i32);
        let rot_x = anchor[[i, 0]];
        let rot_y = anchor[[i, 1]];
        let rot_z = anchor[[i, 2]];
        norm += 0.5 * noise_mag;

        //let noise_source = Source::simplex(32345142).scale([spatial_fac, spatial_fac, spatial_fac]).rotate([rot_x,rot_y,rot_z]);
        let base = SuperSimplex::new(seed);
        let scaled = ScalePoint::new(base).set_scale(spatial_fac);
        let noise_source = RotatePoint::new(scaled).set_angles(rot_x, rot_y, rot_z, 0.0);

        let noise_values: Vec<f64> = (0..n_points)
            .into_par_iter()
            .map(|i| {
                let xv = x[i];
                let yv = y[i];
                let zv = z[i];
                noise_source.get([xv, yv, zv]) * noise_mag
            })
            .collect();
        for (r, &val) in result.iter_mut().zip(noise_values.iter()) {
            *r += val;
        }
    }

    for val in result.iter_mut() {
        *val *= noise_height / norm;
    }

    Ok(result)
}

