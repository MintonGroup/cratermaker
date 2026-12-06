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
    let nrows = node_face_connectivity.nrows().min(n_node);
    let mut vals: Vec<f64> = (0..nrows)
        .into_par_iter()
        .with_min_len(2048)
        .map(|node_id| {
            let row = node_face_connectivity.row(node_id);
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
                weighted_sum / area_sum
            } else {
                0.0
            }
        })
        .collect();
    if vals.len() < n_node {
        vals.resize(n_node, 0.0);
    }

    Ok(Array1::from_vec(vals))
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
    turbulence_noise_conserved(
        x,
        y,
        z,
        noise_height,
        noise_width,
        freq,
        pers,
        anchor,
        seed,
        None,
    )
}

/// Computes 3D multi-octave rotated simplex turbulence noise in a single parallel pass over points,
/// optionally subtracting the area-weighted mean when `face_area` is supplied.
#[allow(clippy::too_many_arguments)]
pub fn turbulence_noise_conserved(
    x: ArrayView1<'_, f64>,
    y: ArrayView1<'_, f64>,
    z: ArrayView1<'_, f64>,
    noise_height: f64,
    noise_width: f64,
    freq: f64,
    pers: f64,
    anchor: ArrayView2<'_, f64>,
    seed: u32,
    face_area: Option<ArrayView1<'_, f64>>,
) -> ArrayResult {
    let n_points = x.len();
    if y.len() != n_points || z.len() != n_points {
        return Err(CratermakerError::DimensionMismatch(
            "x, y, and z must have the same length".into(),
        ));
    }
    if let Some(area) = face_area
        && area.len() > n_points
    {
        return Err(CratermakerError::DimensionMismatch(
            "face_area length cannot exceed x, y, z length".into(),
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
    let num_octaves = anchor.nrows();
    let mut norm = 0.5;
    let base = SuperSimplex::new(seed);
    let octaves: Vec<(RotatePoint<ScalePoint<SuperSimplex>>, f64)> = (0..num_octaves)
        .map(|oct| {
            let spatial_fac = freq.powi(oct as i32) / noise_width;
            let noise_mag = pers.powi(oct as i32);
            norm += 0.5 * noise_mag;
            let scaled = ScalePoint::new(base).set_scale(spatial_fac);
            let rotated = RotatePoint::new(scaled).set_angles(
                anchor[[oct, 0]],
                anchor[[oct, 1]],
                anchor[[oct, 2]],
                0.0,
            );
            (rotated, noise_mag)
        })
        .collect();

    let scale = noise_height / norm;
    let mut values = vec![0.0_f64; n_points];
    values
        .par_iter_mut()
        .with_min_len(512)
        .enumerate()
        .for_each(|(i, dst)| {
            let pt = [x[i], y[i], z[i]];
            let mut sum = 0.0_f64;
            for (source, mag) in &octaves {
                sum += source.get(pt) * *mag;
            }
            *dst = sum * scale;
        });

    if let Some(area) = face_area {
        let mut weighted_sum = 0.0_f64;
        let mut total_area = 0.0_f64;
        for (&val, &a) in values.iter().zip(area.iter()) {
            weighted_sum += val * a;
            total_area += a;
        }
        if total_area > 0.0 {
            let offset = weighted_sum / total_area;
            for val in &mut values {
                *val -= offset;
            }
        }
    }

    Ok(Array1::from_vec(values))
}

#[cfg(test)]
mod tests {
    use super::*;
    use ndarray::array;

    #[test]
    fn turbulence_noise_conserves_weighted_mean_and_validates_inputs() {
        let x = array![1.0, -1.0, 0.0, 0.0, 0.5, -0.5];
        let y = array![0.0, 0.0, 1.0, -1.0, 0.5, -0.5];
        let z = array![
            0.0,
            0.0,
            0.0,
            0.0,
            std::f64::consts::FRAC_1_SQRT_2,
            -std::f64::consts::FRAC_1_SQRT_2
        ];
        let areas = array![1.0, 2.0, 3.0, 4.0, 1.5, 2.5];
        let anchor = array![[0.1, 0.2, 0.3], [1.1, 1.2, 1.3], [2.1, 2.2, 2.3]];

        let n1 = turbulence_noise_conserved(
            x.view(),
            y.view(),
            z.view(),
            100.0,
            0.5,
            2.0,
            0.5,
            anchor.view(),
            42,
            Some(areas.view()),
        )
        .unwrap();
        let n2 = turbulence_noise_conserved(
            x.view(),
            y.view(),
            z.view(),
            100.0,
            0.5,
            2.0,
            0.5,
            anchor.view(),
            42,
            Some(areas.view()),
        )
        .unwrap();
        assert_eq!(n1, n2);
        let weighted_mean = (&n1 * &areas).sum() / areas.sum();
        assert!(weighted_mean.abs() < 1e-12);

        // Prefix face_area (e.g. n_face < n_face + n_node) zeroes weighted mean over faces
        let face_prefix = areas.slice(s![..4]);
        let n_prefix = turbulence_noise_conserved(
            x.view(),
            y.view(),
            z.view(),
            100.0,
            0.5,
            2.0,
            0.5,
            anchor.view(),
            42,
            Some(face_prefix),
        )
        .unwrap();
        let prefix_mean = (&n_prefix.slice(s![..4]) * &face_prefix).sum() / face_prefix.sum();
        assert!(prefix_mean.abs() < 1e-12);

        // Zero or negative noise_width is rejected
        assert!(
            turbulence_noise(
                x.view(),
                y.view(),
                z.view(),
                100.0,
                0.0,
                2.0,
                0.5,
                anchor.view(),
                42,
            )
            .is_err()
        );
    }
}
