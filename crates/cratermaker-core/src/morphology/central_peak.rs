//! Central peaks and peak rings: a patchy population of columns with flanks at the critical slope.
//!
//! Turbulence noise evaluated at each face of the crater (in the plane about the crater center) is used as an indicator: where
//! it is more than `threshold` standard deviations above its mean, the face is a column, raised to the height of a Gaussian
//! envelope (centered, or offset as a ring) times (noise - threshold)^`ramp_exponent`, and elsewhere it is not raised. The
//! columns so rise from zero at the threshold, and the massifs grow out of the floor rather than standing on it as mesas with
//! scarps as tall as the envelope. Each column is then given flanks at the critical slope:
//! the surface is raised to the upper envelope of cones falling from the columns at the critical slope of each face it falls
//! through, so that every massif, large or small, keeps a sharp summit and flanks at the angle of repose. The critical angle
//! varies from face to face around `critical_angle` with a second, independent noise field (`angle_spread`,
//! `angle_noise_wavelength`), so that the flanks are not planar. The highest point of the peak is the highest column, so the
//! amplitude of the envelope follows directly from the peak's height. The peak is built on a flat copy of the region, so that it
//! changes only the peak and not the crater around it, and its volume is removed from the crater floor as a layer that thins to
//! zero at the edge of the floor (in proportion to (1 - (r / floor radius)^2)^2, so that it leaves neither a step nor a break in
//! slope there), so that crater
//! formation still conserves volume.
//!
//! The peak is offset from the crater center and elongated along a direction (by the crater's peak center distance and
//! bearing and its peak elongation and its bearing, which realmoon draws when the crater is made unless they are given; or,
//! where the peak is built without them, by values drawn from its seed): the envelope is
//! evaluated in coordinates centered on the offset point and stretched along the elongation direction (by a factor whose
//! logarithm is `elongation_sigma` times a half-normal deviate truncated at `max_elongation`, preserving area). The noise of
//! the columns and of their critical angle is not stretched, so that the peak is elongated as a whole while its texture stays
//! rugged in every direction. An elongated peak is not a straight, even ridge: the elongated peaks of fresh lunar craters are
//! loose, slightly curved chains of a few massifs. So the envelope is modulated along its long axis, by exp(`chain` ln(ratio)
//! m(p)), and its axis is bent across by `bend` ln(ratio) widths times m'(p), where m and m' are smooth random functions of the
//! distance p along the axis (unit variance; octaves of wavelength `chain_wavelength` and `BEND_WAVELENGTH` envelope widths),
//! drawn from a stream of the seed of their own (so that a round peak is unchanged). Peak rings are not elongated (the elongation fades out as the peak opens into a ring), but their center is
//! offset. The offset is a two-dimensional Gaussian of standard deviation `offset_sigma` envelope widths in each
//! direction, unrelated to the impact direction: the central peaks of oblique impact craters on Venus are offset randomly, by
//! 0.031 crater diameters on average, indistinguishably from those of near-vertical impacts (Ekholm and Melosh 2001), as the
//! peaks of fresh lunar complex craters are (0.033 D on average; Lunar_Morphometry_Revisited, peak_measure.py).
//!
//! The parameters of the model ([`PeakModel`]) are calibrated against the central peaks of fresh lunar craters measured at the
//! native SLDEM2015 spacing, and the peak rings of Schrodinger and Orientale (Lunar_Morphometry_Revisited,
//! peak_model_calibrate.py).

use crate::ArrayResult;
use crate::morphology::form_crater::CraterRegionView;
use crate::morphology::{smootherstep, standard_normal};
use crate::surface::{slope_limited_envelope, turbulence_noise};
use ndarray::prelude::*;
use rand::prelude::*;
use rand_chacha::ChaCha8Rng;

/// The clipping of the critical angle noise, in standard deviations.
const PEAK_ANGLE_CLIP: f64 = 2.5;
/// The wavelength of the largest octave of the bend of an elongated peak's axis, in envelope widths.
const BEND_WAVELENGTH: f64 = 8.0;
/// The offset of the seed of the random functions along an elongated peak's axis from the peak's seed.
const AXIS_SEED_OFFSET: u64 = 0x9E37_79B9_7F4A_7C15;

/// The parameters of the central peak model (see the module documentation).
#[derive(Clone, Copy, Debug)]
pub struct PeakModel {
    /// Noise level, in standard deviations above its mean, above which a face is a column.
    pub threshold: f64,
    /// Wavelength of the largest octave of the column noise, as a multiple of the envelope width.
    pub noise_wavelength: f64,
    /// Number of noise octaves.
    pub octaves: usize,
    /// Amplitude ratio between successive noise octaves.
    pub persistence: f64,
    /// Exponent of the rise of the column heights with the excess of the noise over the threshold: a column is raised to the
    /// envelope times (noise - threshold)^ramp_exponent, with the noise in standard deviations.
    pub ramp_exponent: f64,
    /// Mean critical slope angle of the flanks (degrees).
    pub critical_angle: f64,
    /// Standard deviation of the critical slope angle (degrees), which varies with an independent noise field.
    pub angle_spread: f64,
    /// Wavelength of the largest octave of the critical angle noise, as a multiple of the envelope width.
    pub angle_noise_wavelength: f64,
    /// Extent of the columns from the envelope's center or ring, in envelope widths.
    pub support: f64,
    /// Standard deviation of each component of the offset of the envelope's center from the crater center, in envelope widths.
    pub offset_sigma: f64,
    /// Standard deviation of the half-normal distribution of the logarithm of the elongation (the ratio of the long to the
    /// short axis) of the envelope (the noise is not stretched); 0 for round peaks.
    pub elongation_sigma: f64,
    /// The largest elongation drawn (the half-normal distribution is truncated there).
    pub max_elongation: f64,
    /// The strength of the modulation of an elongated peak's envelope along its long axis, per unit ln(elongation).
    pub chain: f64,
    /// The wavelength of the largest octave of the modulation along the long axis, in envelope widths.
    pub chain_wavelength: f64,
    /// The bend of an elongated peak's axis, in envelope widths per unit ln(elongation).
    pub bend: f64,
}

impl Default for PeakModel {
    /// The elongation (`elongation_sigma`, `max_elongation`, `chain`, `bend`) is fitted to the axis ratios of the 17 isolated
    /// central peaks of the fresh complex craters (leaving out the craters whose floors are hummocky, with no distinct peak:
    /// Laue G, Glushko, Moore F, Anaxagoras and Menelaus; Lunar_Morphometry_Revisited, peak_elongation.py). The other
    /// parameters are calibrated against the central peaks of the 14 fresh complex craters larger than 39 km measured at the
    /// native SLDEM2015 spacing (their volume, footprint, slopes, flank angle, massifs, elongation, solidity, offset and texture)
    /// and the peak rings of Schrodinger and Orientale (Lunar_Morphometry_Revisited, peak_model_calibrate.py). The columns extend
    /// to where the envelope falls below 1e-4 of its amplitude, so that the peak tails off into its surroundings.
    fn default() -> Self {
        Self {
            threshold: -0.68,
            noise_wavelength: 1.39,
            octaves: 3,
            persistence: 0.5,
            ramp_exponent: 0.70,
            critical_angle: 29.2,
            angle_spread: 9.4,
            angle_noise_wavelength: 0.5,
            support: 4.3,
            offset_sigma: 0.65,
            elongation_sigma: 0.55,
            max_elongation: 3.0,
            chain: 0.5,
            chain_wavelength: 3.0,
            bend: 0.5,
        }
    }
}

/// The parameters of a central peak or peak ring.
#[derive(Clone, Copy, Debug)]
pub struct CentralPeak {
    /// Height of the highest point of the peak above the floor (m).
    pub height: f64,
    /// Standard deviation of the Gaussian envelope (m).
    pub width: f64,
    /// Radius of the envelope's ring (m); 0 for a central peak.
    pub ring_radius: f64,
    /// Radius of the crater floor (m), from which the peak's volume is removed.
    pub floor_radius: f64,
    /// The offset of the envelope's center from the crater center: its distance (m) and bearing (degrees, clockwise from
    /// north). None to draw it from the seed (a two-dimensional Gaussian of standard deviation `PeakModel::offset_sigma`
    /// envelope widths in each direction).
    pub center: Option<(f64, f64)>,
    /// The elongation of the peak (the ratio of its long to its short axis, at least 1) and the bearing of its long axis
    /// (degrees, clockwise from north). None to draw them from the seed (a ratio whose logarithm is
    /// `PeakModel::elongation_sigma` times a half-normal deviate, and a uniform bearing). The elongation fades out as the peak
    /// opens into a ring.
    pub elongation: Option<(f64, f64)>,
    /// The seed of the peak's noise fields (and of its offset and elongation, where they are drawn).
    pub seed: u64,
}

impl CentralPeak {
    /// Whether the peak has any relief.
    pub fn is_present(&self) -> bool {
        self.height > 0.0 && self.width > 0.0
    }
}

/// The face elevation change of a central peak or peak ring on a crater region.
///
/// # Arguments
///
/// * `region` - The geometry of the crater's region; distances and planar coordinates are about the crater center.
/// * `peak` - The peak's parameters.
/// * `model` - The parameters of the peak model.
///
/// # Returns
///
/// The face elevation change: the peak, less a layer of the same volume over the floor that thins to zero at its edge.
pub fn central_peak(
    region: &CraterRegionView<'_>,
    peak: &CentralPeak,
    model: &PeakModel,
) -> ArrayResult {
    let nf = region.n_face();
    let mut change = Array1::<f64>::zeros(nf);
    if !peak.is_present() {
        return Ok(change);
    }
    let lowest_angle = model.critical_angle - PEAK_ANGLE_CLIP * model.angle_spread;
    if !(lowest_angle > 0.0 && model.critical_angle < 90.0) {
        return Err(crate::CratermakerError::InvalidInput(format!(
            "the critical angle must stay between 0 and 90 degrees: {} +/- {} x {} degrees",
            model.critical_angle, PEAK_ANGLE_CLIP, model.angle_spread
        )));
    }

    // The offset of the peak and its elongation (see the module documentation), and the coordinates of each face in the peak's
    // frame: centered on the offset point, rotated to the elongation direction, and stretched along it
    let mut rng = ChaCha8Rng::seed_from_u64(peak.seed);
    let (dx, dy) = match peak.center {
        Some((distance, bearing)) => {
            let (sb, cb) = bearing.to_radians().sin_cos();
            (distance * sb, distance * cb)
        }
        None => (
            model.offset_sigma * peak.width * standard_normal(&mut rng),
            model.offset_sigma * peak.width * standard_normal(&mut rng),
        ),
    };
    // Peak rings stay circular: the elongation fades out as the peak opens into a ring (its offset moves the ring's center)
    let round = smootherstep(peak.ring_radius / (2.0 * peak.width));
    let (ratio, long_axis_bearing) = match peak.elongation {
        Some(given) => given,
        None => {
            // A half-normal deviate of ln(ratio), truncated at ln(max_elongation) (drawn again above it)
            let limit = model.max_elongation.max(1.0).ln();
            let mut log_ratio = model.elongation_sigma * standard_normal(&mut rng).abs();
            while log_ratio > limit {
                log_ratio = model.elongation_sigma * standard_normal(&mut rng).abs();
            }
            (log_ratio.exp(), rng.random_range(0.0..180.0))
        }
    };
    let log_ratio = ratio.max(1.0).ln() * (1.0 - round);
    let stretch = (0.5 * log_ratio).exp();
    // The random functions along the axis of an elongated peak (its clumps and its bend), from a stream of their own
    let mut axis_rng = ChaCha8Rng::seed_from_u64(peak.seed.wrapping_add(AXIS_SEED_OFFSET));
    let clumps = AxisFunction::draw(&mut axis_rng, model.chain_wavelength * peak.width);
    let bends = AxisFunction::draw(&mut axis_rng, BEND_WAVELENGTH * peak.width);
    let chain = model.chain * log_ratio;
    let bend = model.bend * log_ratio * peak.width;
    // The frame's first axis is the long axis: at an angle 90 - bearing degrees counterclockwise from east
    let angle = (90.0 - long_axis_bearing).to_radians();
    let (sin, cos) = angle.sin_cos();
    let frame: Vec<(f64, f64)> = (0..nf)
        .map(|f| {
            let (px, py) = (region.face_proj_x[f] - dx, region.face_proj_y[f] - dy);
            let along = cos * px + sin * py;
            let across = -sin * px + cos * py - bend * bends.at(along);
            (along / stretch, across * stretch)
        })
        .collect();
    // The modulation of the envelope along the long axis
    let modulation: Vec<f64> = if chain > 0.0 {
        (0..nf)
            .map(|f| {
                let (px, py) = (region.face_proj_x[f] - dx, region.face_proj_y[f] - dy);
                (chain * clumps.at(cos * px + sin * py)).exp()
            })
            .collect()
    } else {
        vec![1.0; nf]
    };
    let distance: Vec<f64> = frame.iter().map(|&(u, v)| u.hypot(v)).collect();
    // The unstretched coordinates of each face, for the noise
    let plain: Vec<(f64, f64)> = (0..nf)
        .map(|f| (region.face_proj_x[f], region.face_proj_y[f]))
        .collect();

    // The faces the columns can occupy
    let support: Vec<usize> = (0..nf)
        .filter(|&f| (distance[f] - peak.ring_radius).abs() <= model.support * peak.width)
        .collect();
    if support.is_empty() {
        return Ok(change);
    }

    // Two independent noise fields in the plane about the crater center, normalized over the support: one for the columns, and
    // one for the critical angle of their flanks
    let Some(noise) = normalized_noise(
        &plain,
        &support,
        model.noise_wavelength * peak.width,
        model,
        &mut rng,
    )?
    else {
        return Ok(change);
    };
    let Some(angle_noise) = normalized_noise(
        &plain,
        &support,
        model.angle_noise_wavelength * peak.width,
        model,
        &mut rng,
    )?
    else {
        return Ok(change);
    };

    // The columns, in units of the envelope's amplitude
    let mut shape = Array1::<f64>::zeros(nf);
    for (i, &f) in support.iter().enumerate() {
        if noise[i] > model.threshold {
            let u = (distance[f] - peak.ring_radius) / peak.width;
            shape[f] = modulation[f]
                * (-0.5 * u * u).exp()
                * (noise[i] - model.threshold).powf(model.ramp_exponent);
        }
    }
    let top = shape.fold(0.0f64, |m, &v| m.max(v));
    if top.is_nan() || top <= 0.0 {
        return Ok(change);
    }

    // The critical slope of each face: the mean angle outside the support, varying with the angle noise inside it
    let mut critical_slope = Array1::<f64>::from_elem(nf, model.critical_angle.to_radians().tan());
    for (i, &f) in support.iter().enumerate() {
        let z = angle_noise[i].clamp(-PEAK_ANGLE_CLIP, PEAK_ANGLE_CLIP);
        critical_slope[f] = (model.critical_angle + model.angle_spread * z)
            .to_radians()
            .tan();
    }

    // The columns, scaled so that the highest is the peak's height, with flanks at the critical slope
    let columns = shape * (peak.height / top);
    let peak_relief = {
        let view = region.kernel_view(columns.view());
        slope_limited_envelope(columns.view(), critical_slope.view(), &view)?
    };

    // Remove the peak's volume from the floor for isolated central peaks (round == 0). As central peaks open into peak rings
    // (round -> 1 over 200-300 km), GRAIL Bouguer anomalies and hydrocode/viscoelastic models show that the ring rides on deep
    // crustal thinning and mantle uplift rather than local excavation of the inner basin floor (Neumann et al. 2015; Johnson et
    // al. 2016), so floor removal tapers out as (1 - round) and centers under the opening ring rather than gouging a central pit.
    let floor_share = 1.0 - round;
    change.assign(&peak_relief);
    if floor_share > 0.0 && peak.floor_radius > 0.0 {
        let volume: f64 = floor_share
            * peak_relief
                .iter()
                .zip(region.face_area.iter())
                .map(|(&h, &a)| h * a)
                .sum::<f64>();
        let support_radius = peak.floor_radius.max(peak.ring_radius + 2.0 * peak.width);
        let taper: Vec<(usize, f64)> = (0..nf)
            .filter_map(|f| {
                let d = region.face_distance[f];
                let u = d / support_radius;
                if u.is_nan() || u >= 1.0 {
                    return None;
                }
                let edge = (1.0 - u * u).powi(2);
                let ring_w = if peak.ring_radius > 0.0 && peak.width > 0.0 {
                    let z = (d - peak.ring_radius) / (2.0 * peak.width);
                    (1.0 - round) + round * (-0.5 * z * z).exp()
                } else {
                    1.0
                };
                Some((f, edge * ring_w))
            })
            .collect();
        let taper_volume: f64 = taper.iter().map(|&(f, w)| w * region.face_area[f]).sum();
        if taper_volume > 0.0 {
            let layer = volume / taper_volume;
            for &(f, w) in &taper {
                change[f] -= layer * w;
            }
        }
    }
    Ok(change)
}

/// A smooth random function of the distance along a peak's axis, with unit variance: three octaves of cosines, of wavelength
/// `wavelength` / 2^j, amplitude 0.5^j and random phase.
struct AxisFunction {
    terms: [(f64, f64, f64); 3],
}

impl AxisFunction {
    fn draw(rng: &mut ChaCha8Rng, wavelength: f64) -> Self {
        let norm = (0..3).map(|j| 0.25f64.powi(j) / 2.0).sum::<f64>().sqrt();
        let terms = std::array::from_fn(|j| {
            let wavenumber = std::f64::consts::TAU * 2f64.powi(j as i32) / wavelength;
            (
                wavenumber,
                rng.random_range(0.0..std::f64::consts::TAU),
                0.5f64.powi(j as i32) / norm,
            )
        });
        Self { terms }
    }

    fn at(&self, x: f64) -> f64 {
        self.terms
            .iter()
            .map(|&(k, phase, a)| a * (k * x + phase).cos())
            .sum()
    }
}

/// Turbulence noise at the given faces (at the given planar coordinates), normalized to zero mean and unit standard
/// deviation over them, or `None` if it does not vary.
fn normalized_noise(
    frame: &[(f64, f64)],
    faces: &[usize],
    wavelength: f64,
    model: &PeakModel,
    rng: &mut ChaCha8Rng,
) -> crate::Result<Option<Array1<f64>>> {
    let anchor = Array2::from_shape_fn((model.octaves, 3), |_| {
        rng.random_range(0.0..std::f64::consts::TAU)
    });
    let x = Array1::from_iter(faces.iter().map(|&f| frame[f].0));
    let y = Array1::from_iter(faces.iter().map(|&f| frame[f].1));
    let z = Array1::<f64>::zeros(faces.len());
    let noise = turbulence_noise(
        x.view(),
        y.view(),
        z.view(),
        1.0,
        wavelength,
        2.0,
        model.persistence,
        anchor.view(),
        rng.random::<u32>(),
    )?;
    let n = noise.len() as f64;
    let mean = noise.sum() / n;
    let sd = (noise.mapv(|v| (v - mean).powi(2)).sum() / n).sqrt();
    if sd.is_nan() || sd <= 0.0 {
        return Ok(None);
    }
    Ok(Some(noise.mapv(|v| (v - mean) / sd)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::surface::grid::{INT_FILL_VALUE, SurfaceGrid};
    use crate::surface::meshgen::build_icosphere_voronoi;
    use crate::surface::{compute_distances_and_bearings, compute_edge_distances};

    #[test]
    fn central_peak_conserves_volume_and_validates_angle() {
        let body_r = 100.0e3;
        let ico = build_icosphere_voronoi(3, INT_FILL_VALUE);
        let fnc = Array2::from_shape_vec((ico.n_face, 6), ico.face_node_connectivity).unwrap();
        let grid = SurfaceGrid::from_topology(
            Array1::from_vec(ico.node_lon),
            Array1::from_vec(ico.node_lat),
            fnc,
        )
        .unwrap();
        let face_area = grid.face_area.mapv(|a| a * body_r * body_r);
        let edge_length = compute_edge_distances(
            grid.edge_node_connectivity.view(),
            grid.node_lon.mapv(f64::to_radians).view(),
            grid.node_lat.mapv(f64::to_radians).view(),
            body_r,
        )
        .unwrap();
        let edge_face_distance = compute_edge_distances(
            grid.edge_face_connectivity.view(),
            grid.face_lon.mapv(f64::to_radians).view(),
            grid.face_lat.mapv(f64::to_radians).view(),
            body_r,
        )
        .unwrap();
        let (fd, fb, fpx, fpy) = compute_distances_and_bearings(
            grid.face_lon.view(),
            grid.face_lat.view(),
            None,
            Some((0.0, 0.0)),
            Some((0.0, 0.0)),
            body_r,
            true,
        )
        .unwrap();
        let (nd, nb, npx, npy) = compute_distances_and_bearings(
            grid.node_lon.view(),
            grid.node_lat.view(),
            None,
            Some((0.0, 0.0)),
            Some((0.0, 0.0)),
            body_r,
            true,
        )
        .unwrap();
        let (fd, fb, fpx, fpy) = (fd.unwrap(), fb.unwrap(), fpx.unwrap(), fpy.unwrap());
        let (nd, nb, npx, npy) = (nd.unwrap(), nb.unwrap(), npx.unwrap(), npy.unwrap());

        let region = CraterRegionView {
            face_area: face_area.view(),
            face_lon: grid.face_lon.view(),
            face_lat: grid.face_lat.view(),
            face_distance: fd.view(),
            face_bearing: fb.view(),
            face_proj_x: fpx.view(),
            face_proj_y: fpy.view(),
            node_distance: nd.view(),
            node_bearing: nb.view(),
            node_proj_x: npx.view(),
            node_proj_y: npy.view(),
            edge_length: edge_length.view(),
            edge_face_distance: edge_face_distance.view(),
            face_edge_connectivity: grid.face_edge_connectivity.view(),
            face_node_connectivity: grid.face_node_connectivity.view(),
            face_face_connectivity: grid.face_face_connectivity.view(),
            node_face_connectivity: grid.node_face_connectivity.view(),
            edge_face_connectivity: grid.edge_face_connectivity.view(),
        };

        let absent = CentralPeak {
            height: 0.0,
            width: 10e3,
            ring_radius: 0.0,
            floor_radius: 60e3,
            center: Some((0.0, 0.0)),
            elongation: Some((1.0, 0.0)),
            seed: 42,
        };
        let zero_change = central_peak(&region, &absent, &PeakModel::default()).unwrap();
        assert!(zero_change.iter().all(|&v| v == 0.0));

        let present = CentralPeak {
            height: 1500.0,
            width: 15e3,
            ring_radius: 0.0,
            floor_radius: 60e3,
            center: Some((0.0, 0.0)),
            elongation: Some((1.2, 30.0)),
            seed: 42,
        };
        let change = central_peak(&region, &present, &PeakModel::default()).unwrap();
        let max_change = change.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        assert!(max_change > 500.0);
        let net_vol: f64 = (&change * &face_area).sum();
        let pos_vol: f64 = change
            .iter()
            .zip(face_area.iter())
            .filter(|(c, _)| **c > 0.0)
            .map(|(c, a)| c * a)
            .sum();
        assert!(net_vol.abs() < 1e-9 * pos_vol);

        let bad_model = PeakModel {
            critical_angle: 5.0,
            angle_spread: 10.0,
            ..PeakModel::default()
        };
        assert!(central_peak(&region, &present, &bad_model).is_err());
    }
}
