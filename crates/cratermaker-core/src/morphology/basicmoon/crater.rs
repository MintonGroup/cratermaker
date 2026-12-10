//! `BasicMoonCrater` morphometric struct and breccia-lens geometry.

use super::profile::{SPLIT_RIM_BLEND, basicmoon_parts_one, ejecta_rim_function};
use crate::morphology::{smootherstep, smoothstep};
use ndarray::prelude::*;

/// Axisymmetric and 3-D peak/scarp morphometric parameters defining a lunar-like impact crater.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BasicMoonCrater {
    /// Rim-crest diameter at formation (m).
    pub diameter: f64,
    /// Rim-crest radius at formation (m).
    pub radius: f64,
    /// Optional transient cavity radius (m) used for simple-crater breccia-lens scaling.
    pub transient_radius: Option<f64>,
    /// Crater floor elevation relative to the reference plane (m, non-positive).
    pub floor_elevation: f64,
    /// Flat floor radius (m).
    pub floor_radius: f64,
    /// Dimensionless wall curvature parameter in `[0, 1]`.
    pub wall_curvature: f64,
    /// Dimensionless floor-to-wall fillet blend parameter in `[0, 1]`.
    pub floor_blend: f64,
    /// Radial width parameter of the rim flank (m).
    pub rim_width: f64,
    /// Rim-crest height above the reference plane (m).
    pub rim_height: f64,
    /// Fraction of rim-crest height composed of ejecta in `[0, 1]`.
    pub frac_ejrim: f64,
    /// Exterior ejecta thickness power-law exponent (negative).
    pub ejprofile: f64,
    /// Height of the central peak or peak ring above the floor (m).
    pub peak_height: f64,
    /// Gaussian radial width of the central peak or peak ring (m).
    pub peak_width: f64,
    /// Radial offset of the peak-ring crest from the crater center (m; `0` for central peaks).
    pub peak_ring_radius: f64,
    /// Offset distance of the center of the central peak or peak ring from the crater center (m).
    /// Used by the realmoon 3-D peak model; the basic profile is axisymmetric.
    pub peak_center_distance: f64,
    /// Azimuth of the central-peak / peak-ring center offset (degrees clockwise from north).
    pub peak_center_bearing: f64,
    /// Ratio of the central peak's major axis to its minor axis (`>= 1.0`; peak rings remain circular).
    pub peak_elongation: f64,
    /// Azimuth of the central peak's major axis (degrees clockwise from north).
    pub peak_elongation_bearing: f64,
    /// Seed of the noise of the realmoon peak model (the columns of the peak and the variation of their critical angle).
    pub peak_seed: u64,
    /// Tilt of the crater floor from level (degrees).
    pub floor_tilt: f64,
    /// Azimuth towards which the tilted crater floor descends (degrees clockwise from north).
    pub floor_tilt_bearing: f64,
    /// Whether the crater has a flat floor that is level (tilted by `floor_tilt`) rather than following the reference plane:
    /// true for transitional and complex craters, false for simple craters, which follow the local topography.
    pub level_floor: bool,
    /// Radius of the crest of the ring scarp (m); 0 for no scarp.
    pub scarp_radius: f64,
    /// Height of the crest of the ring scarp above the rest of the profile (m).
    pub scarp_height: f64,
    /// Width of the inward-facing face of the ring scarp (m).
    pub scarp_width: f64,
}

/// Diameter range (m) over which lunar peak-ring basins transition from local cavity volume conservation (D <= 250 km) to
/// crustal-thinning and viscoelastic mantle-rebound compensation (D >= 500 km, where multiring scarps set in; Neumann et al.
/// 2015; Freed et al. 2014; Trowbridge et al. 2020).
pub const REBOUND_ONSET: (f64, f64) = (250e3, 500e3);

/// Ratio of transient crater depth to transient crater radius (`d_t = D_t / 3 = (2/3) R_t`; Hirabayashi et al. 2018).
const TRANSIENT_DEPTH_OVER_RADIUS: f64 = 2.0 / 3.0;

/// Maximum breccia lens thickness as a fraction of final floor depth for complex craters (`Kb/Kd - 1 = 0.32/0.19 - 1`;
/// Richardson & Abramov 2020, Eq. 22).
pub(super) const COMPLEX_BRECCIA_DEPTH_RATIO: f64 = 0.32 / 0.19 - 1.0;

/// Outer extent of the breccia lens as a fraction of the crater rim radius (Richardson & Abramov 2020, Section 2.4.1), leaving
/// the outermost ~15% of the crater wall or terrace zone bare rock.
const BRECCIA_OUTER_RADIUS_FRACTION: f64 = 0.85;

/// Nominal final-to-transient radius ratio for simple craters, used only if `transient_radius` is absent.
pub const DEFAULT_SIMPLE_ENLARGEMENT: f64 = 1.19;

impl BasicMoonCrater {
    /// Effective transient cavity radius `R_t` (m) used for breccia-lens and ballistic ejecta scaling,
    /// falling back to `radius / DEFAULT_SIMPLE_ENLARGEMENT` when `transient_radius` is absent.
    #[inline]
    pub fn effective_transient_radius(&self) -> f64 {
        let radius = self.radius.max(1e-8);
        self.transient_radius
            .filter(|&rt| rt > 0.0 && rt.is_finite())
            .unwrap_or(radius / DEFAULT_SIMPLE_ENLARGEMENT)
            .min(0.99 * radius)
    }

    /// Radius (m) just outside the rim crest (`radius + SPLIT_RIM_BLEND * rim_width`) where
    /// `smooth_crater_ejecta_split` joins `ejecta_rim_function` identically.
    #[inline]
    pub fn ejecta_join_radius(&self) -> f64 {
        let radius = self.radius.max(1e-8);
        let rim_width = if self.rim_width.is_nan() {
            radius * 0.1
        } else {
            self.rim_width.max(radius * 1e-3)
        };
        radius + SPLIT_RIM_BLEND * rim_width
    }

    /// Scale `ejecta` thicknesses in place from rim-normalized `base_distances` to ballistically
    /// warped `warped_distances`, preserving smooth inner-wall masking and setting unreachable
    /// (`!is_finite()`) points to zero.
    pub fn scale_warped_ejecta(
        &self,
        ejecta: &mut Array1<f64>,
        base_distances: ArrayView1<'_, f64>,
        warped_distances: ArrayView1<'_, f64>,
    ) {
        let radius = self.radius.max(1e-8);
        let rim_width = if self.rim_width.is_nan() {
            radius * 0.1
        } else {
            self.rim_width.max(radius * 1e-3)
        };
        let rim_height = if self.rim_height.is_nan() {
            0.0
        } else {
            self.rim_height.max(0.0)
        };
        let frac_ejrim = if self.frac_ejrim.is_nan() {
            0.5
        } else {
            self.frac_ejrim.clamp(0.0, 1.0)
        };
        let ejprofile = if self.ejprofile.is_nan() {
            -3.0
        } else {
            self.ejprofile.clamp(-6.0, -0.25)
        };
        if rim_height <= 0.0 || frac_ejrim <= 0.0 {
            return;
        }
        let r_join = radius + SPLIT_RIM_BLEND * rim_width;
        for ((ej, &r_base), &r_warp) in ejecta
            .iter_mut()
            .zip(base_distances.iter())
            .zip(warped_distances.iter())
        {
            if *ej <= 0.0 {
                continue;
            }
            if !r_warp.is_finite() {
                *ej = 0.0;
                continue;
            }
            let r_num = r_warp.max(r_join);
            let r_den = r_base.max(r_join);
            if (r_num - r_den).abs() <= 1.0e-15 * r_den {
                continue;
            }
            let den =
                ejecta_rim_function(r_den, radius, frac_ejrim, rim_height, ejprofile, rim_width);
            if den > 0.0 {
                let num = ejecta_rim_function(
                    r_num, radius, frac_ejrim, rim_height, ejprofile, rim_width,
                );
                *ej *= (num / den).max(0.0);
            }
        }
    }

    /// Gradient (dz/dx east, dz/dy north) of the floor: descending at `floor_tilt` degrees towards `floor_tilt_bearing`.
    pub fn floor_gradient(&self) -> (f64, f64) {
        let slope = self.floor_tilt.to_radians().tan();
        let bearing = self.floor_tilt_bearing.to_radians();
        (-slope * bearing.sin(), -slope * bearing.cos())
    }

    /// Whether the crater has a ring scarp (the nested ring fault of a multiring basin).
    pub fn has_scarp(&self) -> bool {
        self.scarp_radius > 0.0
    }

    /// Fraction in `[0, 1]` to which mantle rebound and isostatic adjustment decouple the crater's post-relaxation cavity volume
    /// from its ejecta volume (`0` below 250 km, rising smoothly across peak-ring basins to `1` at 500 km and for any crater with
    /// a ring scarp).
    pub fn rebound_fraction(&self) -> f64 {
        if self.has_scarp() {
            return 1.0;
        }
        if self.diameter <= REBOUND_ONSET.0 {
            return 0.0;
        }
        if self.diameter >= REBOUND_ONSET.1 {
            return 1.0;
        }
        smoothstep(
            (self.diameter / REBOUND_ONSET.0).ln() / (REBOUND_ONSET.1 / REBOUND_ONSET.0).ln(),
        )
    }

    /// Ratio of the 1-D axisymmetric ejecta volume to the 1-D net cavity excavation volume on a flat plane (`1.0` when balanced,
    /// rising above `1.0` across peak-ring basins whose post-relaxation cavity has been shallowed by mantle rebound).
    pub fn analytic_ejecta_to_cavity_ratio(&self, include_peak: bool) -> f64 {
        if self.radius.is_nan()
            || self.radius <= 0.0
            || self.rim_height.is_nan()
            || self.rim_height <= 0.0
        {
            return 1.0;
        }
        let mut c = *self;
        if !include_peak {
            c.peak_height = 0.0;
        }
        let r_top = c.radius + (12.0 * c.rim_width).max(2.0 * c.radius);
        let n_steps: usize = 256;
        let dr = r_top / n_steps as f64;
        let mut crater_int = 0.0;
        for i in 0..n_steps {
            let r = (i as f64 + 0.5) * dr;
            let (h_crater, _) = basicmoon_parts_one(r, &c);
            crater_int += r * h_crater;
        }
        let excavated = 2.0 * std::f64::consts::PI * crater_int * dr;
        let ejp = if c.ejprofile.is_nan() {
            -3.0
        } else {
            c.ejprofile.clamp(-6.0, -2.01)
        };
        let frac = if c.frac_ejrim.is_nan() {
            0.3
        } else {
            c.frac_ejrim.clamp(0.0, 1.0)
        };
        let deposit =
            frac * 2.0 * std::f64::consts::PI * c.rim_height * c.radius * c.radius / (-ejp - 2.0);
        if excavated < 0.0 && deposit > 0.0 {
            (deposit / -excavated).max(1.0)
        } else {
            1.0
        }
    }

    /// Thickness of the breccia lens beneath the final crater floor at radial distance `r` (m), excluding any central peak or
    /// peak ring.
    ///
    /// Simple craters follow the parabolic transient-cavity breccia lens of Hirabayashi et al. (2018) cut off at the transient
    /// crater radius `R_t` (Richardson & Abramov 2020, Section 2.4.1), with maximum thickness `max(0, D_t/3 - |floor_elevation|)`.
    /// Transitional, complex, and basin craters follow Richardson & Abramov (2020, Eq. 22), with maximum thickness
    /// `(0.32/0.19 - 1) * |floor_elevation|` across the flat floor, tapering smoothly to zero at `0.85 * R` (leaving the outer
    /// terrace zone bare rock). `rim_scale` warps the rim radius (`1.0` for axisymmetric craters, `R_rim(theta) / R` for
    /// `RealMoonModel`).
    #[inline]
    pub fn breccia_lens_one(&self, r: f64, rim_scale: f64) -> f64 {
        let radius = self.radius.max(1e-8);
        let r_eff = radius * rim_scale.max(1e-3);
        let rho = r / r_eff;
        let floor_depth = (-self.floor_elevation).max(0.0);
        if floor_depth.is_nan() || floor_depth <= 0.0 {
            return 0.0;
        }
        if !self.level_floor {
            let r_t = self
                .transient_radius
                .filter(|&rt| rt > 0.0 && rt.is_finite())
                .unwrap_or(radius / DEFAULT_SIMPLE_ENLARGEMENT);
            let t_max = (TRANSIENT_DEPTH_OVER_RADIUS * r_t - floor_depth).max(0.0);
            let rho_outer = (r_t / radius).clamp(0.5, 1.0);
            if rho >= rho_outer || t_max.is_nan() || t_max <= 0.0 {
                return 0.0;
            }
            let u = rho / rho_outer;
            return t_max * (1.0 - u * u);
        }

        let t_max = COMPLEX_BRECCIA_DEPTH_RATIO * floor_depth;
        let rho_outer = BRECCIA_OUTER_RADIUS_FRACTION;
        if rho >= rho_outer || t_max.is_nan() || t_max <= 0.0 {
            return 0.0;
        }
        let rho_floor = (self.floor_radius / radius).clamp(0.0, rho_outer);
        if rho <= rho_floor || rho_outer.is_nan() || rho_floor.is_nan() || rho_outer <= rho_floor {
            t_max
        } else {
            t_max * (1.0 - smootherstep((rho - rho_floor) / (rho_outer - rho_floor)))
        }
    }
}
