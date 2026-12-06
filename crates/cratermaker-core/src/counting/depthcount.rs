//! The depth-to-diameter counting model: the diffusive degradation state of a crater from the ratio of its measured to its
//! initial depth-to-diameter, and the degradation state at which it is no longer recognized (Minton et al. 2019; Riedel et al.
//! 2020).

use crate::morphology::basicmoon::{nominal_nonsimple_relief, nominal_simple_relief};
use crate::morphology::morphometry::SIMPLE_X_MIN;
use crate::scaling::LUNAR_TRANSITION_DIAMETER;
use rayon::prelude::*;

/// Above this lunar-equivalent diameter (m), multiring basin scarps and post-relaxation ejecta reach geometric similarity.
const D_BASIN_MAX: f64 = 650.0e3;

// Empirically calibrated diffusive depth-decay parameters from `calibrate_degradation_measurement` for
// d/d_orig = (a / (K/r² + a))^P0 across simple, transitional, complex, peak-ring, and multiring craters, with d the rim-to-floor
// depth over the diameter of the rim crest measured by `counting::rim` and r the radius the crater formed at.
const P0: f64 = 2.466044628243285;
const S0: f64 = 0.1237598774528829;
const S1: f64 = 0.00590666341599587;
const C1: f64 = 0.02562053070820024;
const C2: f64 = -0.00754720521516688;

/// The human recognition depth-to-diameter threshold for simple craters (provisional, pending a crater-counting calibration).
pub const D_OVER_D_CUTOFF: f64 = 0.025;
/// The fractional relief retention at the simple-to-complex transition that matches [`D_OVER_D_CUTOFF`].
const F_COMPLEX_NOM: f64 = 0.12076638085489855;
/// Smallest positive denominator floor used to keep ratios finite.
const SAFE_TINY: f64 = 10.0 * f64::MIN_POSITIVE;

/// The morphology of a counted crater, as far as the model needs it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CountedType {
    /// Simple bowl-shaped crater.
    Simple,
    /// Transitional, complex, peak-ring, or multiring crater.
    NonSimple,
    /// Not known: craters smaller than the transition diameter are taken to be simple.
    Unknown,
}

/// A counted crater: its size, its measured depth-to-diameter and its initial one (if known).
///
/// The degradation state is per the square of the radius the crater formed at, as diffusion scales with it: the measured rim
/// crest moves outward as a crater degrades (see [`crate::counting::rim`]), which enters the model only through the measured
/// depth-to-diameter.
#[derive(Clone, Copy, Debug)]
pub struct CountedCrater {
    /// The diameter of the crater when it formed (m).
    pub diameter: f64,
    /// The measured rim-to-floor depth over the measured diameter, if measured.
    pub measured_d_over_d: Option<f64>,
    /// The initial rim-to-floor depth over the diameter, if known.
    pub initial_d_over_d: Option<f64>,
    /// Morphological class used to select the simple or non-simple depth-decay curve.
    pub morphology: CountedType,
}

impl CountedCrater {
    fn radius(&self) -> f64 {
        0.5 * self.diameter
    }

    fn is_simple(&self, transition_diameter: f64) -> bool {
        match self.morphology {
            CountedType::Simple => true,
            CountedType::NonSimple => false,
            CountedType::Unknown => self.diameter < transition_diameter,
        }
    }

    /// The coefficient and exponent of the depth decay, d/d_orig = (a / (K/r² + a))^p, evaluated at the lunar-equivalent
    /// diameter `d_eq = diameter * (LUNAR_TRANSITION_DIAMETER / transition_diameter)`.
    fn a_and_p(&self, transition_diameter: f64) -> (f64, f64) {
        let scale = (transition_diameter / LUNAR_TRANSITION_DIAMETER).max(SAFE_TINY);
        let d_eq = (self.diameter / scale).max(SAFE_TINY);
        let a = if self.is_simple(transition_diameter) {
            S0 + S1 * d_eq.clamp(SIMPLE_X_MIN, LUNAR_TRANSITION_DIAMETER).ln()
        } else {
            let lx = (d_eq.clamp(LUNAR_TRANSITION_DIAMETER, D_BASIN_MAX)
                / LUNAR_TRANSITION_DIAMETER)
                .ln();
            S0 + S1 * LUNAR_TRANSITION_DIAMETER.ln() + C1 * lx + C2 * lx * lx
        };
        (a, P0)
    }

    /// The initial depth-to-diameter: the crater's own if known, otherwise the nominal one for its lunar-equivalent size and type.
    fn initial(&self, transition_diameter: f64) -> f64 {
        match self.initial_d_over_d {
            Some(v) if v.is_finite() && v > 0.0 => v,
            _ => {
                let scale = (transition_diameter / LUNAR_TRANSITION_DIAMETER).max(SAFE_TINY);
                let d_eq = (self.diameter / scale).max(SAFE_TINY);
                let relief = if self.is_simple(transition_diameter) {
                    nominal_simple_relief(d_eq)
                } else {
                    nominal_nonsimple_relief(d_eq)
                };
                relief / d_eq
            }
        }
    }
}

/// The settings of the depth-to-diameter counting model.
#[derive(Clone, Copy, Debug)]
pub struct DepthCountModel {
    /// The recognition depth-to-diameter threshold for simple craters.
    pub d_over_d_cutoff: f64,
    /// If set, the visibility threshold is the power law `kv1 r^gamma` (Minton et al. 2019, eq. 7).
    pub kv1: Option<f64>,
    /// Power-law exponent when `kv1` is set.
    pub gamma: f64,
    /// Simple-to-complex transition diameter (m) of the target body (defaults to [`LUNAR_TRANSITION_DIAMETER`]).
    pub transition_diameter: f64,
}

impl Default for DepthCountModel {
    fn default() -> Self {
        Self {
            d_over_d_cutoff: D_OVER_D_CUTOFF,
            kv1: None,
            gamma: 2.0,
            transition_diameter: LUNAR_TRANSITION_DIAMETER,
        }
    }
}

impl DepthCountModel {
    fn effective_dtr(&self) -> f64 {
        if self.transition_diameter.is_finite() && self.transition_diameter > 0.0 {
            self.transition_diameter
        } else {
            LUNAR_TRANSITION_DIAMETER
        }
    }

    /// The degradation state (m²) of a crater from the ratio of its measured to its initial depth-to-diameter, inverting the
    /// calibrated depth decay: 0 for a crater that is not measured or as deep as when it formed.
    pub fn degradation_state(&self, c: &CountedCrater) -> f64 {
        let Some(measured) = c.measured_d_over_d.filter(|v| v.is_finite()) else {
            return 0.0;
        };
        let dtr = self.effective_dtr();
        let ratio = measured / c.initial(dtr).max(SAFE_TINY);
        if ratio >= 1.0 {
            return 0.0;
        }
        let (a, p) = c.a_and_p(dtr);
        a * (ratio.max(SAFE_TINY).powf(-1.0 / p) - 1.0) * c.radius().powi(2)
    }

    /// The degradation state (m²) at which a crater is no longer recognized.
    pub fn visibility(&self, c: &CountedCrater) -> f64 {
        if let Some(kv1) = self.kv1 {
            return kv1 * c.radius().powf(self.gamma);
        }
        let dtr = self.effective_dtr();
        let initial = c.initial(dtr).max(SAFE_TINY);
        let f_cut = if c.is_simple(dtr) {
            self.d_over_d_cutoff / initial
        } else {
            let scale = (dtr / LUNAR_TRANSITION_DIAMETER).max(SAFE_TINY);
            let d_eq = (c.diameter / scale).max(SAFE_TINY);
            let nominal = nominal_nonsimple_relief(d_eq) / d_eq;
            F_COMPLEX_NOM * (self.d_over_d_cutoff / D_OVER_D_CUTOFF) * (nominal / initial)
        };
        let (a, p) = c.a_and_p(dtr);
        a * (f_cut.clamp(0.05, 0.90).powf(-1.0 / p) - 1.0) * c.radius().powi(2)
    }

    /// Evaluate `(degradation_state, visibility)` across a batch of craters (parallelized when large).
    pub fn degradation_and_visibility_batch(
        &self,
        craters: &[CountedCrater],
    ) -> (Vec<f64>, Vec<f64>) {
        let n = craters.len();
        let mut kd = vec![0.0_f64; n];
        let mut kv = vec![0.0_f64; n];
        if n < 512 {
            for (i, c) in craters.iter().enumerate() {
                kd[i] = self.degradation_state(c);
                kv[i] = self.visibility(c);
            }
        } else {
            kd.par_iter_mut()
                .zip(kv.par_iter_mut())
                .zip(craters.par_iter())
                .for_each(|((d_out, v_out), c)| {
                    *d_out = self.degradation_state(c);
                    *v_out = self.visibility(c);
                });
        }
        (kd, kv)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn crater(diameter: f64, measured: Option<f64>, morphology: CountedType) -> CountedCrater {
        CountedCrater {
            diameter,
            measured_d_over_d: measured,
            initial_d_over_d: None,
            morphology,
        }
    }

    #[test]
    fn fresh_and_unmeasured_craters_are_not_degraded() {
        let m = DepthCountModel::default();
        let d = 1e3;
        let fresh = crater(d, Some(nominal_simple_relief(d) / d), CountedType::Simple);
        assert_eq!(m.degradation_state(&fresh), 0.0);
        assert_eq!(
            m.degradation_state(&crater(d, None, CountedType::Simple)),
            0.0
        );
    }

    #[test]
    fn a_crater_at_the_cutoff_depth_is_at_its_visibility_threshold() {
        let m = DepthCountModel::default();
        let d = 2e3;
        let c = crater(d, Some(D_OVER_D_CUTOFF), CountedType::Simple);
        let (kd, kv) = (m.degradation_state(&c), m.visibility(&c));
        assert!((kd / kv - 1.0).abs() < 1e-12, "kd={kd} kv={kv}");
    }

    #[test]
    fn unknown_types_follow_the_transition() {
        let small = crater(5e3, None, CountedType::Unknown);
        let large = crater(50e3, None, CountedType::Unknown);
        assert!(
            small.is_simple(LUNAR_TRANSITION_DIAMETER)
                && !large.is_simple(LUNAR_TRANSITION_DIAMETER)
        );
        // On a high-gravity or icy body with transition_diameter = 4 km, a 5 km crater is non-simple
        assert!(!small.is_simple(4e3));
    }
}
