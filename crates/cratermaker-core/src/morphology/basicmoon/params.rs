//! Ray-pattern and topographic degradation parameter configurations.

use crate::{CratermakerError, Result};
use std::f64::consts::PI;

/// Default critical angle of repose (degrees) for fresh lunar crater walls.
pub const DEFAULT_CRITICAL_SLOPE_ANGLE: f64 = 40.0;
/// Lower bound (m) of the calibrated lunar morphometry diameter range.
pub const VALID_DIAMETER_MIN: f64 = 100.0;
/// Upper bound (m) of the calibrated lunar morphometry diameter range.
pub const VALID_DIAMETER_MAX: f64 = 3.0e6;

/// Default ray-system model name (`"Blevins25"`).
pub const DEFAULT_RAY_MODEL: &str = "Blevins25";
/// Base ray count offset in the CTEM / Blevins et al. (2025) layered ray pattern model.
pub const DEFAULT_RAY_NMAX: usize = 5;
/// Default number of overlaid ray pattern layers (`NPATT`) in Blevins et al. (2025).
pub const DEFAULT_RAY_NPATT: usize = 8;
/// Default geometric weight reduction factor between successive ray layers.
pub const DEFAULT_RAY_REDUCTION: f64 = 0.5;
/// Default power-law exponent governing ray length and active ray count decay.
pub const DEFAULT_RAY_P: f64 = 2.0;
/// Default radial shape exponent of distal secondary-crater degradation along rays.
pub const DEFAULT_RAY_Q: i32 = 4;
/// Default ray count (`N_rays = 16`) in the Minton et al. (2019) narrow Gaussian ray model ("Ray Model 2").
pub const DEFAULT_MINTON19_RAY_NMAX: usize = 16;
/// Default pattern layer count (`1`) in the Minton et al. (2019) narrow Gaussian ray model.
pub const DEFAULT_MINTON19_RAY_NPATT: usize = 1;
/// Minimum spike-like ray count per crater in the Huang et al. (2017) Superformula ray model.
pub const DEFAULT_HUANG17_SPIKE_MIN: usize = 6;
/// Maximum spike-like ray count per crater in the Huang et al. (2017) Superformula ray model.
pub const DEFAULT_HUANG17_SPIKE_MAX: usize = 14;
/// Flowery ray lobe count (`m = 20`) in the Huang et al. (2017) Superformula ray model.
pub const DEFAULT_HUANG17_FLOWER_M: usize = 20;
/// Flowery ray radial scale factor (in crater radii) in the Huang et al. (2017) Superformula ray model.
pub const DEFAULT_HUANG17_FLOWER_EXTENT: f64 = 4.0;
/// Default distal degradation & ray extent factor `fe` (in crater radii `R`, Minton et al. 2019).
pub const DEFAULT_DEGRADATION_FE: f64 = 20.0;
/// Default scaling factor of the ejecta burial degradation, `k = ejecta_soften_factor * thickness^2`.
pub const DEFAULT_EJECTA_SOFTEN_FACTOR: f64 = 1.50;

/// Default breakpoint crater radius `r_b` (m) in the smoothly broken power-law degradation function.
pub const DEFAULT_DEG_RB: f64 = 0.6e3;
/// Default small-crater degradation exponent `psi_1` below `r_b`.
pub const DEFAULT_DEG_PSI_1: f64 = 2.0;
/// Default large-crater degradation exponent `psi_2` above `r_b`, calibrated to preserve highlands complex craters.
pub const DEFAULT_DEG_PSI_2: f64 = 1.0;
/// Default smoothness parameter `delta` of the broken power-law transition at `r_b`.
pub const DEFAULT_DEG_DELTA: f64 = 0.5;
/// Default empirical calibration multiplier on `K_{d,1}` accounting for diffusive rim expansion and clustered ray overkill.
pub const DEFAULT_DEG_FACTOR: f64 = 1.70;
/// Default normalized visibility degradation state `K_v(r_b) / r_b^2` from single-crater diffusion calibration.
pub const DEFAULT_DEG_KV1: f64 = 0.211194928478787;
/// Default unit-radius equilibrium cumulative coefficient `N_{eq,1}` (Minton et al. 2019).
pub const DEFAULT_DEG_NEQ1: f64 = 0.0084;
/// Default production SFD cumulative slope magnitude `eta` in Minton et al. (2019) Eq. 32.
pub const DEFAULT_DEG_ETA: f64 = 3.2;
/// Default degradation-function power-law index `gamma` in Minton et al. (2019) Eq. 32.
pub const DEFAULT_DEG_GAMMA: f64 = 2.0;
/// Default crater obliteration scaling index `beta` in Minton et al. (2019) Eq. 32.
pub const DEFAULT_DEG_BETA: f64 = 2.0;

/// Configurable parameters for the Minton et al. (2019) smoothly broken power-law degradation function.
#[derive(Clone, Copy, Debug)]
pub struct DegradationParams {
    /// Distal degradation extent in units of crater radius `R`.
    pub fe: f64,
    /// Breakpoint crater radius `r_b` (m) between mare and highland regimes.
    pub rb: f64,
    /// Small-crater power-law slope below `rb`.
    pub psi_1: f64,
    /// Large-crater power-law slope above `rb`.
    pub psi_2: f64,
    /// Transition smoothness width across `rb`.
    pub delta: f64,
    /// Empirical calibration multiplier on `K_{d,1}` accounting for rim expansion and ray clustering.
    pub factor: f64,
    /// Unit-radius visibility degradation state `K_{v,1}`.
    pub kv1: f64,
    /// Unit-radius equilibrium coefficient `N_{eq,1}`.
    pub neq1: f64,
    /// Production SFD slope parameter `eta`.
    pub eta: f64,
    /// Degradation scaling exponent `gamma`.
    pub gamma: f64,
    /// Obliteration scaling exponent `beta`.
    pub beta: f64,
    /// Optional direct override for the small-crater degradation coefficient `K_{d,1}` (m^(2 - psi_1)).
    /// When `Some`, bypasses the Eq. 32 `(kv1, fe, neq1, eta, gamma, beta)` derivation so `k(r) -> kd1 * r^psi_1` as `r -> 0`.
    pub kd1: Option<f64>,
}

impl Default for DegradationParams {
    fn default() -> Self {
        Self {
            fe: DEFAULT_DEGRADATION_FE,
            rb: DEFAULT_DEG_RB,
            psi_1: DEFAULT_DEG_PSI_1,
            psi_2: DEFAULT_DEG_PSI_2,
            delta: DEFAULT_DEG_DELTA,
            factor: DEFAULT_DEG_FACTOR,
            kv1: DEFAULT_DEG_KV1,
            neq1: DEFAULT_DEG_NEQ1,
            eta: DEFAULT_DEG_ETA,
            gamma: DEFAULT_DEG_GAMMA,
            beta: DEFAULT_DEG_BETA,
            kd1: None,
        }
    }
}

impl DegradationParams {
    /// Construct [`DegradationParams`] with custom `fe` and default remaining parameters.
    pub fn with_fe(fe: f64) -> Self {
        Self {
            fe,
            ..Self::default()
        }
    }

    /// Parse optional degradation parameter overrides and validate the resulting configuration.
    pub fn from_map(
        fe: Option<f64>,
        params: Option<&std::collections::HashMap<String, f64>>,
    ) -> Result<Self> {
        let mut out = Self::default();
        if let Some(map) = params {
            for (key, &val) in map {
                match key.as_str() {
                    "fe" => out.fe = val,
                    "rb" | "deg_rb" => out.rb = val,
                    "psi_1" | "deg_psi_1" => out.psi_1 = val,
                    "psi_2" | "deg_psi_2" => out.psi_2 = val,
                    "delta" | "deg_delta" => out.delta = val,
                    "factor" | "deg_factor" => out.factor = val,
                    "kv1" | "deg_kv1" => out.kv1 = val,
                    "neq1" | "deg_neq1" => out.neq1 = val,
                    "eta" | "deg_eta" => out.eta = val,
                    "gamma" | "deg_gamma" => out.gamma = val,
                    "beta" | "deg_beta" => out.beta = val,
                    "kd1" | "deg_kd1" => out.kd1 = Some(val),
                    other => {
                        return Err(CratermakerError::InvalidInput(format!(
                            "Unknown degradation parameter '{other}'"
                        )));
                    }
                }
            }
        }
        if let Some(fe_val) = fe {
            out.fe = fe_val;
        }
        out.validate()?;
        Ok(out)
    }

    /// Validate that all degradation parameters are finite and satisfy equilibrium consistency bounds.
    pub fn validate(&self) -> Result<()> {
        if !(self.fe.is_finite() && self.fe > 1.0) {
            return Err(CratermakerError::InvalidInput(
                "fe must be finite and greater than 1.0".into(),
            ));
        }
        if !(self.rb.is_finite() && self.rb > 0.0) {
            return Err(CratermakerError::InvalidInput(
                "deg_rb must be finite and positive".into(),
            ));
        }
        if !self.psi_1.is_finite() || !self.psi_2.is_finite() {
            return Err(CratermakerError::InvalidInput(
                "deg_psi_1 and deg_psi_2 must be finite".into(),
            ));
        }
        if !(self.delta.is_finite() && self.delta > 0.0) {
            return Err(CratermakerError::InvalidInput(
                "deg_delta must be finite and positive".into(),
            ));
        }
        if let Some(kd1_val) = self.kd1 {
            if !(kd1_val.is_finite() && kd1_val > 0.0) {
                return Err(CratermakerError::InvalidInput(
                    "deg_kd1 must be finite and positive".into(),
                ));
            }
            return Ok(());
        }
        if !(self.factor.is_finite() && self.factor > 0.0) {
            return Err(CratermakerError::InvalidInput(
                "deg_factor must be finite and positive".into(),
            ));
        }
        if !(self.kv1.is_finite() && self.kv1 > 0.0) {
            return Err(CratermakerError::InvalidInput(
                "deg_kv1 must be finite and positive".into(),
            ));
        }
        if !(self.neq1.is_finite() && self.neq1 > 0.0) {
            return Err(CratermakerError::InvalidInput(
                "deg_neq1 must be finite and positive".into(),
            ));
        }
        if !(self.eta.is_finite() && self.eta > 2.0) {
            return Err(CratermakerError::InvalidInput(
                "deg_eta must be finite and greater than 2.0".into(),
            ));
        }
        if !(self.gamma.is_finite() && self.gamma > 0.0) {
            return Err(CratermakerError::InvalidInput(
                "deg_gamma must be finite and positive".into(),
            ));
        }
        if !(self.beta.is_finite() && self.beta > 0.0) {
            return Err(CratermakerError::InvalidInput(
                "deg_beta must be finite and positive".into(),
            ));
        }
        if !(self.eta > self.beta && (self.beta + self.gamma) > self.eta) {
            return Err(CratermakerError::InvalidInput(
                "degradation parameters must satisfy deg_beta < deg_eta < deg_beta + deg_gamma"
                    .into(),
            ));
        }
        Ok(())
    }

    /// Effective small-crater degradation coefficient $K_{d,1}$ (Minton et al. 2019 Eq. 32, or explicit override).
    #[inline]
    pub fn effective_kd1(&self) -> f64 {
        if let Some(kd1_val) = self.kd1 {
            kd1_val
        } else {
            self.factor
                * self.kv1
                * (PI
                    * self.fe.powi(2)
                    * self.neq1
                    * (self.gamma * self.beta
                        / ((self.eta - 2.0) * (self.beta + self.gamma - self.eta))))
                    .powf(-self.gamma / (self.eta - self.beta))
        }
    }

    /// Normalization amplitude `a` at breakpoint radius `rb` for [`Self::smooth_broken`].
    #[inline]
    pub fn breakpoint_coefficient(&self) -> f64 {
        let kd1 = self.effective_kd1();
        let kdmare_rb = if self.kd1.is_some() {
            kd1 * self.rb.powf(self.psi_1)
        } else {
            let psi = self.gamma * ((self.eta - 2.0) / (self.eta - self.beta));
            kd1 * self.rb.powf(psi)
        };
        kdmare_rb / 0.5_f64.powf((self.psi_2 - self.psi_1) * self.delta)
    }

    /// Evaluate the smoothly broken power law at crater radius `r` (m) with breakpoint normalization `a`.
    #[inline]
    pub fn smooth_broken(&self, r: f64, a: f64) -> f64 {
        let xr = r / self.rb;
        a * xr.powf(self.psi_1)
            * (0.5 * (1.0 + xr.powf(1.0 / self.delta))).powf((self.psi_2 - self.psi_1) * self.delta)
    }
}

/// Ray-system spatial modulation model used in CTEM and Cratermaker publications.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum RayModel {
    /// Layered narrow Gaussian ray model from Blevins et al. (2025) (default).
    #[default]
    Blevins25,
    /// Single-layer narrow Gaussian ray model ("Ray Model 2") from Minton et al. (2019).
    Minton19,
    /// Gielis (2003) Superformula spike and flowery ray model from Huang et al. (2017).
    Huang17,
}

impl RayModel {
    /// All supported [`RayModel`] variants in display order.
    pub const ALL: [Self; 3] = [Self::Blevins25, Self::Minton19, Self::Huang17];

    /// Canonical string identifier (`"Blevins25"`, `"Minton19"`, or `"Huang17"`).
    #[inline]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Blevins25 => "Blevins25",
            Self::Minton19 => "Minton19",
            Self::Huang17 => "Huang17",
        }
    }

    /// Parse a case-insensitive ray model identifier.
    pub fn parse(s: &str) -> Result<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "blevins25" | "blevins2025" => Ok(Self::Blevins25),
            "minton19" | "minton2019" => Ok(Self::Minton19),
            "huang17" | "huang2017" => Ok(Self::Huang17),
            _ => Err(CratermakerError::InvalidInput(format!(
                "Unknown ray_model '{}'. Valid options are 'Blevins25', 'Minton19', or 'Huang17'",
                s.trim()
            ))),
        }
    }
}

impl std::fmt::Display for RayModel {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.as_str())
    }
}

/// Configurable parameters for crater ray-system spatial modulation models.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RayParams {
    /// Selected ray-system formulation (`Blevins25`, `Minton19`, or `Huang17`).
    pub model: RayModel,
    /// Ray count parameter: base offset in `Blevins25` (`nraymax = nmax + p + 1` on layer `p`),
    /// or total ray count `N_rays` in `Minton19` (`16` by default).
    pub nmax: usize,
    /// Number of overlaid randomized ray pattern layers (`8` for `Blevins25`, `1` for `Minton19`).
    pub npatt: usize,
    /// Geometric weight reduction factor in `(0, 1]` between successive layers.
    pub reduction: f64,
    /// Power-law exponent controlling ray length distribution and distal ray thinning.
    pub p: f64,
    /// Radial shape exponent (`>= 1`) of distal secondary-crater degradation along rays.
    pub q: i32,
}

impl Default for RayParams {
    fn default() -> Self {
        Self::for_model(RayModel::Blevins25)
    }
}

impl RayParams {
    /// Construct [`RayParams`] initialized with the published defaults for `model`.
    #[inline]
    pub const fn for_model(model: RayModel) -> Self {
        match model {
            RayModel::Blevins25 | RayModel::Huang17 => Self {
                model,
                nmax: DEFAULT_RAY_NMAX,
                npatt: DEFAULT_RAY_NPATT,
                reduction: DEFAULT_RAY_REDUCTION,
                p: DEFAULT_RAY_P,
                q: DEFAULT_RAY_Q,
            },
            RayModel::Minton19 => Self {
                model,
                nmax: DEFAULT_MINTON19_RAY_NMAX,
                npatt: DEFAULT_MINTON19_RAY_NPATT,
                reduction: 1.0,
                p: DEFAULT_RAY_P,
                q: DEFAULT_RAY_Q,
            },
        }
    }

    /// Parse optional ray parameter overrides with the default (`Blevins25`) model and validate.
    pub fn from_map(params: Option<&std::collections::HashMap<String, f64>>) -> Result<Self> {
        Self::from_model_and_map(None, params)
    }

    /// Parse an optional `ray_model` name plus numeric parameter overrides and validate.
    pub fn from_model_and_map(
        model: Option<&str>,
        params: Option<&std::collections::HashMap<String, f64>>,
    ) -> Result<Self> {
        let ray_model = match model {
            Some(s) => RayModel::parse(s)?,
            None => RayModel::default(),
        };
        let mut out = Self::for_model(ray_model);
        if let Some(map) = params {
            for (key, &val) in map {
                match key.as_str() {
                    "nmax" | "ray_nmax" => {
                        if !(val.is_finite() && val >= 1.0) {
                            return Err(CratermakerError::InvalidInput(
                                "ray_nmax must be >= 1".into(),
                            ));
                        }
                        out.nmax = val.round() as usize;
                    }
                    "npatt" | "ray_npatt" => {
                        if !(val.is_finite() && val >= 1.0) {
                            return Err(CratermakerError::InvalidInput(
                                "ray_npatt must be >= 1".into(),
                            ));
                        }
                        out.npatt = val.round() as usize;
                    }
                    "reduction" | "ray_reduction" => out.reduction = val,
                    "p" | "ray_p" => out.p = val,
                    "q" | "ray_q" => {
                        if !(val.is_finite() && val >= 1.0) {
                            return Err(CratermakerError::InvalidInput(
                                "ray_q must be >= 1".into(),
                            ));
                        }
                        out.q = val.round() as i32;
                    }
                    other => {
                        return Err(CratermakerError::InvalidInput(format!(
                            "Unknown ray parameter '{other}'"
                        )));
                    }
                }
            }
        }
        out.validate()?;
        Ok(out)
    }

    /// Validate that all ray pattern parameters lie within physically valid bounds.
    pub fn validate(&self) -> Result<()> {
        if self.nmax == 0 {
            return Err(CratermakerError::InvalidInput(
                "ray_nmax must be >= 1".into(),
            ));
        }
        if self.npatt == 0 {
            return Err(CratermakerError::InvalidInput(
                "ray_npatt must be >= 1".into(),
            ));
        }
        if !(self.reduction.is_finite() && self.reduction > 0.0 && self.reduction <= 1.0) {
            return Err(CratermakerError::InvalidInput(
                "ray_reduction must be finite and in (0, 1]".into(),
            ));
        }
        if !(self.p.is_finite() && self.p > 0.0) {
            return Err(CratermakerError::InvalidInput(
                "ray_p must be finite and positive".into(),
            ));
        }
        if self.q < 1 {
            return Err(CratermakerError::InvalidInput("ray_q must be >= 1".into()));
        }
        Ok(())
    }
}
