//! Ray-pattern and topographic degradation parameter configurations.

use crate::{CratermakerError, Result};
use std::f64::consts::PI;

/// Default critical angle of repose (degrees) for fresh lunar crater walls.
pub const DEFAULT_CRITICAL_SLOPE_ANGLE: f64 = 40.0;
/// Lower bound (m) of the calibrated lunar morphometry diameter range.
pub const VALID_DIAMETER_MIN: f64 = 100.0;
/// Upper bound (m) of the calibrated lunar morphometry diameter range.
pub const VALID_DIAMETER_MAX: f64 = 3.0e6;

/// Default CTEM / Blevins et al. (2025) ray pattern parameters.
pub const DEFAULT_RAY_NMAX: usize = 5;
pub const DEFAULT_RAY_NPATT: usize = 8;
pub const DEFAULT_RAY_REDUCTION: f64 = 0.5;
pub const DEFAULT_RAY_P: f64 = 2.0;
pub const DEFAULT_RAY_Q: i32 = 4;
/// Default distal degradation & ray extent factor `fe` (in crater radii `R`, Minton et al. 2019).
pub const DEFAULT_DEGRADATION_FE: f64 = 20.0;
/// Default scaling factor of the ejecta burial degradation, `k = ejecta_soften_factor * thickness^2`.
pub const DEFAULT_EJECTA_SOFTEN_FACTOR: f64 = 1.50;

/// Default Minton et al. (2019) degradation function parameters.
pub const DEFAULT_DEG_RB: f64 = 0.5e3;
pub const DEFAULT_DEG_PSI_1: f64 = 2.0;
pub const DEFAULT_DEG_PSI_2: f64 = 1.2;
pub const DEFAULT_DEG_DELTA: f64 = 0.5;
pub const DEFAULT_DEG_KV1: f64 = 0.1560765654825957;
pub const DEFAULT_DEG_NEQ1: f64 = 0.0084;
pub const DEFAULT_DEG_ETA: f64 = 3.2;
pub const DEFAULT_DEG_GAMMA: f64 = 2.0;
pub const DEFAULT_DEG_BETA: f64 = 2.0;

/// Configurable parameters for the Minton et al. (2019) smoothly broken power-law degradation function.
#[derive(Clone, Copy, Debug)]
pub struct DegradationParams {
    pub fe: f64,
    pub rb: f64,
    pub psi_1: f64,
    pub psi_2: f64,
    pub delta: f64,
    pub kv1: f64,
    pub neq1: f64,
    pub eta: f64,
    pub gamma: f64,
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
            self.kv1
                * (PI
                    * self.fe.powi(2)
                    * self.neq1
                    * (self.gamma * self.beta
                        / ((self.eta - 2.0) * (self.beta + self.gamma - self.eta))))
                    .powf(-self.gamma / (self.eta - self.beta))
        }
    }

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

    #[inline]
    pub fn smooth_broken(&self, r: f64, a: f64) -> f64 {
        let xr = r / self.rb;
        a * xr.powf(self.psi_1)
            * (0.5 * (1.0 + xr.powf(1.0 / self.delta))).powf((self.psi_2 - self.psi_1) * self.delta)
    }
}

/// Configurable parameters for the CTEM / Blevins et al. (2025) layered ray pattern model.
#[derive(Clone, Copy, Debug)]
pub struct RayParams {
    pub nmax: usize,
    pub npatt: usize,
    pub reduction: f64,
    pub p: f64,
    pub q: i32,
}

impl Default for RayParams {
    fn default() -> Self {
        Self {
            nmax: DEFAULT_RAY_NMAX,
            npatt: DEFAULT_RAY_NPATT,
            reduction: DEFAULT_RAY_REDUCTION,
            p: DEFAULT_RAY_P,
            q: DEFAULT_RAY_Q,
        }
    }
}

impl RayParams {
    /// Parse optional ray parameter overrides and validate the resulting configuration.
    pub fn from_map(params: Option<&std::collections::HashMap<String, f64>>) -> Result<Self> {
        let mut out = Self::default();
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
