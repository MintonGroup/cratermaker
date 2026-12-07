//! Fast Fourier transforms (`realfft` and `rustfft`) with plans and scratch buffers cached per thread,
//! and the periodic low-pass filter and real inverse transforms built on them.

use realfft::{ComplexToReal, RealFftPlanner, RealToComplex};
use rustfft::num_complex::Complex;
use rustfft::{Fft, FftPlanner};
use std::cell::RefCell;
use std::sync::Arc;

thread_local! {
    static COMPLEX_PLANNER: RefCell<FftPlanner<f64>> = RefCell::new(FftPlanner::new());
    static REAL_PLANNER: RefCell<RealFftPlanner<f64>> = RefCell::new(RealFftPlanner::new());
    static SPEC_BUF: RefCell<Vec<Complex<f64>>> = const { RefCell::new(Vec::new()) };
    static SCRATCH_BUF: RefCell<Vec<Complex<f64>>> = const { RefCell::new(Vec::new()) };
}

/// Cached complex forward (or, with `inverse`, unnormalized inverse) FFT plan of length `n`.
pub fn plan(n: usize, inverse: bool) -> Arc<dyn Fft<f64>> {
    COMPLEX_PLANNER.with(|p| {
        let mut p = p.borrow_mut();
        if inverse {
            p.plan_fft_inverse(n)
        } else {
            p.plan_fft_forward(n)
        }
    })
}

/// Cached real-to-complex forward FFT plan (`n` real -> `n / 2 + 1` complex).
pub fn plan_r2c(n: usize) -> Arc<dyn RealToComplex<f64>> {
    REAL_PLANNER.with(|p| p.borrow_mut().plan_fft_forward(n))
}

/// Cached unnormalized complex-to-real inverse FFT plan (`n / 2 + 1` complex -> `n` real).
pub fn plan_c2r(n: usize) -> Arc<dyn ComplexToReal<f64>> {
    REAL_PLANNER.with(|p| p.borrow_mut().plan_fft_inverse(n))
}

/// Unnormalized real inverse DFT from a half-spectrum `spec` of length `out.len() / 2 + 1` into `out`.
///
/// Mutates `spec` in place as workspace and enforces zero imaginary parts at DC and (when even) Nyquist.
pub fn irfft_unnormalized(spec: &mut [Complex<f64>], out: &mut [f64]) {
    let n = out.len();
    if n == 0 {
        return;
    }
    if n == 1 {
        out[0] = spec.first().map_or(0.0, |c| c.re);
        return;
    }
    debug_assert_eq!(spec.len(), n / 2 + 1);
    spec[0].im = 0.0;
    if n.is_multiple_of(2) {
        spec[n / 2].im = 0.0;
    }
    let c2r = plan_c2r(n);
    SCRATCH_BUF.with(|cell| {
        let mut scratch = cell.borrow_mut();
        let need = c2r.get_scratch_len();
        if scratch.len() < need {
            scratch.resize(need, Complex::new(0.0, 0.0));
        }
        c2r.process_with_scratch(spec, out, &mut scratch[..need])
            .expect("irfft_unnormalized buffer lengths and Hermitian endpoints validated");
    });
}

/// Remove the wavenumbers above `kmax` from periodic samples in place (the samples are one period, evenly spaced).
/// Does nothing if no wavenumber of the samples exceeds `kmax`.
pub fn lowpass_periodic(values: &mut [f64], kmax: usize) {
    let n = values.len();
    if n / 2 <= kmax {
        return;
    }
    let r2c = plan_r2c(n);
    let c2r = plan_c2r(n);
    let n_spec = n / 2 + 1;
    SPEC_BUF.with(|spec_cell| {
        let mut spec = spec_cell.borrow_mut();
        if spec.len() < n_spec {
            spec.resize(n_spec, Complex::new(0.0, 0.0));
        }
        SCRATCH_BUF.with(|scratch_cell| {
            let mut scratch = scratch_cell.borrow_mut();
            let need = r2c.get_scratch_len().max(c2r.get_scratch_len());
            if scratch.len() < need {
                scratch.resize(need, Complex::new(0.0, 0.0));
            }
            r2c.process_with_scratch(
                values,
                &mut spec[..n_spec],
                &mut scratch[..r2c.get_scratch_len()],
            )
            .expect("r2c buffer lengths validated");
            spec[kmax + 1..n_spec].fill(Complex::new(0.0, 0.0));
            spec[0].im = 0.0;
            c2r.process_with_scratch(
                &mut spec[..n_spec],
                values,
                &mut scratch[..c2r.get_scratch_len()],
            )
            .expect("c2r buffer lengths validated");
        });
    });
    let scale = 1.0 / n as f64;
    for v in values.iter_mut() {
        *v *= scale;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::TAU;

    #[test]
    fn lowpass_keeps_low_wavenumbers_and_removes_high_ones() {
        for n in [64usize, 65usize] {
            let t: Vec<f64> = (0..n).map(|i| TAU * i as f64 / n as f64).collect();
            let low: Vec<f64> = t
                .iter()
                .map(|&x| 1.0 + 0.5 * (3.0 * x).cos() + 0.2 * (5.0 * x).sin())
                .collect();
            let mut v: Vec<f64> = low
                .iter()
                .zip(&t)
                .map(|(&l, &x)| l + 0.3 * (20.0 * x).cos())
                .collect();
            lowpass_periodic(&mut v, 8);
            for (a, b) in v.iter().zip(&low) {
                assert!((a - b).abs() < 1e-12, "n={n}: {a} vs {b}");
            }
        }
    }

    #[test]
    fn irfft_matches_hermitian_complex_ifft() {
        for n in [32usize, 33usize] {
            let n_half = n / 2 + 1;
            let mut spec: Vec<Complex<f64>> = (0..n_half)
                .map(|k| Complex::new(0.3 * k as f64 + 1.0, -0.2 * k as f64))
                .collect();
            spec[0].im = 0.0;
            if n.is_multiple_of(2) {
                spec[n / 2].im = 0.0;
            }
            let mut full = vec![Complex::new(0.0, 0.0); n];
            full[0] = spec[0];
            for k in 1..n.div_ceil(2) {
                full[k] = spec[k];
                full[n - k] = spec[k].conj();
            }
            if n.is_multiple_of(2) {
                full[n / 2] = spec[n / 2];
            }
            plan(n, true).process(&mut full);
            let mut real_out = vec![0.0; n];
            irfft_unnormalized(&mut spec, &mut real_out);
            for (a, b) in real_out.iter().zip(&full) {
                assert!((a - b.re).abs() < 1e-11, "n={n}: {a} vs {}", b.re);
                assert!(b.im.abs() < 1e-11);
            }
        }
    }
}
