//! Fast Fourier transforms (the `rustfft` crate) with plans cached per thread, and the periodic low-pass filter built on them.

use rustfft::num_complex::Complex;
use rustfft::{Fft, FftPlanner};
use std::cell::RefCell;
use std::sync::Arc;

thread_local! {
    // The FFT plans and scratch buffer are cached per thread: the same few sizes recur from crater to crater
    static PLANNER: RefCell<FftPlanner<f64>> = RefCell::new(FftPlanner::new());
    static FFT_BUF: RefCell<Vec<Complex<f64>>> = const { RefCell::new(Vec::new()) };
}

/// The plan of a forward (or, with `inverse`, unnormalized inverse) FFT of length `n`.
pub fn plan(n: usize, inverse: bool) -> Arc<dyn Fft<f64>> {
    PLANNER.with(|p| {
        let mut p = p.borrow_mut();
        if inverse { p.plan_fft_inverse(n) } else { p.plan_fft_forward(n) }
    })
}

/// Remove the wavenumbers above `kmax` from periodic samples in place (the samples are one period, evenly spaced). Does nothing
/// if no wavenumber of the samples exceeds `kmax`.
pub fn lowpass_periodic(values: &mut [f64], kmax: usize) {
    let n = values.len();
    if n / 2 <= kmax {
        return;
    }
    let fwd = plan(n, false);
    let inv = plan(n, true);
    FFT_BUF.with(|cell| {
        let mut buf = cell.borrow_mut();
        buf.clear();
        buf.extend(values.iter().map(|&v| Complex::new(v, 0.0)));
        fwd.process(&mut buf);
        // Wavenumber k sits at index k and its conjugate at n - k
        buf[kmax + 1..n - kmax].fill(Complex::new(0.0, 0.0));
        inv.process(&mut buf);
        let scale = 1.0 / n as f64;
        for (v, c) in values.iter_mut().zip(buf.iter()) {
            *v = c.re * scale;
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::TAU;

    #[test]
    fn lowpass_keeps_low_wavenumbers_and_removes_high_ones() {
        let n = 64;
        let t: Vec<f64> = (0..n).map(|i| TAU * i as f64 / n as f64).collect();
        let low: Vec<f64> = t.iter().map(|&x| 1.0 + 0.5 * (3.0 * x).cos() + 0.2 * (5.0 * x).sin()).collect();
        let mut v: Vec<f64> = low.iter().zip(&t).map(|(&l, &x)| l + 0.3 * (20.0 * x).cos()).collect();
        lowpass_periodic(&mut v, 8);
        for (a, b) in v.iter().zip(&low) {
            assert!((a - b).abs() < 1e-12, "{a} vs {b}");
        }
    }
}
