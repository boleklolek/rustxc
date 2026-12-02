//! Forward-mode automatic differentiation (`Dual`, `DualVec<N>`, `Dual2<N>`).

mod dual;
mod dualvec;
mod dual2;

pub use dual::Dual;
pub use dualvec::DualVec;
pub use dual2::Dual2;

/// Shared helper for dilogarithm Li_2(x) and its derivative for x in [-1, 0].
#[inline(always)]
fn dilog_val_der(x: f64) -> (f64, f64) {
    let val = if x == 0.0 {
        0.0
    } else if x.abs() <= 0.5 {
        let mut sum = 0.0;
        let mut term = x;
        for k in 1..=60 {
            let kf = k as f64;
            let add = term / (kf * kf);
            sum += add;
            if add.abs() <= 1e-17 * sum.abs().max(1e-30) {
                break;
            }
            term *= x;
        }
        sum
    } else {
        // x in [-1, -0.5): Li_2(x) = -Li_2(x/(x-1)) - 0.5 * ln^2(1 - x)
        let w = x / (x - 1.0);
        let mut sum = 0.0;
        let mut term = w;
        for k in 1..=60 {
            let kf = k as f64;
            let add = term / (kf * kf);
            sum += add;
            if add.abs() <= 1e-17 * sum.abs().max(1e-30) {
                break;
            }
            term *= w;
        }
        let l = (-x).ln_1p();
        -sum - 0.5 * l * l
    };
    let d = if x.abs() < 1e-12 {
        1.0 + 0.5 * x + x * x / 3.0
    } else {
        -(-x).ln_1p() / x
    };
    (val, d)
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    #[test]
    fn test_erfcx_dual() {
        let x = 1.5;
        let d = Dual::var(x).erfcx();
        let h = 1e-7;
        let fd = (Dual::var(x + h).erfcx().val - Dual::var(x - h).erfcx().val) / (2.0 * h);
        assert_relative_eq!(d.der, fd, epsilon = 1e-8);
    }

    #[test]
    fn test_exp_e1_dual() {
        let x = 2.0;
        let d = Dual::var(x).exp_e1();
        let h = 1e-7;
        let fd = (Dual::var(x + h).exp_e1().val - Dual::var(x - h).exp_e1().val) / (2.0 * h);
        assert_relative_eq!(d.der, fd, epsilon = 1e-8);
    }

    #[test]
    fn test_dualvec_matches_dual_multivar() {
        // f(x, y, z) = exp(x * y) / (1 + z^2) + ln(x + z) * sqrt(y) + erf(x - y) + erfcx(z) + exp_e1(x) + dilog(-0.3 * y)
        let (x, y, z) = (1.3, 0.7, 2.1);

        let dv = {
            let x = DualVec::<3>::var(x, 0);
            let y = DualVec::<3>::var(y, 1);
            let z = DualVec::<3>::var(z, 2);
            (x * y).exp() / (1.0 + z * z)
                + (x + z).ln() * y.sqrt()
                + (x - y).erf()
                + z.erfcx()
                + x.exp_e1()
                + (-0.3 * y).dilog()
                + x.pow_dual(y)
                + (z * 0.2).atanh()
                + x.cbrt()
                + (y * 0.5).tanh()
        };

        let eval_scalar = |dx: f64, dy: f64, dz: f64| {
            let x = Dual::new(x, dx);
            let y = Dual::new(y, dy);
            let z = Dual::new(z, dz);
            (x * y).exp() / (1.0 + z * z)
                + (x + z).ln() * y.sqrt()
                + (x - y).erf()
                + z.erfcx()
                + x.exp_e1()
                + (-0.3 * y).dilog()
                + x.pow_dual(y)
                + (z * 0.2).atanh()
                + x.cbrt()
                + (y * 0.5).tanh()
        };

        let rx = eval_scalar(1.0, 0.0, 0.0);
        let ry = eval_scalar(0.0, 1.0, 0.0);
        let rz = eval_scalar(0.0, 0.0, 1.0);

        assert_relative_eq!(dv.val, rx.val, epsilon = 1e-14);
        assert_relative_eq!(dv.der[0], rx.der, epsilon = 1e-14);
        assert_relative_eq!(dv.der[1], ry.der, epsilon = 1e-14);
        assert_relative_eq!(dv.der[2], rz.der, epsilon = 1e-14);
    }

    #[test]
    fn test_dual2_hessian_matches_fd() {
        let eval_d2 = |x: f64, y: f64| -> Dual2<2> {
            let x = Dual2::<2>::var(x, 0);
            let y = Dual2::<2>::var(y, 1);
            (x * y).exp() / (1.0 + y * y)
                + (x + y).ln() * y.sqrt()
                + x.cbrt() * (y * 0.4).asinh()
                + (x * 0.3).atan()
                + (y * 0.5).tanh()
                + (x - y).erf()
                + (x * 0.2).expm1() * (y * 0.3).ln_1p()
                + x.powf(4.0 / 3.0) * y.powi(3)
        };
        let eval_dv = |x: f64, y: f64| -> DualVec<2> {
            let x = DualVec::<2>::var(x, 0);
            let y = DualVec::<2>::var(y, 1);
            (x * y).exp() / (1.0 + y * y)
                + (x + y).ln() * y.sqrt()
                + x.cbrt() * (y * 0.4).asinh()
                + (x * 0.3).atan()
                + (y * 0.5).tanh()
                + (x - y).erf()
                + (x * 0.2).expm1() * (y * 0.3).ln_1p()
                + x.powf(4.0 / 3.0) * y.powi(3)
        };

        let (x, y) = (1.3, 0.7);
        let r2 = eval_d2(x, y);
        let r1 = eval_dv(x, y);
        assert_relative_eq!(r2.val, r1.val, epsilon = 1e-13);
        assert_relative_eq!(r2.der[0], r1.der[0], epsilon = 1e-13);
        assert_relative_eq!(r2.der[1], r1.der[1], epsilon = 1e-13);

        let h = 1e-6;
        let dx_p = eval_dv(x + h, y).der;
        let dx_m = eval_dv(x - h, y).der;
        let dy_p = eval_dv(x, y + h).der;
        let dy_m = eval_dv(x, y - h).der;

        let h00 = (dx_p[0] - dx_m[0]) / (2.0 * h);
        let h01 = (dy_p[0] - dy_m[0]) / (2.0 * h);
        let h10 = (dx_p[1] - dx_m[1]) / (2.0 * h);
        let h11 = (dy_p[1] - dy_m[1]) / (2.0 * h);

        assert_relative_eq!(r2.hes[0][0], h00, max_relative = 1e-8);
        assert_relative_eq!(r2.hes[0][1], h01, max_relative = 1e-8);
        assert_relative_eq!(r2.hes[1][0], h10, max_relative = 1e-8);
        assert_relative_eq!(r2.hes[1][1], h11, max_relative = 1e-8);
    }
}
