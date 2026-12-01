//! 2D and 1D LDA functionals:
//! - 2D: XC_LDA_C_2D_AMGB (15), XC_LDA_C_2D_PRM (16)
//! - 1D: XC_LDA_C_1D_CSS (18), XC_LDA_C_1D_LOOS (26),
//!       XC_LDA_XC_1D_EHWLRG_1 (536), XC_LDA_XC_1D_EHWLRG_2 (537), XC_LDA_XC_1D_EHWLRG_3 (538),
//!       XC_LDA_X_1D_SOFT (21), XC_LDA_X_1D_EXPONENTIAL (600)

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::lda::{eval_lda_from_rho_zeta, opz_pow_dual};
use crate::special::exp_e1;
use crate::traits::{Functional, LdaFunctional};
use crate::types::{FunctionalInfo, Spin};

/// 2D Wigner-Seitz radius `rs = 1 / sqrt(pi * rho)`
#[inline(always)]
fn rs_2d_dual(rho: Dual) -> Dual {
    Dual::constant(1.0) / (rho * PI).sqrt()
}

/// 1D Wigner-Seitz radius `rs = 1 / (2 * rho)`
#[inline(always)]
fn rs_1d_dual(rho: Dual) -> Dual {
    Dual::constant(0.5) / rho
}

/// 2D AMGB correlation (XC_LDA_C_2D_AMGB, ID = 15)
#[derive(Debug, Clone)]
pub struct LdaC2dAmgb { spin: Spin }
impl LdaC2dAmgb { pub fn new(spin: Spin) -> Self { Self { spin } } }
impl Functional for LdaC2dAmgb {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(ids::XC_LDA_C_2D_AMGB).unwrap() }
    fn spin(&self) -> Spin { self.spin }
}
/// Evaluates 2D AMGB correlation energy per particle as a `Dual` function of `(rs_2d, zeta)`.
#[inline(always)]
pub(crate) fn amgb_2d_dual(rs: Dual, zeta: Dual) -> Dual {
    const AA: [f64; 3] = [-0.1925, 0.117331, 0.0234188];
    const BB: [f64; 3] = [0.0863136, -3.394e-2, -0.037093];
    const CC: [f64; 3] = [0.0572384, -7.66765e-3, 0.0163618];
    const EE: [f64; 3] = [1.0022, 0.4133, 1.424301];
    const FF: [f64; 3] = [-0.02069, 0.0, 0.0];
    const GG: [f64; 3] = [0.33997, 6.68467e-2, 0.0];
    const HH: [f64; 3] = [1.747e-2, 7.799e-4, 1.163099];
    const BETA: f64 = 1.3386;

    let rs2 = rs * rs;
    let rs3 = rs2 * rs;
    let rs32 = rs * rs.sqrt();
    let alpha = |i: usize| -> Dual {
        let dd = -AA[i] * HH[i];
        let den = rs * EE[i] + rs32 * FF[i] + rs2 * GG[i] + rs3 * HH[i];
        Dual::constant(AA[i]) + (rs * BB[i] + rs2 * CC[i] + rs3 * dd) * (Dual::constant(1.0) / den).ln_1p()
    };
    let z2 = zeta * zeta;
    let z4 = z2 * z2;
    let fz_2d_m1 = (opz_pow_dual(zeta, 1.5) + opz_pow_dual(-zeta, 1.5)) * 0.5 - 1.0;
    let res = fz_2d_m1 - z2 * (3.0 / 8.0) - z4 * (3.0 / 128.0);
    let ex6 = res * (-4.0 * 2.0_f64.sqrt() / (3.0 * PI)) / rs;
    alpha(0) + alpha(1) * z2 + alpha(2) * z4 + (-rs * BETA).expm1() * ex6
}

impl LdaFunctional for LdaC2dAmgb {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) { self.eval_exc_vxc(np, rho, Some(zk), None); }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>) {
        eval_lda_from_rho_zeta(self.spin, np, rho, zk, vrho, |rtot, zeta| {
            amgb_2d_dual(rs_2d_dual(rtot), zeta)
        });
    }
    fn eval_fxc(&self, _np: usize, _rho: &[f64], _v2rho2: &mut [f64]) {}
}

/// 2D PRM correlation (XC_LDA_C_2D_PRM, ID = 16)
#[derive(Debug, Clone)]
pub struct LdaC2dPrm { spin: Spin, n_elec: f64 }
impl LdaC2dPrm { pub fn new(spin: Spin) -> Self { Self { spin, n_elec: 2.0 } } }
impl Functional for LdaC2dPrm {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(ids::XC_LDA_C_2D_PRM).unwrap() }
    fn spin(&self) -> Spin { self.spin }
}
impl LdaFunctional for LdaC2dPrm {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) { self.eval_exc_vxc(np, rho, Some(zk), None); }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>) {
        let q = 3.9274_f64;
        let c = PI / (2.0 * (self.n_elec - 1.0) * q * q);
        let sqpi = PI.sqrt();
        eval_lda_from_rho_zeta(self.spin, np, rho, zk, vrho, |rtot, _zeta| {
            let rs = rs_2d_dual(rtot);
            let beta = Dual::constant(q / sqpi) / rs;
            let phi_m1 = Dual::constant(-sqpi) / (beta * 2.0 + sqpi);
            let phi = phi_m1 + 1.0;
            let f0 = beta * phi_m1 * (sqpi / (2.0 * (2.0 + c).sqrt()))
                + phi * phi_m1 / (2.0 + c)
                + (phi * phi / beta) * (sqpi / (4.0 * (2.0 + c).powf(1.5)))
                + beta * phi_m1 * (sqpi / (1.0 + c).sqrt())
                + phi / (1.0 + c);
            f0 * (PI / (2.0 * q * q))
        });
    }
    fn eval_fxc(&self, _np: usize, _rho: &[f64], _v2rho2: &mut [f64]) {}
}

/// 1D Casula, Sorella & Senatore correlation (XC_LDA_C_1D_CSS, ID = 18)
#[derive(Debug, Clone)]
pub struct LdaC1dCss { spin: Spin }
impl LdaC1dCss { pub fn new(spin: Spin) -> Self { Self { spin } } }
impl Functional for LdaC1dCss {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(ids::XC_LDA_C_1D_CSS).unwrap() }
    fn spin(&self) -> Spin { self.spin }
}
impl LdaFunctional for LdaC1dCss {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) { self.eval_exc_vxc(np, rho, Some(zk), None); }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>) {
        // Default: interaction = 1 (soft-Coulomb), beta = 1.0 -> par_para[8], par_ferro[0]
        const PARA: [f64; 10] = [18.40, 0.0, 7.501, 0.10185, 0.012827, 2.0, 3.0, 1.511, 0.258, 4.424];
        const FERRO: [f64; 10] = [5.24, 0.0, 1.568, 0.12856, 0.003201, 2.0, 3.0, 0.0538, 1.56e-5, 2.958];
        let f_aux = |a: &[f64; 10], rs: Dual| -> Dual {
            -(rs + rs * rs * a[4]) * (rs * a[7] + rs.powf(a[9]) * a[8]).ln_1p()
                / ((Dual::constant(a[0]) + rs * a[1] + rs.powf(a[5]) * a[2] + rs.powf(a[6]) * a[3]) * 2.0)
        };
        eval_lda_from_rho_zeta(self.spin, np, rho, zk, vrho, |rtot, zeta| {
            let rs = rs_1d_dual(rtot);
            let e0 = f_aux(&PARA, rs);
            if zeta.val == 0.0 && zeta.der == 0.0 {
                e0
            } else {
                let e1 = f_aux(&FERRO, rs);
                e0 + (e1 - e0) * (zeta * zeta)
            }
        });
    }
    fn eval_fxc(&self, _np: usize, _rho: &[f64], _v2rho2: &mut [f64]) {}
}

/// 1D Loos correlation (XC_LDA_C_1D_LOOS, ID = 26)
#[derive(Debug, Clone)]
pub struct LdaC1dLoos { spin: Spin }
impl LdaC1dLoos { pub fn new(spin: Spin) -> Self { Self { spin } } }
impl Functional for LdaC1dLoos {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(ids::XC_LDA_C_1D_LOOS).unwrap() }
    fn spin(&self) -> Spin { self.spin }
}
impl LdaFunctional for LdaC1dLoos {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) { self.eval_exc_vxc(np, rho, Some(zk), None); }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>) {
        let eta0 = -(2.0 * PI).sqrt().ln() + 0.75;
        let eta1 = 0.359933;
        let eps0 = -PI * PI / 360.0;
        let eps1 = 0.00845;
        let kappa = 0.414254_f64;
        let c0 = kappa * eta0;
        let c1 = 4.0 * kappa * eta0 + kappa * kappa.sqrt() * eta1;
        let c2 = 5.0 * eps0 + eps1 / kappa;
        let c3 = eps1;
        eval_lda_from_rho_zeta(self.spin, np, rho, zk, vrho, |rtot, _zeta| {
            let rs = rs_1d_dual(rtot);
            let t = Dual::constant(2.0) / ((rs * (4.0 * kappa) + 1.0).sqrt() + 1.0);
            let omt = Dual::constant(1.0) - t;
            t * t * (omt.powi(3) * c0 + t * omt * omt * c1 + t * t * omt * c2 + t.powi(3) * c3)
        });
    }
    fn eval_fxc(&self, _np: usize, _rho: &[f64], _v2rho2: &mut [f64]) {}
}

/// 1D EHWLRG XC functionals (IDs 536, 537, 538)
#[derive(Debug, Clone)]
pub struct LdaXc1dEhwlrg { spin: Spin, id: i32, alpha: f64, a1: f64, a2: f64, a3: f64 }
impl LdaXc1dEhwlrg {
    pub fn new_1(spin: Spin) -> Self { Self { spin, id: ids::XC_LDA_XC_1D_EHWLRG_1, alpha: 0.638, a1: -0.803, a2: 0.82, a3: -0.47 } }
    pub fn new_2(spin: Spin) -> Self { Self { spin, id: ids::XC_LDA_XC_1D_EHWLRG_2, alpha: 0.604, a1: -0.74, a2: 0.68, a3: -0.38 } }
    pub fn new_3(spin: Spin) -> Self { Self { spin, id: ids::XC_LDA_XC_1D_EHWLRG_3, alpha: 0.61, a1: -0.77, a2: 0.79, a3: -0.48 } }
}
impl Functional for LdaXc1dEhwlrg {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(self.id).expect("EHWLRG info exists") }
    fn spin(&self) -> Spin { self.spin }
}
impl LdaFunctional for LdaXc1dEhwlrg {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) { self.eval_exc_vxc(np, rho, Some(zk), None); }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>) {
        let (alpha, a1, a2, a3) = (self.alpha, self.a1, self.a2, self.a3);
        eval_lda_from_rho_zeta(self.spin, np, rho, zk, vrho, |rtot, _zeta| {
            (Dual::constant(a1) + rtot * a2 + rtot * rtot * a3) * rtot.powf(alpha)
        });
    }
    fn eval_fxc(&self, _np: usize, _rho: &[f64], _v2rho2: &mut [f64]) {}
}

/// Modified Bessel function I_0(x) for x in [0, 2]
#[inline(always)]
fn bessel_i0_small(x: f64) -> f64 {
    let t = (x / 3.75) * (x / 3.75);
    1.0 + t * (3.5156229 + t * (3.0899424 + t * (1.2067492 + t * (0.2659732 + t * (0.0360768 + t * 0.0045813)))))
}

/// Modified Bessel function K_0(x) for x > 0 (accurate to ~1e-15 via series / Chebyshev)
#[inline(always)]
fn bessel_k0(x: f64) -> f64 {
    if x <= 2.0 {
        // Exact power series: K_0(x) = -(ln(x/2) + gamma)*I_0(x) + sum_{k=1}^infty H_k (x^2/4)^k / (k!)^2
        let y = 0.25 * x * x;
        let mut i0 = 1.0;
        let mut s = 0.0;
        let mut term = 1.0;
        let mut hk = 0.0;
        for k in 1..=25 {
            let kf = k as f64;
            term *= y / (kf * kf);
            i0 += term;
            hk += 1.0 / kf;
            let add = hk * term;
            s += add;
            if add < 1e-17 * (i0 + s) {
                break;
            }
        }
        const EULER_GAMMA: f64 = 0.577215664901532860606512090082402431;
        -((0.5 * x).ln() + EULER_GAMMA) * i0 + s
    } else if x > 700.0 {
        0.0
    } else {
        // Use exact integral representation K_0(x) = exp(-x) * int_0^inf exp(-x*t) / sqrt(t*(t+2)) dt
        // With t = u^2 / (1 - u^2), dt = 2u/(1-u^2)^2 du; or Gauss-Laguerre / tanh-sinh.
        // Even faster & 1e-15 accurate for x > 2: K_0(x) = exp(-x)/sqrt(x) * int_0^inf exp(-s) / sqrt(s*(2 + s/x)) ds
        // Substitute s = v^2: K_0(x) = exp(-x)*sqrt(2/x) * int_0^inf exp(-v^2) / sqrt(1 + v^2/(2x)) dv
        // On v in [0, 6.5], 32-pt Gauss-Legendre is exact to < 1e-16!
        let _ = bessel_i0_small;
        const GL16_X: [f64; 16] = [
            0.005299532504175034, 0.027712488463383712, 0.06718439880608413,  0.12229779582249848,
            0.19106187779867812,  0.2709916111713863,   0.35919822461037054,  0.45249374508118127,
            0.5475062549188187,   0.6408017753896295,   0.7290083888286137,   0.8089381222013219,
            0.8777022041775015,   0.9328156011939159,   0.9722875115366163,   0.994700467495825,
        ];
        const GL16_W: [f64; 16] = [
            0.013576229705877047, 0.031126761969323946, 0.04757925584124639,  0.062314485627766936,
            0.07479799440828837,  0.08457825969750127,  0.09130170752246179,  0.09472530522753425,
            0.09472530522753425,  0.09130170752246179,  0.08457825969750127,  0.07479799440828837,
            0.062314485627766936, 0.04757925584124639,  0.031126761969323946, 0.013576229705877047,
        ];
        let mut sum = 0.0;
        let inv2x = 0.5 / x;
        for panel in 0..2 {
            let a = (panel as f64) * 3.25;
            let b = a + 3.25;
            let len = b - a;
            for k in 0..16 {
                let v = a + len * GL16_X[k];
                let v2 = v * v;
                sum += len * GL16_W[k] * (-v2).exp() / (1.0 + v2 * inv2x).sqrt();
            }
        }
        (-x).exp() * (2.0 / x).sqrt() * sum
    }
}

/// Evaluates `int_0^X f(x) dx` and `int_0^X x f(x) dx` as Dual numbers in `X`
/// using x = X * u^2 (removes log singularity at 0) with 2-panel 16-pt Gauss-Legendre.
#[inline(always)]
fn eval_1d_integrals_dual<F: Fn(f64) -> f64>(x_hi: Dual, f: F) -> (Dual, Dual) {
    const GL16_X: [f64; 16] = [
        0.005299532504175034, 0.027712488463383712, 0.06718439880608413,  0.12229779582249848,
        0.19106187779867812,  0.2709916111713863,   0.35919822461037054,  0.45249374508118127,
        0.5475062549188187,   0.6408017753896295,   0.7290083888286137,   0.8089381222013219,
        0.8777022041775015,   0.9328156011939159,   0.9722875115366163,   0.994700467495825,
    ];
    const GL16_W: [f64; 16] = [
        0.013576229705877047, 0.031126761969323946, 0.04757925584124639,  0.062314485627766936,
        0.07479799440828837,  0.08457825969750127,  0.09130170752246179,  0.09472530522753425,
        0.09472530522753425,  0.09130170752246179,  0.08457825969750127,  0.07479799440828837,
        0.062314485627766936, 0.04757925584124639,  0.031126761969323946, 0.013576229705877047,
    ];
    let x = x_hi.val;
    if x <= 0.0 {
        return (Dual::constant(0.0), Dual::constant(0.0));
    }
    let mut i1 = 0.0;
    let mut i2 = 0.0;
    for panel in 0..4 {
        let a = (panel as f64) * 0.25;
        for k in 0..16 {
            let u = a + 0.25 * GL16_X[k];
            let du = 0.25 * GL16_W[k];
            let u2 = u * u;
            let u5 = u2 * u2 * u;
            let u6 = u5 * u;
            let xv = x * u6;
            let dx = 6.0 * x * u5 * du;
            let fv = f(xv);
            i1 += fv * dx;
            i2 += xv * fv * dx;
        }
    }
    let fx = f(x);
    (
        Dual::new(i1, x_hi.der * fx),
        Dual::new(i2, x_hi.der * x * fx),
    )
}

/// 1D Exchange functionals: soft-Coulomb (XC_LDA_X_1D_SOFT, 21) and exponential (XC_LDA_X_1D_EXPONENTIAL, 600)
#[derive(Debug, Clone)]
pub struct LdaX1d {
    spin: Spin,
    id: i32,
    beta: f64,
    is_soft: bool,
}

impl LdaX1d {
    pub fn new_soft(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_X_1D_SOFT, beta: 1.0, is_soft: true }
    }
    pub fn new_exponential(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_X_1D_EXPONENTIAL, beta: 1.0, is_soft: false }
    }
}

impl Functional for LdaX1d {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(self.id).expect("1D X info exists") }
    fn spin(&self) -> Spin { self.spin }
}

impl LdaFunctional for LdaX1d {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) { self.eval_exc_vxc(np, rho, Some(zk), None); }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>) {
        let beta = self.beta;
        let is_soft = self.is_soft;
        eval_lda_from_rho_zeta(self.spin, np, rho, zk, vrho, |rtot, zeta| {
            let rs = rs_1d_dual(rtot);
            let r_big = Dual::constant(0.5 * PI * beta) / rs;
            let mut sum = Dual::constant(0.0);
            for sgn in [1.0, -1.0] {
                let zp = zeta * sgn;
                if 1.0 + zp.val <= 1e-15 {
                    continue;
                }
                let opz = zp + 1.0;
                let upper = opz * r_big;
                let (i1, i2) = if is_soft {
                    eval_1d_integrals_dual(upper, |x| 2.0 * bessel_k0(x))
                } else {
                    eval_1d_integrals_dual(upper, |x| exp_e1(x * x))
                };
                sum = sum - (opz * i1 - i2 / r_big) / (4.0 * PI * beta);
            }
            sum
        });
    }
    fn eval_fxc(&self, _np: usize, _rho: &[f64], _v2rho2: &mut [f64]) {}
}
