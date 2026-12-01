//! Batch MGGA-6 Group B (7 BR89/MBR/MGGAC exchange functionals):
//! - `XC_MGGA_X_B00` (284, lapl + tau)
//! - `XC_MGGA_X_BR89_EXPLICIT` (586, lapl + tau)
//! - `XC_MGGA_X_BR89_EXPLICIT_1` (602, lapl + tau)
//! - `XC_MGGA_X_MBRXC_BG` (696, tau)
//! - `XC_MGGA_X_MBRXH_BG` (697, tau)
//! - `XC_MGGA_X_MGGAC` (711, tau)
//! - `XC_MGGA_X_MBR` (716, tau)

use std::f64::consts::PI;

use crate::autodiff::DualVec;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{K_FACTOR_C, X2S_SPIN_SQ, X_FACTOR_C};
use crate::mgga::common::{eval_mgga_x_from_fx_xs2_ts, eval_mgga_x_lapl_tau};
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

const BR89_MIN_Q: f64 = 5.0e-13;

/// Brent's root-finding algorithm matching LibXC `xc_math_brent`.
#[inline]
fn brent_root<F: Fn(f64) -> f64>(f: F, mut a: f64, mut b: f64, tol: f64, max_iter: usize) -> f64 {
    let mut fa = f(a);
    let mut fb = f(b);
    if fa == 0.0 {
        return a;
    }
    if fb == 0.0 {
        return b;
    }
    let mut c = b;
    let mut fc = fb;
    let mut d = b - a;
    let mut e = d;

    for _ in 0..max_iter {
        if (fb > 0.0 && fc > 0.0) || (fb < 0.0 && fc < 0.0) {
            c = a;
            fc = fa;
            d = b - a;
            e = d;
        }
        if fc.abs() < fb.abs() {
            a = b;
            b = c;
            c = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }
        let tol1 = 2.0 * f64::EPSILON * b.abs() + 0.5 * tol;
        let xm = 0.5 * (c - b);
        if xm.abs() <= tol1 || fb == 0.0 {
            return b;
        }
        if e.abs() >= tol1 && fa.abs() > fb.abs() {
            let s = fb / fa;
            let (p, q) = if a == c {
                (2.0 * xm * s, 1.0 - s)
            } else {
                let q0 = fa / fc;
                let r = fb / fc;
                (
                    s * (2.0 * xm * q0 * (q0 - r) - (b - a) * (r - 1.0)),
                    (q0 - 1.0) * (r - 1.0) * (s - 1.0),
                )
            };
            let (p, q) = if p > 0.0 { (p, -q) } else { (-p, q) };
            if 2.0 * p < (3.0 * xm * q - (tol1 * q).abs()).min((e * q).abs()) {
                e = d;
                d = p / q;
            } else {
                d = xm;
                e = d;
            }
        } else {
            d = xm;
            e = d;
        }
        a = b;
        fa = fb;
        if d.abs() > tol1 {
            b += d;
        } else {
            b += if xm >= 0.0 { tol1 } else { -tol1 };
        }
        fb = f(b);
    }
    b
}

/// Solves `x * exp(-2x/3) / (x - 2) = 2*pi^(2/3)/(3*Q)` (LibXC `xc_mgga_x_br89_get_x`).
pub(crate) fn br89_get_x_scalar(q: f64) -> f64 {
    let tol = 2.0 * f64::EPSILON;
    if q.abs() < tol {
        return 2.0;
    }
    let rhs = (2.0 / 3.0) * PI.powf(2.0 / 3.0) / q;
    let f = |x: f64| x * (-2.0 * x / 3.0).exp() - rhs * (x - 2.0);
    let (x1, x2) = if rhs > 0.0 {
        (2.0, 2.0 / rhs + 2.0)
    } else {
        (0.0, 2.0)
    };
    brent_root(f, x1, x2, tol, 500)
}

/// Solves `(1 + x)^(5/3) * exp(-2x/3) / (x - 3) = (32*pi)^(2/3)/(6*Q)` (LibXC `xc_mgga_x_mbrxc_get_x`).
fn mbrxc_get_x_scalar(q: f64) -> f64 {
    let tol = 2.0 * f64::EPSILON;
    if q.abs() < tol {
        return 3.0;
    }
    let rhs = (32.0 * PI).powf(2.0 / 3.0) / (6.0 * q);
    let f = |x: f64| (1.0 + x).powf(5.0 / 3.0) * (-2.0 * x / 3.0).exp() - rhs * (x - 3.0);
    let (x1, x2) = if rhs > 0.0 {
        (3.0, 2.0 / rhs + 3.0)
    } else {
        (-1.0, 3.0)
    };
    brent_root(f, x1, x2, tol, 500)
}

/// `br89_x(cQ)` with exact implicit derivative for `DualVec<N>`.
#[inline(always)]
pub(crate) fn br89_x_dv<const N: usize>(q_in: DualVec<N>) -> DualVec<N> {
    let cq = if q_in.val.abs() < BR89_MIN_Q {
        DualVec::constant(if q_in.val > 0.0 { BR89_MIN_Q } else { -BR89_MIN_Q })
    } else {
        q_in
    };
    let x0 = br89_get_x_scalar(cq.val);
    let xm2 = x0 - 2.0;
    let dfdx = (-2.0 / 3.0) * (-2.0 * x0 / 3.0).exp() * (x0 * x0 - 2.0 * x0 + 3.0) / (xm2 * xm2);
    let dxdq = (-2.0 / 3.0) * PI.powf(2.0 / 3.0) / (cq.val * cq.val * dfdx);
    let mut der = [0.0; N];
    for i in 0..N {
        der[i] = dxdq * cq.der[i];
    }
    DualVec { val: x0, der }
}

/// `br89_v(x)` (cancellation-free form from `mgga_x_br89.mpl`).
#[inline(always)]
pub(crate) fn br89_v_dv<const N: usize>(x: DualVec<N>) -> DualVec<N> {
    let pre = -2.0 * PI.cbrt() / X_FACTOR_C;
    let inner = if x.val.abs() < 1e-8 {
        DualVec::constant(0.5) - x * (1.0 / 6.0) + x * x * (1.0 / 24.0)
    } else {
        (1.0 + 0.5 * x) * (-(-x).expm1()) / x - 0.5
    };
    pre * (x / 3.0).exp() * inner
}

/// Explicit Proynov-Gan-Kong inversion `br89_mx(cQ)` (`mgga_x_br89_explicit.mpl`).
#[inline(always)]
fn br89_explicit_x_dv<const N: usize>(q_in: DualVec<N>) -> DualVec<N> {
    const A1: f64 = 1.5255251812009530;
    const A2: f64 = 0.4576575543602858;
    const A3: f64 = 0.4292036732051034;
    const B: [f64; 6] = [
        0.4771976183772063,
        -1.7799813494556270,
        3.8433841862302150,
        -9.5912050880518490,
        2.1730180285916720,
        -30.425133851603660,
    ];
    const C: [f64; 6] = [
        0.7566445420735584,
        -2.6363977871370960,
        5.4745159964232880,
        -12.657308127108290,
        4.1250584725121360,
        -30.425133957163840,
    ];
    const D: [f64; 6] = [
        0.00004435009886795587,
        0.58128653604457910,
        66.742764515940610,
        434.26780897229770,
        824.7765766052239000,
        1657.9652731582120,
    ];
    const E: [f64; 6] = [
        0.00003347285060926091,
        0.47917931023971350,
        62.392268338574240,
        463.14816427938120,
        785.2360350104029000,
        1657.962968223273000000,
    ];
    const UB: f64 = 2.085749716493756;

    let cq = if q_in.val.abs() < BR89_MIN_Q {
        DualVec::constant(if q_in.val > 0.0 { BR89_MIN_Q } else { -BR89_MIN_Q })
    } else {
        q_in
    };
    let y = (2.0 / 3.0) * PI.powf(2.0 / 3.0) / cq;
    let poly = |cs: &[f64; 6], yv: DualVec<N>| -> DualVec<N> {
        cs[0] + yv * (cs[1] + yv * (cs[2] + yv * (cs[3] + yv * (cs[4] + yv * cs[5]))))
    };
    if y.val <= 0.0 {
        let yc = if y.val > -BR89_MIN_Q {
            DualVec::constant(-BR89_MIN_Q)
        } else {
            y
        };
        (-(A1 * yc + A2).atan() + A3) * poly(&C, yc) / poly(&B, yc)
    } else {
        let yc = if y.val < BR89_MIN_Q {
            DualVec::constant(BR89_MIN_Q)
        } else {
            y
        };
        let acsch = (1.0 / (UB * yc)).asinh();
        (acsch + 2.0) * poly(&D, yc) / poly(&E, yc)
    }
}

/// `mbrxc_x(Q)` with exact implicit derivative and `mbrxc_v(x)` (`mgga_x_mbrxc_bg.mpl`).
#[inline(always)]
fn mbrxc_f_from_q<const N: usize>(q_in: DualVec<N>) -> DualVec<N> {
    let x0 = mbrxc_get_x_scalar(q_in.val);
    let x = if q_in.val.abs() < 2.0 * f64::EPSILON {
        DualVec::constant(3.0)
    } else {
        let xm3 = x0 - 3.0;
        let dfdx = (-2.0 / 3.0)
            * (1.0 + x0).powf(2.0 / 3.0)
            * (-2.0 * x0 / 3.0).exp()
            * (x0 * x0 - 3.0 * x0 + 6.0)
            / (xm3 * xm3);
        let dxdq = -(32.0 * PI).powf(2.0 / 3.0) / (6.0 * q_in.val * q_in.val * dfdx);
        let mut der = [0.0; N];
        for i in 0..N {
            der[i] = dxdq * q_in.der[i];
        }
        DualVec { val: x0, der }
    };

    let c_pref = -(32.0 * PI).cbrt() / (8.0 * X_FACTOR_C);
    let x_m_ln1p = if x.val.abs() < 1e-4 {
        x * x * (0.5 - x * (1.0 / 3.0 - x * (0.25 - 0.2 * x)))
    } else {
        x - x.ln_1p()
    };
    let pref = (x_m_ln1p / 3.0).exp();
    let n_over_x = if x.val.abs() < 1e-4 {
        // (8 - exp(-x)*(x^2 + 5x + 8)) / x = 3 - 0.5*x + (1/6)*x^2 - (1/12)*x^3 + (1/40)*x^4 - ...
        DualVec::constant(3.0)
            - 0.5 * x
            + (1.0 / 6.0) * x * x
            - (1.0 / 12.0) * x.powi(3)
            + (1.0 / 40.0) * x.powi(4)
            - (1.0 / 180.0) * x.powi(5)
    } else {
        let qpoly = x * x + 5.0 * x + 8.0;
        (-x * (x + 5.0) - (-x).expm1() * qpoly) / x
    };
    let v = c_pref * pref * n_over_x;
    -0.5 * v
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MggaBatch6BVariant {
    B00,
    Br89Explicit,
    Br89Explicit1,
    MbrxcBg,
    MbrxhBg,
    Mggac,
    Mbr,
}

impl MggaBatch6BVariant {
    pub fn id(self) -> i32 {
        match self {
            Self::B00 => ids::XC_MGGA_X_B00,
            Self::Br89Explicit => ids::XC_MGGA_X_BR89_EXPLICIT,
            Self::Br89Explicit1 => ids::XC_MGGA_X_BR89_EXPLICIT_1,
            Self::MbrxcBg => ids::XC_MGGA_X_MBRXC_BG,
            Self::MbrxhBg => ids::XC_MGGA_X_MBRXH_BG,
            Self::Mggac => ids::XC_MGGA_X_MGGAC,
            Self::Mbr => ids::XC_MGGA_X_MBR,
        }
    }
}

#[derive(Debug, Clone)]
pub struct MggaBatch6B {
    spin: Spin,
    variant: MggaBatch6BVariant,
}

impl MggaBatch6B {
    pub fn new(spin: Spin, variant: MggaBatch6BVariant) -> Self {
        Self { spin, variant }
    }

    pub fn from_id(id: i32, spin: Spin) -> Option<Self> {
        let variant = match id {
            ids::XC_MGGA_X_B00 => MggaBatch6BVariant::B00,
            ids::XC_MGGA_X_BR89_EXPLICIT => MggaBatch6BVariant::Br89Explicit,
            ids::XC_MGGA_X_BR89_EXPLICIT_1 => MggaBatch6BVariant::Br89Explicit1,
            ids::XC_MGGA_X_MBRXC_BG => MggaBatch6BVariant::MbrxcBg,
            ids::XC_MGGA_X_MBRXH_BG => MggaBatch6BVariant::MbrxhBg,
            ids::XC_MGGA_X_MGGAC => MggaBatch6BVariant::Mggac,
            ids::XC_MGGA_X_MBR => MggaBatch6BVariant::Mbr,
            _ => return None,
        };
        Some(Self::new(spin, variant))
    }
}

impl Functional for MggaBatch6B {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.variant.id()).expect("MGGA Batch 6B info")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for MggaBatch6B {
    fn eval_exc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        lapl: Option<&[f64]>,
        tau: &[f64],
        zk: &mut [f64],
    ) {
        self.eval_exc_vxc(np, rho, sigma, lapl, tau, Some(zk), None, None, None, None);
    }

    fn eval_exc_vxc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        lapl: Option<&[f64]>,
        tau: &[f64],
        zk: Option<&mut [f64]>,
        vrho: Option<&mut [f64]>,
        vsigma: Option<&mut [f64]>,
        vlapl: Option<&mut [f64]>,
        vtau: Option<&mut [f64]>,
    ) {
        let variant = self.variant;
        match variant {
            MggaBatch6BVariant::B00
            | MggaBatch6BVariant::Br89Explicit
            | MggaBatch6BVariant::Br89Explicit1 => {
                eval_mgga_x_lapl_tau(
                    self.spin,
                    np,
                    rho,
                    sigma,
                    lapl,
                    tau,
                    zk,
                    vrho,
                    vsigma,
                    vlapl,
                    vtau,
                    |_r, xs2, u, t| match variant {
                        MggaBatch6BVariant::B00 => {
                            let q = (u - 4.0 * t + 0.5 * xs2) / 6.0;
                            let x = br89_x_dv(q);
                            let w = (K_FACTOR_C - t) / (K_FACTOR_C + t);
                            let sw = w * (1.0 - w * w).powi(2);
                            -0.5 * br89_v_dv(x) * (1.0 + 0.928 * sw)
                        }
                        MggaBatch6BVariant::Br89Explicit => {
                            let q = (u - 4.0 * 0.8 * t + 0.8 * 0.5 * xs2) / 6.0;
                            let x = br89_explicit_x_dv(q);
                            -0.5 * br89_v_dv(x)
                        }
                        MggaBatch6BVariant::Br89Explicit1 => {
                            let q = (u - 4.0 * t + 0.5 * xs2) / 6.0;
                            let x = br89_explicit_x_dv(q);
                            -0.5 * br89_v_dv(x)
                        }
                        _ => unreachable!(),
                    },
                );
            }
            MggaBatch6BVariant::MbrxcBg
            | MggaBatch6BVariant::MbrxhBg
            | MggaBatch6BVariant::Mggac
            | MggaBatch6BVariant::Mbr => {
                if let Some(vl) = vlapl {
                    vl.fill(0.0);
                }
                eval_mgga_x_from_fx_xs2_ts(
                    self.spin,
                    np,
                    rho,
                    sigma,
                    tau,
                    zk,
                    vrho,
                    vsigma,
                    vtau,
                    |xs2, ts| match variant {
                        MggaBatch6BVariant::MbrxcBg => {
                            let q = 0.074746 * (2.0 * ts) - K_FACTOR_C + 0.147 * xs2
                                + 0.0032 * xs2 * xs2;
                            mbrxc_f_from_q(q)
                        }
                        MggaBatch6BVariant::MbrxhBg => {
                            let q = 0.23432 * (2.0 * ts) - K_FACTOR_C + 0.089 * xs2
                                + 0.0053 * xs2 * xs2;
                            -0.5 * br89_v_dv(br89_x_dv(q))
                        }
                        MggaBatch6BVariant::Mggac => {
                            const B1: f64 = 3.712;
                            const B2: f64 = 2.0;
                            const B4: f64 = 0.1;
                            const B3: f64 = 2.595 + 0.5197 * B4 + 0.559 * B2;
                            const B5: f64 = -3.0 * B3;
                            let floor = f64::EPSILON.powf(2.0 / 3.0);
                            let frac = ((8.0 * ts - xs2) / (8.0 * ts)).max_val(floor);
                            let a = (ts / K_FACTOR_C) * frac;
                            let q = ((32.0 * PI).powf(2.0 / 3.0) / 6.0)
                                * (1.0 + B4 * a + B5 * a * a)
                                / (B1 + B2 * a + B3 * a * a);
                            mbrxc_f_from_q(q)
                        }
                        MggaBatch6BVariant::Mbr => {
                            const GAMMA: f64 = 1.0;
                            const BETA: f64 = 20.0;
                            const LAMBDA: f64 = 0.877;
                            let two_l_m1_sq = (2.0 * LAMBDA - 1.0).powi(2);
                            let c_lam = LAMBDA * LAMBDA - LAMBDA + 0.5;
                            let y = two_l_m1_sq * X2S_SPIN_SQ * xs2;
                            let f0_sq_m1 = (((700.0 / 27.0) * y + BETA * y * y).ln_1p() / 5.0).expm1();
                            let d_mbr = 2.0 * ts - 0.25 * two_l_m1_sq * xs2;
                            let k_sig_sq = (6.0 * PI * PI).powf(2.0 / 3.0);
                            let q = (6.0 * c_lam * (2.0 * ts - 2.0 * K_FACTOR_C - xs2 / 36.0)
                                + 1.2 * k_sig_sq * f0_sq_m1
                                - 2.0 * GAMMA * d_mbr)
                                / 6.0;
                            -0.5 * br89_v_dv(br89_x_dv(q))
                        }
                        _ => unreachable!(),
                    },
                );
            }
        }
    }
}
