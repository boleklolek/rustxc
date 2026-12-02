//! Family-agnostic `DualVec` mathematical helpers shared across LDA, GGA, and Meta-GGA functionals.

use crate::autodiff::DualVec;
use crate::constants::RS_FACTOR;
use crate::lda::pw92::{Pw92ComponentParams, PARAMS_PW, PARAMS_PW_MOD};

/// 3D Wigner-Seitz radius $r_s = (3 / (4\pi\rho))^{1/3}$ for `DualVec<N>`.
#[inline(always)]
pub(crate) fn rs_3d_dv<const N: usize>(rho: DualVec<N>) -> DualVec<N> {
    DualVec::constant(RS_FACTOR) / rho.cbrt()
}

/// Safe $(1 + z)^p$ for `DualVec<N>` (zero when $1 + z \le 0$).
#[inline(always)]
pub(crate) fn opz_pow_dv<const N: usize>(z: DualVec<N>, p: f64) -> DualVec<N> {
    let opz = DualVec::constant(1.0) + z;
    if opz.val <= 0.0 {
        DualVec::constant(0.0)
    } else {
        opz.powf(p)
    }
}

/// Standard spin-interpolation function $f(\zeta) = \frac{(1+\zeta)^{4/3} + (1-\zeta)^{4/3} - 2}{2^{4/3} - 2}$.
#[inline(always)]
pub(crate) fn f_zeta_dv<const N: usize>(z: DualVec<N>) -> DualVec<N> {
    let denom = 2.0_f64.powf(4.0 / 3.0) - 2.0;
    (opz_pow_dv(z, 4.0 / 3.0) + opz_pow_dv(-z, 4.0 / 3.0) - 2.0) / denom
}

/// Kinetic spin-scaling function $d_s(\zeta) = \frac{(1+\zeta)^{5/3} + (1-\zeta)^{5/3}}{2}$.
#[inline(always)]
pub(crate) fn f_zeta_k_dv<const N: usize>(z: DualVec<N>) -> DualVec<N> {
    (opz_pow_dv(z, 5.0 / 3.0) + opz_pow_dv(-z, 5.0 / 3.0)) * 0.5
}

/// PBE/SCAN spin-scaling function $\phi(\zeta) = \frac{(1+\zeta)^{2/3} + (1-\zeta)^{2/3}}{2}$.
#[inline(always)]
pub(crate) fn mphi_dv<const N: usize>(z: DualVec<N>) -> DualVec<N> {
    (opz_pow_dv(z, 2.0 / 3.0) + opz_pow_dv(-z, 2.0 / 3.0)) * 0.5
}

/// PW92 $G(r_s; A, \alpha_1, \beta_1, \beta_2, \beta_3, \beta_4)$ for `DualVec<N>`.
#[inline(always)]
pub(crate) fn g_pw92_dv<const N: usize>(rs: DualVec<N>, p: &Pw92ComponentParams) -> DualVec<N> {
    let rsh = rs.sqrt();
    let q0 = -2.0 * p.a * (1.0 + p.alpha1 * rs);
    let q1 = 2.0 * p.a * rsh * (p.beta1 + rsh * (p.beta2 + rsh * (p.beta3 + p.beta4 * rsh)));
    q0 * (1.0 / q1).ln_1p()
}

/// Modified PW92 LDA correlation $\varepsilon_c^{\text{PW92-mod}}(r_s, \zeta)$ (LibXC `f_pw`) for `DualVec<N>`.
#[inline(always)]
pub(crate) fn pw92_mod_dv<const N: usize>(rs: DualVec<N>, z: DualVec<N>) -> DualVec<N> {
    let e0 = g_pw92_dv(rs, &PARAMS_PW_MOD.para);
    let e1 = g_pw92_dv(rs, &PARAMS_PW_MOD.ferro);
    let ac = -g_pw92_dv(rs, &PARAMS_PW_MOD.alpha);
    let fz = f_zeta_dv(z);
    let fpp0 = 4.0 / (9.0 * (2.0_f64.cbrt() - 1.0));
    let z4 = z.powi(4);
    e0 + ac * (fz / fpp0) * (1.0 - z4) + (e1 - e0) * fz * z4
}

/// Standard PW92 LDA correlation $\varepsilon_c^{\text{PW92}}(r_s, \zeta)$ (`PARAMS_PW`, `fpp0 = 1.709921`).
#[inline(always)]
pub(crate) fn pw92_std_dv<const N: usize>(rs: DualVec<N>, z: DualVec<N>) -> DualVec<N> {
    let e0 = g_pw92_dv(rs, &PARAMS_PW.para);
    let e1 = g_pw92_dv(rs, &PARAMS_PW.ferro);
    let ac = -g_pw92_dv(rs, &PARAMS_PW.alpha);
    let fz = f_zeta_dv(z);
    let fpp0 = 1.709921;
    let z4 = z.powi(4);
    e0 + ac * (fz / fpp0) * (1.0 - z4) + (e1 - e0) * fz * z4
}

/// Cancellation-free $y - \ln(1 + y)$ (LibXC `xc_x_minus_log1p`) for `DualVec<N>`.
#[inline(always)]
pub(crate) fn x_minus_log1p_dv<const N: usize>(y: DualVec<N>) -> DualVec<N> {
    if y.val.abs() < 1e-4 {
        y * y * (0.5 - y * (1.0 / 3.0 - y * (0.25 - 0.2 * y)))
    } else {
        y - y.ln_1p()
    }
}

/// Legendre polynomials $P_0(x), \dots, P_{K-1}(x)$ via standard recurrence for `DualVec<N>`.
#[inline(always)]
pub(crate) fn legendre_array<const K: usize, const N: usize>(x: DualVec<N>) -> [DualVec<N>; K] {
    let mut p = [DualVec::constant(0.0); K];
    if K > 0 {
        p[0] = DualVec::constant(1.0);
    }
    if K > 1 {
        p[1] = x;
    }
    for k in 2..K {
        let kf = k as f64;
        p[k] = ((2.0 * kf - 1.0) * x * p[k - 1] - (kf - 1.0) * p[k - 2]) / kf;
    }
    p
}

/// Analytical derivative $\partial G(r_s; p) / \partial r_s$ as `DualVec<N>`.
#[inline(always)]
pub(crate) fn dg_pw92_drs_dv<const N: usize>(
    rs: DualVec<N>,
    p: &Pw92ComponentParams,
) -> DualVec<N> {
    let rsh = rs.sqrt();
    let q0 = -2.0 * p.a * (1.0 + p.alpha1 * rs);
    let dq0 = -2.0 * p.a * p.alpha1;
    let q1 = 2.0 * p.a * rsh * (p.beta1 + rsh * (p.beta2 + rsh * (p.beta3 + p.beta4 * rsh)));
    let dq1 = p.a * (p.beta1 / rsh + 2.0 * p.beta2 + 3.0 * p.beta3 * rsh + 4.0 * p.beta4 * rs);
    dq0 * (1.0 / q1).ln_1p() - q0 * dq1 / (q1 * (q1 + 1.0))
}

/// Analytical derivative $\partial \varepsilon_c^{\text{PW92-mod}}(r_s, \zeta) / \partial r_s$ as `DualVec<N>`.
#[inline(always)]
pub(crate) fn dpw92_drs_dv<const N: usize>(rs: DualVec<N>, z: DualVec<N>) -> DualVec<N> {
    let de0 = dg_pw92_drs_dv(rs, &PARAMS_PW_MOD.para);
    let de1 = dg_pw92_drs_dv(rs, &PARAMS_PW_MOD.ferro);
    let dac = -dg_pw92_drs_dv(rs, &PARAMS_PW_MOD.alpha);
    let fz = f_zeta_dv(z);
    let fpp0 = 4.0 / (9.0 * (2.0_f64.cbrt() - 1.0));
    let z4 = z.powi(4);
    de0 + dac * (fz / fpp0) * (1.0 - z4) + (de1 - de0) * fz * z4
}

/// Short-range erf exchange attenuation factor $F_{\text{erf}}(a)$ for `DualVec<N>`,
/// where $a = \omega / (2 k_{F,\sigma})$.
#[inline(always)]
pub(crate) fn attenuation_erf_dv<const N: usize>(a: DualVec<N>) -> DualVec<N> {
    if a.val < 1.35 {
        let aux1 = (0.5 / a).erf() * std::f64::consts::PI.sqrt();
        let aux2 = (-0.25 / (a * a)).expm1();
        let aux3 = a * a * aux2 * 2.0 + 0.5;
        let t1 = a * (-aux3 + aux2);
        let t2 = a * (8.0 / 3.0);
        1.0 - t2 * (aux1 + t1 * 2.0)
    } else {
        let a2 = 1.0 / (a * a);
        let a4 = a2 * a2;
        let a6 = a4 * a2;
        let a8 = a4 * a4;
        let a10 = a8 * a2;
        let a12 = a6 * a6;
        let a14 = a12 * a2;
        a14 * (1.0 / 44590694400.0) - a12 * (1.0 / 1073479680.0) + a10 * (1.0 / 28385280.0)
            - a8 * (1.0 / 829440.0)
            + a6 * (1.0 / 26880.0)
            - a4 * (1.0 / 960.0)
            + a2 * (1.0 / 36.0)
    }
}

