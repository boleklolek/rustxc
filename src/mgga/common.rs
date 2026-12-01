//! Shared `DualVec` evaluators, FHC clamping, and LDA/PW92 helpers for Meta-GGA functionals.

use crate::autodiff::DualVec;
use crate::constants::{K_FACTOR_C, MIN_DENSITY, RS_FACTOR, X2S_SPIN_SQ, X_FACTOR_C};
use crate::lda::pw92::{Pw92ComponentParams, PARAMS_PW, PARAMS_PW_MOD};
use crate::types::Spin;

/// Enforces the Fermi-hole curvature bound $\sigma \le 8\rho\tau$ (matching LibXC `work_mgga_inc.c`
/// with `XC_FLAGS_ENFORCE_FHC`) for an unpolarized point.
#[inline(always)]
pub(crate) fn enforce_fhc_unpol(rho: f64, sigma: f64, tau: f64) -> f64 {
    let s = sigma.max(0.0);
    if rho > MIN_DENSITY && tau > 0.0 {
        s.min(8.0 * rho * tau)
    } else {
        s
    }
}

/// Enforces the Fermi-hole curvature bound $\sigma_{\sigma\sigma} \le 8\rho_\sigma\tau_\sigma$
/// and Cauchy-Schwarz bound $|\sigma_{\alpha\beta}| \le \frac{1}{2}(\sigma_{\alpha\alpha} + \sigma_{\beta\beta})$
/// (matching LibXC `work_mgga_inc.c`) for a polarized point.
#[inline(always)]
pub(crate) fn enforce_fhc_pol(
    ra: f64,
    rb: f64,
    saa: f64,
    sab: f64,
    sbb: f64,
    ta: f64,
    tb: f64,
) -> (f64, f64, f64) {
    let mut saa_eff = saa.max(0.0);
    if ra > MIN_DENSITY && ta > 0.0 {
        saa_eff = saa_eff.min(8.0 * ra * ta);
    }
    let mut sbb_eff = sbb.max(0.0);
    if rb > MIN_DENSITY && tb > 0.0 {
        sbb_eff = sbb_eff.min(8.0 * rb * tb);
    }
    let s_ave = 0.5 * (saa_eff + sbb_eff);
    let sab_eff = sab.clamp(-s_ave, s_ave);
    (saa_eff, sab_eff, sbb_eff)
}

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

/// Evaluates any 3D spin-separable Laplacian-only MGGA exchange functional defined by `F_x(p, q)`
/// (no `tau`, no FHC clamping), where `p = X2S_SPIN^2 * sigma_s / rho_s^(8/3)` and
/// `q = X2S_SPIN^2 * lapl_s / rho_s^(5/3)`.
#[inline(always)]
pub(crate) fn eval_mgga_x_lapl<F>(
    spin: Spin,
    np: usize,
    rho: &[f64],
    sigma: &[f64],
    lapl: Option<&[f64]>,
    mut zk: Option<&mut [f64]>,
    mut vrho: Option<&mut [f64]>,
    mut vsigma: Option<&mut [f64]>,
    mut vlapl: Option<&mut [f64]>,
    mut vtau: Option<&mut [f64]>,
    fx_fn: F,
) where
    F: Fn(DualVec<3>, DualVec<3>) -> DualVec<3>,
{
    let eval_chan = |r_s: f64, s_s: f64, l_s: f64| -> DualVec<3> {
        if r_s <= MIN_DENSITY {
            return DualVec::constant(0.0);
        }
        let r = DualVec::<3>::var(r_s, 0);
        let s = DualVec::<3>::var(s_s.max(0.0), 1);
        let l = DualVec::<3>::var(l_s, 2);
        let r43 = r.powf(4.0 / 3.0);
        let r53 = r * r.powf(2.0 / 3.0);
        let p = (s / (r43 * r43)) * X2S_SPIN_SQ;
        let q = (l / r53) * X2S_SPIN_SQ;
        -X_FACTOR_C * r43 * fx_fn(p, q)
    };

    match spin {
        Spin::Unpolarized => {
            for i in 0..np {
                let r = rho[i];
                if r <= MIN_DENSITY {
                    if let Some(ref mut z) = zk { z[i] = 0.0; }
                    if let Some(ref mut vr) = vrho { vr[i] = 0.0; }
                    if let Some(ref mut vs) = vsigma { vs[i] = 0.0; }
                    if let Some(ref mut vl) = vlapl { vl[i] = 0.0; }
                    if let Some(ref mut vt) = vtau { vt[i] = 0.0; }
                    continue;
                }
                let l = lapl.map_or(0.0, |a| a[i]);
                let e_s = eval_chan(0.5 * r, 0.25 * sigma[i], 0.5 * l);
                if let Some(ref mut z) = zk { z[i] = 2.0 * e_s.val / r; }
                if let Some(ref mut vr) = vrho { vr[i] = e_s.der[0]; }
                if let Some(ref mut vs) = vsigma { vs[i] = 0.5 * e_s.der[1]; }
                if let Some(ref mut vl) = vlapl { vl[i] = e_s.der[2]; }
                if let Some(ref mut vt) = vtau { vt[i] = 0.0; }
            }
        }
        Spin::Polarized => {
            for i in 0..np {
                let ra = rho[2 * i];
                let rb = rho[2 * i + 1];
                let rtot = ra + rb;
                if rtot <= MIN_DENSITY {
                    if let Some(ref mut z) = zk { z[i] = 0.0; }
                    if let Some(ref mut vr) = vrho { vr[2 * i] = 0.0; vr[2 * i + 1] = 0.0; }
                    if let Some(ref mut vs) = vsigma {
                        vs[3 * i] = 0.0;
                        vs[3 * i + 1] = 0.0;
                        vs[3 * i + 2] = 0.0;
                    }
                    if let Some(ref mut vl) = vlapl { vl[2 * i] = 0.0; vl[2 * i + 1] = 0.0; }
                    if let Some(ref mut vt) = vtau { vt[2 * i] = 0.0; vt[2 * i + 1] = 0.0; }
                    continue;
                }
                let la = lapl.map_or(0.0, |a| a[2 * i]);
                let lb = lapl.map_or(0.0, |a| a[2 * i + 1]);
                let ea = eval_chan(ra, sigma[3 * i], la);
                let eb = eval_chan(rb, sigma[3 * i + 2], lb);
                if let Some(ref mut z) = zk { z[i] = (ea.val + eb.val) / rtot; }
                if let Some(ref mut vr) = vrho {
                    vr[2 * i] = ea.der[0];
                    vr[2 * i + 1] = eb.der[0];
                }
                if let Some(ref mut vs) = vsigma {
                    vs[3 * i] = ea.der[1];
                    vs[3 * i + 1] = 0.0;
                    vs[3 * i + 2] = eb.der[1];
                }
                if let Some(ref mut vl) = vlapl {
                    vl[2 * i] = ea.der[2];
                    vl[2 * i + 1] = eb.der[2];
                }
                if let Some(ref mut vt) = vtau {
                    vt[2 * i] = 0.0;
                    vt[2 * i + 1] = 0.0;
                }
            }
        }
    }
}

/// Evaluates any 3D spin-separable MGGA exchange functional depending on BOTH Laplacian and `tau`,
/// defined by `F_x(rho_s, xs2, u_s, ts)` in a single `DualVec<4>` pass per spin channel (with FHC).
#[inline(always)]
#[allow(dead_code)]
pub(crate) fn eval_mgga_x_lapl_tau<F>(
    spin: Spin,
    np: usize,
    rho: &[f64],
    sigma: &[f64],
    lapl: Option<&[f64]>,
    tau: &[f64],
    mut zk: Option<&mut [f64]>,
    mut vrho: Option<&mut [f64]>,
    mut vsigma: Option<&mut [f64]>,
    mut vlapl: Option<&mut [f64]>,
    mut vtau: Option<&mut [f64]>,
    fx_fn: F,
) where
    F: Fn(DualVec<4>, DualVec<4>, DualVec<4>, DualVec<4>) -> DualVec<4>,
{
    let eval_chan = |r_s: f64, s_s: f64, l_s: f64, t_s: f64| -> DualVec<4> {
        if r_s <= MIN_DENSITY {
            return DualVec::constant(0.0);
        }
        let s_eff = enforce_fhc_unpol(r_s, s_s, t_s);
        let r = DualVec::<4>::var(r_s, 0);
        let s = DualVec::<4>::var(s_eff, 1);
        let l = DualVec::<4>::var(l_s, 2);
        let t = DualVec::<4>::var(t_s, 3);
        let r43 = r.powf(4.0 / 3.0);
        let r53 = r * r.powf(2.0 / 3.0);
        let xs2 = s / (r43 * r43);
        let us = l / r53;
        let ts = t / r53;
        -X_FACTOR_C * r43 * fx_fn(r, xs2, us, ts)
    };

    match spin {
        Spin::Unpolarized => {
            for i in 0..np {
                let r = rho[i];
                if r <= MIN_DENSITY {
                    if let Some(ref mut z) = zk { z[i] = 0.0; }
                    if let Some(ref mut vr) = vrho { vr[i] = 0.0; }
                    if let Some(ref mut vs) = vsigma { vs[i] = 0.0; }
                    if let Some(ref mut vl) = vlapl { vl[i] = 0.0; }
                    if let Some(ref mut vt) = vtau { vt[i] = 0.0; }
                    continue;
                }
                let l = lapl.map_or(0.0, |a| a[i]);
                let e_s = eval_chan(0.5 * r, 0.25 * sigma[i], 0.5 * l, 0.5 * tau[i]);
                if let Some(ref mut z) = zk { z[i] = 2.0 * e_s.val / r; }
                if let Some(ref mut vr) = vrho { vr[i] = e_s.der[0]; }
                if let Some(ref mut vs) = vsigma { vs[i] = 0.5 * e_s.der[1]; }
                if let Some(ref mut vl) = vlapl { vl[i] = e_s.der[2]; }
                if let Some(ref mut vt) = vtau { vt[i] = e_s.der[3]; }
            }
        }
        Spin::Polarized => {
            for i in 0..np {
                let ra = rho[2 * i];
                let rb = rho[2 * i + 1];
                let rtot = ra + rb;
                if rtot <= MIN_DENSITY {
                    if let Some(ref mut z) = zk { z[i] = 0.0; }
                    if let Some(ref mut vr) = vrho { vr[2 * i] = 0.0; vr[2 * i + 1] = 0.0; }
                    if let Some(ref mut vs) = vsigma {
                        vs[3 * i] = 0.0;
                        vs[3 * i + 1] = 0.0;
                        vs[3 * i + 2] = 0.0;
                    }
                    if let Some(ref mut vl) = vlapl { vl[2 * i] = 0.0; vl[2 * i + 1] = 0.0; }
                    if let Some(ref mut vt) = vtau { vt[2 * i] = 0.0; vt[2 * i + 1] = 0.0; }
                    continue;
                }
                let la = lapl.map_or(0.0, |a| a[2 * i]);
                let lb = lapl.map_or(0.0, |a| a[2 * i + 1]);
                let ea = eval_chan(ra, sigma[3 * i], la, tau[2 * i]);
                let eb = eval_chan(rb, sigma[3 * i + 2], lb, tau[2 * i + 1]);
                if let Some(ref mut z) = zk { z[i] = (ea.val + eb.val) / rtot; }
                if let Some(ref mut vr) = vrho {
                    vr[2 * i] = ea.der[0];
                    vr[2 * i + 1] = eb.der[0];
                }
                if let Some(ref mut vs) = vsigma {
                    vs[3 * i] = ea.der[1];
                    vs[3 * i + 1] = 0.0;
                    vs[3 * i + 2] = eb.der[1];
                }
                if let Some(ref mut vl) = vlapl {
                    vl[2 * i] = ea.der[2];
                    vl[2 * i + 1] = eb.der[2];
                }
                if let Some(ref mut vt) = vtau {
                    vt[2 * i] = ea.der[3];
                    vt[2 * i + 1] = eb.der[3];
                }
            }
        }
    }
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

/// Evaluates any 3D spin-separable MGGA exchange functional defined by `F_x(rho_s, xs2, ts)`
/// where `xs2 = sigma_s / rho_s^(8/3)` and `ts = tau_s / rho_s^(5/3)`, in a single
/// `DualVec<3>` pass per spin channel.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
pub(crate) fn eval_mgga_x_from_fx_rho_xs2_ts<F>(
    spin: Spin,
    np: usize,
    rho: &[f64],
    sigma: &[f64],
    tau: &[f64],
    mut zk: Option<&mut [f64]>,
    mut vrho: Option<&mut [f64]>,
    mut vsigma: Option<&mut [f64]>,
    mut vtau: Option<&mut [f64]>,
    fx_fn: F,
) where
    F: Fn(DualVec<3>, DualVec<3>, DualVec<3>) -> DualVec<3>,
{
    let eval_chan = |r_s: f64, s_s: f64, t_s: f64| -> DualVec<3> {
        if r_s <= MIN_DENSITY {
            return DualVec::constant(0.0);
        }
        let s_eff = enforce_fhc_unpol(r_s, s_s, t_s);
        let r = DualVec::<3>::var(r_s, 0);
        let s = DualVec::<3>::var(s_eff, 1);
        let t = DualVec::<3>::var(t_s, 2);
        let r43 = r.powf(4.0 / 3.0);
        let r53 = r * r.powf(2.0 / 3.0);
        let xs2 = s / (r43 * r43);
        let ts = t / r53;
        let fx = fx_fn(r, xs2, ts);
        -X_FACTOR_C * r43 * fx
    };

    match spin {
        Spin::Unpolarized => {
            for i in 0..np {
                let r = rho[i];
                if r <= MIN_DENSITY {
                    if let Some(ref mut z) = zk { z[i] = 0.0; }
                    if let Some(ref mut vr) = vrho { vr[i] = 0.0; }
                    if let Some(ref mut vs) = vsigma { vs[i] = 0.0; }
                    if let Some(ref mut vt) = vtau { vt[i] = 0.0; }
                    continue;
                }
                let e_s = eval_chan(0.5 * r, 0.25 * sigma[i], 0.5 * tau[i]);
                if let Some(ref mut z) = zk { z[i] = 2.0 * e_s.val / r; }
                if let Some(ref mut vr) = vrho { vr[i] = e_s.der[0]; }
                if let Some(ref mut vs) = vsigma { vs[i] = 0.5 * e_s.der[1]; }
                if let Some(ref mut vt) = vtau { vt[i] = e_s.der[2]; }
            }
        }
        Spin::Polarized => {
            for i in 0..np {
                let ra = rho[2 * i];
                let rb = rho[2 * i + 1];
                let rtot = ra + rb;
                if rtot <= MIN_DENSITY {
                    if let Some(ref mut z) = zk { z[i] = 0.0; }
                    if let Some(ref mut vr) = vrho { vr[2 * i] = 0.0; vr[2 * i + 1] = 0.0; }
                    if let Some(ref mut vs) = vsigma {
                        vs[3 * i] = 0.0;
                        vs[3 * i + 1] = 0.0;
                        vs[3 * i + 2] = 0.0;
                    }
                    if let Some(ref mut vt) = vtau { vt[2 * i] = 0.0; vt[2 * i + 1] = 0.0; }
                    continue;
                }
                let ea = eval_chan(ra, sigma[3 * i], tau[2 * i]);
                let eb = eval_chan(rb, sigma[3 * i + 2], tau[2 * i + 1]);
                if let Some(ref mut z) = zk { z[i] = (ea.val + eb.val) / rtot; }
                if let Some(ref mut vr) = vrho {
                    vr[2 * i] = ea.der[0];
                    vr[2 * i + 1] = eb.der[0];
                }
                if let Some(ref mut vs) = vsigma {
                    vs[3 * i] = ea.der[1];
                    vs[3 * i + 1] = 0.0;
                    vs[3 * i + 2] = eb.der[1];
                }
                if let Some(ref mut vt) = vtau {
                    vt[2 * i] = ea.der[2];
                    vt[2 * i + 1] = eb.der[2];
                }
            }
        }
    }
}

/// Evaluates any 3D spin-separable MGGA exchange functional defined by `F_x(xs2, ts)`
/// where `xs2 = sigma_s / rho_s^(8/3)` and `ts = tau_s / rho_s^(5/3)`, in a single
/// `DualVec<3>` pass per spin channel.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
pub(crate) fn eval_mgga_x_from_fx_xs2_ts<F>(
    spin: Spin,
    np: usize,
    rho: &[f64],
    sigma: &[f64],
    tau: &[f64],
    zk: Option<&mut [f64]>,
    vrho: Option<&mut [f64]>,
    vsigma: Option<&mut [f64]>,
    vtau: Option<&mut [f64]>,
    fx_fn: F,
) where
    F: Fn(DualVec<3>, DualVec<3>) -> DualVec<3>,
{
    eval_mgga_x_from_fx_rho_xs2_ts(
        spin,
        np,
        rho,
        sigma,
        tau,
        zk,
        vrho,
        vsigma,
        vtau,
        |_r, xs2, ts| fx_fn(xs2, ts),
    );
}

/// Evaluates any 3D spin-separable MGGA kinetic functional defined by `F_k(xs2, ts)`
/// where `e_s = K_FACTOR_C * rho_s^(5/3) * F_k(xs2, ts)`, in a single `DualVec<3>` pass per channel.
#[inline(always)]
#[allow(clippy::too_many_arguments, dead_code)]
pub(crate) fn eval_mgga_k_from_fk_xs2_ts<F>(
    spin: Spin,
    np: usize,
    rho: &[f64],
    sigma: &[f64],
    tau: &[f64],
    mut zk: Option<&mut [f64]>,
    mut vrho: Option<&mut [f64]>,
    mut vsigma: Option<&mut [f64]>,
    mut vtau: Option<&mut [f64]>,
    fk_fn: F,
) where
    F: Fn(DualVec<3>, DualVec<3>) -> DualVec<3>,
{
    let eval_chan = |r_s: f64, s_s: f64, t_s: f64| -> DualVec<3> {
        if r_s <= MIN_DENSITY {
            return DualVec::constant(0.0);
        }
        let s_eff = enforce_fhc_unpol(r_s, s_s, t_s);
        let r = DualVec::<3>::var(r_s, 0);
        let s = DualVec::<3>::var(s_eff, 1);
        let t = DualVec::<3>::var(t_s, 2);
        let r43 = r.powf(4.0 / 3.0);
        let r53 = r * r.powf(2.0 / 3.0);
        let xs2 = s / (r43 * r43);
        let ts = t / r53;
        let fk = fk_fn(xs2, ts);
        K_FACTOR_C * r53 * fk
    };

    match spin {
        Spin::Unpolarized => {
            for i in 0..np {
                let r = rho[i];
                if r <= MIN_DENSITY {
                    if let Some(ref mut z) = zk { z[i] = 0.0; }
                    if let Some(ref mut vr) = vrho { vr[i] = 0.0; }
                    if let Some(ref mut vs) = vsigma { vs[i] = 0.0; }
                    if let Some(ref mut vt) = vtau { vt[i] = 0.0; }
                    continue;
                }
                let e_s = eval_chan(0.5 * r, 0.25 * sigma[i], 0.5 * tau[i]);
                if let Some(ref mut z) = zk { z[i] = 2.0 * e_s.val / r; }
                if let Some(ref mut vr) = vrho { vr[i] = e_s.der[0]; }
                if let Some(ref mut vs) = vsigma { vs[i] = 0.5 * e_s.der[1]; }
                if let Some(ref mut vt) = vtau { vt[i] = e_s.der[2]; }
            }
        }
        Spin::Polarized => {
            for i in 0..np {
                let ra = rho[2 * i];
                let rb = rho[2 * i + 1];
                let rtot = ra + rb;
                if rtot <= MIN_DENSITY {
                    if let Some(ref mut z) = zk { z[i] = 0.0; }
                    if let Some(ref mut vr) = vrho { vr[2 * i] = 0.0; vr[2 * i + 1] = 0.0; }
                    if let Some(ref mut vs) = vsigma {
                        vs[3 * i] = 0.0;
                        vs[3 * i + 1] = 0.0;
                        vs[3 * i + 2] = 0.0;
                    }
                    if let Some(ref mut vt) = vtau { vt[2 * i] = 0.0; vt[2 * i + 1] = 0.0; }
                    continue;
                }
                let ea = eval_chan(ra, sigma[3 * i], tau[2 * i]);
                let eb = eval_chan(rb, sigma[3 * i + 2], tau[2 * i + 1]);
                if let Some(ref mut z) = zk { z[i] = (ea.val + eb.val) / rtot; }
                if let Some(ref mut vr) = vrho {
                    vr[2 * i] = ea.der[0];
                    vr[2 * i + 1] = eb.der[0];
                }
                if let Some(ref mut vs) = vsigma {
                    vs[3 * i] = ea.der[1];
                    vs[3 * i + 1] = 0.0;
                    vs[3 * i + 2] = eb.der[1];
                }
                if let Some(ref mut vt) = vtau {
                    vt[2 * i] = ea.der[2];
                    vt[2 * i + 1] = eb.der[2];
                }
            }
        }
    }
}

/// Evaluates any MGGA correlation/XC functional without Laplacian dependence in a single
/// vectorized forward-mode pass (`DualVec<3>` unpolarized, `DualVec<7>` polarized).
/// Closures return the total energy density $f = \rho \varepsilon$.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
pub(crate) fn eval_mgga_c_dualvec<FU, FP>(
    spin: Spin,
    np: usize,
    rho: &[f64],
    sigma: &[f64],
    tau: &[f64],
    mut zk: Option<&mut [f64]>,
    mut vrho: Option<&mut [f64]>,
    mut vsigma: Option<&mut [f64]>,
    mut vtau: Option<&mut [f64]>,
    f_unpol: FU,
    f_pol: FP,
) where
    FU: Fn(DualVec<3>, DualVec<3>, DualVec<3>) -> DualVec<3>,
    FP: Fn(
        DualVec<7>,
        DualVec<7>,
        DualVec<7>,
        DualVec<7>,
        DualVec<7>,
        DualVec<7>,
        DualVec<7>,
    ) -> DualVec<7>,
{
    match spin {
        Spin::Unpolarized => {
            for i in 0..np {
                let r = rho[i];
                if r <= MIN_DENSITY {
                    if let Some(ref mut z) = zk { z[i] = 0.0; }
                    if let Some(ref mut vr) = vrho { vr[i] = 0.0; }
                    if let Some(ref mut vs) = vsigma { vs[i] = 0.0; }
                    if let Some(ref mut vt) = vtau { vt[i] = 0.0; }
                    continue;
                }
                let s_eff = enforce_fhc_unpol(r, sigma[i], tau[i]);
                let res = f_unpol(
                    DualVec::var(r, 0),
                    DualVec::var(s_eff, 1),
                    DualVec::var(tau[i], 2),
                );
                if let Some(ref mut z) = zk { z[i] = res.val / r; }
                if let Some(ref mut vr) = vrho { vr[i] = res.der[0]; }
                if let Some(ref mut vs) = vsigma { vs[i] = res.der[1]; }
                if let Some(ref mut vt) = vtau { vt[i] = res.der[2]; }
            }
        }
        Spin::Polarized => {
            for i in 0..np {
                let ra = rho[2 * i];
                let rb = rho[2 * i + 1];
                let rtot = ra + rb;
                if rtot <= MIN_DENSITY {
                    if let Some(ref mut z) = zk { z[i] = 0.0; }
                    if let Some(ref mut vr) = vrho { vr[2 * i] = 0.0; vr[2 * i + 1] = 0.0; }
                    if let Some(ref mut vs) = vsigma {
                        vs[3 * i] = 0.0;
                        vs[3 * i + 1] = 0.0;
                        vs[3 * i + 2] = 0.0;
                    }
                    if let Some(ref mut vt) = vtau { vt[2 * i] = 0.0; vt[2 * i + 1] = 0.0; }
                    continue;
                }
                let (saa_eff, sab_eff, sbb_eff) = enforce_fhc_pol(
                    ra,
                    rb,
                    sigma[3 * i],
                    sigma[3 * i + 1],
                    sigma[3 * i + 2],
                    tau[2 * i],
                    tau[2 * i + 1],
                );
                let res = f_pol(
                    DualVec::var(ra, 0),
                    DualVec::var(rb, 1),
                    DualVec::var(saa_eff, 2),
                    DualVec::var(sab_eff, 3),
                    DualVec::var(sbb_eff, 4),
                    DualVec::var(tau[2 * i], 5),
                    DualVec::var(tau[2 * i + 1], 6),
                );
                if let Some(ref mut z) = zk { z[i] = res.val / rtot; }
                if let Some(ref mut vr) = vrho {
                    vr[2 * i] = res.der[0];
                    vr[2 * i + 1] = res.der[1];
                }
                if let Some(ref mut vs) = vsigma {
                    vs[3 * i] = res.der[2];
                    vs[3 * i + 1] = res.der[3];
                    vs[3 * i + 2] = res.der[4];
                }
                if let Some(ref mut vt) = vtau {
                    vt[2 * i] = res.der[5];
                    vt[2 * i + 1] = res.der[6];
                }
            }
        }
    }
}

/// Evaluates a general Laplacian-dependent MGGA functional WITHOUT FHC clamping
/// (for deorbitalized / Laplacian-only functionals where `XC_FLAGS_NEEDS_TAU` is false).
#[inline(always)]
#[allow(clippy::too_many_arguments)]
pub(crate) fn eval_mgga_lapl_no_fhc_dualvec<FU, FP>(
    spin: Spin,
    np: usize,
    rho: &[f64],
    sigma: &[f64],
    lapl: Option<&[f64]>,
    mut zk: Option<&mut [f64]>,
    mut vrho: Option<&mut [f64]>,
    mut vsigma: Option<&mut [f64]>,
    mut vlapl: Option<&mut [f64]>,
    mut vtau: Option<&mut [f64]>,
    f_unpol: FU,
    f_pol: FP,
) where
    FU: Fn(DualVec<3>, DualVec<3>, DualVec<3>) -> DualVec<3>,
    FP: Fn(
        DualVec<7>,
        DualVec<7>,
        DualVec<7>,
        DualVec<7>,
        DualVec<7>,
        DualVec<7>,
        DualVec<7>,
    ) -> DualVec<7>,
{
    match spin {
        Spin::Unpolarized => {
            for i in 0..np {
                let r = rho[i];
                if r <= MIN_DENSITY {
                    if let Some(ref mut z) = zk { z[i] = 0.0; }
                    if let Some(ref mut vr) = vrho { vr[i] = 0.0; }
                    if let Some(ref mut vs) = vsigma { vs[i] = 0.0; }
                    if let Some(ref mut vl) = vlapl { vl[i] = 0.0; }
                    if let Some(ref mut vt) = vtau { vt[i] = 0.0; }
                    continue;
                }
                let l = lapl.map_or(0.0, |a| a[i]);
                let res = f_unpol(
                    DualVec::var(r, 0),
                    DualVec::var(sigma[i].max(0.0), 1),
                    DualVec::var(l, 2),
                );
                if let Some(ref mut z) = zk { z[i] = res.val / r; }
                if let Some(ref mut vr) = vrho { vr[i] = res.der[0]; }
                if let Some(ref mut vs) = vsigma { vs[i] = res.der[1]; }
                if let Some(ref mut vl) = vlapl { vl[i] = res.der[2]; }
                if let Some(ref mut vt) = vtau { vt[i] = 0.0; }
            }
        }
        Spin::Polarized => {
            for i in 0..np {
                let ra = rho[2 * i];
                let rb = rho[2 * i + 1];
                let rtot = ra + rb;
                if rtot <= MIN_DENSITY {
                    if let Some(ref mut z) = zk { z[i] = 0.0; }
                    if let Some(ref mut vr) = vrho { vr[2 * i] = 0.0; vr[2 * i + 1] = 0.0; }
                    if let Some(ref mut vs) = vsigma {
                        vs[3 * i] = 0.0;
                        vs[3 * i + 1] = 0.0;
                        vs[3 * i + 2] = 0.0;
                    }
                    if let Some(ref mut vl) = vlapl { vl[2 * i] = 0.0; vl[2 * i + 1] = 0.0; }
                    if let Some(ref mut vt) = vtau { vt[2 * i] = 0.0; vt[2 * i + 1] = 0.0; }
                    continue;
                }
                let saa = sigma[3 * i].max(0.0);
                let sbb = sigma[3 * i + 2].max(0.0);
                let s_ave = 0.5 * (saa + sbb);
                let sab = sigma[3 * i + 1].clamp(-s_ave, s_ave);
                let la = lapl.map_or(0.0, |a| a[2 * i]);
                let lb = lapl.map_or(0.0, |a| a[2 * i + 1]);
                let res = f_pol(
                    DualVec::var(ra, 0),
                    DualVec::var(rb, 1),
                    DualVec::var(saa, 2),
                    DualVec::var(sab, 3),
                    DualVec::var(sbb, 4),
                    DualVec::var(la, 5),
                    DualVec::var(lb, 6),
                );
                if let Some(ref mut z) = zk { z[i] = res.val / rtot; }
                if let Some(ref mut vr) = vrho {
                    vr[2 * i] = res.der[0];
                    vr[2 * i + 1] = res.der[1];
                }
                if let Some(ref mut vs) = vsigma {
                    vs[3 * i] = res.der[2];
                    vs[3 * i + 1] = res.der[3];
                    vs[3 * i + 2] = res.der[4];
                }
                if let Some(ref mut vl) = vlapl {
                    vl[2 * i] = res.der[5];
                    vl[2 * i + 1] = res.der[6];
                }
                if let Some(ref mut vt) = vtau {
                    vt[2 * i] = 0.0;
                    vt[2 * i + 1] = 0.0;
                }
            }
        }
    }
}

/// Evaluates any general MGGA functional (including Laplacian dependence) in a single
/// vectorized forward-mode pass (`DualVec<4>` unpolarized, `DualVec<9>` polarized).
/// Closures return the total energy density $f = \rho \varepsilon$.
#[inline(always)]
#[allow(clippy::too_many_arguments, dead_code)]
pub(crate) fn eval_mgga_from_spin_dualvec<FU, FP>(
    spin: Spin,
    np: usize,
    rho: &[f64],
    sigma: &[f64],
    lapl: Option<&[f64]>,
    tau: &[f64],
    mut zk: Option<&mut [f64]>,
    mut vrho: Option<&mut [f64]>,
    mut vsigma: Option<&mut [f64]>,
    mut vlapl: Option<&mut [f64]>,
    mut vtau: Option<&mut [f64]>,
    f_unpol: FU,
    f_pol: FP,
) where
    FU: Fn(DualVec<4>, DualVec<4>, DualVec<4>, DualVec<4>) -> DualVec<4>,
    FP: Fn(
        DualVec<9>,
        DualVec<9>,
        DualVec<9>,
        DualVec<9>,
        DualVec<9>,
        DualVec<9>,
        DualVec<9>,
        DualVec<9>,
        DualVec<9>,
    ) -> DualVec<9>,
{
    match spin {
        Spin::Unpolarized => {
            for i in 0..np {
                let r = rho[i];
                if r <= MIN_DENSITY {
                    if let Some(ref mut z) = zk { z[i] = 0.0; }
                    if let Some(ref mut vr) = vrho { vr[i] = 0.0; }
                    if let Some(ref mut vs) = vsigma { vs[i] = 0.0; }
                    if let Some(ref mut vl) = vlapl { vl[i] = 0.0; }
                    if let Some(ref mut vt) = vtau { vt[i] = 0.0; }
                    continue;
                }
                let l = lapl.map_or(0.0, |a| a[i]);
                let s_eff = enforce_fhc_unpol(r, sigma[i], tau[i]);
                let res = f_unpol(
                    DualVec::var(r, 0),
                    DualVec::var(s_eff, 1),
                    DualVec::var(l, 2),
                    DualVec::var(tau[i], 3),
                );
                if let Some(ref mut z) = zk { z[i] = res.val / r; }
                if let Some(ref mut vr) = vrho { vr[i] = res.der[0]; }
                if let Some(ref mut vs) = vsigma { vs[i] = res.der[1]; }
                if let Some(ref mut vl) = vlapl { vl[i] = res.der[2]; }
                if let Some(ref mut vt) = vtau { vt[i] = res.der[3]; }
            }
        }
        Spin::Polarized => {
            for i in 0..np {
                let ra = rho[2 * i];
                let rb = rho[2 * i + 1];
                let rtot = ra + rb;
                if rtot <= MIN_DENSITY {
                    if let Some(ref mut z) = zk { z[i] = 0.0; }
                    if let Some(ref mut vr) = vrho { vr[2 * i] = 0.0; vr[2 * i + 1] = 0.0; }
                    if let Some(ref mut vs) = vsigma {
                        vs[3 * i] = 0.0;
                        vs[3 * i + 1] = 0.0;
                        vs[3 * i + 2] = 0.0;
                    }
                    if let Some(ref mut vl) = vlapl { vl[2 * i] = 0.0; vl[2 * i + 1] = 0.0; }
                    if let Some(ref mut vt) = vtau { vt[2 * i] = 0.0; vt[2 * i + 1] = 0.0; }
                    continue;
                }
                let la = lapl.map_or(0.0, |a| a[2 * i]);
                let lb = lapl.map_or(0.0, |a| a[2 * i + 1]);
                let (saa_eff, sab_eff, sbb_eff) = enforce_fhc_pol(
                    ra,
                    rb,
                    sigma[3 * i],
                    sigma[3 * i + 1],
                    sigma[3 * i + 2],
                    tau[2 * i],
                    tau[2 * i + 1],
                );
                let res = f_pol(
                    DualVec::var(ra, 0),
                    DualVec::var(rb, 1),
                    DualVec::var(saa_eff, 2),
                    DualVec::var(sab_eff, 3),
                    DualVec::var(sbb_eff, 4),
                    DualVec::var(la, 5),
                    DualVec::var(lb, 6),
                    DualVec::var(tau[2 * i], 7),
                    DualVec::var(tau[2 * i + 1], 8),
                );
                if let Some(ref mut z) = zk { z[i] = res.val / rtot; }
                if let Some(ref mut vr) = vrho {
                    vr[2 * i] = res.der[0];
                    vr[2 * i + 1] = res.der[1];
                }
                if let Some(ref mut vs) = vsigma {
                    vs[3 * i] = res.der[2];
                    vs[3 * i + 1] = res.der[3];
                    vs[3 * i + 2] = res.der[4];
                }
                if let Some(ref mut vl) = vlapl {
                    vl[2 * i] = res.der[5];
                    vl[2 * i + 1] = res.der[6];
                }
                if let Some(ref mut vt) = vtau {
                    vt[2 * i] = res.der[7];
                    vt[2 * i + 1] = res.der[8];
                }
            }
        }
    }
}
