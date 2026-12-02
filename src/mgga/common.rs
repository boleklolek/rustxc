//! Shared `DualVec` evaluators and FHC clamping for Meta-GGA functionals.

use crate::autodiff::DualVec;
use crate::constants::{K_FACTOR_C, MIN_DENSITY, X2S_SPIN_SQ, X_FACTOR_C};
use crate::types::Spin;

#[allow(unused_imports)]
pub(crate) use crate::common::*;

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
