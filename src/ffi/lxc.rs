//! C ABI 4th-derivative (`lxc`) evaluation entry points (`xc_{lda,gga,mgga}_lxc`).

use std::os::raw::c_double;
use std::slice;

use crate::registry::FunctionalInstance;
use crate::traits::MggaLxcOut;
use crate::types::Spin;

use super::{checked_f64_len, ffi_guard, mask_below_dens_threshold, XcFuncType, XC_POLARIZED};

#[inline]
unsafe fn opt_mut<'a>(ptr: *mut c_double, len: usize) -> Option<&'a mut [f64]> {
    if ptr.is_null() {
        None
    } else {
        Some(slice::from_raw_parts_mut(ptr, len))
    }
}

/// Evaluates LDA 4th derivatives (`v4rho4`: `np` unpol, `5*np` pol).
///
/// # Safety
/// `p`, `rho`, and `v4rho4` must be valid for `np` points.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_lda_lxc(
    p: *const XcFuncType,
    np: usize,
    rho: *const c_double,
    v4rho4: *mut c_double,
) {
    ffi_guard((), || {
        if p.is_null() || (*p).instance.is_null() || rho.is_null() || v4rho4.is_null() || !checked_f64_len(np, 5) {
            return;
        }
        let pol = (*p).spin == XC_POLARIZED;
        let nch = if pol { 2 } else { 1 };
        let c5 = if pol { 5 } else { 1 };
        let r = slice::from_raw_parts(rho, np * nch);
        let out = slice::from_raw_parts_mut(v4rho4, np * c5);
        if let FunctionalInstance::Lda(ref f) = *(*p).instance {
            f.eval_lxc(np, r, out);
            let spin = if pol { Spin::Polarized } else { Spin::Unpolarized };
            mask_below_dens_threshold(p, np, rho, spin, &[(v4rho4, c5)]);
        }
    });
}

/// Evaluates GGA 4th derivatives (`xc_gga_lxc`).
/// Also supports LDA functionals via hierarchy dispatch (`v4rho4` only; sigma tensors zeroed).
///
/// # Safety
/// `p`, `rho`, `sigma`, and non-null outputs must be valid for `np` points.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn xc_gga_lxc(
    p: *const XcFuncType,
    np: usize,
    rho: *const c_double,
    sigma: *const c_double,
    v4rho4: *mut c_double,
    v4rho3sigma: *mut c_double,
    v4rho2sigma2: *mut c_double,
    v4rhosigma3: *mut c_double,
    v4sigma4: *mut c_double,
) {
    ffi_guard((), || {
        if p.is_null() || (*p).instance.is_null() || rho.is_null() || !checked_f64_len(np, 24) {
            return;
        }
        let pol = (*p).spin == XC_POLARIZED;
        let nch = if pol { 2 } else { 1 };
        let sch = if pol { 3 } else { 1 };
        let (c5, c12, c18, c20, c15) = if pol { (5, 12, 18, 20, 15) } else { (1, 1, 1, 1, 1) };
        let r = slice::from_raw_parts(rho, np * nch);
        let mut r4 = opt_mut(v4rho4, np * c5);
        let mut r3s = opt_mut(v4rho3sigma, np * c12);
        let mut r2s2 = opt_mut(v4rho2sigma2, np * c18);
        let mut rs3 = opt_mut(v4rhosigma3, np * c20);
        let mut s4 = opt_mut(v4sigma4, np * c15);

        match *(*p).instance {
            FunctionalInstance::Gga(ref f) => {
                if sigma.is_null() {
                    return;
                }
                let s = slice::from_raw_parts(sigma, np * sch);
                f.eval_lxc(
                    np,
                    r,
                    s,
                    r4.as_deref_mut(),
                    r3s.as_deref_mut(),
                    r2s2.as_deref_mut(),
                    rs3.as_deref_mut(),
                    s4.as_deref_mut(),
                );
            }
            FunctionalInstance::Lda(ref f) => {
                if let Some(ref mut v) = r4 {
                    f.eval_lxc(np, r, v);
                }
                for v in [&mut r3s, &mut r2s2, &mut rs3, &mut s4].into_iter().flatten() {
                    v.fill(0.0);
                }
            }
            FunctionalInstance::Mgga(_) => return,
        }

        let spin = if pol { Spin::Polarized } else { Spin::Unpolarized };
        mask_below_dens_threshold(
            p,
            np,
            rho,
            spin,
            &[
                (v4rho4, c5),
                (v4rho3sigma, c12),
                (v4rho2sigma2, c18),
                (v4rhosigma3, c20),
                (v4sigma4, c15),
            ],
        );
    });
}

/// Evaluates Meta-GGA 4th derivatives (`xc_mgga_lxc`, all 35 LibXC tensors).
/// Also supports LDA and GGA functionals via hierarchy dispatch.
///
/// # Safety
/// `p`, input arrays, and any non-null output arrays must be valid for `np` points.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn xc_mgga_lxc(
    p: *const XcFuncType,
    np: usize,
    rho: *const c_double,
    sigma: *const c_double,
    lapl: *const c_double,
    tau: *const c_double,
    v4rho4: *mut c_double,
    v4rho3sigma: *mut c_double,
    v4rho3lapl: *mut c_double,
    v4rho3tau: *mut c_double,
    v4rho2sigma2: *mut c_double,
    v4rho2sigmalapl: *mut c_double,
    v4rho2sigmatau: *mut c_double,
    v4rho2lapl2: *mut c_double,
    v4rho2lapltau: *mut c_double,
    v4rho2tau2: *mut c_double,
    v4rhosigma3: *mut c_double,
    v4rhosigma2lapl: *mut c_double,
    v4rhosigma2tau: *mut c_double,
    v4rhosigmalapl2: *mut c_double,
    v4rhosigmalapltau: *mut c_double,
    v4rhosigmatau2: *mut c_double,
    v4rholapl3: *mut c_double,
    v4rholapl2tau: *mut c_double,
    v4rholapltau2: *mut c_double,
    v4rhotau3: *mut c_double,
    v4sigma4: *mut c_double,
    v4sigma3lapl: *mut c_double,
    v4sigma3tau: *mut c_double,
    v4sigma2lapl2: *mut c_double,
    v4sigma2lapltau: *mut c_double,
    v4sigma2tau2: *mut c_double,
    v4sigmalapl3: *mut c_double,
    v4sigmalapl2tau: *mut c_double,
    v4sigmalapltau2: *mut c_double,
    v4sigmatau3: *mut c_double,
    v4lapl4: *mut c_double,
    v4lapl3tau: *mut c_double,
    v4lapl2tau2: *mut c_double,
    v4lapltau3: *mut c_double,
    v4tau4: *mut c_double,
) {
    ffi_guard((), || {
        if p.is_null() || (*p).instance.is_null() || rho.is_null() || !checked_f64_len(np, 24) {
            return;
        }
        let pol = (*p).spin == XC_POLARIZED;
        let nch = if pol { 2 } else { 1 };
        let sch = if pol { 3 } else { 1 };
        let (c5, c8, c9, c12, c15, c18, c20, c24) = if pol {
            (5, 8, 9, 12, 15, 18, 20, 24)
        } else {
            (1, 1, 1, 1, 1, 1, 1, 1)
        };
        let r = slice::from_raw_parts(rho, np * nch);

        let mut out = MggaLxcOut {
            v4rho4: opt_mut(v4rho4, np * c5),
            v4rho3sigma: opt_mut(v4rho3sigma, np * c12),
            v4rho3lapl: opt_mut(v4rho3lapl, np * c8),
            v4rho3tau: opt_mut(v4rho3tau, np * c8),
            v4rho2sigma2: opt_mut(v4rho2sigma2, np * c18),
            v4rho2sigmalapl: opt_mut(v4rho2sigmalapl, np * c18),
            v4rho2sigmatau: opt_mut(v4rho2sigmatau, np * c18),
            v4rho2lapl2: opt_mut(v4rho2lapl2, np * c9),
            v4rho2lapltau: opt_mut(v4rho2lapltau, np * c12),
            v4rho2tau2: opt_mut(v4rho2tau2, np * c9),
            v4rhosigma3: opt_mut(v4rhosigma3, np * c20),
            v4rhosigma2lapl: opt_mut(v4rhosigma2lapl, np * c24),
            v4rhosigma2tau: opt_mut(v4rhosigma2tau, np * c24),
            v4rhosigmalapl2: opt_mut(v4rhosigmalapl2, np * c18),
            v4rhosigmalapltau: opt_mut(v4rhosigmalapltau, np * c24),
            v4rhosigmatau2: opt_mut(v4rhosigmatau2, np * c18),
            v4rholapl3: opt_mut(v4rholapl3, np * c8),
            v4rholapl2tau: opt_mut(v4rholapl2tau, np * c12),
            v4rholapltau2: opt_mut(v4rholapltau2, np * c12),
            v4rhotau3: opt_mut(v4rhotau3, np * c8),
            v4sigma4: opt_mut(v4sigma4, np * c15),
            v4sigma3lapl: opt_mut(v4sigma3lapl, np * c20),
            v4sigma3tau: opt_mut(v4sigma3tau, np * c20),
            v4sigma2lapl2: opt_mut(v4sigma2lapl2, np * c18),
            v4sigma2lapltau: opt_mut(v4sigma2lapltau, np * c24),
            v4sigma2tau2: opt_mut(v4sigma2tau2, np * c18),
            v4sigmalapl3: opt_mut(v4sigmalapl3, np * c12),
            v4sigmalapl2tau: opt_mut(v4sigmalapl2tau, np * c18),
            v4sigmalapltau2: opt_mut(v4sigmalapltau2, np * c18),
            v4sigmatau3: opt_mut(v4sigmatau3, np * c12),
            v4lapl4: opt_mut(v4lapl4, np * c5),
            v4lapl3tau: opt_mut(v4lapl3tau, np * c8),
            v4lapl2tau2: opt_mut(v4lapl2tau2, np * c9),
            v4lapltau3: opt_mut(v4lapltau3, np * c8),
            v4tau4: opt_mut(v4tau4, np * c5),
        };

        // Helper to zero all non-GGA tensors when dispatching LDA/GGA
        macro_rules! zero_opts {
            ($($field:ident),* $(,)?) => {
                $(if let Some(ref mut v) = out.$field { v.fill(0.0); })*
            };
        }

        match *(*p).instance {
            FunctionalInstance::Mgga(ref f) => {
                if sigma.is_null() || tau.is_null() {
                    return;
                }
                let s = slice::from_raw_parts(sigma, np * sch);
                let l = if lapl.is_null() {
                    None
                } else {
                    Some(slice::from_raw_parts(lapl, np * nch))
                };
                let t = slice::from_raw_parts(tau, np * nch);
                f.eval_lxc(np, r, s, l, t, out);
            }
            FunctionalInstance::Gga(ref f) => {
                if sigma.is_null() {
                    return;
                }
                let s = slice::from_raw_parts(sigma, np * sch);
                f.eval_lxc(
                    np,
                    r,
                    s,
                    out.v4rho4.as_deref_mut(),
                    out.v4rho3sigma.as_deref_mut(),
                    out.v4rho2sigma2.as_deref_mut(),
                    out.v4rhosigma3.as_deref_mut(),
                    out.v4sigma4.as_deref_mut(),
                );
                zero_opts!(
                    v4rho3lapl, v4rho3tau, v4rho2sigmalapl, v4rho2sigmatau,
                    v4rho2lapl2, v4rho2lapltau, v4rho2tau2, v4rhosigma2lapl,
                    v4rhosigma2tau, v4rhosigmalapl2, v4rhosigmalapltau,
                    v4rhosigmatau2, v4rholapl3, v4rholapl2tau, v4rholapltau2,
                    v4rhotau3, v4sigma3lapl, v4sigma3tau, v4sigma2lapl2,
                    v4sigma2lapltau, v4sigma2tau2, v4sigmalapl3, v4sigmalapl2tau,
                    v4sigmalapltau2, v4sigmatau3, v4lapl4, v4lapl3tau,
                    v4lapl2tau2, v4lapltau3, v4tau4,
                );
            }
            FunctionalInstance::Lda(ref f) => {
                if let Some(ref mut v) = out.v4rho4 {
                    f.eval_lxc(np, r, v);
                }
                zero_opts!(
                    v4rho3sigma, v4rho3lapl, v4rho3tau, v4rho2sigma2,
                    v4rho2sigmalapl, v4rho2sigmatau, v4rho2lapl2, v4rho2lapltau,
                    v4rho2tau2, v4rhosigma3, v4rhosigma2lapl, v4rhosigma2tau,
                    v4rhosigmalapl2, v4rhosigmalapltau, v4rhosigmatau2,
                    v4rholapl3, v4rholapl2tau, v4rholapltau2, v4rhotau3,
                    v4sigma4, v4sigma3lapl, v4sigma3tau, v4sigma2lapl2,
                    v4sigma2lapltau, v4sigma2tau2, v4sigmalapl3, v4sigmalapl2tau,
                    v4sigmalapltau2, v4sigmatau3, v4lapl4, v4lapl3tau,
                    v4lapl2tau2, v4lapltau3, v4tau4,
                );
            }
        }

        // Mask below density threshold on all non-null outputs
        let pairs: [(*mut c_double, usize); 35] = [
            (v4rho4, c5), (v4rho3sigma, c12), (v4rho3lapl, c8), (v4rho3tau, c8),
            (v4rho2sigma2, c18), (v4rho2sigmalapl, c18), (v4rho2sigmatau, c18),
            (v4rho2lapl2, c9), (v4rho2lapltau, c12), (v4rho2tau2, c9),
            (v4rhosigma3, c20), (v4rhosigma2lapl, c24), (v4rhosigma2tau, c24),
            (v4rhosigmalapl2, c18), (v4rhosigmalapltau, c24), (v4rhosigmatau2, c18),
            (v4rholapl3, c8), (v4rholapl2tau, c12), (v4rholapltau2, c12), (v4rhotau3, c8),
            (v4sigma4, c15), (v4sigma3lapl, c20), (v4sigma3tau, c20),
            (v4sigma2lapl2, c18), (v4sigma2lapltau, c24), (v4sigma2tau2, c18),
            (v4sigmalapl3, c12), (v4sigmalapl2tau, c18), (v4sigmalapltau2, c18),
            (v4sigmatau3, c12), (v4lapl4, c5), (v4lapl3tau, c8), (v4lapl2tau2, c9),
            (v4lapltau3, c8), (v4tau4, c5),
        ];
        let spin = if pol { Spin::Polarized } else { Spin::Unpolarized };
        mask_below_dens_threshold(p, np, rho, spin, &pairs);
    });
}
