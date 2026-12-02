//! LDA, GGA, and Meta-GGA 3rd-derivative (`kxc`) C ABI evaluators.

#![allow(unsafe_op_in_unsafe_fn)]

use std::os::raw::c_double;
use std::slice;

use crate::registry::FunctionalInstance;
use crate::traits::MggaKxcOut;
use crate::types::Spin;
use super::{checked_f64_len, ffi_guard, mask_below_dens_threshold, XcFuncType};

/// Evaluates LDA 3rd derivatives (`v3rho3`: 1 per point unpol, 4 per point pol).
///
/// # Safety
/// Pointers must point to valid memory buffers of sufficient length.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_lda_kxc(
    p: *const XcFuncType,
    np: usize,
    rho: *const c_double,
    v3rho3: *mut c_double,
) {
    ffi_guard((), || {
        if p.is_null() || (*p).instance.is_null() || rho.is_null() || v3rho3.is_null() || !checked_f64_len(np, 4) {
            return;
        }
        let instance = &*(*p).instance;
        let spin = match instance {
            FunctionalInstance::Lda(f) => f.spin(),
            FunctionalInstance::Gga(f) => f.spin(),
            FunctionalInstance::Mgga(f) => f.spin(),
        };
        let ch = spin.channels();
        let r3_ch = if spin == Spin::Polarized { 4 } else { 1 };
        let rho_s = slice::from_raw_parts(rho, np * ch);
        let out_s = slice::from_raw_parts_mut(v3rho3, np * r3_ch);

        match instance {
            FunctionalInstance::Lda(func) => func.eval_kxc(np, rho_s, out_s),
            FunctionalInstance::Gga(func) => {
                const CHUNK: usize = 64;
                let sch = spin.sigma_channels();
                let zero_sigma = [0.0; 3 * CHUNK];
                let mut offset = 0;
                while offset < np {
                    let len = (np - offset).min(CHUNK);
                    func.eval_kxc(
                        len,
                        &rho_s[offset * ch..(offset + len) * ch],
                        &zero_sigma[..len * sch],
                        Some(&mut out_s[offset * r3_ch..(offset + len) * r3_ch]),
                        None,
                        None,
                        None,
                    );
                    offset += len;
                }
            }
            FunctionalInstance::Mgga(func) => {
                const CHUNK: usize = 64;
                let sch = spin.sigma_channels();
                let zero_sigma = [0.0; 3 * CHUNK];
                let zero_tau = [0.0; 2 * CHUNK];
                let mut offset = 0;
                while offset < np {
                    let len = (np - offset).min(CHUNK);
                    func.eval_kxc(
                        len,
                        &rho_s[offset * ch..(offset + len) * ch],
                        &zero_sigma[..len * sch],
                        None,
                        &zero_tau[..len * ch],
                        MggaKxcOut {
                            v3rho3: Some(&mut out_s[offset * r3_ch..(offset + len) * r3_ch]),
                            ..Default::default()
                        },
                    );
                    offset += len;
                }
            }
        }
        mask_below_dens_threshold(p, np, rho, spin, &[(v3rho3, r3_ch)]);
    });
}

/// Evaluates GGA 3rd derivatives (`v3rho3`, `v3rho2sigma`, `v3rhosigma2`, `v3sigma3`).
///
/// # Safety
/// Pointers must point to valid memory buffers of sufficient length or be null.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_gga_kxc(
    p: *const XcFuncType,
    np: usize,
    rho: *const c_double,
    sigma: *const c_double,
    v3rho3: *mut c_double,
    v3rho2sigma: *mut c_double,
    v3rhosigma2: *mut c_double,
    v3sigma3: *mut c_double,
) {
    ffi_guard((), || {
        if p.is_null() || (*p).instance.is_null() || rho.is_null() || sigma.is_null() || !checked_f64_len(np, 12) {
            return;
        }
        let instance = &*(*p).instance;
        let spin = match instance {
            FunctionalInstance::Lda(f) => f.spin(),
            FunctionalInstance::Gga(f) => f.spin(),
            FunctionalInstance::Mgga(f) => f.spin(),
        };
        let ch = spin.channels();
        let sch = spin.sigma_channels();
        let c4 = if spin == Spin::Polarized { 4 } else { 1 };
        let c9 = if spin == Spin::Polarized { 9 } else { 1 };
        let c12 = if spin == Spin::Polarized { 12 } else { 1 };
        let c10 = if spin == Spin::Polarized { 10 } else { 1 };
        let rho_s = slice::from_raw_parts(rho, np * ch);
        let sig_s = slice::from_raw_parts(sigma, np * sch);

        let opt_mut = |ptr: *mut c_double, mult: usize| -> Option<&mut [f64]> {
            if !ptr.is_null() { Some(slice::from_raw_parts_mut(ptr, np * mult)) } else { None }
        };
        let zero_opt = |ptr: *mut c_double, mult: usize| {
            if !ptr.is_null() { slice::from_raw_parts_mut(ptr, np * mult).fill(0.0); }
        };

        match instance {
            FunctionalInstance::Lda(func) => {
                if !v3rho3.is_null() {
                    func.eval_kxc(np, rho_s, slice::from_raw_parts_mut(v3rho3, np * c4));
                }
                zero_opt(v3rho2sigma, c9);
                zero_opt(v3rhosigma2, c12);
                zero_opt(v3sigma3, c10);
            }
            FunctionalInstance::Gga(func) => {
                func.eval_kxc(
                    np,
                    rho_s,
                    sig_s,
                    opt_mut(v3rho3, c4),
                    opt_mut(v3rho2sigma, c9),
                    opt_mut(v3rhosigma2, c12),
                    opt_mut(v3sigma3, c10),
                );
            }
            FunctionalInstance::Mgga(func) => {
                const CHUNK: usize = 64;
                let zero_tau = [0.0; 2 * CHUNK];
                let mut o_r3 = opt_mut(v3rho3, c4);
                let mut o_r2s = opt_mut(v3rho2sigma, c9);
                let mut o_rs2 = opt_mut(v3rhosigma2, c12);
                let mut o_s3 = opt_mut(v3sigma3, c10);
                let mut offset = 0;
                while offset < np {
                    let len = (np - offset).min(CHUNK);
                    func.eval_kxc(
                        len,
                        &rho_s[offset * ch..(offset + len) * ch],
                        &sig_s[offset * sch..(offset + len) * sch],
                        None,
                        &zero_tau[..len * ch],
                        MggaKxcOut {
                            v3rho3: o_r3.as_deref_mut().map(|s| &mut s[offset * c4..(offset + len) * c4]),
                            v3rho2sigma: o_r2s.as_deref_mut().map(|s| &mut s[offset * c9..(offset + len) * c9]),
                            v3rhosigma2: o_rs2.as_deref_mut().map(|s| &mut s[offset * c12..(offset + len) * c12]),
                            v3sigma3: o_s3.as_deref_mut().map(|s| &mut s[offset * c10..(offset + len) * c10]),
                            ..Default::default()
                        },
                    );
                    offset += len;
                }
            }
        }
        mask_below_dens_threshold(
            p,
            np,
            rho,
            spin,
            &[(v3rho3, c4), (v3rho2sigma, c9), (v3rhosigma2, c12), (v3sigma3, c10)],
        );
    });
}

/// Evaluates Meta-GGA 3rd derivatives (`v3rho3`, ..., `v3tau3`).
///
/// # Safety
/// Pointers must point to valid memory buffers of sufficient length or be null.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn xc_mgga_kxc(
    p: *const XcFuncType,
    np: usize,
    rho: *const c_double,
    sigma: *const c_double,
    lapl: *const c_double,
    tau: *const c_double,
    v3rho3: *mut c_double,
    v3rho2sigma: *mut c_double,
    v3rho2lapl: *mut c_double,
    v3rho2tau: *mut c_double,
    v3rhosigma2: *mut c_double,
    v3rhosigmalapl: *mut c_double,
    v3rhosigmatau: *mut c_double,
    v3rholapl2: *mut c_double,
    v3rholapltau: *mut c_double,
    v3rhotau2: *mut c_double,
    v3sigma3: *mut c_double,
    v3sigma2lapl: *mut c_double,
    v3sigma2tau: *mut c_double,
    v3sigmalapl2: *mut c_double,
    v3sigmalapltau: *mut c_double,
    v3sigmatau2: *mut c_double,
    v3lapl3: *mut c_double,
    v3lapl2tau: *mut c_double,
    v3lapltau2: *mut c_double,
    v3tau3: *mut c_double,
) {
    ffi_guard((), || {
        if p.is_null() || (*p).instance.is_null() || rho.is_null() || sigma.is_null() || tau.is_null() || !checked_f64_len(np, 12) {
            return;
        }
        let instance = &*(*p).instance;
        let spin = match instance {
            FunctionalInstance::Lda(f) => f.spin(),
            FunctionalInstance::Gga(f) => f.spin(),
            FunctionalInstance::Mgga(f) => f.spin(),
        };
        let pol = spin == Spin::Polarized;
        let ch = spin.channels();
        let sch = spin.sigma_channels();
        let (c4, c6, c8, c9, c10, c12) = if pol { (4, 6, 8, 9, 10, 12) } else { (1, 1, 1, 1, 1, 1) };

        let opt_mut = |ptr: *mut c_double, mult: usize| -> Option<&mut [f64]> {
            if !ptr.is_null() { Some(slice::from_raw_parts_mut(ptr, np * mult)) } else { None }
        };
        let zero_opt = |ptr: *mut c_double, mult: usize| {
            if !ptr.is_null() { slice::from_raw_parts_mut(ptr, np * mult).fill(0.0); }
        };

        let rho_s = slice::from_raw_parts(rho, np * ch);
        let sig_s = slice::from_raw_parts(sigma, np * sch);
        match instance {
            FunctionalInstance::Lda(func) => {
                if !v3rho3.is_null() {
                    func.eval_kxc(np, rho_s, slice::from_raw_parts_mut(v3rho3, np * c4));
                }
                for &(ptr, m) in &[
                    (v3rho2sigma, c9), (v3rho2lapl, c6), (v3rho2tau, c6), (v3rhosigma2, c12),
                    (v3rhosigmalapl, c12), (v3rhosigmatau, c12), (v3rholapl2, c6), (v3rholapltau, c8),
                    (v3rhotau2, c6), (v3sigma3, c10), (v3sigma2lapl, c12), (v3sigma2tau, c12),
                    (v3sigmalapl2, c9), (v3sigmalapltau, c12), (v3sigmatau2, c9), (v3lapl3, c4),
                    (v3lapl2tau, c6), (v3lapltau2, c6), (v3tau3, c4),
                ] {
                    zero_opt(ptr, m);
                }
            }
            FunctionalInstance::Gga(func) => {
                func.eval_kxc(
                    np,
                    rho_s,
                    sig_s,
                    opt_mut(v3rho3, c4),
                    opt_mut(v3rho2sigma, c9),
                    opt_mut(v3rhosigma2, c12),
                    opt_mut(v3sigma3, c10),
                );
                for &(ptr, m) in &[
                    (v3rho2lapl, c6), (v3rho2tau, c6), (v3rhosigmalapl, c12), (v3rhosigmatau, c12),
                    (v3rholapl2, c6), (v3rholapltau, c8), (v3rhotau2, c6), (v3sigma2lapl, c12),
                    (v3sigma2tau, c12), (v3sigmalapl2, c9), (v3sigmalapltau, c12), (v3sigmatau2, c9),
                    (v3lapl3, c4), (v3lapl2tau, c6), (v3lapltau2, c6), (v3tau3, c4),
                ] {
                    zero_opt(ptr, m);
                }
            }
            FunctionalInstance::Mgga(func) => {
                let lapl_s = if !lapl.is_null() { Some(slice::from_raw_parts(lapl, np * ch)) } else { None };
                let tau_s = slice::from_raw_parts(tau, np * ch);
                func.eval_kxc(
                    np,
                    rho_s,
                    sig_s,
                    lapl_s,
                    tau_s,
                    MggaKxcOut {
                        v3rho3: opt_mut(v3rho3, c4),
                        v3rho2sigma: opt_mut(v3rho2sigma, c9),
                        v3rho2lapl: opt_mut(v3rho2lapl, c6),
                        v3rho2tau: opt_mut(v3rho2tau, c6),
                        v3rhosigma2: opt_mut(v3rhosigma2, c12),
                        v3rhosigmalapl: opt_mut(v3rhosigmalapl, c12),
                        v3rhosigmatau: opt_mut(v3rhosigmatau, c12),
                        v3rholapl2: opt_mut(v3rholapl2, c6),
                        v3rholapltau: opt_mut(v3rholapltau, c8),
                        v3rhotau2: opt_mut(v3rhotau2, c6),
                        v3sigma3: opt_mut(v3sigma3, c10),
                        v3sigma2lapl: opt_mut(v3sigma2lapl, c12),
                        v3sigma2tau: opt_mut(v3sigma2tau, c12),
                        v3sigmalapl2: opt_mut(v3sigmalapl2, c9),
                        v3sigmalapltau: opt_mut(v3sigmalapltau, c12),
                        v3sigmatau2: opt_mut(v3sigmatau2, c9),
                        v3lapl3: opt_mut(v3lapl3, c4),
                        v3lapl2tau: opt_mut(v3lapl2tau, c6),
                        v3lapltau2: opt_mut(v3lapltau2, c6),
                        v3tau3: opt_mut(v3tau3, c4),
                    },
                );
            }
        }
        mask_below_dens_threshold(
            p,
            np,
            rho,
            spin,
            &[
                (v3rho3, c4), (v3rho2sigma, c9), (v3rho2lapl, c6), (v3rho2tau, c6),
                (v3rhosigma2, c12), (v3rhosigmalapl, c12), (v3rhosigmatau, c12),
                (v3rholapl2, c6), (v3rholapltau, c8), (v3rhotau2, c6), (v3sigma3, c10),
                (v3sigma2lapl, c12), (v3sigma2tau, c12), (v3sigmalapl2, c9),
                (v3sigmalapltau, c12), (v3sigmatau2, c9), (v3lapl3, c4),
                (v3lapl2tau, c6), (v3lapltau2, c6), (v3tau3, c4),
            ],
        );
    });
}
