//! LDA, GGA, and Meta-GGA 2nd-derivative (`fxc`) C ABI evaluators.

#![allow(unsafe_op_in_unsafe_fn)]

use std::os::raw::c_double;
use std::slice;

use crate::registry::FunctionalInstance;
use crate::types::Spin;
use super::{checked_f64_len, ffi_guard, mask_below_dens_threshold, XcFuncType};

/// Evaluates LDA 2nd derivatives (`v2rho2`).
///
/// # Safety
/// Pointers must point to valid memory buffers of sufficient length.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_lda_fxc(
    p: *const XcFuncType,
    np: usize,
    rho: *const c_double,
    v2rho2: *mut c_double,
) {
    ffi_guard((), || {
        if p.is_null() || (*p).instance.is_null() || rho.is_null() || v2rho2.is_null() || !checked_f64_len(np, 3) {
            return;
        }
        let instance = &*(*p).instance;
        match instance {
            FunctionalInstance::Lda(func) => {
                let ch = func.spin().channels();
                let r2_ch = func.spin().v2rho2_channels();
                let rho_s = slice::from_raw_parts(rho, np * ch);
                let out_s = slice::from_raw_parts_mut(v2rho2, np * r2_ch);
                func.eval_fxc(np, rho_s, out_s);
            }
            FunctionalInstance::Gga(func) => {
                const CHUNK: usize = 256;
                let ch = func.spin().channels();
                let sch = func.spin().sigma_channels();
                let r2_ch = func.spin().v2rho2_channels();
                let rho_s = slice::from_raw_parts(rho, np * ch);
                let out_s = slice::from_raw_parts_mut(v2rho2, np * r2_ch);
                let zero_sigma = [0.0; 3 * CHUNK];
                let mut offset = 0;
                while offset < np {
                    let len = (np - offset).min(CHUNK);
                    func.eval_fxc(
                        len,
                        &rho_s[offset * ch..(offset + len) * ch],
                        &zero_sigma[..len * sch],
                        Some(&mut out_s[offset * r2_ch..(offset + len) * r2_ch]),
                        None,
                        None,
                    );
                    offset += len;
                }
            }
            FunctionalInstance::Mgga(func) => {
                const CHUNK: usize = 256;
                let ch = func.spin().channels();
                let sch = func.spin().sigma_channels();
                let r2_ch = func.spin().v2rho2_channels();
                let rho_s = slice::from_raw_parts(rho, np * ch);
                let out_s = slice::from_raw_parts_mut(v2rho2, np * r2_ch);
                let zero_sigma = [0.0; 3 * CHUNK];
                let zero_tau = [0.0; 2 * CHUNK];
                let mut offset = 0;
                while offset < np {
                    let len = (np - offset).min(CHUNK);
                    func.eval_fxc(
                        len,
                        &rho_s[offset * ch..(offset + len) * ch],
                        &zero_sigma[..len * sch],
                        None,
                        &zero_tau[..len * ch],
                        crate::traits::MggaFxcOut {
                            v2rho2: Some(&mut out_s[offset * r2_ch..(offset + len) * r2_ch]),
                            ..Default::default()
                        },
                    );
                    offset += len;
                }
            }
        }
        let spin = match instance {
            FunctionalInstance::Lda(f) => f.spin(),
            FunctionalInstance::Gga(f) => f.spin(),
            FunctionalInstance::Mgga(f) => f.spin(),
        };
        mask_below_dens_threshold(p, np, rho, spin, &[(v2rho2, spin.v2rho2_channels())]);
    });
}

/// Evaluates GGA 2nd derivatives (`v2rho2`, `v2rhosigma`, `v2sigma2`).
///
/// # Safety
/// Pointers must point to valid memory buffers of sufficient length or be null.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_gga_fxc(
    p: *const XcFuncType,
    np: usize,
    rho: *const c_double,
    sigma: *const c_double,
    v2rho2: *mut c_double,
    v2rhosigma: *mut c_double,
    v2sigma2: *mut c_double,
) {
    ffi_guard((), || {
        if p.is_null() || (*p).instance.is_null() || rho.is_null() || sigma.is_null() || !checked_f64_len(np, 6) {
            return;
        }
        let instance = &*(*p).instance;
        match instance {
            FunctionalInstance::Lda(func) => {
                let ch = func.spin().channels();
                let r2_ch = func.spin().v2rho2_channels();
                let rs_ch = if func.spin() == Spin::Polarized { 6 } else { 1 };
                let rho_s = slice::from_raw_parts(rho, np * ch);
                if !v2rho2.is_null() {
                    func.eval_fxc(np, rho_s, slice::from_raw_parts_mut(v2rho2, np * r2_ch));
                }
                if !v2rhosigma.is_null() {
                    slice::from_raw_parts_mut(v2rhosigma, np * rs_ch).fill(0.0);
                }
                if !v2sigma2.is_null() {
                    slice::from_raw_parts_mut(v2sigma2, np * rs_ch).fill(0.0);
                }
            }
            FunctionalInstance::Gga(func) => {
                let ch = func.spin().channels();
                let sch = func.spin().sigma_channels();
                let r2_ch = func.spin().v2rho2_channels();
                let rs_ch = if func.spin() == Spin::Polarized { 6 } else { 1 };
                let rho_s = slice::from_raw_parts(rho, np * ch);
                let sig_s = slice::from_raw_parts(sigma, np * sch);
                let out_r2 = if !v2rho2.is_null() {
                    Some(slice::from_raw_parts_mut(v2rho2, np * r2_ch))
                } else {
                    None
                };
                let out_rs = if !v2rhosigma.is_null() {
                    Some(slice::from_raw_parts_mut(v2rhosigma, np * rs_ch))
                } else {
                    None
                };
                let out_s2 = if !v2sigma2.is_null() {
                    Some(slice::from_raw_parts_mut(v2sigma2, np * rs_ch))
                } else {
                    None
                };
                func.eval_fxc(np, rho_s, sig_s, out_r2, out_rs, out_s2);
            }
            FunctionalInstance::Mgga(func) => {
                const CHUNK: usize = 256;
                let ch = func.spin().channels();
                let sch = func.spin().sigma_channels();
                let r2_ch = func.spin().v2rho2_channels();
                let rs_ch = if func.spin() == Spin::Polarized { 6 } else { 1 };
                let rho_s = slice::from_raw_parts(rho, np * ch);
                let sig_s = slice::from_raw_parts(sigma, np * sch);
                let mut out_r2 = if !v2rho2.is_null() {
                    Some(slice::from_raw_parts_mut(v2rho2, np * r2_ch))
                } else {
                    None
                };
                let mut out_rs = if !v2rhosigma.is_null() {
                    Some(slice::from_raw_parts_mut(v2rhosigma, np * rs_ch))
                } else {
                    None
                };
                let mut out_s2 = if !v2sigma2.is_null() {
                    Some(slice::from_raw_parts_mut(v2sigma2, np * rs_ch))
                } else {
                    None
                };
                let zero_tau = [0.0; 2 * CHUNK];
                let mut offset = 0;
                while offset < np {
                    let len = (np - offset).min(CHUNK);
                    func.eval_fxc(
                        len,
                        &rho_s[offset * ch..(offset + len) * ch],
                        &sig_s[offset * sch..(offset + len) * sch],
                        None,
                        &zero_tau[..len * ch],
                        crate::traits::MggaFxcOut {
                            v2rho2: out_r2.as_deref_mut().map(|s| &mut s[offset * r2_ch..(offset + len) * r2_ch]),
                            v2rhosigma: out_rs.as_deref_mut().map(|s| &mut s[offset * rs_ch..(offset + len) * rs_ch]),
                            v2sigma2: out_s2.as_deref_mut().map(|s| &mut s[offset * rs_ch..(offset + len) * rs_ch]),
                            ..Default::default()
                        },
                    );
                    offset += len;
                }
            }
        }
        let spin = match instance {
            FunctionalInstance::Lda(f) => f.spin(),
            FunctionalInstance::Gga(f) => f.spin(),
            FunctionalInstance::Mgga(f) => f.spin(),
        };
        let rs_ch = if spin == Spin::Polarized { 6 } else { 1 };
        mask_below_dens_threshold(
            p,
            np,
            rho,
            spin,
            &[(v2rho2, spin.v2rho2_channels()), (v2rhosigma, rs_ch), (v2sigma2, rs_ch)],
        );
    });
}

/// Evaluates Meta-GGA 2nd derivatives (`v2rho2`, `v2rhosigma`, ..., `v2tau2`).
///
/// # Safety
/// Pointers must point to valid memory buffers of sufficient length or be null.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn xc_mgga_fxc(
    p: *const XcFuncType,
    np: usize,
    rho: *const c_double,
    sigma: *const c_double,
    lapl: *const c_double,
    tau: *const c_double,
    v2rho2: *mut c_double,
    v2rhosigma: *mut c_double,
    v2rholapl: *mut c_double,
    v2rhotau: *mut c_double,
    v2sigma2: *mut c_double,
    v2sigmalapl: *mut c_double,
    v2sigmatau: *mut c_double,
    v2lapl2: *mut c_double,
    v2lapltau: *mut c_double,
    v2tau2: *mut c_double,
) {
    ffi_guard((), || {
        if p.is_null() || (*p).instance.is_null() || rho.is_null() || sigma.is_null() || tau.is_null() || !checked_f64_len(np, 6) {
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
        let c3 = spin.v2rho2_channels();
        let c4 = if spin == Spin::Polarized { 4 } else { 1 };
        let c6 = if spin == Spin::Polarized { 6 } else { 1 };

        let opt_mut = |ptr: *mut c_double, mult: usize| -> Option<&mut [f64]> {
            if !ptr.is_null() {
                Some(slice::from_raw_parts_mut(ptr, np * mult))
            } else {
                None
            }
        };

        let zero_opt = |ptr: *mut c_double, mult: usize| {
            if !ptr.is_null() {
                slice::from_raw_parts_mut(ptr, np * mult).fill(0.0);
            }
        };

        match instance {
            FunctionalInstance::Lda(func) => {
                let rho_s = slice::from_raw_parts(rho, np * ch);
                if !v2rho2.is_null() {
                    func.eval_fxc(np, rho_s, slice::from_raw_parts_mut(v2rho2, np * c3));
                }
                zero_opt(v2rhosigma, c6);
                zero_opt(v2rholapl, c4);
                zero_opt(v2rhotau, c4);
                zero_opt(v2sigma2, c6);
                zero_opt(v2sigmalapl, c6);
                zero_opt(v2sigmatau, c6);
                zero_opt(v2lapl2, c3);
                zero_opt(v2lapltau, c4);
                zero_opt(v2tau2, c3);
            }
            FunctionalInstance::Gga(func) => {
                let rho_s = slice::from_raw_parts(rho, np * ch);
                let sig_s = slice::from_raw_parts(sigma, np * sch);
                func.eval_fxc(
                    np,
                    rho_s,
                    sig_s,
                    opt_mut(v2rho2, c3),
                    opt_mut(v2rhosigma, c6),
                    opt_mut(v2sigma2, c6),
                );
                zero_opt(v2rholapl, c4);
                zero_opt(v2rhotau, c4);
                zero_opt(v2sigmalapl, c6);
                zero_opt(v2sigmatau, c6);
                zero_opt(v2lapl2, c3);
                zero_opt(v2lapltau, c4);
                zero_opt(v2tau2, c3);
            }
            FunctionalInstance::Mgga(func) => {
                let rho_s = slice::from_raw_parts(rho, np * ch);
                let sig_s = slice::from_raw_parts(sigma, np * sch);
                let lapl_s = if !lapl.is_null() {
                    Some(slice::from_raw_parts(lapl, np * ch))
                } else {
                    None
                };
                let tau_s = slice::from_raw_parts(tau, np * ch);
                func.eval_fxc(
                    np,
                    rho_s,
                    sig_s,
                    lapl_s,
                    tau_s,
                    crate::traits::MggaFxcOut {
                        v2rho2: opt_mut(v2rho2, c3),
                        v2rhosigma: opt_mut(v2rhosigma, c6),
                        v2rholapl: opt_mut(v2rholapl, c4),
                        v2rhotau: opt_mut(v2rhotau, c4),
                        v2sigma2: opt_mut(v2sigma2, c6),
                        v2sigmalapl: opt_mut(v2sigmalapl, c6),
                        v2sigmatau: opt_mut(v2sigmatau, c6),
                        v2lapl2: opt_mut(v2lapl2, c3),
                        v2lapltau: opt_mut(v2lapltau, c4),
                        v2tau2: opt_mut(v2tau2, c3),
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
                (v2rho2, c3),
                (v2rhosigma, c6),
                (v2rholapl, c4),
                (v2rhotau, c4),
                (v2sigma2, c6),
                (v2sigmalapl, c6),
                (v2sigmatau, c6),
                (v2lapl2, c3),
                (v2lapltau, c4),
                (v2tau2, c3),
            ],
        );
    });
}

