//! LDA, GGA, and Meta-GGA `exc` / `vxc` / `exc_vxc` C ABI evaluators.

#![allow(unsafe_op_in_unsafe_fn)]

use std::os::raw::c_double;
use std::ptr;
use std::slice;

use crate::registry::FunctionalInstance;
use super::{checked_f64_len, ffi_guard, mask_below_dens_threshold, XcFuncType};

/// Evaluates LDA energy density $\epsilon$
///
/// # Safety
/// Pointers must point to valid memory buffers of sufficient length.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_lda_exc(
    p: *const XcFuncType,
    np: usize,
    rho: *const c_double,
    zk: *mut c_double,
) {
    ffi_guard((), || {
        if p.is_null() || (*p).instance.is_null() || rho.is_null() || zk.is_null() || !checked_f64_len(np, 3) {
            return;
        }

    let instance = &*(*p).instance;
    match instance {
        FunctionalInstance::Lda(func) => {
            let channels = func.spin().channels();
            let rho_slice = slice::from_raw_parts(rho, np * channels);
            let zk_slice = slice::from_raw_parts_mut(zk, np);
            func.eval_exc(np, rho_slice, zk_slice);
        }
        FunctionalInstance::Gga(func) => {
            const CHUNK: usize = 256;
            let channels = func.spin().channels();
            let s_channels = func.spin().sigma_channels();
            let rho_slice = slice::from_raw_parts(rho, np * channels);
            let zk_slice = slice::from_raw_parts_mut(zk, np);
            let zero_sigma = [0.0; 3 * CHUNK];
            let mut offset = 0;
            while offset < np {
                let len = (np - offset).min(CHUNK);
                func.eval_exc(
                    len,
                    &rho_slice[offset * channels..(offset + len) * channels],
                    &zero_sigma[..len * s_channels],
                    &mut zk_slice[offset..offset + len],
                );
                offset += len;
            }
        }
        FunctionalInstance::Mgga(func) => {
            const CHUNK: usize = 256;
            let channels = func.spin().channels();
            let s_channels = func.spin().sigma_channels();
            let rho_slice = slice::from_raw_parts(rho, np * channels);
            let zk_slice = slice::from_raw_parts_mut(zk, np);
            let zero_sigma = [0.0; 3 * CHUNK];
            let zero_tau = [0.0; 2 * CHUNK];
            let mut offset = 0;
            while offset < np {
                let len = (np - offset).min(CHUNK);
                func.eval_exc(
                    len,
                    &rho_slice[offset * channels..(offset + len) * channels],
                    &zero_sigma[..len * s_channels],
                    None,
                    &zero_tau[..len * channels],
                    &mut zk_slice[offset..offset + len],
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
    mask_below_dens_threshold(p, np, rho, spin, &[(zk, 1)]);
    });
}

/// Evaluates LDA energy density and potential
///
/// # Safety
/// Pointers must point to valid memory buffers of sufficient length.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_lda_exc_vxc(
    p: *const XcFuncType,
    np: usize,
    rho: *const c_double,
    zk: *mut c_double,
    vrho: *mut c_double,
) {
    ffi_guard((), || {
        if p.is_null() || (*p).instance.is_null() || rho.is_null() || !checked_f64_len(np, 3) {
            return;
        }

        let instance = &*(*p).instance;
        match instance {
            FunctionalInstance::Lda(func) => {
                let channels = func.spin().channels();
                let rho_slice = slice::from_raw_parts(rho, np * channels);
                let zk_slice = if !zk.is_null() { Some(slice::from_raw_parts_mut(zk, np)) } else { None };
                let vrho_slice = if !vrho.is_null() { Some(slice::from_raw_parts_mut(vrho, np * channels)) } else { None };
                func.eval_exc_vxc(np, rho_slice, zk_slice, vrho_slice);
            }
            FunctionalInstance::Gga(func) => {
                const CHUNK: usize = 256;
                let channels = func.spin().channels();
                let s_channels = func.spin().sigma_channels();
                let rho_slice = slice::from_raw_parts(rho, np * channels);
                let mut zk_slice = if !zk.is_null() { Some(slice::from_raw_parts_mut(zk, np)) } else { None };
                let mut vrho_slice = if !vrho.is_null() { Some(slice::from_raw_parts_mut(vrho, np * channels)) } else { None };
                let zero_sigma = [0.0; 3 * CHUNK];
                let mut offset = 0;
                while offset < np {
                    let len = (np - offset).min(CHUNK);
                    func.eval_exc_vxc(
                        len,
                        &rho_slice[offset * channels..(offset + len) * channels],
                        &zero_sigma[..len * s_channels],
                        zk_slice.as_deref_mut().map(|s| &mut s[offset..offset + len]),
                        vrho_slice.as_deref_mut().map(|s| &mut s[offset * channels..(offset + len) * channels]),
                        None,
                    );
                    offset += len;
                }
            }
            FunctionalInstance::Mgga(func) => {
                const CHUNK: usize = 256;
                let channels = func.spin().channels();
                let s_channels = func.spin().sigma_channels();
                let rho_slice = slice::from_raw_parts(rho, np * channels);
                let mut zk_slice = if !zk.is_null() { Some(slice::from_raw_parts_mut(zk, np)) } else { None };
                let mut vrho_slice = if !vrho.is_null() { Some(slice::from_raw_parts_mut(vrho, np * channels)) } else { None };
                let zero_sigma = [0.0; 3 * CHUNK];
                let zero_tau = [0.0; 2 * CHUNK];
                let mut offset = 0;
                while offset < np {
                    let len = (np - offset).min(CHUNK);
                    func.eval_exc_vxc(
                        len,
                        &rho_slice[offset * channels..(offset + len) * channels],
                        &zero_sigma[..len * s_channels],
                        None,
                        &zero_tau[..len * channels],
                        zk_slice.as_deref_mut().map(|s| &mut s[offset..offset + len]),
                        vrho_slice.as_deref_mut().map(|s| &mut s[offset * channels..(offset + len) * channels]),
                        None,
                        None,
                        None,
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
        mask_below_dens_threshold(p, np, rho, spin, &[(zk, 1), (vrho, spin.channels())]);
    });
}

/// Evaluates GGA energy density $\epsilon$
///
/// # Safety
/// Pointers must point to valid memory buffers of sufficient length.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_gga_exc(
    p: *const XcFuncType,
    np: usize,
    rho: *const c_double,
    sigma: *const c_double,
    zk: *mut c_double,
) {
    ffi_guard((), || {
        if p.is_null() || (*p).instance.is_null() || rho.is_null() || zk.is_null() || !checked_f64_len(np, 3) {
            return;
        }

    let instance = &*(*p).instance;
    match instance {
        FunctionalInstance::Gga(func) => {
            if sigma.is_null() { return; }
            let channels = func.spin().channels();
            let s_channels = func.spin().sigma_channels();
            let rho_slice = slice::from_raw_parts(rho, np * channels);
            let sigma_slice = slice::from_raw_parts(sigma, np * s_channels);
            let zk_slice = slice::from_raw_parts_mut(zk, np);
            func.eval_exc(np, rho_slice, sigma_slice, zk_slice);
        }
        FunctionalInstance::Lda(func) => {
            let channels = func.spin().channels();
            let rho_slice = slice::from_raw_parts(rho, np * channels);
            let zk_slice = slice::from_raw_parts_mut(zk, np);
            func.eval_exc(np, rho_slice, zk_slice);
        }
        FunctionalInstance::Mgga(func) => {
            if sigma.is_null() { return; }
            const CHUNK: usize = 256;
            let channels = func.spin().channels();
            let s_channels = func.spin().sigma_channels();
            let rho_slice = slice::from_raw_parts(rho, np * channels);
            let sigma_slice = slice::from_raw_parts(sigma, np * s_channels);
            let zk_slice = slice::from_raw_parts_mut(zk, np);
            let zero_tau = [0.0; 2 * CHUNK];
            let mut offset = 0;
            while offset < np {
                let len = (np - offset).min(CHUNK);
                func.eval_exc(
                    len,
                    &rho_slice[offset * channels..(offset + len) * channels],
                    &sigma_slice[offset * s_channels..(offset + len) * s_channels],
                    None,
                    &zero_tau[..len * channels],
                    &mut zk_slice[offset..offset + len],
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
    mask_below_dens_threshold(p, np, rho, spin, &[(zk, 1)]);
    });
}

/// Evaluates GGA energy density and potentials $v_\rho, v_\sigma$
///
/// # Safety
/// Pointers must point to valid memory buffers of sufficient length.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_gga_exc_vxc(
    p: *const XcFuncType,
    np: usize,
    rho: *const c_double,
    sigma: *const c_double,
    zk: *mut c_double,
    vrho: *mut c_double,
    vsigma: *mut c_double,
) {
    ffi_guard((), || {
        if p.is_null() || (*p).instance.is_null() || rho.is_null() || !checked_f64_len(np, 3) {
            return;
        }

        let instance = &*(*p).instance;
        match instance {
            FunctionalInstance::Gga(func) => {
                if sigma.is_null() { return; }
                let channels = func.spin().channels();
                let s_channels = func.spin().sigma_channels();
                let rho_slice = slice::from_raw_parts(rho, np * channels);
                let sigma_slice = slice::from_raw_parts(sigma, np * s_channels);
                let zk_slice = if !zk.is_null() { Some(slice::from_raw_parts_mut(zk, np)) } else { None };
                let vrho_slice = if !vrho.is_null() { Some(slice::from_raw_parts_mut(vrho, np * channels)) } else { None };
                let vsigma_slice = if !vsigma.is_null() { Some(slice::from_raw_parts_mut(vsigma, np * s_channels)) } else { None };
                func.eval_exc_vxc(np, rho_slice, sigma_slice, zk_slice, vrho_slice, vsigma_slice);
            }
            FunctionalInstance::Lda(func) => {
                let channels = func.spin().channels();
                let s_channels = func.spin().sigma_channels();
                let rho_slice = slice::from_raw_parts(rho, np * channels);
                let zk_slice = if !zk.is_null() { Some(slice::from_raw_parts_mut(zk, np)) } else { None };
                let vrho_slice = if !vrho.is_null() { Some(slice::from_raw_parts_mut(vrho, np * channels)) } else { None };
                func.eval_exc_vxc(np, rho_slice, zk_slice, vrho_slice);
                if !vsigma.is_null() {
                    let vsigma_slice = slice::from_raw_parts_mut(vsigma, np * s_channels);
                    vsigma_slice.fill(0.0);
                }
            }
            FunctionalInstance::Mgga(func) => {
                if sigma.is_null() { return; }
                const CHUNK: usize = 256;
                let channels = func.spin().channels();
                let s_channels = func.spin().sigma_channels();
                let rho_slice = slice::from_raw_parts(rho, np * channels);
                let sigma_slice = slice::from_raw_parts(sigma, np * s_channels);
                let mut zk_slice = if !zk.is_null() { Some(slice::from_raw_parts_mut(zk, np)) } else { None };
                let mut vrho_slice = if !vrho.is_null() { Some(slice::from_raw_parts_mut(vrho, np * channels)) } else { None };
                let mut vsigma_slice = if !vsigma.is_null() { Some(slice::from_raw_parts_mut(vsigma, np * s_channels)) } else { None };
                let zero_tau = [0.0; 2 * CHUNK];
                let mut offset = 0;
                while offset < np {
                    let len = (np - offset).min(CHUNK);
                    func.eval_exc_vxc(
                        len,
                        &rho_slice[offset * channels..(offset + len) * channels],
                        &sigma_slice[offset * s_channels..(offset + len) * s_channels],
                        None,
                        &zero_tau[..len * channels],
                        zk_slice.as_deref_mut().map(|s| &mut s[offset..offset + len]),
                        vrho_slice.as_deref_mut().map(|s| &mut s[offset * channels..(offset + len) * channels]),
                        vsigma_slice.as_deref_mut().map(|s| &mut s[offset * s_channels..(offset + len) * s_channels]),
                        None,
                        None,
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
        mask_below_dens_threshold(
            p,
            np,
            rho,
            spin,
            &[(zk, 1), (vrho, spin.channels()), (vsigma, spin.sigma_channels())],
        );
    });
}

/// Evaluates meta-GGA energy density $\epsilon$ (`zk`)
///
/// # Safety
/// Pointers must point to valid memory buffers of sufficient length.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_mgga_exc(
    p: *const XcFuncType,
    np: usize,
    rho: *const c_double,
    sigma: *const c_double,
    lapl: *const c_double,
    tau: *const c_double,
    zk: *mut c_double,
) {
    xc_mgga_exc_vxc(
        p,
        np,
        rho,
        sigma,
        lapl,
        tau,
        zk,
        ptr::null_mut(),
        ptr::null_mut(),
        ptr::null_mut(),
        ptr::null_mut(),
    );
}

/// Evaluates meta-GGA energy density and potentials $v_\rho, v_\sigma, v_\tau$
///
/// # Safety
/// Pointers must point to valid memory buffers of sufficient length.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_mgga_exc_vxc(
    p: *const XcFuncType,
    np: usize,
    rho: *const c_double,
    sigma: *const c_double,
    lapl: *const c_double,
    tau: *const c_double,
    zk: *mut c_double,
    vrho: *mut c_double,
    vsigma: *mut c_double,
    vlapl: *mut c_double,
    vtau: *mut c_double,
) {
    ffi_guard((), || {
        if p.is_null() || (*p).instance.is_null() || rho.is_null() || !checked_f64_len(np, 3) {
            return;
        }

        let instance = &*(*p).instance;
        match instance {
            FunctionalInstance::Mgga(func) => {
                if sigma.is_null() || tau.is_null() { return; }
                let channels = func.spin().channels();
                let s_channels = func.spin().sigma_channels();
                let rho_slice = slice::from_raw_parts(rho, np * channels);
                let sigma_slice = slice::from_raw_parts(sigma, np * s_channels);
                let tau_slice = slice::from_raw_parts(tau, np * channels);
                let lapl_slice = if !lapl.is_null() { Some(slice::from_raw_parts(lapl, np * channels)) } else { None };

                let zk_slice = if !zk.is_null() { Some(slice::from_raw_parts_mut(zk, np)) } else { None };
                let vrho_slice = if !vrho.is_null() { Some(slice::from_raw_parts_mut(vrho, np * channels)) } else { None };
                let vsigma_slice = if !vsigma.is_null() { Some(slice::from_raw_parts_mut(vsigma, np * s_channels)) } else { None };
                let vlapl_slice = if !vlapl.is_null() { Some(slice::from_raw_parts_mut(vlapl, np * channels)) } else { None };
                let vtau_slice = if !vtau.is_null() { Some(slice::from_raw_parts_mut(vtau, np * channels)) } else { None };

                func.eval_exc_vxc(
                    np,
                    rho_slice,
                    sigma_slice,
                    lapl_slice,
                    tau_slice,
                    zk_slice,
                    vrho_slice,
                    vsigma_slice,
                    vlapl_slice,
                    vtau_slice,
                );
            }
            FunctionalInstance::Gga(func) => {
                if sigma.is_null() { return; }
                let channels = func.spin().channels();
                let s_channels = func.spin().sigma_channels();
                let rho_slice = slice::from_raw_parts(rho, np * channels);
                let sigma_slice = slice::from_raw_parts(sigma, np * s_channels);
                let zk_slice = if !zk.is_null() { Some(slice::from_raw_parts_mut(zk, np)) } else { None };
                let vrho_slice = if !vrho.is_null() { Some(slice::from_raw_parts_mut(vrho, np * channels)) } else { None };
                let vsigma_slice = if !vsigma.is_null() { Some(slice::from_raw_parts_mut(vsigma, np * s_channels)) } else { None };
                func.eval_exc_vxc(np, rho_slice, sigma_slice, zk_slice, vrho_slice, vsigma_slice);
                if !vlapl.is_null() { slice::from_raw_parts_mut(vlapl, np * channels).fill(0.0); }
                if !vtau.is_null() { slice::from_raw_parts_mut(vtau, np * channels).fill(0.0); }
            }
            FunctionalInstance::Lda(func) => {
                let channels = func.spin().channels();
                let s_channels = func.spin().sigma_channels();
                let rho_slice = slice::from_raw_parts(rho, np * channels);
                let zk_slice = if !zk.is_null() { Some(slice::from_raw_parts_mut(zk, np)) } else { None };
                let vrho_slice = if !vrho.is_null() { Some(slice::from_raw_parts_mut(vrho, np * channels)) } else { None };
                func.eval_exc_vxc(np, rho_slice, zk_slice, vrho_slice);
                if !vsigma.is_null() { slice::from_raw_parts_mut(vsigma, np * s_channels).fill(0.0); }
                if !vlapl.is_null() { slice::from_raw_parts_mut(vlapl, np * channels).fill(0.0); }
                if !vtau.is_null() { slice::from_raw_parts_mut(vtau, np * channels).fill(0.0); }
            }
        }
        let spin = match instance {
            FunctionalInstance::Lda(f) => f.spin(),
            FunctionalInstance::Gga(f) => f.spin(),
            FunctionalInstance::Mgga(f) => f.spin(),
        };
        let ch = spin.channels();
        let sch = spin.sigma_channels();
        mask_below_dens_threshold(
            p,
            np,
            rho,
            spin,
            &[(zk, 1), (vrho, ch), (vsigma, sch), (vlapl, ch), (vtau, ch)],
        );
    });
}

/// Evaluates LDA potential $v_\rho$ only
///
/// # Safety
/// Pointers must point to valid memory buffers of sufficient length.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_lda_vxc(
    p: *const XcFuncType,
    np: usize,
    rho: *const c_double,
    vrho: *mut c_double,
) {
    xc_lda_exc_vxc(p, np, rho, std::ptr::null_mut(), vrho);
}

/// Evaluates GGA potentials $v_\rho, v_\sigma$ only
///
/// # Safety
/// Pointers must point to valid memory buffers of sufficient length.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_gga_vxc(
    p: *const XcFuncType,
    np: usize,
    rho: *const c_double,
    sigma: *const c_double,
    vrho: *mut c_double,
    vsigma: *mut c_double,
) {
    xc_gga_exc_vxc(p, np, rho, sigma, std::ptr::null_mut(), vrho, vsigma);
}

/// Evaluates meta-GGA potentials $v_\rho, v_\sigma, v_{\nabla^2\rho}, v_\tau$ only
///
/// # Safety
/// Pointers must point to valid memory buffers of sufficient length.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_mgga_vxc(
    p: *const XcFuncType,
    np: usize,
    rho: *const c_double,
    sigma: *const c_double,
    lapl: *const c_double,
    tau: *const c_double,
    vrho: *mut c_double,
    vsigma: *mut c_double,
    vlapl: *mut c_double,
    vtau: *mut c_double,
) {
    xc_mgga_exc_vxc(
        p,
        np,
        rho,
        sigma,
        lapl,
        tau,
        std::ptr::null_mut(),
        vrho,
        vsigma,
        vlapl,
        vtau,
    );
}

