//! C-compatible FFI ABI layer, providing drop-in compatibility with LibXC (`xc.h`).

#![allow(unsafe_op_in_unsafe_fn)]

use std::os::raw::{c_char, c_double, c_int};
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::ptr;
use std::slice;

#[inline(always)]
fn ffi_guard<T>(default: T, f: impl FnOnce() -> T) -> T {
    catch_unwind(AssertUnwindSafe(f)).unwrap_or(default)
}

use crate::registry::{create_functional, FunctionalInstance};
use crate::types::Spin;

/// Opaque wrapper structure compatible with LibXC's `xc_func_type` pointer handles
#[repr(C)]
pub struct XcFuncType {
    pub functional_id: c_int,
    pub spin: c_int,
    pub instance: *mut FunctionalInstance,
}

pub const XC_UNPOLARIZED: c_int = 1;
pub const XC_POLARIZED: c_int = 2;

/// Allocates an uninitialized functional handle
///
/// # Safety
/// The returned pointer must be freed with `xc_func_free`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_func_alloc() -> *mut XcFuncType {
    Box::into_raw(Box::new(XcFuncType {
        functional_id: 0,
        spin: 0,
        instance: std::ptr::null_mut(),
    }))
}

/// Frees an allocated functional handle and its resources
///
/// # Safety
/// `p` must be a valid pointer returned by `xc_func_alloc`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_func_free(p: *mut XcFuncType) {
    if !p.is_null() {
        xc_func_end(p);
        let _ = Box::from_raw(p);
    }
}

/// Initializes a functional given its LibXC ID and spin mode
///
/// # Safety
/// `p` must point to valid, allocated `XcFuncType` memory.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_func_init(
    p: *mut XcFuncType,
    functional: c_int,
    spin: c_int,
) -> c_int {
    ffi_guard(-1, || {
        if p.is_null() {
            return -1;
        }

        let spin_mode = match spin {
            XC_UNPOLARIZED => Spin::Unpolarized,
            XC_POLARIZED => Spin::Polarized,
            _ => return -1,
        };

        match create_functional(functional, spin_mode) {
            Some(instance) => {
                let boxed = Box::new(instance);
                (*p).functional_id = functional;
                (*p).spin = spin;
                (*p).instance = Box::into_raw(boxed);
                0
            }
            None => -1,
        }
    })
}

/// Frees resources associated with an initialized functional
///
/// # Safety
/// `p` must point to valid `XcFuncType` memory.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_func_end(p: *mut XcFuncType) {
    if !p.is_null() && !(*p).instance.is_null() {
        let _ = Box::from_raw((*p).instance);
        (*p).instance = std::ptr::null_mut();
    }
}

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
    if p.is_null() || (*p).instance.is_null() || rho.is_null() || zk.is_null() {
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
        if p.is_null() || (*p).instance.is_null() || rho.is_null() {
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
    if p.is_null() || (*p).instance.is_null() || rho.is_null() || zk.is_null() {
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
        if p.is_null() || (*p).instance.is_null() || rho.is_null() {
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
        if p.is_null() || (*p).instance.is_null() || rho.is_null() {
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

/// Returns the LibXC functional number from its name
///
/// # Safety
/// `name` must be a null-terminated C string.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_functional_get_number(name: *const c_char) -> c_int {
    if name.is_null() {
        return -1;
    }
    let c_str = match std::ffi::CStr::from_ptr(name).to_str() {
        Ok(s) => s,
        Err(_) => return -1,
    };
    match crate::catalog_generated::lookup_info_by_name(c_str) {
        Some(info) => info.id,
        None => -1,
    }
}

/// Returns the family and relative number for a given functional ID
///
/// # Safety
/// Pointers must point to valid `c_int` memory.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_family_from_id(
    id: c_int,
    family: *mut c_int,
    number: *mut c_int,
) -> c_int {
    match crate::catalog_generated::lookup_info_by_id(id) {
        Some(info) => {
            if !family.is_null() {
                *family = info.family as c_int;
            }
            if !number.is_null() {
                *number = info.id;
            }
            0
        }
        None => -1,
    }
}

/// Returns exact Hartree-Fock exchange fraction for hybrids (both atomic and mixed)
///
/// # Safety
/// `p` must point to valid initialized functional.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_hyb_exx_coef(p: *const XcFuncType) -> c_double {
    if p.is_null() {
        return 0.0;
    }
    let id = (*p).functional_id;
    crate::hyb_nlc_generated::lookup_hyb_nlc(id).map_or(0.0, |h| h.exx)
}

/// Returns Coulomb-attenuated parameters (omega, alpha, beta) for any functional
///
/// # Safety
/// Pointers must be valid or null.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_hyb_cam_coef(
    p: *const XcFuncType,
    omega: *mut c_double,
    alpha: *mut c_double,
    beta: *mut c_double,
) {
    if p.is_null() {
        return;
    }
    let id = (*p).functional_id;
    if let Some(h) = crate::hyb_nlc_generated::lookup_hyb_nlc(id) {
        if !omega.is_null() { *omega = h.cam_omega; }
        if !alpha.is_null() { *alpha = h.cam_alpha; }
        if !beta.is_null() { *beta = h.cam_beta; }
    } else {
        if !omega.is_null() { *omega = 0.0; }
        if !alpha.is_null() { *alpha = 0.0; }
        if !beta.is_null() { *beta = 0.0; }
    }
}

/// Returns non-local correlation parameters (nlc_b, nlc_C) for any functional
///
/// # Safety
/// Pointers must be valid or null.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_nlc_coef(
    p: *const XcFuncType,
    nlc_b: *mut c_double,
    nlc_c: *mut c_double,
) {
    if p.is_null() {
        return;
    }
    let id = (*p).functional_id;
    if let Some(h) = crate::hyb_nlc_generated::lookup_hyb_nlc(id) {
        if !nlc_b.is_null() { *nlc_b = h.nlc_b; }
        if !nlc_c.is_null() { *nlc_c = h.nlc_c; }
    } else {
        if !nlc_b.is_null() { *nlc_b = 0.0; }
        if !nlc_c.is_null() { *nlc_c = 0.0; }
    }
}

/// Returns the number of auxiliary functions in a mixed functional (0 if atomic)
///
/// # Safety
/// `p` must point to valid initialized functional.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_num_aux_funcs(p: *const XcFuncType) -> c_int {
    if p.is_null() { return 0; }
    let id = (*p).functional_id;
    if let Some(recipe) = crate::mixed_generated::lookup_mixed_recipe(id) {
        recipe.components.len() as c_int
    } else {
        0
    }
}

/// Copies auxiliary functional IDs for a mixed functional into buffer
///
/// # Safety
/// `ids` must point to buffer of size at least `xc_num_aux_funcs`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_aux_func_ids(p: *const XcFuncType, ids: *mut c_int) {
    if p.is_null() || ids.is_null() { return; }
    let id = (*p).functional_id;
    if let Some(recipe) = crate::mixed_generated::lookup_mixed_recipe(id) {
        let slice = slice::from_raw_parts_mut(ids, recipe.components.len());
        for (i, comp) in recipe.components.iter().enumerate() {
            slice[i] = comp.id;
        }
    }
}

/// Copies auxiliary mixing weights into buffer
///
/// # Safety
/// `weights` must point to buffer of size at least `xc_num_aux_funcs`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_aux_func_weights(p: *const XcFuncType, weights: *mut c_double) {
    if p.is_null() || weights.is_null() { return; }
    let id = (*p).functional_id;
    if let Some(recipe) = crate::mixed_generated::lookup_mixed_recipe(id) {
        let slice = slice::from_raw_parts_mut(weights, recipe.components.len());
        for (i, comp) in recipe.components.iter().enumerate() {
            slice[i] = comp.weight;
        }
    }
}

/// Returns the library version (major, minor, micro)
///
/// # Safety
/// Pointers must point to valid `c_int` memory or be null.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_version(
    major: *mut c_int,
    minor: *mut c_int,
    micro: *mut c_int,
) {
    if !major.is_null() {
        *major = 7;
    }
    if !minor.is_null() {
        *minor = 1;
    }
    if !micro.is_null() {
        *micro = 2;
    }
}

/// Returns null-terminated LibXC-compatible version string ("7.1.2").
#[unsafe(no_mangle)]
pub extern "C" fn xc_version_string() -> *const c_char {
    c"7.1.2".as_ptr()
}
