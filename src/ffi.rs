//! C-compatible FFI ABI layer, providing drop-in compatibility with LibXC (`xc.h`).

#![allow(unsafe_op_in_unsafe_fn)]

use std::ffi::CStr;
use std::os::raw::{c_char, c_double, c_int};
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::ptr;
use std::slice;

#[inline(always)]
fn ffi_guard<T>(default: T, f: impl FnOnce() -> T) -> T {
    catch_unwind(AssertUnwindSafe(f)).unwrap_or(default)
}

use crate::constants::MIN_DENSITY;
use crate::ext_params_generated::lookup_ext_params;
use crate::registry::{create_functional, FunctionalInstance};
use crate::types::Spin;

/// Lightweight functional metadata handle compatible with LibXC's `xc_func_info_type`
#[repr(C)]
pub struct XcFuncInfoType {
    pub functional_id: c_int,
}

/// Opaque wrapper structure compatible with LibXC's `xc_func_type` pointer handles
#[repr(C)]
pub struct XcFuncType {
    pub functional_id: c_int,
    pub spin: c_int,
    pub instance: *mut FunctionalInstance,
    pub info: XcFuncInfoType,
    pub dens_threshold: c_double,
    pub zeta_threshold: c_double,
    pub sigma_threshold: c_double,
    pub tau_threshold: c_double,
    pub enforce_fhc: c_int,
    pub cam_omega: c_double,
    pub cam_alpha: c_double,
    pub cam_beta: c_double,
    pub exx_coef: c_double,
    pub ext_params: *mut Vec<f64>,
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
        info: XcFuncInfoType { functional_id: 0 },
        dens_threshold: MIN_DENSITY,
        zeta_threshold: 0.0,
        sigma_threshold: 0.0,
        tau_threshold: 0.0,
        enforce_fhc: 1,
        cam_omega: 0.0,
        cam_alpha: 0.0,
        cam_beta: 0.0,
        exx_coef: 0.0,
        ext_params: std::ptr::null_mut(),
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
                (*p).info.functional_id = functional;
                (*p).dens_threshold = MIN_DENSITY;
                (*p).zeta_threshold = 0.0;
                (*p).sigma_threshold = 0.0;
                (*p).tau_threshold = 0.0;
                (*p).enforce_fhc = 1;
                if let Some(h) = crate::hyb_nlc_generated::lookup_hyb_nlc(functional) {
                    (*p).cam_omega = h.cam_omega;
                    (*p).cam_alpha = h.cam_alpha;
                    (*p).cam_beta = h.cam_beta;
                    (*p).exx_coef = h.exx;
                } else {
                    (*p).cam_omega = 0.0;
                    (*p).cam_alpha = 0.0;
                    (*p).cam_beta = 0.0;
                    (*p).exx_coef = 0.0;
                }
                let specs = lookup_ext_params(functional);
                let defaults: Vec<f64> = specs.iter().map(|s| s.default_value).collect();
                (*p).ext_params = Box::into_raw(Box::new(defaults));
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
    if !p.is_null() {
        if !(*p).instance.is_null() {
            let _ = Box::from_raw((*p).instance);
            (*p).instance = std::ptr::null_mut();
        }
        if !(*p).ext_params.is_null() {
            let _ = Box::from_raw((*p).ext_params);
            (*p).ext_params = std::ptr::null_mut();
        }
    }
}

/// Zeroes outputs at grid points where total density $\rho \le \text{dens\_threshold}$.
#[inline(always)]
unsafe fn mask_below_dens_threshold(
    p: *const XcFuncType,
    np: usize,
    rho: *const c_double,
    spin: Spin,
    bufs: &[(*mut c_double, usize)],
) {
    let thresh = (*p).dens_threshold;
    if thresh <= MIN_DENSITY {
        return;
    }
    let ch = spin.channels();
    let rho_s = slice::from_raw_parts(rho, np * ch);
    for i in 0..np {
        let rtot = match spin {
            Spin::Unpolarized => rho_s[i],
            Spin::Polarized => rho_s[2 * i] + rho_s[2 * i + 1],
        };
        if rtot <= thresh {
            for &(ptr, mult) in bufs {
                if !ptr.is_null() {
                    let s = slice::from_raw_parts_mut(ptr, np * mult);
                    s[i * mult..(i + 1) * mult].fill(0.0);
                }
            }
        }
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
    let spin = match instance {
        FunctionalInstance::Lda(f) => f.spin(),
        FunctionalInstance::Gga(f) => f.spin(),
        FunctionalInstance::Mgga(f) => f.spin(),
    };
    mask_below_dens_threshold(p, np, rho, spin, &[(zk, 1)]);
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
    let spin = match instance {
        FunctionalInstance::Lda(f) => f.spin(),
        FunctionalInstance::Gga(f) => f.spin(),
        FunctionalInstance::Mgga(f) => f.spin(),
    };
    mask_below_dens_threshold(p, np, rho, spin, &[(zk, 1)]);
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
    (*p).exx_coef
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
    if !omega.is_null() { *omega = (*p).cam_omega; }
    if !alpha.is_null() { *alpha = (*p).cam_alpha; }
    if !beta.is_null() { *beta = (*p).cam_beta; }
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
        if p.is_null() || (*p).instance.is_null() || rho.is_null() || v2rho2.is_null() {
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
        if p.is_null() || (*p).instance.is_null() || rho.is_null() || sigma.is_null() {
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
        if p.is_null() || (*p).instance.is_null() || rho.is_null() || sigma.is_null() || tau.is_null() {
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

// ---------------------------------------------------------------------------
// Threshold & External Parameter Setters / Getters (LibXC 7.1.2 C ABI)
// ---------------------------------------------------------------------------

/// Returns a pointer to the functional's `XcFuncInfoType` metadata handle.
///
/// # Safety
/// `p` must point to a valid `XcFuncType`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_func_get_info(p: *const XcFuncType) -> *const XcFuncInfoType {
    if p.is_null() {
        return ptr::null();
    }
    &(*p).info as *const XcFuncInfoType
}

/// Returns the number of external parameters for the functional described by `info`.
///
/// # Safety
/// `info` must point to a valid `XcFuncInfoType`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_func_info_get_n_ext_params(info: *const XcFuncInfoType) -> c_int {
    if info.is_null() {
        return 0;
    }
    lookup_ext_params((*info).functional_id).len() as c_int
}

/// Returns the NUL-terminated name of external parameter `number` (or null if out of range).
///
/// # Safety
/// `info` must point to a valid `XcFuncInfoType`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_func_info_get_ext_params_name(
    info: *const XcFuncInfoType,
    number: c_int,
) -> *const c_char {
    if info.is_null() || number < 0 {
        return ptr::null();
    }
    let specs = lookup_ext_params((*info).functional_id);
    specs
        .get(number as usize)
        .map_or(ptr::null(), |s| s.name.as_ptr())
}

/// Returns the default value of external parameter `number` (or `0.0` if out of range).
///
/// # Safety
/// `info` must point to a valid `XcFuncInfoType`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_func_info_get_ext_params_default_value(
    info: *const XcFuncInfoType,
    number: c_int,
) -> c_double {
    if info.is_null() || number < 0 {
        return 0.0;
    }
    let specs = lookup_ext_params((*info).functional_id);
    specs
        .get(number as usize)
        .map_or(0.0, |s| s.default_value)
}

/// Sets the density screening threshold for a functional (`rho <= t_dens` -> 0).
///
/// # Safety
/// `p` must point to a valid `XcFuncType`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_func_set_dens_threshold(p: *mut XcFuncType, t_dens: c_double) {
    if !p.is_null() && t_dens >= 0.0 {
        (*p).dens_threshold = t_dens.max(MIN_DENSITY);
    }
}

/// Sets the spin polarization threshold for a functional.
///
/// # Safety
/// `p` must point to a valid `XcFuncType`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_func_set_zeta_threshold(p: *mut XcFuncType, t_zeta: c_double) {
    if !p.is_null() && t_zeta >= 0.0 {
        (*p).zeta_threshold = t_zeta;
    }
}

/// Sets the reduced gradient threshold for a functional.
///
/// # Safety
/// `p` must point to a valid `XcFuncType`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_func_set_sigma_threshold(p: *mut XcFuncType, t_sigma: c_double) {
    if !p.is_null() && t_sigma >= 0.0 {
        (*p).sigma_threshold = t_sigma;
    }
}

/// Sets the kinetic energy density threshold for a functional.
///
/// # Safety
/// `p` must point to a valid `XcFuncType`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_func_set_tau_threshold(p: *mut XcFuncType, t_tau: c_double) {
    if !p.is_null() && t_tau >= 0.0 {
        (*p).tau_threshold = t_tau;
    }
}

/// Toggles Fermi-hole curvature enforcement.
///
/// # Safety
/// `p` must point to a valid `XcFuncType`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_func_set_fhc_enforcement(p: *mut XcFuncType, on: c_int) {
    if !p.is_null() {
        (*p).enforce_fhc = if on != 0 { 1 } else { 0 };
    }
}

/// Rebuilds the underlying `FunctionalInstance` and hybrid coefficients for
/// functionals whose parameters are dynamically tunable at runtime.
unsafe fn rebuild_with_ext_params(p: *mut XcFuncType) {
    let id = (*p).functional_id;
    let spin = match (*p).spin {
        XC_UNPOLARIZED => Spin::Unpolarized,
        XC_POLARIZED => Spin::Polarized,
        _ => return,
    };
    if (*p).ext_params.is_null() {
        return;
    }
    let pars = &*(*p).ext_params;
    use crate::catalog_generated::{ids, lookup_info_by_id};
    use crate::gga::{Becke88Exchange, LypCorrelation, PbeCorrelation, PbeExchange, WpbehExchange};
    use crate::lda::{SlaterExchange, VwnCorrelation};
    use crate::mixed::MixedFunctional;

    let rebuilt: Option<FunctionalInstance> = match id {
        ids::XC_LDA_C_XALPHA if !pars.is_empty() => Some(FunctionalInstance::Lda(Box::new(
            SlaterExchange::with_alpha(spin, pars[0]),
        ))),
        ids::XC_GGA_X_PBE
        | ids::XC_GGA_X_PBE_R
        | ids::XC_GGA_X_PBE_SOL
        | ids::XC_GGA_X_PBE_MOL
        | ids::XC_GGA_X_APBE
            if pars.len() >= 2 =>
        {
            Some(FunctionalInstance::Gga(Box::new(
                PbeExchange::with_id_params(id, spin, pars[0], pars[1]),
            )))
        }
        ids::XC_GGA_X_B88 if pars.len() >= 2 => Some(FunctionalInstance::Gga(Box::new(
            Becke88Exchange::with_id_params(id, spin, pars[0], pars[1]),
        ))),
        ids::XC_GGA_C_PBE if pars.len() >= 2 => Some(FunctionalInstance::Gga(Box::new(
            PbeCorrelation::with_full_params(
                id,
                spin,
                pars[0],
                pars[1],
                *pars.get(2).unwrap_or(&1.0),
                *pars.get(3).unwrap_or(&1.0),
            ),
        ))),
        ids::XC_GGA_C_LYP if pars.len() >= 4 => Some(FunctionalInstance::Gga(Box::new(
            LypCorrelation::with_params(spin, pars[0], pars[1], pars[2], pars[3]),
        ))),
        ids::XC_GGA_X_WPBEH if !pars.is_empty() => {
            (*p).cam_omega = pars[0];
            Some(FunctionalInstance::Gga(Box::new(WpbehExchange::with_omega(
                spin, pars[0],
            ))))
        }
        ids::XC_HYB_GGA_XC_B3LYP if pars.len() >= 3 => {
            let (a0, ax, ac) = (pars[0], pars[1], pars[2]);
            (*p).exx_coef = a0;
            (*p).cam_alpha = a0;
            let info = lookup_info_by_id(id).cloned().expect("B3LYP info");
            Some(FunctionalInstance::Gga(Box::new(MixedFunctional::new(
                info,
                spin,
                0.0,
                a0,
                0.0,
                0.0,
                0.0,
                vec![
                    (1.0 - a0 - ax, FunctionalInstance::Lda(Box::new(SlaterExchange::new(spin)))),
                    (ax, FunctionalInstance::Gga(Box::new(Becke88Exchange::new(spin)))),
                    (1.0 - ac, FunctionalInstance::Lda(Box::new(VwnCorrelation::new_rpa(spin)))),
                    (ac, FunctionalInstance::Gga(Box::new(LypCorrelation::new(spin)))),
                ],
            ))))
        }
        ids::XC_HYB_GGA_XC_PBEH if !pars.is_empty() => {
            let a0 = pars[0];
            (*p).exx_coef = a0;
            (*p).cam_alpha = a0;
            let info = lookup_info_by_id(id).cloned().expect("PBEH info");
            Some(FunctionalInstance::Gga(Box::new(MixedFunctional::new(
                info,
                spin,
                0.0,
                a0,
                0.0,
                0.0,
                0.0,
                vec![
                    (1.0 - a0, FunctionalInstance::Gga(Box::new(PbeExchange::new(spin)))),
                    (1.0, FunctionalInstance::Gga(Box::new(PbeCorrelation::new(spin)))),
                ],
            ))))
        }
        _ => None,
    };

    if let Some(new_inst) = rebuilt {
        if !(*p).instance.is_null() {
            let _ = Box::from_raw((*p).instance);
        }
        (*p).instance = Box::into_raw(Box::new(new_inst));
    }
}

/// Sets all external parameters of a functional from `ext_params`.
///
/// # Safety
/// `p` must be initialized and `ext_params` must point to at least `n_ext_params` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_func_set_ext_params(
    p: *mut XcFuncType,
    ext_params: *const c_double,
) {
    ffi_guard((), || {
        if p.is_null() || (*p).ext_params.is_null() || ext_params.is_null() {
            return;
        }
        let dst = &mut *(*p).ext_params;
        if dst.is_empty() {
            return;
        }
        let src = slice::from_raw_parts(ext_params, dst.len());
        dst.copy_from_slice(src);
        rebuild_with_ext_params(p);
    });
}

/// Copies the current external parameters of a functional into `ext_params`.
///
/// # Safety
/// `p` must be initialized and `ext_params` must point to at least `n_ext_params` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_func_get_ext_params(
    p: *const XcFuncType,
    ext_params: *mut c_double,
) {
    ffi_guard((), || {
        if p.is_null() || (*p).ext_params.is_null() || ext_params.is_null() {
            return;
        }
        let src = &*(*p).ext_params;
        if src.is_empty() {
            return;
        }
        let dst = slice::from_raw_parts_mut(ext_params, src.len());
        dst.copy_from_slice(src);
    });
}

/// Sets a single external parameter by name.
///
/// # Safety
/// `p` must be initialized and `name` must be a valid NUL-terminated C string.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_func_set_ext_params_name(
    p: *mut XcFuncType,
    name: *const c_char,
    par: c_double,
) {
    ffi_guard((), || {
        if p.is_null() || (*p).ext_params.is_null() || name.is_null() {
            return;
        }
        let target = CStr::from_ptr(name);
        let specs = lookup_ext_params((*p).functional_id);
        if let Some(idx) = specs.iter().position(|s| s.name == target) {
            let dst = &mut *(*p).ext_params;
            if idx < dst.len() {
                dst[idx] = par;
                rebuild_with_ext_params(p);
            }
        }
    });
}

/// Returns the current value of an external parameter by name (or `0.0` if not found).
///
/// # Safety
/// `p` must be initialized and `name` must be a valid NUL-terminated C string.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_func_get_ext_params_name(
    p: *const XcFuncType,
    name: *const c_char,
) -> c_double {
    ffi_guard(0.0, || {
        if p.is_null() || (*p).ext_params.is_null() || name.is_null() {
            return 0.0;
        }
        let target = CStr::from_ptr(name);
        let specs = lookup_ext_params((*p).functional_id);
        if let Some(idx) = specs.iter().position(|s| s.name == target) {
            let src = &*(*p).ext_params;
            return *src.get(idx).unwrap_or(&0.0);
        }
        0.0
    })
}

/// Returns the current value of external parameter `number` (or `0.0` if out of range).
///
/// # Safety
/// `p` must be initialized.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_func_get_ext_params_value(
    p: *const XcFuncType,
    number: c_int,
) -> c_double {
    ffi_guard(0.0, || {
        if p.is_null() || (*p).ext_params.is_null() || number < 0 {
            return 0.0;
        }
        let src = &*(*p).ext_params;
        *src.get(number as usize).unwrap_or(&0.0)
    })
}
