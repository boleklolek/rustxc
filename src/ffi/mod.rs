//! C-compatible FFI ABI layer, providing drop-in compatibility with LibXC (`xc.h`).

#![allow(unsafe_op_in_unsafe_fn)]

mod eval;
mod fxc;
mod kxc;
mod lxc;
mod params;

pub use eval::*;
pub use fxc::*;
pub use kxc::*;
pub use lxc::*;
pub use params::*;

use std::os::raw::{c_char, c_double, c_int};
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::slice;

#[inline(always)]
fn ffi_guard<T>(default: T, f: impl FnOnce() -> T) -> T {
    catch_unwind(AssertUnwindSafe(f)).unwrap_or(default)
}

/// Validates that `np > 0` and `np * max_mult * size_of::<f64>() <= isize::MAX`
/// without integer wraparound, preventing UB in `slice::from_raw_parts(_mut)`.
#[inline(always)]
pub(super) fn checked_f64_len(np: usize, max_mult: usize) -> bool {
    np > 0
        && np
            .checked_mul(max_mult)
            .is_some_and(|n| n <= (isize::MAX as usize) / std::mem::size_of::<f64>())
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
    ffi_guard(std::ptr::null_mut(), || {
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
    })
}

/// Frees an allocated functional handle and its resources
///
/// # Safety
/// `p` must be a valid pointer returned by `xc_func_alloc`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_func_free(p: *mut XcFuncType) {
    ffi_guard((), || {
        if !p.is_null() {
            xc_func_end(p);
            let _ = Box::from_raw(p);
        }
    });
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
    ffi_guard((), || {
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
    });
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
    if !thresh.is_finite() || thresh <= MIN_DENSITY {
        return;
    }
    let ch = spin.channels();
    if !checked_f64_len(np, ch) {
        return;
    }
    let rho_s = slice::from_raw_parts(rho, np * ch);
    for i in 0..np {
        let rtot = match spin {
            Spin::Unpolarized => rho_s[i],
            Spin::Polarized => rho_s[2 * i] + rho_s[2 * i + 1],
        };
        if rtot <= thresh {
            for &(ptr, mult) in bufs {
                if !ptr.is_null() && checked_f64_len(np, mult) {
                    let s = slice::from_raw_parts_mut(ptr, np * mult);
                    s[i * mult..(i + 1) * mult].fill(0.0);
                }
            }
        }
    }
}

/// Returns the LibXC functional number from its name
/// # Safety
/// `name` must be a null-terminated C string.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_functional_get_number(name: *const c_char) -> c_int {
    ffi_guard(-1, || {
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
    })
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

