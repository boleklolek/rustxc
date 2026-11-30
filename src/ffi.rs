//! C-compatible FFI ABI layer, providing drop-in compatibility with LibXC (`xc.h`).

#![allow(unsafe_op_in_unsafe_fn)]

use std::os::raw::{c_double, c_int};
use std::slice;

use crate::registry::{create_functional, FunctionalInstance};
use crate::types::Spin;

/// Opaque wrapper structure compatible with LibXC's `xc_func_type`
#[repr(C)]
pub struct XcFuncType {
    pub functional_id: c_int,
    pub spin: c_int,
    pub instance: *mut FunctionalInstance,
}

pub const XC_UNPOLARIZED: c_int = 1;
pub const XC_POLARIZED: c_int = 2;

/// Initializes a functional given its LibXC ID and spin mode
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_func_init(
    p: *mut XcFuncType,
    functional: c_int,
    spin: c_int,
) -> c_int {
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
}

/// Frees resources associated with an initialized functional
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_func_end(p: *mut XcFuncType) {
    if !p.is_null() && !(*p).instance.is_null() {
        let _ = Box::from_raw((*p).instance);
        (*p).instance = std::ptr::null_mut();
    }
}

/// Evaluates LDA energy density $\epsilon$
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
    if let FunctionalInstance::Lda(func) = instance {
        let channels = func.spin().channels();
        let rho_slice = slice::from_raw_parts(rho, np * channels);
        let zk_slice = slice::from_raw_parts_mut(zk, np);
        func.eval_exc(np, rho_slice, zk_slice);
    }
}

/// Evaluates LDA energy density and potential
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_lda_exc_vxc(
    p: *const XcFuncType,
    np: usize,
    rho: *const c_double,
    zk: *mut c_double,
    vrho: *mut c_double,
) {
    if p.is_null() || (*p).instance.is_null() || rho.is_null() {
        return;
    }

    let instance = &*(*p).instance;
    if let FunctionalInstance::Lda(func) = instance {
        let channels = func.spin().channels();
        let rho_slice = slice::from_raw_parts(rho, np * channels);
        let zk_slice = if !zk.is_null() { Some(slice::from_raw_parts_mut(zk, np)) } else { None };
        let vrho_slice = if !vrho.is_null() { Some(slice::from_raw_parts_mut(vrho, np * channels)) } else { None };
        func.eval_exc_vxc(np, rho_slice, zk_slice, vrho_slice);
    }
}

/// Evaluates GGA energy density $\epsilon$
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_gga_exc(
    p: *const XcFuncType,
    np: usize,
    rho: *const c_double,
    sigma: *const c_double,
    zk: *mut c_double,
) {
    if p.is_null() || (*p).instance.is_null() || rho.is_null() || sigma.is_null() || zk.is_null() {
        return;
    }

    let instance = &*(*p).instance;
    if let FunctionalInstance::Gga(func) = instance {
        let channels = func.spin().channels();
        let s_channels = func.spin().sigma_channels();
        let rho_slice = slice::from_raw_parts(rho, np * channels);
        let sigma_slice = slice::from_raw_parts(sigma, np * s_channels);
        let zk_slice = slice::from_raw_parts_mut(zk, np);
        func.eval_exc(np, rho_slice, sigma_slice, zk_slice);
    }
}

/// Evaluates GGA energy density and potentials $v_\rho, v_\sigma$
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
    if p.is_null() || (*p).instance.is_null() || rho.is_null() || sigma.is_null() {
        return;
    }

    let instance = &*(*p).instance;
    if let FunctionalInstance::Gga(func) = instance {
        let channels = func.spin().channels();
        let s_channels = func.spin().sigma_channels();
        let rho_slice = slice::from_raw_parts(rho, np * channels);
        let sigma_slice = slice::from_raw_parts(sigma, np * s_channels);
        let zk_slice = if !zk.is_null() { Some(slice::from_raw_parts_mut(zk, np)) } else { None };
        let vrho_slice = if !vrho.is_null() { Some(slice::from_raw_parts_mut(vrho, np * channels)) } else { None };
        let vsigma_slice = if !vsigma.is_null() { Some(slice::from_raw_parts_mut(vsigma, np * s_channels)) } else { None };

        func.eval_exc_vxc(np, rho_slice, sigma_slice, zk_slice, vrho_slice, vsigma_slice);
    }
}

/// Evaluates meta-GGA energy density and potentials $v_\rho, v_\sigma, v_\tau$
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
    if p.is_null() || (*p).instance.is_null() || rho.is_null() || sigma.is_null() || tau.is_null() {
        return;
    }

    let instance = &*(*p).instance;
    if let FunctionalInstance::Mgga(func) = instance {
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
}
