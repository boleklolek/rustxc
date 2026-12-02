//! Threshold and external parameter C ABI setters/getters.

#![allow(unsafe_op_in_unsafe_fn)]

use std::ffi::CStr;
use std::os::raw::{c_char, c_double, c_int};
use std::ptr;
use std::slice;

use crate::constants::MIN_DENSITY;
use crate::ext_params_generated::lookup_ext_params;
use crate::registry::FunctionalInstance;
use crate::types::Spin;
use super::{ffi_guard, XcFuncInfoType, XcFuncType, XC_POLARIZED, XC_UNPOLARIZED};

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
pub unsafe extern "C" fn xc_func_info_get_number(info: *const XcFuncInfoType) -> c_int {
    if info.is_null() {
        return -1;
    }
    (*info).functional_id
}

/// Returns the LibXC kind constant (`0`=exchange, `1`=correlation, `2`=xc, `3`=kinetic).
///
/// # Safety
/// `info` must point to a valid `XcFuncInfoType`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_func_info_get_kind(info: *const XcFuncInfoType) -> c_int {
    if info.is_null() {
        return -1;
    }
    crate::catalog_generated::lookup_info_by_id((*info).functional_id)
        .map_or(-1, |i| i.kind as c_int)
}

/// Returns the LibXC family bitmask (`1`=LDA, `2`=GGA, `4`=MGGA, `32`=HYB_GGA, `64`=HYB_MGGA, `128`=HYB_LDA).
///
/// # Safety
/// `info` must point to a valid `XcFuncInfoType`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_func_info_get_family(info: *const XcFuncInfoType) -> c_int {
    if info.is_null() {
        return -1;
    }
    crate::catalog_generated::lookup_info_by_id((*info).functional_id)
        .map_or(-1, |i| i.family as c_int)
}

/// Returns LibXC capability flags (`1`=EXC, `2`=VXC, `4`=FXC, `8`=KXC).
///
/// # Safety
/// `info` must point to a valid `XcFuncInfoType`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_func_info_get_flags(info: *const XcFuncInfoType) -> c_int {
    if info.is_null() {
        return 0;
    }
    match crate::catalog_generated::lookup_info_by_id((*info).functional_id) {
        Some(i) => {
            // All 712 functionals support vxc, fxc, kxc, lxc; exc is true unless vxc-only
            let mut f = 2 | 4 | 8 | 16;
            if i.flags.exc {
                f |= 1;
            }
            f
        }
        None => 0,
    }
}

/// Returns total number of available functionals in the catalog (`712`).
#[unsafe(no_mangle)]
pub extern "C" fn xc_number_of_functionals() -> c_int {
    crate::catalog_generated::ALL_FUNCTIONALS.len() as c_int
}

/// Returns the maximum codename length across all functionals.
#[unsafe(no_mangle)]
pub extern "C" fn xc_maximum_name_length() -> c_int {
    crate::catalog_generated::ALL_FUNCTIONALS
        .iter()
        .map(|f| f.codename.len())
        .max()
        .unwrap_or(0) as c_int
}

/// Fills `list` with all available LibXC functional IDs (length >= `xc_number_of_functionals()`).
///
/// # Safety
/// `list` must point to a valid buffer of at least `xc_number_of_functionals()` `c_int` elements.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_available_functional_numbers(list: *mut c_int) {
    ffi_guard((), || {
        if list.is_null() {
            return;
        }
        let all = &crate::catalog_generated::ALL_FUNCTIONALS;
        let out = slice::from_raw_parts_mut(list, all.len());
        for (dst, f) in out.iter_mut().zip(all.iter()) {
            *dst = f.id;
        }
    });
}

/// Returns a newly allocated NUL-terminated LibXC codename (lowercase, without `XC_` prefix)
/// for `number` (or null if unknown). Free the returned string with [`xc_free_name`].
#[unsafe(no_mangle)]
pub extern "C" fn xc_functional_get_name(number: c_int) -> *mut c_char {
    ffi_guard(ptr::null_mut(), || {
        match crate::catalog_generated::lookup_info_by_id(number) {
            Some(info) => {
                let trimmed = info
                    .codename
                    .strip_prefix("XC_")
                    .unwrap_or(info.codename)
                    .to_ascii_lowercase();
                match std::ffi::CString::new(trimmed) {
                    Ok(cs) => cs.into_raw(),
                    Err(_) => ptr::null_mut(),
                }
            }
            None => ptr::null_mut(),
        }
    })
}

/// Frees a string previously returned by [`xc_functional_get_name`].
///
/// # Safety
/// `ptr` must be null or a pointer previously returned by `xc_functional_get_name`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_free_name(ptr: *mut c_char) {
    ffi_guard((), || {
        if !ptr.is_null() {
            let _ = std::ffi::CString::from_raw(ptr);
        }
    });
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
    if !p.is_null() && t_dens.is_finite() && t_dens >= 0.0 {
        (*p).dens_threshold = t_dens.max(MIN_DENSITY);
    }
}

/// Sets the spin polarization threshold for a functional.
///
/// # Safety
/// `p` must point to a valid `XcFuncType`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_func_set_zeta_threshold(p: *mut XcFuncType, t_zeta: c_double) {
    if !p.is_null() && t_zeta.is_finite() && t_zeta >= 0.0 {
        (*p).zeta_threshold = t_zeta;
    }
}

/// Sets the reduced gradient threshold for a functional.
///
/// # Safety
/// `p` must point to a valid `XcFuncType`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_func_set_sigma_threshold(p: *mut XcFuncType, t_sigma: c_double) {
    if !p.is_null() && t_sigma.is_finite() && t_sigma >= 0.0 {
        (*p).sigma_threshold = t_sigma;
    }
}

/// Sets the kinetic energy density threshold for a functional.
///
/// # Safety
/// `p` must point to a valid `XcFuncType`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xc_func_set_tau_threshold(p: *mut XcFuncType, t_tau: c_double) {
    if !p.is_null() && t_tau.is_finite() && t_tau >= 0.0 {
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
        ids::XC_GGA_C_PBE
        | ids::XC_GGA_C_PBE_SOL
        | ids::XC_GGA_C_PBE_MOL
        | ids::XC_GGA_C_APBE
        | ids::XC_GGA_C_XPBE
            if pars.len() >= 2 =>
        {
            Some(FunctionalInstance::Gga(Box::new(
                PbeCorrelation::with_full_params(
                    id,
                    spin,
                    pars[0],
                    pars[1],
                    *pars.get(2).unwrap_or(&1.0),
                    *pars.get(3).unwrap_or(&1.0),
                ),
            )))
        }
        ids::XC_GGA_C_LYP if pars.len() >= 4 => Some(FunctionalInstance::Gga(Box::new(
            LypCorrelation::with_params(spin, pars[0], pars[1], pars[2], pars[3]),
        ))),
        ids::XC_GGA_X_WPBEH if !pars.is_empty() => {
            (*p).cam_omega = pars[0];
            Some(FunctionalInstance::Gga(Box::new(WpbehExchange::with_omega(
                spin, pars[0],
            ))))
        }
        ids::XC_HYB_GGA_XC_B3LYP | ids::XC_HYB_GGA_XC_B3LYP5 if pars.len() >= 3 => {
            let (a0, ax, ac) = (pars[0], pars[1], pars[2]);
            (*p).exx_coef = a0;
            (*p).cam_alpha = a0;
            let info = lookup_info_by_id(id).cloned().expect("B3LYP info");
            let vwn = if id == ids::XC_HYB_GGA_XC_B3LYP5 {
                VwnCorrelation::new(spin)
            } else {
                VwnCorrelation::new_rpa(spin)
            };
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
                    (1.0 - ac, FunctionalInstance::Lda(Box::new(vwn))),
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
        ids::XC_HYB_GGA_XC_HSE06 | ids::XC_HYB_GGA_XC_HSE03 if pars.len() >= 2 => {
            let (beta, omega) = (pars[0], pars[1]);
            (*p).cam_omega = omega;
            (*p).cam_beta = beta;
            let info = lookup_info_by_id(id).cloned().expect("HSE info");
            Some(FunctionalInstance::Gga(Box::new(MixedFunctional::new(
                info,
                spin,
                omega,
                0.0,
                beta,
                0.0,
                0.0,
                vec![
                    (1.0, FunctionalInstance::Gga(Box::new(PbeExchange::new(spin)))),
                    (-beta, FunctionalInstance::Gga(Box::new(WpbehExchange::with_omega(spin, omega)))),
                    (1.0, FunctionalInstance::Gga(Box::new(PbeCorrelation::new(spin)))),
                ],
            ))))
        }
        _ => {
            // Generic hybrid/CAM coefficient sync for any functional whose ext_params
            // include standard LibXC names (_alpha, _beta, _omega, _a0)
            let specs = lookup_ext_params(id);
            for (spec, &val) in specs.iter().zip(pars.iter()) {
                match spec.name.to_bytes() {
                    b"_a0" | b"_alpha" => {
                        (*p).exx_coef = val;
                        (*p).cam_alpha = val;
                    }
                    b"_beta" => {
                        (*p).cam_beta = val;
                    }
                    b"_omega" => {
                        (*p).cam_omega = val;
                    }
                    _ => {}
                }
            }
            None
        }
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
        if !src.iter().all(|v| v.is_finite()) {
            return;
        }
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
        if p.is_null() || (*p).ext_params.is_null() || name.is_null() || !par.is_finite() {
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
