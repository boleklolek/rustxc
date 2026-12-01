//! Perdew-Zunger 1981 LDA correlation functionals:
//! - XC_LDA_C_PZ (ID = 9)
//! - XC_LDA_C_PZ_MOD (ID = 10)
//! - XC_LDA_C_OB_PZ (ID = 11)
//!
//! References:
//! - J. P. Perdew and A. Zunger, Phys. Rev. B 23, 5048 (1981)
//! - G. Ortiz and P. Ballone, Phys. Rev. B 50, 1391 (1994)

use crate::autodiff::Dual;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::lda::{eval_lda_from_rho_zeta, f_zeta_dual, rs_3d_dual};
use crate::traits::{Functional, LdaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[derive(Debug, Clone, Copy)]
struct PzParams {
    gamma: [f64; 2],
    beta1: [f64; 2],
    beta2: [f64; 2],
    a: [f64; 2],
    b: [f64; 2],
    c: [f64; 2],
    d: [f64; 2],
}

const PARAMS_PZ: PzParams = PzParams {
    gamma: [-0.1423, -0.0843],
    beta1: [1.0529, 1.3981],
    beta2: [0.3334, 0.2611],
    a: [0.0311, 0.01555],
    b: [-0.048, -0.0269],
    c: [0.0020, 0.0007],
    d: [-0.0116, -0.0048],
};

const PARAMS_PZ_MOD: PzParams = PzParams {
    gamma: [-0.1423, -0.0843],
    beta1: [1.0529, 1.3981],
    beta2: [0.3334, 0.2611],
    a: [0.0311, 0.01555],
    b: [-0.048, -0.0269],
    c: [0.0020191519406228, 0.00069255121311694],
    d: [-0.0116320663789130, -0.00480126353790614],
};

const PARAMS_PZ_OB: PzParams = PzParams {
    gamma: [-0.103756, -0.065951],
    beta1: [0.56371, 1.11846],
    beta2: [0.27358, 0.18797],
    a: [0.031091, 0.015545],
    b: [-0.046644, -0.025599],
    c: [0.00419, 0.00329],
    d: [-0.00983, -0.00300],
};

#[inline(always)]
fn pz_kernel_dual(r: Dual, p: &PzParams, idx: usize) -> Dual {
    if r.val >= 1.0 {
        Dual::constant(p.gamma[idx]) / (r.sqrt() * p.beta1[idx] + r * p.beta2[idx] + 1.0)
    } else {
        let lnr = r.ln();
        lnr * p.a[idx] + p.b[idx] + r * lnr * p.c[idx] + r * p.d[idx]
    }
}

#[derive(Debug, Clone)]
pub struct PzCorrelation {
    spin: Spin,
    id: i32,
    params: PzParams,
}

impl PzCorrelation {
    pub fn new(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_C_PZ, params: PARAMS_PZ }
    }

    pub fn new_mod(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_C_PZ_MOD, params: PARAMS_PZ_MOD }
    }

    pub fn new_ob(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_C_OB_PZ, params: PARAMS_PZ_OB }
    }
}

impl Functional for PzCorrelation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.id).expect("PZ variant info exists")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl LdaFunctional for PzCorrelation {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, Some(zk), None);
    }

    fn eval_exc_vxc(
        &self,
        np: usize,
        rho: &[f64],
        zk: Option<&mut [f64]>,
        vrho: Option<&mut [f64]>,
    ) {
        let p = &self.params;
        eval_lda_from_rho_zeta(self.spin, np, rho, zk, vrho, |rtot, zeta| {
            let r = rs_3d_dual(rtot);
            let ec0 = pz_kernel_dual(r, p, 0);
            if zeta.val == 0.0 && zeta.der == 0.0 {
                ec0
            } else {
                let ec1 = pz_kernel_dual(r, p, 1);
                ec0 + (ec1 - ec0) * f_zeta_dual(zeta)
            }
        });
    }

    fn eval_fxc(&self, _np: usize, _rho: &[f64], _v2rho2: &mut [f64]) {}
}
