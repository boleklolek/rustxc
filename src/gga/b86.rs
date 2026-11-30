//! Becke 86 exchange functional (XC_GGA_X_B86, ID = 103; XC_GGA_X_B86_MGC, ID = 105; XC_GGA_X_B86_R, ID = 41; XC_GGA_X_OPTB86B_VDW, ID = 171)
//!
//! References:
//! - A. D. Becke, J. Chem. Phys. 84, 4524 (1986)
//! - A. D. Becke, J. Chem. Phys. 85, 7184 (1986)

use crate::autodiff::Dual;
use crate::catalog_generated::lookup_info_by_id;
use crate::constants::{CX_SLATER, MIN_DENSITY};
use crate::traits::{Functional, GgaFunctional};
use crate::types::{FunctionalInfo, Spin};

const X_FACTOR_C: f64 = 0.9305257363491000250020102180716672510262;
const X2S: f64 = 0.1282782438530421943003109254455883701296;
const MU_GE: f64 = 10.0 / 81.0;

#[derive(Debug, Clone)]
pub struct B86Exchange {
    spin: Spin,
    id: i32,
    pub beta: f64,
    pub gamma: f64,
    pub omega: f64,
}

impl B86Exchange {
    pub fn new(spin: Spin) -> Self {
        Self {
            spin,
            id: 103,
            beta: 0.0036 / X_FACTOR_C,
            gamma: 0.004,
            omega: 1.0,
        }
    }

    pub fn new_mgc(spin: Spin) -> Self {
        Self {
            spin,
            id: 105,
            beta: 0.00375 / X_FACTOR_C,
            gamma: 0.007,
            omega: 4.0 / 5.0,
        }
    }

    pub fn new_b86_r(spin: Spin) -> Self {
        let beta = MU_GE * X2S * X2S;
        Self {
            spin,
            id: 41,
            beta,
            gamma: beta / 0.7114,
            omega: 4.0 / 5.0,
        }
    }

    pub fn new_optb86b(spin: Spin) -> Self {
        let beta = MU_GE * X2S * X2S;
        Self {
            spin,
            id: 171,
            beta,
            gamma: beta,
            omega: 4.0 / 5.0,
        }
    }

    pub fn with_params(spin: Spin, id: i32, beta: f64, gamma: f64, omega: f64) -> Self {
        Self {
            spin,
            id,
            beta,
            gamma,
            omega,
        }
    }

    #[inline(always)]
    fn fx_dual(&self, x: Dual) -> Dual {
        let x2 = x * x;
        let denom = (x2 * self.gamma + 1.0).powf(self.omega);
        x2 * self.beta / denom + 1.0
    }

    #[inline(always)]
    fn eval_channel_dual(&self, rho_s: Dual, sigma_s: Dual) -> Dual {
        if rho_s.val <= MIN_DENSITY {
            return Dual::constant(0.0);
        }

        let x = sigma_s.sqrt() / rho_s.powf(4.0 / 3.0);
        let fx = self.fx_dual(x);
        let ex_lda = rho_s.powf(4.0 / 3.0) * (-CX_SLATER * 2.0f64.cbrt());
        ex_lda * fx
    }
}

impl Functional for B86Exchange {
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.id).expect("B86 functional info must exist")
    }

    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for B86Exchange {
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]) {
        match self.spin {
            Spin::Unpolarized => {
                let cbrt2 = 2.0f64.cbrt();
                for i in 0..np {
                    let r = rho[i];
                    if r <= MIN_DENSITY {
                        zk[i] = 0.0;
                        continue;
                    }
                    let s = sigma[i];
                    let xs = cbrt2 * s.sqrt() / r.powf(4.0 / 3.0);
                    let xs2 = xs * xs;
                    let fx = 1.0 + self.beta * xs2 / (1.0 + self.gamma * xs2).powf(self.omega);
                    zk[i] = -CX_SLATER * r.cbrt() * fx;
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let r_tot = ra + rb;
                    if r_tot <= MIN_DENSITY {
                        zk[i] = 0.0;
                        continue;
                    }
                    let sa = sigma[3 * i];
                    let sb = sigma[3 * i + 2];

                    let ea = self.eval_channel_dual(Dual::constant(ra), Dual::constant(sa)).val;
                    let eb = self.eval_channel_dual(Dual::constant(rb), Dual::constant(sb)).val;
                    zk[i] = (ea + eb) / r_tot;
                }
            }
        }
    }

    fn eval_exc_vxc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        mut zk: Option<&mut [f64]>,
        mut vrho: Option<&mut [f64]>,
        mut vsigma: Option<&mut [f64]>,
    ) {
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    if r <= MIN_DENSITY {
                        if let Some(ref mut z) = zk { z[i] = 0.0; }
                        if let Some(ref mut vr) = vrho { vr[i] = 0.0; }
                        if let Some(ref mut vs) = vsigma { vs[i] = 0.0; }
                        continue;
                    }
                    let s = sigma[i];

                    let r_s = 0.5 * r;
                    let s_s = 0.25 * s;

                    let ea = self.eval_channel_dual(Dual::constant(r_s), Dual::constant(s_s)).val;
                    if let Some(ref mut z) = zk {
                        z[i] = (2.0 * ea) / r;
                    }
                    if let Some(ref mut vr) = vrho {
                        let e_r = self.eval_channel_dual(Dual::var(r_s), Dual::constant(s_s));
                        vr[i] = e_r.der;
                    }
                    if let Some(ref mut vs) = vsigma {
                        let e_s = self.eval_channel_dual(Dual::constant(r_s), Dual::var(s_s));
                        vs[i] = 0.5 * e_s.der;
                    }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let r_tot = ra + rb;
                    if r_tot <= MIN_DENSITY {
                        if let Some(ref mut z) = zk { z[i] = 0.0; }
                        if let Some(ref mut vr) = vrho {
                            vr[2 * i] = 0.0;
                            vr[2 * i + 1] = 0.0;
                        }
                        if let Some(ref mut vs) = vsigma {
                            vs[3 * i] = 0.0;
                            vs[3 * i + 1] = 0.0;
                            vs[3 * i + 2] = 0.0;
                        }
                        continue;
                    }
                    let sa = sigma[3 * i];
                    let sb = sigma[3 * i + 2];

                    let ea = self.eval_channel_dual(Dual::constant(ra), Dual::constant(sa)).val;
                    let eb = self.eval_channel_dual(Dual::constant(rb), Dual::constant(sb)).val;

                    if let Some(ref mut z) = zk {
                        z[i] = (ea + eb) / r_tot;
                    }
                    if let Some(ref mut vr) = vrho {
                        let d_ea_dra = self.eval_channel_dual(Dual::var(ra), Dual::constant(sa)).der;
                        let d_eb_drb = self.eval_channel_dual(Dual::var(rb), Dual::constant(sb)).der;
                        vr[2 * i] = d_ea_dra;
                        vr[2 * i + 1] = d_eb_drb;
                    }
                    if let Some(ref mut vs) = vsigma {
                        let d_ea_dsa = self.eval_channel_dual(Dual::constant(ra), Dual::var(sa)).der;
                        let d_eb_dsb = self.eval_channel_dual(Dual::constant(rb), Dual::var(sb)).der;
                        vs[3 * i] = d_ea_dsa;
                        vs[3 * i + 1] = 0.0;
                        vs[3 * i + 2] = d_eb_dsb;
                    }
                }
            }
        }
    }

    fn eval_fxc(
        &self,
        _np: usize,
        _rho: &[f64],
        _sigma: &[f64],
        _v2rho2: Option<&mut [f64]>,
        _v2rhosigma: Option<&mut [f64]>,
        _v2sigma2: Option<&mut [f64]>,
    ) {
    }
}
