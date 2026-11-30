//! Perdew & Wang 86 exchange functional (XC_GGA_X_PW86, ID = 108; XC_GGA_X_RPW86, ID = 144)
//!
//! References:
//! - J. P. Perdew and Y. Wang, Phys. Rev. B 33, 8800 (1986)
//! - E. D. Murray, K. Lee, and D. C. Langreth, J. Chem. Theory Comput. 5, 2754 (2009)

use crate::autodiff::Dual;
use crate::catalog_generated::lookup_info_by_id;
use crate::constants::{CX_SLATER, MIN_DENSITY};
use crate::traits::{Functional, GgaFunctional};
use crate::types::{FunctionalInfo, Spin};

const X2S: f64 = 0.1282782438530421943003109254455883701296;

#[derive(Debug, Clone)]
pub struct Pw86Exchange {
    spin: Spin,
    id: i32,
    pub a: f64,
    pub b: f64,
    pub c: f64,
}

impl Pw86Exchange {
    pub fn new(spin: Spin) -> Self {
        Self {
            spin,
            id: 108,
            a: 1.296,
            b: 14.0,
            c: 0.2,
        }
    }

    pub fn new_rpw86(spin: Spin) -> Self {
        Self {
            spin,
            id: 144,
            a: 15.0 * 0.1234,
            b: 17.33,
            c: 0.163,
        }
    }

    pub fn with_params(spin: Spin, id: i32, a: f64, b: f64, c: f64) -> Self {
        Self { spin, id, a, b, c }
    }

    #[inline(always)]
    fn fx_dual(&self, s: Dual) -> Dual {
        let s2 = s * s;
        let s4 = s2 * s2;
        let s6 = s4 * s2;
        (s2 * self.a + s4 * self.b + s6 * self.c + 1.0).powf(1.0 / 15.0)
    }

    #[inline(always)]
    fn eval_channel_dual(&self, rho_s: Dual, sigma_s: Dual) -> Dual {
        if rho_s.val <= MIN_DENSITY {
            return Dual::constant(0.0);
        }

        let x = sigma_s.sqrt() / rho_s.powf(4.0 / 3.0);
        let s = x * X2S;
        let fx = self.fx_dual(s);
        let ex_lda = rho_s.powf(4.0 / 3.0) * (-CX_SLATER * 2.0f64.cbrt());
        ex_lda * fx
    }
}

impl Functional for Pw86Exchange {
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.id).expect("PW86 functional info must exist")
    }

    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for Pw86Exchange {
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
                    let s_red = X2S * xs;
                    let s2 = s_red * s_red;
                    let s4 = s2 * s2;
                    let s6 = s4 * s2;
                    let fx = (1.0 + self.a * s2 + self.b * s4 + self.c * s6).powf(1.0 / 15.0);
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
