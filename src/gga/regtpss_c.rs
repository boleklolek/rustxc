//! Tao, Perdew, Staroverov & Scuseria regularized GGA correlation functional (XC_GGA_C_REGTPSS, ID = 83)
//!
//! References:
//! - J. P. Perdew et al., Phys. Rev. Lett. 100, 136406 (2008)
//! - J. P. Perdew et al., Phys. Rev. Lett. 103, 026403 (2009)

use std::f64::consts::PI;

use crate::autodiff::DualVec;
use crate::catalog_generated::lookup_info_by_id;
use crate::constants::{MIN_DENSITY, MIN_GRADIENT};
use crate::lda::pw92::PARAMS_PW_MOD;
use crate::mgga::common::{g_pw92_dv, mphi_dv, pw92_mod_dv, rs_3d_dv};
use crate::traits::{Functional, GgaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[derive(Debug, Clone)]
pub struct RegtpssCorrelation {
    spin: Spin,
    beta_a: f64,
    beta_b: f64,
    beta_c: f64,
    gamma: f64,
}

impl RegtpssCorrelation {
    pub fn new(spin: Spin) -> Self {
        let gamma = (1.0 - 2.0_f64.ln()) / (PI * PI);
        Self {
            spin,
            beta_a: 0.06672455060314922,
            beta_b: 0.1,
            beta_c: 0.1778,
            gamma,
        }
    }

    #[inline(always)]
    fn eval_eps_dv<const N: usize>(
        &self,
        rtot: DualVec<N>,
        zeta: DualVec<N>,
        stot: DualVec<N>,
        unpol: bool,
    ) -> DualVec<N> {
        let rs = rs_3d_dv(rtot);
        let ec_lda = if unpol {
            g_pw92_dv(rs, &PARAMS_PW_MOD.para)
        } else {
            pw92_mod_dv(rs, zeta)
        };
        if stot.val <= MIN_GRADIENT {
            return ec_lda;
        }

        let beta = (rs * self.beta_b + 1.0) * self.beta_a / (rs * self.beta_c + 1.0);
        let phi = if unpol {
            DualVec::constant(1.0)
        } else {
            mphi_dv(zeta)
        };
        let phi3 = phi * phi * phi;

        let kf = (rtot * (3.0 * PI * PI)).cbrt();
        let ks2 = kf * (4.0 / PI);
        let denom = phi * rtot * 2.0;
        let t2 = stot / (denom * denom * ks2);
        let t4 = t2 * t2;

        let expm1_arg = -ec_lda / (phi3 * self.gamma);
        let a = (beta / self.gamma) / expm1_arg.expm1();

        let num = t2 * a + 1.0;
        let den = t4 * (a * a) + t2 * a + 1.0;
        let h = phi3 * self.gamma * (t2 * (beta / self.gamma) * (num / den)).ln_1p();

        ec_lda + h
    }
}

impl Functional for RegtpssCorrelation {
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(83).expect("regTPSS correlation info")
    }

    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for RegtpssCorrelation {
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, sigma, Some(zk), None, None);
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
                    let rv = DualVec::<2>::var(r, 0);
                    let sv = DualVec::<2>::var(sigma[i].max(0.0), 1);
                    let eps = self.eval_eps_dv(rv, DualVec::constant(0.0), sv, true);
                    let e = rv * eps;
                    if let Some(ref mut z) = zk { z[i] = eps.val; }
                    if let Some(ref mut vr) = vrho { vr[i] = e.der[0]; }
                    if let Some(ref mut vs) = vsigma { vs[i] = e.der[1]; }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i].max(0.0);
                    let rb = rho[2 * i + 1].max(0.0);
                    let rtot = ra + rb;
                    if rtot <= MIN_DENSITY {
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
                    let stot = (sigma[3 * i] + 2.0 * sigma[3 * i + 1] + sigma[3 * i + 2]).max(0.0);
                    let rav = DualVec::<3>::var(ra, 0);
                    let rbv = DualVec::<3>::var(rb, 1);
                    let sv = DualVec::<3>::var(stot, 2);
                    let rv = rav + rbv;
                    let zeta = (rav - rbv) / rv;
                    let eps = self.eval_eps_dv(rv, zeta, sv, false);
                    let e = rv * eps;

                    if let Some(ref mut z) = zk { z[i] = eps.val; }
                    if let Some(ref mut vr) = vrho {
                        vr[2 * i] = e.der[0];
                        vr[2 * i + 1] = e.der[1];
                    }
                    if let Some(ref mut vs) = vsigma {
                        let d_s = e.der[2];
                        vs[3 * i] = d_s;
                        vs[3 * i + 1] = 2.0 * d_s;
                        vs[3 * i + 2] = d_s;
                    }
                }
            }
        }
    }
}
