//! Perdew & Wang 91 GGA correlation functional (XC_GGA_C_PW91, ID = 134)
//!
//! References:
//! - J. P. Perdew et al., Phys. Rev. B 46, 6671 (1992)
//! - J. P. Perdew, in *Electronic Structure of Solids '91*, edited by P. Ziesche and H. Eschrig (Akademie Verlag, Berlin, 1991), p. 11.

use std::f64::consts::PI;

use crate::autodiff::DualVec;
use crate::catalog_generated::lookup_info_by_id;
use crate::constants::{MIN_DENSITY, MIN_GRADIENT};
use crate::lda::pw92::PARAMS_PW;
use crate::mgga::common::{g_pw92_dv, mphi_dv, pw92_std_dv, rs_3d_dv};
use crate::traits::{Functional, GgaFunctional};
use crate::types::{FunctionalInfo, Spin};

const PW91_C_C0: f64 = 4.235e-3;
const PW91_ALPHA: f64 = 0.09;
const C_XC0: f64 = 2.568e-3;
const C_X: f64 = -0.001667;

const RS_A: [f64; 3] = [2.568, 23.266, 0.007389];
const RS_B: [f64; 3] = [1.0, 8.723, 0.472];

#[inline(always)]
fn rg_c_xc_dv<const N: usize>(rs: DualVec<N>) -> DualVec<N> {
    let rs2 = rs * rs;
    let num = DualVec::constant(RS_A[0]) + rs * RS_A[1] + rs2 * RS_A[2];
    let den = (DualVec::constant(RS_B[0]) + rs * RS_B[1] + rs2 * RS_B[2]) * 1000.0;
    num / den
}

#[derive(Debug, Clone)]
pub struct Pw91Correlation {
    spin: Spin,
    nu: f64,
    beta: f64,
    c1: f64,
    c2: f64,
    h_a1: f64,
}

impl Pw91Correlation {
    pub fn new(spin: Spin) -> Self {
        let nu = 16.0 / PI * (3.0 * PI * PI).powf(1.0 / 3.0);
        let beta = nu * PW91_C_C0;
        let c1 = beta * beta / (2.0 * PW91_ALPHA);
        let c2 = 2.0 * PW91_ALPHA / beta;
        let h_a1 = -100.0 * (4.0 / PI) * (4.0 / (9.0 * PI)).powf(1.0 / 3.0);

        Self {
            spin,
            nu,
            beta,
            c1,
            c2,
            h_a1,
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
            g_pw92_dv(rs, &PARAMS_PW.para)
        } else {
            pw92_std_dv(rs, zeta)
        };
        if stot.val <= MIN_GRADIENT {
            return ec_lda;
        }

        let phi = if unpol {
            DualVec::constant(1.0)
        } else {
            mphi_dv(zeta)
        };
        let phi2 = phi * phi;
        let phi3 = phi2 * phi;
        let phi4 = phi2 * phi2;

        let r43 = rtot.powf(4.0 / 3.0);
        let xt2 = stot / (r43 * r43);
        let t2 = xt2 / (phi2 * rs * (16.0 * 2.0_f64.powf(2.0 / 3.0)));
        let t4 = t2 * t2;

        let expm1_arg = ec_lda * (-2.0 * PW91_ALPHA / (self.beta * self.beta)) / phi3;
        let a = DualVec::constant(self.c2) / expm1_arg.expm1();

        let num_h0 = (t2 + a * t4) * self.c2;
        let den_h0 = DualVec::constant(1.0) + a * t2 + (a * a) * t4;
        let h0 = (num_h0 / den_h0).ln_1p() * (phi3 * self.c1);

        let rg = rg_c_xc_dv(rs);
        let delta_c = rg - (C_XC0 + 3.0 * C_X / 7.0);
        let h1 = phi3 * t2 * (phi4 * rs * t2 * self.h_a1).exp() * delta_c * self.nu;

        ec_lda + h0 + h1
    }
}

impl Functional for Pw91Correlation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(134).expect("XC_GGA_C_PW91 info exists")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for Pw91Correlation {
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
