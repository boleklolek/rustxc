//! Henderson, Janesko & Scuseria (HJS) screened exchange functionals
//!
//! Implements:
//! - `XC_GGA_X_HJS_PBE` (ID = 525): HJS screened exchange PBE version
//! - `XC_GGA_X_HJS_PBE_SOL` (ID = 526): HJS screened exchange PBE_SOL version
//! - `XC_GGA_X_HJS_B88` (ID = 527): HJS screened exchange B88 version
//! - `XC_GGA_X_HJS_B97X` (ID = 528): HJS screened exchange B97x version
//!
//! References:
//! - T. M. Henderson, B. G. Janesko, and G. E. Scuseria, J. Chem. Phys. 128, 194105 (2008)

use crate::autodiff::Dual;
use crate::catalog_generated::lookup_info_by_id;
use crate::constants::{CX_SLATER, MIN_DENSITY, MIN_GRADIENT, TWO_CBRT};
use crate::traits::{Functional, GgaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HjsParams {
    pub a: [f64; 6],
    pub b: [f64; 9],
    pub omega: f64,
}

pub const PARAMS_HJS_PBE: HjsParams = HjsParams {
    a: [
        0.0159941,
        0.0852995,
        -0.160368,
        0.152645,
        -0.0971263,
        0.0422061,
    ],
    b: [
        5.33319, -12.4780, 11.0988, -5.11013, 1.71468, -0.610380, 0.307555, -0.0770547,
        0.0334840,
    ],
    omega: 0.11,
};

pub const PARAMS_HJS_PBE_SOL: HjsParams = HjsParams {
    a: [
        0.0047333,
        0.0403304,
        -0.0574615,
        0.0435395,
        -0.0216251,
        0.0063721,
    ],
    b: [
        8.52056, -13.9885, 9.28583, -3.27287, 0.843499, -0.235543, 0.0847074, -0.0171561,
        0.0050552,
    ],
    omega: 0.11,
};

pub const PARAMS_HJS_B88: HjsParams = HjsParams {
    a: [
        0.00968615,
        -0.0242498,
        0.0259009,
        -0.0136606,
        0.00309606,
        -7.32583e-5,
    ],
    b: [
        -2.50356, 2.79656, -1.79401, 0.714888, -0.165924, 0.0118379, 0.0037806,
        -1.57905e-4, 1.45323e-6,
    ],
    omega: 0.11,
};

pub const PARAMS_HJS_B97X: HjsParams = HjsParams {
    a: [
        0.0027355,
        0.0432970,
        -0.0669379,
        0.0699060,
        -0.0474635,
        0.0153092,
    ],
    b: [
        15.8279, -26.8145, 17.8127, -5.98246, 1.25408, -0.270783, 0.0919536, -0.0140960,
        0.0045466,
    ],
    omega: 0.11,
};

pub const PARAMS_HJS_B88_V2: HjsParams = HjsParams {
    a: [0.0253933, -0.0673075, 0.0891476, -0.0454168, -0.00765813, 0.0142506],
    b: [
        -2.6506, 3.91108, -3.31509, 1.54485, -0.198386, -0.136112, 0.0647862, 0.0159586,
        -0.000245066,
    ],
    omega: 0.11,
};

const HJS_AA: f64 = 0.757211;
const HJS_BB: f64 = -0.106364;
const HJS_CC: f64 = -0.118649;
const HJS_DD: f64 = 0.609650;

#[derive(Debug, Clone)]
pub struct HjsExchange {
    spin: Spin,
    id: i32,
    params: HjsParams,
}

impl HjsExchange {
    pub fn new_pbe(spin: Spin) -> Self {
        Self {
            spin,
            id: 525,
            params: PARAMS_HJS_PBE,
        }
    }

    pub fn new_pbe_sol(spin: Spin) -> Self {
        Self {
            spin,
            id: 526,
            params: PARAMS_HJS_PBE_SOL,
        }
    }

    pub fn new_b88(spin: Spin) -> Self {
        Self {
            spin,
            id: 527,
            params: PARAMS_HJS_B88,
        }
    }

    pub fn new_b97x(spin: Spin) -> Self {
        Self {
            spin,
            id: 528,
            params: PARAMS_HJS_B97X,
        }
    }

    pub fn new_b88_v2(spin: Spin) -> Self {
        Self {
            spin,
            id: 46,
            params: PARAMS_HJS_B88_V2,
        }
    }

    pub fn with_omega(mut self, omega: f64) -> Self {
        self.params.omega = omega;
        self
    }

    #[inline(always)]
    fn eval_channel_dual(&self, n: Dual, sigma: Dual) -> Dual {
        if n.val <= MIN_DENSITY {
            return Dual::constant(0.0);
        }

        let six_pi2 = 6.0 * std::f64::consts::PI.powi(2);
        let kf = (n * six_pi2).cbrt();
        let nu = Dual::constant(self.params.omega) / kf;
        let s_raw = if sigma.val <= 0.0 {
            Dual::constant(0.0)
        } else {
            sigma.sqrt() / (kf * n * 2.0)
        };
        let s = if self.id == 46 {
            let d = (-20.0_f64).exp();
            if s_raw.val > 40.0 {
                Dual::constant(20.0)
            } else {
                s_raw - (s_raw.expm1() * d).ln_1p()
            }
        } else if s_raw.val > 1e4 {
            Dual::constant(1e4)
        } else {
            s_raw
        };

        // hjs_fH(s)
        let s2 = s * s;
        let mut num = Dual::constant(0.0);
        let mut den = Dual::constant(1.0);
        let mut spow = s2;
        for &a_coeff in &self.params.a {
            num = num + spow * a_coeff;
            spow = spow * s;
        }
        let mut spow_b = s;
        for &b_coeff in &self.params.b {
            den = den + spow_b * b_coeff;
            spow_b = spow_b * s;
        }
        let fh_raw = num / den;
        let fh = if fh_raw.val <= 0.0 {
            Dual::constant(0.0)
        } else {
            fh_raw
        };

        let zeta = s2 * fh;
        let eta = zeta + HJS_AA;
        let lambda_ = zeta + HJS_DD;

        let nu2 = nu * nu;
        let lambda_plus_nu2 = (lambda_ + nu2).sqrt();
        let chi = nu / lambda_plus_nu2;
        let one_minus_chi = lambda_ / ((lambda_plus_nu2 + nu) * lambda_plus_nu2);

        let ff = Dual::constant(1.0)
            - s2 / (Dual::constant(27.0 * HJS_CC) * (s2 * 0.25 + 1.0))
            - zeta / (2.0 * HJS_CC);

        let zeta_sqrt = if zeta.val <= 1e-30 {
            Dual::constant(0.0)
        } else {
            zeta.sqrt()
        };
        let fg = ff * lambda_ * (-0.4 * HJS_CC)
            - lambda_ * lambda_ * (4.0 / 15.0 * HJS_BB)
            - lambda_ * lambda_ * lambda_ * (1.2 * HJS_AA)
            - lambda_.powf(3.5)
                * (0.8 * std::f64::consts::PI.sqrt()
                    + (zeta - eta) / (zeta_sqrt + eta.sqrt()) * 2.4);

        let term1 = Dual::constant(HJS_AA)
            - one_minus_chi * (4.0 / 9.0 * HJS_BB) / lambda_
            - ff * (one_minus_chi * one_minus_chi) * (chi + 2.0) * (2.0 / 9.0 * HJS_CC)
                / (lambda_ * lambda_)
            - fg * (one_minus_chi * one_minus_chi * one_minus_chi)
                * (chi * chi * 3.0 + chi * 9.0 + 8.0)
                * (1.0 / 9.0)
                / (lambda_ * lambda_ * lambda_)
            + nu * (zeta - eta) * 2.0 / ((zeta + nu2).sqrt() + (eta + nu2).sqrt());

        let term2 = if zeta.val <= 1e-30 {
            Dual::constant(0.0)
        } else {
            zeta * 2.0
                * (((zeta - lambda_)
                    / (((zeta + nu2).sqrt() + (lambda_ + nu2).sqrt())
                        * (lambda_plus_nu2 + nu)))
                    .ln_1p())
        };

        let term3 = eta
            * 2.0
            * (((eta - lambda_)
                / (((eta + nu2).sqrt() + (lambda_ + nu2).sqrt())
                    * (lambda_plus_nu2 + nu)))
                .ln_1p());

        let f1 = term1 + term2 - term3;
        let n43 = n.powf(4.0 / 3.0);
        let cx_spin = CX_SLATER * TWO_CBRT;

        -f1 * (n43 * cx_spin)
    }

    #[inline(always)]
    fn eval_spin_channel(&self, n: f64, sigma: f64) -> (f64, f64, f64) {
        if n <= MIN_DENSITY {
            return (0.0, 0.0, 0.0);
        }

        let e_val = self.eval_channel_dual(Dual::constant(n), Dual::constant(sigma)).val;
        let de_dn = self.eval_channel_dual(Dual::var(n), Dual::constant(sigma)).der;
        let de_dsigma = if sigma <= MIN_GRADIENT {
            0.0
        } else {
            self.eval_channel_dual(Dual::constant(n), Dual::var(sigma)).der
        };

        (e_val, de_dn, de_dsigma)
    }
}

impl Functional for HjsExchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.id).expect("Valid HJS functional ID")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for HjsExchange {
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]) {
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    if r <= MIN_DENSITY {
                        zk[i] = 0.0;
                        continue;
                    }
                    let (ea, _, _) = self.eval_spin_channel(0.5 * r, 0.25 * sigma[i]);
                    zk[i] = (2.0 * ea) / r;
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
                    let (ea, _, _) = self.eval_spin_channel(ra, sigma[3 * i]);
                    let (eb, _, _) = self.eval_spin_channel(rb, sigma[3 * i + 2]);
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
                    let (ea, de_dn, de_ds) = self.eval_spin_channel(0.5 * r, 0.25 * sigma[i]);
                    if let Some(ref mut z) = zk {
                        z[i] = (2.0 * ea) / r;
                    }
                    if let Some(ref mut vr) = vrho {
                        vr[i] = de_dn;
                    }
                    if let Some(ref mut vs) = vsigma {
                        vs[i] = 0.5 * de_ds;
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
                    let (ea, de_dra, de_dsa) = self.eval_spin_channel(ra, sigma[3 * i]);
                    let (eb, de_drb, de_dsb) = self.eval_spin_channel(rb, sigma[3 * i + 2]);
                    if let Some(ref mut z) = zk {
                        z[i] = (ea + eb) / r_tot;
                    }
                    if let Some(ref mut vr) = vrho {
                        vr[2 * i] = de_dra;
                        vr[2 * i + 1] = de_drb;
                    }
                    if let Some(ref mut vs) = vsigma {
                        vs[3 * i] = de_dsa;
                        vs[3 * i + 1] = 0.0;
                        vs[3 * i + 2] = de_dsb;
                    }
                }
            }
        }
    }
}
