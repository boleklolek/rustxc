//! One-parameter progressive (OP) GGA correlation functionals:
//! - XC_GGA_C_OP_PBE (ID = 86)
//! - XC_GGA_C_OP_B88 (ID = 87)
//! - XC_GGA_C_OP_XALPHA (ID = 84)
//! - XC_GGA_C_OP_G96 (ID = 85)
//! - XC_GGA_C_OP_PW91 (ID = 262)
//!
//! Reference:
//! - T. Tsuneda, T. Suzumura, and K. Hirao, J. Chem. Phys. 110, 10664 (1999)

use crate::autodiff::DualVec;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{MIN_DENSITY, MIN_GRADIENT, X2S_SPIN, X_FACTOR_C};
use crate::gga::eval_gga_from_spin_dv;
use crate::traits::{Functional, GgaFunctional};
use crate::types::{FunctionalInfo, Spin};

const OP_A1: f64 = 1.5214;
const OP_A2: f64 = 0.5764;
const OP_B1: f64 = 1.1284;
const OP_B2: f64 = 0.3183;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OpVariant {
    OpPbe,
    OpB88,
    OpXAlpha,
    OpG96,
    OpPw91,
}

#[derive(Debug, Clone)]
pub struct OpCorrelation {
    spin: Spin,
    variant: OpVariant,
}

impl OpCorrelation {
    pub fn new_op_pbe(spin: Spin) -> Self {
        Self { spin, variant: OpVariant::OpPbe }
    }

    pub fn new_op_b88(spin: Spin) -> Self {
        Self { spin, variant: OpVariant::OpB88 }
    }

    pub fn new_op_xalpha(spin: Spin) -> Self {
        Self { spin, variant: OpVariant::OpXAlpha }
    }

    pub fn new_op_g96(spin: Spin) -> Self {
        Self { spin, variant: OpVariant::OpG96 }
    }

    pub fn new_op_pw91(spin: Spin) -> Self {
        Self { spin, variant: OpVariant::OpPw91 }
    }

    #[inline(always)]
    fn qab(&self) -> f64 {
        match self.variant {
            OpVariant::OpPbe => 2.3789,
            OpVariant::OpB88 => 2.3670,
            OpVariant::OpXAlpha => 2.5654,
            OpVariant::OpG96 => 2.3638,
            OpVariant::OpPw91 => 2.3706,
        }
    }

    #[inline(always)]
    fn enhancement_dv<const N: usize>(&self, xs: DualVec<N>) -> DualVec<N> {
        match self.variant {
            OpVariant::OpXAlpha => DualVec::constant(1.0),
            OpVariant::OpG96 => {
                let x32 = if xs.val > 0.0 { xs.powf(1.5) } else { DualVec::constant(0.0) };
                DualVec::constant(1.0) + x32 / (137.0 * X_FACTOR_C)
            }
            OpVariant::OpPw91 => {
                let s = xs * X2S_SPIN;
                let s2 = s * s;
                let xas = s * (s * 7.7956).asinh();
                let num = DualVec::constant(1.0)
                    + xas * 0.19645
                    + (DualVec::constant(0.2743) + (-s2 * 100.0).exp() * (-0.1508)) * s2;
                let den = DualVec::constant(1.0) + xas * 0.19645 + s2 * s2 * 0.004;
                num / den
            }
            OpVariant::OpB88 => {
                let beta = 0.0042;
                let denom = xs * xs.asinh() * (6.0 * beta) + 1.0;
                DualVec::constant(1.0) + (xs * xs) * (beta / X_FACTOR_C) / denom
            }
            OpVariant::OpPbe => {
                let kappa = 0.804;
                let mu = 0.2195149727645171;
                let s2 = (xs * X2S_SPIN) * (xs * X2S_SPIN);
                DualVec::constant(1.0 + kappa) - DualVec::constant(kappa) / (s2 * (mu / kappa) + 1.0)
            }
        }
    }
}

impl Functional for OpCorrelation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        let id = match self.variant {
            OpVariant::OpPbe => ids::XC_GGA_C_OP_PBE,
            OpVariant::OpB88 => ids::XC_GGA_C_OP_B88,
            OpVariant::OpXAlpha => ids::XC_GGA_C_OP_XALPHA,
            OpVariant::OpG96 => ids::XC_GGA_C_OP_G96,
            OpVariant::OpPw91 => ids::XC_GGA_C_OP_PW91,
        };
        lookup_info_by_id(id).expect("OP correlation info exists")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for OpCorrelation {
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, sigma, Some(zk), None, None);
    }

    fn eval_exc_vxc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        zk: Option<&mut [f64]>,
        vrho: Option<&mut [f64]>,
        vsigma: Option<&mut [f64]>,
    ) {
        eval_gga_from_spin_dv(
            self.spin,
            np,
            rho,
            sigma,
            zk,
            vrho,
            vsigma,
            |ra, rb, saa, _sab, sbb| {
                if ra.val <= MIN_DENSITY || rb.val <= MIN_DENSITY {
                    return DualVec::constant(0.0);
                }
                let xsa = if saa.val > MIN_GRADIENT {
                    saa.sqrt() / ra.powf(4.0 / 3.0)
                } else {
                    DualVec::constant(0.0)
                };
                let xsb = if sbb.val > MIN_GRADIENT {
                    sbb.sqrt() / rb.powf(4.0 / 3.0)
                } else {
                    DualVec::constant(0.0)
                };
                let rf_a = DualVec::constant(1.0)
                    / (ra.cbrt() * self.enhancement_dv(xsa) * (2.0 * X_FACTOR_C));
                let rf_b = DualVec::constant(1.0)
                    / (rb.cbrt() * self.enhancement_dv(xsb) * (2.0 * X_FACTOR_C));
                let beta = DualVec::constant(self.qab()) / (rf_a + rf_b);
                let b2 = beta * beta;
                let b3 = b2 * beta;
                let b4 = b2 * b2;

                // Energy density per volume: rtot * eps = -ra * rb * (a1*beta + a2) / (b4 + b1*b3 + b2*b2)
                -(ra * rb) * (beta * OP_A1 + OP_A2) / (b4 + b3 * OP_B1 + b2 * OP_B2)
            },
        );
    }
}
