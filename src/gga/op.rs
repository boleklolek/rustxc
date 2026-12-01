//! One-parameter progressive (OP) GGA correlation functionals:
//! - XC_GGA_C_OP_PBE (ID = 86)
//! - XC_GGA_C_OP_B88 (ID = 87)
//!
//! Reference:
//! - T. Tsuneda, T. Suzumura, and K. Hirao, J. Chem. Phys. 110, 10664 (1999)

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{CX_SLATER, MIN_DENSITY, MIN_GRADIENT, ONE_THIRD};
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

    /// Enhancement factor F_x(xs) for the underlying exchange functional.
    #[inline(always)]
    fn enhancement_dual(&self, xs: Dual) -> Dual {
        let x_factor_c = CX_SLATER * 2.0_f64.powf(ONE_THIRD);
        match self.variant {
            OpVariant::OpXAlpha => Dual::constant(1.0),
            OpVariant::OpG96 => {
                let x32 = if xs.val > 0.0 { xs.powf(1.5) } else { Dual::constant(0.0) };
                Dual::constant(1.0) + x32 / (137.0 * x_factor_c)
            }
            OpVariant::OpPw91 => {
                let x2s = 1.0 / (2.0 * (6.0 * PI * PI).powf(ONE_THIRD));
                let s = xs * x2s;
                let s2 = s * s;
                let xas = s * (s * 7.7956).asinh();
                let num = Dual::constant(1.0)
                    + xas * 0.19645
                    + (Dual::constant(0.2743) + (-s2 * 100.0).exp() * (-0.1508)) * s2;
                let den = Dual::constant(1.0) + xas * 0.19645 + s2 * s2 * 0.004;
                num / den
            }
            OpVariant::OpB88 => {
                // B88: 1 + (beta / X_FACTOR_C) * x^2 / (1 + 6 * beta * x * asinh(x))
                let beta = 0.0042;
                let denom = xs * xs.asinh() * (6.0 * beta) + 1.0;
                Dual::constant(1.0) + (xs * xs) * (beta / x_factor_c) / denom
            }
            OpVariant::OpPbe => {
                // PBE: 1 + kappa - kappa / (1 + mu * s^2 / kappa)
                let kappa = 0.804;
                let mu = 0.2195149727645171;
                let x2s = 1.0 / (2.0 * (6.0 * PI * PI).powf(ONE_THIRD));
                let s2 = (xs * x2s) * (xs * x2s);
                Dual::constant(1.0 + kappa) - Dual::constant(kappa) / (s2 * (mu / kappa) + 1.0)
            }
        }
    }

    #[inline(always)]
    fn eval_pol_dual(&self, ra: Dual, rb: Dual, saa: Dual, sbb: Dual) -> Dual {
        let rtot = ra + rb;
        if rtot.val <= MIN_DENSITY || ra.val <= MIN_DENSITY || rb.val <= MIN_DENSITY {
            return Dual::constant(0.0);
        }
        let x_factor_c = CX_SLATER * 2.0_f64.powf(ONE_THIRD);

        let xsa = if saa.val > MIN_GRADIENT {
            saa.sqrt() / ra.powf(4.0 / 3.0)
        } else {
            Dual::constant(0.0)
        };
        let xsb = if sbb.val > MIN_GRADIENT {
            sbb.sqrt() / rb.powf(4.0 / 3.0)
        } else {
            Dual::constant(0.0)
        };

        let rf_a = Dual::constant(1.0) / (ra.cbrt() * self.enhancement_dual(xsa) * (2.0 * x_factor_c));
        let rf_b = Dual::constant(1.0) / (rb.cbrt() * self.enhancement_dual(xsb) * (2.0 * x_factor_c));
        let zab = rf_a + rf_b;
        let beta = Dual::constant(self.qab()) / zab;
        let b2 = beta * beta;
        let b3 = b2 * beta;
        let b4 = b2 * b2;

        // - (1 - z^2) * rtot / 4 = - ra * rb / rtot
        let pre = -(ra * rb) / rtot;
        pre * (beta * OP_A1 + OP_A2) / (b4 + b3 * OP_B1 + b2 * OP_B2)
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
        mut zk: Option<&mut [f64]>,
        mut vrho: Option<&mut [f64]>,
        mut vsigma: Option<&mut [f64]>,
    ) {
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    let s = sigma[i];
                    if r <= MIN_DENSITY {
                        if let Some(z) = zk.as_deref_mut() { z[i] = 0.0; }
                        if let Some(vr) = vrho.as_deref_mut() { vr[i] = 0.0; }
                        if let Some(vs) = vsigma.as_deref_mut() { vs[i] = 0.0; }
                        continue;
                    }
                    let ev = |dr: f64, ds: f64| {
                        let rs = Dual::new(0.5 * r, 0.5 * dr);
                        let ss = Dual::new(0.25 * s, 0.25 * ds);
                        self.eval_pol_dual(rs, rs, ss, ss)
                    };
                    let e0 = ev(0.0, 0.0).val;
                    if let Some(z) = zk.as_deref_mut() { z[i] = e0; }
                    if let Some(vr) = vrho.as_deref_mut() { vr[i] = e0 + r * ev(1.0, 0.0).der; }
                    if let Some(vs) = vsigma.as_deref_mut() { vs[i] = r * ev(0.0, 1.0).der; }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let saa = sigma[3 * i];
                    let sbb = sigma[3 * i + 2];
                    let rtot = ra + rb;
                    if rtot <= MIN_DENSITY {
                        if let Some(z) = zk.as_deref_mut() { z[i] = 0.0; }
                        if let Some(vr) = vrho.as_deref_mut() { vr[2 * i] = 0.0; vr[2 * i + 1] = 0.0; }
                        if let Some(vs) = vsigma.as_deref_mut() { vs[3 * i..3 * i + 3].fill(0.0); }
                        continue;
                    }
                    let e0 = self.eval_pol_dual(Dual::constant(ra), Dual::constant(rb), Dual::constant(saa), Dual::constant(sbb)).val;
                    if let Some(z) = zk.as_deref_mut() { z[i] = e0; }
                    if let Some(vr) = vrho.as_deref_mut() {
                        let dea = self.eval_pol_dual(Dual::var(ra), Dual::constant(rb), Dual::constant(saa), Dual::constant(sbb)).der;
                        let deb = self.eval_pol_dual(Dual::constant(ra), Dual::var(rb), Dual::constant(saa), Dual::constant(sbb)).der;
                        vr[2 * i] = e0 + rtot * dea;
                        vr[2 * i + 1] = e0 + rtot * deb;
                    }
                    if let Some(vs) = vsigma.as_deref_mut() {
                        let dsa = self.eval_pol_dual(Dual::constant(ra), Dual::constant(rb), Dual::var(saa), Dual::constant(sbb)).der;
                        let dsb = self.eval_pol_dual(Dual::constant(ra), Dual::constant(rb), Dual::constant(saa), Dual::var(sbb)).der;
                        vs[3 * i] = rtot * dsa;
                        vs[3 * i + 1] = 0.0;
                        vs[3 * i + 2] = rtot * dsb;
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
