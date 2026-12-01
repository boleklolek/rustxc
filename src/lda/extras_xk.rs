//! Additional LDA Exchange and Kinetic functionals:
//! - XC_LDA_C_XALPHA (ID = 6), XC_LDA_X_RAE (ID = 549)
//! - XC_LDA_X_2D (ID = 19)
//! - XC_LDA_K_LP (ID = 51), XC_LDA_K_ZLP (ID = 550)
//! - XC_LDA_C_LP96 (ID = 289), XC_LDA_C_LP96_B (ID = 351), XC_LDA_K_LP96 (ID = 580), XC_LDA_K_LP96_B (ID = 352)
//! - XC_LDA_X_SLOC (ID = 692), XC_LDA_X_T_SLOC (ID = 337)
//! - XC_LDA_X_REL (ID = 532)
//! - XC_LDA_X_YUKAWA (ID = 641)

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{CX_SLATER, ONE_THIRD};
use crate::lda::{eval_lda_from_rho_zeta, f_zeta_k_dual, opz_pow_dual, rs_3d_dual};
use crate::traits::{Functional, LdaFunctional};
use crate::types::{FunctionalInfo, Spin};

const RS_FACTOR: f64 = 0.6203504908994000166680068120477781673508; // (3/(4*pi))^(1/3)
const M_C: f64 = 137.0359996287515;

/// Scaled Slater exchange: X-alpha (ID 6) and Rae self-energy corrected exchange (ID 549).
#[derive(Debug, Clone)]
pub struct LdaXScaled {
    spin: Spin,
    id: i32,
    alpha: f64,
}

impl LdaXScaled {
    pub fn new_xalpha(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_C_XALPHA, alpha: 0.5 }
    }

    pub fn new_rae(spin: Spin) -> Self {
        let dx = 1.0 / (4.0_f64).cbrt();
        let dx2 = dx * dx;
        let alpha = 1.0 - (8.0 / 3.0) * dx + 2.0 * dx2 - dx2 * dx2 / 3.0;
        Self { spin, id: ids::XC_LDA_X_RAE, alpha }
    }
}

impl Functional for LdaXScaled {
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.id).expect("LdaXScaled info exists")
    }
    fn spin(&self) -> Spin { self.spin }
}

impl LdaFunctional for LdaXScaled {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, Some(zk), None);
    }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>) {
        let alpha = self.alpha;
        eval_lda_from_rho_zeta(self.spin, np, rho, zk, vrho, |rtot, zeta| {
            let f_z = (opz_pow_dual(zeta, 4.0 / 3.0) + opz_pow_dual(-zeta, 4.0 / 3.0)) * 0.5;
            rtot.cbrt() * f_z * (-alpha * CX_SLATER)
        });
    }
    fn eval_fxc(&self, _np: usize, _rho: &[f64], _v2rho2: &mut [f64]) {}
}

/// 2D Slater exchange (XC_LDA_X_2D, ID = 19)
#[derive(Debug, Clone)]
pub struct LdaX2d {
    spin: Spin,
}

impl LdaX2d {
    pub fn new(spin: Spin) -> Self { Self { spin } }
}

impl Functional for LdaX2d {
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(ids::XC_LDA_X_2D).expect("XC_LDA_X_2D info exists")
    }
    fn spin(&self) -> Spin { self.spin }
}

impl LdaFunctional for LdaX2d {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, Some(zk), None);
    }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>) {
        let ax = -(4.0 / 3.0) * 2.0_f64.sqrt() / PI;
        eval_lda_from_rho_zeta(self.spin, np, rho, zk, vrho, |rtot, zeta| {
            // 2D: rs = 1 / sqrt(pi * rho)
            let inv_rs = (rtot * PI).sqrt();
            let fz_2d = (opz_pow_dual(zeta, 1.5) + opz_pow_dual(-zeta, 1.5)) * 0.5;
            inv_rs * fz_2d * ax
        });
    }
    fn eval_fxc(&self, _np: usize, _rho: &[f64], _v2rho2: &mut [f64]) {}
}

/// Lee-Parr Gaussian kinetic (XC_LDA_K_LP, ID = 51) and ZLP kinetic (XC_LDA_K_ZLP, ID = 550)
#[derive(Debug, Clone)]
pub struct LdaKZp {
    spin: Spin,
    id: i32,
}

impl LdaKZp {
    pub fn new_lp(spin: Spin) -> Self { Self { spin, id: ids::XC_LDA_K_LP } }
    pub fn new_zlp(spin: Spin) -> Self { Self { spin, id: ids::XC_LDA_K_ZLP } }
}

impl Functional for LdaKZp {
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.id).expect("LdaKZp info exists")
    }
    fn spin(&self) -> Spin { self.spin }
}

impl LdaFunctional for LdaKZp {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, Some(zk), None);
    }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>) {
        let is_zlp = self.id == ids::XC_LDA_K_ZLP;
        eval_lda_from_rho_zeta(self.spin, np, rho, zk, vrho, |rtot, zeta| {
            let rs = rs_3d_dual(rtot);
            let fzk = f_zeta_k_dual(zeta);
            if !is_zlp {
                let ax = 1.1424277097586667;
                fzk * ax / (rs * rs)
            } else {
                let c1 = 3.2372 * RS_FACTOR;
                let c2 = 0.00196 * RS_FACTOR;
                let x = rs / c2;
                let xm = if x.val < 1e-4 {
                    x * x * 0.5 - x.powi(3) / 3.0 + x.powi(4) * 0.25
                } else {
                    x - x.ln_1p()
                };
                fzk * (c1 * c2) * xm / rs.powi(3)
            }
        });
    }
    fn eval_fxc(&self, _np: usize, _rho: &[f64], _v2rho2: &mut [f64]) {}
}

/// Liu-Parr 1996 correlation & kinetic functionals (IDs 289, 351, 580, 352)
#[derive(Debug, Clone)]
pub struct LdaLp96 {
    spin: Spin,
    id: i32,
    c: [f64; 4],
}

impl LdaLp96 {
    pub fn new_c_lp96(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_C_LP96, c: [-0.0603, 0.0175, -0.00053, 0.0] }
    }
    pub fn new_c_lp96_b(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_C_LP96_B, c: [-0.0532, 0.0121, -0.0003, -0.007] }
    }
    pub fn new_k_lp96(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_K_LP96, c: [0.03777, -0.01002, 0.00039, 0.0] }
    }
    pub fn new_k_lp96_b(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_K_LP96_B, c: [0.0532, -0.0242, 0.0009, 0.028] }
    }
}

impl Functional for LdaLp96 {
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.id).expect("LP96 info exists")
    }
    fn spin(&self) -> Spin { self.spin }
}

impl LdaFunctional for LdaLp96 {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, Some(zk), None);
    }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>) {
        let c = self.c;
        eval_lda_from_rho_zeta(self.spin, np, rho, zk, vrho, |rtot, _zeta| {
            let rr = rtot.powf(-ONE_THIRD);
            Dual::constant(c[0]) + rr * c[1] + rr * rr * c[2] + (Dual::constant(c[3]) / rtot)
        });
    }
    fn eval_fxc(&self, _np: usize, _rho: &[f64], _v2rho2: &mut [f64]) {}
}

/// SLOC and T-SLOC exchange (IDs 692, 337)
#[derive(Debug, Clone)]
pub struct LdaXSloc {
    spin: Spin,
    id: i32,
    a: f64,
    b: f64,
}

impl LdaXSloc {
    pub fn new_sloc(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_X_SLOC, a: 1.67, b: 0.3 }
    }
    pub fn new_t_sloc(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_X_T_SLOC, a: 1.775, b: 0.26 }
    }
}

impl Functional for LdaXSloc {
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.id).expect("SLOC info exists")
    }
    fn spin(&self) -> Spin { self.spin }
}

impl LdaFunctional for LdaXSloc {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, Some(zk), None);
    }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>) {
        let (a, b) = (self.a, self.b);
        eval_lda_from_rho_zeta(self.spin, np, rho, zk, vrho, |rtot, zeta| {
            let pre = -a / (2.0 * (b + 1.0));
            rtot.powf(b) * (opz_pow_dual(zeta, b + 1.0) + opz_pow_dual(-zeta, b + 1.0)) * pre
        });
    }
    fn eval_fxc(&self, _np: usize, _rho: &[f64], _v2rho2: &mut [f64]) {}
}

/// Relativistic Slater exchange (XC_LDA_X_REL, ID = 532)
#[derive(Debug, Clone)]
pub struct LdaXRel {
    spin: Spin,
}

impl LdaXRel {
    pub fn new(spin: Spin) -> Self { Self { spin } }
}

impl Functional for LdaXRel {
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(ids::XC_LDA_X_REL).expect("XC_LDA_X_REL info exists")
    }
    fn spin(&self) -> Spin { self.spin }
}

impl LdaFunctional for LdaXRel {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, Some(zk), None);
    }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>) {
        eval_lda_from_rho_zeta(self.spin, np, rho, zk, vrho, |rtot, zeta| {
            let rs = rs_3d_dual(rtot);
            let beta = Dual::constant((9.0 * PI / 4.0).cbrt() / M_C) / rs;
            let bracket = if beta.val < 0.05 {
                let b2 = beta * beta;
                let b3 = b2 * beta;
                b3 * (2.0 / 3.0) - b3 * b2 * 0.2 + b3 * b2 * b2 * (3.0 / 28.0)
                    - b3 * b2 * b2 * b2 * (5.0 / 72.0)
            } else {
                beta * (beta * beta + 1.0).sqrt() - beta.asinh()
            };
            let phi = Dual::constant(1.0) - (bracket / (beta * beta)).powi(2) * 1.5;
            let f_z = (opz_pow_dual(zeta, 4.0 / 3.0) + opz_pow_dual(-zeta, 4.0 / 3.0)) * 0.5;
            rtot.cbrt() * f_z * phi * (-CX_SLATER)
        });
    }
    fn eval_fxc(&self, _np: usize, _rho: &[f64], _v2rho2: &mut [f64]) {}
}

/// Short-range Yukawa LDA exchange (XC_LDA_X_YUKAWA, ID = 641)
#[derive(Debug, Clone)]
pub struct LdaXYukawa {
    spin: Spin,
    omega: f64,
}

impl LdaXYukawa {
    pub fn new(spin: Spin) -> Self { Self { spin, omega: 0.3 } }
    pub fn with_omega(spin: Spin, omega: f64) -> Self { Self { spin, omega } }
}

impl Functional for LdaXYukawa {
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(ids::XC_LDA_X_YUKAWA).expect("XC_LDA_X_YUKAWA info exists")
    }
    fn spin(&self) -> Spin { self.spin }
}

impl LdaFunctional for LdaXYukawa {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, Some(zk), None);
    }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>) {
        let omega = self.omega;
        eval_lda_from_rho_zeta(self.spin, np, rho, zk, vrho, |rtot, zeta| {
            lda_x_yukawa_dual(rtot, zeta, omega)
        });
    }
    fn eval_fxc(&self, _np: usize, _rho: &[f64], _v2rho2: &mut [f64]) {}
}

#[inline(always)]
pub(crate) fn lda_x_yukawa_dual(rtot: Dual, zeta: Dual, omega: f64) -> Dual {
    let a_cnst = (4.0 / (9.0 * PI)).cbrt() * omega * 0.5;
    let rs = rs_3d_dual(rtot);
    let mut sum = Dual::constant(0.0);
    for sgn in [1.0, -1.0] {
        let zp = zeta * sgn;
        if 1.0 + zp.val <= 1e-15 {
            continue;
        }
        let opz = zp + 1.0;
        let a = rs * a_cnst / opz.cbrt();
        let att = if a.val < 1e-4 {
            let a2 = a * a;
            Dual::constant(1.0) - a * (4.0 * PI / 3.0) + a2 * (2.0 + 4.0 * (-a.ln()))
        } else if a.val > 5.0 {
            let y2 = Dual::constant(1.0) / (a * a);
            let y = Dual::constant(1.0) / a;
            let mut atan_t3 = Dual::constant(0.0);
            let mut p = y * y2 * y2;
            for k in 2..=12 {
                let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
                atan_t3 = atan_t3 + p * (sign / (2 * k + 1) as f64);
                p = p * y2;
            }
            let mut log_t3 = Dual::constant(0.0);
            let mut yk = y2.powi(4);
            for k in 4..=14 {
                let sign = if k % 2 == 1 { 1.0 } else { -1.0 };
                log_t3 = log_t3 + yk * (sign / k as f64);
                yk = yk * y2;
            }
            y2 / 9.0 + y2 * y2 * (2.0 / 3.0)
                - a * atan_t3 * (8.0 / 3.0)
                + a * a * (a * a + 3.0) * log_t3 * (2.0 / 3.0)
        } else {
            let a2 = a * a;
            let inv_a2 = Dual::constant(1.0) / a2;
            let aux1 = (Dual::constant(1.0) / a).atan();
            let aux2 = inv_a2.ln_1p();
            let xm = inv_a2 - aux2;
            Dual::constant(1.0) - a * (aux1 + a * (a2 * xm - aux2 * 3.0) * 0.25) * (8.0 / 3.0)
        };
        let lda_x_s = rtot.cbrt() * opz.powf(4.0 / 3.0) * (-0.5 * CX_SLATER);
        sum = sum + lda_x_s * att;
    }
    sum
}

/// Baer and Neuhauser 2005 range-separated LDA hybrid (XC_HYB_LDA_XC_BN05, ID = 588)
#[derive(Debug, Clone)]
pub struct HybLdaBn05 {
    spin: Spin,
    omega: f64,
}

impl HybLdaBn05 {
    pub fn new(spin: Spin) -> Self { Self { spin, omega: 1.0 } }
}

impl Functional for HybLdaBn05 {
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(ids::XC_HYB_LDA_XC_BN05).expect("XC_HYB_LDA_XC_BN05 info exists")
    }
    fn spin(&self) -> Spin { self.spin }
}

impl LdaFunctional for HybLdaBn05 {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, Some(zk), None);
    }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>) {
        let omega = self.omega;
        eval_lda_from_rho_zeta(self.spin, np, rho, zk, vrho, |rtot, zeta| {
            let rs = rs_3d_dual(rtot);
            let ex = lda_x_yukawa_dual(rtot, zeta, omega);
            let ec = crate::lda::modern_c::PmgbCorrelation::f_pw_dual(rs, zeta, true);
            ex + ec * 3.4602 / (rs * rs - rs * 0.9 + 3.2)
        });
    }
    fn eval_fxc(&self, _np: usize, _rho: &[f64], _v2rho2: &mut [f64]) {}
}
