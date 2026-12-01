//! Classic LDA correlation functionals:
//! - Wigner family: XC_LDA_C_WIGNER (2), XC_LDA_C_MCWEENY (551), XC_LDA_C_BR78 (552), XC_LDA_C_BJ89 (349)
//! - RPA / RPAF: XC_LDA_C_RPA (3), XC_LDA_C_RPAF (353)
//! - Hedin-Lundqvist family: XC_LDA_C_HL (4), XC_LDA_C_GL (5), XC_LDA_C_VBH (17)
//! - Gombas (24), GK72 (578)
//! - Proynov-Salahub ML1 (22), ML2 (23)
//! - Chachiyo / Karasiev family: XC_LDA_C_CHACHIYO (287), XC_LDA_C_CHACHIYO_MOD (307),
//!   XC_LDA_C_KARASIEV (579), XC_LDA_C_KARASIEV_MOD (308)

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::lda::{eval_lda_from_rho_zeta, f_zeta_dual, opz_pow_dual, rs_3d_dual};
use crate::traits::{Functional, LdaFunctional};
use crate::types::{FunctionalInfo, Spin};

const RS_FACTOR: f64 = 0.6203504908994000166680068120477781673508;

/// Wigner-type correlation: `(1 - z^2) * a / (b + rs)`
/// Covers WIGNER (2), MCWEENY (551), BR78 (552), BJ89 (349).
#[derive(Debug, Clone)]
pub struct WignerCorrelation {
    spin: Spin,
    id: i32,
    a: f64,
    b: f64,
}

impl WignerCorrelation {
    pub fn new_wigner(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_C_WIGNER, a: -0.44, b: 7.8 }
    }
    pub fn new_mcweeny(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_C_MCWEENY, a: -0.21057382583143244, b: 2.0324585669249857 }
    }
    pub fn new_br78(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_C_BR78, a: -0.02893830717448337, b: 0.2838847933816818 }
    }
    pub fn new_bj89(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_C_BJ89, a: -0.18647, b: 1.89173 }
    }
    pub fn new_lp_a(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_XC_LP_A, a: -0.5351143334498224, b: 0.0 }
    }
    pub fn new_lp_b(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_XC_LP_B, a: -0.5620375447548563, b: 0.013639646243405107 }
    }
    pub fn new_ow_lyp(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_C_OW_LYP, a: -0.08741787146828796, b: 1.777508569912321 }
    }
    pub fn new_ow(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_C_OW, a: -0.09349695077738808, b: 1.777508569912321 }
    }
}

impl Functional for WignerCorrelation {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(self.id).expect("Wigner info exists") }
    fn spin(&self) -> Spin { self.spin }
}

impl LdaFunctional for WignerCorrelation {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, Some(zk), None);
    }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>) {
        let (a, b) = (self.a, self.b);
        eval_lda_from_rho_zeta(self.spin, np, rho, zk, vrho, |rtot, zeta| {
            let rs = rs_3d_dual(rtot);
            (Dual::constant(1.0) - zeta * zeta) * a / (rs + b)
        });
    }
    fn eval_fxc(&self, _np: usize, _rho: &[f64], _v2rho2: &mut [f64]) {}
}

/// RPA (ID 3), Gombas (ID 24), GK72 (ID 578)
#[derive(Debug, Clone)]
pub struct SimpleLdaCorrelation {
    spin: Spin,
    id: i32,
}

impl SimpleLdaCorrelation {
    pub fn new_rpa(spin: Spin) -> Self { Self { spin, id: ids::XC_LDA_C_RPA } }
    pub fn new_gombas(spin: Spin) -> Self { Self { spin, id: ids::XC_LDA_C_GOMBAS } }
    pub fn new_gk72(spin: Spin) -> Self { Self { spin, id: ids::XC_LDA_C_GK72 } }
}

impl Functional for SimpleLdaCorrelation {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(self.id).expect("SimpleLda info exists") }
    fn spin(&self) -> Spin { self.spin }
}

impl LdaFunctional for SimpleLdaCorrelation {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, Some(zk), None);
    }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>) {
        let id = self.id;
        eval_lda_from_rho_zeta(self.spin, np, rho, zk, vrho, |rtot, _zeta| {
            let rs = rs_3d_dual(rtot);
            match id {
                ids::XC_LDA_C_RPA => {
                    let lnr = rs.ln();
                    (lnr * 0.0622 - 0.096 + rs * (lnr * 0.018 - 0.036)) * 0.5
                }
                ids::XC_LDA_C_GOMBAS => {
                    Dual::constant(-0.0357) / (rs * (0.0562 / RS_FACTOR) + 1.0)
                        + (Dual::constant(2.39 * RS_FACTOR) / rs).ln_1p() * (-0.0311)
                }
                ids::XC_LDA_C_GK72 => {
                    if rs.val < 0.7 {
                        let lnr = rs.ln();
                        lnr * 0.0311 - 0.048 + rs * lnr * 0.009 - rs * 0.01
                    } else if rs.val < 10.0 {
                        rs.ln() * 0.01898 - 0.06156
                    } else {
                        let inv_r = Dual::constant(1.0) / rs;
                        let inv_r12 = inv_r.sqrt();
                        inv_r * (-0.438) + inv_r * inv_r12 * 1.325 - inv_r * inv_r * 1.47
                            - inv_r * inv_r * inv_r12 * 0.4
                    }
                }
                _ => Dual::constant(0.0),
            }
        });
    }
    fn eval_fxc(&self, _np: usize, _rho: &[f64], _v2rho2: &mut [f64]) {}
}

/// RPAF (Rosado, Benites, Manousakis 2024, XC_LDA_C_RPAF, ID = 353)
#[derive(Debug, Clone)]
pub struct RpafCorrelation {
    spin: Spin,
}

impl RpafCorrelation {
    pub fn new(spin: Spin) -> Self { Self { spin } }
}

impl Functional for RpafCorrelation {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(ids::XC_LDA_C_RPAF).expect("RPAF info exists") }
    fn spin(&self) -> Spin { self.spin }
}

impl LdaFunctional for RpafCorrelation {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, Some(zk), None);
    }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>) {
        eval_lda_from_rho_zeta(self.spin, np, rho, zk, vrho, |rtot, zeta| {
            let rs = rs_3d_dual(rtot);
            let z2 = zeta * zeta;
            let z4 = z2 * z2;
            let chip = opz_pow_dual(zeta, 1.0 / 3.0);
            let chim = opz_pow_dual(-zeta, 1.0 / 3.0);
            let chi = chip + chim;

            let d0 = -0.803;
            let d1 = Dual::constant(0.8822) + z2 * 0.1648 + z4 * 0.0432;
            let c0 = Dual::constant(-0.1423) + z2 * 0.0036
                + (chi - 2.0) * 0.1971
                - (chi * chi - 4.0) * 0.0326
                - (chi.powi(3) - 8.0) * 0.0177;

            let lp = if 1.0 + zeta.val <= 1e-15 {
                Dual::constant(0.0)
            } else {
                (zeta + 1.0) * (chip / chi).ln()
            };
            let lm = if 1.0 - zeta.val <= 1e-15 {
                Dual::constant(0.0)
            } else {
                (Dual::constant(1.0) - zeta) * (chim / chi).ln()
            };
            let cl = (Dual::constant(2.0 - 4.0_f64.ln()) + chi * chip * chim + lp + lm) / (2.0 * PI * PI);

            let lchi = chi.ln() / chi - 0.5 * 2.0_f64.ln();
            let a2 = Dual::constant(90.76) + (chi - 2.0) * 192.62 - lchi * 3956.38;
            let b2 = Dual::constant(54.55) + (chi - 2.0) * 149.46 - lchi * 2070.06;

            let la2 = a2.ln();
            let lb2 = b2.ln();
            let b0 = (c0 * 2.0 + cl * la2) / (lb2 * 2.0 - la2 * 1.75);
            let a0 = -(cl + b0 * 1.75) * 0.5;
            let a1 = d1 / a2;
            let b1 = Dual::constant(d0) / b2;

            let eps_r = (a0 + a1 * rs) * (a2 / (rs * rs)).ln_1p()
                + (b0 + b1 * rs) * (b2 / rs.powf(1.75)).ln_1p();

            let aa0 = 0.04836;
            let aa1 = Dual::constant(0.10215) - z2 * 0.05028 - z4 * 0.01283;
            let aa2 = Dual::constant(-0.01382) + z2 * 0.00016 + z4 * 0.00808;
            let aa3 = Dual::constant(0.46529) + z2 * 0.05868 - z4 * 0.32923;
            let aa4 = Dual::constant(0.00364) - z2 * 0.00259 - z4 * 0.00021;
            let eps_2b = Dual::constant(aa0) / (aa1 * rs + 1.0)
                + aa2 * rs * (Dual::constant(1.0) / (aa3 * rs + aa4 * rs.powf(1.5))).ln_1p();

            (eps_r + eps_2b) * 0.5
        });
    }
    fn eval_fxc(&self, _np: usize, _rho: &[f64], _v2rho2: &mut [f64]) {}
}

/// Hedin-Lundqvist (4), Gunnarsson-Lundqvist (5), von Barth-Hedin (17)
#[derive(Debug, Clone)]
pub struct HlCorrelation {
    spin: Spin,
    id: i32,
    r: [f64; 2],
    c: [f64; 2],
}

impl HlCorrelation {
    pub fn new_hl(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_C_HL, r: [21.0, 21.0], c: [0.0225, 0.0225] }
    }
    pub fn new_gl(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_C_GL, r: [11.4, 15.9], c: [0.0333, 0.0203] }
    }
    pub fn new_vbh(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_C_VBH, r: [30.0, 75.0], c: [0.0252, 0.0127] }
    }

    #[inline(always)]
    fn hl_f0(c: f64, r: f64, rs: Dual) -> Dual {
        let u = Dual::constant(r) / rs;
        let g = if u.val < 0.05 {
            // (1 + 1/u^3)*ln(1+u) - 1/u^2 + 1/(2u) - 1/3 = sum_{k=1}^infty (-1)^(k-1) * (1/k - 1/(k+3)) * u^k
            let mut sum = Dual::constant(0.0);
            let mut uk = u;
            for k in 1..=10 {
                let sign = if k % 2 == 1 { 1.0 } else { -1.0 };
                let coef = sign * (1.0 / (k as f64) - 1.0 / ((k + 3) as f64));
                sum = sum + uk * coef;
                uk = uk * u;
            }
            sum
        } else {
            let inv_u = Dual::constant(1.0) / u;
            (inv_u.powi(3) + 1.0) * u.ln_1p() - inv_u * inv_u + inv_u * 0.5 - 1.0 / 3.0
        };
        g * (-c)
    }
}

impl Functional for HlCorrelation {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(self.id).expect("HL info exists") }
    fn spin(&self) -> Spin { self.spin }
}

impl LdaFunctional for HlCorrelation {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, Some(zk), None);
    }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>) {
        let (r, c) = (self.r, self.c);
        eval_lda_from_rho_zeta(self.spin, np, rho, zk, vrho, |rtot, zeta| {
            let rs = rs_3d_dual(rtot);
            let e0 = Self::hl_f0(c[0], r[0], rs);
            if (c[0] == c[1] && r[0] == r[1]) || (zeta.val == 0.0 && zeta.der == 0.0) {
                e0
            } else {
                let e1 = Self::hl_f0(c[1], r[1], rs);
                e0 + (e1 - e0) * f_zeta_dual(zeta)
            }
        });
    }
    fn eval_fxc(&self, _np: usize, _rho: &[f64], _v2rho2: &mut [f64]) {}
}

/// Proynov-Salahub Modified LSD ML1 (22) and ML2 (23)
#[derive(Debug, Clone)]
pub struct Ml1Correlation {
    spin: Spin,
    id: i32,
    fc: f64,
    q: f64,
}

impl Ml1Correlation {
    pub fn new_ml1(spin: Spin) -> Self { Self { spin, id: ids::XC_LDA_C_ML1, fc: 0.2026, q: 0.084 } }
    pub fn new_ml2(spin: Spin) -> Self { Self { spin, id: ids::XC_LDA_C_ML2, fc: 0.266, q: 0.5 } }
}

impl Functional for Ml1Correlation {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(self.id).expect("ML1 info exists") }
    fn spin(&self) -> Spin { self.spin }
}

impl LdaFunctional for Ml1Correlation {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, Some(zk), None);
    }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>) {
        let (fc, q) = (self.fc, self.q);
        eval_lda_from_rho_zeta(self.spin, np, rho, zk, vrho, |rtot, zeta| {
            if 1.0 - zeta.val.abs() <= 1e-12 {
                return Dual::constant(0.0);
            }
            let omz2 = Dual::constant(1.0) - zeta * zeta;
            let alpha = (opz_pow_dual(zeta, q) + opz_pow_dual(-zeta, q)) * fc;
            let beta = omz2.cbrt() / (opz_pow_dual(zeta, 1.0 / 3.0) + opz_pow_dual(-zeta, 1.0 / 3.0));
            let k = rtot.cbrt() * alpha * beta * 6.187335;
            let q_val = Dual::constant(-2.763169) / (k * 1.757515 + 1.0)
                + (Dual::constant(0.568985) / k).ln_1p() * 1.741397 / k
                + Dual::constant(1.572202) / k
                - Dual::constant(1.885389) / (k * k);
            rtot * omz2 * q_val * 0.25
        });
    }
    fn eval_fxc(&self, _np: usize, _rho: &[f64], _v2rho2: &mut [f64]) {}
}

/// Chachiyo / Karasiev correlation family (287, 307, 579, 308)
#[derive(Debug, Clone)]
pub struct ChachiyoCorrelation {
    spin: Spin,
    id: i32,
    ap: f64,
    bp: f64,
    cp: f64,
    af: f64,
    bf: f64,
    cf: f64,
    modified_spin: bool,
}

impl ChachiyoCorrelation {
    pub fn new_chachiyo(spin: Spin) -> Self {
        Self {
            spin, id: ids::XC_LDA_C_CHACHIYO,
            ap: -0.01554535, bp: 20.4562557, cp: 20.4562557,
            af: -0.007772675, bf: 27.4203609, cf: 27.4203609,
            modified_spin: false,
        }
    }
    pub fn new_chachiyo_mod(spin: Spin) -> Self {
        Self {
            spin, id: ids::XC_LDA_C_CHACHIYO_MOD,
            ap: -0.01554535, bp: 20.4562557, cp: 20.4562557,
            af: -0.007772675, bf: 27.4203609, cf: 27.4203609,
            modified_spin: true,
        }
    }
    pub fn new_karasiev(spin: Spin) -> Self {
        Self {
            spin, id: ids::XC_LDA_C_KARASIEV,
            ap: -0.01554535, bp: 21.7392245, cp: 20.4562557,
            af: -0.007772675, bf: 28.3559732, cf: 27.4203609,
            modified_spin: false,
        }
    }
    pub fn new_karasiev_mod(spin: Spin) -> Self {
        Self {
            spin, id: ids::XC_LDA_C_KARASIEV_MOD,
            ap: -0.01554535, bp: 21.7392245, cp: 20.4562557,
            af: -0.007772675, bf: 28.3559732, cf: 27.4203609,
            modified_spin: true,
        }
    }
}

impl Functional for ChachiyoCorrelation {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(self.id).expect("Chachiyo info exists") }
    fn spin(&self) -> Spin { self.spin }
}

impl LdaFunctional for ChachiyoCorrelation {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, Some(zk), None);
    }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>) {
        let (ap, bp, cp, af, bf, cf, mod_s) =
            (self.ap, self.bp, self.cp, self.af, self.bf, self.cf, self.modified_spin);
        eval_lda_from_rho_zeta(self.spin, np, rho, zk, vrho, |rtot, zeta| {
            let rs = rs_3d_dual(rtot);
            let e0 = (Dual::constant(bp) / rs + Dual::constant(cp) / (rs * rs)).ln_1p() * ap;
            if zeta.val == 0.0 && zeta.der == 0.0 {
                return e0;
            }
            let e1 = (Dual::constant(bf) / rs + Dual::constant(cf) / (rs * rs)).ln_1p() * af;
            let spin_f = if !mod_s {
                f_zeta_dual(zeta)
            } else {
                let g = (opz_pow_dual(zeta, 2.0 / 3.0) + opz_pow_dual(-zeta, 2.0 / 3.0)) * 0.5;
                (Dual::constant(1.0) - g.powi(3)) * 2.0
            };
            e0 + (e1 - e0) * spin_f
        });
    }
    fn eval_fxc(&self, _np: usize, _rho: &[f64], _v2rho2: &mut [f64]) {}
}
