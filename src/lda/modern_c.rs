//! Modern & specialized 3D LDA correlation and XC functionals:
//! - XC_LDA_XC_TETER93 (20)
//! - XC_LDA_XC_ZLP (43)
//! - XC_LDA_XC_TH_FL (196)
//! - XC_LDA_XC_TIH (599) [vxc-only neural-network LDA]
//! - XC_LDA_C_W20 (317)
//! - XC_LDA_C_EPC17 (328), XC_LDA_C_EPC17_2 (329), XC_LDA_C_EPC18_1 (330), XC_LDA_C_EPC18_2 (331)
//! - XC_LDA_C_PMGB06 (590), XC_LDA_C_PW_ERF (654)

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{MIN_DENSITY, RS_FACTOR};
use crate::lda::{eval_lda_from_rho_zeta, f_zeta_dual, f_zeta_k_dual, opz_pow_dual, rs_3d_dual};
use crate::traits::{Functional, LdaFunctional};
use crate::types::{FunctionalInfo, Spin};

const ZETA_3: f64 = 1.202056903159594285399738161511449990765;

/// Teter 1993 XC (XC_LDA_XC_TETER93, ID = 20)
#[derive(Debug, Clone)]
pub struct Teter93Xc { spin: Spin }
impl Teter93Xc { pub fn new(spin: Spin) -> Self { Self { spin } } }
impl Functional for Teter93Xc {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(ids::XC_LDA_XC_TETER93).unwrap() }
    fn spin(&self) -> Spin { self.spin }
}
impl LdaFunctional for Teter93Xc {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) { self.eval_exc_vxc(np, rho, Some(zk), None); }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>) {
        const A: [f64; 4] = [0.4581652932831429, 2.217058676663745, 0.7405551735357053, 0.01968227878617998];
        const AP: [f64; 4] = [0.119086804055547, 0.6157402568883345, 0.1574201515892867, 0.003532336663397157];
        const B: [f64; 4] = [1.0, 4.504130959426697, 1.110667363742916, 0.02359291751427506];
        const BP: [f64; 4] = [0.0, 0.2673612973836267, 0.2052004607777787, 0.004200005045691381];
        eval_lda_from_rho_zeta(self.spin, np, rho, zk, vrho, |rtot, zeta| {
            let rs = rs_3d_dual(rtot);
            let fz = f_zeta_dual(zeta);
            let mut num = Dual::constant(0.0);
            let mut den = Dual::constant(0.0);
            let mut rp = Dual::constant(1.0);
            for i in 0..4 {
                num = num + (fz * AP[i] + A[i]) * rp;
                rp = rp * rs;
                den = den + (fz * BP[i] + B[i]) * rp;
            }
            -num / den
        });
    }
}

/// Zhao, Levy & Parr XC (XC_LDA_XC_ZLP, ID = 43)
#[derive(Debug, Clone)]
pub struct ZlpXc { spin: Spin }
impl ZlpXc { pub fn new(spin: Spin) -> Self { Self { spin } } }
impl Functional for ZlpXc {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(ids::XC_LDA_XC_ZLP).unwrap() }
    fn spin(&self) -> Spin { self.spin }
}
impl LdaFunctional for ZlpXc {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) { self.eval_exc_vxc(np, rho, Some(zk), None); }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>) {
        let a0 = 0.93222 * RS_FACTOR;
        let kk = 9.47362e-3 * RS_FACTOR;
        eval_lda_from_rho_zeta(self.spin, np, rho, zk, vrho, |rtot, _zeta| {
            let rs = rs_3d_dual(rtot);
            let x = rs / kk;
            let xm = if x.val < 1e-4 { x * x * 0.5 - x.powi(3) / 3.0 } else { x - x.ln_1p() };
            -xm * (a0 * kk) / (rs * rs)
        });
    }
}

/// Tozer and Handy v. FL (XC_LDA_XC_TH_FL, ID = 196)
#[derive(Debug, Clone)]
pub struct ThFlXc { spin: Spin }
impl ThFlXc { pub fn new(spin: Spin) -> Self { Self { spin } } }
impl Functional for ThFlXc {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(ids::XC_LDA_XC_TH_FL).unwrap() }
    fn spin(&self) -> Spin { self.spin }
}
impl LdaFunctional for ThFlXc {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) { self.eval_exc_vxc(np, rho, Some(zk), None); }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>) {
        const W: [f64; 4] = [-1.06141, 0.898203, -1.34439, 0.302369];
        const A: [f64; 4] = [7.0 / 6.0, 8.0 / 6.0, 9.0 / 6.0, 10.0 / 6.0];
        eval_lda_from_rho_zeta(self.spin, np, rho, zk, vrho, |rtot, zeta| {
            let na = rtot * (zeta + 1.0) * 0.5;
            let nb = rtot * (Dual::constant(1.0) - zeta) * 0.5;
            let mut sum = Dual::constant(0.0);
            for i in 0..4 {
                let pa = if na.val > 0.0 { na.powf(A[i]) } else { Dual::constant(0.0) };
                let pb = if nb.val > 0.0 { nb.powf(A[i]) } else { Dual::constant(0.0) };
                sum = sum + (pa + pb) * W[i];
            }
            sum / rtot
        });
    }
}

/// Neural network LDA potential from Tozer, Ingamells & Handy (XC_LDA_XC_TIH, ID = 599, vxc-only)
#[derive(Debug, Clone)]
pub struct TihXc { spin: Spin }
impl TihXc { pub fn new(spin: Spin) -> Self { Self { spin } } }
impl Functional for TihXc {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(ids::XC_LDA_XC_TIH).unwrap() }
    fn spin(&self) -> Spin { self.spin }
}
impl LdaFunctional for TihXc {
    fn eval_exc(&self, np: usize, _rho: &[f64], zk: &mut [f64]) {
        zk[..np].fill(0.0);
    }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>) {
        const P: [f64; 25] = [
            -1.0953, -0.0334789, 0.414661, -0.152399, -0.354691,
             0.0390837, -0.0748531, -0.136598, -1.41063, 0.00496577,
             0.48315, 4.02905, -0.420166, 0.0104352, -1.47409,
            -0.442455, 0.625039, 1.30351, 1.37026, -1.29598,
            -1.04305, -0.909651, -0.991782, -0.915745, 1.95026,
        ];
        let eval_v = |n: f64| -> f64 {
            let mut v = P[16];
            for j in 0..8 {
                v += P[17 + j] * (P[2 * j] + P[2 * j + 1] * n).tanh();
            }
            v
        };
        if let Some(z) = zk { z[..np].fill(0.0); }
        if let Some(vr) = vrho {
            match self.spin {
                Spin::Unpolarized => {
                    for i in 0..np {
                        vr[i] = if rho[i] > MIN_DENSITY { eval_v(rho[i]) } else { 0.0 };
                    }
                }
                Spin::Polarized => {
                    for i in 0..np {
                        let rtot = rho[2 * i] + rho[2 * i + 1];
                        let v = if rtot > MIN_DENSITY { eval_v(rtot) } else { 0.0 };
                        vr[2 * i] = v;
                        vr[2 * i + 1] = v;
                    }
                }
            }
        }
    }
}

/// W20 LDA correlation (XC_LDA_C_W20, ID = 317)
#[derive(Debug, Clone)]
pub struct W20Correlation { spin: Spin }
impl W20Correlation {
    pub fn new(spin: Spin) -> Self { Self { spin } }

    #[inline(always)]
    fn ec_z(rs: Dual, z: f64) -> Dual {
        let ln2 = 2.0_f64.ln();
        let pi2 = PI * PI;
        let a0 = if z == 0.0 { (1.0 - ln2) / pi2 } else { (1.0 - ln2) / (2.0 * pi2) };
        let a1 = if z == 0.0 {
            (9.0 * PI / 4.0).powf(-1.0 / 3.0) / (4.0 * PI.powi(3)) * (7.0 * pi2 / 6.0 - 12.0 * ln2 - 1.0)
        } else {
            2.0_f64.powf(-4.0 / 3.0) * (9.0 * PI / 4.0).powf(-1.0 / 3.0) / (4.0 * PI.powi(3))
                * (13.0 * pi2 / 12.0 - 12.0 * ln2 + 0.5)
        };
        let b0 = (if z == 0.0 { -0.071100 } else { -0.049917 }) + ln2 / 6.0 - 3.0 / (4.0 * pi2) * ZETA_3;
        let b1 = if z == 0.0 { -0.01 } else { 0.0 };

        let cs = 0.3 * (9.0 * PI / 4.0).powf(2.0 / 3.0) * f_zeta_k_dual(Dual::constant(z)).val;
        let cx = -3.0 / (4.0 * PI) * (9.0 * PI / 4.0).cbrt()
            * 0.5 * ((1.0 + z).powf(4.0 / 3.0) + (1.0 - z).powf(4.0 / 3.0));

        let y = (rs * 0.01) * (rs * 0.01);
        let emy = (-y).exp();
        let om_emy = -(-y).expm1();

        let df = |cf: f64| (-y - 2.0 * b0 / a0).exp() - om_emy * (2.0 * cf / a0);
        let d_term = df(-0.9 - cx);
        let f_term = df(0.0 - cs);
        let e_term = -om_emy * (3.0 / a0);
        let g_term = (rs * emy) / (emy + rs.powf(1.25) * 10.0)
            * (-(Dual::constant(1.0) / rs).ln_1p() * a1 + b1);

        let arg = d_term / rs + e_term / rs.powf(1.5) + f_term / (rs * rs);
        arg.ln_1p() * (-0.5 * a0) + g_term
    }
}
impl Functional for W20Correlation {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(ids::XC_LDA_C_W20).unwrap() }
    fn spin(&self) -> Spin { self.spin }
}
impl LdaFunctional for W20Correlation {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) { self.eval_exc_vxc(np, rho, Some(zk), None); }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>) {
        eval_lda_from_rho_zeta(self.spin, np, rho, zk, vrho, |rtot, zeta| {
            let rs = rs_3d_dual(rtot);
            let e0 = Self::ec_z(rs, 0.0);
            if zeta.val == 0.0 && zeta.der == 0.0 {
                e0
            } else {
                let e1 = Self::ec_z(rs, 1.0);
                e0 + (e1 - e0) * f_zeta_dual(zeta)
            }
        });
    }
}

/// Electron-proton correlation functionals: EPC17-1 (328), EPC17-2 (329), EPC18-1 (330), EPC18-2 (331)
#[derive(Debug, Clone)]
pub struct EpcCorrelation {
    spin: Spin,
    id: i32,
    a: f64,
    b: f64,
    c: f64,
    is_epc18: bool,
}

impl EpcCorrelation {
    pub fn new_epc17(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_C_EPC17, a: 2.35, b: 2.4, c: 3.2, is_epc18: false }
    }
    pub fn new_epc17_2(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_C_EPC17_2, a: 2.35, b: 2.4, c: 6.6, is_epc18: false }
    }
    pub fn new_epc18_1(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_C_EPC18_1, a: 1.8, b: 0.1, c: 0.03, is_epc18: true }
    }
    pub fn new_epc18_2(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_C_EPC18_2, a: 3.9, b: 0.5, c: 0.06, is_epc18: true }
    }
}

impl Functional for EpcCorrelation {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(self.id).expect("EPC info exists") }
    fn spin(&self) -> Spin { self.spin }
}

impl LdaFunctional for EpcCorrelation {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) { self.eval_exc_vxc(np, rho, Some(zk), None); }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>) {
        let (a, b, c, is18) = (self.a, self.b, self.c, self.is_epc18);
        eval_lda_from_rho_zeta(self.spin, np, rho, zk, vrho, |rtot, zeta| {
            let re = rtot * (zeta + 1.0) * 0.5;
            let rp = rtot * (Dual::constant(1.0) - zeta) * 0.5;
            let rep = re * rp;
            let e = if !is18 {
                -rep / (Dual::constant(a) - rep.sqrt() * b + rep * c)
            } else {
                let beta = re.cbrt() + rp.cbrt();
                let b3 = beta.powi(3);
                -rep / (Dual::constant(a) - b3 * b + b3 * b3 * c)
            };
            e / rtot
        });
    }
}

/// Paziani, Moroni, Gori-Giorgi & Bachelet 2006 long-range (PMGB06, ID 590)
/// and short-range (PW_ERF, ID 654) LDA correlation.
#[derive(Debug, Clone)]
pub struct PmgbCorrelation {
    spin: Spin,
    id: i32,
    omega: f64,
    is_short_range: bool,
}

impl PmgbCorrelation {
    pub fn new_pmgb06(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_C_PMGB06, omega: 0.3, is_short_range: false }
    }
    pub fn new_pw_erf(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_C_PW_ERF, omega: 0.5, is_short_range: true }
    }

    #[inline(always)]
    fn g_pw92_dual(rs: Dual, a: f64, alpha1: f64, b1: f64, b2: f64, b3: f64, b4: f64) -> Dual {
        let rs12 = rs.sqrt();
        let q0 = (rs * alpha1 + 1.0) * (-2.0 * a);
        let q1 = (rs12 * b1 + rs * b2 + rs * rs12 * b3 + rs * rs * b4) * (2.0 * a);
        q0 * (Dual::constant(1.0) / q1).ln_1p()
    }

    #[inline(always)]
    pub(crate) fn f_pw_dual(rs: Dual, zeta: Dual, modified: bool) -> Dual {
        let (a0, a1, aa, fz20) = if modified {
            (0.0310907, 0.01554535, 0.0168869, 1.7099209341613656)
        } else {
            (0.031091, 0.015545, 0.016887, 1.709921)
        };
        let ec0 = Self::g_pw92_dual(rs, a0, 0.21370, 7.5957, 3.5876, 1.6382, 0.49294);
        if zeta.val == 0.0 && zeta.der == 0.0 {
            return ec0;
        }
        let ec1 = Self::g_pw92_dual(rs, a1, 0.20548, 14.1189, 6.1977, 3.3662, 0.62517);
        let ac = -Self::g_pw92_dual(rs, aa, 0.11125, 10.357, 3.6231, 0.88026, 0.49671);
        let fz = f_zeta_dual(zeta);
        let z4 = zeta.powi(4);
        ec0 + ac * fz * (Dual::constant(1.0) - z4) / fz20 + (ec1 - ec0) * fz * z4
    }
    #[inline(always)]
    pub(crate) fn eval_pmgb_dual(rs: Dual, zeta: Dual, mu: f64, is_sr: bool) -> Dual {
        let alpha = (4.0 / (9.0 * PI)).cbrt();
        let g0_ahd = -alpha * (PI * PI + 6.0 * 2.0_f64.ln() - 3.0) / (5.0 * PI);
        let g0_dd = 0.7524;
        let g0_b = -2.0 * g0_ahd - g0_dd;
        let qa = 5.84605;
        let qc = 3.91744;
        let qd = 3.44851;
        let qb = qd - 3.0 * PI * alpha / (4.0 * 2.0_f64.ln() - 4.0);

        let rs2 = rs * rs;
        let rs3 = rs2 * rs;
        let f_pw = Self::f_pw_dual(rs, zeta, !is_sr);

        let g0_lin = if is_sr { 0.0207 } else { -g0_b };
        let g0_poly = rs * g0_lin + rs2 * 0.08193 - rs3 * 0.01277 + rs2 * rs2 * 0.001859;
        let g0 = (g0_poly + 1.0) * (-rs * g0_dd).exp() * 0.5;
        let omz2 = Dual::constant(1.0) - zeta * zeta;
        let g0_m_half = if is_sr {
            (g0_poly + (g0_poly + 1.0) * (-rs * g0_dd).expm1()) * 0.5
        } else {
            g0 - omz2 * 0.5
        };

        let phi2 = (opz_pow_dual(zeta, 2.0 / 3.0) + opz_pow_dual(-zeta, 2.0 / 3.0)) * 0.5;
        let phi8 = (opz_pow_dual(zeta, 8.0 / 3.0) + opz_pow_dual(-zeta, 8.0 / 3.0)) * 0.5;

        let x = rs.sqrt() * mu / phi2;
        let q_den = x * qa + x * x * qd + 1.0;
        let q_diff = x * x * (qb - qd) + x.powi(3) * qc;
        let q_val = (q_diff / q_den).ln_1p() * ((2.0 * 2.0_f64.ln() - 2.0) / (PI * PI));

        let gpp1 = |r_s: Dual| -> Dual {
            (Dual::constant(2.0_f64.powf(5.0 / 3.0) / (5.0 * alpha * alpha)) / (r_s * r_s))
                * (Dual::constant(1.0) - r_s * 0.02267)
                / (Dual::constant(1.0) + r_s * 0.4319 + r_s * r_s * 0.04)
        };

        let d2 = (rs * (-0.388) + rs2 * 0.676) * (-rs * 0.547).exp() / rs2;
        let d3 = (rs * (-4.95) + rs2) * (-rs * 0.31).exp() / rs3;

        let t_up = if 1.0 + zeta.val <= 1e-15 {
            Dual::constant(0.0)
        } else {
            let opz = zeta + 1.0;
            (opz * opz * 0.25) * gpp1(rs * (Dual::constant(2.0) / opz).cbrt())
        };
        let t_dn = if 1.0 - zeta.val <= 1e-15 {
            Dual::constant(0.0)
        } else {
            let omz = Dual::constant(1.0) - zeta;
            (omz * omz * 0.25) * gpp1(rs * (Dual::constant(2.0) / omz).cbrt())
        };

        let cc4 = t_up + t_dn + omz2 * d2 - phi8 / (rs2 * (5.0 * alpha * alpha));
        let cc5 = t_up + t_dn + omz2 * d3;

        let s2pi = (2.0 * PI).sqrt();
        let c2 = omz2 * g0_m_half * (-3.0 / 8.0) / rs3;
        let c3 = omz2 * g0 * (-1.0 / s2pi) / rs3;
        let c4 = cc4 * (-9.0 / 64.0) / rs3;
        let c5 = cc5 * (-9.0 / (40.0 * s2pi)) / rs3;

        let b0 = rs * 0.784949;
        let b0_2 = b0 * b0;
        let b0_4 = b0_2 * b0_2;
        let b0_6 = b0_4 * b0_2;
        let b0_8 = b0_4 * b0_4;

        let a1 = b0_6 * c3 * 4.0 + b0_8 * c5;
        let a2c = b0_6 * c2 * 4.0 + b0_8 * c4;
        let a3 = b0_8 * c3;
        let a4c = b0_8 * c2;

        let mu2 = mu * mu;
        let mu3 = mu2 * mu;
        let mu4 = mu2 * mu2;
        let mu5 = mu4 * mu;
        let mu6 = mu4 * mu2;
        let mu8 = mu4 * mu4;
        let den = (b0_2 * mu2 + 1.0).powi(4);

        let lr_non_pw = phi2.powi(3) * q_val + a1 * mu3 + a2c * mu4 + a3 * mu5 + a4c * mu6;
        if is_sr {
            (f_pw * (b0_2 * mu2 * 4.0 + 1.0) - lr_non_pw) / den
        } else {
            let pw_part = f_pw * (b0_4 * mu4 * 6.0 + b0_6 * mu6 * 4.0 + b0_8 * mu8);
            (lr_non_pw + pw_part) / den
        }
    }

    #[inline(always)]
    pub(crate) fn eval_pmgb_dv<const N: usize>(
        rs: crate::autodiff::DualVec<N>,
        zeta: crate::autodiff::DualVec<N>,
        mu: f64,
        is_sr: bool,
    ) -> crate::autodiff::DualVec<N> {
        use crate::autodiff::DualVec;
        use crate::common::{opz_pow_dv, pw92_mod_dv, pw92_std_dv};
        let alpha = (4.0 / (9.0 * PI)).cbrt();
        let g0_ahd = -alpha * (PI * PI + 6.0 * 2.0_f64.ln() - 3.0) / (5.0 * PI);
        let g0_dd = 0.7524;
        let g0_b = -2.0 * g0_ahd - g0_dd;
        let qa = 5.84605;
        let qc = 3.91744;
        let qd = 3.44851;
        let qb = qd - 3.0 * PI * alpha / (4.0 * 2.0_f64.ln() - 4.0);

        let rs2 = rs * rs;
        let rs3 = rs2 * rs;
        let f_pw = if is_sr {
            pw92_std_dv(rs, zeta)
        } else {
            pw92_mod_dv(rs, zeta)
        };

        let g0_lin = if is_sr { 0.0207 } else { -g0_b };
        let g0_poly = rs * g0_lin + rs2 * 0.08193 - rs3 * 0.01277 + rs2 * rs2 * 0.001859;
        let g0 = (g0_poly + 1.0) * (-rs * g0_dd).exp() * 0.5;
        let omz2 = DualVec::constant(1.0) - zeta * zeta;
        let g0_m_half = if is_sr {
            (g0_poly + (g0_poly + 1.0) * (-rs * g0_dd).expm1()) * 0.5
        } else {
            g0 - omz2 * 0.5
        };

        let phi2 = (opz_pow_dv(zeta, 2.0 / 3.0) + opz_pow_dv(-zeta, 2.0 / 3.0)) * 0.5;
        let phi8 = (opz_pow_dv(zeta, 8.0 / 3.0) + opz_pow_dv(-zeta, 8.0 / 3.0)) * 0.5;

        let x = rs.sqrt() * mu / phi2;
        let q_den = x * qa + x * x * qd + 1.0;
        let q_diff = x * x * (qb - qd) + x.powi(3) * qc;
        let q_val = (q_diff / q_den).ln_1p() * ((2.0 * 2.0_f64.ln() - 2.0) / (PI * PI));

        let gpp1 = |r_s: DualVec<N>| -> DualVec<N> {
            (DualVec::constant(2.0_f64.powf(5.0 / 3.0) / (5.0 * alpha * alpha)) / (r_s * r_s))
                * (DualVec::constant(1.0) - r_s * 0.02267)
                / (DualVec::constant(1.0) + r_s * 0.4319 + r_s * r_s * 0.04)
        };

        let d2 = (rs * (-0.388) + rs2 * 0.676) * (-rs * 0.547).exp() / rs2;
        let d3 = (rs * (-4.95) + rs2) * (-rs * 0.31).exp() / rs3;

        let t_up = if 1.0 + zeta.val <= 1e-15 {
            DualVec::constant(0.0)
        } else {
            let opz = zeta + 1.0;
            (opz * opz * 0.25) * gpp1(rs * (DualVec::constant(2.0) / opz).cbrt())
        };
        let t_dn = if 1.0 - zeta.val <= 1e-15 {
            DualVec::constant(0.0)
        } else {
            let omz = DualVec::constant(1.0) - zeta;
            (omz * omz * 0.25) * gpp1(rs * (DualVec::constant(2.0) / omz).cbrt())
        };

        let cc4 = t_up + t_dn + omz2 * d2 - phi8 / (rs2 * (5.0 * alpha * alpha));
        let cc5 = t_up + t_dn + omz2 * d3;

        let s2pi = (2.0 * PI).sqrt();
        let c2 = omz2 * g0_m_half * (-3.0 / 8.0) / rs3;
        let c3 = omz2 * g0 * (-1.0 / s2pi) / rs3;
        let c4 = cc4 * (-9.0 / 64.0) / rs3;
        let c5 = cc5 * (-9.0 / (40.0 * s2pi)) / rs3;

        let b0 = rs * 0.784949;
        let b0_2 = b0 * b0;
        let b0_4 = b0_2 * b0_2;
        let b0_6 = b0_4 * b0_2;
        let b0_8 = b0_4 * b0_4;

        let a1 = b0_6 * c3 * 4.0 + b0_8 * c5;
        let a2c = b0_6 * c2 * 4.0 + b0_8 * c4;
        let a3 = b0_8 * c3;
        let a4c = b0_8 * c2;

        let mu2 = mu * mu;
        let mu3 = mu2 * mu;
        let mu4 = mu2 * mu2;
        let mu5 = mu4 * mu;
        let mu6 = mu4 * mu2;
        let mu8 = mu4 * mu4;
        let den = (b0_2 * mu2 + 1.0).powi(4);

        let lr_non_pw = phi2.powi(3) * q_val + a1 * mu3 + a2c * mu4 + a3 * mu5 + a4c * mu6;
        if is_sr {
            (f_pw * (b0_2 * mu2 * 4.0 + 1.0) - lr_non_pw) / den
        } else {
            let pw_part = f_pw * (b0_4 * mu4 * 6.0 + b0_6 * mu6 * 4.0 + b0_8 * mu8);
            (lr_non_pw + pw_part) / den
        }
    }
}

impl Functional for PmgbCorrelation {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(self.id).expect("PMGB info exists") }
    fn spin(&self) -> Spin { self.spin }
}

impl LdaFunctional for PmgbCorrelation {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) { self.eval_exc_vxc(np, rho, Some(zk), None); }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>) {
        let mu = self.omega;
        let is_sr = self.is_short_range;
        eval_lda_from_rho_zeta(self.spin, np, rho, zk, vrho, |rtot, zeta| {
            Self::eval_pmgb_dual(rs_3d_dual(rtot), zeta, mu, is_sr)
        });
    }
}
