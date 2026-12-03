//! Proynov and Kong 2009 LDA correlation functional (XC_LDA_C_PK09, ID = 554)
//!
//! Reference:
//! - E. Proynov and J. Kong, Phys. Rev. A 79, 014103 (2009)

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::RS_FACTOR;
use crate::lda::{eval_lda_from_rho_zeta, opz_pow_dual, rs_3d_dual};
use crate::traits::{Functional, LdaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[inline(always)]
fn eval_q_total(k: Dual) -> Dual {
    let a1 = 0.1846304394851914;
    let a2 = 5.93965654951900799;
    let a3 = 2.36958012866641818;
    let a4 = 0.51188865525958770e-1;
    let a5 = 0.9576892532004281e-1;
    let a6 = 0.283592616144882565e-1;
    let a7 = 0.226274169979695208e-1;
    let a8 = 0.531736155271654809e-2;
    let a9 = 0.1915378506400854;
    let a10 = 0.1473137771194929;
    let a11 = 0.1528250938350897;
    let a12 = 1.01508307543839117;
    let a13 = 0.7641254691754473e-1;
    let a14 = 0.898537460263473410;
    let a15 = 0.1795667349750801e-1;
    let a16 = 0.3461820740347690e-1;
    let a17 = 0.3591334699501599e-1;
    let a18 = 0.222017353476155799;

    let c1 = 132.479090287794355;
    let c2 = 32.4014708516771368;
    let c3 = 22.5664453162503806;
    let c4 = 11.2832226581251903;
    let c5 = 0.401060523940960082;
    let c6 = 0.32;
    let c7 = 0.751988482389300153e-1;
    let c8 = 116.935042647480910;
    let c9 = 29.6240023046901289;
    let c10 = 0.482257181994472723;
    let c11 = 0.246903981179097557;
    let c12 = 0.5;
    let c13 = 0.410709696778185459;
    let c14 = 0.105323524476768857;
    let c15 = 14.5650971711659670;
    let c16 = 0.78125;
    let c17 = 0.623347313127238558;
    let c18 = 0.146484374999999999;
    let c19 = 111.811548105797788;
    let c20 = 0.160041105570901272;
    let c21 = 0.78125;
    let c22 = 0.32086695060795739;
    let c23 = 13.2844495072998436;
    let c24 = 0.268418671319107341;
    let c25 = 0.471060597934991862;
    let c26 = 0.25;
    let c27 = 0.252882919616989509;
    let c28 = 0.720485831127149779e-1;
    let c29 = 42.6490544891031073;

    let k2 = k * k;
    let d1 = k2 * a6 + k * a7 + a8;
    let d2 = k2 * a1 + k * a10 + a16;
    let d3 = k2 * a5 + k * a13 + a15;
    let d4 = k2 * a9 + k * a11 + a17;
    let d5 = k2 * c5 + k * c6 + c7;
    let d6 = k2 * c12 + k * c13 + c14;
    let d7 = k2 * c16 + k * c17 + c18;
    let d8 = (k2 * c26 + k * c27 + c28).sqrt();

    let atan_a = (k * a2 + a3).atan();
    let lnk = k.ln();

    let q1 = (-atan_a * d2 / k - d1.ln() * d3 / k + lnk * d4 / k
        - k * a4 + a12 + Dual::constant(a14) / k + Dual::constant(a18) / k2)
        / d1;
    let q2 = Dual::constant(-c1) / k
        - Dual::constant(c2) / k2
        - lnk * c3 / k
        + d5.ln() * c4 / k
        + atan_a * c8 / k
        + (k + c10).ln() * c9 / k
        - d6.ln() * c11 / k;
    let q3 = (Dual::constant(c20) / (k * c21 + c22)).atan() * c19 / k
        - ((k * c25 + c24) / d8).atanh() * c23 / k
        - d7.ln() * c15 / k
        - d8 * c29 / k2;

    q1 + q2 + q3
}

#[derive(Debug, Clone)]
pub struct Pk09Correlation {
    spin: Spin,
}

impl Pk09Correlation {
    pub fn new(spin: Spin) -> Self { Self { spin } }
}

impl Functional for Pk09Correlation {
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(ids::XC_LDA_C_PK09).expect("XC_LDA_C_PK09 info exists")
    }
    fn spin(&self) -> Spin { self.spin }
}

impl LdaFunctional for Pk09Correlation {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, Some(zk), None);
    }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>) {
        eval_lda_from_rho_zeta(self.spin, np, rho, zk, vrho, |rtot, zeta| {
            let rs = rs_3d_dual(rtot);
            let rs13 = rs.cbrt();

            let a24 = [-113.693369789727190, 24.00502151278711440, 49.34131295839670750,
                       -23.8242372168379302, 0.944080741695104794, 0.000293039144178338];
            let b24 = [-109.74263493216910, 16.2663129444242415, 54.4034331373908366,
                       -25.154009904187990, 1.0];
            let mut fr_num = Dual::constant(0.0);
            let mut rp = Dual::constant(1.0);
            for &c in &a24 { fr_num = fr_num + rp * c; rp = rp * rs; }
            let mut fr_den = Dual::constant(0.0);
            rp = Dual::constant(1.0);
            for &c in &b24 { fr_den = fr_den + rp * c; rp = rp * rs; }
            let f_r = if fr_den.val.abs() <= 1e-12 { Dual::constant(0.0) } else { fr_num / fr_den };

            let c25 = [-0.32481568604919886, 1.180131465463191050, -1.42693041498421640,
                       0.580344063812247980, -0.01099122367291440];
            let d25 = [-0.57786103193239430, 2.09708505883490736, -2.52188183586948180, 1.0];

            let eval_fs = |z: Dual| -> Dual {
                let mut num = Dual::constant(0.0);
                let mut zp = Dual::constant(1.0);
                for &c in &c25 { num = num + zp * c; zp = zp * z; }
                let mut den = Dual::constant(0.0);
                zp = Dual::constant(1.0);
                for &c in &d25 { den = den + zp * c; zp = zp * z; }
                num / den
            };

            let alpha_n = Dual::constant(0.41081146652128)
                + (-rs13 * 1.70939476802168).exp() * (rs13 * rs13) * 0.599343256903515
                + (-rs13 * 0.46958449007619).exp() * rs13 * 0.077123208419481;

            let alpha_eff = |z: Dual| -> Dual {
                let ss = f_r * eval_fs(z) * 1.28;
                let opz_b = z + 1.0;
                let omz_b = Dual::constant(1.0) - z;
                let opz = if opz_b.val <= 1e-30 {
                    Dual::constant(0.0)
                } else {
                    opz_b.pow_dual(ss)
                };
                let omz = if omz_b.val <= 1e-30 {
                    Dual::constant(0.0)
                } else {
                    omz_b.pow_dual(ss)
                };
                alpha_n * (Dual::constant(2.0) / (opz + omz))
            };

            let beta_eff = Dual::constant(0.538074483500437)
                + (-rs13 * 0.837303782322808).exp() * rs.powf(0.25) * (-2.226094990985190)
                + (-rs13 * 1.036657594643520).exp() * rs13 * 2.619709858963178;

            let ax = (3.0 * PI * PI).cbrt();
            let kf_u = Dual::constant(ax * RS_FACTOR) / rs * opz_pow_dual(zeta, 1.0 / 3.0);
            let kf_d = Dual::constant(ax * RS_FACTOR) / rs * opz_pow_dual(-zeta, 1.0 / 3.0);
            let clamp_k = |k: Dual| if k.val < 1e-11 { Dual::constant(1e-11) } else { k };

            let k_uu = clamp_k(alpha_eff(zeta) * kf_u);
            let k_dd = clamp_k(alpha_eff(-zeta) * kf_d);
            let k_ud = clamp_k(beta_eff * (kf_u * kf_d * 2.0) / (kf_u + kf_d));

            let omz2 = Dual::constant(1.0) - zeta * zeta;
            let ec_opp = if omz2.val <= 1e-30 {
                Dual::constant(0.0)
            } else {
                omz2 * eval_q_total(k_ud) * 0.25
            };
            let opz2 = opz_pow_dual(zeta, 2.0);
            let omz_p2 = opz_pow_dual(-zeta, 2.0);
            let ec_par_u = if opz2.val <= 1e-30 {
                Dual::constant(0.0)
            } else {
                opz2 * eval_q_total(k_uu) * 0.125
            };
            let ec_par_d = if omz_p2.val <= 1e-30 {
                Dual::constant(0.0)
            } else {
                omz_p2 * eval_q_total(k_dd) * 0.125
            };

            rtot * (ec_opp + ec_par_u + ec_par_d)
        });
    }
}
