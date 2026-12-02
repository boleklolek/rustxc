//! Short-range LYP GGA correlation functional (XC_GGA_C_LYPR, ID = 624)
//!
//! Reference:
//! - Y. Ai, W. Fang, and N. Q. Su, J. Phys. Chem. Lett. 12, 1207 (2021)

use std::f64::consts::PI;

use crate::autodiff::DualVec;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::gga::eval_gga_from_spin_dv;
use crate::traits::{Functional, GgaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[derive(Debug, Clone)]
pub struct LyprCorrelation {
    spin: Spin,
    a: f64,
    b: f64,
    c: f64,
    d: f64,
    m1: f64,
    m2: f64,
    omega: f64,
}

impl LyprCorrelation {
    pub fn new(spin: Spin) -> Self {
        Self::with_omega(spin, 0.33)
    }

    pub fn with_omega(spin: Spin, omega: f64) -> Self {
        Self {
            spin,
            a: 0.04918,
            b: 0.132,
            c: 0.2533,
            d: 0.349,
            m1: 0.35 / 2.29,
            m2: 2.0 / 2.29,
            omega,
        }
    }
}

impl Functional for LyprCorrelation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(ids::XC_GGA_C_LYPR).expect("XC_GGA_C_LYPR info exists")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for LyprCorrelation {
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
        let lyp_cf = 0.3 * (3.0 * PI * PI).powf(2.0 / 3.0);
        eval_gga_from_spin_dv(
            self.spin,
            np,
            rho,
            sigma,
            zk,
            vrho,
            vsigma,
            |ra, rb, saa, sab, sbb| {
                let rtot = ra + rb;
                let rr = rtot.powf(-1.0 / 3.0);
                let omz2 = (ra * rb * 4.0) / (rtot * rtot);

                let stot = saa + sab * 2.0 + sbb;
                let r83 = rtot.powf(8.0 / 3.0);
                let xt2 = stot / r83;
                let s0_term = saa / r83;
                let s1_term = sbb / r83;

                let one_d_rr = rr * self.d + 1.0;
                let lyp_omega = (-rr * self.c).exp() * self.b / one_d_rr;
                let lyp_delta = (DualVec::constant(self.c) + DualVec::constant(self.d) / one_d_rr) * rr;

                let t1 = -omz2 / one_d_rr;
                let t2 = -xt2 * omz2 * (DualVec::constant(47.0) - lyp_delta * 7.0) / 72.0;

                let opz = (ra * 2.0) / rtot;
                let omz = (rb * 2.0) / rtot;
                let opz83 = if opz.val > 0.0 { opz.powf(8.0 / 3.0) } else { DualVec::constant(0.0) };
                let omz83 = if omz.val > 0.0 { omz.powf(8.0 / 3.0) } else { DualVec::constant(0.0) };
                let t3 = -omz2 * (opz83 + omz83) * (0.5 * lyp_cf);

                let t4 = omz2 * (DualVec::constant(2.5) - lyp_delta / 18.0) * (s0_term + s1_term) * 0.25;
                let t5 = omz2 * (lyp_delta - 11.0) * (s0_term * opz + s1_term * omz) / 72.0;

                let cross = (sab * 2.0) / r83;
                let t6 = cross * (2.0 / 3.0) + (opz * opz * s1_term + omz * omz * s0_term) * 0.25;

                let eta = (-(rr * rr) * (self.m2 * self.m2 * self.omega * self.omega)).exp()
                    * (-2.0 / (3.0 * PI.sqrt()) * self.m2 * self.omega);
                let t7 = -rr
                    * omz2
                    * 0.25
                    * (cross * (7.0 / 6.0)
                        + (opz / 6.0 + 1.0) * s0_term
                        + (omz / 6.0 + 1.0) * s1_term);

                let erfc1 = (rr * (self.m1 * self.omega)).erfc();
                let erfc2 = (rr * (self.m2 * self.omega)).erfc();

                rtot * (erfc1 * t1 + erfc2 * lyp_omega * (t2 + t3 + t4 + t5 + t6) + lyp_omega * eta * t7)
                    * self.a
            },
        );
    }
}
