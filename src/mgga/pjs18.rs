//! Patra, Jana and Samal 2018 screened range-separated TM meta-GGA exchange
//! (XC_HYB_MGGA_X_PJS18, ID = 706)
//!
//! Reference:
//! - B. Patra, S. Jana, and P. Samal, Phys. Chem. Chem. Phys. 20, 8991 (2018)

use std::f64::consts::PI;

use crate::autodiff::DualVec;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{GL16_W, GL16_X as GL16_T, K_FACTOR_C, X2S_SPIN_SQ};
use crate::mgga::common::eval_mgga_x_from_fx_rho_xs2_ts;
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

const TM_LAMBDA: f64 = 0.6866;
const TM_BETA: f64 = 79.873;

#[inline(always)]
fn eval_attenuation_quad_dv<const N: usize>(
    a: DualVec<N>,
) -> (DualVec<N>, DualVec<N>, DualVec<N>) {
    let inv4a2 = DualVec::constant(0.25) / (a * a);
    let mut f1 = DualVec::constant(0.0);
    let mut f2 = DualVec::constant(0.0);
    let mut f3 = DualVec::constant(0.0);
    for k in 0..16 {
        let t = GL16_T[k];
        let wt = GL16_W[k];
        let omt = 1.0 - t;
        let omt2 = omt * omt;
        let ker = -(-(inv4a2 * (t * t))).expm1();
        let w1 = (4.0 / 3.0) * omt2 * (2.0 + t);
        let w2 = 12.0 * t * omt2 * (3.0 - 4.0 * t - 2.0 * t * t);
        let t2 = t * t;
        let w3 = (-8.0 / 7.0)
            * omt2
            * omt2
            * (10.0 * t2 * t2 * t + 40.0 * t2 * t2 + 55.0 * t2 * t + 20.0 * t2 - 16.0 * t - 4.0);
        f1 += ker * (wt * w1);
        f2 += ker * (wt * w2);
        f3 += ker * (wt * w3);
    }
    (f1, f2, f3)
}

#[inline(always)]
fn eval_attenuation_small_a_dv<const N: usize>(
    a: DualVec<N>,
) -> (DualVec<N>, DualVec<N>, DualVec<N>) {
    let a2 = a * a;
    let a3 = a2 * a;
    let a4 = a2 * a2;
    let inv2a = DualVec::constant(0.5) / a;
    let e = (-(DualVec::constant(0.25) / a2)).exp();
    let e_m1 = (-(DualVec::constant(0.25) / a2)).expm1();
    let sqrt_pi = PI.sqrt();
    let erf_term = inv2a.erf() * sqrt_pi;

    let f1 = DualVec::constant(1.0)
        - a * (erf_term + a * (DualVec::constant(2.0) - a2 * 4.0) * e_m1 - a) * (8.0 / 3.0);

    let f2 = DualVec::constant(1.0)
        + a2 * ((a2 * 20.0 - a4 * 64.0) * e - DualVec::constant(3.0) - a2 * 36.0 + a4 * 64.0
            + a * erf_term * 10.0)
            * 24.0;

    let a5 = a4 * a;
    let a6 = a4 * a2;
    let a7 = a6 * a;
    let a9 = a7 * a2;
    let f3 = DualVec::constant(1.0)
        + a * ((-a * 8.0 + a3 * 256.0 - a5 * 576.0 + a7 * 3840.0 - a9 * 122880.0) * e
            + a3 * (DualVec::constant(-35.0) + a2 * 224.0 - a4 * 1440.0 + a6 * 5120.0) * 24.0
            + erf_term * (a2 * 60.0 - 2.0) * 2.0)
            * (8.0 / 7.0);

    (f1, f2, f3)
}

#[derive(Debug, Clone)]
pub struct Pjs18Exchange {
    spin: Spin,
    omega: f64,
}

impl Pjs18Exchange {
    pub fn new(spin: Spin) -> Self {
        Self { spin, omega: 0.33 }
    }

    pub fn with_omega(spin: Spin, omega: f64) -> Self {
        Self { spin, omega }
    }

    #[inline(always)]
    fn fx_dv<const N: usize>(
        &self,
        rho: DualVec<N>,
        xs2: DualVec<N>,
        t: DualVec<N>,
    ) -> DualVec<N> {
        let kf = (rho * (6.0 * PI * PI)).cbrt();
        let p = xs2 * X2S_SPIN_SQ;

        let lam_m = 2.0 * TM_LAMBDA - 1.0;
        let lam_m2 = lam_m * lam_m;
        let y = p * lam_m2;
        let f0 = (DualVec::constant(1.0) + y * (700.0 / 27.0) + y * y * TM_BETA).powf(0.1);
        let f0_2 = f0 * f0;
        let f0_4 = f0_2 * f0_2;

        let h = y;
        let c_lam = TM_LAMBDA * TM_LAMBDA - TM_LAMBDA + 0.5;
        let g = ((t - K_FACTOR_C - xs2 / 72.0) * (3.0 * c_lam)
            - (t - K_FACTOR_C)
            + xs2 * (7.0 / 18.0 * lam_m2))
            / K_FACTOR_C;

        let a = DualVec::constant(self.omega) / (kf * f0 * 2.0);
        let (att1, att2, att3) = if a.val < 0.25 {
            eval_attenuation_small_a_dv(a)
        } else {
            eval_attenuation_quad_dv(a)
        };

        att1 / f0_2 + att2 * g * (7.0 / 9.0) / f0_4 + att3 * h * (245.0 / 54.0) / f0_4
    }
}

impl Functional for Pjs18Exchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(ids::XC_HYB_MGGA_X_PJS18).expect("XC_HYB_MGGA_X_PJS18 info exists")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for Pjs18Exchange {
    fn eval_exc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        lapl: Option<&[f64]>,
        tau: &[f64],
        zk: &mut [f64],
    ) {
        self.eval_exc_vxc(np, rho, sigma, lapl, tau, Some(zk), None, None, None, None);
    }

    fn eval_exc_vxc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        _lapl: Option<&[f64]>,
        tau: &[f64],
        zk: Option<&mut [f64]>,
        vrho: Option<&mut [f64]>,
        vsigma: Option<&mut [f64]>,
        vlapl: Option<&mut [f64]>,
        vtau: Option<&mut [f64]>,
    ) {
        if let Some(vl) = vlapl {
            vl[..np * self.spin.channels()].fill(0.0);
        }
        eval_mgga_x_from_fx_rho_xs2_ts(
            self.spin,
            np,
            rho,
            sigma,
            tau,
            zk,
            vrho,
            vsigma,
            vtau,
            |r, xs2, ts| self.fx_dv(r, xs2, ts),
        );
    }
}
