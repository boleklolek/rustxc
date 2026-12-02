//! Tao 2001 EDMGGA meta-GGA exchange functional (XC_MGGA_X_EDMGGA, ID = 686)
//!
//! Reference:
//! - J. Tao, J. Chem. Phys. 115, 3519 (2001)

use std::f64::consts::PI;

use crate::autodiff::DualVec;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::K_FACTOR_C;
use crate::mgga::common::eval_mgga_x_lapl_tau;
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[derive(Debug, Clone)]
pub struct EdmggaExchange {
    spin: Spin,
}

impl EdmggaExchange {
    pub fn new(spin: Spin) -> Self {
        Self { spin }
    }

    #[inline(always)]
    fn fx_dv<const N: usize>(xs2: DualVec<N>, u: DualVec<N>, t: DualVec<N>) -> DualVec<N> {
        let qb = (DualVec::constant(K_FACTOR_C) - t + xs2 * 0.125 + u * 0.25) / K_FACTOR_C;

        let mu = 0.21_f64;
        let a = 0.704_f64;
        let c1 = (4.0 * PI * PI / 3.0).cbrt() / 3.0;
        let c2 = 1.0 - c1;
        let b = (2.0 * PI / 9.0) * (6.0_f64 / 5.0).sqrt();
        let c3 = c2 * (2.0 * a).sqrt() / (2.0 * b);
        let c4 = (c3 * c3 - 0.09834 * mu) / (c3 * c3 * c3);

        let y = qb * a;
        let x = if y.val < 0.0 {
            DualVec::constant(1.0) / ((y * y + 1.0).sqrt() - y)
        } else {
            y + (y * y + 1.0).sqrt()
        };

        DualVec::constant(c1) + (x * c2) / (x.sqrt() * ((x - 1.0) * c4).asinh() * c3 + 1.0)
    }
}

impl Functional for EdmggaExchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(ids::XC_MGGA_X_EDMGGA).expect("XC_MGGA_X_EDMGGA info exists")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for EdmggaExchange {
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
        lapl: Option<&[f64]>,
        tau: &[f64],
        zk: Option<&mut [f64]>,
        vrho: Option<&mut [f64]>,
        vsigma: Option<&mut [f64]>,
        vlapl: Option<&mut [f64]>,
        vtau: Option<&mut [f64]>,
    ) {
        eval_mgga_x_lapl_tau(
            self.spin,
            np,
            rho,
            sigma,
            lapl,
            tau,
            zk,
            vrho,
            vsigma,
            vlapl,
            vtau,
            |_r, xs2, u, t| Self::fx_dv(xs2, u, t),
        );
    }
}
