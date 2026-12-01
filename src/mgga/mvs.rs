//! MVS meta-GGA exchange functional (XC_MGGA_X_MVS, ID = 257)
//!
//! Reference:
//! - J. Sun, J. P. Perdew, and A. Ruzsinszky, Proc. Natl. Acad. Sci. U.S.A. 112, 685 (2015)

use crate::autodiff::DualVec;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{K_FACTOR_C, X2S_SPIN_SQ};
use crate::mgga::common::eval_mgga_x_from_fx_xs2_ts;
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[derive(Debug, Clone)]
pub struct MvsExchange {
    spin: Spin,
    e1: f64,
    c1: f64,
    k0: f64,
    b: f64,
}

impl MvsExchange {
    pub fn new(spin: Spin) -> Self {
        Self {
            spin,
            e1: -1.6665,
            c1: 0.7438,
            k0: 0.174,
            b: 0.0233,
        }
    }

    #[inline(always)]
    fn fx_dv<const N: usize>(&self, xs2: DualVec<N>, ts: DualVec<N>) -> DualVec<N> {
        let s2 = xs2 * X2S_SPIN_SQ;
        let a = (ts - xs2 * 0.125) / K_FACTOR_C;
        let a2 = a * a;
        let a4 = a2 * a2;
        let fa =
            (DualVec::constant(1.0) - a) / ((a2 * self.e1 + 1.0).powi(2) + a4 * self.c1).powf(0.25);
        (fa * self.k0 + 1.0) / (s2 * s2 * self.b + 1.0).powf(0.125)
    }
}

impl Functional for MvsExchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(ids::XC_MGGA_X_MVS).expect("XC_MGGA_X_MVS info exists")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for MvsExchange {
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
        eval_mgga_x_from_fx_xs2_ts(
            self.spin,
            np,
            rho,
            sigma,
            tau,
            zk,
            vrho,
            vsigma,
            vtau,
            |xs2, ts| self.fx_dv(xs2, ts),
        );
    }
}
