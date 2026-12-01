//! Made Simple (MS) meta-GGA exchange functionals:
//! - MS0 (XC_MGGA_X_MS0, ID = 221)
//! - MS1 (XC_MGGA_X_MS1, ID = 222)
//! - MS2 (XC_MGGA_X_MS2, ID = 223)
//! - MS2_REV (XC_MGGA_X_MS2_REV, ID = 228)
//!
//! References:
//! - J. Sun, B. Xiao, and A. Ruzsinszky, J. Chem. Phys. 137, 051101 (2012)
//! - J. Sun, et al., J. Chem. Phys. 138, 044113 (2013)
//! - J. W. Furness, et al., J. Chem. Phys. 151, 041119 (2019)

use crate::autodiff::DualVec;
use crate::catalog_generated::lookup_info_by_id;
use crate::constants::{K_FACTOR_C, X2S_SPIN_SQ};
use crate::mgga::common::eval_mgga_x_from_fx_xs2_ts;
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MsVariant {
    Ms0,
    Ms1,
    Ms2,
    Ms2Rev,
}

impl MsVariant {
    pub fn id(&self) -> i32 {
        match self {
            Self::Ms0 => 221,
            Self::Ms1 => 222,
            Self::Ms2 => 223,
            Self::Ms2Rev => 228,
        }
    }

    pub fn params(&self) -> (f64, f64, f64) {
        match self {
            Self::Ms0 => (0.29, 0.28771, 1.0),
            Self::Ms1 => (0.404, 0.18150, 1.0),
            Self::Ms2 => (0.504, 0.14601, 4.0),
            Self::Ms2Rev => (0.504, 0.14607, 4.0),
        }
    }
}

#[derive(Debug, Clone)]
pub struct MsExchange {
    spin: Spin,
    variant: MsVariant,
    kappa: f64,
    c: f64,
    b: f64,
}

impl MsExchange {
    pub fn new(spin: Spin, variant: MsVariant) -> Self {
        let (kappa, c, b) = variant.params();
        Self {
            spin,
            variant,
            kappa,
            c,
            b,
        }
    }

    pub fn new_ms0(spin: Spin) -> Self {
        Self::new(spin, MsVariant::Ms0)
    }

    pub fn new_ms1(spin: Spin) -> Self {
        Self::new(spin, MsVariant::Ms1)
    }

    pub fn new_ms2(spin: Spin) -> Self {
        Self::new(spin, MsVariant::Ms2)
    }

    pub fn new_ms2_rev(spin: Spin) -> Self {
        Self::new(spin, MsVariant::Ms2Rev)
    }

    #[inline(always)]
    fn fx_dv<const N: usize>(&self, xs2: DualVec<N>, ts: DualVec<N>) -> DualVec<N> {
        let mu_ge = 10.0 / 81.0;
        let alpha = (ts - xs2 * 0.125) / K_FACTOR_C;
        let p = xs2 * X2S_SPIN_SQ;
        let a = p * mu_ge;

        let f0 = (a / (a + self.kappa)) * self.kappa + 1.0;
        let f0_delta = (self.kappa * self.kappa * self.c)
            / ((a + self.c + self.kappa) * (a + self.kappa));

        let a2 = alpha * alpha;
        let a3 = a2 * alpha;
        let a6 = a3 * a3;
        let fa = (DualVec::constant(1.0) - a2).powi(3) / (a3 + a6 * self.b + 1.0);

        f0 + fa * f0_delta
    }
}

impl Functional for MsExchange {
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.variant.id()).expect("MS functional info")
    }

    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for MsExchange {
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
