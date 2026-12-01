//! Tao, Perdew, Staroverov & Scuseria (TPSS) meta-GGA exchange functionals:
//! - TPSS (`XC_MGGA_X_TPSS`, ID = 202)
//! - revTPSS (`XC_MGGA_X_REVTPSS`, ID = 212)
//! - modTPSS (`XC_MGGA_X_MODTPSS`, ID = 245)
//!
//! References:
//! - J. Tao, J. P. Perdew, V. N. Staroverov, and G. E. Scuseria, Phys. Rev. Lett. 91, 146401 (2003)
//! - J. P. Perdew, et al., Phys. Rev. Lett. 103, 026403 (2009) [revTPSS]
//! - J. P. Perdew, et al., Phys. Rev. A 76, 042506 (2007) [modTPSS]

use crate::autodiff::DualVec;
use crate::catalog_generated::lookup_info_by_id;
use crate::constants::{K_FACTOR_C, MU_GE, X2S_SPIN_SQ};
use crate::mgga::common::eval_mgga_x_from_fx_xs2_ts;
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TpssVariant {
    Tpss,
    RevTpss,
    ModTpss,
}

impl TpssVariant {
    pub fn id(&self) -> i32 {
        match self {
            Self::Tpss => 202,
            Self::RevTpss => 212,
            Self::ModTpss => 245,
        }
    }

    pub fn params(&self) -> (f64, f64, f64, f64, f64, i32) {
        match self {
            Self::Tpss => (0.40, 1.59096, 1.537, 0.8040, 0.21951, 2),
            Self::RevTpss => (0.40, 2.35203946, 2.16769874, 0.8040, 0.14, 3),
            Self::ModTpss => (0.40, 1.38496, 1.37, 0.8040, 0.252, 2),
        }
    }
}

#[derive(Debug, Clone)]
pub struct TpssExchange {
    spin: Spin,
    variant: TpssVariant,
    b: f64,
    c: f64,
    e: f64,
    sqrt_e: f64,
    kappa: f64,
    mu: f64,
    z_exp: i32,
}

impl TpssExchange {
    pub fn new(spin: Spin) -> Self {
        Self::new_with_variant(spin, TpssVariant::Tpss)
    }

    pub fn new_with_variant(spin: Spin, variant: TpssVariant) -> Self {
        let (b, c, e, kappa, mu, z_exp) = variant.params();
        Self {
            spin,
            variant,
            b,
            c,
            e,
            sqrt_e: e.sqrt(),
            kappa,
            mu,
            z_exp,
        }
    }

    pub fn new_revtpss(spin: Spin) -> Self {
        Self::new_with_variant(spin, TpssVariant::RevTpss)
    }

    pub fn with_params(spin: Spin, b: f64, c: f64, e: f64, kappa: f64, mu: f64) -> Self {
        Self {
            spin,
            variant: TpssVariant::Tpss,
            b,
            c,
            e,
            sqrt_e: e.sqrt(),
            kappa,
            mu,
            z_exp: 2,
        }
    }

    pub fn new_modtpss(spin: Spin) -> Self {
        Self::new_with_variant(spin, TpssVariant::ModTpss)
    }

    #[inline(always)]
    fn fx_dv(&self, xs2: DualVec<3>, ts: DualVec<3>) -> DualVec<3> {
        let p = X2S_SPIN_SQ * xs2;
        let alpha = (ts - 0.125 * xs2) / K_FACTOR_C;
        let z = xs2 / (8.0 * ts);
        let z2 = z * z;
        let z_ff = if self.z_exp == 3 { z2 * z } else { z2 };

        let qb = (9.0 / 20.0) * (alpha - 1.0) / (1.0 + self.b * alpha * (alpha - 1.0)).sqrt()
            + (2.0 / 3.0) * p;
        let one_p_z2 = 1.0 + z2;
        let zproot = p * (0.5 * (9.0 / (1600.0 * X2S_SPIN_SQ * X2S_SPIN_SQ * ts * ts) + 1.0)).sqrt();

        let fxnum = (MU_GE + self.c * z_ff / (one_p_z2 * one_p_z2)) * p
            + (146.0 / 2025.0) * qb * qb
            - (73.0 / 405.0) * qb * zproot
            + (MU_GE * MU_GE / self.kappa) * p * p
            + (18.0 / 25.0) * self.sqrt_e * MU_GE * z2
            + (self.e * self.mu) * p * p * p;

        let fxden = (1.0 + self.sqrt_e * p).powi(2);
        let fx = fxnum / fxden;
        1.0 + self.kappa * fx / (self.kappa + fx)
    }
}

impl Functional for TpssExchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.variant.id()).expect("TPSS exchange functional info")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for TpssExchange {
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
            vl.fill(0.0);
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
