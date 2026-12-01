//! Extended MS Meta-GGA Exchange Family (7 functionals):
//! - MS2B (300)
//! - MS-PBE-l (761), rMS-PBE-l (762)
//! - MS-RPBE-l (763), rMS-RPBE-l (764)
//! - MS-B86b-l (765), rMS-B86b-l (766)

use crate::autodiff::DualVec;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{K_FACTOR_C, MU_GE, X2S_SPIN_SQ};
use crate::mgga::eval_mgga_x_from_fx_xs2_ts;
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[inline(always)]
fn ms_fa_dv<const N: usize>(a: DualVec<N>, b: f64) -> DualVec<N> {
    let a_clamped = if a.val > 1.0e6 {
        DualVec::constant(1.0e6)
    } else if a.val < -1.0e6 {
        DualVec::constant(-1.0e6)
    } else {
        a
    };
    let a2 = a_clamped * a_clamped;
    let a3 = a2 * a_clamped;
    let oma2 = 1.0 - a2;
    (oma2 * oma2 * oma2) / (1.0 + a3 + b * a3 * a3)
}

#[derive(Debug, Clone, Copy)]
enum MsExtKind {
    Ms2b { kappa: f64, c: f64, b: f64 },
    MsPbeL { kappa: f64, c: f64, b: f64, eta: f64 },
    MsRpbeL { kappa: f64, c: f64, b: f64, eta: f64 },
    MsB86bL { kappa: f64, c: f64, b: f64, eta: f64 },
}

#[derive(Debug, Clone)]
pub struct MsFamilyExchange {
    spin: Spin,
    id: i32,
    kind: MsExtKind,
}

impl MsFamilyExchange {
    pub fn from_id(id: i32, spin: Spin) -> Option<Self> {
        let kind = match id {
            ids::XC_MGGA_X_MS2B => MsExtKind::Ms2b {
                kappa: 0.504,
                c: 0.14607,
                b: (27.0 * 4.0 - 9.0) / 64.0,
            },
            ids::XC_MGGA_X_MSPBEL => MsExtKind::MsPbeL {
                kappa: 0.804,
                c: 0.1036199,
                b: 1.0,
                eta: 0.0,
            },
            ids::XC_MGGA_X_RMSPBEL => MsExtKind::MsPbeL {
                kappa: 0.804,
                c: 0.1036199,
                b: 1.0,
                eta: 0.001,
            },
            ids::XC_MGGA_X_MSRPBEL => MsExtKind::MsRpbeL {
                kappa: 0.804,
                c: 0.0767086,
                b: 1.0,
                eta: 0.0,
            },
            ids::XC_MGGA_X_RMSRPBEL => MsExtKind::MsRpbeL {
                kappa: 0.804,
                c: 0.0767086,
                b: 1.0,
                eta: 0.001,
            },
            ids::XC_MGGA_X_MSB86BL => MsExtKind::MsB86bL {
                kappa: 0.804,
                c: 0.08809161,
                b: 1.0,
                eta: 0.0,
            },
            ids::XC_MGGA_X_RMSB86BL => MsExtKind::MsB86bL {
                kappa: 0.804,
                c: 0.08809161,
                b: 1.0,
                eta: 0.001,
            },
            _ => return None,
        };
        Some(Self { spin, id, kind })
    }
}

impl Functional for MsFamilyExchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.id).expect("MS-family exchange ID exists in catalog")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for MsFamilyExchange {
    fn eval_exc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        _lapl: Option<&[f64]>,
        tau: &[f64],
        zk: &mut [f64],
    ) {
        self.eval_exc_vxc(np, rho, sigma, None, tau, Some(zk), None, None, None, None);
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
        _vlapl: Option<&mut [f64]>,
        vtau: Option<&mut [f64]>,
    ) {
        let kind = self.kind;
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
            |xs2, ts| {
                let p = xs2 * X2S_SPIN_SQ;
                let ap = MU_GE * p;
                match kind {
                    MsExtKind::Ms2b { kappa, c, b } => {
                        let beta = (ts - xs2 * 0.125) / (ts + K_FACTOR_C);
                        let f0 = 1.0 + kappa * ap / (kappa + ap);
                        let f0_delta = (kappa * kappa * c) / ((kappa + ap + c) * (kappa + ap));
                        f0 + ms_fa_dv(2.0 * beta, b) * f0_delta
                    }
                    MsExtKind::MsPbeL { kappa, c, b, eta } => {
                        let alpha = (ts - xs2 * 0.125) / (K_FACTOR_C + eta * xs2 * 0.125);
                        let f0 = 1.0 + kappa * ap / (kappa + ap);
                        let f0_delta = (kappa * kappa * c) / ((kappa + ap + c) * (kappa + ap));
                        f0 + ms_fa_dv(alpha, b) * f0_delta
                    }
                    MsExtKind::MsRpbeL { kappa, c, b, eta } => {
                        let alpha = (ts - xs2 * 0.125) / (K_FACTOR_C + eta * xs2 * 0.125);
                        let f0 = 1.0 + kappa * (-(-ap / kappa).expm1());
                        let f0_delta = kappa * (-ap / kappa).exp() * (-(-c / kappa).exp_m1());
                        f0 + ms_fa_dv(alpha, b) * f0_delta
                    }
                    MsExtKind::MsB86bL { kappa, c, b, eta } => {
                        let alpha = (ts - xs2 * 0.125) / (K_FACTOR_C + eta * xs2 * 0.125);
                        let f0_0 = 1.0 + ap / (1.0 + ap / kappa).powf(0.8);
                        let f0_c = 1.0 + (ap + c) / (1.0 + (ap + c) / kappa).powf(0.8);
                        f0_0 + ms_fa_dv(alpha, b) * (f0_c - f0_0)
                    }
                }
            },
        );
    }
}
