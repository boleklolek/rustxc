//! Regularized-Restored SCAN meta-GGA exchange functional (XC_MGGA_X_R2SCAN, ID = 497)
//!
//! References:
//! - J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, and J. Sun, J. Phys. Chem. Lett. 11, 8208 (2020)

use crate::autodiff::DualVec;
use crate::constants::{K_FACTOR_C, MU_GE, X2S_SPIN_SQ};
use crate::mgga::eval_mgga_x_from_fx_xs2_ts;
use crate::traits::{Functional, MggaFunctional};
use crate::types::{DerivativeFlags, Family, FunctionalInfo, Kind, Spin};

pub static R2SCAN_X_INFO: FunctionalInfo = FunctionalInfo {
    id: 497,
    codename: "XC_MGGA_X_R2SCAN",
    name: "r2SCAN (regularized restored SCAN exchange)",
    family: Family::Mgga,
    kind: Kind::Exchange,
    flags: DerivativeFlags {
        exc: true,
        vxc: true,
        fxc: false,
        kxc: false,
        lxc: false,
    },
    references: &[
        "J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, and J. Sun, J. Phys. Chem. Lett. 11, 8208 (2020)",
    ],
    doi: &["10.1021/acs.jpclett.0c02405"],
};

/// Polynomial coefficients for rSCAN/r2SCAN exchange switching function $f_x(\alpha)$ on $[0, 2.5]$,
/// ordered from $\alpha^7$ down to $\alpha^0$ (matching LibXC `rscan_fx`).
pub(crate) const RSCAN_FX: [f64; 8] = [
    -0.023185843322,
    0.234528941479,
    -0.887998041597,
    1.451297044490,
    -0.663086601049,
    -0.4445555,
    -0.667,
    1.0,
];

const SCAN_H0X: f64 = 1.174;
const SCAN_A1: f64 = 4.9479;

#[derive(Debug, Clone)]
pub struct R2scanExchange {
    spin: Spin,
    c1: f64,
    c2: f64,
    d: f64,
    k1: f64,
    eta: f64,
    dp2: f64,
}

impl R2scanExchange {
    pub fn new(spin: Spin) -> Self {
        Self {
            spin,
            c1: 0.667,
            c2: 0.8,
            d: 1.24,
            k1: 0.065,
            eta: 0.001,
            dp2: 0.361,
        }
    }

    pub fn with_eta(spin: Spin, eta: f64) -> Self {
        let mut s = Self::new(spin);
        s.eta = eta;
        s
    }

    #[inline(always)]
    fn f_alpha<const N: usize>(&self, a: DualVec<N>) -> DualVec<N> {
        if a.val <= 0.0 {
            (-self.c1 * a / (1.0 - a)).exp()
        } else if a.val <= 2.5 {
            // Horner evaluation of sum_{i=0..7} RSCAN_FX[7 - i] * a^i
            let mut res = DualVec::constant(RSCAN_FX[0]);
            for &coeff in &RSCAN_FX[1..] {
                res = res * a + coeff;
            }
            res
        } else {
            -self.d * (self.c2 / (1.0 - a)).exp()
        }
    }

    #[inline(always)]
    fn eval_fx<const N: usize>(&self, xs2: DualVec<N>, ts: DualVec<N>) -> DualVec<N> {
        let p = xs2 * X2S_SPIN_SQ;
        let tau_w_red = xs2 * 0.125;
        let alpha = (ts - tau_w_red) / (K_FACTOR_C + self.eta * tau_w_red);

        let cn = 20.0 / 27.0 + self.eta * (5.0 / 3.0);
        let mut c2_sum = 0.0;
        for i in 1..=8 {
            c2_sum += (i as f64) * RSCAN_FX[8 - i];
        }
        let c2_val = -c2_sum * (1.0 - SCAN_H0X);

        let dp2_4 = self.dp2.powi(4);
        let x = (cn * c2_val * (-p * p / dp2_4).exp() + MU_GE) * p;
        let h1x = 1.0 + self.k1 * x / (self.k1 + x);

        let fa = self.f_alpha(alpha);

        // g_x(p) = 1 - exp(-a1 / p^(1/4))
        let gx = if p.val <= 1.0e-22 {
            DualVec::constant(1.0)
        } else {
            let arg = -SCAN_A1 / p.powf(0.25);
            if arg.val < -700.0 {
                DualVec::constant(1.0)
            } else {
                -arg.expm1()
            }
        };

        (h1x + fa * (SCAN_H0X - h1x)) * gx
    }
}

impl Functional for R2scanExchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        &R2SCAN_X_INFO
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for R2scanExchange {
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
            |xs2, ts| self.eval_fx(xs2, ts),
        );
    }
}
