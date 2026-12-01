//! Local Density Approximation (LDA) functionals

pub mod classic_c;
pub mod erf_x;
pub mod extras_xk;
pub mod ksdt;
pub mod low_dim;
pub mod modern_c;
pub mod pk09;
pub mod pw92;
pub mod pz;
pub mod rc04;
pub mod slater;
pub mod tf;
pub mod vwn;

pub use classic_c::{
    ChachiyoCorrelation, HlCorrelation, Ml1Correlation, RpafCorrelation, SimpleLdaCorrelation,
    WignerCorrelation,
};
pub use erf_x::ErfLdaExchange;
pub use extras_xk::{
    HybLdaBn05, LdaKZp, LdaLp96, LdaX2d, LdaXRel, LdaXScaled, LdaXSloc, LdaXYukawa,
};
pub use ksdt::KsdtXc;
pub use low_dim::{LdaC1dCss, LdaC1dLoos, LdaC2dAmgb, LdaC2dPrm, LdaX1d, LdaXc1dEhwlrg};
pub use modern_c::{EpcCorrelation, PmgbCorrelation, Teter93Xc, ThFlXc, TihXc, W20Correlation, ZlpXc};
pub use pk09::Pk09Correlation;
pub use pw92::Pw92Correlation;
pub use pz::PzCorrelation;
pub use rc04::Rc04Correlation;
pub use slater::SlaterExchange;
pub use tf::ThomasFermiKinetic;
pub use vwn::VwnCorrelation;

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::constants::MIN_DENSITY;
use crate::types::Spin;

/// Generic 3D/2D/1D LDA evaluator from a `Dual` energy-per-particle formula `f(rho_tot, zeta)`.
#[inline(always)]
pub(crate) fn eval_lda_from_rho_zeta<F>(
    spin: Spin,
    np: usize,
    rho: &[f64],
    mut zk: Option<&mut [f64]>,
    mut vrho: Option<&mut [f64]>,
    f: F,
) where
    F: Fn(Dual, Dual) -> Dual,
{
    match spin {
        Spin::Unpolarized => {
            for i in 0..np {
                let r = rho[i];
                if r <= MIN_DENSITY {
                    if let Some(z) = zk.as_deref_mut() { z[i] = 0.0; }
                    if let Some(v) = vrho.as_deref_mut() { v[i] = 0.0; }
                    continue;
                }
                let res = f(Dual::var(r), Dual::constant(0.0));
                if let Some(z) = zk.as_deref_mut() { z[i] = res.val; }
                if let Some(v) = vrho.as_deref_mut() { v[i] = res.val + r * res.der; }
            }
        }
        Spin::Polarized => {
            for i in 0..np {
                let ra = rho[2 * i];
                let rb = rho[2 * i + 1];
                let rtot = ra + rb;
                if rtot <= MIN_DENSITY {
                    if let Some(z) = zk.as_deref_mut() { z[i] = 0.0; }
                    if let Some(v) = vrho.as_deref_mut() { v[2 * i] = 0.0; v[2 * i + 1] = 0.0; }
                    continue;
                }
                let zeta = ((ra - rb) / rtot).clamp(-1.0, 1.0);
                let eps = f(Dual::constant(rtot), Dual::constant(zeta)).val;
                if let Some(z) = zk.as_deref_mut() { z[i] = eps; }
                if let Some(v) = vrho.as_deref_mut() {
                    let da = f(Dual::var(rtot), Dual::new(zeta, (1.0 - zeta) / rtot)).der;
                    let db = f(Dual::var(rtot), Dual::new(zeta, (-1.0 - zeta) / rtot)).der;
                    v[2 * i] = eps + rtot * da;
                    v[2 * i + 1] = eps + rtot * db;
                }
            }
        }
    }
}

/// 3D Wigner-Seitz radius `rs = (3 / (4 pi rho))^(1/3)` in Dual arithmetic.
#[inline(always)]
pub(crate) fn rs_3d_dual(rho: Dual) -> Dual {
    (Dual::constant(3.0 / (4.0 * PI)) / rho).cbrt()
}

/// Safe `(1 + z)^p` in Dual arithmetic that avoids NaN at `z = -1`.
#[inline(always)]
pub(crate) fn opz_pow_dual(z: Dual, p: f64) -> Dual {
    if 1.0 + z.val <= 1e-15 {
        Dual::constant(0.0)
    } else {
        (z + 1.0).powf(p)
    }
}

/// Standard 3D spin interpolation `f_zeta(z) = ((1+z)^(4/3) + (1-z)^(4/3) - 2) / (2^(4/3) - 2)`.
#[inline(always)]
pub(crate) fn f_zeta_dual(z: Dual) -> Dual {
    if z.val == 0.0 && z.der == 0.0 {
        return Dual::constant(0.0);
    }
    let denom = 2.0_f64.powf(4.0 / 3.0) - 2.0;
    (opz_pow_dual(z, 4.0 / 3.0) + opz_pow_dual(-z, 4.0 / 3.0) - 2.0) / denom
}

/// Kinetic spin interpolation `f_zeta_k(z) = 0.5 * ((1+z)^(5/3) + (1-z)^(5/3))`.
#[inline(always)]
pub(crate) fn f_zeta_k_dual(z: Dual) -> Dual {
    if z.val == 0.0 && z.der == 0.0 {
        return Dual::constant(1.0);
    }
    (opz_pow_dual(z, 5.0 / 3.0) + opz_pow_dual(-z, 5.0 / 3.0)) * 0.5
}
