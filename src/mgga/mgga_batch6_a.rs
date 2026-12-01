//! Batch MGGA-6 Group A (9 functionals):
//! - GDME (lapl + tau): `XC_MGGA_X_GDME_NV` (687), `XC_MGGA_X_GDME_0` (689),
//!   `XC_MGGA_X_GDME_KOS` (690), `XC_MGGA_X_GDME_VT` (691)
//! - `XC_MGGA_X_FT98` (319, lapl + tau)
//! - `XC_MGGA_X_JK` (256, lapl-only)
//! - `XC_MGGA_XC_ZLP` (42, lapl-only)
//! - `XC_MGGA_XC_CC06` (229, lapl-only)
//! - `XC_MGGA_XC_LP90` (564, lapl-only)

use std::f64::consts::PI;

use crate::autodiff::DualVec;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{MIN_DENSITY, RS_FACTOR, X2S_SPIN_SQ, X_FACTOR_C};
use crate::lda::pw92::PARAMS_PW;
use crate::mgga::common::{
    eval_mgga_lapl_no_fhc_dualvec, eval_mgga_x_lapl, eval_mgga_x_lapl_tau, f_zeta_dv, g_pw92_dv,
    rs_3d_dv,
};
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MggaBatch6AVariant {
    GdmeNv,
    Gdme0,
    GdmeKos,
    GdmeVt,
    Ft98,
    Jk,
    Zlp,
    Cc06,
    Lp90,
}

impl MggaBatch6AVariant {
    pub fn id(self) -> i32 {
        match self {
            Self::GdmeNv => ids::XC_MGGA_X_GDME_NV,
            Self::Gdme0 => ids::XC_MGGA_X_GDME_0,
            Self::GdmeKos => ids::XC_MGGA_X_GDME_KOS,
            Self::GdmeVt => ids::XC_MGGA_X_GDME_VT,
            Self::Ft98 => ids::XC_MGGA_X_FT98,
            Self::Jk => ids::XC_MGGA_X_JK,
            Self::Zlp => ids::XC_MGGA_XC_ZLP,
            Self::Cc06 => ids::XC_MGGA_XC_CC06,
            Self::Lp90 => ids::XC_MGGA_XC_LP90,
        }
    }
}

#[derive(Debug, Clone)]
pub struct MggaBatch6A {
    spin: Spin,
    variant: MggaBatch6AVariant,
}

impl MggaBatch6A {
    pub fn new(spin: Spin, variant: MggaBatch6AVariant) -> Self {
        Self { spin, variant }
    }

    pub fn from_id(id: i32, spin: Spin) -> Option<Self> {
        let variant = match id {
            ids::XC_MGGA_X_GDME_NV => MggaBatch6AVariant::GdmeNv,
            ids::XC_MGGA_X_GDME_0 => MggaBatch6AVariant::Gdme0,
            ids::XC_MGGA_X_GDME_KOS => MggaBatch6AVariant::GdmeKos,
            ids::XC_MGGA_X_GDME_VT => MggaBatch6AVariant::GdmeVt,
            ids::XC_MGGA_X_FT98 => MggaBatch6AVariant::Ft98,
            ids::XC_MGGA_X_JK => MggaBatch6AVariant::Jk,
            ids::XC_MGGA_XC_ZLP => MggaBatch6AVariant::Zlp,
            ids::XC_MGGA_XC_CC06 => MggaBatch6AVariant::Cc06,
            ids::XC_MGGA_XC_LP90 => MggaBatch6AVariant::Lp90,
            _ => return None,
        };
        Some(Self::new(spin, variant))
    }
}

#[inline(always)]
fn fx_gdme(u: DualVec<4>, t: DualVec<4>, a: f64, aa: f64, bb: f64) -> DualVec<4> {
    let pi3 = 3.0 * PI * PI;
    let at = (aa + 0.6 * bb) * 2.0_f64.cbrt() / (X_FACTOR_C * pi3.powf(2.0 / 3.0));
    let bt = bb / (X_FACTOR_C * 2.0_f64.cbrt() * pi3.powf(4.0 / 3.0));
    at + bt * ((a * a - a + 0.5) * u - 2.0 * t)
}

#[inline(always)]
fn fx_ft98(xs2: DualVec<4>, u: DualVec<4>) -> DualVec<4> {
    const A: f64 = 0.00528014;
    const B: f64 = 0.00003904539;
    const A1: f64 = 2.816049;
    const A2: f64 = 0.879058;
    const B1: f64 = 0.398773;
    const B2: f64 = 66.364138;

    let xi = xs2;
    let chi = u;
    let f1 = (1.0 + A1 * xi).sqrt() / (1.0 + B1 * xi).powf(0.75);
    let diff = xi - chi;
    let q1 = (diff * diff) / (1.0 + xi).powi(2);
    let q3 = xi * xi - chi * chi - B2;
    let q20 = if q3.val < -1.0 {
        let inv = 1.0 / q3;
        -(1.0 + (1.0 + inv * inv).sqrt()) * q3
    } else if q3.val <= 1.0 {
        (1.0 + q3 * q3).sqrt() - q3
    } else {
        let inv = 1.0 / q3;
        inv / (1.0 + (1.0 + inv * inv).sqrt())
    };
    let q2 = ((B2 * B2 + 1.0).sqrt() - B2) * q20;
    let f2 = (1.0 + A2 * q1) * (1.0 + q2) / (1.0 + (2.0_f64.cbrt() - 1.0) * q2).powi(3);
    let num = 1.0 + A * f1 * xi + B * f2 * diff * diff;
    let den = 1.0 + 36.0 * X_FACTOR_C * X_FACTOR_C * B * xi;
    (num / den).sqrt()
}

#[inline(always)]
fn fx_jk(p: DualVec<3>, q: DualVec<3>) -> DualVec<3> {
    const BETA: f64 = 0.0586;
    const GAMMA: f64 = 6.0;
    let xs2 = p / X2S_SPIN_SQ;
    let u = q / X2S_SPIN_SQ;
    let x_asinh_x = if xs2.val <= 0.0 {
        DualVec::constant(0.0)
    } else {
        let x = xs2.sqrt();
        x * x.asinh()
    };
    let b88_m1 = (BETA / X_FACTOR_C) * xs2 / (1.0 + GAMMA * BETA * x_asinh_x);
    1.0 + b88_m1 * xs2 / (3.0 * xs2 - 2.0 * u)
}

#[inline(always)]
fn x_minus_log1p_dv<const N: usize>(y: DualVec<N>) -> DualVec<N> {
    if y.val.abs() < 1e-4 {
        y * y * (0.5 - y * (1.0 / 3.0 - y * (0.25 - 0.2 * y)))
    } else {
        y - y.ln_1p()
    }
}

#[inline(always)]
fn pw92_std_dv<const N: usize>(rs: DualVec<N>, z: DualVec<N>) -> DualVec<N> {
    let e0 = g_pw92_dv(rs, &PARAMS_PW.para);
    let e1 = g_pw92_dv(rs, &PARAMS_PW.ferro);
    let ac = -g_pw92_dv(rs, &PARAMS_PW.alpha);
    let fz = f_zeta_dv(z);
    let fpp0 = 1.709921;
    let z4 = z.powi(4);
    e0 + ac * (fz / fpp0) * (1.0 - z4) + (e1 - e0) * fz * z4
}

#[inline(always)]
fn eval_zlp_lp90_cc06_dv<const N: usize>(
    ra: DualVec<N>,
    rb: DualVec<N>,
    saa: DualVec<N>,
    sab: DualVec<N>,
    sbb: DualVec<N>,
    la: DualVec<N>,
    lb: DualVec<N>,
    variant: MggaBatch6AVariant,
) -> DualVec<N> {
    let rtot = ra + rb;
    let stot = saa + 2.0 * sab + sbb;
    let ltot = la + lb;
    let rs = rs_3d_dv(rtot);
    let r43 = rtot.powf(4.0 / 3.0);
    let r53 = rtot * rtot.powf(2.0 / 3.0);
    let xt2 = stot / (r43 * r43);
    let u_tot = ltot / r53;
    let t_vw = (xt2 - u_tot) / 8.0;

    let exc = match variant {
        MggaBatch6AVariant::Zlp => {
            let c = 0.828432 * RS_FACTOR;
            let d = 2.15509e-2 * RS_FACTOR;
            let k = 2.047107e-3 * RS_FACTOR;
            -(c + d * t_vw) * k * x_minus_log1p_dv(rs / k) / (rs * rs)
        }
        MggaBatch6AVariant::Lp90 => {
            const C0: f64 = 0.80569;
            const D0: f64 = 2.4271e-2;
            const K: f64 = 4.0743e-3;
            -(C0 + D0 * t_vw) / (rs / RS_FACTOR + K)
        }
        MggaBatch6AVariant::Cc06 => {
            let cnst = (3.0 / (4.0 * PI)).powf(2.0 / 3.0);
            let alpha = -0.0007;
            let beta = 0.0080 * cnst;
            let gamma = 0.026 * cnst;
            let z = (ra - rb) / rtot;
            let mut ex = DualVec::constant(0.0);
            if ra.val > MIN_DENSITY {
                ex -= X_FACTOR_C * ra.powf(4.0 / 3.0);
            }
            if rb.val > MIN_DENSITY {
                ex -= X_FACTOR_C * rb.powf(4.0 / 3.0);
            }
            let ec_lda = if z.val == 0.0 && z.der.iter().all(|&d| d == 0.0) {
                g_pw92_dv(rs, &PARAMS_PW.para)
            } else {
                pw92_std_dv(rs, z)
            };
            let exc_lda = ex / rtot + ec_lda;
            exc_lda * (1.0 + (alpha + beta * u_tot) / (1.0 + gamma * u_tot))
        }
        _ => unreachable!(),
    };
    rtot * exc
}

impl Functional for MggaBatch6A {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.variant.id()).expect("MGGA Batch 6A info")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for MggaBatch6A {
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
        let variant = self.variant;
        match variant {
            MggaBatch6AVariant::GdmeNv
            | MggaBatch6AVariant::Gdme0
            | MggaBatch6AVariant::GdmeKos
            | MggaBatch6AVariant::GdmeVt
            | MggaBatch6AVariant::Ft98 => {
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
                    |_r, xs2, u, t| match variant {
                        MggaBatch6AVariant::GdmeNv => {
                            fx_gdme(u, t, 0.5, 9.0 * PI / 4.0, 35.0 * PI / 12.0)
                        }
                        MggaBatch6AVariant::Gdme0 => {
                            fx_gdme(u, t, 0.0, 9.0 * PI / 4.0, 35.0 * PI / 12.0)
                        }
                        MggaBatch6AVariant::GdmeKos => {
                            fx_gdme(u, t, 0.00638, 9.0 * PI / 4.0, 35.0 * PI / 12.0)
                        }
                        MggaBatch6AVariant::GdmeVt => fx_gdme(u, t, 0.0, 7.31275, 5.43182),
                        MggaBatch6AVariant::Ft98 => fx_ft98(xs2, u),
                        _ => unreachable!(),
                    },
                );
            }
            MggaBatch6AVariant::Jk => {
                eval_mgga_x_lapl(
                    self.spin,
                    np,
                    rho,
                    sigma,
                    lapl,
                    zk,
                    vrho,
                    vsigma,
                    vlapl,
                    vtau,
                    fx_jk,
                );
            }
            MggaBatch6AVariant::Zlp | MggaBatch6AVariant::Cc06 | MggaBatch6AVariant::Lp90 => {
                eval_mgga_lapl_no_fhc_dualvec(
                    self.spin,
                    np,
                    rho,
                    sigma,
                    lapl,
                    zk,
                    vrho,
                    vsigma,
                    vlapl,
                    vtau,
                    |r, s, l| {
                        let rh = 0.5 * r;
                        let sh = 0.25 * s;
                        let lh = 0.5 * l;
                        eval_zlp_lp90_cc06_dv(rh, rh, sh, sh, sh, lh, lh, variant)
                    },
                    |ra, rb, saa, sab, sbb, la, lb| {
                        eval_zlp_lp90_cc06_dv(ra, rb, saa, sab, sbb, la, lb, variant)
                    },
                );
            }
        }
    }
}
