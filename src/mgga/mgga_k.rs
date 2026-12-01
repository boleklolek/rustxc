//! All 12 Meta-GGA Kinetic Energy Functionals (`XC_MGGA_K_*`):
//! - CSK family: CSK1 (629), CSK4 (630), CSK_LOC1 (631), CSK_LOC4 (632)
//! - Luo-Karasiev family: L04 (617), L06 (618)
//! - Perdew-Constantin 2007 family: PC07 (543), PC07_OPT (634)
//! - Gradient expansions: GEA2 (627), GEA4 (628)
//! - PGSL025 (220), RDA (621)

use crate::autodiff::DualVec;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{K_FACTOR_C, MIN_DENSITY, X2S_SPIN_SQ};
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

/// Evaluates any 3D spin-separable Laplacian-dependent MGGA kinetic functional defined by `F_k(p, q)`
/// where `p = s^2 = X2S_SPIN^2 * sigma_s / rho_s^(8/3)` and `q = X2S_SPIN^2 * lapl_s / rho_s^(5/3)`.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn eval_mgga_k_lapl<F>(
    spin: Spin,
    np: usize,
    rho: &[f64],
    sigma: &[f64],
    lapl: Option<&[f64]>,
    mut zk: Option<&mut [f64]>,
    mut vrho: Option<&mut [f64]>,
    mut vsigma: Option<&mut [f64]>,
    mut vlapl: Option<&mut [f64]>,
    mut vtau: Option<&mut [f64]>,
    fk_fn: F,
) where
    F: Fn(DualVec<3>, DualVec<3>) -> DualVec<3>,
{
    let eval_chan = |r_s: f64, s_s: f64, l_s: f64| -> DualVec<3> {
        if r_s <= MIN_DENSITY {
            return DualVec::constant(0.0);
        }
        let r = DualVec::<3>::var(r_s, 0);
        let s = DualVec::<3>::var(s_s.max(0.0), 1);
        let l = DualVec::<3>::var(l_s, 2);
        let r43 = r.powf(4.0 / 3.0);
        let r53 = r * r.powf(2.0 / 3.0);
        let p = (s / (r43 * r43)) * X2S_SPIN_SQ;
        let q = (l / r53) * X2S_SPIN_SQ;
        K_FACTOR_C * r53 * fk_fn(p, q)
    };

    match spin {
        Spin::Unpolarized => {
            for i in 0..np {
                let r = rho[i];
                if r <= MIN_DENSITY {
                    if let Some(ref mut z) = zk { z[i] = 0.0; }
                    if let Some(ref mut vr) = vrho { vr[i] = 0.0; }
                    if let Some(ref mut vs) = vsigma { vs[i] = 0.0; }
                    if let Some(ref mut vl) = vlapl { vl[i] = 0.0; }
                    if let Some(ref mut vt) = vtau { vt[i] = 0.0; }
                    continue;
                }
                let l = lapl.map_or(0.0, |a| a[i]);
                let e_s = eval_chan(0.5 * r, 0.25 * sigma[i], 0.5 * l);
                if let Some(ref mut z) = zk { z[i] = 2.0 * e_s.val / r; }
                if let Some(ref mut vr) = vrho { vr[i] = e_s.der[0]; }
                if let Some(ref mut vs) = vsigma { vs[i] = 0.5 * e_s.der[1]; }
                if let Some(ref mut vl) = vlapl { vl[i] = e_s.der[2]; }
                if let Some(ref mut vt) = vtau { vt[i] = 0.0; }
            }
        }
        Spin::Polarized => {
            for i in 0..np {
                let ra = rho[2 * i];
                let rb = rho[2 * i + 1];
                let rtot = ra + rb;
                if rtot <= MIN_DENSITY {
                    if let Some(ref mut z) = zk { z[i] = 0.0; }
                    if let Some(ref mut vr) = vrho { vr[2 * i] = 0.0; vr[2 * i + 1] = 0.0; }
                    if let Some(ref mut vs) = vsigma {
                        vs[3 * i] = 0.0;
                        vs[3 * i + 1] = 0.0;
                        vs[3 * i + 2] = 0.0;
                    }
                    if let Some(ref mut vl) = vlapl { vl[2 * i] = 0.0; vl[2 * i + 1] = 0.0; }
                    if let Some(ref mut vt) = vtau { vt[2 * i] = 0.0; vt[2 * i + 1] = 0.0; }
                    continue;
                }
                let la = lapl.map_or(0.0, |a| a[2 * i]);
                let lb = lapl.map_or(0.0, |a| a[2 * i + 1]);
                let ea = eval_chan(ra, sigma[3 * i], la);
                let eb = eval_chan(rb, sigma[3 * i + 2], lb);
                if let Some(ref mut z) = zk { z[i] = (ea.val + eb.val) / rtot; }
                if let Some(ref mut vr) = vrho {
                    vr[2 * i] = ea.der[0];
                    vr[2 * i + 1] = eb.der[0];
                }
                if let Some(ref mut vs) = vsigma {
                    vs[3 * i] = ea.der[1];
                    vs[3 * i + 1] = 0.0;
                    vs[3 * i + 2] = eb.der[1];
                }
                if let Some(ref mut vl) = vlapl {
                    vl[2 * i] = ea.der[2];
                    vl[2 * i + 1] = eb.der[2];
                }
                if let Some(ref mut vt) = vtau {
                    vt[2 * i] = 0.0;
                    vt[2 * i + 1] = 0.0;
                }
            }
        }
    }
}

/// PC07 / PC07opt iso-orbital indicator $\alpha_{\text{PC07}}(p, q; a, b)$, also reused by
/// deorbitalized SCAN-L / revSCAN-L / r2SCAN-L functionals.
#[inline(always)]
pub(crate) fn pc07_alpha_dv<const N: usize>(
    p: DualVec<N>,
    q: DualVec<N>,
    a: f64,
    b: f64,
) -> DualVec<N> {
    let delta = (8.0 / 81.0) * q * q - (1.0 / 9.0) * p * q + (8.0 / 243.0) * p * p;
    let ge4 = 1.0 + (5.0 / 27.0) * p + (20.0 / 9.0) * q + delta;
    let fw = (5.0 / 3.0) * p;
    let one_p_fw = 1.0 + fw;
    let s = (1.0 + (delta * delta) / (one_p_fw * one_p_fw)).sqrt();
    let b_poly = 1.0 - (40.0 / 27.0) * p + (20.0 / 9.0) * q;

    let z = (delta * delta * (1.0 + 2.0 * fw) / (one_p_fw * one_p_fw)
        + 2.0 * delta * b_poly
        + b_poly * b_poly
        + 2.0 * fw * (delta + b_poly))
        / (s * (ge4 + fw * s));

    let zlo = a / 40.0;
    let zhi = a * (39.0 / 40.0);
    let fab = if z.val <= zlo {
        DualVec::constant(0.0)
    } else if z.val >= zhi {
        DualVec::constant(1.0)
    } else {
        let e1 = (-a / z).exp();
        let e2 = (-a / (a - z)).exp();
        (-a * b / z).exp() * ((1.0 + e2) / (e1 + e2)).powf(b)
    };
    z * fab
}

#[derive(Debug, Clone, Copy)]
enum MggaKineticKind {
    Csk { a: f64, cp: f64, cq: f64 },
    Lk { kappa: f64 },
    Pc07 { a: f64, b: f64 },
    Gea2,
    Gea4,
    Pgslb { mu: f64, beta: f64 },
    Rda,
}

#[derive(Debug, Clone)]
pub struct MggaKinetic {
    spin: Spin,
    id: i32,
    kind: MggaKineticKind,
}

impl MggaKinetic {
    pub fn from_id(id: i32, spin: Spin) -> Option<Self> {
        let kind = match id {
            ids::XC_MGGA_K_CSK1 => MggaKineticKind::Csk {
                a: 1.0,
                cp: 5.0 / 27.0,
                cq: 20.0 / 9.0,
            },
            ids::XC_MGGA_K_CSK4 => MggaKineticKind::Csk {
                a: 4.0,
                cp: 5.0 / 27.0,
                cq: 20.0 / 9.0,
            },
            ids::XC_MGGA_K_CSK_LOC1 => MggaKineticKind::Csk {
                a: 1.0,
                cp: -0.275,
                cq: 2.895,
            },
            ids::XC_MGGA_K_CSK_LOC4 => MggaKineticKind::Csk {
                a: 4.0,
                cp: -0.275,
                cq: 2.895,
            },
            ids::XC_MGGA_K_L04 => MggaKineticKind::Lk { kappa: 0.402 },
            ids::XC_MGGA_K_L06 => MggaKineticKind::Lk { kappa: 0.623 },
            ids::XC_MGGA_K_PC07 => MggaKineticKind::Pc07 { a: 0.5389, b: 3.0 },
            ids::XC_MGGA_K_PC07_OPT => MggaKineticKind::Pc07 {
                a: 1.784720,
                b: 0.258304,
            },
            ids::XC_MGGA_K_GEA2 => MggaKineticKind::Gea2,
            ids::XC_MGGA_K_GEA4 => MggaKineticKind::Gea4,
            ids::XC_MGGA_K_PGSL025 => MggaKineticKind::Pgslb {
                mu: 40.0 / 27.0,
                beta: 0.25,
            },
            ids::XC_MGGA_K_RDA => MggaKineticKind::Rda,
            _ => return None,
        };
        Some(Self { spin, id, kind })
    }
}

impl Functional for MggaKinetic {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.id).expect("MGGA kinetic ID exists in catalog")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for MggaKinetic {
    fn eval_exc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        lapl: Option<&[f64]>,
        _tau: &[f64],
        zk: &mut [f64],
    ) {
        self.eval_exc_vxc(np, rho, sigma, lapl, _tau, Some(zk), None, None, None, None);
    }

    fn eval_exc_vxc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        lapl: Option<&[f64]>,
        _tau: &[f64],
        zk: Option<&mut [f64]>,
        vrho: Option<&mut [f64]>,
        vsigma: Option<&mut [f64]>,
        vlapl: Option<&mut [f64]>,
        vtau: Option<&mut [f64]>,
    ) {
        let kind = self.kind;
        eval_mgga_k_lapl(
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
            |p, q| match kind {
                MggaKineticKind::Csk { a, cp, cq } => {
                    let z = (cp - 5.0 / 3.0) * p + cq * q;
                    let eps = f64::EPSILON;
                    let cut_small = (-eps.ln()).powf(-1.0 / a);
                    let cut_large = (-(1.0 - eps).ln()).powf(-1.0 / a);
                    let zi = if z.val < -cut_large {
                        DualVec::constant(0.0)
                    } else if z.val > -cut_small {
                        z
                    } else {
                        let absz = -z;
                        let absz_a = absz.powf(a);
                        -(-(-1.0 / absz_a).expm1() * absz_a).powf(1.0 / a)
                    };
                    1.0 + (5.0 / 3.0) * p + zi
                }
                MggaKineticKind::Lk { kappa } => {
                    let delta = (8.0 / 81.0) * q * q - (1.0 / 9.0) * p * q + (8.0 / 243.0) * p * p;
                    let t1 = (5.0 / 27.0) * p;
                    let x1 = t1 + delta + t1 * t1 / kappa;
                    let x2 = 2.0 * t1 * delta / kappa + t1 * t1 * t1 / (kappa * kappa);
                    let sat = |u: DualVec<3>| u / (1.0 + u);
                    1.0 + kappa * (sat(x1 / kappa) + sat(x2 / kappa))
                }
                MggaKineticKind::Pc07 { a, b } => (5.0 / 3.0) * p + pc07_alpha_dv(p, q, a, b),
                MggaKineticKind::Gea2 => 1.0 + (5.0 / 27.0) * p + (20.0 / 9.0) * q,
                MggaKineticKind::Gea4 => {
                    1.0 + (5.0 / 27.0) * p
                        + (20.0 / 9.0) * q
                        + (8.0 / 81.0) * q * q
                        - (1.0 / 9.0) * p * q
                        + (8.0 / 243.0) * p * p
                }
                MggaKineticKind::Pgslb { mu, beta } => {
                    (5.0 / 3.0) * p + (-mu * p).exp() + beta * q * q
                }
                MggaKineticKind::Rda => {
                    let (a0, a1, a2, a3) = (0.50616, 3.04121, -0.34567, -1.89738);
                    let (b1, b2, b3) = (1.29691, 0.56184, 0.21944);
                    let (pa, pb, pc) = (46.47662, 18.80658, -0.90346);
                    let k4a = (p * p + pa * q * q).sqrt();
                    let k4b = (p * p + pb * q * q).sqrt();
                    let k2c = p + pc * q;
                    let r1 = k4a / (1.0 + b1 * k4a);
                    let r2 = k4b / (1.0 + b2 * k4b);
                    let r3 = k2c / (1.0 + b3 * k2c);
                    (5.0 / 3.0) * p + a0 + a1 * r1 * r1 + a2 * r2.powi(4) + a3 * r3
                }
            },
        );
    }
}
