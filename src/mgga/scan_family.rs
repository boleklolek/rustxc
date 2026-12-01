//! Extended SCAN Meta-GGA Family (14 functionals):
//! - r2SCAN01: XC_MGGA_X_R2SCAN01 (645), XC_MGGA_C_R2SCAN01 (642)
//! - rSCAN: XC_MGGA_X_RSCAN (493), XC_MGGA_C_RSCAN (494)
//! - r++SCAN: XC_MGGA_X_RPPSCAN (648), XC_MGGA_C_RPPSCAN (649)
//! - r4SCAN: XC_MGGA_X_R4SCAN (650)
//! - Deorbitalized SCAN-L / revSCAN-L / r2SCAN-L:
//!   XC_MGGA_X_SCANL (700), XC_MGGA_X_REVSCANL (701),
//!   XC_MGGA_X_R2SCANL (718), XC_MGGA_C_R2SCANL (719)
//! - Modified SCAN: XC_MGGA_X_MSCAN (333), XC_MGGA_C_MSCAN (334)
//! - Range-separated r2SCAN: XC_HYB_MGGA_X_WR2SCAN (662)

use std::f64::consts::PI;

use crate::autodiff::DualVec;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{BETA_PBE, GAMMA_PBE, K_FACTOR_C, MIN_DENSITY, MU_GE, X2S_SPIN_SQ, X_FACTOR_C};
use crate::lda::pw92::{Pw92ComponentParams, PARAMS_PW_MOD};
use crate::mgga::mgga_k::pc07_alpha_dv;
use crate::mgga::{
    attenuation_erf_dv, eval_mgga_c_dualvec, eval_mgga_lapl_no_fhc_dualvec,
    eval_mgga_x_from_fx_rho_xs2_ts, f_zeta_dv, f_zeta_k_dv, mphi_dv, pw92_mod_dv, rs_3d_dv,
};
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

const RSCAN_FX: [f64; 8] = [
    -0.023185843322,
    0.234528941479,
    -0.887998041597,
    1.451297044490,
    -0.663086601049,
    -0.4445555,
    -0.667,
    1.0,
];

const RSCAN_FC: [f64; 8] = [
    -0.051848879792,
    0.516884468372,
    -1.915710236206,
    3.061560252175,
    -1.535685604549,
    -0.4352,
    -0.64,
    1.0,
];

const SCAN_H0X: f64 = 1.174;
const SCAN_A1: f64 = 4.9479;
const SCAN_B1C: f64 = 0.0285764;
const SCAN_B2C: f64 = 0.0889;
const SCAN_B3C: f64 = 0.125541;
const SCAN_CHI_INF: f64 = 0.12802585262625815;
const SCAN_G_CNST: f64 = 2.363;
const PC07OPT_A: f64 = 1.784720;
const PC07OPT_B: f64 = 0.258304;

#[inline(always)]
fn eval_horner8<const N: usize>(ff: &[f64; 8], a: DualVec<N>) -> DualVec<N> {
    let mut res = DualVec::constant(ff[0]);
    for &c in &ff[1..] {
        res = res * a + c;
    }
    res
}

/// Original SCAN $f(\alpha)$ (exponential left/right with machine-epsilon cutoffs).
#[inline(always)]
fn scan_f_alpha_dv<const N: usize>(a: DualVec<N>, c1: f64, c2: f64, d: f64) -> DualVec<N> {
    let eps = f64::EPSILON;
    if a.val <= 1.0 {
        let cut = -eps.ln() / (-eps.ln() + c1);
        if a.val > cut {
            DualVec::constant(0.0)
        } else {
            (-c1 * a / (1.0 - a)).exp()
        }
    } else {
        let log_ed = -(eps / d.abs()).ln();
        let cut = (log_ed + c2) / log_ed;
        if a.val < cut {
            DualVec::constant(0.0)
        } else {
            -d * (c2 / (1.0 - a)).exp()
        }
    }
}

/// rSCAN / r++SCAN $f(\alpha)$ (2-branch: polynomial for $a \le 2.5$, exponential for $a > 2.5$).
#[inline(always)]
fn rscan_f_alpha_dv<const N: usize>(a: DualVec<N>, ff: &[f64; 8], c2: f64, d: f64) -> DualVec<N> {
    if a.val <= 2.5 {
        eval_horner8(ff, a)
    } else {
        -d * (c2 / (1.0 - a)).exp()
    }
}

/// r2SCAN / r4SCAN $f(\alpha)$ (3-branch: exponential for $a \le 0$, polynomial for $0 < a \le 2.5$, exponential for $a > 2.5$).
#[inline(always)]
fn r2scan_f_alpha_dv<const N: usize>(
    a: DualVec<N>,
    ff: &[f64; 8],
    c1: f64,
    c2: f64,
    d: f64,
) -> DualVec<N> {
    if a.val <= 0.0 {
        (-c1 * a / (1.0 - a)).exp()
    } else if a.val <= 2.5 {
        eval_horner8(ff, a)
    } else {
        -d * (c2 / (1.0 - a)).exp()
    }
}

#[inline(always)]
fn scan_gx_dv<const N: usize>(p: DualVec<N>) -> DualVec<N> {
    if p.val <= 1.0e-22 {
        DualVec::constant(1.0)
    } else {
        let arg = -SCAN_A1 / p.powf(0.25);
        if arg.val < -700.0 {
            DualVec::constant(1.0)
        } else {
            -arg.expm1()
        }
    }
}

#[inline(always)]
fn scan_y_dv<const N: usize>(p: DualVec<N>, a: DualVec<N>, k1: f64) -> DualVec<N> {
    let b2 = (5913.0_f64 / 405000.0).sqrt();
    let b1 = (511.0 / 13500.0) / (2.0 * b2);
    let b3 = 0.5;
    let b4 = MU_GE * MU_GE / k1 - 1606.0 / 18225.0 - b1 * b1;
    let oma = 1.0 - a;
    let t = b1 * p + b2 * oma * (-b3 * oma * oma).exp();
    MU_GE * p + b4 * p * p * (-b4 * p / MU_GE).exp() + t * t
}

#[inline(always)]
fn scan_h1x_dv<const N: usize>(x: DualVec<N>, k1: f64) -> DualVec<N> {
    1.0 + k1 * x / (k1 + x)
}

#[inline(always)]
fn r2scan_c2_val() -> f64 {
    let mut s = 0.0;
    for i in 1..=8 {
        s += (i as f64) * RSCAN_FX[8 - i];
    }
    -s * (1.0 - SCAN_H0X)
}

#[inline(always)]
fn r2scan_x_dv<const N: usize>(p: DualVec<N>, eta: f64, dp2: f64) -> DualVec<N> {
    let cn = 20.0 / 27.0 + eta * (5.0 / 3.0);
    let c2_val = r2scan_c2_val();
    (cn * c2_val * (-p * p / dp2.powi(4)).exp() + MU_GE) * p
}

#[inline(always)]
fn r2scan_fx_from_p_alpha<const N: usize>(
    p: DualVec<N>,
    alpha: DualVec<N>,
    c1: f64,
    c2: f64,
    d: f64,
    k1: f64,
    eta: f64,
    dp2: f64,
) -> DualVec<N> {
    let x = r2scan_x_dv(p, eta, dp2);
    let h1x = scan_h1x_dv(x, k1);
    let fa = r2scan_f_alpha_dv(alpha, &RSCAN_FX, c1, c2, d);
    (h1x + fa * (SCAN_H0X - h1x)) * scan_gx_dv(p)
}

/// Evaluates spin-separable Laplacian-dependent MGGA exchange functional `F_x(p, q)` (no `tau`).
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn eval_mgga_x_lapl<F>(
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
    fx_fn: F,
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
        -X_FACTOR_C * r43 * fx_fn(p, q)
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

#[derive(Debug, Clone, Copy)]
enum ScanXKind {
    R2scan { eta: f64 },
    Rscan,
    Rppscan { eta: f64 },
    R4scan,
    Scanl { c1: f64, c2: f64, d: f64, k1: f64 },
    R2scanl,
    Mscan,
    Wr2scan { omega: f64, alpha: f64, beta: f64 },
}

#[derive(Debug, Clone)]
pub struct ScanFamilyExchange {
    spin: Spin,
    id: i32,
    kind: ScanXKind,
}

impl ScanFamilyExchange {
    pub fn from_id(id: i32, spin: Spin) -> Option<Self> {
        let kind = match id {
            ids::XC_MGGA_X_R2SCAN01 => ScanXKind::R2scan { eta: 0.01 },
            ids::XC_MGGA_X_RSCAN => ScanXKind::Rscan,
            ids::XC_MGGA_X_RPPSCAN => ScanXKind::Rppscan { eta: 0.001 },
            ids::XC_MGGA_X_R4SCAN => ScanXKind::R4scan,
            ids::XC_MGGA_X_SCANL => ScanXKind::Scanl {
                c1: 0.667,
                c2: 0.8,
                d: 1.24,
                k1: 0.065,
            },
            ids::XC_MGGA_X_REVSCANL => ScanXKind::Scanl {
                c1: 0.607,
                c2: 0.7,
                d: 1.37,
                k1: 0.065,
            },
            ids::XC_MGGA_X_R2SCANL => ScanXKind::R2scanl,
            ids::XC_MGGA_X_MSCAN => ScanXKind::Mscan,
            ids::XC_HYB_MGGA_X_WR2SCAN => ScanXKind::Wr2scan {
                omega: 0.3,
                alpha: 1.0,
                beta: -1.0,
            },
            _ => return None,
        };
        Some(Self { spin, id, kind })
    }

    pub fn with_wr2scan_cam(spin: Spin, omega: f64, alpha: f64, beta: f64) -> Self {
        Self {
            spin,
            id: ids::XC_HYB_MGGA_X_WR2SCAN,
            kind: ScanXKind::Wr2scan { omega, alpha, beta },
        }
    }
}

impl Functional for ScanFamilyExchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.id).expect("SCAN-family exchange ID exists in catalog")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for ScanFamilyExchange {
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
        match self.kind {
            ScanXKind::Scanl { c1, c2, d, k1 } => {
                eval_mgga_x_lapl(self.spin, np, rho, sigma, lapl, zk, vrho, vsigma, vlapl, vtau, |p, q| {
                    let a = pc07_alpha_dv(p, q, PC07OPT_A, PC07OPT_B);
                    let h1x = scan_h1x_dv(scan_y_dv(p, a, k1), k1);
                    let fa = scan_f_alpha_dv(a, c1, c2, d);
                    (h1x * (1.0 - fa) + SCAN_H0X * fa) * scan_gx_dv(p)
                });
            }
            ScanXKind::R2scanl => {
                let eta = 0.001;
                eval_mgga_x_lapl(self.spin, np, rho, sigma, lapl, zk, vrho, vsigma, vlapl, vtau, |p, q| {
                    let a_deorb = pc07_alpha_dv(p, q, PC07OPT_A, PC07OPT_B);
                    let alpha = (K_FACTOR_C * a_deorb) / (K_FACTOR_C + eta * p / (8.0 * X2S_SPIN_SQ));
                    r2scan_fx_from_p_alpha(p, alpha, 0.667, 0.8, 1.24, 0.065, eta, 0.361)
                });
            }
            ScanXKind::Mscan => {
                let eval_mscan = |rtot: DualVec<7>, ra: DualVec<7>, rb: DualVec<7>, stot: DualVec<7>, sab: DualVec<7>, ta: DualVec<7>, tb: DualVec<7>| -> DualVec<7> {
                    let r43 = rtot.powf(4.0 / 3.0);
                    let xt2 = stot / (r43 * r43);
                    let p_tot = xt2 / (4.0 * (3.0 * PI * PI).powf(2.0 / 3.0));
                    let p_mgga = xt2 * X2S_SPIN_SQ;

                    let ra83 = ra.powf(8.0 / 3.0);
                    let rb83 = rb.powf(8.0 / 3.0);
                    let t0_term = if ra.val > MIN_DENSITY { ra * ta } else { DualVec::constant(0.0) };
                    let t1_term = if rb.val > MIN_DENSITY { rb * tb } else { DualVec::constant(0.0) };
                    // n_spin^(8/3) * t_s = n_spin^(8/3) * (tau_s / n_spin^(5/3)) = n_spin * tau_s!
                    let alpha = (t0_term + t1_term - 0.25 * sab) / (K_FACTOR_C * (ra83 + rb83));

                    // LibXC 7.1.2 mSCAN passes p_mgga = X2S^2 * xt^2 to scan_y and p_tot to scan_gx
                    let h1x = scan_h1x_dv(scan_y_dv(p_mgga, alpha, 0.065), 0.065);
                    let fa = scan_f_alpha_dv(alpha, 0.667, 0.8, 1.24);
                    let fx = (h1x * (1.0 - fa) + SCAN_H0X * fa) * scan_gx_dv(p_tot);

                    let ex_a = if ra.val > MIN_DENSITY { -X_FACTOR_C * ra.powf(4.0 / 3.0) } else { DualVec::constant(0.0) };
                    let ex_b = if rb.val > MIN_DENSITY { -X_FACTOR_C * rb.powf(4.0 / 3.0) } else { DualVec::constant(0.0) };
                    (ex_a + ex_b) * fx
                };
                eval_mgga_c_dualvec(
                    self.spin,
                    np,
                    rho,
                    sigma,
                    tau,
                    zk,
                    vrho,
                    vsigma,
                    vtau,
                    |r, s, t| {
                        let r43 = r.powf(4.0 / 3.0);
                        let xt2 = s / (r43 * r43);
                        let p_tot = xt2 / (4.0 * (3.0 * PI * PI).powf(2.0 / 3.0));
                        let p_mgga = xt2 * X2S_SPIN_SQ;
                        let ra = 0.5 * r;
                        let ta = 0.5 * t;
                        let sab = 0.25 * s;
                        let ra83 = ra.powf(8.0 / 3.0);
                        let alpha = (2.0 * ra * ta - 0.25 * sab) / (2.0 * K_FACTOR_C * ra83);
                        let h1x = scan_h1x_dv(scan_y_dv(p_mgga, alpha, 0.065), 0.065);
                        let fa = scan_f_alpha_dv(alpha, 0.667, 0.8, 1.24);
                        let fx = (h1x * (1.0 - fa) + SCAN_H0X * fa) * scan_gx_dv(p_tot);
                        -2.0 * X_FACTOR_C * ra.powf(4.0 / 3.0) * fx
                    },
                    |ra, rb, saa, sab, sbb, ta, tb| {
                        let rtot = ra + rb;
                        let stot = (saa + 2.0 * sab + sbb).max_val(0.0);
                        eval_mscan(rtot, ra, rb, stot, sab, ta, tb)
                    },
                );
            }
            kind => {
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
                    |rho_s, xs2, ts| {
                        let p = xs2 * X2S_SPIN_SQ;
                        match kind {
                            ScanXKind::R2scan { eta } => {
                                let alpha = (ts - xs2 * 0.125) / (K_FACTOR_C + eta * xs2 * 0.125);
                                r2scan_fx_from_p_alpha(p, alpha, 0.667, 0.8, 1.24, 0.065, eta, 0.361)
                            }
                            ScanXKind::Rscan => {
                                let (c2, d, k1, taur, alphar) = (0.8, 1.24, 0.065, 1.0e-4, 1.0e-3);
                                let np53 = rho_s.powf(5.0 / 3.0);
                                let diff = (ts - xs2 * 0.125).max_val(0.0);
                                let a0 = (np53 * diff) / (np53 * K_FACTOR_C + 0.5 * taur);
                                let alpha = (a0 * a0 * a0) / (a0 * a0 + alphar);
                                let h1x = scan_h1x_dv(scan_y_dv(p, alpha, k1), k1);
                                let fa = rscan_f_alpha_dv(alpha, &RSCAN_FX, c2, d);
                                (h1x * (1.0 - fa) + SCAN_H0X * fa) * scan_gx_dv(p)
                            }
                            ScanXKind::Rppscan { eta } => {
                                let (c2, d, k1) = (0.8, 1.24, 0.065);
                                let alpha = (ts - xs2 * 0.125) / (K_FACTOR_C + eta * xs2 * 0.125);
                                let h1x = scan_h1x_dv(scan_y_dv(p, alpha, k1), k1);
                                let fa = rscan_f_alpha_dv(alpha, &RSCAN_FX, c2, d);
                                (h1x * (1.0 - fa) + SCAN_H0X * fa) * scan_gx_dv(p)
                            }
                            ScanXKind::R4scan => {
                                let (c1, c2, d, k1, eta, dp2, dp4, da4) =
                                    (0.667, 0.8, 1.24, 0.065, 0.001, 0.361, 0.802_f64, 0.178);
                                let alpha = (ts - xs2 * 0.125) / (K_FACTOR_C + eta * xs2 * 0.125);
                                let x = r2scan_x_dv(p, eta, dp2);
                                let h1x = scan_h1x_dv(x, k1);
                                let fa = r2scan_f_alpha_dv(alpha, &RSCAN_FX, c1, c2, d);

                                let mut df2 = 0.0;
                                for i in 1..=8 {
                                    df2 += (i as f64) * RSCAN_FX[8 - i];
                                }
                                let mut df4 = 0.0;
                                for i in 2..=8 {
                                    df4 += ((i - 1) * (i - 2)) as f64 * RSCAN_FX[8 - i];
                                }
                                let cn = 20.0 / 27.0 + eta * (5.0 / 3.0);
                                let c2_val = -df2 * (1.0 - SCAN_H0X);
                                let caa = 73.0 / 5000.0 - 0.5 * df4 * (SCAN_H0X - 1.0);
                                let cpa = 511.0 / 13500.0
                                    - (73.0 / 1500.0) * eta
                                    - df2 * (cn * c2_val + MU_GE);
                                let e_term = eta * 0.75 + 2.0 / 3.0;
                                let cpp = (146.0 / 2025.0) * e_term * e_term
                                    - (73.0 / 405.0) * e_term
                                    + (cn * c2_val + MU_GE).powi(2) / k1;

                                let oma = 1.0 - alpha;
                                let a2 = alpha * alpha;
                                let damp = (2.0 * a2 / (1.0 + a2 * a2))
                                    * (-oma * oma / (da4 * da4) - p * p / dp4.powi(4)).exp();
                                let df = (c2_val * (oma - cn * p)
                                    + caa * oma * oma
                                    + cpa * p * oma
                                    + cpp * p * p)
                                    * damp;
                                (h1x + fa * (SCAN_H0X - h1x) + df) * scan_gx_dv(p)
                            }
                            ScanXKind::Wr2scan { omega, alpha: ca, beta: cb } => {
                                let kf = (rho_s * (6.0 * PI * PI)).cbrt();
                                let aa = omega / (2.0 * kf);
                                let a_iso = (ts - xs2 * 0.125) / (K_FACTOR_C + 0.001 * xs2 * 0.125);
                                let fx = r2scan_fx_from_p_alpha(
                                    p, a_iso, 0.667, 0.8, 1.24, 0.065, 0.001, 0.361,
                                );
                                (1.0 - ca - cb) * attenuation_erf_dv(aa) * fx
                            }
                            _ => unreachable!(),
                        }
                    },
                );
            }
        }
    }
}

// ============================================================================
// SCAN-family Correlation (R2SCAN01, RSCAN, RPPSCAN, R2SCANL, MSCAN)
// ============================================================================

#[inline(always)]
fn dg_pw92_drs<const N: usize>(rs: DualVec<N>, p: &Pw92ComponentParams) -> DualVec<N> {
    let rsh = rs.sqrt();
    let q0 = -2.0 * p.a * (1.0 + p.alpha1 * rs);
    let dq0 = -2.0 * p.a * p.alpha1;
    let q1 = 2.0 * p.a * rsh * (p.beta1 + rsh * (p.beta2 + rsh * (p.beta3 + p.beta4 * rsh)));
    let dq1 = p.a * (p.beta1 / rsh + 2.0 * p.beta2 + 3.0 * p.beta3 * rsh + 4.0 * p.beta4 * rs);
    dq0 * (1.0 / q1).ln_1p() - q0 * dq1 / (q1 * (q1 + 1.0))
}

#[inline(always)]
fn dpw92_drs<const N: usize>(rs: DualVec<N>, z: DualVec<N>) -> DualVec<N> {
    let de0 = dg_pw92_drs(rs, &PARAMS_PW_MOD.para);
    let de1 = dg_pw92_drs(rs, &PARAMS_PW_MOD.ferro);
    let dac = -dg_pw92_drs(rs, &PARAMS_PW_MOD.alpha);
    let fz = f_zeta_dv(z);
    let fpp0 = 4.0 / (9.0 * (2.0_f64.cbrt() - 1.0));
    let z4 = z.powi(4);
    de0 + dac * (fz / fpp0) * (1.0 - z4) + (de1 - de0) * fz * z4
}

/// Evaluates SCAN / r2SCAN `ec0` and `ec1` (with `with_r2scan_dy` selecting `dy` term).
#[inline(always)]
fn scan_ec0_ec1<const N: usize>(
    rtot: DualVec<N>,
    z: DualVec<N>,
    stot: DualVec<N>,
    eta: f64,
    with_r2scan_dy: bool,
) -> (DualVec<N>, DualVec<N>) {
    let rs = rs_3d_dv(rtot);
    let phi = mphi_dv(z);
    let phi3 = phi * phi * phi;
    let ds = f_zeta_k_dv(z);

    let r43 = rtot.powf(4.0 / 3.0);
    let xt2 = stot / (r43 * r43);
    let s2 = xt2 / (4.0 * (3.0 * PI * PI).powf(2.0 / 3.0));
    let kf = (3.0 * PI * PI * rtot).cbrt();
    let ks2 = (4.0 / PI) * kf;
    let t2 = stot / (4.0 * phi * phi * ks2 * rtot * rtot);

    let rsh = rs.sqrt();
    let denom0 = 1.0 + SCAN_B2C * rsh + SCAN_B3C * rs;
    let eclda0 = -SCAN_B1C / denom0;
    let one_minus_z12 = 1.0 - z.powi(12);
    let gc = (1.0 - SCAN_G_CNST * (2.0_f64.cbrt() - 1.0) * f_zeta_dv(z)) * one_minus_z12;

    let one_minus_g_inf = -(-0.25 * (4.0 * SCAN_CHI_INF * s2).ln_1p()).expm1();
    let h0 = SCAN_B1C * ((-eclda0 / SCAN_B1C).expm1() * one_minus_g_inf).ln_1p();
    let ec0 = (eclda0 + h0) * gc;

    let elsda1 = pw92_mod_dv(rs, z);
    let mbeta = BETA_PBE * (1.0 + 0.1 * rs) / (1.0 + 0.1778 * rs);
    let pbe_e = (-elsda1 / (GAMMA_PBE * phi3)).expm1();
    let y = mbeta * t2 / (GAMMA_PBE * pbe_e);

    let y_eff = if with_r2scan_dy {
        let declda0_drs = SCAN_B1C * (0.5 * SCAN_B2C / rsh + SCAN_B3C) / (denom0 * denom0);
        let elsda0 = eclda0 * gc;
        let delsda0 = declda0_drs * gc;
        let delsda1 = dpw92_drs(rs, z);
        let mut dfc2 = 0.0;
        for i in 1..=7 {
            dfc2 += (i as f64) * RSCAN_FC[7 - i];
        }
        let dp2_4 = 0.361_f64.powi(4);
        let dy = (dfc2 / (27.0 * GAMMA_PBE * ds * phi3 * pbe_e))
            * (20.0 * rs * (delsda0 - delsda1) - 45.0 * eta * (elsda0 - elsda1))
            * s2
            * (-s2 * s2 / dp2_4).exp();
        y - dy
    } else {
        y
    };

    let one_minus_g = -(-0.25 * (4.0 * y_eff).ln_1p()).expm1();
    let fh = GAMMA_PBE * phi3 * (pbe_e * one_minus_g).ln_1p();
    let ec1 = elsda1 + fh;
    (ec0, ec1)
}

#[derive(Debug, Clone, Copy)]
enum ScanCKind {
    R2scan { eta: f64 },
    Rscan,
    Rppscan { eta: f64 },
    R2scanl,
    Mscan,
}

#[derive(Debug, Clone)]
pub struct ScanFamilyCorrelation {
    spin: Spin,
    id: i32,
    kind: ScanCKind,
}

impl ScanFamilyCorrelation {
    pub fn from_id(id: i32, spin: Spin) -> Option<Self> {
        let kind = match id {
            ids::XC_MGGA_C_R2SCAN01 => ScanCKind::R2scan { eta: 0.01 },
            ids::XC_MGGA_C_RSCAN => ScanCKind::Rscan,
            ids::XC_MGGA_C_RPPSCAN => ScanCKind::Rppscan { eta: 0.001 },
            ids::XC_MGGA_C_R2SCANL => ScanCKind::R2scanl,
            ids::XC_MGGA_C_MSCAN => ScanCKind::Mscan,
            _ => return None,
        };
        Some(Self { spin, id, kind })
    }
}

impl Functional for ScanFamilyCorrelation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.id).expect("SCAN-family correlation ID exists in catalog")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for ScanFamilyCorrelation {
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
        match self.kind {
            ScanCKind::R2scanl => {
                let eta = 0.001;
                let cf_unpol = K_FACTOR_C / 2.0_f64.powf(2.0 / 3.0);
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
                        let r43 = r.powf(4.0 / 3.0);
                        let xt2 = s / (r43 * r43);
                        let ra = 0.5 * r;
                        let sa = 0.25 * s;
                        let la = 0.5 * l;
                        let ra43 = ra.powf(4.0 / 3.0);
                        let ra53 = ra * ra.powf(2.0 / 3.0);
                        let p = (sa / (ra43 * ra43)) * X2S_SPIN_SQ;
                        let q = (la / ra53) * X2S_SPIN_SQ;
                        let a_pc = pc07_alpha_dv(p, q, PC07OPT_A, PC07OPT_B);
                        // For unpolarized: t_total(0, xs2, xs2) == xt2, so residue vanishes!
                        let alpha = (cf_unpol * a_pc) / (cf_unpol + eta * xt2 * 0.125);
                        let (ec0, ec1) = scan_ec0_ec1(r, DualVec::constant(0.0), s, eta, true);
                        let fc = r2scan_f_alpha_dv(alpha, &RSCAN_FC, 0.64, 1.5, 0.7);
                        r * (ec1 + fc * (ec0 - ec1))
                    },
                    |ra, rb, saa, sab, sbb, la, lb| {
                        let rtot = ra + rb;
                        let z = (ra - rb) / rtot;
                        let stot = (saa + 2.0 * sab + sbb).max_val(0.0);
                        let r43 = rtot.powf(4.0 / 3.0);
                        let r53 = rtot * rtot.powf(2.0 / 3.0);
                        let xt2 = stot / (r43 * r43);
                        let ds = f_zeta_k_dv(z);

                        // Compute tau_deorb = sum_s (s_ss / (8 * r_s) + K_FACTOR_C * r_s^(5/3) * pc07_alpha_s)
                        let tau_a = if ra.val > MIN_DENSITY {
                            let ra43 = ra.powf(4.0 / 3.0);
                            let ra53 = ra * ra.powf(2.0 / 3.0);
                            let p = (saa / (ra43 * ra43)) * X2S_SPIN_SQ;
                            let q = (la / ra53) * X2S_SPIN_SQ;
                            saa / (8.0 * ra) + K_FACTOR_C * ra53 * pc07_alpha_dv(p, q, PC07OPT_A, PC07OPT_B)
                        } else {
                            DualVec::constant(0.0)
                        };
                        let tau_b = if rb.val > MIN_DENSITY {
                            let rb43 = rb.powf(4.0 / 3.0);
                            let rb53 = rb * rb.powf(2.0 / 3.0);
                            let p = (sbb / (rb43 * rb43)) * X2S_SPIN_SQ;
                            let q = (lb / rb53) * X2S_SPIN_SQ;
                            sbb / (8.0 * rb) + K_FACTOR_C * rb53 * pc07_alpha_dv(p, q, PC07OPT_A, PC07OPT_B)
                        } else {
                            DualVec::constant(0.0)
                        };
                        let tau_w_red = xt2 * 0.125;
                        let alpha = ((tau_a + tau_b) / r53 - tau_w_red) / (cf_unpol * ds + eta * tau_w_red);
                        let (ec0, ec1) = scan_ec0_ec1(rtot, z, stot, eta, true);
                        let fc = r2scan_f_alpha_dv(alpha, &RSCAN_FC, 0.64, 1.5, 0.7);
                        rtot * (ec1 + fc * (ec0 - ec1))
                    },
                );
            }
            kind => {
                let cf_unpol = K_FACTOR_C / 2.0_f64.powf(2.0 / 3.0);
                eval_mgga_c_dualvec(
                    self.spin,
                    np,
                    rho,
                    sigma,
                    tau,
                    zk,
                    vrho,
                    vsigma,
                    vtau,
                    |r, s, t| {
                        let r43 = r.powf(4.0 / 3.0);
                        let r53 = r * r.powf(2.0 / 3.0);
                        let xt2 = s / (r43 * r43);
                        let ttot_red = t / r53;
                        let tau_w_red = xt2 * 0.125;
                        match kind {
                            ScanCKind::R2scan { eta } => {
                                let alpha = (ttot_red - tau_w_red) / (cf_unpol + eta * tau_w_red);
                                let (ec0, ec1) = scan_ec0_ec1(r, DualVec::constant(0.0), s, eta, true);
                                let fc = r2scan_f_alpha_dv(alpha, &RSCAN_FC, 0.64, 1.5, 0.7);
                                r * (ec1 + fc * (ec0 - ec1))
                            }
                            ScanCKind::Rscan => {
                                let (taur, alphar) = (1.0e-4, 1.0e-3);
                                let diff = (ttot_red - tau_w_red).max_val(0.0);
                                let a0 = (r53 * diff) / (cf_unpol * r53 + taur);
                                let alpha = (a0 * a0 * a0) / (a0 * a0 + alphar);
                                let (ec0, ec1) = scan_ec0_ec1(r, DualVec::constant(0.0), s, 0.0, false);
                                let fc = rscan_f_alpha_dv(alpha, &RSCAN_FC, 1.5, 0.7);
                                r * (ec1 + fc * (ec0 - ec1))
                            }
                            ScanCKind::Rppscan { eta } => {
                                let alpha = (ttot_red - tau_w_red) / (cf_unpol + eta * tau_w_red);
                                let (ec0, ec1) = scan_ec0_ec1(r, DualVec::constant(0.0), s, eta, false);
                                let fc = rscan_f_alpha_dv(alpha, &RSCAN_FC, 1.5, 0.7);
                                r * (ec1 + fc * (ec0 - ec1))
                            }
                            ScanCKind::Mscan => {
                                let ra = 0.5 * r;
                                let ta = 0.5 * t;
                                let sab = 0.25 * s;
                                let ra83 = ra.powf(8.0 / 3.0);
                                let alpha = (2.0 * ra * ta - 0.25 * sab) / (2.0 * K_FACTOR_C * ra83);
                                let (ec0, ec1) = scan_ec0_ec1(r, DualVec::constant(0.0), s, 0.0, false);
                                let fc = scan_f_alpha_dv(alpha, 0.64, 1.5, 0.7);
                                r * (ec1 + fc * (ec0 - ec1))
                            }
                            ScanCKind::R2scanl => unreachable!(),
                        }
                    },
                    |ra, rb, saa, sab, sbb, ta, tb| {
                        let rtot = ra + rb;
                        let z = (ra - rb) / rtot;
                        let stot = (saa + 2.0 * sab + sbb).max_val(0.0);
                        let ttot = ta + tb;
                        let r43 = rtot.powf(4.0 / 3.0);
                        let r53 = rtot * rtot.powf(2.0 / 3.0);
                        let xt2 = stot / (r43 * r43);
                        let ttot_red = ttot / r53;
                        let tau_w_red = xt2 * 0.125;
                        let ds = f_zeta_k_dv(z);
                        match kind {
                            ScanCKind::R2scan { eta } => {
                                let alpha = (ttot_red - tau_w_red) / (cf_unpol * ds + eta * tau_w_red);
                                let (ec0, ec1) = scan_ec0_ec1(rtot, z, stot, eta, true);
                                let fc = r2scan_f_alpha_dv(alpha, &RSCAN_FC, 0.64, 1.5, 0.7);
                                rtot * (ec1 + fc * (ec0 - ec1))
                            }
                            ScanCKind::Rscan => {
                                let (taur, alphar) = (1.0e-4, 1.0e-3);
                                let diff = (ttot_red - tau_w_red).max_val(0.0);
                                let a0 = (r53 * diff) / ((cf_unpol * r53 + taur) * ds);
                                let alpha = (a0 * a0 * a0) / (a0 * a0 + alphar);
                                let (ec0, ec1) = scan_ec0_ec1(rtot, z, stot, 0.0, false);
                                let fc = rscan_f_alpha_dv(alpha, &RSCAN_FC, 1.5, 0.7);
                                rtot * (ec1 + fc * (ec0 - ec1))
                            }
                            ScanCKind::Rppscan { eta } => {
                                let alpha = (ttot_red - tau_w_red) / (cf_unpol * ds + eta * tau_w_red);
                                let (ec0, ec1) = scan_ec0_ec1(rtot, z, stot, eta, false);
                                let fc = rscan_f_alpha_dv(alpha, &RSCAN_FC, 1.5, 0.7);
                                rtot * (ec1 + fc * (ec0 - ec1))
                            }
                            ScanCKind::Mscan => {
                                let ra83 = ra.powf(8.0 / 3.0);
                                let rb83 = rb.powf(8.0 / 3.0);
                                let t0_term = if ra.val > MIN_DENSITY { ra * ta } else { DualVec::constant(0.0) };
                                let t1_term = if rb.val > MIN_DENSITY { rb * tb } else { DualVec::constant(0.0) };
                                let alpha = (t0_term + t1_term - 0.25 * sab) / (K_FACTOR_C * (ra83 + rb83));
                                let (ec0, ec1) = scan_ec0_ec1(rtot, z, stot, 0.0, false);
                                let fc = scan_f_alpha_dv(alpha, 0.64, 1.5, 0.7);
                                rtot * (ec1 + fc * (ec0 - ec1))
                            }
                            ScanCKind::R2scanl => unreachable!(),
                        }
                    },
                );
            }
        }
    }
}
