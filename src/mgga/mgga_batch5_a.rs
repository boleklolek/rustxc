//! Batch MGGA-5 Group A (14 functionals):
//! - LTA family: `XC_MGGA_X_LTA` (201), `XC_MGGA_X_TLDA` (685), `XC_MGGA_X_HLTA` (698),
//!   `XC_MGGA_C_HLTAPW` (699)
//! - tau-HCTH / BMK family: `XC_MGGA_X_TAU_HCTH` (205), `XC_HYB_MGGA_X_BMK` (279),
//!   `XC_HYB_MGGA_X_TAU_HCTH` (282)
//! - mBEEF family: `XC_MGGA_X_MBEEF` (249), `XC_MGGA_X_MBEEFVDW` (250)
//! - GX / PBE-GX: `XC_MGGA_X_GX` (575), `XC_MGGA_X_PBE_GX` (576)
//! - EEL: `XC_MGGA_X_EEL` (326)
//! - TH: `XC_MGGA_X_TH` (225)
//! - JS18: `XC_HYB_MGGA_X_JS18` (705)

use std::f64::consts::PI;

use crate::autodiff::DualVec;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{
    GL16_W, GL16_X, K_FACTOR_C, MIN_DENSITY, MU_GE, X2S_SPIN_SQ, X_FACTOR_C,
};
use crate::lda::pw92::PARAMS_PW;
use crate::mgga::common::{
    attenuation_erf_dv, eval_mgga_c_dualvec, eval_mgga_x_from_fx_rho_xs2_ts,
    eval_mgga_x_from_fx_xs2_ts, f_zeta_dv, g_pw92_dv, rs_3d_dv,
};
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

const MBEEF_COEFS: [[f64; 8]; 8] = [
    [
        1.18029330e+00, 8.53027860e-03, -1.02312143e-01, 6.85757490e-02,
        -6.61294786e-03, -2.84176163e-02, 5.54283363e-03, 3.95434277e-03,
    ],
    [
        -1.98479086e-03, 1.00339208e-01, -4.34643460e-02, -1.82177954e-02,
        1.62638575e-02, -8.84148272e-03, -9.57417512e-03, 9.40675747e-03,
    ],
    [
        6.37590839e-03, -8.79090772e-03, -1.50103636e-02, 2.80678872e-02,
        -1.82911291e-02, -1.88495102e-02, 1.69805915e-07, -2.76524680e-07,
    ],
    [
        1.44642135e-03, -3.03347141e-03, 2.93253041e-03, -8.45508103e-03,
        6.31891628e-03, -8.96771404e-03, -2.65114646e-08, 5.05920757e-08,
    ],
    [
        6.65511484e-04, 1.19130546e-03, 1.82906057e-03, 3.39308972e-03,
        -7.90811707e-08, 1.62238741e-07, -4.16393106e-08, 5.54588743e-08,
    ],
    [
        -1.16063796e-04, 8.22139896e-04, -3.51041030e-04, 8.96739466e-04,
        2.09603871e-08, -3.76702959e-08, 2.36391411e-08, -3.38128188e-08,
    ],
    [
        -5.54173599e-06, -5.14204676e-05, 6.68980219e-09, -2.16860568e-08,
        9.12223751e-09, -1.38472194e-08, 6.94482484e-09, -7.74224962e-09,
    ],
    [
        7.36062570e-07, -9.40351563e-06, -2.23014657e-09, 6.74910119e-09,
        -4.93824365e-09, 8.50272392e-09, -6.91592964e-09, 8.88525527e-09,
    ],
];

const MBEEFVDW_COEFS: [[f64; 5]; 5] = [
    [1.17114923e+00, 1.15594371e-01, -5.32167416e-02, -2.01131648e-02, 1.41417107e-03],
    [-6.76157938e-02, 4.53837246e-02, -2.22650139e-02, 1.92374554e-02, 9.19317034e-07],
    [1.48659502e-02, 3.18024096e-02, -5.21818079e-03, 1.33707403e-07, -5.00749348e-07],
    [1.40794142e-03, -6.08338264e-03, -6.57949254e-07, -5.49909413e-08, 5.74317889e-08],
    [1.41530486e-04, -1.00478906e-07, 2.01895739e-07, 3.97324768e-09, -3.40722258e-09],
];

/// Legendre polynomials `P_0..P_{N-1}(x)` via standard recurrence.
#[inline(always)]
fn legendre_array<const N: usize, const M: usize>(x: DualVec<M>) -> [DualVec<M>; N] {
    let mut p = [DualVec::constant(0.0); N];
    if N > 0 {
        p[0] = DualVec::constant(1.0);
    }
    if N > 1 {
        p[1] = x;
    }
    for k in 2..N {
        let kf = k as f64;
        p[k] = ((2.0 * kf - 1.0) * x * p[k - 1] - (kf - 1.0) * p[k - 2]) / kf;
    }
    p
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MggaBatch5XVariant {
    Lta,
    Tlda,
    Hlta,
    TauHcth,
    HybBmk,
    HybTauHcth,
    Mbeef,
    MbeefVdw,
    Gx,
    PbeGx,
    Eel,
    Th,
    Js18,
}

impl MggaBatch5XVariant {
    pub fn id(self) -> i32 {
        match self {
            Self::Lta => ids::XC_MGGA_X_LTA,
            Self::Tlda => ids::XC_MGGA_X_TLDA,
            Self::Hlta => ids::XC_MGGA_X_HLTA,
            Self::TauHcth => ids::XC_MGGA_X_TAU_HCTH,
            Self::HybBmk => ids::XC_HYB_MGGA_X_BMK,
            Self::HybTauHcth => ids::XC_HYB_MGGA_X_TAU_HCTH,
            Self::Mbeef => ids::XC_MGGA_X_MBEEF,
            Self::MbeefVdw => ids::XC_MGGA_X_MBEEFVDW,
            Self::Gx => ids::XC_MGGA_X_GX,
            Self::PbeGx => ids::XC_MGGA_X_PBE_GX,
            Self::Eel => ids::XC_MGGA_X_EEL,
            Self::Th => ids::XC_MGGA_X_TH,
            Self::Js18 => ids::XC_HYB_MGGA_X_JS18,
        }
    }
}

#[derive(Debug, Clone)]
pub struct MggaBatch5Exchange {
    spin: Spin,
    variant: MggaBatch5XVariant,
}

impl MggaBatch5Exchange {
    pub fn new(spin: Spin, variant: MggaBatch5XVariant) -> Self {
        Self { spin, variant }
    }

    pub fn from_id(id: i32, spin: Spin) -> Option<Self> {
        let variant = match id {
            ids::XC_MGGA_X_LTA => MggaBatch5XVariant::Lta,
            ids::XC_MGGA_X_TLDA => MggaBatch5XVariant::Tlda,
            ids::XC_MGGA_X_HLTA => MggaBatch5XVariant::Hlta,
            ids::XC_MGGA_X_TAU_HCTH => MggaBatch5XVariant::TauHcth,
            ids::XC_HYB_MGGA_X_BMK => MggaBatch5XVariant::HybBmk,
            ids::XC_HYB_MGGA_X_TAU_HCTH => MggaBatch5XVariant::HybTauHcth,
            ids::XC_MGGA_X_MBEEF => MggaBatch5XVariant::Mbeef,
            ids::XC_MGGA_X_MBEEFVDW => MggaBatch5XVariant::MbeefVdw,
            ids::XC_MGGA_X_GX => MggaBatch5XVariant::Gx,
            ids::XC_MGGA_X_PBE_GX => MggaBatch5XVariant::PbeGx,
            ids::XC_MGGA_X_EEL => MggaBatch5XVariant::Eel,
            ids::XC_MGGA_X_TH => MggaBatch5XVariant::Th,
            ids::XC_HYB_MGGA_X_JS18 => MggaBatch5XVariant::Js18,
            _ => return None,
        };
        Some(Self::new(spin, variant))
    }
}

#[inline(always)]
fn fx_tau_hcth(xs2: DualVec<3>, ts: DualVec<3>, cxl: [f64; 4], cxnl: [f64; 4]) -> DualVec<3> {
    let gam = 0.004;
    let ux = (gam * xs2) / (1.0 + gam * xs2);
    let gxl = cxl[0] + ux * (cxl[1] + ux * (cxl[2] + ux * cxl[3]));
    let gxnl = cxnl[0] + ux * (cxnl[1] + ux * (cxnl[2] + ux * cxnl[3]));
    let w = (K_FACTOR_C - ts) / (K_FACTOR_C + ts);
    let w2 = w * w;
    let sw = w * (1.0 - w2) * (1.0 - w2);
    gxl + gxnl * sw
}

#[inline(always)]
fn fx_mbeef_generic<const N: usize>(
    xs2: DualVec<3>,
    ts: DualVec<3>,
    coefs: &[[f64; N]; N],
) -> DualVec<3> {
    const K: f64 = 6.5124;
    let p = X2S_SPIN_SQ * xs2;
    let a = (ts - xs2 / 8.0) / K_FACTOR_C;
    let xi = 1.0 - 2.0 * K / (K + p);
    let a2 = a * a;
    let a3 = a2 * a;
    let xj = if a.val > 1e4 {
        DualVec::constant(1.0) - 3.0 / a2
    } else {
        let om_a2 = 1.0 - a2;
        -(om_a2 * om_a2 * om_a2) / (1.0 + a3 * (1.0 + a3))
    };
    let px = legendre_array::<N, 3>(xi);
    let pa = legendre_array::<N, 3>(xj);
    let mut sum = DualVec::constant(0.0);
    for (i, row) in coefs.iter().enumerate() {
        let mut inner = DualVec::constant(0.0);
        for (j, &c) in row.iter().enumerate() {
            inner += c * px[j];
        }
        sum += pa[i] * inner;
    }
    sum
}

#[inline(always)]
fn fx_gx(xs2: DualVec<3>, ts: DualVec<3>, is_pbe_gx: bool) -> DualVec<3> {
    const C0: f64 = 0.827411;
    const C1: f64 = -0.643560;
    const ALPHAINF: f64 = 0.852;
    let cx0 = (4.0 / 3.0) * (2.0 / PI).cbrt();
    let ratio = cx0 / X_FACTOR_C;
    let a = (ts - xs2 / 8.0) / K_FACTOR_C;
    let f_a = if a.val < 1.0 {
        ratio + a * (C0 + C1 * a) / (1.0 + (C0 + C1 - 1.0) * a) * (1.0 - ratio)
    } else {
        1.0 + (1.0 - ALPHAINF) * (1.0 - a) / (1.0 + a)
    };
    if is_pbe_gx {
        f_a / (1.0 + 0.001015549 * xs2)
    } else {
        f_a
    }
}

#[inline(always)]
fn fx_eel(xs2: DualVec<3>, ts: DualVec<3>) -> DualVec<3> {
    const H0X: f64 = 1.174;
    const C: f64 = 4.759279;
    const X0: f64 = 0.14118847627290322299;
    const A0: f64 = 3.0;

    let eel_g = |x: DualVec<3>| -> DualVec<3> {
        if x.val > X0 {
            H0X * (-(-C * (x - X0).powf(-0.25)).expm1())
        } else {
            DualVec::constant(H0X)
        }
    };
    let g_ref_arg = 0.6 * A0 * (1.0 / A0).tanh();
    let g_ref = if g_ref_arg > X0 {
        H0X * (-(-C * (g_ref_arg - X0).powf(-0.25)).exp_m1())
    } else {
        H0X
    };
    let k = (1.0 - H0X) / (g_ref - H0X);

    let p = X2S_SPIN_SQ * xs2;
    let a = (ts - xs2 / 8.0) / K_FACTOR_C;
    let atilde = A0 * (a / A0).tanh();
    let gp = eel_g(p);
    let gpa = eel_g(p + 0.6 * atilde);
    k * (gpa - gp) + gp
}

/// JS18 screened range-separated TM exchange (`XC_HYB_MGGA_X_JS18`, ID 705).
#[inline(always)]
fn eval_attenuation_f123_dv(a: DualVec<3>) -> (DualVec<3>, DualVec<3>, DualVec<3>) {
    if a.val > 0.3 {
        let inv4a2 = DualVec::constant(0.25) / (a * a);
        let mut f1 = DualVec::constant(0.0);
        let mut f2 = DualVec::constant(0.0);
        let mut f3 = DualVec::constant(0.0);
        for k in 0..16 {
            let t = GL16_X[k];
            let wt = GL16_W[k];
            let omt = 1.0 - t;
            let omt2 = omt * omt;
            let ker = -(-(inv4a2 * (t * t))).expm1();
            let w1 = (4.0 / 3.0) * omt2 * (2.0 + t);
            let w2 = 12.0 * t * omt2 * (3.0 - 4.0 * t - 2.0 * t * t);
            let t2 = t * t;
            let w3 = (-8.0 / 7.0)
                * omt2
                * omt2
                * (10.0 * t2 * t2 * t + 40.0 * t2 * t2 + 55.0 * t2 * t + 20.0 * t2 - 16.0 * t
                    - 4.0);
            f1 += ker * (wt * w1);
            f2 += ker * (wt * w2);
            f3 += ker * (wt * w3);
        }
        (f1, f2, f3)
    } else {
        let a2 = a * a;
        let a3 = a2 * a;
        let a4 = a2 * a2;
        let inv2a = DualVec::constant(0.5) / a;
        let e = (-(DualVec::constant(0.25) / a2)).exp();
        let e_m1 = (-(DualVec::constant(0.25) / a2)).expm1();
        let erf_term = inv2a.erf() * PI.sqrt();
        let f1 = 1.0 - a * (erf_term + a * (2.0 - 4.0 * a2) * e_m1 - a) * (8.0 / 3.0);
        let f2 = 1.0
            + a2 * ((20.0 * a2 - 64.0 * a4) * e - 3.0 - 36.0 * a2 + 64.0 * a4
                + 10.0 * a * erf_term)
                * 24.0;
        let a5 = a4 * a;
        let a6 = a4 * a2;
        let a7 = a6 * a;
        let a9 = a7 * a2;
        let f3 = 1.0
            + a * ((-8.0 * a + 256.0 * a3 - 576.0 * a5 + 3840.0 * a7 - 122880.0 * a9) * e
                + 24.0 * a3 * (-35.0 + 224.0 * a2 - 1440.0 * a4 + 5120.0 * a6)
                + 2.0 * erf_term * (60.0 * a2 - 2.0))
                * (8.0 / 7.0);
        (f1, f2, f3)
    }
}

#[inline(always)]
fn fx_js18(rho_s: DualVec<3>, xs2: DualVec<3>, ts: DualVec<3>) -> DualVec<3> {
    const CAM_BETA: f64 = 0.1;
    const CAM_OMEGA: f64 = 0.33;
    const TM_LAMBDA: f64 = 0.6866;
    const TM_BETA: f64 = 79.873;
    const C_LAM: f64 = TM_LAMBDA * TM_LAMBDA - TM_LAMBDA + 0.5;
    const TWO_L_M1_SQ: f64 = (2.0 * TM_LAMBDA - 1.0) * (2.0 * TM_LAMBDA - 1.0);

    let p = X2S_SPIN_SQ * xs2;
    let y = TWO_L_M1_SQ * p;
    let f0 = (1.0 + (700.0 / 27.0) * y + TM_BETA * y * y).powf(0.1);
    let f0_2 = f0 * f0;
    let f0_4 = f0_2 * f0_2;

    // TM DME
    let r = (1.0 - 3.0 * C_LAM) * (K_FACTOR_C - ts) / K_FACTOR_C
        + (595.0 / 54.0) * TWO_L_M1_SQ * p
        - 3.0 * C_LAM * xs2 / (72.0 * K_FACTOR_C);
    let fx_dme = 1.0 / f0_2 + (7.0 / 9.0) * r / f0_4;

    // PJS18 / JS18 DME_SR
    let kf = (6.0 * PI * PI * rho_s).cbrt();
    let a_bar = CAM_OMEGA / (2.0 * kf);
    let a_tilde = (a_bar / f0).max_val(f64::EPSILON.powf(2.0 / 3.0));
    let (f1, f2, f3) = eval_attenuation_f123_dv(a_tilde);
    let g_term = (3.0 * C_LAM * (ts - K_FACTOR_C - xs2 / 72.0) - (ts - K_FACTOR_C)
        + (7.0 / 18.0) * TWO_L_M1_SQ * xs2)
        / K_FACTOR_C;
    let dme_sr = f1 / f0_2 + (7.0 / 9.0) * g_term * f2 / f0_4 + (245.0 / 54.0) * y * f3 / f0_4;

    // TM SC
    let a = (ts - xs2 / 8.0) / K_FACTOR_C;
    let qtilde = (9.0 / 20.0) * (a - 1.0) + (2.0 / 3.0) * p;
    let raw_tratio = xs2 / (8.0 * ts);
    let tratio = if raw_tratio.val >= 1.0 - 1e-14 {
        DualVec::constant(1.0)
    } else {
        raw_tratio
    };
    let fx_sc = (1.0
        + 10.0
            * ((MU_GE + (50.0 / 729.0) * p) * p
                + (146.0 / 2025.0) * qtilde * qtilde
                - (73.0 / 405.0) * qtilde * (0.6 * tratio) * (1.0 - tratio)))
        .powf(0.1);

    let r2 = tratio * tratio;
    let r3 = r2 * tratio;
    let denom = (1.0 + r3).powi(2);
    let w = (r2 + 3.0 * r3) / denom;
    let one_m_w = (1.0 - tratio) * (1.0 + tratio - r3 * (1.0 + tratio + r2)) / denom;

    let att_sc = attenuation_erf_dv(a_bar);
    w * (fx_dme - CAM_BETA * dme_sr) + one_m_w * fx_sc * (1.0 - CAM_BETA * att_sc)
}

impl Functional for MggaBatch5Exchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.variant.id()).expect("MGGA Batch 5A exchange info")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for MggaBatch5Exchange {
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
        let variant = self.variant;
        if variant == MggaBatch5XVariant::Js18 {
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
                fx_js18,
            );
            return;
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
            |xs2, ts| match variant {
                MggaBatch5XVariant::Lta => (ts / K_FACTOR_C).powf(0.8),
                MggaBatch5XVariant::Tlda => (ts / K_FACTOR_C).powf(0.2),
                MggaBatch5XVariant::Hlta => (ts / K_FACTOR_C).powf(0.4),
                MggaBatch5XVariant::TauHcth => fx_tau_hcth(
                    xs2,
                    ts,
                    [1.10734, -1.0534, 6.3491, -2.5531],
                    [0.00110, -0.3041, 6.9543, -0.7235],
                ),
                MggaBatch5XVariant::HybBmk => fx_tau_hcth(
                    xs2,
                    ts,
                    [0.474302, 2.77701, -11.4230, 11.7167],
                    [-0.192212, 4.73936, -26.6188, 22.4891],
                ),
                MggaBatch5XVariant::HybTauHcth => fx_tau_hcth(
                    xs2,
                    ts,
                    [0.86735, 0.3008, 1.2208, 0.1574],
                    [-0.00230, -0.2849, 5.4146, -10.909],
                ),
                MggaBatch5XVariant::Mbeef => fx_mbeef_generic(xs2, ts, &MBEEF_COEFS),
                MggaBatch5XVariant::MbeefVdw => fx_mbeef_generic(xs2, ts, &MBEEFVDW_COEFS),
                MggaBatch5XVariant::Gx => fx_gx(xs2, ts, false),
                MggaBatch5XVariant::PbeGx => fx_gx(xs2, ts, true),
                MggaBatch5XVariant::Eel => fx_eel(xs2, ts),
                MggaBatch5XVariant::Th => {
                    let t2 = 2.0 * ts;
                    (27.0 * PI / (10.0 * t2 * X_FACTOR_C)) * (1.0 + (7.0 / 108.0) * xs2 / t2)
                }
                MggaBatch5XVariant::Js18 => unreachable!(),
            },
        );
    }
}

/// Half-and-half meta-LDAized PW92 correlation (`XC_MGGA_C_HLTAPW`, ID 699).
#[derive(Debug, Clone)]
pub struct HltapwCorrelation {
    spin: Spin,
}

impl HltapwCorrelation {
    pub fn new(spin: Spin) -> Self {
        Self { spin }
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

impl Functional for HltapwCorrelation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(ids::XC_MGGA_C_HLTAPW).expect("HLTAPW correlation info")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for HltapwCorrelation {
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
        const POW: f64 = 0.3; // 3 * 0.5 / 5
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
            |r, _s, t| {
                let rs_chan = 0.5 * r;
                let ts_chan = 0.5 * t / rs_chan.powf(5.0 / 3.0);
                let n_eff = 2.0 * rs_chan * (ts_chan / K_FACTOR_C).powf(POW);
                let eff_rs = rs_3d_dv(n_eff);
                r * g_pw92_dv(eff_rs, &PARAMS_PW.para)
            },
            |ra, rb, _saa, _sab, _sbb, ta, tb| {
                let n_eff_a = if ra.val <= MIN_DENSITY {
                    DualVec::constant(0.0)
                } else {
                    let tsa = ta / ra.powf(5.0 / 3.0);
                    ra * (tsa / K_FACTOR_C).powf(POW)
                };
                let n_eff_b = if rb.val <= MIN_DENSITY {
                    DualVec::constant(0.0)
                } else {
                    let tsb = tb / rb.powf(5.0 / 3.0);
                    rb * (tsb / K_FACTOR_C).powf(POW)
                };
                let n_eff = n_eff_a + n_eff_b;
                let eff_rs = rs_3d_dv(n_eff);
                let eff_z = (n_eff_a - n_eff_b) / n_eff;
                (ra + rb) * pw92_std_dv(eff_rs, eff_z)
            },
        );
    }
}
