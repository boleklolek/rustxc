//! TPSS/PKZB/TM/revTM/rregTM/TPSSloc/LAK meta-GGA correlation functionals (7 functionals):
//! - `XC_MGGA_C_PKZB` (239)
//! - `XC_MGGA_C_TPSSLOC` (247)
//! - `XC_MGGA_C_TM` (251)
//! - `XC_MGGA_C_TPSS_GAUSSIAN` (323)
//! - `XC_MGGA_C_LAK` (345)
//! - `XC_MGGA_C_RREGTM` (391)
//! - `XC_MGGA_C_REVTM` (694)

use std::f64::consts::PI;

use crate::autodiff::DualVec;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{K_FACTOR_C, MIN_DENSITY, MU_GE, RS_FACTOR};
use crate::lda::pw92::PARAMS_PW_MOD;
use crate::mgga::common::{
    eval_mgga_c_dualvec, f_zeta_dv, f_zeta_k_dv, g_pw92_dv, mphi_dv, pw92_mod_dv, rs_3d_dv,
};
use crate::mgga::tpss_tm_x::{lak_gnum2_dv, lak_h0x_mu_ax};
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

const PBE_BETA: f64 = 0.06672455060314922;
const PBE_BETA_GAUSSIAN: f64 = 15.75592 * 0.004235;
const PBE_GAMMA: f64 = (1.0 - std::f64::consts::LN_2) / (PI * PI);
const XC_EPSILON: f64 = f64::EPSILON;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TpssTmCorrelationVariant {
    Pkzb,
    TpssLoc,
    Tm,
    TpssGaussian,
    Lak,
    RregTm,
    RevTm,
}

impl TpssTmCorrelationVariant {
    pub fn id(self) -> i32 {
        match self {
            Self::Pkzb => ids::XC_MGGA_C_PKZB,
            Self::TpssLoc => ids::XC_MGGA_C_TPSSLOC,
            Self::Tm => ids::XC_MGGA_C_TM,
            Self::TpssGaussian => ids::XC_MGGA_C_TPSS_GAUSSIAN,
            Self::Lak => ids::XC_MGGA_C_LAK,
            Self::RregTm => ids::XC_MGGA_C_RREGTM,
            Self::RevTm => ids::XC_MGGA_C_REVTM,
        }
    }
}

#[derive(Debug, Clone)]
pub struct TpssTmCorrelation {
    spin: Spin,
    variant: TpssTmCorrelationVariant,
}

impl TpssTmCorrelation {
    pub fn new(spin: Spin, variant: TpssTmCorrelationVariant) -> Self {
        Self { spin, variant }
    }

    pub fn from_id(id: i32, spin: Spin) -> Option<Self> {
        let variant = match id {
            ids::XC_MGGA_C_PKZB => TpssTmCorrelationVariant::Pkzb,
            ids::XC_MGGA_C_TPSSLOC => TpssTmCorrelationVariant::TpssLoc,
            ids::XC_MGGA_C_TM => TpssTmCorrelationVariant::Tm,
            ids::XC_MGGA_C_TPSS_GAUSSIAN => TpssTmCorrelationVariant::TpssGaussian,
            ids::XC_MGGA_C_LAK => TpssTmCorrelationVariant::Lak,
            ids::XC_MGGA_C_RREGTM => TpssTmCorrelationVariant::RregTm,
            ids::XC_MGGA_C_REVTM => TpssTmCorrelationVariant::RevTm,
            _ => return None,
        };
        Some(Self::new(spin, variant))
    }
}

#[derive(Debug, Clone, Copy)]
enum PbeBetaKind {
    Const(f64),
    RegTpss,
    PbeLoc,
}

/// PBE / regTPSS / PBEloc GGA correlation energy per particle in `DualVec<N>`.
#[inline(always)]
fn pbe_like_c_dv<const N: usize>(
    rho: DualVec<N>,
    zeta: DualVec<N>,
    sigma: DualVec<N>,
    ferro_only: bool,
    beta_kind: PbeBetaKind,
) -> DualVec<N> {
    if rho.val <= MIN_DENSITY {
        return DualVec::constant(0.0);
    }
    let rs = rs_3d_dv(rho);
    let ec_lda = if ferro_only {
        g_pw92_dv(rs, &PARAMS_PW_MOD.ferro)
    } else if zeta.val == 0.0 && zeta.der.iter().all(|&d| d == 0.0) {
        g_pw92_dv(rs, &PARAMS_PW_MOD.para)
    } else {
        pw92_mod_dv(rs, zeta)
    };

    let phi = if ferro_only {
        DualVec::constant(0.5 * 2.0_f64.powf(2.0 / 3.0))
    } else if zeta.val == 0.0 && zeta.der.iter().all(|&d| d == 0.0) {
        DualVec::constant(1.0)
    } else {
        mphi_dv(zeta)
    };
    let phi3 = phi * phi * phi;

    let kf = (rho * (3.0 * PI * PI)).cbrt();
    let ks = (kf * (4.0 / PI)).sqrt();
    let t2 = sigma / (2.0 * phi * ks * rho).powi(2);

    let beta = match beta_kind {
        PbeBetaKind::Const(b) => DualVec::constant(b),
        PbeBetaKind::RegTpss => PBE_BETA * (1.0 + 0.1 * rs) / (1.0 + 0.1778 * rs),
        PbeBetaKind::PbeLoc => 0.0375 + 0.08 * t2 * (-(-rs * rs).expm1()),
    };

    let a_denom = (-ec_lda / (phi3 * PBE_GAMMA)).expm1() * PBE_GAMMA;
    let a = beta / a_denom;
    let at2 = a * t2;
    let f1 = t2 * (1.0 + at2);
    let f2 = (beta / PBE_GAMMA) * f1 / (1.0 + a * f1);
    let fh = phi3 * PBE_GAMMA * f2.ln_1p();
    ec_lda + fh
}

/// Shared TPSS-family correlation (`TPSSLOC`, `TM`, `TPSS_GAUSSIAN`, `REVTM`).
#[inline(always)]
fn eval_tpss_c_unpol(
    rho: DualVec<3>,
    sigma: DualVec<3>,
    tau: DualVec<3>,
    beta_kind: PbeBetaKind,
    d: f64,
    c0_c: [f64; 4],
) -> DualVec<3> {
    let ec_gga = pbe_like_c_dv(rho, DualVec::constant(0.0), sigma, false, beta_kind);
    if tau.val <= MIN_DENSITY {
        return ec_gga;
    }
    let ec_ferro = pbe_like_c_dv(
        0.5 * rho,
        DualVec::constant(1.0),
        0.25 * sigma,
        true,
        beta_kind,
    );
    let ratio = sigma / (8.0 * rho * tau);
    let aux = if ratio.val >= 1.0 {
        DualVec::constant(1.0)
    } else {
        ratio
    };
    let aux2 = aux * aux;
    let aux3 = aux2 * aux;
    let c0 = c0_c[0];
    let f_max = if ec_ferro.val > ec_gga.val {
        ec_ferro
    } else {
        ec_gga
    };
    let f0 = (1.0 + c0 * aux2) * ec_gga - (1.0 + c0) * aux2 * f_max;
    f0 * (1.0 + d * f0 * aux3)
}

#[inline(always)]
fn eval_tpss_c_pol(
    ra: DualVec<7>,
    rb: DualVec<7>,
    saa: DualVec<7>,
    sab: DualVec<7>,
    sbb: DualVec<7>,
    ta: DualVec<7>,
    tb: DualVec<7>,
    beta_kind: PbeBetaKind,
    d: f64,
    c0_c: [f64; 4],
) -> DualVec<7> {
    let rtot = ra + rb;
    let stot = saa + 2.0 * sab + sbb;
    let ttot = ta + tb;
    let z = (ra - rb) / rtot;
    let fully_pol = 1.0 - z.val.abs() <= 1e-12;
    let ec_tot = pbe_like_c_dv(rtot, z, stot, fully_pol, beta_kind);
    if ttot.val <= MIN_DENSITY {
        return ec_tot;
    }

    let c0 = if fully_pol {
        DualVec::constant(c0_c[0] + c0_c[1] + c0_c[2] + c0_c[3])
    } else {
        let z2 = z * z;
        let z4 = z2 * z2;
        let z6 = z4 * z2;
        let c00 = c0_c[0] + c0_c[1] * z2 + c0_c[2] * z4 + c0_c[3] * z6;
        let xi2_num = rb * rb * saa - 2.0 * ra * rb * sab + ra * ra * sbb;
        let xi2_den = rtot.powf(14.0 / 3.0) * (3.0 * PI * PI).powf(2.0 / 3.0);
        let xi2 = xi2_num / xi2_den;
        let opz_m43 = (1.0 + z).powf(-4.0 / 3.0);
        let omz_m43 = (1.0 - z).powf(-4.0 / 3.0);
        let den = 1.0 + 0.5 * xi2 * (opz_m43 + omz_m43);
        c00 / den.powi(4)
    };

    let ratio = stot / (8.0 * rtot * ttot);
    let aux = if ratio.val >= 1.0 {
        DualVec::constant(1.0)
    } else {
        ratio
    };
    let aux2 = aux * aux;
    let aux3 = aux2 * aux;

    let par_s0 = if ra.val <= MIN_DENSITY {
        ec_tot * (ra / rtot)
    } else {
        let ec_s0 = pbe_like_c_dv(ra, DualVec::constant(1.0), saa, true, beta_kind);
        let m0 = if ec_s0.val > ec_tot.val { ec_s0 } else { ec_tot };
        m0 * (ra / rtot)
    };
    let par_s1 = if rb.val <= MIN_DENSITY {
        ec_tot * (rb / rtot)
    } else {
        let ec_s1 = pbe_like_c_dv(rb, DualVec::constant(1.0), sbb, true, beta_kind);
        let m1 = if ec_s1.val > ec_tot.val { ec_s1 } else { ec_tot };
        m1 * (rb / rtot)
    };

    let f0 = (1.0 + c0 * aux2) * ec_tot - (1.0 + c0) * aux2 * (par_s0 + par_s1);
    f0 * (1.0 + d * f0 * aux3)
}

/// PKZB correlation (`XC_MGGA_C_PKZB`, ID 239).
#[inline(always)]
fn eval_pkzb_c_unpol(rho: DualVec<3>, sigma: DualVec<3>, tau: DualVec<3>) -> DualVec<3> {
    const PKZB_C: f64 = 0.53;
    let bk = PbeBetaKind::Const(PBE_BETA);
    let ec_tot = pbe_like_c_dv(rho, DualVec::constant(0.0), sigma, false, bk);
    if tau.val <= MIN_DENSITY {
        return ec_tot;
    }
    let ec_ferro = pbe_like_c_dv(0.5 * rho, DualVec::constant(1.0), 0.25 * sigma, true, bk);
    let r = sigma / (8.0 * rho * tau);
    let r2 = r * r;
    (1.0 + PKZB_C * r2) * ec_tot - (1.0 + PKZB_C) * r2 * ec_ferro
}

#[inline(always)]
fn eval_pkzb_c_pol(
    ra: DualVec<7>,
    rb: DualVec<7>,
    saa: DualVec<7>,
    sab: DualVec<7>,
    sbb: DualVec<7>,
    ta: DualVec<7>,
    tb: DualVec<7>,
) -> DualVec<7> {
    const PKZB_C: f64 = 0.53;
    let bk = PbeBetaKind::Const(PBE_BETA);
    let rtot = ra + rb;
    let stot = saa + 2.0 * sab + sbb;
    let ttot = ta + tb;
    let z = (ra - rb) / rtot;
    let fully_pol = 1.0 - z.val.abs() <= 1e-12;
    let ec_tot = pbe_like_c_dv(rtot, z, stot, fully_pol, bk);
    if ttot.val <= MIN_DENSITY {
        return ec_tot;
    }

    let tw_a = if ra.val <= MIN_DENSITY {
        DualVec::constant(0.0)
    } else {
        saa / (8.0 * ra)
    };
    let tw_b = if rb.val <= MIN_DENSITY {
        DualVec::constant(0.0)
    } else {
        sbb / (8.0 * rb)
    };
    let ratio_tot = (tw_a + tw_b) / ttot;
    let perp = (1.0 + PKZB_C * ratio_tot * ratio_tot) * ec_tot;

    let par_a = if ra.val <= MIN_DENSITY || ta.val <= MIN_DENSITY {
        DualVec::constant(0.0)
    } else {
        let ra_ratio = tw_a / ta;
        let ec_a = pbe_like_c_dv(ra, DualVec::constant(1.0), saa, true, bk);
        ra_ratio * ra_ratio * (ra / rtot) * ec_a
    };
    let par_b = if rb.val <= MIN_DENSITY || tb.val <= MIN_DENSITY {
        DualVec::constant(0.0)
    } else {
        let rb_ratio = tw_b / tb;
        let ec_b = pbe_like_c_dv(rb, DualVec::constant(1.0), sbb, true, bk);
        rb_ratio * rb_ratio * (rb / rtot) * ec_b
    };

    perp - (1.0 + PKZB_C) * (par_a + par_b)
}

/// SCAN single-orbital correlation branch `scan_e0_p(rs, z, s2)` used by `rregTM`.
#[inline(always)]
fn scan_e0_dv<const N: usize>(rs: DualVec<N>, z: DualVec<N>, s2: DualVec<N>) -> DualVec<N> {
    const B1C: f64 = 0.0285764;
    const B2C: f64 = 0.0889;
    const B3C: f64 = 0.125541;
    const CHI_INF: f64 = 0.12802585262625815;
    const G_CNST: f64 = 2.363;

    let ec_lda0 = -B1C / (1.0 + B2C * rs.sqrt() + B3C * rs);
    let w0 = (-ec_lda0 / B1C).expm1();
    let one_m_g = -(-0.25 * (4.0 * CHI_INF * s2).ln_1p()).expm1();
    let h0 = B1C * (w0 * one_m_g).ln_1p();
    let gc = (1.0 - G_CNST * (2.0_f64.cbrt() - 1.0) * f_zeta_dv(z)) * (1.0 - z.powi(12));
    (ec_lda0 + h0) * gc
}

/// Revised regTM correlation (`XC_MGGA_C_RREGTM`, ID 391).
#[inline(always)]
fn eval_rregtm_c_dv<const N: usize>(
    rtot: DualVec<N>,
    z: DualVec<N>,
    stot: DualVec<N>,
    ttot: DualVec<N>,
) -> DualVec<N> {
    const GAMMA1: f64 = 0.2;
    let rs = rs_3d_dv(rtot);
    let kf = (3.0 * PI * PI * rtot).cbrt();
    let ks = (4.0 * kf / PI).sqrt();
    let s2 = stot / (4.0 * kf * kf * rtot * rtot);
    let e0 = scan_e0_dv(rs, z, s2);

    // SCAN e1 (gga_c_scan_e0): RegTPSS beta(rs) with g = (1 + 4*A*t^2)^(-1/4)
    let fully_pol = 1.0 - z.val.abs() <= 1e-12;
    let ec_lda = if fully_pol {
        g_pw92_dv(rs, &PARAMS_PW_MOD.ferro)
    } else if z.val == 0.0 && z.der.iter().all(|&d| d == 0.0) {
        g_pw92_dv(rs, &PARAMS_PW_MOD.para)
    } else {
        pw92_mod_dv(rs, z)
    };
    let phi = if fully_pol {
        DualVec::constant(0.5 * 2.0_f64.powf(2.0 / 3.0))
    } else if z.val == 0.0 && z.der.iter().all(|&d| d == 0.0) {
        DualVec::constant(1.0)
    } else {
        mphi_dv(z)
    };
    let phi3 = phi * phi * phi;
    let t2 = stot / (2.0 * phi * ks * rtot).powi(2);
    let beta = PBE_BETA * (1.0 + 0.1 * rs) / (1.0 + 0.1778 * rs);
    let w1 = (-ec_lda / (PBE_GAMMA * phi3)).expm1();
    let a_scan = beta / (PBE_GAMMA * w1);
    let one_m_g1 = -(-0.25 * (4.0 * a_scan * t2).ln_1p()).expm1();
    let e1 = ec_lda + PBE_GAMMA * phi3 * (w1 * one_m_g1).ln_1p();

    let tau_unif = (K_FACTOR_C / 2.0_f64.powf(2.0 / 3.0)) * rtot.powf(5.0 / 3.0) * f_zeta_k_dv(z);
    let tau_w = stot / (8.0 * rtot);
    let a = (ttot - tau_w) / tau_unif;
    let g = (1.0 + GAMMA1) * a / (GAMMA1 + a);
    let g3 = g * g * g;
    let f2 = 3.0 * g3 / (1.0 + g3 + g3 * g3);

    e0 + f2 * (e1 - e0)
}

/// LAK correlation (`XC_MGGA_C_LAK`, ID 345).
#[inline(always)]
fn eval_lak_c_dv<const N: usize>(
    rtot: DualVec<N>,
    z: DualVec<N>,
    stot: DualVec<N>,
    ttot: DualVec<N>,
) -> DualVec<N> {
    let (_, mu_ax) = lak_h0x_mu_ax();
    let mu_a = -0.5 * mu_ax;
    const B1C: f64 = 0.0468;
    const B2C: f64 = 0.205601;
    const CHI_ZERO: f64 = 1.55344;
    const B3C: f64 = 2.85;
    const AC_PAR: f64 = 10.0;
    const G_CNST: f64 = 2.3631;

    let ax_lda = -0.75 * (3.0 / PI).cbrt();
    let ac_const = RS_FACTOR * ax_lda;
    let ct0 = (3.0 * PI * PI / 16.0).powf(2.0 / 3.0);
    let cs0 = -16.0 * PI * (3.0 * PI * PI).cbrt() * 2.568 / (3000.0 * MU_GE);

    let rs = rs_3d_dv(rtot);
    let kf = (3.0 * PI * PI * rtot).cbrt();
    let ks = (4.0 * kf / PI).sqrt();
    let s2 = stot / (4.0 * kf * kf * rtot * rtot);

    let phi = mphi_dv(z);
    let phi3 = phi * phi * phi;
    let t2 = stot / (2.0 * phi * ks * rtot).powi(2);

    // e0
    let eclda0 = -B1C / (1.0 + B2C * rs);
    let w0 = (-eclda0 / B1C).expm1();
    let one_m_g0 = -(-0.25 * (4.0 * CHI_ZERO * s2).ln_1p()).expm1();
    let h0_arg = (1.0 + w0 * one_m_g0).max_val(f64::MIN_POSITIVE);
    let h0 = B1C * h0_arg.ln();
    let gc = (1.0 - G_CNST * (2.0_f64.cbrt() - 1.0) * f_zeta_dv(z)) * (1.0 - z.powi(12));
    let e0 = (eclda0 + h0) * gc;

    // Cma(rs), beta_at, beta_t
    let cma = cs0 * (1.0 + 0.1 * rs.powf(0.65))
        / ((1.0 + 0.065 * rs.powf(0.9)) * (1.0 + 0.03 * rs.powf(1.2)));
    let mu_ac = cma * mu_a - mu_ax;
    let beta_at = -ac_const * mu_ac;
    let mu_sc = MU_GE * (cma * (1.0 + 6.0 * mu_a) - (1.0 + 6.0 * mu_ax));
    let beta_t = (ac_const / ct0) * mu_sc;

    // e1 = f_pw(rs, z) + H1(rs, z, t2)
    let fully_pol = 1.0 - z.val.abs() <= 1e-12;
    let f_pw = if fully_pol {
        g_pw92_dv(rs, &PARAMS_PW_MOD.ferro)
    } else if z.val == 0.0 && z.der.iter().all(|&d| d == 0.0) {
        g_pw92_dv(rs, &PARAMS_PW_MOD.para)
    } else {
        pw92_mod_dv(rs, z)
    };
    let w1 = (-f_pw / (PBE_GAMMA * phi3)).expm1();
    let big_a = beta_t / (PBE_GAMMA * w1);
    let at2 = big_a * t2;
    let one_m_g2 = (at2 * at2) / (1.0 + at2 * at2);

    let h1 = if beta_t.val >= 0.0 {
        let one_m_g1p = -(-0.25 * (4.0 * at2).ln_1p()).expm1();
        let g3p = (1.0 + AC_PAR * at2).max_val(XC_EPSILON).recip();
        let arg = (1.0 + w1 * one_m_g1p * (one_m_g2 + g3p)).max_val(f64::MIN_POSITIVE);
        PBE_GAMMA * phi3 * arg.ln()
    } else {
        let g1m = (1.0 - 4.0 * at2).max_val(XC_EPSILON).powf(-0.25);
        let g3m = (1.0 - (w1 + B3C) * at2).max_val(XC_EPSILON).recip();
        let arg = (1.0 + w1 * (1.0 - g1m) * (one_m_g2 - g3m)).max_val(f64::MIN_POSITIVE);
        PBE_GAMMA * phi3 * arg.ln()
    };
    let e1 = f_pw + h1;

    // 1 - fc(rs, a)
    let f_pw0 = g_pw92_dv(rs, &PARAMS_PW_MOD.para);
    let diff0 = f_pw0 - eclda0;
    let denom0 = if diff0.val > -XC_EPSILON {
        DualVec::constant(-XC_EPSILON)
    } else {
        diff0
    };
    let fc_ge2 = beta_at / denom0;

    let tau_unif = (K_FACTOR_C / 2.0_f64.powf(2.0 / 3.0)) * rtot.powf(5.0 / 3.0) * f_zeta_k_dv(z);
    let tau_w = stot / (8.0 * rtot);
    let a = (ttot - tau_w) / tau_unif;

    let one_m_fc = if a.val < 0.0 {
        let at = (a - 1.0) / (rs * a).max_val(XC_EPSILON);
        -1.0 - (2.0 / PI) * (0.5 * PI * fc_ge2 * at.abs()).atan()
    } else {
        (2.0 / PI) * (2.0 * rs * a).atan2(PI * fc_ge2 * (a - 1.0))
    };

    let gnum2 = lak_gnum2_dv(s2);
    e0 + one_m_fc * (e1 - e0) * gnum2
}

impl Functional for TpssTmCorrelation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.variant.id()).expect("TPSS/TM family correlation info")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for TpssTmCorrelation {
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
                let ec = match variant {
                    TpssTmCorrelationVariant::Pkzb => eval_pkzb_c_unpol(r, s, t),
                    TpssTmCorrelationVariant::TpssLoc => eval_tpss_c_unpol(
                        r,
                        s,
                        t,
                        PbeBetaKind::PbeLoc,
                        4.5,
                        [0.35, 0.87, 0.50, 2.26],
                    ),
                    TpssTmCorrelationVariant::Tm => eval_tpss_c_unpol(
                        r,
                        s,
                        t,
                        PbeBetaKind::Const(PBE_BETA),
                        2.8,
                        [0.0, 0.1, 0.32, 0.0],
                    ),
                    TpssTmCorrelationVariant::TpssGaussian => eval_tpss_c_unpol(
                        r,
                        s,
                        t,
                        PbeBetaKind::Const(PBE_BETA_GAUSSIAN),
                        2.8,
                        [0.53, 0.87, 0.50, 2.26],
                    ),
                    TpssTmCorrelationVariant::RevTm => eval_tpss_c_unpol(
                        r,
                        s,
                        t,
                        PbeBetaKind::RegTpss,
                        2.8,
                        [0.0, 0.1, 0.32, 0.0],
                    ),
                    TpssTmCorrelationVariant::RregTm => {
                        eval_rregtm_c_dv(r, DualVec::constant(0.0), s, t)
                    }
                    TpssTmCorrelationVariant::Lak => eval_lak_c_dv(r, DualVec::constant(0.0), s, t),
                };
                r * ec
            },
            |ra, rb, saa, sab, sbb, ta, tb| {
                let ec = match variant {
                    TpssTmCorrelationVariant::Pkzb => {
                        eval_pkzb_c_pol(ra, rb, saa, sab, sbb, ta, tb)
                    }
                    TpssTmCorrelationVariant::TpssLoc => eval_tpss_c_pol(
                        ra,
                        rb,
                        saa,
                        sab,
                        sbb,
                        ta,
                        tb,
                        PbeBetaKind::PbeLoc,
                        4.5,
                        [0.35, 0.87, 0.50, 2.26],
                    ),
                    TpssTmCorrelationVariant::Tm => eval_tpss_c_pol(
                        ra,
                        rb,
                        saa,
                        sab,
                        sbb,
                        ta,
                        tb,
                        PbeBetaKind::Const(PBE_BETA),
                        2.8,
                        [0.0, 0.1, 0.32, 0.0],
                    ),
                    TpssTmCorrelationVariant::TpssGaussian => eval_tpss_c_pol(
                        ra,
                        rb,
                        saa,
                        sab,
                        sbb,
                        ta,
                        tb,
                        PbeBetaKind::Const(PBE_BETA_GAUSSIAN),
                        2.8,
                        [0.53, 0.87, 0.50, 2.26],
                    ),
                    TpssTmCorrelationVariant::RevTm => eval_tpss_c_pol(
                        ra,
                        rb,
                        saa,
                        sab,
                        sbb,
                        ta,
                        tb,
                        PbeBetaKind::RegTpss,
                        2.8,
                        [0.0, 0.1, 0.32, 0.0],
                    ),
                    TpssTmCorrelationVariant::RregTm => {
                        let rtot = ra + rb;
                        let z = (ra - rb) / rtot;
                        let stot = saa + 2.0 * sab + sbb;
                        let ttot = ta + tb;
                        eval_rregtm_c_dv(rtot, z, stot, ttot)
                    }
                    TpssTmCorrelationVariant::Lak => {
                        let rtot = ra + rb;
                        let z = (ra - rb) / rtot;
                        let stot = saa + 2.0 * sab + sbb;
                        let ttot = ta + tb;
                        eval_lak_c_dv(rtot, z, stot, ttot)
                    }
                };
                (ra + rb) * ec
            },
        );
    }
}
