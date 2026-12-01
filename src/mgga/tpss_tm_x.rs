//! TPSS, PKZB, Tao-Mo (TM/revTM/regTM/sregTM), TASK/mTASK, LAK, and VT84
//! meta-GGA exchange functionals (15 functionals):
//! - `XC_MGGA_X_PKZB` (213)
//! - `XC_MGGA_X_BLOC` (244)
//! - `XC_MGGA_X_RTPSS` (299)
//! - `XC_MGGA_X_LAK` (342)
//! - `XC_MGGA_X_TM` (540)
//! - `XC_MGGA_X_VT84` (541)
//! - `XC_MGGA_X_SA_TPSS` (542)
//! - `XC_MGGA_X_REGTPSS` (603)
//! - `XC_MGGA_X_REGTM` (626)
//! - `XC_MGGA_X_REVTM` (693)
//! - `XC_MGGA_X_TASK` (707)
//! - `XC_MGGA_X_MTASK` (724)
//! - `XC_MGGA_X_SREGTM_V1` (772)
//! - `XC_MGGA_X_SREGTM_V2` (773)
//! - `XC_MGGA_X_SREGTM_V3` (774)

use std::f64::consts::PI;

use crate::autodiff::DualVec;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{K_FACTOR_C, MU_GE, X2S_SPIN_SQ};
use crate::mgga::common::eval_mgga_x_from_fx_xs2_ts;
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

const XC_EPSILON: f64 = f64::EPSILON;
const RECEXP_THR: f64 = 1.0 / 36.043653389117154; // -1.0 / f64::EPSILON.ln()

/// LibXC `m_recexp(x) = exp(-1/x)` with guard at `x <= -1/ln(eps)`.
#[inline(always)]
pub(crate) fn m_recexp_dv<const N: usize>(x: DualVec<N>) -> DualVec<N> {
    if x.val <= RECEXP_THR {
        DualVec::constant(0.0)
    } else {
        (-DualVec::constant(1.0) / x).exp()
    }
}

/// LibXC `m_one_minus_recexp(x) = 1 - exp(-1/x)` with guard at `x <= -1/ln(eps)`.
#[inline(always)]
pub(crate) fn m_one_minus_recexp_dv<const N: usize>(x: DualVec<N>) -> DualVec<N> {
    if x.val <= RECEXP_THR {
        DualVec::constant(1.0)
    } else {
        -(-DualVec::constant(1.0) / x).expm1()
    }
}

/// LibXC `mgga_alpha_p(p, t) = (t - p/(8*X2S^2)) / K_FACTOR_C`.
#[inline(always)]
fn alpha_p<const N: usize>(p: DualVec<N>, t: DualVec<N>) -> DualVec<N> {
    (t - p / (8.0 * X2S_SPIN_SQ)) / K_FACTOR_C
}

/// LibXC `mgga_alpha_safe_p(p, t)` with `xc_reduced_floor = XC_EPSILON^(2/3)`.
#[inline(always)]
fn alpha_safe_p<const N: usize>(p: DualVec<N>, t: DualVec<N>) -> DualVec<N> {
    let floor = XC_EPSILON.powf(2.0 / 3.0);
    let frac = (8.0 * t - p / X2S_SPIN_SQ) / (8.0 * t);
    let frac_safe = if frac.val < floor {
        DualVec::constant(floor)
    } else {
        frac
    };
    (t / K_FACTOR_C) * frac_safe
}

/// Shared TPSS-family `tpss_fx_p` helper (`maple/tpss_x.mpl`).
#[inline(always)]
fn tpss_fx_core<const N: usize>(
    p: DualVec<N>,
    z: DualVec<N>,
    a: DualVec<N>,
    kappa: DualVec<N>,
    zproot: DualVec<N>,
    z_pow_ff: DualVec<N>,
    b: f64,
    c: f64,
    e: f64,
    tpss_mu: f64,
) -> DualVec<N> {
    let qb = (9.0 / 20.0) * (a - 1.0) / (1.0 + b * a * (a - 1.0)).sqrt() + (2.0 / 3.0) * p;
    let z2 = z * z;
    let one_p_z2 = 1.0 + z2;
    let num = (MU_GE + c * z_pow_ff / (one_p_z2 * one_p_z2)) * p
        + (146.0 / 2025.0) * qb * qb
        - (73.0 / 405.0) * qb * zproot
        + (MU_GE * MU_GE) / kappa * p * p
        + 2.0 * e.sqrt() * MU_GE * (9.0 / 25.0) * z2
        + e * tpss_mu * p * p * p;
    let den = (1.0 + e.sqrt() * p).powi(2);
    num / den
}

#[inline(always)]
fn tpss_z_p<const N: usize>(p: DualVec<N>, t: DualVec<N>) -> DualVec<N> {
    p / (8.0 * X2S_SPIN_SQ * t)
}

#[inline(always)]
fn tpss_zp_gen<const N: usize>(p: DualVec<N>, t: DualVec<N>) -> DualVec<N> {
    p * (0.5 * (9.0 / (1600.0 * X2S_SPIN_SQ * X2S_SPIN_SQ * t * t) + 1.0)).sqrt()
}

/// Variants for the 15 Batch MGGA-4 exchange functionals.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TpssTmExchangeVariant {
    Pkzb,
    Bloc,
    Rtpss,
    SaTpss,
    RegTpss,
    Tm,
    RegTm,
    RevTm,
    SregTmV1,
    SregTmV2,
    SregTmV3,
    Task,
    MTask,
    Lak,
    Vt84,
}

impl TpssTmExchangeVariant {
    pub fn id(self) -> i32 {
        match self {
            Self::Pkzb => ids::XC_MGGA_X_PKZB,
            Self::Bloc => ids::XC_MGGA_X_BLOC,
            Self::Rtpss => ids::XC_MGGA_X_RTPSS,
            Self::SaTpss => ids::XC_MGGA_X_SA_TPSS,
            Self::RegTpss => ids::XC_MGGA_X_REGTPSS,
            Self::Tm => ids::XC_MGGA_X_TM,
            Self::RegTm => ids::XC_MGGA_X_REGTM,
            Self::RevTm => ids::XC_MGGA_X_REVTM,
            Self::SregTmV1 => ids::XC_MGGA_X_SREGTM_V1,
            Self::SregTmV2 => ids::XC_MGGA_X_SREGTM_V2,
            Self::SregTmV3 => ids::XC_MGGA_X_SREGTM_V3,
            Self::Task => ids::XC_MGGA_X_TASK,
            Self::MTask => ids::XC_MGGA_X_MTASK,
            Self::Lak => ids::XC_MGGA_X_LAK,
            Self::Vt84 => ids::XC_MGGA_X_VT84,
        }
    }
}

#[derive(Debug, Clone)]
pub struct TpssTmExchange {
    spin: Spin,
    variant: TpssTmExchangeVariant,
}

impl TpssTmExchange {
    pub fn new(spin: Spin, variant: TpssTmExchangeVariant) -> Self {
        Self { spin, variant }
    }

    pub fn from_id(id: i32, spin: Spin) -> Option<Self> {
        let variant = match id {
            ids::XC_MGGA_X_PKZB => TpssTmExchangeVariant::Pkzb,
            ids::XC_MGGA_X_BLOC => TpssTmExchangeVariant::Bloc,
            ids::XC_MGGA_X_RTPSS => TpssTmExchangeVariant::Rtpss,
            ids::XC_MGGA_X_SA_TPSS => TpssTmExchangeVariant::SaTpss,
            ids::XC_MGGA_X_REGTPSS => TpssTmExchangeVariant::RegTpss,
            ids::XC_MGGA_X_TM => TpssTmExchangeVariant::Tm,
            ids::XC_MGGA_X_REGTM => TpssTmExchangeVariant::RegTm,
            ids::XC_MGGA_X_REVTM => TpssTmExchangeVariant::RevTm,
            ids::XC_MGGA_X_SREGTM_V1 => TpssTmExchangeVariant::SregTmV1,
            ids::XC_MGGA_X_SREGTM_V2 => TpssTmExchangeVariant::SregTmV2,
            ids::XC_MGGA_X_SREGTM_V3 => TpssTmExchangeVariant::SregTmV3,
            ids::XC_MGGA_X_TASK => TpssTmExchangeVariant::Task,
            ids::XC_MGGA_X_MTASK => TpssTmExchangeVariant::MTask,
            ids::XC_MGGA_X_LAK => TpssTmExchangeVariant::Lak,
            ids::XC_MGGA_X_VT84 => TpssTmExchangeVariant::Vt84,
            _ => return None,
        };
        Some(Self::new(spin, variant))
    }
}

/// PKZB exchange enhancement factor `F_x(p, t)`.
#[inline(always)]
fn fx_pkzb(p: DualVec<3>, t: DualVec<3>) -> DualVec<3> {
    const A2: f64 = 146.0 / 2025.0;
    const A3: f64 = -73.0 / 405.0;
    const A4: f64 = 0.131957187845257783631757384393;
    const KAPPA: f64 = 0.804;

    let qt = 6.0 * X2S_SPIN_SQ * t - 9.0 / 20.0 - p / 12.0;
    let term = qt + (A3 / (2.0 * A2)) * p;
    let xx = MU_GE * p + A2 * term * term + (A4 - A3 * A3 / (4.0 * A2)) * p * p;
    let y = xx / KAPPA;
    let sat = if y.val.abs() <= 1.0 {
        y / (1.0 + y)
    } else {
        DualVec::constant(1.0) - DualVec::constant(1.0) / (1.0 + y)
    };
    1.0 + KAPPA * sat
}

/// BLOC exchange enhancement factor `F_x(p, t)`.
#[inline(always)]
fn fx_bloc(p: DualVec<3>, t: DualVec<3>) -> DualVec<3> {
    const B: f64 = 0.40;
    const C: f64 = 1.59096;
    const E: f64 = 1.537;
    const KAPPA: f64 = 0.804;
    const MU: f64 = 0.21951;

    let z = tpss_z_p(p, t);
    let a = alpha_p(p, t);
    let ff = DualVec::constant(4.0) - 3.3 * z;
    let z_pow_ff = if z.val <= 0.0 {
        DualVec::constant(0.0)
    } else {
        z.pow_dual(ff)
    };
    let fx = tpss_fx_core(
        p,
        z,
        a,
        DualVec::constant(KAPPA),
        tpss_zp_gen(p, t),
        z_pow_ff,
        B,
        C,
        E,
        MU,
    );
    1.0 + KAPPA * fx / (KAPPA + fx)
}

/// RTPSS (Garza, Bell, Head-Gordon) exchange enhancement factor `F_x(p, t)`.
#[inline(always)]
fn fx_rtpss(p: DualVec<3>, t: DualVec<3>) -> DualVec<3> {
    const B: f64 = 0.40;
    const C: f64 = 1.59096;
    const E: f64 = 1.537;
    const KAPPA: f64 = 0.804;
    const MU: f64 = 0.21951;

    let z = tpss_z_p(p, t);
    let a = alpha_p(p, t);
    let fx = tpss_fx_core(
        p,
        z,
        a,
        DualVec::constant(KAPPA),
        tpss_zp_gen(p, t),
        z * z,
        B,
        C,
        E,
        MU,
    );
    1.0 + KAPPA * (-(-fx / KAPPA).expm1())
}

/// SA-TPSS exchange enhancement factor `F_x(p, t)`.
#[inline(always)]
fn fx_sa_tpss(p: DualVec<3>, t: DualVec<3>) -> DualVec<3> {
    const SA_A: f64 = 2.413;
    const SA_B: f64 = 0.348;
    const B: f64 = 0.40;
    const C: f64 = 1.59096;
    const E: f64 = 1.537;
    const MU: f64 = 0.21951;

    let z = tpss_z_p(p, t);
    let a = alpha_p(p, t);
    let kappa = (2.0 * PI / (3.0 * 5.0_f64.sqrt()))
        * (a + 1.0).sqrt()
        / (SA_A + (a + SA_B).ln()).sqrt();
    let fx = tpss_fx_core(p, z, a, kappa, tpss_zp_gen(p, t), z * z, B, C, E, MU);
    1.0 + kappa * fx / (kappa + fx)
}

/// regTPSS exchange enhancement factor `F_x(p, t)`.
#[inline(always)]
fn fx_regtpss(p: DualVec<3>, t: DualVec<3>) -> DualVec<3> {
    const B: f64 = 0.40;
    const C: f64 = 2.35203946;
    const E: f64 = 2.16769874;
    const KAPPA: f64 = 0.804;
    const MU: f64 = 0.14;
    const REG_C: f64 = 3.0;
    const REG_D: f64 = 1.475;

    let z = tpss_z_p(p, t);
    let a = alpha_p(p, t);
    let k = DualVec::constant(KAPPA);

    let fx = tpss_fx_core(p, z, a, k, tpss_zp_gen(p, t), z * z * z, B, C, E, MU);
    let f_tpss = 1.0 + KAPPA * fx / (KAPPA + fx);

    let zproot_iso = (0.5 * (9.0 / 25.0 + p * p)).sqrt();
    let fx_iso = tpss_fx_core(
        p,
        DualVec::constant(1.0),
        DualVec::constant(0.0),
        k,
        zproot_iso,
        DualVec::constant(1.0),
        B,
        C,
        E,
        MU,
    );
    let f_iso = 1.0 + KAPPA * fx_iso / (KAPPA + fx_iso);

    let one_m_a = 1.0 - a;
    let x_a = 1.0 + (REG_D * a).powi(2);
    let f_a = one_m_a.powi(3) / x_a.powf(1.5);
    let one_m_f_a = if a.val.abs() < 0.5 {
        let sx = x_a.sqrt();
        a * (2.0 + (REG_D * REG_D - 1.0) * a)
            / (sx + one_m_a)
            * (x_a + sx * one_m_a + one_m_a * one_m_a)
            / x_a.powf(1.5)
    } else {
        1.0 - f_a
    };

    let reg_a = f_a * (-REG_C * p).exp();
    let one_m_reg_a = if REG_C * p.val < 1.0 {
        one_m_f_a + f_a * (-(-REG_C * p).expm1())
    } else {
        1.0 - reg_a
    };

    f_tpss * one_m_reg_a + reg_a * f_iso
}

/// Tao-Mo family (`TM`, `revTM`, `regTM`, `sregTM_v1/v2/v3`) exchange enhancement factor.
#[inline(always)]
fn fx_tm_family(p: DualVec<3>, t: DualVec<3>, variant: TpssTmExchangeVariant) -> DualVec<3> {
    const LAMBDA: f64 = 0.6866;
    const BETA: f64 = 79.873;
    const C_LAM: f64 = LAMBDA * LAMBDA - LAMBDA + 0.5;
    const TWO_L_M1_SQ: f64 = (2.0 * LAMBDA - 1.0) * (2.0 * LAMBDA - 1.0);

    let y = TWO_L_M1_SQ * p;
    let f0 = (1.0 + (700.0 / 27.0) * y + BETA * y * y).powf(0.1);
    let r = (1.0 - 3.0 * C_LAM) * (K_FACTOR_C - t) / K_FACTOR_C
        + (595.0 / 54.0) * TWO_L_M1_SQ * p
        - 3.0 * C_LAM * p / (72.0 * X2S_SPIN_SQ * K_FACTOR_C);
    let f0_2 = f0 * f0;
    let fx_dme = 1.0 / f0_2 + (7.0 / 9.0) * r / (f0_2 * f0_2);

    let a = alpha_p(p, t);
    let qtilde = if variant == TpssTmExchangeVariant::RevTm {
        (9.0 / 20.0) * (a - 1.0) / (1.0 + 0.4 * a * (a - 1.0)).sqrt() + (2.0 / 3.0) * p
    } else {
        (9.0 / 20.0) * (a - 1.0) + (2.0 / 3.0) * p
    };

    let raw_tratio = p / (8.0 * X2S_SPIN_SQ * t);
    let std_tratio = if raw_tratio.val >= 1.0 - 1e-14 {
        DualVec::constant(1.0)
    } else {
        raw_tratio
    };

    let sregtm_zrev = |eps_p: f64| -> DualVec<3> {
        let a_pos = if a.val <= 1e-14 {
            DualVec::constant(0.0)
        } else {
            a
        };
        (5.0 * p + eps_p) / (5.0 * p + 3.0 * a_pos + eps_p)
    };

    let (w_arg, sc_tratio) = match variant {
        TpssTmExchangeVariant::Tm | TpssTmExchangeVariant::RevTm => (std_tratio, std_tratio),
        TpssTmExchangeVariant::RegTm => {
            const REG_C: f64 = 3.0;
            const REG_D: f64 = 1.475;
            let f_reg = (1.0 - a).powi(3) / (1.0 + (REG_D * a).powi(2)).powf(1.5) * (-REG_C * p).exp();
            let zp = 1.0 / (1.0 + 0.6 * (a / (p + f_reg)));
            (zp, std_tratio)
        }
        TpssTmExchangeVariant::SregTmV1 => (sregtm_zrev(0.5), std_tratio),
        TpssTmExchangeVariant::SregTmV2 => {
            let zr = sregtm_zrev(0.5);
            (zr, zr)
        }
        TpssTmExchangeVariant::SregTmV3 => {
            let zr = sregtm_zrev(0.58568);
            (zr, zr)
        }
        _ => unreachable!(),
    };

    let fx_sc = (1.0
        + 10.0
            * ((MU_GE + (50.0 / 729.0) * p) * p
                + (146.0 / 2025.0) * qtilde * qtilde
                - (73.0 / 405.0) * qtilde * (0.6 * sc_tratio) * (1.0 - sc_tratio)))
        .powf(0.1);

    let r2 = w_arg * w_arg;
    let r3 = r2 * w_arg;
    let denom = (1.0 + r3).powi(2);
    let w = (r2 + 3.0 * r3) / denom;
    let one_m_w = (1.0 - w_arg) * (1.0 + w_arg - r3 * (1.0 + w_arg + r2)) / denom;

    w * fx_dme + one_m_w * fx_sc
}

/// TASK and mTASK exchange enhancement factor `F_x(p, t)`.
#[inline(always)]
fn fx_task(p: DualVec<3>, t: DualVec<3>, is_mtask: bool) -> DualVec<3> {
    let (c, d, h0x, anu, bnu) = if is_mtask {
        (
            4.9479,
            10.0,
            1.29,
            [0.924374, -0.09276847, -0.017143],
            [-0.639572, -2.087488, -0.625, -0.162512, 0.014572],
        )
    } else {
        (
            4.9479,
            10.0,
            1.174,
            [0.938719, -0.076371, -0.0150899],
            [-0.628591, -2.10315, -0.5, 0.103153, 0.128591],
        )
    };

    let a = alpha_safe_p(p, t);
    let gx = if p.val <= 0.0 {
        DualVec::constant(1.0)
    } else {
        m_one_minus_recexp_dv(p.powf(0.25) / c)
    };

    let ys = (p - 1.0) / (p + 1.0);
    let hx1 = anu[0] + anu[1] * ys + anu[2] * (2.0 * ys * ys - 1.0);

    let ya = (a - 1.0) / (a + 1.0);
    let ya2 = ya * ya;
    let t2 = 2.0 * ya2 - 1.0;
    let t3 = ya * (4.0 * ya2 - 3.0);
    let t4 = 8.0 * ya2 * ya2 - 8.0 * ya2 + 1.0;
    let fx_a = bnu[0] + bnu[1] * ya + bnu[2] * t2 + bnu[3] * t3 + bnu[4] * t4;

    h0x * gx + (1.0 - fx_a) * (hx1 - h0x) * gx.powf(d)
}

/// LAK exchange enhancement factor `F_x(p, t)` (also exposes `lak_gnum2_dv` for LAK correlation).
#[inline(always)]
pub(crate) fn lak_gnum2_dv<const N: usize>(p: DualVec<N>) -> DualVec<N> {
    m_one_minus_recexp_dv(p / 25.0)
}

#[inline(always)]
pub(crate) fn lak_h0x_mu_ax() -> (f64, f64) {
    let h0x: f64 = 1.174;
    let mu_ax =
        -(97.0 + 3.0 * h0x + ((3.0 * h0x).powi(2) + 74166.0 * h0x - 64175.0).sqrt()) / 1200.0;
    (h0x, mu_ax)
}

#[inline(always)]
fn fx_lak(p: DualVec<3>, t: DualVec<3>) -> DualVec<3> {
    let (h0x, mu_ax) = lak_h0x_mu_ax();
    let nu_a = (73.0 - 50.0 * mu_ax) / 5000.0;
    let mu_sx = (10.0 + 60.0 * mu_ax) / 81.0;
    let nu_s = -(1606.0 - 50.0 * mu_ax) / 18225.0;
    let bx = 4.9479;
    let ax = 1.1;
    let c1 = mu_ax / (h0x - 1.0);
    let c2 = (mu_ax + nu_a) / (h0x - 1.0);

    let a = alpha_safe_p(p, t);
    let (gx, one_m_gx) = if p.val <= 0.0 {
        (DualVec::constant(1.0), DualVec::constant(0.0))
    } else {
        let arg = p.powf(0.25) / bx;
        (m_one_minus_recexp_dv(arg), m_recexp_dv(arg))
    };

    let fx_d = c1 * (a - 1.0) + c2 * a * (a - 1.0).powi(2);
    let one_m_fx = if a.val >= 0.0 {
        (2.0 / PI) * (2.0 * a).atan2(PI * fx_d)
    } else {
        (2.0 / PI) * (-2.0 * a).atan2(-PI * fx_d)
    };

    let hx_ge4 = 1.0 + mu_sx * p + nu_s * p * p + h0x * one_m_gx;
    let one_m_kx = m_one_minus_recexp_dv(p * (1.0 + p) / (ax * ax));
    let h1x = ax + one_m_kx * (hx_ge4 - ax);
    let gnum2 = lak_gnum2_dv(p);

    h0x * gx + one_m_fx * (h1x - h0x) * gnum2
}

/// VT84 exchange enhancement factor `F_x(p, t)`.
#[inline(always)]
fn fx_vt84(p: DualVec<3>, t: DualVec<3>) -> DualVec<3> {
    const MU: f64 = MU_GE;
    const B: f64 = 0.4;
    const C: f64 = 2.14951;
    const E: f64 = 1.987;
    const GAMMA: f64 = 0.000023;
    let kappa = 1.0 / (GAMMA / (MU * MU) + GAMMA / MU + 1.0);

    let z = tpss_z_p(p, t);
    let a = alpha_p(p, t);
    let fx = tpss_fx_core(
        p,
        z,
        a,
        DualVec::constant(kappa),
        tpss_zp_gen(p, t),
        z * z * z,
        B,
        C,
        E,
        MU,
    );

    let term1 = fx * (-GAMMA * fx / MU).exp() / (1.0 + fx);
    let term2 = if fx.val.abs() < XC_EPSILON {
        (GAMMA / MU) * fx
    } else {
        (-(-GAMMA * fx * fx / (MU * MU)).expm1()) * (MU / fx - 1.0)
    };
    1.0 + term1 + term2
}

impl Functional for TpssTmExchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.variant.id()).expect("TPSS/TM family exchange info")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for TpssTmExchange {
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
                let p = X2S_SPIN_SQ * xs2;
                match variant {
                    TpssTmExchangeVariant::Pkzb => fx_pkzb(p, ts),
                    TpssTmExchangeVariant::Bloc => fx_bloc(p, ts),
                    TpssTmExchangeVariant::Rtpss => fx_rtpss(p, ts),
                    TpssTmExchangeVariant::SaTpss => fx_sa_tpss(p, ts),
                    TpssTmExchangeVariant::RegTpss => fx_regtpss(p, ts),
                    TpssTmExchangeVariant::Tm
                    | TpssTmExchangeVariant::RegTm
                    | TpssTmExchangeVariant::RevTm
                    | TpssTmExchangeVariant::SregTmV1
                    | TpssTmExchangeVariant::SregTmV2
                    | TpssTmExchangeVariant::SregTmV3 => fx_tm_family(p, ts, variant),
                    TpssTmExchangeVariant::Task => fx_task(p, ts, false),
                    TpssTmExchangeVariant::MTask => fx_task(p, ts, true),
                    TpssTmExchangeVariant::Lak => fx_lak(p, ts),
                    TpssTmExchangeVariant::Vt84 => fx_vt84(p, ts),
                }
            },
        );
    }
}
