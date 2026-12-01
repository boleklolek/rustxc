//! Batch MGGA-5 Group C (5 correlation functionals):
//! - `XC_MGGA_C_CC` (387)
//! - `XC_MGGA_C_CCALDA` (388)
//! - `XC_MGGA_C_B88` (571)
//! - `XC_MGGA_C_KCISK` (638)
//! - `XC_MGGA_C_RMGGAC` (643)

use std::f64::consts::PI;

use crate::autodiff::DualVec;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{K_FACTOR_C, MIN_DENSITY, X_FACTOR_C};
use crate::lda::pw92::{PARAMS_PW, PARAMS_PW_MOD};
use crate::mgga::common::{
    eval_mgga_c_dualvec, f_zeta_dv, g_pw92_dv, mphi_dv, pw92_mod_dv, rs_3d_dv,
};
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

const PBE_GAMMA: f64 = (1.0 - std::f64::consts::LN_2) / (PI * PI);

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MggaBatch5CVariant {
    Cc,
    Ccalda,
    B88,
    Kcisk,
    Rmggac,
}

impl MggaBatch5CVariant {
    pub fn id(self) -> i32 {
        match self {
            Self::Cc => ids::XC_MGGA_C_CC,
            Self::Ccalda => ids::XC_MGGA_C_CCALDA,
            Self::B88 => ids::XC_MGGA_C_B88,
            Self::Kcisk => ids::XC_MGGA_C_KCISK,
            Self::Rmggac => ids::XC_MGGA_C_RMGGAC,
        }
    }
}

#[derive(Debug, Clone)]
pub struct MggaBatch5Correlation {
    spin: Spin,
    variant: MggaBatch5CVariant,
}

impl MggaBatch5Correlation {
    pub fn new(spin: Spin, variant: MggaBatch5CVariant) -> Self {
        Self { spin, variant }
    }

    pub fn from_id(id: i32, spin: Spin) -> Option<Self> {
        let variant = match id {
            ids::XC_MGGA_C_CC => MggaBatch5CVariant::Cc,
            ids::XC_MGGA_C_CCALDA => MggaBatch5CVariant::Ccalda,
            ids::XC_MGGA_C_B88 => MggaBatch5CVariant::B88,
            ids::XC_MGGA_C_KCISK => MggaBatch5CVariant::Kcisk,
            ids::XC_MGGA_C_RMGGAC => MggaBatch5CVariant::Rmggac,
            _ => return None,
        };
        Some(Self::new(spin, variant))
    }
}

#[inline(always)]
fn x_minus_log1p_dv<const N: usize>(y: DualVec<N>) -> DualVec<N> {
    if y.val.abs() < 1e-4 {
        y * y * (0.5 - y * (1.0 / 3.0 - y * (0.25 - 0.2 * y)))
    } else {
        y - y.ln_1p()
    }
}

/// Becke 1988 meta-GGA correlation (`XC_MGGA_C_B88`, ID 571): returns `f = rho * ec`.
#[inline(always)]
fn eval_b88_c_dv<const N: usize>(
    ra: DualVec<N>,
    rb: DualVec<N>,
    saa: DualVec<N>,
    sbb: DualVec<N>,
    ta: DualVec<N>,
    tb: DualVec<N>,
) -> DualVec<N> {
    const CAB: f64 = 0.63;
    const CSS: f64 = 0.96;
    let b86_beta = 0.00375 / X_FACTOR_C;
    const B86_GAMMA: f64 = 0.007;

    let rf_chan = |rho_s: DualVec<N>, xs2: DualVec<N>| -> DualVec<N> {
        let fx = 1.0 + b86_beta * xs2 / (1.0 + B86_GAMMA * xs2).powf(0.8);
        1.0 / (2.0 * X_FACTOR_C * rho_s.cbrt() * fx)
    };

    let mut e_par = DualVec::constant(0.0);
    let mut rf_a = DualVec::constant(0.0);
    let mut rf_b = DualVec::constant(0.0);

    if ra.val > MIN_DENSITY {
        let ra43 = ra.powf(4.0 / 3.0);
        let xs2 = saa / (ra43 * ra43);
        rf_a = rf_chan(ra, xs2);
        let zss = 2.0 * CSS * rf_a;
        let d_a = 2.0 * ta - saa / (4.0 * ra);
        e_par -= 0.01 * ra * d_a * zss.powi(3) * 2.0 * x_minus_log1p_dv(0.5 * zss);
    }

    if rb.val > MIN_DENSITY {
        let rb43 = rb.powf(4.0 / 3.0);
        let xs2 = sbb / (rb43 * rb43);
        rf_b = rf_chan(rb, xs2);
        let zss = 2.0 * CSS * rf_b;
        let d_b = 2.0 * tb - sbb / (4.0 * rb);
        e_par -= 0.01 * rb * d_b * zss.powi(3) * 2.0 * x_minus_log1p_dv(0.5 * zss);
    }

    let e_ab = if ra.val > MIN_DENSITY && rb.val > MIN_DENSITY {
        let zab = CAB * (rf_a + rf_b);
        -0.8 * (ra * rb) * zab * x_minus_log1p_dv(zab)
    } else {
        DualVec::constant(0.0)
    };

    e_par + e_ab
}

/// KCISK (`XC_MGGA_C_KCISK`, ID 638) helper: `gap_f(rs, z, xt2)`.
#[inline(always)]
fn kcisk_gap_f_dv<const N: usize>(
    rho: DualVec<N>,
    z: DualVec<N>,
    xt2: DualVec<N>,
    ferro_only: bool,
) -> DualVec<N> {
    const PAR0_1: f64 = 0.04953;
    const PAR0_2: f64 = 1.07924;
    const PAR0_3: f64 = 0.07928;
    const B3: f64 = -2.504e-2;
    const B4: f64 = 7.026e-3;
    const B5: f64 = -1.268e-3;
    const B6: f64 = 1.136e-4;
    const B7: f64 = -3.841e-6;
    const BETA: f64 = 0.066725;
    const P: f64 = 0.193;

    let par0_10 = 0.06483 * ((9.0 * PI) / 4.0).powf(2.0 / 3.0);
    let gcnst = 20.0 / (3.0 * PI * (6.0 * PI * PI).cbrt());

    let rs = rs_3d_dv(rho);
    let rs_sqrt = rs.sqrt();
    let eps_1 = rs.powf(1.5) * PAR0_1 / (rs_sqrt * (rs * PAR0_1 + rs_sqrt * PAR0_3 + PAR0_2) + 1.0);
    let rs2 = rs * rs;
    let rs3 = rs2 * rs;
    let eps_2 = rs3 * (B3 + rs * (B4 + rs * (B5 + rs * (B6 + rs * B7))));
    let gap_c = par0_10 / rs2;

    let fpw0 = g_pw92_dv(rs, &PARAMS_PW.para);
    let denom = 2.0 * (gap_c * eps_1 - fpw0 * fpw0);
    let c2 = (2.0 * fpw0 * eps_1 - gap_c * eps_2) / denom;
    let c3 = -(2.0 * eps_1 * eps_1 - fpw0 * eps_2) / denom;
    let c1 = -gap_c * c3;

    let n_13 = rho.cbrt();
    let g = xt2 * (n_13 * n_13) * 0.125;
    let t2 = 2.0_f64.powf(4.0 / 3.0) * xt2 / (64.0 * rs);

    // gamma1 and eps1
    let g1_raw = BETA + gcnst * fpw0 / n_13;
    let gamma1 = g1_raw.max_val(0.0);
    let fpw1 = g_pw92_dv(rs, &PARAMS_PW.ferro);
    let fpw1_abs = fpw1.abs();
    let gga1 = fpw1 / (1.0 + P * (2.0_f64.powf(-1.0 / 3.0) * gamma1 * t2 / (P * fpw1_abs)).ln_1p());
    let eps1 = (0.7 * c1 * g + gga1) / (1.0 + 1.5 * c2 * g + 2.59 * c3 * g * g);
    if ferro_only {
        return eps1;
    }

    // gamma0 and eps0
    let fpw0_213 = g_pw92_dv(2.0_f64.cbrt() * rs, &PARAMS_PW.para);
    let g0_raw = BETA + 2.0_f64.cbrt() * gcnst * fpw0_213 / n_13;
    let gamma0 = g0_raw.max_val(0.0);
    let fpw0_abs = fpw0.abs();
    let gga0 = fpw0 / (1.0 + P * (gamma0 * t2 / (P * fpw0_abs)).ln_1p());
    let eps0 = (c1 * g + gga0) / (1.0 + c2 * g + c3 * g * g);

    if z.val == 0.0 && z.der.iter().all(|&d| d == 0.0) {
        eps0
    } else {
        eps0 + f_zeta_dv(z) * (eps1 - eps0)
    }
}

/// KCISK (`XC_MGGA_C_KCISK`, ID 638): returns `f = rho * ec`.
#[inline(always)]
fn eval_kcisk_dv<const N: usize>(
    ra: DualVec<N>,
    rb: DualVec<N>,
    saa: DualVec<N>,
    sab: DualVec<N>,
    sbb: DualVec<N>,
    ta: DualVec<N>,
    tb: DualVec<N>,
) -> DualVec<N> {
    let rtot = ra + rb;
    let stot = saa + 2.0 * sab + sbb;
    let z = (ra - rb) / rtot;
    let r43 = rtot.powf(4.0 / 3.0);
    let xt2 = stot / (r43 * r43);
    let fully_pol = 1.0 - z.val.abs() <= 1e-12;

    let mut e_tot = rtot * kcisk_gap_f_dv(rtot, z, xt2, fully_pol);
    if ra.val > MIN_DENSITY && ta.val > MIN_DENSITY {
        let ra43 = ra.powf(4.0 / 3.0);
        let xs02 = saa / (ra43 * ra43);
        let ratio_a = saa / (8.0 * ra * ta);
        e_tot -= ratio_a * ra * kcisk_gap_f_dv(ra, DualVec::constant(1.0), xs02, true);
    }
    if rb.val > MIN_DENSITY && tb.val > MIN_DENSITY {
        let rb43 = rb.powf(4.0 / 3.0);
        let xs12 = sbb / (rb43 * rb43);
        let ratio_b = sbb / (8.0 * rb * tb);
        e_tot -= ratio_b * rb * kcisk_gap_f_dv(rb, DualVec::constant(1.0), xs12, true);
    }
    e_tot
}

/// CC (`387`) and CCaLDA (`388`) correlation: returns `f = rho * ec`.
#[inline(always)]
fn eval_cc_family_dv<const N: usize>(
    rtot: DualVec<N>,
    z: DualVec<N>,
    stot: DualVec<N>,
    ttot: DualVec<N>,
    is_ccalda: bool,
) -> DualVec<N> {
    let rs = rs_3d_dv(rtot);
    let fully_pol = 1.0 - z.val.abs() <= 1e-12;
    let f_pw = if fully_pol {
        g_pw92_dv(rs, &PARAMS_PW_MOD.ferro)
    } else if z.val == 0.0 && z.der.iter().all(|&d| d == 0.0) {
        g_pw92_dv(rs, &PARAMS_PW_MOD.para)
    } else {
        pw92_mod_dv(rs, z)
    };

    let tau_w = stot / (8.0 * rtot);
    let cc_z = tau_w / ttot;
    let z2 = z * z;
    if !is_ccalda {
        let one_m_cc_z = (ttot - tau_w) / ttot;
        let ec = ((1.0 - z2) + z2 * one_m_cc_z) * f_pw;
        rtot * ec
    } else {
        const C_PAR: f64 = 10000.0;
        let tau_unif0 = (K_FACTOR_C / 2.0_f64.powf(2.0 / 3.0)) * rtot.powf(5.0 / 3.0);
        let alpha = (ttot - tau_w) / tau_unif0;
        let ca = C_PAR * alpha;
        let sat = if ca.val.abs() <= 1.0 {
            ca / (1.0 + ca)
        } else {
            DualVec::constant(1.0) - DualVec::constant(1.0) / (1.0 + ca)
        };
        let f_alpha = ((1.0 + C_PAR) / C_PAR) * sat;
        let ec = f_pw + f_alpha * (-z2 * cc_z * f_pw);
        rtot * ec
    }
}

/// rMGGAC (`XC_MGGA_C_RMGGAC`, ID 643): returns `f = rho * ec`.
#[inline(always)]
fn eval_rmggac_dv<const N: usize>(
    rtot: DualVec<N>,
    z: DualVec<N>,
    stot: DualVec<N>,
    ttot: DualVec<N>,
) -> DualVec<N> {
    const B1C: f64 = 0.0285764;
    const B2C: f64 = 0.0889;
    const B3C: f64 = 0.125541;
    const CHI_INF: f64 = 0.12802585262625815;
    const G_CNST: f64 = 2.363;
    const BETA: f64 = 0.066725;
    const GAMMA_RMGGAC: f64 = 0.031091;
    const GAMMA1: f64 = 0.08;
    const GAMMA2: f64 = 0.3;

    let rs = rs_3d_dv(rtot);
    let kf = (3.0 * PI * PI * rtot).cbrt();
    let ks = (4.0 * kf / PI).sqrt();
    let s2 = stot / (4.0 * kf * kf * rtot * rtot);

    // scan_e0_p
    let ec_lda0 = -B1C / (1.0 + B2C * rs.sqrt() + B3C * rs);
    let w0 = (-ec_lda0 / B1C).expm1();
    let one_m_g0 = -(-0.25 * (4.0 * CHI_INF * s2).ln_1p()).expm1();
    let h0 = B1C * (w0 * one_m_g0).ln_1p();
    let gc = (1.0 - G_CNST * (2.0_f64.cbrt() - 1.0) * f_zeta_dv(z)) * (1.0 - z.powi(12));
    let e0 = (ec_lda0 + h0) * gc;

    // rmggac_eps1
    let fully_pol = 1.0 - z.val.abs() <= 1e-12;
    let f_pw = if fully_pol {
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

    // pbe_H_one_minus_g uses standard PBE_GAMMA in A, while rmggac_H1 uses GAMMA_RMGGAC
    let w1_pbe = (-f_pw / (PBE_GAMMA * phi3)).expm1();
    let a_pbe = BETA / (PBE_GAMMA * w1_pbe);
    let one_m_g1 = -(-0.25 * (4.0 * a_pbe * t2).ln_1p()).expm1();

    let w1_rm = (-f_pw / (GAMMA_RMGGAC * phi3)).expm1();
    let h1 = GAMMA_RMGGAC * phi3 * (w1_rm * one_m_g1).ln_1p();
    let e1 = f_pw + h1;

    // rmggac_alpha (no f_zeta_k!)
    let tau_unif0 = (K_FACTOR_C / 2.0_f64.powf(2.0 / 3.0)) * rtot.powf(5.0 / 3.0);
    let tau_w = stot / (8.0 * rtot);
    let alpha = (ttot - tau_w) / tau_unif0;

    let g = (1.0 + GAMMA1) * alpha / (GAMMA1 + alpha + GAMMA2 * s2);
    let g3 = g * g * g;
    let den = 1.0 + g3 + g3 * g3;
    let f2 = 3.0 * g3 / den;
    let f1 = (1.0 - g3).powi(2) / den;

    rtot * (e0 * f1 + e1 * f2)
}

impl Functional for MggaBatch5Correlation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.variant.id()).expect("MGGA Batch 5C correlation info")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for MggaBatch5Correlation {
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
            |r, s, t| match variant {
                MggaBatch5CVariant::Cc => {
                    eval_cc_family_dv(r, DualVec::constant(0.0), s, t, false)
                }
                MggaBatch5CVariant::Ccalda => {
                    eval_cc_family_dv(r, DualVec::constant(0.0), s, t, true)
                }
                MggaBatch5CVariant::B88 => {
                    let rh = 0.5 * r;
                    let sh = 0.25 * s;
                    let th = 0.5 * t;
                    eval_b88_c_dv(rh, rh, sh, sh, th, th)
                }
                MggaBatch5CVariant::Kcisk => {
                    let rh = 0.5 * r;
                    let sh = 0.25 * s;
                    let th = 0.5 * t;
                    eval_kcisk_dv(rh, rh, sh, sh, sh, th, th)
                }
                MggaBatch5CVariant::Rmggac => eval_rmggac_dv(r, DualVec::constant(0.0), s, t),
            },
            |ra, rb, saa, sab, sbb, ta, tb| match variant {
                MggaBatch5CVariant::Cc => {
                    let rtot = ra + rb;
                    let z = (ra - rb) / rtot;
                    let stot = saa + 2.0 * sab + sbb;
                    let ttot = ta + tb;
                    eval_cc_family_dv(rtot, z, stot, ttot, false)
                }
                MggaBatch5CVariant::Ccalda => {
                    let rtot = ra + rb;
                    let z = (ra - rb) / rtot;
                    let stot = saa + 2.0 * sab + sbb;
                    let ttot = ta + tb;
                    eval_cc_family_dv(rtot, z, stot, ttot, true)
                }
                MggaBatch5CVariant::B88 => eval_b88_c_dv(ra, rb, saa, sbb, ta, tb),
                MggaBatch5CVariant::Kcisk => eval_kcisk_dv(ra, rb, saa, sab, sbb, ta, tb),
                MggaBatch5CVariant::Rmggac => {
                    let rtot = ra + rb;
                    let z = (ra - rb) / rtot;
                    let stot = saa + 2.0 * sab + sbb;
                    let ttot = ta + tb;
                    eval_rmggac_dv(rtot, z, stot, ttot)
                }
            },
        );
    }
}
