//! Batch GGA-4: 38 spin-separable 3D GGA exchange functionals evaluated via `eval_gga_x_from_fx_s2`:
//! - HCTH_A (34), EV93 (35), ECMV92 (215), Q2D (48), AK13 (56), LV_RPW86 (58)
//! - VMT84_GE (68), VMT84_PBE (69), VMT_GE (70), VMT_PBE (71), BPCCAC (98), G96 (107)
//! - DK87_R1 (111), DK87_R2 (112), LG93 (113), PBEA (121), MPBE (122), BAYESIAN (125)
//! - RGE2 (142), SOGGA11 (151), HYB_SOGGA11_X (426), C09X (158), LSPBE (168), LSRPBE (169)
//! - OL2 (183), HTBS (191), AIRY (192), LAG (193), PBETRANS (291), CHACHIYO (298)
//! - BKL1 (338), BKL2 (339), DF3_OPT2 (347), S12G (495), HYB_S12H (496)
//! - SG4 (533), PBEPOW (539), Q1D (734)

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::gga::{eval_gga_x_from_fx_s2, X2S_SPIN_SQ};
use crate::traits::{Functional, GgaFunctional};
use crate::types::{FunctionalInfo, Spin};

const X_FACTOR_C: f64 = 0.9305257363491000250020102180716672510262;
const MU_PBE: f64 = 0.2195149727645171;
const MU_GE: f64 = 10.0 / 81.0;
const KAPPA_PBE: f64 = 0.8040;

#[derive(Debug, Clone, Copy)]
enum GgaXKind {
    HcthA,
    Ev93 { a: [f64; 3], b: [f64; 3] },
    Q2d,
    Ak13,
    LvRpw86,
    Vmt { mu: f64, alpha: f64 },
    Vmt84 { mu: f64, alpha: f64 },
    Bpccac,
    G96,
    Dk87 { a1: f64, b1: f64, alpha: f64 },
    Lg93,
    Pbea,
    Mpbe,
    Bayesian,
    Rge2,
    Sogga11 { kappa: f64, mu: f64, a: [f64; 6], b: [f64; 6] },
    C09x,
    Lspbe { kappa: f64, mu: f64, alpha: f64 },
    Lsrpbe { kappa: f64, mu: f64, alpha: f64 },
    Ol2,
    Htbs,
    Airy { p: [f64; 10] },
    Pbetrans,
    Chachiyo,
    Bkl { mu1: f64, kappa: f64, alpha: f64, beta: f64, gamma: f64 },
    Df3Opt2,
    S12 { a: f64, b: f64, c: f64, d: f64, e: f64, bx: f64 },
    Sg4,
    Pbepow,
    Q1d,
}

#[derive(Debug, Clone)]
pub struct ExtraGgaExchange {
    id: i32,
    spin: Spin,
    kind: GgaXKind,
}

impl ExtraGgaExchange {
    pub fn from_id(id: i32, spin: Spin) -> Option<Self> {
        let kind = match id {
            ids::XC_GGA_X_HCTH_A => GgaXKind::HcthA,
            ids::XC_GGA_X_EV93 => GgaXKind::Ev93 {
                a: [1.647127, 0.980118, 0.017399],
                b: [1.523671, 0.367229, 0.011282],
            },
            ids::XC_GGA_X_ECMV92 => GgaXKind::Ev93 {
                a: [27.8428, 11.7683, 0.0],
                b: [27.5026, 5.7728, 0.0],
            },
            ids::XC_GGA_X_Q2D => GgaXKind::Q2d,
            ids::XC_GGA_X_AK13 => GgaXKind::Ak13,
            ids::XC_GGA_X_LV_RPW86 => GgaXKind::LvRpw86,
            ids::XC_GGA_X_VMT_GE => GgaXKind::Vmt { mu: MU_GE, alpha: 0.001553 },
            ids::XC_GGA_X_VMT_PBE => GgaXKind::Vmt { mu: MU_PBE, alpha: 0.002762 },
            ids::XC_GGA_X_VMT84_GE => GgaXKind::Vmt84 { mu: MU_GE, alpha: 0.000023 },
            ids::XC_GGA_X_VMT84_PBE => GgaXKind::Vmt84 { mu: MU_PBE, alpha: 0.000074 },
            ids::XC_GGA_X_BPCCAC => GgaXKind::Bpccac,
            ids::XC_GGA_X_G96 => GgaXKind::G96,
            ids::XC_GGA_X_DK87_R1 => GgaXKind::Dk87 { a1: 0.861504, b1: 0.044286, alpha: 1.0 },
            ids::XC_GGA_X_DK87_R2 => GgaXKind::Dk87 { a1: 0.861213, b1: 0.042076, alpha: 0.98 },
            ids::XC_GGA_X_LG93 => GgaXKind::Lg93,
            ids::XC_GGA_X_PBEA => GgaXKind::Pbea,
            ids::XC_GGA_X_MPBE => GgaXKind::Mpbe,
            ids::XC_GGA_X_BAYESIAN => GgaXKind::Bayesian,
            ids::XC_GGA_X_RGE2 => GgaXKind::Rge2,
            ids::XC_GGA_X_SOGGA11 => GgaXKind::Sogga11 {
                kappa: 0.552,
                mu: MU_GE,
                a: [0.50000, -2.95535, 15.7974, -91.1804, 96.2030, 0.18683],
                b: [0.50000, 3.50743, -12.9523, 49.7870, -33.2545, -11.1396],
            },
            ids::XC_HYB_GGA_X_SOGGA11_X => GgaXKind::Sogga11 {
                kappa: 0.552,
                mu: MU_GE,
                a: [0.29925, 3.21638, -3.55605, 7.65852, -11.2830, 5.25813],
                b: [0.29925, -2.88595, 3.23617, -2.45393, -3.75495, 3.96613],
            },
            ids::XC_GGA_X_C09X => GgaXKind::C09x,
            ids::XC_GGA_X_LSPBE => GgaXKind::Lspbe {
                kappa: KAPPA_PBE,
                mu: MU_PBE + 0.00145165 * (1.0 + KAPPA_PBE),
                alpha: 0.00145165,
            },
            ids::XC_GGA_X_LSRPBE => GgaXKind::Lsrpbe {
                kappa: KAPPA_PBE,
                mu: MU_PBE + 0.00680892 * (1.0 + KAPPA_PBE),
                alpha: 0.00680892,
            },
            ids::XC_GGA_X_OL2 => GgaXKind::Ol2,
            ids::XC_GGA_X_HTBS => GgaXKind::Htbs,
            ids::XC_GGA_X_AIRY => GgaXKind::Airy {
                p: [0.041106, 2.626712, 0.092070, 0.657946, 133.983631, 3.217063, 136.707378, 3.223476, 2.675484, 3.473804],
            },
            ids::XC_GGA_X_LAG => GgaXKind::Airy {
                p: [0.041106, 2.626712, 0.092070, 0.657946, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
            },
            ids::XC_GGA_X_PBETRANS => GgaXKind::Pbetrans,
            ids::XC_GGA_X_CHACHIYO => GgaXKind::Chachiyo,
            ids::XC_GGA_X_BKL1 => GgaXKind::Bkl {
                mu1: MU_PBE / KAPPA_PBE, kappa: KAPPA_PBE, alpha: 0.01, beta: 2.5, gamma: 0.98,
            },
            ids::XC_GGA_X_BKL2 => GgaXKind::Bkl {
                mu1: MU_PBE / KAPPA_PBE, kappa: KAPPA_PBE, alpha: 0.01, beta: 0.5, gamma: 0.96,
            },
            ids::XC_GGA_X_DF3_OPT2 => GgaXKind::Df3Opt2,
            ids::XC_GGA_X_S12G => GgaXKind::S12 {
                a: 1.03842032, b: 1.757 - 1.03842032, c: 0.00403198, d: 0.00104596, e: 0.00594635, bx: 1.0,
            },
            ids::XC_HYB_GGA_X_S12H => GgaXKind::S12 {
                a: 1.02543951, b: 1.757 - 1.02543951, c: 0.00761554, d: 0.00211063, e: 0.00604672, bx: 0.75,
            },
            ids::XC_GGA_X_SG4 => GgaXKind::Sg4,
            ids::XC_GGA_X_PBEPOW => GgaXKind::Pbepow,
            ids::XC_GGA_X_Q1D => GgaXKind::Q1d,
            _ => return None,
        };
        Some(Self { id, spin, kind })
    }
}

#[inline(always)]
fn eval_x_asinh_cx(c: f64, t: Dual) -> Dual {
    if t.val < 1e-8 {
        let ct = t * (c * c);
        t * c * (Dual::constant(1.0) - ct / 6.0 + ct * ct * (3.0 / 40.0))
    } else {
        let s = t.sqrt();
        s * (s * c).asinh()
    }
}

#[inline(always)]
fn eval_expm1_over(y: Dual) -> Dual {
    if y.val.abs() < 1e-6 {
        Dual::constant(1.0) - y * 0.5 + y * y / 6.0 - y.powi(3) / 24.0
    } else {
        -(-y).expm1() / y
    }
}

#[inline(always)]
fn eval_fx_s2(kind: GgaXKind, s2: Dual) -> Dual {
    match kind {
        GgaXKind::HcthA => {
            let p = s2 / X2S_SPIN_SQ;
            let beta = 0.0042;
            let gamma = 6.0;
            let c0 = 1.09878;
            let c1 = -2.51173;
            let c2 = 0.0156233;
            let xas = eval_x_asinh_cx(1.0, p);
            let denom = xas * (gamma * beta) + 1.0;
            let h = p * beta / denom;
            // d/dbeta (beta*p / (1 + gamma*beta*xas)) = p / denom^2
            let dh_dbeta = p / (denom * denom);
            Dual::constant(c0) - h * (c1 / X_FACTOR_C) - dh_dbeta * (c2 / X_FACTOR_C)
        }
        GgaXKind::Ev93 { a, b } => {
            let s4 = s2 * s2;
            let s6 = s4 * s2;
            (Dual::constant(1.0) + s2 * a[0] + s4 * a[1] + s6 * a[2])
                / (Dual::constant(1.0) + s2 * b[0] + s4 * b[1] + s6 * b[2])
        }
        GgaXKind::Q2d => {
            let pbe_sol = Dual::constant(1.0) + s2 * (KAPPA_PBE * MU_GE) / (s2 * MU_GE + KAPPA_PBE);
            let s4 = s2 * s2;
            let s6 = s4 * s2;
            let t74 = if s2.val > 0.0 { s2.powf(1.75) } else { Dual::constant(0.0) };
            (pbe_sol * (Dual::constant(100.0) - s4) + t74 * (s2 + 1.0) * 0.5217)
                / (s6 + 100.0)
        }
        GgaXKind::Ak13 => {
            let b1 = 1.74959015598863046792081721182;
            let b2 = -1.62613336586517367779736042170;
            let s = if s2.val > 0.0 { s2.sqrt() } else { Dual::constant(0.0) };
            let l1 = s.ln_1p();
            let l2 = l1.ln_1p();
            Dual::constant(1.0) + s * l1 * b1 + s * l2 * b2
        }
        GgaXKind::LvRpw86 => {
            let alpha = 0.02178;
            let beta = 1.15;
            let mu_lv = 0.8491 / 9.0;
            let s4 = s2 * s2;
            let s6 = s4 * s2;
            let a = (Dual::constant(1.0) + s2 * mu_lv) / (s6 * alpha + 1.0);
            let b = (s6 * alpha) / (s6 * alpha + beta);
            let rpw86 = (Dual::constant(1.0) + s2 * (15.0 * 0.1234) + s4 * 17.33 + s6 * 0.163)
                .powf(1.0 / 15.0);
            a + b * rpw86
        }
        GgaXKind::Vmt { mu, alpha } => {
            Dual::constant(1.0) + (s2 * mu * (-s2 * alpha).exp()) / (s2 * mu + 1.0)
        }
        GgaXKind::Vmt84 { mu, alpha } => {
            let y = s2 * s2 * alpha;
            (-y).exp()
                + s2 * eval_expm1_over(y) * alpha
                + (s2 * mu * (-s2 * alpha).exp()) / (s2 * mu + 1.0)
        }
        GgaXKind::Bpccac => {
            let p = s2 / X2S_SPIN_SQ;
            let x = if p.val > 0.0 { p.sqrt() } else { Dual::constant(0.0) };
            let pbe_tca = Dual::constant(1.0) + (s2 * (1.227 * MU_PBE)) / (s2 * MU_PBE + 1.227);
            let xas = eval_x_asinh_cx(7.7956, s2);
            let pw91_num = Dual::constant(1.0)
                + xas * 0.19645
                + (Dual::constant(0.2743) + (-s2 * 100.0).exp() * (-0.1508)) * s2;
            let pw91_den = Dual::constant(1.0) + xas * 0.19645 + s2 * s2 * 0.004;
            let pw91 = pw91_num / pw91_den;
            let fab = Dual::constant(1.0) / ((-(x - 19.0)).exp() + 1.0);
            let fab_c = Dual::constant(1.0) - fab;
            fab_c * pbe_tca + fab * pw91
        }
        GgaXKind::G96 => {
            let p = s2 / X2S_SPIN_SQ;
            let x32 = if p.val > 0.0 { p.powf(0.75) } else { Dual::constant(0.0) };
            Dual::constant(1.0) + x32 * (1.0 / (137.0 * X_FACTOR_C))
        }
        GgaXKind::Dk87 { a1, b1, alpha } => {
            let p = s2 / X2S_SPIN_SQ;
            let betag = 7.0 / (432.0 * PI * (6.0 * PI * PI).cbrt()) / X_FACTOR_C;
            let pa = if p.val > 0.0 { p.powf(0.5 * alpha) } else { Dual::constant(0.0) };
            let q = p / (p * b1 + 1.0);
            Dual::constant(1.0) + (pa * a1 + 1.0) * q * betag
        }
        GgaXKind::Lg93 => {
            let ad = 1e-8;
            let b = 0.024974;
            let a2 = (ad + 0.1234) / b;
            let s4 = s2 * s2;
            let s6 = s4 * s2;
            let s8 = s4 * s4;
            let s10 = s8 * s2;
            let s12 = s6 * s6;
            let poly = Dual::constant(1.0)
                + s2 * a2
                + s4 * 29.790
                + s6 * 22.417
                + s8 * 12.119
                + s10 * 1570.1
                + s12 * 55.944;
            poly.powf(b) / (s2 * ad + 1.0)
        }
        GgaXKind::Pbea => {
            let p = s2 / X2S_SPIN_SQ;
            let mu = 0.00361218645365094697;
            let alpha = 0.52;
            let lp = (p * (mu / (alpha * KAPPA_PBE))).ln_1p();
            Dual::constant(1.0) + (-(-lp * alpha).expm1()) * KAPPA_PBE
        }
        GgaXKind::Mpbe => {
            let u = s2 / (s2 * 0.157 + 1.0);
            Dual::constant(1.0) + u * 0.21951 - u * u * 0.015
        }
        GgaXKind::Bayesian => {
            let s = if s2.val > 0.0 { s2.sqrt() } else { Dual::constant(0.0) };
            let d = s + 1.0;
            let f0 = s2 / (d * d);
            Dual::constant(1.0008) + f0 * (Dual::constant(0.1926) + f0 * 1.8962)
        }
        GgaXKind::Rge2 => {
            let u = s2 * (MU_GE / KAPPA_PBE);
            Dual::constant(1.0) + (u + u * u) / (Dual::constant(1.0) + u + u * u) * KAPPA_PBE
        }
        GgaXKind::Sogga11 { kappa, mu, a, b } => {
            let x = s2 * (mu / kappa);
            let f0 = x / (x + 1.0);
            let f1 = -(-x).expm1();
            let mut sum_a = Dual::constant(a[5]);
            let mut sum_b = Dual::constant(b[5]);
            for i in (0..5).rev() {
                sum_a = sum_a * f0 + a[i];
                sum_b = sum_b * f1 + b[i];
            }
            sum_a + sum_b
        }
        GgaXKind::C09x => {
            let mu = 0.0617;
            let kappa = 1.245;
            let alpha = 0.0483;
            Dual::constant(1.0)
                + s2 * mu * (-s2 * alpha).exp()
                + (-(-s2 * (0.5 * alpha)).expm1()) * kappa
        }
        GgaXKind::Lspbe { kappa, mu, alpha } => {
            Dual::constant(1.0)
                + (s2 * (kappa * mu)) / (s2 * mu + kappa)
                - (-(-s2 * alpha).expm1()) * (kappa + 1.0)
        }
        GgaXKind::Lsrpbe { kappa, mu, alpha } => {
            Dual::constant(1.0)
                + (-(-s2 * (mu / kappa)).expm1()) * kappa
                - (-(-s2 * alpha).expm1()) * (kappa + 1.0)
        }
        GgaXKind::Ol2 => {
            let p = s2 / X2S_SPIN_SQ;
            let x = if p.val > 0.0 { p.sqrt() } else { Dual::constant(0.0) };
            let aa = 2.0_f64.cbrt() * 0.07064 / X_FACTOR_C;
            let bb = aa;
            let cc = 4.0_f64.cbrt() * 0.07064 * 34.0135 / X_FACTOR_C;
            Dual::constant(aa) + p * (bb / 72.0) + x * cc / (x * 4.0 + 2.0_f64.cbrt())
        }
        GgaXKind::Htbs => {
            let s1 = 0.6_f64;
            let s2_lim = 2.6_f64;
            let eval_wc = |t: Dual| -> Dual {
                let wc_c = (146.0 / 2025.0) * (4.0 / 9.0) - (73.0 / 405.0) * (2.0 / 3.0) + (MU_PBE - MU_GE);
                let aux = t * MU_GE + t * (-t).exp() * (MU_PBE - MU_GE) + (t * t * wc_c).ln_1p();
                Dual::constant(1.0) + aux * KAPPA_PBE / (aux + KAPPA_PBE)
            };
            let eval_rpbe = |t: Dual| -> Dual {
                Dual::constant(1.0) + (-(-t * (MU_PBE / KAPPA_PBE)).expm1()) * KAPPA_PBE
            };
            if s2.val <= s1 * s1 {
                eval_wc(s2)
            } else if s2.val >= s2_lim * s2_lim {
                eval_rpbe(s2)
            } else {
                let d5 = (s1 - s2_lim).powi(5);
                let cc0 = s1.powi(3) * (s1 * s1 - 5.0 * s1 * s2_lim + 10.0 * s2_lim * s2_lim) / d5;
                let cc1 = -30.0 * s1 * s1 * s2_lim * s2_lim / d5;
                let cc2 = 30.0 * s1 * s2_lim * (s1 + s2_lim) / d5;
                let cc3 = -10.0 * (s1 * s1 + 4.0 * s1 * s2_lim + s2_lim * s2_lim) / d5;
                let cc4 = 15.0 * (s1 + s2_lim) / d5;
                let cc5 = -6.0 / d5;
                let s = s2.sqrt();
                let g = Dual::constant(cc0)
                    + s * (Dual::constant(cc1)
                        + s * (Dual::constant(cc2)
                            + s * (Dual::constant(cc3) + s * (Dual::constant(cc4) + s * cc5))));
                let wc = eval_wc(s2);
                let rpbe = eval_rpbe(s2);
                g * rpbe + (Dual::constant(1.0) - g) * wc
            }
        }
        GgaXKind::Airy { p } => {
            let s = if s2.val > 0.0 { s2.sqrt() } else { Dual::constant(0.0) };
            let sa2 = if s.val > 0.0 { s.powf(p[1]) } else { Dual::constant(0.0) };
            let t1 = (sa2 * p[0]) / (sa2 * p[2] + 1.0).powf(p[3]);
            let t2 = if p[4] == 0.0 && p[6] == 0.0 && p[8] == 0.0 {
                Dual::constant(1.0)
            } else {
                let sa6 = if s.val > 0.0 { s.powf(p[5]) } else { Dual::constant(0.0) };
                let sa8 = if s.val > 0.0 { s.powf(p[7]) } else { Dual::constant(0.0) };
                let sa10 = if s.val > 0.0 { s.powf(p[9]) } else { Dual::constant(0.0) };
                (Dual::constant(1.0) - sa6 * p[4] + sa8 * p[6]) / (sa10 * p[8] + 1.0)
            };
            t1 + t2
        }
        GgaXKind::Pbetrans => {
            let k_pbe = 0.814;
            let k_rev = 1.227;
            let mu = 0.219;
            let alpha = 2.0 * (3.0 * PI * PI).cbrt();
            let s = if s2.val > 0.0 { s2.sqrt() } else { Dual::constant(0.0) };
            let fermi = Dual::constant(1.0) / ((-(s - 3.0) * alpha).exp() + 1.0);
            let kappa = (Dual::constant(1.0) - fermi) * k_rev + fermi * k_pbe;
            Dual::constant(1.0) + (s2 * mu * kappa) / (kappa + s2 * mu)
        }
        GgaXKind::Chachiyo => {
            let cx = (2.0 / 9.0) * (PI / 3.0).cbrt() * 2.0_f64.powf(-1.0 / 3.0);
            let p = s2 / X2S_SPIN_SQ;
            let q = if p.val > 0.0 { p.sqrt() * cx } else { Dual::constant(0.0) };
            let h = if q.val < 1e-4 {
                // (q - ln(1+q)) / (q * ln(1+q)) = 1/2 - q/12 + q^2/24 - 19*q^3/720 + ...
                Dual::constant(0.5) - q / 12.0 + q * q / 24.0 - q.powi(3) * (19.0 / 720.0)
            } else {
                let l = q.ln_1p();
                (q - l) / (q * l)
            };
            let r = (h * 3.0) / (q * 3.0 + PI * PI);
            Dual::constant(1.0) + p * (cx * cx) * r
        }
        GgaXKind::Bkl { mu1, kappa, alpha, beta, gamma } => {
            Dual::constant(1.0)
                + ((-s2 * (alpha * mu1)).exp() - (-s2 * (beta * mu1)).exp()) * (gamma * kappa)
        }
        GgaXKind::Df3Opt2 => {
            let p = s2 / X2S_SPIN_SQ;
            let beta = MU_GE * X2S_SPIN_SQ;
            let gamma = beta / 0.58;
            Dual::constant(1.0) + (p * beta) / (p * gamma + 1.0).powf(0.8)
        }
        GgaXKind::S12 { a, b, c, d, e, bx } => {
            let p = s2 / X2S_SPIN_SQ;
            let u1 = p * c + p * p * d;
            let sat1 = u1 / (u1 + 1.0);
            let u2 = p * e;
            let sat2 = u2 / (u2 + 1.0);
            (Dual::constant(a) + sat1 * sat2 * b) * bx
        }
        GgaXKind::Sg4 => {
            let mu1 = 0.042;
            let mu2 = 0.26 - mu1;
            let k2 = -(mu2 * mu2) / (-0.195);
            let k1 = 0.804 - k2;
            let a = s2 * (mu1 / k1);
            let frac = if a.val <= 1.0 {
                let a2 = a * a;
                let a3 = a2 * a;
                let a4 = a2 * a2;
                let num = a + a2 + a3 + a4;
                num / (num + 1.0)
            } else {
                let w = Dual::constant(1.0) / a;
                let w2 = w * w;
                let w3 = w2 * w;
                let w4 = w2 * w2;
                let num = Dual::constant(1.0) + w + w2 + w3;
                num / (num + w4)
            };
            let u2 = s2 * (mu2 / k2);
            Dual::constant(1.0) + frac * k1 + (u2 / (u2 + 1.0)) * k2
        }
        GgaXKind::Pbepow => {
            let m = 100.0;
            let term = if s2.val <= 1.0 {
                ((s2 * (m * MU_PBE)) / (s2 * (m * MU_PBE) + KAPPA_PBE)).powf(m) - 1.0
            } else {
                (-(Dual::constant(KAPPA_PBE) / (s2 * (m * MU_PBE))).ln_1p() * m).expm1()
            };
            Dual::constant(1.0) - s2 * term * MU_PBE
        }
        GgaXKind::Q1d => {
            let pbe_sol = Dual::constant(1.0) + (s2 * (KAPPA_PBE * MU_GE)) / (s2 * MU_GE + KAPPA_PBE);
            let s4 = s2 * s2;
            let s6 = s4 * s2;
            (pbe_sol + (s2 + s4) * 0.06525) / (Dual::constant(1.0) + s4 + s6)
        }
    }
}

impl Functional for ExtraGgaExchange {
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.id).expect("ExtraGgaExchange info exists")
    }
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for ExtraGgaExchange {
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, sigma, Some(zk), None, None);
    }

    fn eval_exc_vxc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        zk: Option<&mut [f64]>,
        vrho: Option<&mut [f64]>,
        vsigma: Option<&mut [f64]>,
    ) {
        let kind = self.kind;
        eval_gga_x_from_fx_s2(self.spin, np, rho, sigma, zk, vrho, vsigma, |s2| {
            eval_fx_s2(kind, s2)
        });
    }

    fn eval_fxc(
        &self,
        _np: usize,
        _rho: &[f64],
        _sigma: &[f64],
        _v2rho2: Option<&mut [f64]>,
        _v2rhosigma: Option<&mut [f64]>,
        _v2sigma2: Option<&mut [f64]>,
    ) {
    }
}
