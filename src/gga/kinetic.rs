//! Complete set of remaining GGA kinetic energy functionals (`XC_GGA_K_*`):
//! - APBE family: APBE (185), REVAPBE (55), TW1..4 (187..190), APBEINT (54), REVAPBEINT (53)
//! - DK rational family: DK (516), PERDEW (517), VSK (518), VJKS (519), ERNZERHOF (520)
//! - GDS08 family: GDS08 (591), GHDS10 (592), GHDS10R (593), TKVLN (594)
//! - MPBE family: PBE2 (616), PBE3 (595), PBE4 (596)
//! - LLP/B88/PW86/PW91 kinetic: LLP (522), FR_B88 (514), FR_PW86 (515), LC94 (521)
//! - Standalone kinetic GGAs: PEARSON (511), OL1 (512), OL2 (513), THAKKAR (523),
//!   MEYER (57), RATIONAL_P (218), PG1 (219), EXP4 (597), LKT (613), VT84F (619),
//!   LGAP (620), LGAP_GE (633)

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::MIN_DENSITY;
use crate::gga::{cf_tf, eval_gga_k_from_fk_s2, X2S_SPIN, X2S_SPIN_SQ};
use crate::traits::{Functional, GgaFunctional};
use crate::types::{FunctionalInfo, Spin};

const X_FACTOR_C: f64 = 0.9305257363491000250020102180716672510262;
const K_FACTOR_C: f64 = 4.557799872345597137288163759599305358515;

#[derive(Debug, Clone, Copy)]
pub enum GgaKineticKind {
    // APBE / PBE-form kinetic: F_k(s^2) = 1 + kappa * mu * s^2 / (kappa + mu * s^2)
    PbeForm { kappa: f64, mu: f64 },
    // APBEINT / REVAPBEINT
    PbeintForm { kappa: f64, alpha: f64, mu_pbe: f64, mu_ge: f64 },
    // DK rational form in p = x^2 = s^2 / X2S^2
    DkRational { aa: [f64; 5], bb: [f64; 5] },
    // MPBE form: 1 + c1*u + c2*u^2 + c3*u^3 with u = s^2 / (1 + a*s^2)
    Mpbe { a: f64, c1: f64, c2: f64, c3: f64 },
    // B88-form kinetic: 1 + (beta/X_FACTOR_C) * x^2 / (1 + gamma*beta*x*asinh(x))
    B88Form { beta: f64, gamma: f64 },
    // PW86-form kinetic: (1 + a*s^2 + b*s^4 + c*s^6)^(1/15)
    FrPw86,
    // LC94 (PW91-form kinetic)
    Lc94,
    // Standalone
    Pearson,
    Ol1,
    Ol2,
    Thakkar,
    Meyer,
    RationalP { c2: f64, p: f64 },
    Pg1 { mu: f64 },
    Exp4,
    Lkt { a: f64 },
    Vt84f { mu: f64, alpha: f64 },
    Lgap { kappa: f64, mu: [f64; 3] },
    LgapGe { mu: [f64; 3] },
}

#[derive(Debug, Clone)]
pub struct GgaKinetic {
    id: i32,
    spin: Spin,
    kind: GgaKineticKind,
}

impl GgaKinetic {
    pub fn from_id(id: i32, spin: Spin) -> Option<Self> {
        let kins = X2S_SPIN_SQ;
        let kinx = (5.0 / 27.0) * kins;
        let kind = match id {
            ids::XC_GGA_K_APBE => GgaKineticKind::PbeForm { kappa: 0.8040, mu: 0.23889 },
            ids::XC_GGA_K_REVAPBE => GgaKineticKind::PbeForm { kappa: 1.245, mu: 0.23889 },
            ids::XC_GGA_K_TW1 => GgaKineticKind::PbeForm { kappa: 0.8209, mu: 0.2335 },
            ids::XC_GGA_K_TW2 => GgaKineticKind::PbeForm { kappa: 0.6774, mu: 0.2371 },
            ids::XC_GGA_K_TW3 => GgaKineticKind::PbeForm { kappa: 0.8438, mu: 0.2319 },
            ids::XC_GGA_K_TW4 => GgaKineticKind::PbeForm { kappa: 0.8589, mu: 0.2309 },
            ids::XC_GGA_K_APBEINT => GgaKineticKind::PbeintForm {
                kappa: 0.8040, alpha: 5.0 / 3.0, mu_pbe: 0.23899, mu_ge: 5.0 / 27.0,
            },
            ids::XC_GGA_K_REVAPBEINT => GgaKineticKind::PbeintForm {
                kappa: 1.245, alpha: 5.0 / 3.0, mu_pbe: 0.23899, mu_ge: 5.0 / 27.0,
            },
            ids::XC_GGA_K_DK => GgaKineticKind::DkRational {
                aa: [1.0, 0.95 * kinx, 14.281111 * kinx.powi(2), -19.57962 * kinx.powi(3), 26.64765 * kinx.powi(4)],
                bb: [1.0, -0.05 * kinx, 9.99802 * kinx.powi(2), 2.96805 * kinx.powi(3), 0.0],
            },
            ids::XC_GGA_K_PERDEW => GgaKineticKind::DkRational {
                aa: [1.0, 88.3960 * kins, 16.3683 * kins.powi(2), 0.0, 0.0],
                bb: [1.0, 88.2108 * kins, 0.0, 0.0, 0.0],
            },
            ids::XC_GGA_K_VSK => GgaKineticKind::DkRational {
                aa: [1.0, 0.95 * kinx, 0.0, 9.0 * 0.396 * kinx.powi(3), 0.0],
                bb: [1.0, -0.05 * kinx, 0.396 * kinx.powi(2), 0.0, 0.0],
            },
            ids::XC_GGA_K_VJKS => GgaKineticKind::DkRational {
                aa: [1.0, 0.8944 * kins, 0.0, -0.0431 * kins.powi(3), 0.0],
                bb: [1.0, 0.6511 * kins, 0.0431 * kins.powi(2), 0.0, 0.0],
            },
            ids::XC_GGA_K_ERNZERHOF => GgaKineticKind::DkRational {
                aa: [135.0, 28.0 * kins, 5.0 * kins.powi(2), 0.0, 0.0],
                bb: [135.0, 3.0 * kins, 0.0, 0.0, 0.0],
            },
            ids::XC_GGA_K_PBE2 => GgaKineticKind::Mpbe { a: 0.2942, c1: 2.0309, c2: 0.0, c3: 0.0 },
            ids::XC_GGA_K_PBE3 => GgaKineticKind::Mpbe { a: 4.1355, c1: -3.7425, c2: 50.258, c3: 0.0 },
            ids::XC_GGA_K_PBE4 => GgaKineticKind::Mpbe { a: 1.7107, c1: -7.2333, c2: 61.645, c3: -93.683 },
            ids::XC_GGA_K_LLP => {
                let beta = X_FACTOR_C * 0.0044188;
                GgaKineticKind::B88Form { beta, gamma: 0.0253 / beta }
            }
            ids::XC_GGA_K_FR_B88 => {
                let beta = X_FACTOR_C * 0.004596;
                GgaKineticKind::B88Form { beta, gamma: 0.02774 / beta }
            }
            ids::XC_GGA_K_FR_PW86 => GgaKineticKind::FrPw86,
            ids::XC_GGA_K_LC94 => GgaKineticKind::Lc94,
            ids::XC_GGA_K_PEARSON => GgaKineticKind::Pearson,
            ids::XC_GGA_K_OL1 => GgaKineticKind::Ol1,
            ids::XC_GGA_K_OL2 => GgaKineticKind::Ol2,
            ids::XC_GGA_K_THAKKAR => GgaKineticKind::Thakkar,
            ids::XC_GGA_K_MEYER => GgaKineticKind::Meyer,
            ids::XC_GGA_K_RATIONAL_P => GgaKineticKind::RationalP { c2: 0.7687, p: 1.5 },
            ids::XC_GGA_K_PG1 => GgaKineticKind::Pg1 { mu: 1.0 },
            ids::XC_GGA_K_EXP4 => GgaKineticKind::Exp4,
            ids::XC_GGA_K_LKT => GgaKineticKind::Lkt { a: 1.3 },
            ids::XC_GGA_K_VT84F => GgaKineticKind::Vt84f { mu: 2.778, alpha: 1.2965 },
            ids::XC_GGA_K_LGAP => GgaKineticKind::Lgap {
                kappa: 0.8,
                mu: [0.016375, 0.2317340703125, 0.036536516531615524505],
            },
            ids::XC_GGA_K_LGAP_GE => GgaKineticKind::LgapGe {
                mu: [0.0131, 0.18528, 0.0262],
            },
            _ => return None,
        };
        Some(Self { id, spin, kind })
    }
}

#[inline(always)]
fn eval_x_asinh_cx(c: f64, t: Dual) -> Dual {
    // s * asinh(c * s) with t = s^2
    if t.val < 1e-8 {
        let ct = t * (c * c);
        t * c * (Dual::constant(1.0) - ct / 6.0 + ct * ct * (3.0 / 40.0))
    } else {
        let s = t.sqrt();
        s * (s * c).asinh()
    }
}

#[inline(always)]
fn eval_meyer_one_minus_feta_over_w(w: Dual) -> Dual {
    if w.val < 1e-4 {
        // Series of (1 - (1-w)*atanh(sqrt(w))/sqrt(w)) / (2*w)
        // = 1/3 + w/15 + w^2/35 + w^3/63 + w^4/99 + ...
        // General term: w^k / ((2k+1)*(2k+3))
        let mut sum = Dual::constant(0.0);
        let mut wk = Dual::constant(1.0);
        for k in 0..8 {
            let denom = ((2 * k + 1) * (2 * k + 3)) as f64;
            sum = sum + wk / denom;
            wk = wk * w;
        }
        sum
    } else {
        let y = w.sqrt();
        let ratio = if w.val < 1.0 {
            y.atanh() / y
        } else {
            ((y + 1.0) / (y - 1.0)).ln() / (y * 2.0)
        };
        (Dual::constant(1.0) - (Dual::constant(1.0) - w) * ratio) / (w * 2.0)
    }
}

#[inline(always)]
fn eval_fk_s2(kind: GgaKineticKind, s2: Dual) -> Dual {
    match kind {
        GgaKineticKind::PbeForm { kappa, mu } => {
            Dual::constant(1.0) + (s2 * (kappa * mu)) / (s2 * mu + kappa)
        }
        GgaKineticKind::PbeintForm { kappa, alpha, mu_pbe, mu_ge } => {
            let mu = Dual::constant(mu_ge) + (s2 * (alpha * (mu_pbe - mu_ge))) / (s2 * alpha + 1.0);
            Dual::constant(1.0) + (mu * s2 * kappa) / (mu * s2 + kappa)
        }
        GgaKineticKind::DkRational { aa, bb } => {
            let p = s2 / X2S_SPIN_SQ;
            let mut num = Dual::constant(aa[0]);
            let mut den = Dual::constant(bb[0]);
            let mut pk = p;
            for i in 1..5 {
                num = num + pk * aa[i];
                den = den + pk * bb[i];
                pk = pk * p;
            }
            num / den
        }
        GgaKineticKind::Mpbe { a, c1, c2, c3 } => {
            let u = s2 / (s2 * a + 1.0);
            Dual::constant(1.0) + u * (Dual::constant(c1) + u * (Dual::constant(c2) + u * c3))
        }
        GgaKineticKind::B88Form { beta, gamma } => {
            let p = s2 / X2S_SPIN_SQ;
            let x_asinh = eval_x_asinh_cx(1.0, p);
            Dual::constant(1.0) + (p * (beta / X_FACTOR_C)) / (x_asinh * (gamma * beta) + 1.0)
        }
        GgaKineticKind::FrPw86 => {
            let s4 = s2 * s2;
            (Dual::constant(1.0) + s2 * 2.208 + s4 * 9.27 + s4 * s2 * 0.2).powf(1.0 / 15.0)
        }
        GgaKineticKind::Lc94 => {
            let a = 0.093907;
            let b = 76.320;
            let c = 0.26608;
            let d = -0.0809615;
            let f = 0.000057767;
            let alpha = 100.0;
            let xas = eval_x_asinh_cx(b, s2);
            let num = Dual::constant(1.0) + xas * a + (Dual::constant(c) + (-s2 * alpha).exp() * d) * s2;
            let den = Dual::constant(1.0) + xas * a + s2 * s2 * f;
            num / den
        }
        GgaKineticKind::Pearson => {
            Dual::constant(1.0) + s2 * (5.0 / 27.0) / (s2.powi(3) + 1.0)
        }
        GgaKineticKind::Ol1 => {
            let p = s2 / X2S_SPIN_SQ;
            let x = if p.val > 0.0 { p.sqrt() } else { Dual::constant(0.0) };
            Dual::constant(1.0) + (p / 72.0 + x * (0.00677 * 2.0_f64.cbrt())) / K_FACTOR_C
        }
        GgaKineticKind::Ol2 => {
            let p = s2 / X2S_SPIN_SQ;
            let x = if p.val > 0.0 { p.sqrt() } else { Dual::constant(0.0) };
            let bb = 1.0 / K_FACTOR_C;
            let cc = 0.0887 * 4.0_f64.cbrt() / K_FACTOR_C;
            Dual::constant(1.0) + p * (bb / 72.0) + x * cc / (x * 4.0 + 2.0_f64.cbrt())
        }
        GgaKineticKind::Thakkar => {
            let p = s2 / X2S_SPIN_SQ;
            let x = if p.val > 0.0 { p.sqrt() } else { Dual::constant(0.0) };
            let xas = eval_x_asinh_cx(1.0, p);
            let f0 = Dual::constant(1.0) + (p * 0.0055) / (xas * 0.0253 + 1.0);
            let f1 = -x * 0.072 / (x * (2.0 * 4.0_f64.cbrt()) + 1.0);
            f0 + f1
        }
        GgaKineticKind::Meyer => {
            let w = s2 / 36.0;
            let lam = if w.val <= 1.0 {
                let g = eval_meyer_one_minus_feta_over_w(w);
                g / ((Dual::constant(1.0) - w * g) * 3.0)
            } else {
                let v = Dual::constant(1.0) / w;
                let gv = eval_meyer_one_minus_feta_over_w(v);
                (Dual::constant(1.0) - v * gv) / (gv * 3.0)
            };
            Dual::constant(1.0) + lam * s2 * (5.0 / 3.0)
        }
        GgaKineticKind::RationalP { c2, p } => {
            (Dual::constant(1.0) + s2 * (c2 / p)).powf(-p)
        }
        GgaKineticKind::Pg1 { mu } => s2 * (5.0 / 3.0) + (-s2 * mu).exp(),
        GgaKineticKind::Exp4 => {
            let s4 = s2 * s2;
            (-(-s2 * 199.81).expm1()) * 0.8524 + (-(-s4 * 4.3476).expm1()) * 1.2264
        }
        GgaKineticKind::Lkt { a } => {
            let sech = if s2.val < 1e-8 {
                let u = s2 * (a * a);
                Dual::constant(1.0) - u * 0.5 + u * u * (5.0 / 24.0)
            } else {
                let t = (-s2.sqrt() * a).exp();
                (t * 2.0) / (t * t + 1.0)
            };
            sech + s2 * (5.0 / 3.0)
        }
        GgaKineticKind::Vt84f { mu, alpha } => {
            let t1 = -(s2 * mu * (-s2 * alpha).exp()) / (s2 * mu + 1.0);
            let y = s2 * s2 * alpha;
            let expm1_over = if y.val < 1e-6 {
                Dual::constant(1.0) - y * 0.5 + y * y / 6.0 - y.powi(3) / 24.0
            } else {
                -(-y).expm1() / y
            };
            let t2 = s2 * (Dual::constant(1.0) - s2) * expm1_over * alpha;
            Dual::constant(1.0) + t1 + t2 + s2 * (5.0 / 3.0)
        }
        GgaKineticKind::Lgap { kappa, mu } => {
            let s = if s2.val > 0.0 { s2.sqrt() } else { Dual::constant(0.0) };
            let poly = s * mu[0] + s2 * mu[1] + s * s2 * mu[2];
            Dual::constant(1.0) + (-(-poly).expm1()) * kappa
        }
        GgaKineticKind::LgapGe { mu } => {
            let s = if s2.val > 0.0 { s2.sqrt() } else { Dual::constant(0.0) };
            Dual::constant(1.0) + s * mu[0] + s2 * mu[1] + s * s2 * mu[2]
        }
    }
}

impl Functional for GgaKinetic {
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.id).expect("GGA kinetic info exists")
    }
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for GgaKinetic {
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
        eval_gga_k_from_fk_s2(self.spin, np, rho, sigma, zk, vrho, vsigma, |s2| {
            eval_fk_s2(kind, s2)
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

/// GDS08 / GHDS10 / GHDS10R / TKVLN kinetic energy functionals (`gga_k_gds08.c`, IDs 591..594).
#[derive(Debug, Clone)]
pub struct Gds08Kinetic {
    id: i32,
    spin: Spin,
    lambda: f64,
    gamma: f64,
    a: f64,
    b: f64,
    c: f64,
}

impl Gds08Kinetic {
    pub fn from_id(id: i32, spin: Spin) -> Option<Self> {
        let (lambda, gamma, a, b, c) = match id {
            ids::XC_GGA_K_GDS08 => (1.0, 0.0, 0.860, 0.224, 0.0),
            ids::XC_GGA_K_GHDS10 => (1.0, 1.0, 1.02, 0.163, 0.0),
            ids::XC_GGA_K_GHDS10R => (1.0, 1.0, 0.61434e-1, 0.61317e-2, 0.0),
            ids::XC_GGA_K_TKVLN => (1.0, 1.0, 0.45960e-1, 0.65545e-2, 0.23131e-3),
            _ => return None,
        };
        Some(Self { id, spin, lambda, gamma, a, b, c })
    }
}

impl Functional for Gds08Kinetic {
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.id).expect("GDS08 kinetic info exists")
    }
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for Gds08Kinetic {
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, sigma, Some(zk), None, None);
    }

    fn eval_exc_vxc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        mut zk: Option<&mut [f64]>,
        mut vrho: Option<&mut [f64]>,
        vsigma: Option<&mut [f64]>,
    ) {
        let lam_53 = self.lambda * (5.0 / 3.0);
        let gam = self.gamma;
        eval_gga_k_from_fk_s2(
            self.spin,
            np,
            rho,
            sigma,
            zk.as_deref_mut(),
            vrho.as_deref_mut(),
            vsigma,
            |s2| s2 * lam_53 + gam,
        );
        // Add the density-dependent term: sum_s rho_s * (A + B*ln(2*rho_s) + C*ln(2*rho_s)^2)
        let eval_ws = |rs: f64| -> (f64, f64) {
            if rs <= MIN_DENSITY {
                return (0.0, 0.0);
            }
            let r = Dual::var(rs);
            let l = (r * 2.0).ln();
            let e = r * (Dual::constant(self.a) + l * self.b + l * l * self.c);
            (e.val, e.der)
        };
        let _ = (PI, cf_tf, X2S_SPIN);
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    if r <= MIN_DENSITY { continue; }
                    let (es, vs) = eval_ws(0.5 * r);
                    if let Some(z) = zk.as_deref_mut() { z[i] += (2.0 * es) / r; }
                    if let Some(v) = vrho.as_deref_mut() { v[i] += vs; }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let rtot = ra + rb;
                    if rtot <= MIN_DENSITY { continue; }
                    let (ea, va) = eval_ws(ra);
                    let (eb, vb) = eval_ws(rb);
                    if let Some(z) = zk.as_deref_mut() { z[i] += (ea + eb) / rtot; }
                    if let Some(v) = vrho.as_deref_mut() {
                        v[2 * i] += va;
                        v[2 * i + 1] += vb;
                    }
                }
            }
        }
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
