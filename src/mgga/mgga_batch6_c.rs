//! Batch MGGA-6 Groups C & D (6 functionals):
//! - VXC-only 3D: `XC_MGGA_X_BJ06` (207), `XC_MGGA_X_TB09` (208), `XC_MGGA_X_RPP09` (209)
//! - 2D MGGAs: `XC_MGGA_X_2D_PRHG07` (210), `XC_MGGA_X_2D_PRHG07_PRP10` (211, VXC-only),
//!   `XC_MGGA_X_2D_JS17` (609)

use std::f64::consts::PI;

use crate::autodiff::DualVec;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{MIN_DENSITY, X_FACTOR_C};
use crate::mgga::common::enforce_fhc_unpol;
use crate::mgga::mgga_batch6_b::{br89_v_dv, br89_x_dv};
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

const X_FACTOR_2D_C: f64 = 1.504505556127350098528211870828726895584; // 8 / (3 * sqrt(pi))
const X2S_2D: f64 = 0.1410473958869390717370198628901931464610; // 1 / (2 * sqrt(4 * pi))
const X2S_2D_SQ: f64 = X2S_2D * X2S_2D;

/// Principal branch of Lambert W function `W_0(z)` for `z >= -1/e` (Halley's method).
#[inline]
fn lambert_w0_scalar(z: f64) -> f64 {
    let neg_inv_e = -(-1.0_f64).exp();
    if z <= neg_inv_e {
        return -1.0;
    }
    if z.abs() < 1e-16 {
        return z;
    }
    let mut w = if z < 1.0 {
        let p = (2.0 * (std::f64::consts::E * z + 1.0)).sqrt();
        -1.0 + p * (1.0 - p * (1.0 / 3.0 - p * (11.0 / 72.0)))
    } else {
        let lz = z.ln();
        lz - lz.ln()
    };
    for _ in 0..32 {
        let ew = w.exp();
        let wew = w * ew;
        let diff = wew - z;
        let denom = ew * (w + 1.0) - (w + 2.0) * diff / (2.0 * w + 2.0);
        let step = diff / denom;
        w -= step;
        if step.abs() <= 2.0 * f64::EPSILON * (1.0 + w.abs()) {
            break;
        }
    }
    w
}

#[inline(always)]
fn lambert_w0_dv<const N: usize>(z: DualVec<N>) -> DualVec<N> {
    let w = lambert_w0_scalar(z.val);
    let dwdz = 1.0 / (w.exp() * (1.0 + w));
    let mut der = [0.0; N];
    for i in 0..N {
        der[i] = dwdz * z.der[i];
    }
    DualVec { val: w, der }
}

/// Modified Bessel functions `I_0(x)` and `I_1(x)` via power series / Hankel asymptotic series.
#[inline]
fn bessel_i0_i1_scalar(x_in: f64) -> (f64, f64) {
    let x = x_in.abs();
    let (i0, i1) = if x <= 18.0 {
        let half_x = 0.5 * x;
        let hx2 = half_x * half_x;
        let mut t0 = 1.0;
        let mut s0 = 1.0;
        let mut t1 = half_x;
        let mut s1 = half_x;
        for k in 1..60 {
            let kf = k as f64;
            t0 *= hx2 / (kf * kf);
            s0 += t0;
            t1 *= hx2 / (kf * (kf + 1.0));
            s1 += t1;
            if t0.abs() < 1e-16 * s0.abs() && t1.abs() < 1e-16 * s1.abs() {
                break;
            }
        }
        (s0, s1)
    } else {
        // Asymptotic expansion: I_nu(x) ~ exp(x) / sqrt(2*pi*x) * sum_k a_k / x^k
        let inv8x = 1.0 / (8.0 * x);
        let mut s0 = 1.0;
        let mut t0 = 1.0;
        let mut s1 = 1.0;
        let mut t1 = 1.0;
        for k in 1..20 {
            let kf = k as f64;
            let num0 = (2.0 * kf - 1.0).powi(2);
            t0 *= num0 * inv8x / kf;
            s0 += t0;
            let num1 = 4.0 - (2.0 * kf - 1.0).powi(2);
            t1 *= -num1 * inv8x / kf;
            s1 += t1;
            if t0.abs() < 1e-16 * s0.abs() && t1.abs() < 1e-16 * s1.abs() {
                break;
            }
        }
        let pref = x.exp() / (2.0 * PI * x).sqrt();
        (pref * s0, pref * s1)
    };
    (i0, if x_in < 0.0 { -i1 } else { i1 })
}

#[inline(always)]
fn bessel_i0_dv<const N: usize>(x: DualVec<N>) -> DualVec<N> {
    let (i0, i1) = bessel_i0_i1_scalar(x.val);
    let mut der = [0.0; N];
    for i in 0..N {
        der[i] = i1 * x.der[i];
    }
    DualVec { val: i0, der }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MggaBatch6CVariant {
    Bj06,
    Tb09,
    Rpp09,
    Prhg07_2d,
    Prhg07Prp10_2d,
    Js17_2d,
}

impl MggaBatch6CVariant {
    pub fn id(self) -> i32 {
        match self {
            Self::Bj06 => ids::XC_MGGA_X_BJ06,
            Self::Tb09 => ids::XC_MGGA_X_TB09,
            Self::Rpp09 => ids::XC_MGGA_X_RPP09,
            Self::Prhg07_2d => ids::XC_MGGA_X_2D_PRHG07,
            Self::Prhg07Prp10_2d => ids::XC_MGGA_X_2D_PRHG07_PRP10,
            Self::Js17_2d => ids::XC_MGGA_X_2D_JS17,
        }
    }
}

#[derive(Debug, Clone)]
pub struct MggaBatch6C {
    spin: Spin,
    variant: MggaBatch6CVariant,
}

impl MggaBatch6C {
    pub fn new(spin: Spin, variant: MggaBatch6CVariant) -> Self {
        Self { spin, variant }
    }

    pub fn from_id(id: i32, spin: Spin) -> Option<Self> {
        let variant = match id {
            ids::XC_MGGA_X_BJ06 => MggaBatch6CVariant::Bj06,
            ids::XC_MGGA_X_TB09 => MggaBatch6CVariant::Tb09,
            ids::XC_MGGA_X_RPP09 => MggaBatch6CVariant::Rpp09,
            ids::XC_MGGA_X_2D_PRHG07 => MggaBatch6CVariant::Prhg07_2d,
            ids::XC_MGGA_X_2D_PRHG07_PRP10 => MggaBatch6CVariant::Prhg07Prp10_2d,
            ids::XC_MGGA_X_2D_JS17 => MggaBatch6CVariant::Js17_2d,
            _ => return None,
        };
        Some(Self::new(spin, variant))
    }

    /// Evaluates BJ06 / TB09 / RPP09 potential `vrho` for a single spin channel.
    #[inline(always)]
    fn eval_tb09_vrho_chan(r_s: f64, s_s: f64, l_s: f64, t_s: f64, c: f64, alpha: f64) -> f64 {
        if r_s <= MIN_DENSITY {
            return 0.0;
        }
        let s_eff = enforce_fhc_unpol(r_s, s_s, t_s);
        let r43 = r_s.powf(4.0 / 3.0);
        let r53 = r_s * r_s.powf(2.0 / 3.0);
        let xs2 = s_eff / (r43 * r43);
        let u = l_s / r53;
        let t = t_s / r53;
        let q = (u - 4.0 * 0.8 * t + 0.8 * 0.5 * xs2) / 6.0;
        let x = br89_x_dv(DualVec::<1>::constant(q));
        let v_br89 = br89_v_dv(x).val;
        let c_heg = (3.0 * c - 2.0) * (5.0 / 12.0_f64).sqrt() / PI;
        let floor = f64::EPSILON.powf(2.0 / 3.0);
        let curv = (t - alpha * xs2 / 8.0).max(floor);
        (c * X_FACTOR_C * v_br89 + c_heg * (2.0 * curv).sqrt()) * r_s.cbrt()
    }

    /// Evaluates 2D PRHG07-PRP10 potential `vrho` for a single spin channel.
    #[inline(always)]
    fn eval_prp10_2d_vrho_chan(r_s: f64, s_s: f64, l_s: f64, t_s: f64) -> f64 {
        if r_s <= MIN_DENSITY {
            return 0.0;
        }
        let s_eff = enforce_fhc_unpol(r_s, s_s, t_s);
        let r2 = r_s * r_s;
        let r3 = r2 * r_s;
        let xs2 = s_eff / r3;
        let u = l_s / r2;
        let t = t_s / r2;
        let c_val = (u - 4.0 * t + 0.5 * xs2) / 4.0;
        let arg = (c_val / PI).max(-0.9999999999) * (-1.0_f64).exp();
        let y = lambert_w0_scalar(arg) + 1.0;
        let (i0, _) = bessel_i0_i1_scalar(0.5 * y);
        let floor = f64::EPSILON.powf(2.0 / 3.0);
        let curv = (t - xs2 / 8.0).max(floor);
        let c_prp = 2.0 * 2.0_f64.sqrt() / (3.0 * PI);
        -(PI * i0 - c_prp * (2.0 * curv).sqrt()) * r_s.sqrt()
    }
}

impl Functional for MggaBatch6C {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.variant.id()).expect("MGGA Batch 6C info")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for MggaBatch6C {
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
        mut zk: Option<&mut [f64]>,
        mut vrho: Option<&mut [f64]>,
        mut vsigma: Option<&mut [f64]>,
        mut vlapl: Option<&mut [f64]>,
        mut vtau: Option<&mut [f64]>,
    ) {
        match self.variant {
            MggaBatch6CVariant::Bj06 | MggaBatch6CVariant::Tb09 | MggaBatch6CVariant::Rpp09 => {
                if let Some(ref mut z) = zk { z.fill(0.0); }
                if let Some(ref mut vs) = vsigma { vs.fill(0.0); }
                if let Some(ref mut vl) = vlapl { vl.fill(0.0); }
                if let Some(ref mut vt) = vtau { vt.fill(0.0); }
                let (c, alpha) = match self.variant {
                    MggaBatch6CVariant::Bj06 | MggaBatch6CVariant::Tb09 => (1.0, 0.0),
                    MggaBatch6CVariant::Rpp09 => (1.0, 1.0),
                    _ => unreachable!(),
                };
                if let Some(ref mut vr) = vrho {
                    match self.spin {
                        Spin::Unpolarized => {
                            for i in 0..np {
                                let l = lapl.map_or(0.0, |a| a[i]);
                                vr[i] = Self::eval_tb09_vrho_chan(
                                    0.5 * rho[i],
                                    0.25 * sigma[i],
                                    0.5 * l,
                                    0.5 * tau[i],
                                    c,
                                    alpha,
                                );
                            }
                        }
                        Spin::Polarized => {
                            for i in 0..np {
                                let la = lapl.map_or(0.0, |a| a[2 * i]);
                                let lb = lapl.map_or(0.0, |a| a[2 * i + 1]);
                                vr[2 * i] = Self::eval_tb09_vrho_chan(
                                    rho[2 * i],
                                    sigma[3 * i],
                                    la,
                                    tau[2 * i],
                                    c,
                                    alpha,
                                );
                                vr[2 * i + 1] = Self::eval_tb09_vrho_chan(
                                    rho[2 * i + 1],
                                    sigma[3 * i + 2],
                                    lb,
                                    tau[2 * i + 1],
                                    c,
                                    alpha,
                                );
                            }
                        }
                    }
                }
            }
            MggaBatch6CVariant::Prhg07Prp10_2d => {
                if let Some(ref mut z) = zk { z.fill(0.0); }
                if let Some(ref mut vs) = vsigma { vs.fill(0.0); }
                if let Some(ref mut vl) = vlapl { vl.fill(0.0); }
                if let Some(ref mut vt) = vtau { vt.fill(0.0); }
                if let Some(ref mut vr) = vrho {
                    match self.spin {
                        Spin::Unpolarized => {
                            for i in 0..np {
                                let l = lapl.map_or(0.0, |a| a[i]);
                                vr[i] = Self::eval_prp10_2d_vrho_chan(
                                    0.5 * rho[i],
                                    0.25 * sigma[i],
                                    0.5 * l,
                                    0.5 * tau[i],
                                );
                            }
                        }
                        Spin::Polarized => {
                            for i in 0..np {
                                let la = lapl.map_or(0.0, |a| a[2 * i]);
                                let lb = lapl.map_or(0.0, |a| a[2 * i + 1]);
                                vr[2 * i] = Self::eval_prp10_2d_vrho_chan(
                                    rho[2 * i],
                                    sigma[3 * i],
                                    la,
                                    tau[2 * i],
                                );
                                vr[2 * i + 1] = Self::eval_prp10_2d_vrho_chan(
                                    rho[2 * i + 1],
                                    sigma[3 * i + 2],
                                    lb,
                                    tau[2 * i + 1],
                                );
                            }
                        }
                    }
                }
            }
            MggaBatch6CVariant::Prhg07_2d | MggaBatch6CVariant::Js17_2d => {
                let is_prhg = self.variant == MggaBatch6CVariant::Prhg07_2d;
                let eval_chan = |r_s: f64, s_s: f64, l_s: f64, t_s: f64| -> DualVec<4> {
                    if r_s <= MIN_DENSITY {
                        return DualVec::constant(0.0);
                    }
                    let s_eff = enforce_fhc_unpol(r_s, s_s, t_s);
                    let r = DualVec::<4>::var(r_s, 0);
                    let s = DualVec::<4>::var(s_eff, 1);
                    let l = DualVec::<4>::var(l_s, 2);
                    let t = DualVec::<4>::var(t_s, 3);
                    let r2 = r * r;
                    let r3 = r2 * r;
                    let xs2 = s / r3;
                    let u = l / r2;
                    let ts = t / r2;
                    let fx = if is_prhg {
                        let c_val = (u - 4.0 * ts + 0.5 * xs2) / 4.0;
                        let arg = (c_val / PI).max_val(-0.9999999999) * (-1.0_f64).exp();
                        let y = lambert_w0_dv(arg) + 1.0;
                        0.5 * (PI / X_FACTOR_2D_C) * bessel_i0_dv(0.5 * y)
                    } else {
                        const LAMBDA: f64 = 0.74;
                        const BETA: f64 = 30.0;
                        let two_l_m1_sq = (2.0 * LAMBDA - 1.0).powi(2);
                        let c_lam = LAMBDA * LAMBDA - LAMBDA + 0.5;
                        let s2 = X2S_2D_SQ * xs2;
                        let y = two_l_m1_sq * s2;
                        let ff = (1.0 + 90.0 * y + BETA * y * y).powf(1.0 / 15.0);
                        let r_term = (1.0 - 3.0 * c_lam) * (4.0 * PI - ts) / (4.0 * PI)
                            + (128.0 / 21.0) * y;
                        1.0 / ff + 0.4 * r_term / (ff * ff * ff)
                    };
                    -X_FACTOR_2D_C * r.powf(1.5) * fx
                };

                match self.spin {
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
                            let e_s = eval_chan(0.5 * r, 0.25 * sigma[i], 0.5 * l, 0.5 * tau[i]);
                            if let Some(ref mut z) = zk { z[i] = 2.0 * e_s.val / r; }
                            if let Some(ref mut vr) = vrho { vr[i] = e_s.der[0]; }
                            if let Some(ref mut vs) = vsigma { vs[i] = 0.5 * e_s.der[1]; }
                            if let Some(ref mut vl) = vlapl { vl[i] = e_s.der[2]; }
                            if let Some(ref mut vt) = vtau { vt[i] = e_s.der[3]; }
                        }
                    }
                    Spin::Polarized => {
                        for i in 0..np {
                            let ra = rho[2 * i];
                            let rb = rho[2 * i + 1];
                            let rtot = ra + rb;
                            if rtot <= MIN_DENSITY {
                                if let Some(ref mut z) = zk { z[i] = 0.0; }
                                if let Some(ref mut vr) = vrho {
                                    vr[2 * i] = 0.0;
                                    vr[2 * i + 1] = 0.0;
                                }
                                if let Some(ref mut vs) = vsigma {
                                    vs[3 * i] = 0.0;
                                    vs[3 * i + 1] = 0.0;
                                    vs[3 * i + 2] = 0.0;
                                }
                                if let Some(ref mut vl) = vlapl {
                                    vl[2 * i] = 0.0;
                                    vl[2 * i + 1] = 0.0;
                                }
                                if let Some(ref mut vt) = vtau {
                                    vt[2 * i] = 0.0;
                                    vt[2 * i + 1] = 0.0;
                                }
                                continue;
                            }
                            let la = lapl.map_or(0.0, |a| a[2 * i]);
                            let lb = lapl.map_or(0.0, |a| a[2 * i + 1]);
                            let ea = eval_chan(ra, sigma[3 * i], la, tau[2 * i]);
                            let eb = eval_chan(rb, sigma[3 * i + 2], lb, tau[2 * i + 1]);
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
                                vt[2 * i] = ea.der[3];
                                vt[2 * i + 1] = eb.der[3];
                            }
                        }
                    }
                }
            }
        }
    }
}
