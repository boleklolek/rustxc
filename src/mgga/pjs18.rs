//! Patra, Jana and Samal 2018 screened range-separated TM meta-GGA exchange
//! (XC_HYB_MGGA_X_PJS18, ID = 706)
//!
//! Reference:
//! - B. Patra, S. Jana, and P. Samal, Phys. Chem. Chem. Phys. 20, 8991 (2018)

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{CX_SLATER, MIN_DENSITY, MIN_GRADIENT, ONE_THIRD};
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

const TM_LAMBDA: f64 = 0.6866;
const TM_BETA: f64 = 79.873;

/// 16-point Gauss-Legendre nodes and weights on [0, 1] for cancellation-free
/// evaluation of the erf attenuation integrals `int_0^1 w(t) (1 - exp(-t^2/(4a^2))) dt`.
const GL16_T: [f64; 16] = [
    0.005299532504175034, 0.027712488463383712, 0.06718439880608413,  0.12229779582249848,
    0.19106187779867812,  0.2709916111713863,   0.35919822461037054,  0.45249374508118127,
    0.5475062549188187,   0.6408017753896295,   0.7290083888286137,   0.8089381222013219,
    0.8777022041775015,   0.9328156011939159,   0.9722875115366163,   0.994700467495825,
];
const GL16_W: [f64; 16] = [
    0.013576229705877047, 0.031126761969323946, 0.04757925584124639,  0.062314485627766936,
    0.07479799440828837,  0.08457825969750127,  0.09130170752246179,  0.09472530522753425,
    0.09472530522753425,  0.09130170752246179,  0.08457825969750127,  0.07479799440828837,
    0.062314485627766936, 0.04757925584124639,  0.031126761969323946, 0.013576229705877047,
];

#[inline(always)]
fn eval_attenuation_quad(a: Dual) -> (Dual, Dual, Dual) {
    let inv4a2 = Dual::constant(0.25) / (a * a);
    let mut f1 = Dual::constant(0.0);
    let mut f2 = Dual::constant(0.0);
    let mut f3 = Dual::constant(0.0);
    for k in 0..16 {
        let t = GL16_T[k];
        let wt = GL16_W[k];
        let omt = 1.0 - t;
        let omt2 = omt * omt;
        let ker = -(-(inv4a2 * (t * t))).expm1();
        let w1 = (4.0 / 3.0) * omt2 * (2.0 + t);
        let w2 = 12.0 * t * omt2 * (3.0 - 4.0 * t - 2.0 * t * t);
        let t2 = t * t;
        let w3 = (-8.0 / 7.0) * omt2 * omt2 * (10.0 * t2 * t2 * t + 40.0 * t2 * t2 + 55.0 * t2 * t + 20.0 * t2 - 16.0 * t - 4.0);
        f1 = f1 + ker * (wt * w1);
        f2 = f2 + ker * (wt * w2);
        f3 = f3 + ker * (wt * w3);
    }
    (f1, f2, f3)
}

#[inline(always)]
fn eval_attenuation_small_a(a: Dual) -> (Dual, Dual, Dual) {
    let a2 = a * a;
    let a3 = a2 * a;
    let a4 = a2 * a2;
    let inv2a = Dual::constant(0.5) / a;
    let e = (-(Dual::constant(0.25) / a2)).exp();
    let e_m1 = (-(Dual::constant(0.25) / a2)).expm1();
    let sqrt_pi = PI.sqrt();
    let erf_term = inv2a.erf() * sqrt_pi;

    // attenuation_erf(a) = 1 - 8/3*a*(sqrt(pi)*erf(1/(2a)) + (2a - 4a^3)*exp(-1/(4a^2)) - 3a + 4a^3)
    let f1 = Dual::constant(1.0)
        - a * (erf_term + a * (Dual::constant(2.0) - a2 * 4.0) * e_m1 - a) * (8.0 / 3.0);

    // attenuation_erf_f20(a)
    let f2 = Dual::constant(1.0)
        + a2 * ((a2 * 20.0 - a4 * 64.0) * e - Dual::constant(3.0) - a2 * 36.0 + a4 * 64.0
            + a * erf_term * 10.0)
            * 24.0;

    // attenuation_erf_f30(a)
    let a5 = a4 * a;
    let a6 = a4 * a2;
    let a7 = a6 * a;
    let a9 = a7 * a2;
    let f3 = Dual::constant(1.0)
        + a * ((-a * 8.0 + a3 * 256.0 - a5 * 576.0 + a7 * 3840.0 - a9 * 122880.0) * e
            + a3 * (Dual::constant(-35.0) + a2 * 224.0 - a4 * 1440.0 + a6 * 5120.0) * 24.0
            + erf_term * (a2 * 60.0 - 2.0) * 2.0)
            * (8.0 / 7.0);

    (f1, f2, f3)
}

#[derive(Debug, Clone)]
pub struct Pjs18Exchange {
    spin: Spin,
    omega: f64,
}

impl Pjs18Exchange {
    pub fn new(spin: Spin) -> Self {
        Self { spin, omega: 0.33 }
    }

    pub fn with_omega(spin: Spin, omega: f64) -> Self {
        Self { spin, omega }
    }

    #[inline(always)]
    fn eval_channel_energy_dual(&self, rho: Dual, sigma: Dual, tau: Dual) -> Dual {
        if rho.val <= MIN_DENSITY {
            return Dual::constant(0.0);
        }
        let eps_x0 = Dual::constant(-CX_SLATER * 2.0_f64.powf(ONE_THIRD)) * rho.cbrt();
        let kf = (rho * (6.0 * PI * PI)).cbrt();
        let p = if sigma.val > MIN_GRADIENT {
            sigma / (kf * rho * 2.0).powi(2)
        } else {
            Dual::constant(0.0)
        };
        let t = tau / rho.powf(5.0 / 3.0);

        let k_factor_c = 0.3 * (6.0 * PI * PI).powf(2.0 / 3.0);
        let x2s = 1.0 / (2.0 * (6.0 * PI * PI).powf(ONE_THIRD));

        let lam_m = 2.0 * TM_LAMBDA - 1.0;
        let lam_m2 = lam_m * lam_m;
        let y = p * lam_m2;
        let f0 = (Dual::constant(1.0) + y * (700.0 / 27.0) + y * y * TM_BETA).powf(0.1);
        let f0_2 = f0 * f0;
        let f0_4 = f0_2 * f0_2;

        let h = y;
        let c_lam = TM_LAMBDA * TM_LAMBDA - TM_LAMBDA + 0.5;
        let g = ((t - k_factor_c - p / (72.0 * x2s * x2s)) * (3.0 * c_lam)
            - (t - k_factor_c)
            + p * (7.0 / 18.0 * lam_m2 / (x2s * x2s)))
            / k_factor_c;

        // a = omega / (2 * kf * f0)
        let a = Dual::constant(self.omega) / (kf * f0 * 2.0);
        let (att1, att2, att3) = if a.val < 0.25 {
            eval_attenuation_small_a(a)
        } else {
            eval_attenuation_quad(a)
        };

        let fx = att1 / f0_2 + att2 * g * (7.0 / 9.0) / f0_4 + att3 * h * (245.0 / 54.0) / f0_4;
        rho * eps_x0 * fx
    }
}

impl Functional for Pjs18Exchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(ids::XC_HYB_MGGA_X_PJS18).expect("XC_HYB_MGGA_X_PJS18 info exists")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for Pjs18Exchange {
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
        mut zk: Option<&mut [f64]>,
        mut vrho: Option<&mut [f64]>,
        mut vsigma: Option<&mut [f64]>,
        mut vlapl: Option<&mut [f64]>,
        mut vtau: Option<&mut [f64]>,
    ) {
        let nch = self.spin.channels();
        for i in 0..np {
            if let Some(vl) = vlapl.as_deref_mut() {
                for s in 0..nch {
                    vl[nch * i + s] = 0.0;
                }
            }
            match self.spin {
                Spin::Unpolarized => {
                    let r = rho[i];
                    let t = tau[i];
                    if r <= MIN_DENSITY {
                        if let Some(z) = zk.as_deref_mut() { z[i] = 0.0; }
                        if let Some(vr) = vrho.as_deref_mut() { vr[i] = 0.0; }
                        if let Some(vs) = vsigma.as_deref_mut() { vs[i] = 0.0; }
                        if let Some(vt) = vtau.as_deref_mut() { vt[i] = 0.0; }
                        continue;
                    }
                    let s = sigma[i].min(8.0 * r * t);
                    let (rs, ss, ts) = (0.5 * r, 0.25 * s, 0.5 * t);
                    if let Some(z) = zk.as_deref_mut() {
                        z[i] = 2.0 * self.eval_channel_energy_dual(Dual::constant(rs), Dual::constant(ss), Dual::constant(ts)).val / r;
                    }
                    if let Some(vr) = vrho.as_deref_mut() {
                        vr[i] = self.eval_channel_energy_dual(Dual::var(rs), Dual::constant(ss), Dual::constant(ts)).der;
                    }
                    if let Some(vs) = vsigma.as_deref_mut() {
                        vs[i] = 0.5 * self.eval_channel_energy_dual(Dual::constant(rs), Dual::var(ss), Dual::constant(ts)).der;
                    }
                    if let Some(vt) = vtau.as_deref_mut() {
                        vt[i] = self.eval_channel_energy_dual(Dual::constant(rs), Dual::constant(ss), Dual::var(ts)).der;
                    }
                }
                Spin::Polarized => {
                    let (ra, rb) = (rho[2 * i], rho[2 * i + 1]);
                    let (ta, tb) = (tau[2 * i], tau[2 * i + 1]);
                    let rtot = ra + rb;
                    if rtot <= MIN_DENSITY {
                        if let Some(z) = zk.as_deref_mut() { z[i] = 0.0; }
                        if let Some(vr) = vrho.as_deref_mut() { vr[2 * i] = 0.0; vr[2 * i + 1] = 0.0; }
                        if let Some(vs) = vsigma.as_deref_mut() { vs[3 * i..3 * i + 3].fill(0.0); }
                        if let Some(vt) = vtau.as_deref_mut() { vt[2 * i] = 0.0; vt[2 * i + 1] = 0.0; }
                        continue;
                    }
                    let saa = sigma[3 * i].min(8.0 * ra * ta);
                    let sbb = sigma[3 * i + 2].min(8.0 * rb * tb);
                    if let Some(z) = zk.as_deref_mut() {
                        let ea = self.eval_channel_energy_dual(Dual::constant(ra), Dual::constant(saa), Dual::constant(ta)).val;
                        let eb = self.eval_channel_energy_dual(Dual::constant(rb), Dual::constant(sbb), Dual::constant(tb)).val;
                        z[i] = (ea + eb) / rtot;
                    }
                    if let Some(vr) = vrho.as_deref_mut() {
                        vr[2 * i] = self.eval_channel_energy_dual(Dual::var(ra), Dual::constant(saa), Dual::constant(ta)).der;
                        vr[2 * i + 1] = self.eval_channel_energy_dual(Dual::var(rb), Dual::constant(sbb), Dual::constant(tb)).der;
                    }
                    if let Some(vs) = vsigma.as_deref_mut() {
                        vs[3 * i] = self.eval_channel_energy_dual(Dual::constant(ra), Dual::var(saa), Dual::constant(ta)).der;
                        vs[3 * i + 1] = 0.0;
                        vs[3 * i + 2] = self.eval_channel_energy_dual(Dual::constant(rb), Dual::var(sbb), Dual::constant(tb)).der;
                    }
                    if let Some(vt) = vtau.as_deref_mut() {
                        vt[2 * i] = self.eval_channel_energy_dual(Dual::constant(ra), Dual::constant(saa), Dual::var(ta)).der;
                        vt[2 * i + 1] = self.eval_channel_energy_dual(Dual::constant(rb), Dual::constant(sbb), Dual::var(tb)).der;
                    }
                }
            }
        }
    }
}
