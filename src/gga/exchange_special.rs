//! Batch GGA-5: Final 18 specialized GGA/Hyb-GGA exchange functionals:
//! - N12 family (3): GAM (32), HYB_GGA_X_N12_SX (81), N12 (82)
//! - FT97 family (2): FT97_A (114), FT97_B (115)
//! - AM05 (1): AM05 (120)
//! - CAM-S12 family (2): HYB_GGA_X_CAM_S12G (646), HYB_GGA_X_CAM_S12H (647)
//! - PBE-ERF-GWS family (2): GGA_X_PBE_ERF_GWS (655), HYB_GGA_X_PBE_ERF_GWS (656)
//! - FD-LB94 family (2): FD_LB94 (604), FD_REVLB94 (605)
//! - LB94 vxc-only family (2): LB (160), LBM (182)
//! - 2D GGA exchange (4): 2D_B86_MGC (124), 2D_B88 (127), 2D_B86 (128), 2D_PBE (129)

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{CX_SLATER, MIN_DENSITY};
use crate::gga::{eval_gga_from_spin_dual, eval_gga_x_from_fx_s2, X2S_SPIN_SQ};
use crate::lda::erf_x::ErfLdaExchange;
use crate::lda::rs_3d_dual;
use crate::traits::{Functional, GgaFunctional};
use crate::types::{FunctionalInfo, Spin};

const X_FACTOR_C: f64 = 0.9305257363491000250020102180716672510262;
const RS_FACTOR: f64 = 0.6203504908994000166680068120477781673508;
const X_FACTOR_2D_C: f64 = 1.504505556127350098528211870828726895584;
const X2S_2D: f64 = 0.1410473958869390717370198628901931464610;

/// Principal branch of Lambert W function `W(y)` for `y >= 0`, with exact `Dual` derivative.
#[inline(always)]
fn lambert_w0_dual(y: Dual) -> Dual {
    let yv = y.val;
    if yv <= 0.0 {
        return Dual::new(0.0, y.der);
    }
    let mut w = if yv < 1.0 {
        yv * (1.0 - yv + 1.5 * yv * yv)
    } else {
        let l1 = yv.ln();
        let l2 = l1.ln();
        l1 - l2 + l2 / l1
    };
    for _ in 0..8 {
        let ew = w.exp();
        let f = w * ew - yv;
        let wp1 = w + 1.0;
        let denom = ew * wp1 - (w + 2.0) * f / (2.0 * wp1);
        let dw = f / denom;
        w -= dw;
        if dw.abs() <= 1e-16 * w.abs().max(1.0) {
            break;
        }
    }
    let dw_dy = 1.0 / (w.exp() * (1.0 + w));
    Dual::new(w, y.der * dw_dy)
}

/// N12 / N12-SX / GAM exchange functionals (`gga_x_n12.c`, IDs 32, 81, 82).
#[derive(Debug, Clone)]
pub struct N12Exchange {
    id: i32,
    spin: Spin,
    cc: [[f64; 4]; 4],
}

impl N12Exchange {
    pub fn from_id(id: i32, spin: Spin) -> Option<Self> {
        let cc = match id {
            ids::XC_GGA_X_N12 => [
                [1.00000e+00, 5.07880e-01, 1.68233e-01, 1.28887e-01],
                [8.60211e-02, -1.71008e+01, 6.50814e+01, -7.01726e+01],
                [-3.90755e-01, 5.13392e+01, -1.66220e+02, 1.42738e+02],
                [4.03611e-01, -3.44631e+01, 7.61661e+01, -2.41834e+00],
            ],
            ids::XC_HYB_GGA_X_N12_SX => [
                [6.81116e-01, 1.88858e+00, 1.78590e+00, 8.79456e-01],
                [-8.12270e-02, -1.08723e+00, -4.18682e+00, -3.00000e+01],
                [5.36236e-01, -5.45678e+00, 3.00000e+01, 5.51105e+01],
                [-7.09913e-01, 1.30001e+01, -7.24877e+01, 2.98363e+01],
            ],
            ids::XC_GGA_X_GAM => [
                [1.32730, 0.886102, -5.73833, 8.60197],
                [-0.786018, -4.78787, 3.90989, -2.11611],
                [0.802575, 14.4363, 8.42735, -6.21552],
                [-0.142331, -13.4598, 1.52355, -10.0530],
            ],
            _ => return None,
        };
        Some(Self { id, spin, cc })
    }
}

impl Functional for N12Exchange {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(self.id).unwrap() }
    fn spin(&self) -> Spin { self.spin }
}

impl GgaFunctional for N12Exchange {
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
        let cc = self.cc;
        let c_spin = -CX_SLATER * 2.0_f64.powf(1.0 / 3.0);
        let inv_rs_om = 1.0 / (RS_FACTOR * 2.5);
        eval_gga_from_spin_dual(self.spin, np, rho, sigma, zk, vrho, vsigma, |ra, rb, saa, _sab, sbb| {
            let mut sum = Dual::constant(0.0);
            for (r, s) in [(ra, saa), (rb, sbb)] {
                if r.val <= MIN_DENSITY { continue; }
                let x2 = s / r.powf(8.0 / 3.0);
                let gx = x2 * 0.004;
                let ux = gx / (gx + 1.0);
                let rss = rs_3d_dual(r);
                let vx = Dual::constant(1.0) / (rss * inv_rs_om + 1.0);
                let mut f = Dual::constant(0.0);
                let mut vp = Dual::constant(1.0);
                for row in &cc {
                    let poly = Dual::constant(row[0])
                        + ux * (Dual::constant(row[1]) + ux * (Dual::constant(row[2]) + ux * row[3]));
                    f = f + poly * vp;
                    vp = vp * vx;
                }
                sum = sum + r.powf(4.0 / 3.0) * f * c_spin;
            }
            sum
        });
    }
    fn eval_fxc(&self, _np: usize, _rho: &[f64], _sigma: &[f64], _v2rho2: Option<&mut [f64]>, _v2rhosigma: Option<&mut [f64]>, _v2sigma2: Option<&mut [f64]>) {}
}

/// FT97_A (114) and FT97_B (115) exchange functionals (`gga_x_ft97.c`).
#[derive(Debug, Clone)]
pub struct Ft97Exchange {
    id: i32,
    spin: Spin,
    beta0: f64,
    beta1: f64,
    beta2: f64,
}

impl Ft97Exchange {
    pub fn new_a(spin: Spin) -> Self {
        Self { id: ids::XC_GGA_X_FT97_A, spin, beta0: 0.00293, beta1: 0.0, beta2: 0.0 }
    }
    pub fn new_b(spin: Spin) -> Self {
        Self { id: ids::XC_GGA_X_FT97_B, spin, beta0: 0.002913644, beta1: 0.0009474169, beta2: 6255746.320201 }
    }
}

impl Functional for Ft97Exchange {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(self.id).unwrap() }
    fn spin(&self) -> Spin { self.spin }
}

impl GgaFunctional for Ft97Exchange {
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, sigma, Some(zk), None, None);
    }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>, vsigma: Option<&mut [f64]>) {
        let (b0, b1, b2) = (self.beta0, self.beta1, self.beta2);
        let c_spin = -CX_SLATER * 2.0_f64.powf(1.0 / 3.0);
        eval_gga_from_spin_dual(self.spin, np, rho, sigma, zk, vrho, vsigma, |ra, rb, saa, _sab, sbb| {
            let mut sum = Dual::constant(0.0);
            for (r, s) in [(ra, saa), (rb, sbb)] {
                if r.val <= MIN_DENSITY { continue; }
                let x2 = s / r.powf(8.0 / 3.0);
                let beta = if b1 == 0.0 {
                    Dual::constant(b0)
                } else {
                    Dual::constant(b0) + (s * b1) / (s + b2)
                };
                let asinh_x2 = x2.asinh();
                let denom = (Dual::constant(1.0) + x2 * beta * beta * asinh_x2 * asinh_x2 * 9.0).sqrt() * X_FACTOR_C;
                let fx = Dual::constant(1.0) + beta * x2 / denom;
                sum = sum + r.powf(4.0 / 3.0) * fx * c_spin;
            }
            sum
        });
    }
    fn eval_fxc(&self, _np: usize, _rho: &[f64], _sigma: &[f64], _v2rho2: Option<&mut [f64]>, _v2rhosigma: Option<&mut [f64]>, _v2sigma2: Option<&mut [f64]>) {}
}

/// AM05 exchange functional (`gga_x_am05.c`, ID = 120).
#[derive(Debug, Clone)]
pub struct Am05Exchange {
    spin: Spin,
}

impl Am05Exchange {
    pub fn new(spin: Spin) -> Self { Self { spin } }
}

impl Functional for Am05Exchange {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(ids::XC_GGA_X_AM05).unwrap() }
    fn spin(&self) -> Spin { self.spin }
}

impl GgaFunctional for Am05Exchange {
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, sigma, Some(zk), None, None);
    }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>, vsigma: Option<&mut [f64]>) {
        let alpha = 2.804;
        let c = 0.7168;
        let d = 28.23705740248932030511071641312341561894;
        let inv_2sqrt6 = 1.0 / (2.0 * 6.0_f64.sqrt());
        eval_gga_x_from_fx_s2(self.spin, np, rho, sigma, zk, vrho, vsigma, |s2| {
            if s2.val <= 0.0 {
                return Dual::constant(1.0);
            }
            let y = s2.powf(0.75) * inv_2sqrt6;
            let w = lambert_w0_dual(y);
            let csi2 = (w * 1.5).powf(4.0 / 3.0);
            let fb_m1 = (w * (2.0 / 3.0) - (csi2 / d).ln_1p() * 0.25).expm1();
            let flaa_m1 = (s2 * c * fb_m1) / (fb_m1 + s2 * c + 1.0);
            let om_xx = (s2 * alpha) / (s2 * alpha + 1.0);
            Dual::constant(1.0) + om_xx * flaa_m1
        });
    }
    fn eval_fxc(&self, _np: usize, _rho: &[f64], _sigma: &[f64], _v2rho2: Option<&mut [f64]>, _v2rhosigma: Option<&mut [f64]>, _v2sigma2: Option<&mut [f64]>) {}
}

/// CAM-S12G (646) and CAM-S12H (647) range-separated hybrid exchange (`hyb_gga_x_cam_s12.c`).
#[derive(Debug, Clone)]
pub struct CamS12Exchange {
    id: i32,
    spin: Spin,
    a: f64,
    b: f64,
    c: f64,
    d: f64,
    e: f64,
    cam_alpha: f64,
    cam_beta: f64,
    cam_omega: f64,
}

impl CamS12Exchange {
    pub fn new_g(spin: Spin) -> Self {
        Self {
            id: ids::XC_HYB_GGA_X_CAM_S12G,
            spin,
            a: 1.03323556,
            b: 1.757 - 1.03323556,
            c: 0.00417251,
            d: 0.00115216,
            e: 0.00706184,
            cam_alpha: 0.34485046,
            cam_beta: -0.34485046,
            cam_omega: 1.52420731,
        }
    }
    pub fn new_h(spin: Spin) -> Self {
        Self {
            id: ids::XC_HYB_GGA_X_CAM_S12H,
            spin,
            a: 1.02149642,
            b: 1.757 - 1.02149642,
            c: 0.00825905,
            d: 0.00235804,
            e: 0.00654977,
            cam_alpha: 0.25 + 0.10897845,
            cam_beta: -0.10897845,
            cam_omega: 0.48516891,
        }
    }
}

impl Functional for CamS12Exchange {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(self.id).unwrap() }
    fn spin(&self) -> Spin { self.spin }
}

impl GgaFunctional for CamS12Exchange {
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, sigma, Some(zk), None, None);
    }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>, vsigma: Option<&mut [f64]>) {
        let c_spin = -CX_SLATER * 2.0_f64.powf(1.0 / 3.0);
        let a_fac = (self.cam_omega / (6.0 * 2.0_f64.cbrt())) * (3.0 / PI).powf(2.0 / 3.0);
        let (pa, pb, pc, pd, pe) = (self.a, self.b, self.c, self.d, self.e);
        let (ca, cb) = (self.cam_alpha, self.cam_beta);
        eval_gga_from_spin_dual(self.spin, np, rho, sigma, zk, vrho, vsigma, |ra, rb, saa, _sab, sbb| {
            let mut sum = Dual::constant(0.0);
            for (r, s) in [(ra, saa), (rb, sbb)] {
                if r.val <= MIN_DENSITY { continue; }
                let p = s / r.powf(8.0 / 3.0);
                let u1 = p * pc + p * p * pd;
                let u2 = p * pe;
                let f_enh = Dual::constant(pa) + (u1 / (u1 + 1.0)) * (u2 / (u2 + 1.0)) * pb;
                let a_arg = f_enh.sqrt() * a_fac / r.cbrt();
                let att = ErfLdaExchange::attenuation_erf_dual(a_arg);
                let fx = f_enh * (Dual::constant(1.0 - ca) - att * cb);
                sum = sum + r.powf(4.0 / 3.0) * fx * c_spin;
            }
            sum
        });
    }
    fn eval_fxc(&self, _np: usize, _rho: &[f64], _sigma: &[f64], _v2rho2: Option<&mut [f64]>, _v2rhosigma: Option<&mut [f64]>, _v2sigma2: Option<&mut [f64]>) {}
}

/// Short-range PBE exchange Goll/Werner/Stoll (`gga_x_pbe_erf_gws.c`, IDs 655, 656).
#[derive(Debug, Clone)]
pub struct PbeErfGwsExchange {
    id: i32,
    spin: Spin,
    omega: f64,
}

impl PbeErfGwsExchange {
    pub fn new(spin: Spin) -> Self { Self { id: ids::XC_GGA_X_PBE_ERF_GWS, spin, omega: 0.5 } }
    pub fn new_hyb(spin: Spin) -> Self { Self { id: ids::XC_HYB_GGA_X_PBE_ERF_GWS, spin, omega: 0.5 } }
}

impl Functional for PbeErfGwsExchange {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(self.id).unwrap() }
    fn spin(&self) -> Spin { self.spin }
}

impl GgaFunctional for PbeErfGwsExchange {
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, sigma, Some(zk), None, None);
    }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>, vsigma: Option<&mut [f64]>) {
        let omega = self.omega;
        let kappa = 0.8040;
        let b_pbe = 0.2195149727645171;
        let ax = 19.0;
        let b0 = 7.0 / 81.0;
        eval_gga_from_spin_dual(self.spin, np, rho, sigma, zk, vrho, vsigma, |ra, rb, saa, _sab, sbb| {
            let mut sum = Dual::constant(0.0);
            for (r, s) in [(ra, saa), (rb, sbb)] {
                if r.val <= MIN_DENSITY { continue; }
                let kf = (r * (6.0 * PI * PI)).cbrt();
                let mu_t = Dual::constant(omega) / (kf * 2.0);
                let att = ErfLdaExchange::attenuation_erf_dual(mu_t);
                let mu2 = mu_t * mu_t;
                let num = if mu_t.val < 0.05 {
                    Dual::constant(-14.0) + mu2 * 144.0
                } else {
                    let c1 = Dual::constant(1.0) + mu2 * 22.0 + mu2 * mu2 * 144.0;
                    (mu2 * 72.0 - 7.0) * 2.0 - c1 * (Dual::constant(-0.25) / mu2).exp() / mu2
                };
                let b_val = -num / (att * 162.0);
                let b_mod = b_val * (-mu2 * ax).exp() * (b_pbe / b0);
                let s2 = X2S_SPIN_SQ * s / r.powf(8.0 / 3.0);
                let fx = Dual::constant(1.0) + (b_mod * s2 * kappa) / (b_mod * s2 + kappa);
                let e_sr_lda = ErfLdaExchange::eval_channel_dual_omega(r, omega);
                sum = sum + e_sr_lda * fx;
            }
            sum
        });
    }
    fn eval_fxc(&self, _np: usize, _rho: &[f64], _sigma: &[f64], _v2rho2: Option<&mut [f64]>, _v2rhosigma: Option<&mut [f64]>, _v2sigma2: Option<&mut [f64]>) {}
}

/// FD-LB94 (604) and FD-revLB94 (605) functional-derivative LB94 exchange (`gga_x_fd_lb94.c`).
#[derive(Debug, Clone)]
pub struct FdLb94Exchange {
    id: i32,
    spin: Spin,
    beta: f64,
}

impl FdLb94Exchange {
    pub fn new_lb94(spin: Spin) -> Self { Self { id: ids::XC_GGA_X_FD_LB94, spin, beta: 0.05 } }
    pub fn new_revlb94(spin: Spin) -> Self { Self { id: ids::XC_GGA_X_FD_REVLB94, spin, beta: 0.004 } }
}

impl Functional for FdLb94Exchange {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(self.id).unwrap() }
    fn spin(&self) -> Spin { self.spin }
}

impl GgaFunctional for FdLb94Exchange {
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, sigma, Some(zk), None, None);
    }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>, vsigma: Option<&mut [f64]>) {
        const GL16_X: [f64; 16] = [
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
        let beta = self.beta;
        let csi = 2.0_f64.cbrt();
        let csi2 = csi * csi;
        eval_gga_x_from_fx_s2(self.spin, np, rho, sigma, zk, vrho, vsigma, |s2| {
            let p = s2 / X2S_SPIN_SQ;
            let u = p / csi2;
            // C(u) = int_0^1 G(u * s^2) * ln(1/s) ds, with s = t^4 -> ds = 4 t^3 dt, ln(1/s) = -4 ln(t)
            let mut sum = Dual::constant(0.0);
            for panel in 0..4 {
                let a = (panel as f64) * 0.25;
                for k in 0..16 {
                    let t = a + 0.25 * GL16_X[k];
                    let dt = 0.25 * GL16_W[k];
                    let s_quad = t.powi(6);
                    let w = -36.0 * t.powi(5) * t.ln() * dt;
                    let v = u * (s_quad * s_quad);
                    let xas = if v.val < 1e-8 {
                        let cv = v * csi2;
                        cv * (Dual::constant(1.0) - cv / 6.0 + cv * cv * (3.0 / 40.0))
                    } else {
                        let sv = v.sqrt();
                        sv * csi * (sv * csi).asinh()
                    };
                    let g = Dual::constant(-0.75 * beta * csi) / (xas * (3.0 * beta) + 1.0);
                    sum = sum + g * w;
                }
            }
            Dual::constant(1.0) - p * sum / (csi * X_FACTOR_C)
        });
    }
    fn eval_fxc(&self, _np: usize, _rho: &[f64], _sigma: &[f64], _v2rho2: Option<&mut [f64]>, _v2rhosigma: Option<&mut [f64]>, _v2sigma2: Option<&mut [f64]>) {}
}

/// LB94 (160) and LBm (182) vxc-only model potentials (`gga_x_lb.c`).
#[derive(Debug, Clone)]
pub struct LbExchange {
    id: i32,
    spin: Spin,
    alpha: f64,
    beta: f64,
    gamma: f64,
}

impl LbExchange {
    pub fn new_lb(spin: Spin) -> Self { Self { id: ids::XC_GGA_X_LB, spin, alpha: 1.0, beta: 0.05, gamma: 1.0 } }
    pub fn new_lbm(spin: Spin) -> Self { Self { id: ids::XC_GGA_X_LBM, spin, alpha: 1.19, beta: 0.01, gamma: 1.0 } }
}

impl Functional for LbExchange {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(self.id).unwrap() }
    fn spin(&self) -> Spin { self.spin }
}

impl GgaFunctional for LbExchange {
    fn eval_exc(&self, np: usize, _rho: &[f64], _sigma: &[f64], zk: &mut [f64]) {
        for z in zk.iter_mut().take(np) { *z = 0.0; }
    }
    fn eval_exc_vxc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        mut zk: Option<&mut [f64]>,
        mut vrho: Option<&mut [f64]>,
        mut vsigma: Option<&mut [f64]>,
    ) {
        let eval_v = |rs: f64, ss: f64| -> f64 {
            if rs <= MIN_DENSITY { return 0.0; }
            let p = ss.max(0.0) / rs.powf(8.0 / 3.0);
            let f0 = if p < 90000.0 {
                let x = p.sqrt();
                -(self.beta * p) / (1.0 + 3.0 * self.beta * x * (self.gamma * x).asinh())
            } else {
                let x = p.sqrt();
                -x / (3.0 * (2.0 * self.gamma * x).ln())
            };
            (self.alpha * (4.0 / 3.0) * (-X_FACTOR_C) + f0) * rs.cbrt()
        };
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    if let Some(z) = zk.as_deref_mut() { z[i] = 0.0; }
                    if let Some(v) = vrho.as_deref_mut() { v[i] = eval_v(0.5 * rho[i], 0.25 * sigma[i]); }
                    if let Some(vs) = vsigma.as_deref_mut() { vs[i] = 0.0; }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    if let Some(z) = zk.as_deref_mut() { z[i] = 0.0; }
                    if let Some(v) = vrho.as_deref_mut() {
                        v[2 * i] = eval_v(rho[2 * i], sigma[3 * i]);
                        v[2 * i + 1] = eval_v(rho[2 * i + 1], sigma[3 * i + 2]);
                    }
                    if let Some(vs) = vsigma.as_deref_mut() {
                        vs[3 * i] = 0.0; vs[3 * i + 1] = 0.0; vs[3 * i + 2] = 0.0;
                    }
                }
            }
        }
    }
    fn eval_fxc(&self, _np: usize, _rho: &[f64], _sigma: &[f64], _v2rho2: Option<&mut [f64]>, _v2rhosigma: Option<&mut [f64]>, _v2sigma2: Option<&mut [f64]>) {}
}

/// 2D GGA exchange functionals: 2D_B86_MGC (124), 2D_B88 (127), 2D_B86 (128), 2D_PBE (129).
#[derive(Debug, Clone)]
pub struct Gga2dExchange {
    id: i32,
    spin: Spin,
}

impl Gga2dExchange {
    pub fn from_id(id: i32, spin: Spin) -> Option<Self> {
        match id {
            ids::XC_GGA_X_2D_B86_MGC
            | ids::XC_GGA_X_2D_B88
            | ids::XC_GGA_X_2D_B86
            | ids::XC_GGA_X_2D_PBE => Some(Self { id, spin }),
            _ => None,
        }
    }
}

impl Functional for Gga2dExchange {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(self.id).unwrap() }
    fn spin(&self) -> Spin { self.spin }
}

impl GgaFunctional for Gga2dExchange {
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, sigma, Some(zk), None, None);
    }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>, vsigma: Option<&mut [f64]>) {
        let id = self.id;
        // 2D spin-channel LDA exchange density: -X_FACTOR_2D_C * n^(3/2) with x^2 = sigma / n^3
        eval_gga_from_spin_dual(self.spin, np, rho, sigma, zk, vrho, vsigma, |ra, rb, saa, _sab, sbb| {
            let mut sum = Dual::constant(0.0);
            for (r, s) in [(ra, saa), (rb, sbb)] {
                if r.val <= MIN_DENSITY { continue; }
                let p = s / r.powi(3);
                let fx = match id {
                    ids::XC_GGA_X_2D_B86_MGC => {
                        Dual::constant(1.0)
                            + (p * (0.003317 / X_FACTOR_2D_C)) / (p * 0.008323 + 1.0).powf(0.75)
                    }
                    ids::XC_GGA_X_2D_B88 => {
                        let xas = if p.val < 1e-8 {
                            p * (Dual::constant(1.0) - p / 6.0 + p * p * (3.0 / 40.0))
                        } else {
                            let x = p.sqrt();
                            x * x.asinh()
                        };
                        Dual::constant(1.0) + (p * (0.007 / X_FACTOR_2D_C)) / (xas * (8.0 * 0.007) + 1.0)
                    }
                    ids::XC_GGA_X_2D_B86 => {
                        (p * 0.002105 + 1.0) / (p * 0.000119 + 1.0)
                    }
                    ids::XC_GGA_X_2D_PBE => {
                        let t = p * (X2S_2D * X2S_2D);
                        let kappa = 0.4604;
                        let mu = 0.354546875;
                        Dual::constant(1.0) + (t * (kappa * mu)) / (t * mu + kappa)
                    }
                    _ => Dual::constant(1.0),
                };
                sum = sum - r.powf(1.5) * fx * X_FACTOR_2D_C;
            }
            sum
        });
    }
    fn eval_fxc(&self, _np: usize, _rho: &[f64], _sigma: &[f64], _v2rho2: Option<&mut [f64]>, _v2rhosigma: Option<&mut [f64]>, _v2sigma2: Option<&mut [f64]>) {}
}
