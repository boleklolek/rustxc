//! BEEF-vdW GGA exchange functional (XC_GGA_X_BEEFVDW, ID = 285)
//!
//! Reference:
//! - J. Wellendorff et al., Phys. Rev. B 85, 235149 (2012)

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{CX_SLATER, MIN_DENSITY, MIN_GRADIENT, ONE_THIRD};
use crate::traits::{Functional, GgaFunctional};
use crate::types::{FunctionalInfo, Spin};

const BEEFVDW_COEFFS: [f64; 30] = [
    1.516501714e0,   4.413532099e-1, -9.182135241e-2, -2.352754331e-2,
    3.418828455e-2,  2.411870076e-3, -1.416381352e-2,  6.975895581e-4,
    9.859205137e-3, -6.737855051e-3, -1.573330824e-3,  5.036146253e-3,
   -2.569472453e-3, -9.874953976e-4,  2.033722895e-3, -8.018718848e-4,
   -6.688078723e-4,  1.030936331e-3, -3.673838660e-4, -4.213635394e-4,
    5.761607992e-4, -8.346503735e-5, -4.458447585e-4,  4.601290092e-4,
   -5.231775398e-6, -4.239570471e-4,  3.750190679e-4,  2.114938125e-5,
   -1.904911565e-4,  7.384362421e-5,
];

#[derive(Debug, Clone)]
pub struct BeefvdwExchange {
    spin: Spin,
}

impl BeefvdwExchange {
    pub fn new(spin: Spin) -> Self {
        Self { spin }
    }

    #[inline(always)]
    fn eval_channel_energy_dual(rho: Dual, sigma: Dual) -> Dual {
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
        let xi = (p * 2.0) / (p + 4.0) - 1.0;

        // Evaluate sum_{m=0}^{29} c_m P_m(xi) via Legendre 3-term recurrence
        let mut p_prev = Dual::constant(1.0);
        let mut p_curr = xi;
        let mut fx = Dual::constant(BEEFVDW_COEFFS[0]) * p_prev + p_curr * BEEFVDW_COEFFS[1];
        for (m, &coeff) in BEEFVDW_COEFFS.iter().enumerate().skip(2) {
            let mf = m as f64;
            let p_next = (xi * p_curr * (2.0 * mf - 1.0) - p_prev * (mf - 1.0)) / mf;
            fx = fx + p_next * coeff;
            p_prev = p_curr;
            p_curr = p_next;
        }
        rho * eps_x0 * fx
    }
}

impl Functional for BeefvdwExchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(ids::XC_GGA_X_BEEFVDW).expect("XC_GGA_X_BEEFVDW info exists")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for BeefvdwExchange {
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
        mut vsigma: Option<&mut [f64]>,
    ) {
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    let s = sigma[i];
                    if r <= MIN_DENSITY {
                        if let Some(z) = zk.as_deref_mut() { z[i] = 0.0; }
                        if let Some(vr) = vrho.as_deref_mut() { vr[i] = 0.0; }
                        if let Some(vs) = vsigma.as_deref_mut() { vs[i] = 0.0; }
                        continue;
                    }
                    let rs = 0.5 * r;
                    let ss = 0.25 * s;
                    if let Some(z) = zk.as_deref_mut() {
                        let e = Self::eval_channel_energy_dual(Dual::constant(rs), Dual::constant(ss)).val;
                        z[i] = 2.0 * e / r;
                    }
                    if let Some(vr) = vrho.as_deref_mut() {
                        vr[i] = Self::eval_channel_energy_dual(Dual::var(rs), Dual::constant(ss)).der;
                    }
                    if let Some(vs) = vsigma.as_deref_mut() {
                        vs[i] = 0.5 * Self::eval_channel_energy_dual(Dual::constant(rs), Dual::var(ss)).der;
                    }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let saa = sigma[3 * i];
                    let sbb = sigma[3 * i + 2];
                    let rtot = ra + rb;
                    if rtot <= MIN_DENSITY {
                        if let Some(z) = zk.as_deref_mut() { z[i] = 0.0; }
                        if let Some(vr) = vrho.as_deref_mut() { vr[2 * i] = 0.0; vr[2 * i + 1] = 0.0; }
                        if let Some(vs) = vsigma.as_deref_mut() { vs[3 * i..3 * i + 3].fill(0.0); }
                        continue;
                    }
                    if let Some(z) = zk.as_deref_mut() {
                        let ea = Self::eval_channel_energy_dual(Dual::constant(ra), Dual::constant(saa)).val;
                        let eb = Self::eval_channel_energy_dual(Dual::constant(rb), Dual::constant(sbb)).val;
                        z[i] = (ea + eb) / rtot;
                    }
                    if let Some(vr) = vrho.as_deref_mut() {
                        vr[2 * i] = Self::eval_channel_energy_dual(Dual::var(ra), Dual::constant(saa)).der;
                        vr[2 * i + 1] = Self::eval_channel_energy_dual(Dual::var(rb), Dual::constant(sbb)).der;
                    }
                    if let Some(vs) = vsigma.as_deref_mut() {
                        vs[3 * i] = Self::eval_channel_energy_dual(Dual::constant(ra), Dual::var(saa)).der;
                        vs[3 * i + 1] = 0.0;
                        vs[3 * i + 2] = Self::eval_channel_energy_dual(Dual::constant(rb), Dual::var(sbb)).der;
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
