//! MVS meta-GGA exchange functional (XC_MGGA_X_MVS, ID = 257)
//!
//! Reference:
//! - J. Sun, J. P. Perdew, and A. Ruzsinszky, Proc. Natl. Acad. Sci. U.S.A. 112, 685 (2015)

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{CX_SLATER, MIN_DENSITY, MIN_GRADIENT, ONE_THIRD};
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[derive(Debug, Clone)]
pub struct MvsExchange {
    spin: Spin,
    e1: f64,
    c1: f64,
    k0: f64,
    b: f64,
}

impl MvsExchange {
    pub fn new(spin: Spin) -> Self {
        Self {
            spin,
            e1: -1.6665,
            c1: 0.7438,
            k0: 0.174,
            b: 0.0233,
        }
    }

    #[inline(always)]
    fn eval_channel_energy_dual(&self, rho: Dual, sigma: Dual, tau: Dual) -> Dual {
        if rho.val <= MIN_DENSITY {
            return Dual::constant(0.0);
        }
        let eps_x0 = Dual::constant(-CX_SLATER * 2.0_f64.powf(ONE_THIRD)) * rho.cbrt();
        let kf = (rho * (6.0 * PI * PI)).cbrt();
        let s2 = if sigma.val > MIN_GRADIENT {
            sigma / (kf * rho * 2.0).powi(2)
        } else {
            Dual::constant(0.0)
        };
        let tau_w = sigma / (rho * 8.0);
        let cf = 0.3 * (3.0 * PI * PI).powf(2.0 / 3.0);
        let tau_unif = (rho * 2.0).powf(5.0 / 3.0) * (0.5 * cf);
        let a = (tau - tau_w) / tau_unif;
        let a2 = a * a;
        let a4 = a2 * a2;
        let fa = (Dual::constant(1.0) - a) / ((a2 * self.e1 + 1.0).powi(2) + a4 * self.c1).powf(0.25);
        let fx = (fa * self.k0 + 1.0) / (s2 * s2 * self.b + 1.0).powf(0.125);
        rho * eps_x0 * fx
    }
}

impl Functional for MvsExchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(ids::XC_MGGA_X_MVS).expect("XC_MGGA_X_MVS info exists")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for MvsExchange {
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
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let ta = tau[2 * i];
                    let tb = tau[2 * i + 1];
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
