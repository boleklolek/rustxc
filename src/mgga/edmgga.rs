//! Tao 2001 EDMGGA meta-GGA exchange functional (XC_MGGA_X_EDMGGA, ID = 686)
//!
//! Reference:
//! - J. Tao, J. Chem. Phys. 115, 3519 (2001)

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{CX_SLATER, MIN_DENSITY, ONE_THIRD};
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[derive(Debug, Clone)]
pub struct EdmggaExchange {
    spin: Spin,
}

impl EdmggaExchange {
    pub fn new(spin: Spin) -> Self {
        Self { spin }
    }

    #[inline(always)]
    fn eval_channel_energy_dual(rho: Dual, sigma: Dual, lapl: Dual, tau: Dual) -> Dual {
        if rho.val <= MIN_DENSITY {
            return Dual::constant(0.0);
        }
        let eps_x0 = Dual::constant(-CX_SLATER * 2.0_f64.powf(ONE_THIRD)) * rho.cbrt();
        let r53 = rho.powf(5.0 / 3.0);
        let xs2 = sigma / rho.powf(8.0 / 3.0);
        let u = lapl / r53;
        let t = tau / r53;

        let k_factor_c = 0.3 * (6.0 * PI * PI).powf(2.0 / 3.0);
        let qb = (Dual::constant(k_factor_c) - t + xs2 * 0.125 + u * 0.25) / k_factor_c;

        let mu = 0.21_f64;
        let a = 0.704_f64;
        let c1 = (4.0 * PI * PI / 3.0).cbrt() / 3.0;
        let c2 = 1.0 - c1;
        let b = (2.0 * PI / 9.0) * (6.0_f64 / 5.0).sqrt();
        let c3 = c2 * (2.0 * a).sqrt() / (2.0 * b);
        let c4 = (c3 * c3 - 0.09834 * mu) / (c3 * c3 * c3);

        let y = qb * a;
        let x = if y.val < 0.0 {
            Dual::constant(1.0) / ((y * y + 1.0).sqrt() - y)
        } else {
            y + (y * y + 1.0).sqrt()
        };

        let fx = Dual::constant(c1)
            + (x * c2) / (x.sqrt() * ((x - 1.0) * c4).asinh() * c3 + 1.0);
        rho * eps_x0 * fx
    }
}

impl Functional for EdmggaExchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(ids::XC_MGGA_X_EDMGGA).expect("XC_MGGA_X_EDMGGA info exists")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for EdmggaExchange {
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
        for i in 0..np {
            match self.spin {
                Spin::Unpolarized => {
                    let r = rho[i];
                    let t = tau[i];
                    let l = lapl.map_or(0.0, |v| v[i]);
                    if r <= MIN_DENSITY {
                        if let Some(z) = zk.as_deref_mut() { z[i] = 0.0; }
                        if let Some(vr) = vrho.as_deref_mut() { vr[i] = 0.0; }
                        if let Some(vs) = vsigma.as_deref_mut() { vs[i] = 0.0; }
                        if let Some(vl) = vlapl.as_deref_mut() { vl[i] = 0.0; }
                        if let Some(vt) = vtau.as_deref_mut() { vt[i] = 0.0; }
                        continue;
                    }
                    let s = sigma[i].min(8.0 * r * t);
                    let (rs, ss, ls, ts) = (0.5 * r, 0.25 * s, 0.5 * l, 0.5 * t);
                    if let Some(z) = zk.as_deref_mut() {
                        z[i] = 2.0 * Self::eval_channel_energy_dual(Dual::constant(rs), Dual::constant(ss), Dual::constant(ls), Dual::constant(ts)).val / r;
                    }
                    if let Some(vr) = vrho.as_deref_mut() {
                        vr[i] = Self::eval_channel_energy_dual(Dual::var(rs), Dual::constant(ss), Dual::constant(ls), Dual::constant(ts)).der;
                    }
                    if let Some(vs) = vsigma.as_deref_mut() {
                        vs[i] = 0.5 * Self::eval_channel_energy_dual(Dual::constant(rs), Dual::var(ss), Dual::constant(ls), Dual::constant(ts)).der;
                    }
                    if let Some(vl) = vlapl.as_deref_mut() {
                        vl[i] = Self::eval_channel_energy_dual(Dual::constant(rs), Dual::constant(ss), Dual::var(ls), Dual::constant(ts)).der;
                    }
                    if let Some(vt) = vtau.as_deref_mut() {
                        vt[i] = Self::eval_channel_energy_dual(Dual::constant(rs), Dual::constant(ss), Dual::constant(ls), Dual::var(ts)).der;
                    }
                }
                Spin::Polarized => {
                    let (ra, rb) = (rho[2 * i], rho[2 * i + 1]);
                    let (la, lb) = lapl.map_or((0.0, 0.0), |v| (v[2 * i], v[2 * i + 1]));
                    let (ta, tb) = (tau[2 * i], tau[2 * i + 1]);
                    let rtot = ra + rb;
                    if rtot <= MIN_DENSITY {
                        if let Some(z) = zk.as_deref_mut() { z[i] = 0.0; }
                        if let Some(vr) = vrho.as_deref_mut() { vr[2 * i] = 0.0; vr[2 * i + 1] = 0.0; }
                        if let Some(vs) = vsigma.as_deref_mut() { vs[3 * i..3 * i + 3].fill(0.0); }
                        if let Some(vl) = vlapl.as_deref_mut() { vl[2 * i] = 0.0; vl[2 * i + 1] = 0.0; }
                        if let Some(vt) = vtau.as_deref_mut() { vt[2 * i] = 0.0; vt[2 * i + 1] = 0.0; }
                        continue;
                    }
                    let saa = sigma[3 * i].min(8.0 * ra * ta);
                    let sbb = sigma[3 * i + 2].min(8.0 * rb * tb);
                    if let Some(z) = zk.as_deref_mut() {
                        let ea = Self::eval_channel_energy_dual(Dual::constant(ra), Dual::constant(saa), Dual::constant(la), Dual::constant(ta)).val;
                        let eb = Self::eval_channel_energy_dual(Dual::constant(rb), Dual::constant(sbb), Dual::constant(lb), Dual::constant(tb)).val;
                        z[i] = (ea + eb) / rtot;
                    }
                    if let Some(vr) = vrho.as_deref_mut() {
                        vr[2 * i] = Self::eval_channel_energy_dual(Dual::var(ra), Dual::constant(saa), Dual::constant(la), Dual::constant(ta)).der;
                        vr[2 * i + 1] = Self::eval_channel_energy_dual(Dual::var(rb), Dual::constant(sbb), Dual::constant(lb), Dual::constant(tb)).der;
                    }
                    if let Some(vs) = vsigma.as_deref_mut() {
                        vs[3 * i] = Self::eval_channel_energy_dual(Dual::constant(ra), Dual::var(saa), Dual::constant(la), Dual::constant(ta)).der;
                        vs[3 * i + 1] = 0.0;
                        vs[3 * i + 2] = Self::eval_channel_energy_dual(Dual::constant(rb), Dual::var(sbb), Dual::constant(lb), Dual::constant(tb)).der;
                    }
                    if let Some(vl) = vlapl.as_deref_mut() {
                        vl[2 * i] = Self::eval_channel_energy_dual(Dual::constant(ra), Dual::constant(saa), Dual::var(la), Dual::constant(ta)).der;
                        vl[2 * i + 1] = Self::eval_channel_energy_dual(Dual::constant(rb), Dual::constant(sbb), Dual::var(lb), Dual::constant(tb)).der;
                    }
                    if let Some(vt) = vtau.as_deref_mut() {
                        vt[2 * i] = Self::eval_channel_energy_dual(Dual::constant(ra), Dual::constant(saa), Dual::constant(la), Dual::var(ta)).der;
                        vt[2 * i + 1] = Self::eval_channel_energy_dual(Dual::constant(rb), Dual::constant(sbb), Dual::constant(lb), Dual::var(tb)).der;
                    }
                }
            }
        }
    }
}
