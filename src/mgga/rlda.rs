//! Reparametrized LDA / Ghosh-Parr 1986 meta-GGA exchange functionals
//! (XC_MGGA_X_GP86, ID = 230; XC_MGGA_X_RLDA, ID = 688)
//!
//! References:
//! - S. K. Ghosh and R. G. Parr, Phys. Rev. A 34, 785 (1986)
//! - F. R. Manby and P. J. Knowles, J. Chem. Phys. 112, 7002 (2000)

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::MIN_DENSITY;
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RldaVariant {
    Gp86,
    Rlda,
}

#[derive(Debug, Clone)]
pub struct RldaExchange {
    spin: Spin,
    variant: RldaVariant,
    prefactor: f64,
}

impl RldaExchange {
    pub fn new_gp86(spin: Spin) -> Self {
        Self { spin, variant: RldaVariant::Gp86, prefactor: 0.8 }
    }

    pub fn new_rlda(spin: Spin) -> Self {
        Self { spin, variant: RldaVariant::Rlda, prefactor: 1.0 }
    }

    /// Channel energy density: - (5/4) * 3 * Pi * prefactor * rho^3 / (2 * tau - lapl / 4)
    #[inline(always)]
    fn eval_channel_energy_dual(&self, rho: Dual, lapl: Dual, tau: Dual) -> Dual {
        if rho.val <= MIN_DENSITY {
            return Dual::constant(0.0);
        }
        let a1 = 1.25 * 3.0 * PI * self.prefactor;
        let denom = tau * 2.0 - lapl * 0.25;
        -(rho.powi(3) * a1) / denom
    }
}

impl Functional for RldaExchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        let id = match self.variant {
            RldaVariant::Gp86 => ids::XC_MGGA_X_GP86,
            RldaVariant::Rlda => ids::XC_MGGA_X_RLDA,
        };
        lookup_info_by_id(id).expect("RLDA/GP86 info exists")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for RldaExchange {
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
        _sigma: &[f64],
        lapl: Option<&[f64]>,
        tau: &[f64],
        mut zk: Option<&mut [f64]>,
        mut vrho: Option<&mut [f64]>,
        mut vsigma: Option<&mut [f64]>,
        mut vlapl: Option<&mut [f64]>,
        mut vtau: Option<&mut [f64]>,
    ) {
        let s_ch = self.spin.sigma_channels();
        for i in 0..np {
            if let Some(vs) = vsigma.as_deref_mut() {
                vs[s_ch * i..s_ch * (i + 1)].fill(0.0);
            }
            match self.spin {
                Spin::Unpolarized => {
                    let r = rho[i];
                    let l = lapl.map_or(0.0, |v| v[i]);
                    let t = tau[i];
                    if r <= MIN_DENSITY {
                        if let Some(z) = zk.as_deref_mut() { z[i] = 0.0; }
                        if let Some(vr) = vrho.as_deref_mut() { vr[i] = 0.0; }
                        if let Some(vl) = vlapl.as_deref_mut() { vl[i] = 0.0; }
                        if let Some(vt) = vtau.as_deref_mut() { vt[i] = 0.0; }
                        continue;
                    }
                    let (rs, ls, ts) = (0.5 * r, 0.5 * l, 0.5 * t);
                    if let Some(z) = zk.as_deref_mut() {
                        z[i] = 2.0 * self.eval_channel_energy_dual(Dual::constant(rs), Dual::constant(ls), Dual::constant(ts)).val / r;
                    }
                    if let Some(vr) = vrho.as_deref_mut() {
                        vr[i] = self.eval_channel_energy_dual(Dual::var(rs), Dual::constant(ls), Dual::constant(ts)).der;
                    }
                    if let Some(vl) = vlapl.as_deref_mut() {
                        vl[i] = self.eval_channel_energy_dual(Dual::constant(rs), Dual::var(ls), Dual::constant(ts)).der;
                    }
                    if let Some(vt) = vtau.as_deref_mut() {
                        vt[i] = self.eval_channel_energy_dual(Dual::constant(rs), Dual::constant(ls), Dual::var(ts)).der;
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
                        if let Some(vl) = vlapl.as_deref_mut() { vl[2 * i] = 0.0; vl[2 * i + 1] = 0.0; }
                        if let Some(vt) = vtau.as_deref_mut() { vt[2 * i] = 0.0; vt[2 * i + 1] = 0.0; }
                        continue;
                    }
                    if let Some(z) = zk.as_deref_mut() {
                        let ea = self.eval_channel_energy_dual(Dual::constant(ra), Dual::constant(la), Dual::constant(ta)).val;
                        let eb = self.eval_channel_energy_dual(Dual::constant(rb), Dual::constant(lb), Dual::constant(tb)).val;
                        z[i] = (ea + eb) / rtot;
                    }
                    if let Some(vr) = vrho.as_deref_mut() {
                        vr[2 * i] = self.eval_channel_energy_dual(Dual::var(ra), Dual::constant(la), Dual::constant(ta)).der;
                        vr[2 * i + 1] = self.eval_channel_energy_dual(Dual::var(rb), Dual::constant(lb), Dual::constant(tb)).der;
                    }
                    if let Some(vl) = vlapl.as_deref_mut() {
                        vl[2 * i] = self.eval_channel_energy_dual(Dual::constant(ra), Dual::var(la), Dual::constant(ta)).der;
                        vl[2 * i + 1] = self.eval_channel_energy_dual(Dual::constant(rb), Dual::var(lb), Dual::constant(tb)).der;
                    }
                    if let Some(vt) = vtau.as_deref_mut() {
                        vt[2 * i] = self.eval_channel_energy_dual(Dual::constant(ra), Dual::constant(la), Dual::var(ta)).der;
                        vt[2 * i + 1] = self.eval_channel_energy_dual(Dual::constant(rb), Dual::constant(lb), Dual::var(tb)).der;
                    }
                }
            }
        }
    }
}
