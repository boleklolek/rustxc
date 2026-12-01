//! Gilbert and Gill 1999 GGA exchange functional (XC_GGA_X_GG99, ID = 535)
//!
//! Reference:
//! - A. T. B. Gilbert and P. M. W. Gill, Chem. Phys. Lett. 312, 511 (1999)

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{CX_SLATER, MIN_DENSITY, MIN_GRADIENT, ONE_THIRD};
use crate::traits::{Functional, GgaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[derive(Debug, Clone)]
pub struct Gg99Exchange {
    spin: Spin,
}

impl Gg99Exchange {
    pub fn new(spin: Spin) -> Self {
        Self { spin }
    }

    /// Enhancement factor F_x(p) where p = x_s^2 = sigma_s / rho_s^{8/3}.
    #[inline(always)]
    fn eval_fx_dual(p: Dual) -> Dual {
        let a = 3.0_f64.powf(0.25) / (2.0 * 2.0_f64.sqrt() * PI.powf(1.5));
        let b = 4.0 * 3.0_f64.sqrt() * PI.powi(3);
        let p_switch = b.powf(2.0 / 3.0);

        let u2 = if p.val < p_switch {
            let rad = Dual::constant(b * b) - p.powi(3);
            let q = if rad.val > 0.0 {
                rad.sqrt() + b
            } else {
                Dual::constant(b)
            };
            p * (a * a) * (p + q.powf(2.0 / 3.0)) / q.cbrt()
        } else {
            let arg = p.powi(3) / (b * b) - 1.0;
            let root = if arg.val > 0.0 { arg.sqrt() } else { Dual::constant(0.0) };
            p.powf(1.5) * (3.0 / b) * (root.atan() / 3.0).cos()
        };

        // r^2 = asinh(sqrt(u2))^2
        let r2 = if u2.val < 1e-6 {
            u2 - u2 * u2 / 3.0 + u2.powi(3) * (8.0 / 45.0) - u2.powi(4) * (4.0 / 35.0)
        } else {
            let a_s = u2.sqrt().asinh();
            a_s * a_s
        };

        // Eq. (21): f0(r) = (Pi^2 - 12 r ln(1 + e^{-2r}) + 12 Li_2(-e^{-2r})) / r / (2 * 3^{1/3} * Pi * sech(r)^{2/3}) / X_FACTOR_C
        // X_FACTOR_C = 3/8 * (3/pi)^{1/3} * 4^{2/3} = CX_SLATER * 2^{1/3}
        let x_factor_c = CX_SLATER * 2.0_f64.powf(ONE_THIRD);
        let denom_const = 2.0 * 3.0_f64.cbrt() * PI * x_factor_c;

        if r2.val < 1e-6 {
            // Taylor series of num(r)/r / sech(r)^(2/3) around r = 0:
            // num(r)/r = 12 ln(2) - 2 r^2 + 3/5 r^4 - 17/63 r^6 + ...
            // cosh(r)^(2/3) = 1 + 1/3 r^2 - 1/45 r^4 + 2/2835 r^6 + ...
            let num_over_r = Dual::constant(12.0 * 2.0_f64.ln())
                - r2 * 2.0
                + r2 * r2 * 0.6
                - r2.powi(3) * (17.0 / 63.0);
            let cosh23 = Dual::constant(1.0)
                + r2 / 3.0
                - r2 * r2 / 45.0
                + r2.powi(3) * (2.0 / 2835.0);
            (num_over_r * cosh23) / denom_const
        } else {
            let r = r2.sqrt();
            let e = (-r * 2.0).exp();
            let num = Dual::constant(PI * PI) - r * e.ln_1p() * 12.0 + (-e).dilog() * 12.0;
            let sech23 = r.cosh().powf(-2.0 / 3.0);
            (num / r) / (sech23 * denom_const)
        }
    }

    #[inline(always)]
    fn eval_channel_energy_dual(rho: Dual, sigma: Dual) -> Dual {
        if rho.val <= MIN_DENSITY {
            return Dual::constant(0.0);
        }
        let eps_x0 = Dual::constant(-CX_SLATER * 2.0_f64.powf(ONE_THIRD)) * rho.cbrt();
        let p = if sigma.val > MIN_GRADIENT {
            sigma / rho.powf(8.0 / 3.0)
        } else {
            Dual::constant(0.0)
        };
        let fx = Self::eval_fx_dual(p);
        rho * eps_x0 * fx
    }
}

impl Functional for Gg99Exchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(ids::XC_GGA_X_GG99).expect("XC_GGA_X_GG99 info exists")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for Gg99Exchange {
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
                    let (rs, ss) = (0.5 * r, 0.25 * s);
                    if let Some(z) = zk.as_deref_mut() {
                        z[i] = 2.0 * Self::eval_channel_energy_dual(Dual::constant(rs), Dual::constant(ss)).val / r;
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
