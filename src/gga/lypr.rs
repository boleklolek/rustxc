//! Short-range LYP GGA correlation functional (XC_GGA_C_LYPR, ID = 624)
//!
//! Reference:
//! - Y. Ai, W. Fang, and N. Q. Su, J. Phys. Chem. Lett. 12, 1207 (2021)

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::MIN_DENSITY;
use crate::traits::{Functional, GgaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[derive(Debug, Clone)]
pub struct LyprCorrelation {
    spin: Spin,
    a: f64,
    b: f64,
    c: f64,
    d: f64,
    m1: f64,
    m2: f64,
    omega: f64,
}

impl LyprCorrelation {
    pub fn new(spin: Spin) -> Self {
        Self::with_omega(spin, 0.33)
    }

    pub fn with_omega(spin: Spin, omega: f64) -> Self {
        Self {
            spin,
            a: 0.04918,
            b: 0.132,
            c: 0.2533,
            d: 0.349,
            m1: 0.35 / 2.29,
            m2: 2.0 / 2.29,
            omega,
        }
    }

    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    fn eval_pol_dual(&self, ra: Dual, rb: Dual, saa: Dual, sab: Dual, sbb: Dual) -> Dual {
        let rtot = ra + rb;
        if rtot.val <= MIN_DENSITY {
            return Dual::constant(0.0);
        }
        let rr = rtot.powf(-1.0 / 3.0);
        let omz2 = (ra * rb * 4.0) / (rtot * rtot); // 1 - z^2

        let stot = saa + sab * 2.0 + sbb;
        let r83 = rtot.powf(8.0 / 3.0);
        let xt2 = stot / r83;
        // xs0^2 * (1+z)^(8/3) / 2^(8/3) = saa / rtot^(8/3)
        let s0_term = saa / r83;
        let s1_term = sbb / r83;

        let lyp_cf = 0.3 * (3.0 * PI * PI).powf(2.0 / 3.0);
        let one_d_rr = rr * self.d + 1.0;
        let lyp_omega = (-rr * self.c).exp() * self.b / one_d_rr;
        let lyp_delta = (Dual::constant(self.c) + Dual::constant(self.d) / one_d_rr) * rr;

        let t1 = -omz2 / one_d_rr;
        let t2 = -xt2 * omz2 * (Dual::constant(47.0) - lyp_delta * 7.0) / 72.0;

        let opz = (ra * 2.0) / rtot;
        let omz = (rb * 2.0) / rtot;
        let opz83 = if opz.val > 0.0 { opz.powf(8.0 / 3.0) } else { Dual::constant(0.0) };
        let omz83 = if omz.val > 0.0 { omz.powf(8.0 / 3.0) } else { Dual::constant(0.0) };
        let t3 = -omz2 * (opz83 + omz83) * (0.5 * lyp_cf);

        let t4 = omz2 * (Dual::constant(2.5) - lyp_delta / 18.0) * (s0_term + s1_term) * 0.25;
        let t5 = omz2 * (lyp_delta - 11.0) * (s0_term * opz + s1_term * omz) / 72.0;

        // xt2 - s0_term - s1_term = 2 * sab / rtot^(8/3)
        let cross = (sab * 2.0) / r83;
        let t6 = cross * (2.0 / 3.0) + (opz * opz * s1_term + omz * omz * s0_term) * 0.25;

        let eta = (-(rr * rr) * (self.m2 * self.m2 * self.omega * self.omega)).exp()
            * (-2.0 / (3.0 * PI.sqrt()) * self.m2 * self.omega);
        let t7 = -rr * omz2 * 0.25
            * (cross * (7.0 / 6.0)
                + (opz / 6.0 + 1.0) * s0_term
                + (omz / 6.0 + 1.0) * s1_term);

        let erfc1 = (rr * (self.m1 * self.omega)).erfc();
        let erfc2 = (rr * (self.m2 * self.omega)).erfc();

        (erfc1 * t1 + erfc2 * lyp_omega * (t2 + t3 + t4 + t5 + t6) + lyp_omega * eta * t7) * self.a
    }
}

impl Functional for LyprCorrelation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(ids::XC_GGA_C_LYPR).expect("XC_GGA_C_LYPR info exists")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for LyprCorrelation {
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
                    let ev = |dr: f64, ds: f64| {
                        let rs = Dual::new(0.5 * r, 0.5 * dr);
                        let ss = Dual::new(0.25 * s, 0.25 * ds);
                        self.eval_pol_dual(rs, rs, ss, ss, ss)
                    };
                    let e0 = ev(0.0, 0.0).val;
                    if let Some(z) = zk.as_deref_mut() { z[i] = e0; }
                    if let Some(vr) = vrho.as_deref_mut() { vr[i] = e0 + r * ev(1.0, 0.0).der; }
                    if let Some(vs) = vsigma.as_deref_mut() { vs[i] = r * ev(0.0, 1.0).der; }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let (ra, rb) = (rho[2 * i], rho[2 * i + 1]);
                    let (saa, sab, sbb) = (sigma[3 * i], sigma[3 * i + 1], sigma[3 * i + 2]);
                    let rtot = ra + rb;
                    if rtot <= MIN_DENSITY {
                        if let Some(z) = zk.as_deref_mut() { z[i] = 0.0; }
                        if let Some(vr) = vrho.as_deref_mut() { vr[2 * i] = 0.0; vr[2 * i + 1] = 0.0; }
                        if let Some(vs) = vsigma.as_deref_mut() { vs[3 * i..3 * i + 3].fill(0.0); }
                        continue;
                    }
                    let base = [ra, rb, saa, sab, sbb];
                    let ev = |k: Option<usize>| {
                        let d = |j: usize| Dual::new(base[j], if Some(j) == k { 1.0 } else { 0.0 });
                        self.eval_pol_dual(d(0), d(1), d(2), d(3), d(4))
                    };
                    let e0 = ev(None).val;
                    if let Some(z) = zk.as_deref_mut() { z[i] = e0; }
                    if let Some(vr) = vrho.as_deref_mut() {
                        vr[2 * i] = e0 + rtot * ev(Some(0)).der;
                        vr[2 * i + 1] = e0 + rtot * ev(Some(1)).der;
                    }
                    if let Some(vs) = vsigma.as_deref_mut() {
                        vs[3 * i] = rtot * ev(Some(2)).der;
                        vs[3 * i + 1] = rtot * ev(Some(3)).der;
                        vs[3 * i + 2] = rtot * ev(Some(4)).der;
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
