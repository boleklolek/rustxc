//! Becke-Roussel 1989 meta-GGA exchange (XC_MGGA_X_BR89, ID = 206; XC_MGGA_X_BR89_1, ID = 214)
//! and Becke 1994 meta-GGA correlation (XC_MGGA_C_B94, ID = 397).
//!
//! References:
//! - A. D. Becke and M. R. Roussel, Phys. Rev. A 39, 3761 (1989)
//! - A. D. Becke, Int. J. Quantum Chem. 52, 625 (1994)

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{CX_SLATER, MIN_DENSITY, ONE_THIRD};
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

/// Solves `x * exp(-2*x/3) / (x - 2) = 2 * pi^(2/3) / (3 * Q)` for `x`,
/// returning `Dual` with exact implicit derivative `dx/dQ`.
#[inline(always)]
pub fn br89_get_x_dual(q: Dual) -> Dual {
    const MIN_Q: f64 = 5.0e-13;
    let q_clamped = if q.val.abs() < MIN_Q {
        Dual::new(if q.val > 0.0 { MIN_Q } else { -MIN_Q }, 0.0)
    } else {
        q
    };
    let y = (2.0 * PI.powf(2.0 / 3.0)) / (3.0 * q_clamped.val);

    let f = |x: f64| -> f64 { x * (-2.0 * x / 3.0).exp() / (x - 2.0) - y };
    let df = |x: f64| -> f64 {
        -2.0 / 3.0 * (-2.0 * x / 3.0).exp() * (x * x - 2.0 * x + 3.0) / ((x - 2.0) * (x - 2.0))
    };

    // Bracket strictly monotone decreasing f(x)
    let (mut lo, mut hi) = if y < 0.0 {
        (0.0, 2.0 - 1e-15)
    } else {
        let mut h = 2.0 + 1.0 / y.max(1e-30);
        if h < 4.0 {
            h = 4.0;
        }
        while f(h) > 0.0 && h < 1e6 {
            h *= 2.0;
        }
        (2.0 + 1e-15, h)
    };

    let mut x = if y < 0.0 {
        let g = -y;
        2.0 * g / (1.0 + g)
    } else {
        2.0 + 2.0 / (y + 1.0)
    };
    if x <= lo || x >= hi {
        x = 0.5 * (lo + hi);
    }

    for _ in 0..80 {
        let fx = f(x);
        if fx.abs() <= 1e-15 * y.abs().max(1.0) {
            break;
        }
        if fx > 0.0 {
            lo = x;
        } else {
            hi = x;
        }
        let dfx = df(x);
        let x_new = if dfx.abs() > 1e-300 { x - fx / dfx } else { 0.5 * (lo + hi) };
        if x_new > lo && x_new < hi {
            if (x_new - x).abs() <= 1e-15 * x.abs().max(1.0) {
                x = x_new;
                break;
            }
            x = x_new;
        } else {
            x = 0.5 * (lo + hi);
            if (hi - lo) <= 1e-15 * x.abs().max(1.0) {
                break;
            }
        }
    }

    let dfdx = df(x);
    let dx_dq = (-2.0 * PI.powf(2.0 / 3.0) / 3.0) / (q_clamped.val * q_clamped.val * dfdx);
    Dual::new(x, q_clamped.der * dx_dq)
}

/// BR89 enhancement factor `br89_f(xs2, u, t)` where `xs2 = sigma_s / rho_s^(8/3)`,
/// `u = lapl_s / rho_s^(5/3)`, `t = tau_s / rho_s^(5/3)`.
#[inline(always)]
pub fn br89_f_dual(xs2: Dual, u: Dual, t: Dual, gamma: f64) -> Dual {
    let x_factor_c = CX_SLATER * 2.0_f64.powf(ONE_THIRD);
    let q = (u - t * (4.0 * gamma) + xs2 * (0.5 * gamma)) / 6.0;
    let x = br89_get_x_dual(q);
    // v(x) = -2*pi^(1/3)/X_FACTOR_C * exp(x/3) * ((1 + x/2)*(-expm1(-x))/x - 1/2)
    let term = if x.val.abs() < 1e-6 {
        // (-expm1(-x))/x = 1 - x/2 + x^2/6 - x^3/24
        let e_over_x = Dual::constant(1.0) - x * 0.5 + x * x / 6.0 - x.powi(3) / 24.0;
        (x * 0.5 + 1.0) * e_over_x - 0.5
    } else {
        (x * 0.5 + 1.0) * (-(-x).expm1()) / x - 0.5
    };
    let v = (x / 3.0).exp() * term * (-2.0 * PI.cbrt() / x_factor_c);
    -v * 0.5
}

#[derive(Debug, Clone)]
pub struct Br89Exchange {
    spin: Spin,
    id: i32,
    gamma: f64,
}

impl Br89Exchange {
    pub fn new(spin: Spin) -> Self {
        Self { spin, id: ids::XC_MGGA_X_BR89, gamma: 0.8 }
    }

    pub fn new_gamma1(spin: Spin) -> Self {
        Self { spin, id: ids::XC_MGGA_X_BR89_1, gamma: 1.0 }
    }

    pub fn with_gamma(spin: Spin, gamma: f64) -> Self {
        Self { spin, id: ids::XC_MGGA_X_BR89, gamma }
    }

    #[inline(always)]
    fn eval_channel_energy_dual(&self, rho: Dual, sigma: Dual, lapl: Dual, tau: Dual) -> Dual {
        if rho.val <= MIN_DENSITY {
            return Dual::constant(0.0);
        }
        let eps_x0 = Dual::constant(-CX_SLATER * 2.0_f64.powf(ONE_THIRD)) * rho.cbrt();
        let xs2 = sigma / rho.powf(8.0 / 3.0);
        let r53 = rho.powf(5.0 / 3.0);
        let u = lapl / r53;
        let t = tau / r53;
        let fx = br89_f_dual(xs2, u, t, self.gamma);
        rho * eps_x0 * fx
    }
}

impl Functional for Br89Exchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.id).expect("BR89 info exists")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for Br89Exchange {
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
                        z[i] = 2.0 * self.eval_channel_energy_dual(Dual::constant(rs), Dual::constant(ss), Dual::constant(ls), Dual::constant(ts)).val / r;
                    }
                    if let Some(vr) = vrho.as_deref_mut() {
                        vr[i] = self.eval_channel_energy_dual(Dual::var(rs), Dual::constant(ss), Dual::constant(ls), Dual::constant(ts)).der;
                    }
                    if let Some(vs) = vsigma.as_deref_mut() {
                        vs[i] = 0.5 * self.eval_channel_energy_dual(Dual::constant(rs), Dual::var(ss), Dual::constant(ls), Dual::constant(ts)).der;
                    }
                    if let Some(vl) = vlapl.as_deref_mut() {
                        vl[i] = self.eval_channel_energy_dual(Dual::constant(rs), Dual::constant(ss), Dual::var(ls), Dual::constant(ts)).der;
                    }
                    if let Some(vt) = vtau.as_deref_mut() {
                        vt[i] = self.eval_channel_energy_dual(Dual::constant(rs), Dual::constant(ss), Dual::constant(ls), Dual::var(ts)).der;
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
                        let ea = self.eval_channel_energy_dual(Dual::constant(ra), Dual::constant(saa), Dual::constant(la), Dual::constant(ta)).val;
                        let eb = self.eval_channel_energy_dual(Dual::constant(rb), Dual::constant(sbb), Dual::constant(lb), Dual::constant(tb)).val;
                        z[i] = (ea + eb) / rtot;
                    }
                    if let Some(vr) = vrho.as_deref_mut() {
                        vr[2 * i] = self.eval_channel_energy_dual(Dual::var(ra), Dual::constant(saa), Dual::constant(la), Dual::constant(ta)).der;
                        vr[2 * i + 1] = self.eval_channel_energy_dual(Dual::var(rb), Dual::constant(sbb), Dual::constant(lb), Dual::constant(tb)).der;
                    }
                    if let Some(vs) = vsigma.as_deref_mut() {
                        vs[3 * i] = self.eval_channel_energy_dual(Dual::constant(ra), Dual::var(saa), Dual::constant(la), Dual::constant(ta)).der;
                        vs[3 * i + 1] = 0.0;
                        vs[3 * i + 2] = self.eval_channel_energy_dual(Dual::constant(rb), Dual::var(sbb), Dual::constant(lb), Dual::constant(tb)).der;
                    }
                    if let Some(vl) = vlapl.as_deref_mut() {
                        vl[2 * i] = self.eval_channel_energy_dual(Dual::constant(ra), Dual::constant(saa), Dual::var(la), Dual::constant(ta)).der;
                        vl[2 * i + 1] = self.eval_channel_energy_dual(Dual::constant(rb), Dual::constant(sbb), Dual::var(lb), Dual::constant(tb)).der;
                    }
                    if let Some(vt) = vtau.as_deref_mut() {
                        vt[2 * i] = self.eval_channel_energy_dual(Dual::constant(ra), Dual::constant(saa), Dual::constant(la), Dual::var(ta)).der;
                        vt[2 * i + 1] = self.eval_channel_energy_dual(Dual::constant(rb), Dual::constant(sbb), Dual::constant(lb), Dual::var(tb)).der;
                    }
                }
            }
        }
    }
}

/// Becke 1994 meta-GGA correlation functional (XC_MGGA_C_B94, ID = 397)
#[derive(Debug, Clone)]
pub struct B94Correlation {
    spin: Spin,
    gamma: f64,
    css: f64,
    cab: f64,
}

impl B94Correlation {
    pub fn new(spin: Spin) -> Self {
        Self { spin, gamma: 1.0, css: 0.88, cab: 0.63 }
    }

    pub fn with_params(spin: Spin, gamma: f64, css: f64, cab: f64) -> Self {
        Self { spin, gamma, css, cab }
    }

    #[inline(always)]
    fn x_minus_ln1p(x: Dual) -> Dual {
        if x.val.abs() < 1e-4 {
            x * x * 0.5 - x.powi(3) / 3.0 + x.powi(4) * 0.25
        } else {
            x - x.ln_1p()
        }
    }

    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    fn eval_pol_dual(
        &self,
        ra: Dual,
        rb: Dual,
        saa: Dual,
        sbb: Dual,
        la: Dual,
        lb: Dual,
        ta: Dual,
        tb: Dual,
    ) -> Dual {
        let rtot = ra + rb;
        if rtot.val <= MIN_DENSITY {
            return Dual::constant(0.0);
        }
        let x_factor_c = CX_SLATER * 2.0_f64.powf(ONE_THIRD);

        let mut rf_a = Dual::constant(0.0);
        let mut rf_b = Dual::constant(0.0);
        let mut par = Dual::constant(0.0);

        if ra.val > MIN_DENSITY {
            let r53 = ra.powf(5.0 / 3.0);
            let xs2 = saa / ra.powf(8.0 / 3.0);
            let u = la / r53;
            let t = ta / r53;
            let fx = br89_f_dual(xs2, u, t, self.gamma);
            rf_a = Dual::constant(1.0) / (ra.cbrt() * fx * (2.0 * x_factor_c));
            let zss = rf_a * (2.0 * self.css);
            // -0.01 * ra^(8/3) / rtot * (2*t - xs2/4) * zss^4 * 2*(zss/2 - ln1p(zss/2))/zss
            let d_s = ta * 2.0 - saa / (ra * 4.0);
            par = par - (ra * d_s / rtot) * zss.powi(3) * Self::x_minus_ln1p(zss * 0.5) * 0.02;
        }
        if rb.val > MIN_DENSITY {
            let r53 = rb.powf(5.0 / 3.0);
            let xs2 = sbb / rb.powf(8.0 / 3.0);
            let u = lb / r53;
            let t = tb / r53;
            let fx = br89_f_dual(xs2, u, t, self.gamma);
            rf_b = Dual::constant(1.0) / (rb.cbrt() * fx * (2.0 * x_factor_c));
            let zss = rf_b * (2.0 * self.css);
            let d_s = tb * 2.0 - sbb / (rb * 4.0);
            par = par - (rb * d_s / rtot) * zss.powi(3) * Self::x_minus_ln1p(zss * 0.5) * 0.02;
        }

        let cab = if ra.val > MIN_DENSITY && rb.val > MIN_DENSITY {
            let zab = (rf_a + rf_b) * self.cab;
            // -0.8 * (1 - z^2)/4 * rtot * zab * (zab - ln1p(zab)) = -0.8 * (ra*rb/rtot) * zab * (zab - ln1p(zab))
            -(ra * rb / rtot) * zab * Self::x_minus_ln1p(zab) * 0.8
        } else {
            Dual::constant(0.0)
        };

        cab + par
    }
}

impl Functional for B94Correlation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(ids::XC_MGGA_C_B94).expect("XC_MGGA_C_B94 info exists")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for B94Correlation {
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
        let need_v = vrho.is_some() || vsigma.is_some() || vlapl.is_some() || vtau.is_some();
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
                    let ev = |dr: f64, ds: f64, dl: f64, dt: f64| {
                        let rs = Dual::new(0.5 * r, 0.5 * dr);
                        let ss = Dual::new(0.25 * s, 0.25 * ds);
                        let ls = Dual::new(0.5 * l, 0.5 * dl);
                        let ts = Dual::new(0.5 * t, 0.5 * dt);
                        self.eval_pol_dual(rs, rs, ss, ss, ls, ls, ts, ts)
                    };
                    let e0 = ev(0.0, 0.0, 0.0, 0.0).val;
                    if let Some(z) = zk.as_deref_mut() { z[i] = e0; }
                    if need_v {
                        if let Some(vr) = vrho.as_deref_mut() { vr[i] = e0 + r * ev(1.0, 0.0, 0.0, 0.0).der; }
                        if let Some(vs) = vsigma.as_deref_mut() { vs[i] = r * ev(0.0, 1.0, 0.0, 0.0).der; }
                        if let Some(vl) = vlapl.as_deref_mut() { vl[i] = r * ev(0.0, 0.0, 1.0, 0.0).der; }
                        if let Some(vt) = vtau.as_deref_mut() { vt[i] = r * ev(0.0, 0.0, 0.0, 1.0).der; }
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
                    let base = [ra, rb, saa, sbb, la, lb, ta, tb];
                    let ev = |k: Option<usize>| {
                        let d = |j: usize| Dual::new(base[j], if Some(j) == k { 1.0 } else { 0.0 });
                        self.eval_pol_dual(d(0), d(1), d(2), d(3), d(4), d(5), d(6), d(7))
                    };
                    let e0 = ev(None).val;
                    if let Some(z) = zk.as_deref_mut() { z[i] = e0; }
                    if need_v {
                        if let Some(vr) = vrho.as_deref_mut() {
                            vr[2 * i] = e0 + rtot * ev(Some(0)).der;
                            vr[2 * i + 1] = e0 + rtot * ev(Some(1)).der;
                        }
                        if let Some(vs) = vsigma.as_deref_mut() {
                            vs[3 * i] = rtot * ev(Some(2)).der;
                            vs[3 * i + 1] = 0.0;
                            vs[3 * i + 2] = rtot * ev(Some(3)).der;
                        }
                        if let Some(vl) = vlapl.as_deref_mut() {
                            vl[2 * i] = rtot * ev(Some(4)).der;
                            vl[2 * i + 1] = rtot * ev(Some(5)).der;
                        }
                        if let Some(vt) = vtau.as_deref_mut() {
                            vt[2 * i] = rtot * ev(Some(6)).der;
                            vt[2 * i + 1] = rtot * ev(Some(7)).der;
                        }
                    }
                }
            }
        }
    }
}
