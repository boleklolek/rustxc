//! Becke-Roussel 1989 meta-GGA exchange (XC_MGGA_X_BR89, ID = 206; XC_MGGA_X_BR89_1, ID = 214)
//! and Becke 1994 meta-GGA correlation (XC_MGGA_C_B94, ID = 397).
//!
//! References:
//! - A. D. Becke and M. R. Roussel, Phys. Rev. A 39, 3761 (1989)
//! - A. D. Becke, Int. J. Quantum Chem. 52, 625 (1994)

use std::f64::consts::PI;

use crate::autodiff::DualVec;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{MIN_DENSITY, X_FACTOR_C};
use crate::mgga::common::{
    enforce_fhc_pol, enforce_fhc_unpol, eval_mgga_x_lapl_tau, x_minus_log1p_dv,
};
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

/// Solves `x * exp(-2*x/3) / (x - 2) = 2 * pi^(2/3) / (3 * Q)` for `x`,
/// returning `DualVec<N>` with exact implicit derivative `dx/dQ`.
#[inline(always)]
pub(crate) fn br89_get_x_dv<const N: usize>(q: DualVec<N>) -> DualVec<N> {
    const MIN_Q: f64 = 5.0e-13;
    let q_clamped = if q.val.abs() < MIN_Q {
        DualVec::constant(if q.val > 0.0 { MIN_Q } else { -MIN_Q })
    } else {
        q
    };
    let y = (2.0 * PI.powf(2.0 / 3.0)) / (3.0 * q_clamped.val);

    let f = |x: f64| -> f64 { x * (-2.0 * x / 3.0).exp() / (x - 2.0) - y };
    let df = |x: f64| -> f64 {
        -2.0 / 3.0 * (-2.0 * x / 3.0).exp() * (x * x - 2.0 * x + 3.0) / ((x - 2.0) * (x - 2.0))
    };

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
    DualVec {
        val: x,
        der: std::array::from_fn(|k| q_clamped.der[k] * dx_dq),
    }
}

/// BR89 enhancement factor `br89_f(xs2, u, t)` where `xs2 = sigma_s / rho_s^(8/3)`,
/// `u = lapl_s / rho_s^(5/3)`, `t = tau_s / rho_s^(5/3)`.
#[inline(always)]
pub(crate) fn br89_f_dv<const N: usize>(
    xs2: DualVec<N>,
    u: DualVec<N>,
    t: DualVec<N>,
    gamma: f64,
) -> DualVec<N> {
    let q = (u - t * (4.0 * gamma) + xs2 * (0.5 * gamma)) / 6.0;
    let x = br89_get_x_dv(q);
    let term = if x.val.abs() < 1e-6 {
        let e_over_x = DualVec::constant(1.0) - x * 0.5 + x * x / 6.0 - x.powi(3) / 24.0;
        (x * 0.5 + 1.0) * e_over_x - 0.5
    } else {
        (x * 0.5 + 1.0) * (-(-x).expm1()) / x - 0.5
    };
    let v = (x / 3.0).exp() * term * (-2.0 * PI.cbrt() / X_FACTOR_C);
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
        zk: Option<&mut [f64]>,
        vrho: Option<&mut [f64]>,
        vsigma: Option<&mut [f64]>,
        vlapl: Option<&mut [f64]>,
        vtau: Option<&mut [f64]>,
    ) {
        eval_mgga_x_lapl_tau(
            self.spin,
            np,
            rho,
            sigma,
            lapl,
            tau,
            zk,
            vrho,
            vsigma,
            vlapl,
            vtau,
            |_r, xs2, u, t| br89_f_dv(xs2, u, t, self.gamma),
        );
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

    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    fn eval_energy_dv<const N: usize>(
        &self,
        ra: DualVec<N>,
        rb: DualVec<N>,
        saa: DualVec<N>,
        sbb: DualVec<N>,
        la: DualVec<N>,
        lb: DualVec<N>,
        ta: DualVec<N>,
        tb: DualVec<N>,
    ) -> DualVec<N> {
        let mut rf_a = DualVec::constant(0.0);
        let mut rf_b = DualVec::constant(0.0);
        let mut par = DualVec::constant(0.0);

        if ra.val > MIN_DENSITY {
            let r43 = ra.powf(4.0 / 3.0);
            let r53 = ra * ra.powf(2.0 / 3.0);
            let xs2 = saa / (r43 * r43);
            let u = la / r53;
            let t = ta / r53;
            let fx = br89_f_dv(xs2, u, t, self.gamma);
            rf_a = DualVec::constant(1.0) / (ra.cbrt() * fx * (2.0 * X_FACTOR_C));
            let zss = rf_a * (2.0 * self.css);
            let d_s = ta * 2.0 - saa / (ra * 4.0);
            par -= ra * d_s * zss.powi(3) * x_minus_log1p_dv(zss * 0.5) * 0.02;
        }
        if rb.val > MIN_DENSITY {
            let r43 = rb.powf(4.0 / 3.0);
            let r53 = rb * rb.powf(2.0 / 3.0);
            let xs2 = sbb / (r43 * r43);
            let u = lb / r53;
            let t = tb / r53;
            let fx = br89_f_dv(xs2, u, t, self.gamma);
            rf_b = DualVec::constant(1.0) / (rb.cbrt() * fx * (2.0 * X_FACTOR_C));
            let zss = rf_b * (2.0 * self.css);
            let d_s = tb * 2.0 - sbb / (rb * 4.0);
            par -= rb * d_s * zss.powi(3) * x_minus_log1p_dv(zss * 0.5) * 0.02;
        }

        let cab = if ra.val > MIN_DENSITY && rb.val > MIN_DENSITY {
            let zab = (rf_a + rf_b) * self.cab;
            -(ra * rb) * zab * x_minus_log1p_dv(zab) * 0.8
        } else {
            DualVec::constant(0.0)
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
                    let t = tau[i];
                    let l = lapl.map_or(0.0, |v| v[i]);
                    let s = enforce_fhc_unpol(r, sigma[i], t);

                    let rv = DualVec::<4>::var(r, 0);
                    let sv = DualVec::<4>::var(s, 1);
                    let lv = DualVec::<4>::var(l, 2);
                    let tv = DualVec::<4>::var(t, 3);

                    let rs = rv * 0.5;
                    let ss = sv * 0.25;
                    let ls = lv * 0.5;
                    let ts = tv * 0.5;
                    let r43 = rs.powf(4.0 / 3.0);
                    let r53 = rs * rs.powf(2.0 / 3.0);
                    let fx = br89_f_dv(ss / (r43 * r43), ls / r53, ts / r53, self.gamma);
                    let rf = DualVec::constant(1.0) / (rs.cbrt() * fx * (2.0 * X_FACTOR_C));
                    let zss = rf * (2.0 * self.css);
                    let d_s = ts * 2.0 - ss / (rs * 4.0);
                    let par = -(rs * d_s * zss.powi(3) * x_minus_log1p_dv(zss * 0.5) * 0.04);
                    let zab = rf * (2.0 * self.cab);
                    let cab = -(rs * rs) * zab * x_minus_log1p_dv(zab) * 0.8;
                    let e = cab + par;

                    if let Some(ref mut z) = zk { z[i] = e.val / r; }
                    if let Some(ref mut vr) = vrho { vr[i] = e.der[0]; }
                    if let Some(ref mut vs) = vsigma { vs[i] = e.der[1]; }
                    if let Some(ref mut vl) = vlapl { vl[i] = e.der[2]; }
                    if let Some(ref mut vt) = vtau { vt[i] = e.der[3]; }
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
                    let (la, lb) = lapl.map_or((0.0, 0.0), |v| (v[2 * i], v[2 * i + 1]));
                    let (ta, tb) = (tau[2 * i], tau[2 * i + 1]);
                    let (saa, _sab, sbb) = enforce_fhc_pol(
                        ra,
                        rb,
                        sigma[3 * i],
                        sigma[3 * i + 1],
                        sigma[3 * i + 2],
                        ta,
                        tb,
                    );

                    let e = self.eval_energy_dv(
                        DualVec::<8>::var(ra, 0),
                        DualVec::<8>::var(rb, 1),
                        DualVec::<8>::var(saa, 2),
                        DualVec::<8>::var(sbb, 3),
                        DualVec::<8>::var(la, 4),
                        DualVec::<8>::var(lb, 5),
                        DualVec::<8>::var(ta, 6),
                        DualVec::<8>::var(tb, 7),
                    );

                    if let Some(ref mut z) = zk { z[i] = e.val / rtot; }
                    if let Some(ref mut vr) = vrho {
                        vr[2 * i] = e.der[0];
                        vr[2 * i + 1] = e.der[1];
                    }
                    if let Some(ref mut vs) = vsigma {
                        vs[3 * i] = e.der[2];
                        vs[3 * i + 1] = 0.0;
                        vs[3 * i + 2] = e.der[3];
                    }
                    if let Some(ref mut vl) = vlapl {
                        vl[2 * i] = e.der[4];
                        vl[2 * i + 1] = e.der[5];
                    }
                    if let Some(ref mut vt) = vtau {
                        vt[2 * i] = e.der[6];
                        vt[2 * i + 1] = e.der[7];
                    }
                }
            }
        }
    }
}
