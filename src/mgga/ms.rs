//! Made Simple (MS) meta-GGA exchange functionals:
//! - MS0 (XC_MGGA_X_MS0, ID = 221)
//! - MS1 (XC_MGGA_X_MS1, ID = 222)
//! - MS2 (XC_MGGA_X_MS2, ID = 223)
//! - MS2_REV (XC_MGGA_X_MS2_REV, ID = 228)
//!
//! References:
//! - J. Sun, B. Xiao, and A. Ruzsinszky, J. Chem. Phys. 137, 051101 (2012)
//! - J. Sun, et al., J. Chem. Phys. 138, 044113 (2013)
//! - J. W. Furness, et al., J. Chem. Phys. 151, 041119 (2019)

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::lookup_info_by_id;
use crate::constants::{CX_SLATER, MIN_DENSITY, MIN_GRADIENT};
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MsVariant {
    Ms0,
    Ms1,
    Ms2,
    Ms2Rev,
}

impl MsVariant {
    pub fn id(&self) -> i32 {
        match self {
            Self::Ms0 => 221,
            Self::Ms1 => 222,
            Self::Ms2 => 223,
            Self::Ms2Rev => 228,
        }
    }

    pub fn params(&self) -> (f64, f64, f64) {
        match self {
            Self::Ms0 => (0.29, 0.28771, 1.0),
            Self::Ms1 => (0.404, 0.18150, 1.0),
            Self::Ms2 => (0.504, 0.14601, 4.0),
            Self::Ms2Rev => (0.504, 0.14607, 4.0),
        }
    }
}

#[derive(Debug, Clone)]
pub struct MsExchange {
    spin: Spin,
    variant: MsVariant,
    kappa: f64,
    c: f64,
    b: f64,
}

impl MsExchange {
    pub fn new(spin: Spin, variant: MsVariant) -> Self {
        let (kappa, c, b) = variant.params();
        Self {
            spin,
            variant,
            kappa,
            c,
            b,
        }
    }

    pub fn new_ms0(spin: Spin) -> Self {
        Self::new(spin, MsVariant::Ms0)
    }

    pub fn new_ms1(spin: Spin) -> Self {
        Self::new(spin, MsVariant::Ms1)
    }

    pub fn new_ms2(spin: Spin) -> Self {
        Self::new(spin, MsVariant::Ms2)
    }

    pub fn new_ms2_rev(spin: Spin) -> Self {
        Self::new(spin, MsVariant::Ms2Rev)
    }

    #[inline(always)]
    fn eval_e_dual(&self, n_s: Dual, sig_s: Dual, tau_s: Dual) -> Dual {
        if n_s.val <= MIN_DENSITY {
            return Dual::constant(0.0);
        }

        let mu_ge = 10.0 / 81.0;
        let x2s = 1.0 / (2.0 * (6.0 * PI * PI).powf(1.0 / 3.0));
        let k_factor_c = 0.3 * (6.0 * PI * PI).powf(2.0 / 3.0);

        let x2 = sig_s / n_s.powf(8.0 / 3.0);
        let t = tau_s / n_s.powf(5.0 / 3.0);

        let alpha = (t - x2 * 0.125) / k_factor_c;
        let p = x2 * (x2s * x2s);
        let a = p * mu_ge;

        let f0 = (a / (a + self.kappa)) * self.kappa + 1.0;
        let f0_delta = (self.kappa * self.kappa * self.c) / ((a + self.c + self.kappa) * (a + self.kappa));

        let fa_num = (alpha * alpha * (-1.0) + 1.0).powi(3);
        let fa_den = alpha.powi(3) + (alpha.powi(6) * self.b) + 1.0;
        let fa = fa_num / fa_den;

        let fx = f0 + fa * f0_delta;
        let eps_x0 = (n_s * 2.0).cbrt() * (-CX_SLATER);

        n_s * eps_x0 * fx
    }

    #[inline(always)]
    fn eval_e_scalar(&self, n_s: f64, sig_s: f64, tau_s: f64) -> f64 {
        if n_s <= MIN_DENSITY {
            return 0.0;
        }

        let mu_ge = 10.0 / 81.0;
        let x2s = 1.0 / (2.0 * (6.0 * PI * PI).powf(1.0 / 3.0));
        let k_factor_c = 0.3 * (6.0 * PI * PI).powf(2.0 / 3.0);

        let x2 = sig_s / n_s.powf(8.0 / 3.0);
        let t = tau_s / n_s.powf(5.0 / 3.0);

        let alpha = (t - x2 * 0.125) / k_factor_c;
        let p = x2 * (x2s * x2s);
        let a = p * mu_ge;

        let f0 = (a / (a + self.kappa)) * self.kappa + 1.0;
        let f0_delta = (self.kappa * self.kappa * self.c) / ((a + self.c + self.kappa) * (a + self.kappa));

        let fa_num = (1.0 - alpha * alpha).powi(3);
        let fa_den = 1.0 + alpha.powi(3) + self.b * alpha.powi(6);
        let fa = fa_num / fa_den;

        let fx = f0 + fa * f0_delta;
        let eps_x0 = -CX_SLATER * (2.0 * n_s).cbrt();

        n_s * eps_x0 * fx
    }
}

impl Functional for MsExchange {
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.variant.id()).expect("MS functional info")
    }

    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for MsExchange {
    fn eval_exc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        _lapl: Option<&[f64]>,
        tau: &[f64],
        zk: &mut [f64],
    ) {
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let n = rho[i];
                    if n <= MIN_DENSITY {
                        zk[i] = 0.0;
                        continue;
                    }
                    let s = sigma[i].max(MIN_GRADIENT);
                    let t = tau[i].max(MIN_DENSITY);
                    let e_s = self.eval_e_scalar(0.5 * n, 0.25 * s, 0.5 * t);
                    zk[i] = (2.0 * e_s) / n;
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let na = rho[2 * i];
                    let nb = rho[2 * i + 1];
                    let n_tot = na + nb;
                    if n_tot <= MIN_DENSITY {
                        zk[i] = 0.0;
                        continue;
                    }
                    let mut e_tot = 0.0;
                    if na > MIN_DENSITY {
                        let mut sa = sigma[3 * i].max(MIN_GRADIENT);
                        let ta = tau[2 * i].max(MIN_DENSITY);
                        // Enforce Fermi hole curvature
                        sa = sa.min(8.0 * na * ta);
                        e_tot += self.eval_e_scalar(na, sa, ta);
                    }
                    if nb > MIN_DENSITY {
                        let mut sb = sigma[3 * i + 2].max(MIN_GRADIENT);
                        let tb = tau[2 * i + 1].max(MIN_DENSITY);
                        // Enforce Fermi hole curvature
                        sb = sb.min(8.0 * nb * tb);
                        e_tot += self.eval_e_scalar(nb, sb, tb);
                    }
                    zk[i] = e_tot / n_tot;
                }
            }
        }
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
        _vlapl: Option<&mut [f64]>,
        mut vtau: Option<&mut [f64]>,
    ) {
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let n = rho[i];
                    if n <= MIN_DENSITY {
                        if let Some(ref mut z) = zk {
                            z[i] = 0.0;
                        }
                        if let Some(ref mut vr) = vrho {
                            vr[i] = 0.0;
                        }
                        if let Some(ref mut vs) = vsigma {
                            vs[i] = 0.0;
                        }
                        if let Some(ref mut vt) = vtau {
                            vt[i] = 0.0;
                        }
                        continue;
                    }
                    let s = sigma[i].max(MIN_GRADIENT);
                    let t = tau[i].max(MIN_DENSITY);

                    let ns = 0.5 * n;
                    let sigs = 0.25 * s;
                    let taus = 0.5 * t;

                    let e_val = self.eval_e_scalar(ns, sigs, taus);
                    if let Some(ref mut z) = zk {
                        z[i] = (2.0 * e_val) / n;
                    }

                    if let Some(ref mut vr) = vrho {
                        let de_dn = self
                            .eval_e_dual(Dual::var(ns), Dual::constant(sigs), Dual::constant(taus))
                            .der;
                        vr[i] = de_dn;
                    }

                    if let Some(ref mut vs) = vsigma {
                        let de_ds = self
                            .eval_e_dual(Dual::constant(ns), Dual::var(sigs), Dual::constant(taus))
                            .der;
                        vs[i] = 0.5 * de_ds;
                    }

                    if let Some(ref mut vt) = vtau {
                        let de_dt = self
                            .eval_e_dual(Dual::constant(ns), Dual::constant(sigs), Dual::var(taus))
                            .der;
                        vt[i] = de_dt;
                    }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let na = rho[2 * i];
                    let nb = rho[2 * i + 1];
                    let n_tot = na + nb;
                    if n_tot <= MIN_DENSITY {
                        if let Some(ref mut z) = zk {
                            z[i] = 0.0;
                        }
                        if let Some(ref mut vr) = vrho {
                            vr[2 * i] = 0.0;
                            vr[2 * i + 1] = 0.0;
                        }
                        if let Some(ref mut vs) = vsigma {
                            vs[3 * i] = 0.0;
                            vs[3 * i + 1] = 0.0;
                            vs[3 * i + 2] = 0.0;
                        }
                        if let Some(ref mut vt) = vtau {
                            vt[2 * i] = 0.0;
                            vt[2 * i + 1] = 0.0;
                        }
                        continue;
                    }

                    let mut e_tot = 0.0;

                    // Channel A
                    if na > MIN_DENSITY {
                        let mut sa = sigma[3 * i].max(MIN_GRADIENT);
                        let ta = tau[2 * i].max(MIN_DENSITY);
                        sa = sa.min(8.0 * na * ta);

                        let ea = self.eval_e_scalar(na, sa, ta);
                        e_tot += ea;

                        if let Some(ref mut vr) = vrho {
                            vr[2 * i] = self
                                .eval_e_dual(Dual::var(na), Dual::constant(sa), Dual::constant(ta))
                                .der;
                        }
                        if let Some(ref mut vs) = vsigma {
                            vs[3 * i] = self
                                .eval_e_dual(Dual::constant(na), Dual::var(sa), Dual::constant(ta))
                                .der;
                        }
                        if let Some(ref mut vt) = vtau {
                            vt[2 * i] = self
                                .eval_e_dual(Dual::constant(na), Dual::constant(sa), Dual::var(ta))
                                .der;
                        }
                    } else {
                        if let Some(ref mut vr) = vrho {
                            vr[2 * i] = 0.0;
                        }
                        if let Some(ref mut vs) = vsigma {
                            vs[3 * i] = 0.0;
                        }
                        if let Some(ref mut vt) = vtau {
                            vt[2 * i] = 0.0;
                        }
                    }

                    // Mixed sigma ab is always 0 for separable exchange
                    if let Some(ref mut vs) = vsigma {
                        vs[3 * i + 1] = 0.0;
                    }

                    // Channel B
                    if nb > MIN_DENSITY {
                        let mut sb = sigma[3 * i + 2].max(MIN_GRADIENT);
                        let tb = tau[2 * i + 1].max(MIN_DENSITY);
                        sb = sb.min(8.0 * nb * tb);

                        let eb = self.eval_e_scalar(nb, sb, tb);
                        e_tot += eb;

                        if let Some(ref mut vr) = vrho {
                            vr[2 * i + 1] = self
                                .eval_e_dual(Dual::var(nb), Dual::constant(sb), Dual::constant(tb))
                                .der;
                        }
                        if let Some(ref mut vs) = vsigma {
                            vs[3 * i + 2] = self
                                .eval_e_dual(Dual::constant(nb), Dual::var(sb), Dual::constant(tb))
                                .der;
                        }
                        if let Some(ref mut vt) = vtau {
                            vt[2 * i + 1] = self
                                .eval_e_dual(Dual::constant(nb), Dual::constant(sb), Dual::var(tb))
                                .der;
                        }
                    } else {
                        if let Some(ref mut vr) = vrho {
                            vr[2 * i + 1] = 0.0;
                        }
                        if let Some(ref mut vs) = vsigma {
                            vs[3 * i + 2] = 0.0;
                        }
                        if let Some(ref mut vt) = vtau {
                            vt[2 * i + 1] = 0.0;
                        }
                    }

                    if let Some(ref mut z) = zk {
                        z[i] = e_tot / n_tot;
                    }
                }
            }
        }
    }
}
