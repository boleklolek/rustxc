//! Tao, Perdew, Staroverov & Scuseria (TPSS) meta-GGA exchange functionals:
//! - TPSS (XC_MGGA_X_TPSS, ID = 202)
//! - revTPSS (XC_MGGA_X_REVTPSS, ID = 212)
//! - modTPSS (XC_MGGA_X_MODTPSS, ID = 245)
//!
//! References:
//! - J. Tao, J. P. Perdew, V. N. Staroverov, and G. E. Scuseria, Phys. Rev. Lett. 91, 146401 (2003)
//! - J. P. Perdew, et al., Phys. Rev. Lett. 103, 026403 (2009) [revTPSS]
//! - J. P. Perdew, et al., Phys. Rev. A 76, 042506 (2007) [modTPSS]

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::lookup_info_by_id;
use crate::constants::{CX_SLATER, MIN_DENSITY, MIN_GRADIENT};
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TpssVariant {
    Tpss,
    RevTpss,
    ModTpss,
}

impl TpssVariant {
    pub fn id(&self) -> i32 {
        match self {
            Self::Tpss => 202,
            Self::RevTpss => 212,
            Self::ModTpss => 245,
        }
    }

    pub fn params(&self) -> (f64, f64, f64, f64, f64, f64, f64) {
        match self {
            Self::Tpss => (0.40, 1.59096, 1.537, 0.8040, 0.21951, 2.0, 0.0),
            Self::RevTpss => (0.40, 2.35203946, 2.16769874, 0.8040, 0.14, 3.0, 0.0),
            Self::ModTpss => (0.40, 1.38496, 1.37, 0.8040, 0.252, 2.0, 0.0),
        }
    }
}

#[derive(Debug, Clone)]
pub struct TpssExchange {
    spin: Spin,
    variant: TpssVariant,
    b: f64,
    c: f64,
    e: f64,
    kappa: f64,
    mu: f64,
    bloc_a: f64,
    #[allow(dead_code)]
    bloc_b: f64,
}

impl TpssExchange {
    pub fn new(spin: Spin) -> Self {
        Self::new_with_variant(spin, TpssVariant::Tpss)
    }

    pub fn new_with_variant(spin: Spin, variant: TpssVariant) -> Self {
        let (b, c, e, kappa, mu, bloc_a, bloc_b) = variant.params();
        Self {
            spin,
            variant,
            b,
            c,
            e,
            kappa,
            mu,
            bloc_a,
            bloc_b,
        }
    }

    pub fn new_revtpss(spin: Spin) -> Self {
        Self::new_with_variant(spin, TpssVariant::RevTpss)
    }

    pub fn with_params(spin: Spin, b: f64, c: f64, e: f64, kappa: f64, mu: f64) -> Self {
        Self {
            spin,
            variant: TpssVariant::Tpss,
            b,
            c,
            e,
            kappa,
            mu,
            bloc_a: 2.0,
            bloc_b: 0.0,
        }
    }

    pub fn new_modtpss(spin: Spin) -> Self {
        Self::new_with_variant(spin, TpssVariant::ModTpss)
    }

    #[inline(always)]
    fn eval_e_dual(&self, n_s: Dual, sig_s: Dual, tau_s: Dual) -> Dual {
        if n_s.val <= MIN_DENSITY {
            return Dual::constant(0.0);
        }

        let mu_ge = 10.0 / 81.0;
        let k_factor_c = 0.3 * (6.0 * PI * PI).powf(2.0 / 3.0);
        let p_factor = 4.0 * (6.0 * PI * PI).powf(2.0 / 3.0);

        let x2 = sig_s / n_s.powf(8.0 / 3.0);
        let t = tau_s / n_s.powf(5.0 / 3.0);

        let alpha = (t - x2 * 0.125) / k_factor_c;
        let p = x2 / p_factor;
        let z = x2 / (t * 8.0);

        let qb_den = (alpha * (alpha - 1.0) * self.b + 1.0).sqrt();
        let qb = (alpha - 1.0) * (9.0 / 20.0) / qb_den + p * (2.0 / 3.0);

        let z_ff = z.powf(self.bloc_a);
        let c_term = z_ff * self.c / (z * z + 1.0).powi(2);

        let term1 = p * (c_term + mu_ge);
        let term2 = qb * qb * (146.0 / 2025.0);
        let term3 = qb * (z * z * (9.0 / 50.0) + p * p * 0.5).sqrt() * (-73.0 / 405.0);
        let term4 = p * p * (mu_ge * mu_ge / self.kappa);
        let term5 = z * z * (2.0 * self.e.sqrt() * mu_ge * 9.0 / 25.0);
        let term6 = p.powi(3) * (self.e * self.mu);

        let fxnum = term1 + term2 + term3 + term4 + term5 + term6;
        let fxden = (p * self.e.sqrt() + 1.0).powi(2);
        let fx = fxnum / fxden;

        let big_fx = (fx / (fx + self.kappa)) * self.kappa + 1.0;
        let eps_x0 = (n_s * 2.0).cbrt() * (-CX_SLATER);

        n_s * eps_x0 * big_fx
    }

    #[inline(always)]
    fn eval_e_scalar(&self, n_s: f64, sig_s: f64, tau_s: f64) -> f64 {
        if n_s <= MIN_DENSITY {
            return 0.0;
        }

        let mu_ge = 10.0 / 81.0;
        let k_factor_c = 0.3 * (6.0 * PI * PI).powf(2.0 / 3.0);
        let p_factor = 4.0 * (6.0 * PI * PI).powf(2.0 / 3.0);

        let x2 = sig_s / n_s.powf(8.0 / 3.0);
        let t = tau_s / n_s.powf(5.0 / 3.0);

        let alpha = (t - x2 * 0.125) / k_factor_c;
        let p = x2 / p_factor;
        let z = x2 / (t * 8.0);

        let qb_den = (alpha * (alpha - 1.0) * self.b + 1.0).sqrt();
        let qb = (alpha - 1.0) * (9.0 / 20.0) / qb_den + p * (2.0 / 3.0);

        let z_ff = z.powf(self.bloc_a);
        let c_term = z_ff * self.c / (z * z + 1.0).powi(2);

        let term1 = p * (c_term + mu_ge);
        let term2 = qb * qb * (146.0 / 2025.0);
        let term3 = qb * (z * z * (9.0 / 50.0) + p * p * 0.5).sqrt() * (-73.0 / 405.0);
        let term4 = p * p * (mu_ge * mu_ge / self.kappa);
        let term5 = z * z * (2.0 * self.e.sqrt() * mu_ge * 9.0 / 25.0);
        let term6 = p.powi(3) * (self.e * self.mu);

        let fxnum = term1 + term2 + term3 + term4 + term5 + term6;
        let fxden = (p * self.e.sqrt() + 1.0).powi(2);
        let fx = fxnum / fxden;

        let big_fx = 1.0 + self.kappa * fx / (fx + self.kappa);
        let eps_x0 = -CX_SLATER * (2.0 * n_s).cbrt();

        n_s * eps_x0 * big_fx
    }
}

impl Functional for TpssExchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.variant.id()).expect("TPSS functional info")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for TpssExchange {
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
                        sa = sa.min(8.0 * na * ta);
                        e_tot += self.eval_e_scalar(na, sa, ta);
                    }
                    if nb > MIN_DENSITY {
                        let mut sb = sigma[3 * i + 2].max(MIN_GRADIENT);
                        let tb = tau[2 * i + 1].max(MIN_DENSITY);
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
                        if let Some(ref mut z) = zk { z[i] = 0.0; }
                        if let Some(ref mut vr) = vrho { vr[i] = 0.0; }
                        if let Some(ref mut vs) = vsigma { vs[i] = 0.0; }
                        if let Some(ref mut vt) = vtau { vt[i] = 0.0; }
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
                        if let Some(ref mut z) = zk { z[i] = 0.0; }
                        if let Some(ref mut vr) = vrho { vr[2 * i] = 0.0; vr[2 * i + 1] = 0.0; }
                        if let Some(ref mut vs) = vsigma { vs[3 * i] = 0.0; vs[3 * i + 1] = 0.0; vs[3 * i + 2] = 0.0; }
                        if let Some(ref mut vt) = vtau { vt[2 * i] = 0.0; vt[2 * i + 1] = 0.0; }
                        continue;
                    }

                    let mut e_tot = 0.0;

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
                        if let Some(ref mut vr) = vrho { vr[2 * i] = 0.0; }
                        if let Some(ref mut vs) = vsigma { vs[3 * i] = 0.0; }
                        if let Some(ref mut vt) = vtau { vt[2 * i] = 0.0; }
                    }

                    if let Some(ref mut vs) = vsigma {
                        vs[3 * i + 1] = 0.0;
                    }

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
                        if let Some(ref mut vr) = vrho { vr[2 * i + 1] = 0.0; }
                        if let Some(ref mut vs) = vsigma { vs[3 * i + 2] = 0.0; }
                        if let Some(ref mut vt) = vtau { vt[2 * i + 1] = 0.0; }
                    }

                    if let Some(ref mut z) = zk {
                        z[i] = e_tot / n_tot;
                    }
                }
            }
        }
    }
}
