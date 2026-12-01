//! Tao, Perdew, Staroverov & Scuseria (TPSS) and revised TPSS meta-GGA correlation
//! (XC_MGGA_C_TPSS, ID = 231; XC_MGGA_C_REVTPSS, ID = 241)
//!
//! References:
//! - J. Tao, J. P. Perdew, V. N. Staroverov, and G. E. Scuseria, Phys. Rev. Lett. 91, 146401 (2003)
//! - J. P. Perdew, A. Ruzsinszky, G. I. Csonka, L. A. Constantin, and J. Sun, Phys. Rev. Lett. 103, 026403 (2009)

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{MIN_DENSITY, MIN_GRADIENT};
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TpssCorrelationVariant {
    Tpss,
    RevTpss,
}

impl TpssCorrelationVariant {
    pub fn id(self) -> i32 {
        match self {
            TpssCorrelationVariant::Tpss => ids::XC_MGGA_C_TPSS,
            TpssCorrelationVariant::RevTpss => ids::XC_MGGA_C_REVTPSS,
        }
    }

    pub fn c0_coeffs(self) -> [f64; 4] {
        match self {
            TpssCorrelationVariant::Tpss => [0.53, 0.87, 0.50, 2.26],
            TpssCorrelationVariant::RevTpss => [0.59, 0.9269, 0.6225, 2.1540],
        }
    }
}

#[derive(Debug, Clone)]
pub struct TpssCorrelation {
    spin: Spin,
    variant: TpssCorrelationVariant,
    beta: f64,
    d: f64,
    c0_c: [f64; 4],
}

#[inline(always)]
fn g_pw92_dual(rs: Dual, a: f64, alpha1: f64, b1: f64, b2: f64, b3: f64, b4: f64) -> Dual {
    let rs12 = rs.sqrt();
    let rs32 = rs * rs12;
    let rs2 = rs * rs;
    let q0 = (rs * alpha1 + 1.0) * (-2.0 * a);
    let q1 = (rs12 * b1 + rs * b2 + rs32 * b3 + rs2 * b4) * (2.0 * a);
    let q2 = (Dual::constant(1.0) / q1).ln_1p();
    q0 * q2
}

/// PW92 modified correlation (ID 13) in Dual arithmetic.
/// When `ferro_only` is true, evaluates exact ferromagnetic limit `zeta = ±1` directly.
#[inline(always)]
fn pw92_mod_dual(rs: Dual, zeta: Dual, ferro_only: bool) -> Dual {
    let ec1 = g_pw92_dual(rs, 0.01554535, 0.20548, 14.1189, 6.1977, 3.3662, 0.62517);
    if ferro_only {
        return ec1;
    }
    let ec0 = g_pw92_dual(rs, 0.0310907, 0.21370, 7.5957, 3.5876, 1.6382, 0.49294);
    if zeta.val == 0.0 && zeta.der == 0.0 {
        return ec0;
    }
    let ac = -g_pw92_dual(rs, 0.0168869, 0.11125, 10.357, 3.6231, 0.88026, 0.49671);
    let fz_denom = 2.0_f64.powf(4.0 / 3.0) - 2.0;
    let fz20 = 1.7099209341613656;
    let opz = (zeta + 1.0).powf(4.0 / 3.0);
    let omz = (Dual::constant(1.0) - zeta).powf(4.0 / 3.0);
    let fz = (opz + omz - 2.0) / fz_denom;
    let z4 = zeta.powi(4);
    ec0 + ac * (fz * (Dual::constant(1.0) - z4) / fz20) + (ec1 - ec0) * fz * z4
}

/// Evaluates PBE (for TPSS) or RegTPSS (for revTPSS) correlation energy per particle in Dual.
#[inline(always)]
fn gga_c_dual(rho: Dual, zeta: Dual, sigma: Dual, ferro_only: bool, is_revtpss: bool, beta_a: f64) -> Dual {
    if rho.val <= MIN_DENSITY {
        return Dual::constant(0.0);
    }
    let rs = (Dual::constant(3.0 / (4.0 * PI)) / rho).cbrt();
    let ec_lda = pw92_mod_dual(rs, zeta, ferro_only);

    let phi = if ferro_only {
        Dual::constant(0.5 * 2.0_f64.powf(2.0 / 3.0))
    } else if zeta.val == 0.0 && zeta.der == 0.0 {
        Dual::constant(1.0)
    } else {
        ((zeta + 1.0).powf(2.0 / 3.0) + (Dual::constant(1.0) - zeta).powf(2.0 / 3.0)) * 0.5
    };
    let phi3 = phi * phi * phi;

    let gamma = (1.0 - 2.0_f64.ln()) / (PI * PI);
    let beta = if is_revtpss {
        (rs * 0.1 + 1.0) * (beta_a / (rs * 0.1778 + 1.0))
    } else {
        Dual::constant(beta_a)
    };

    if sigma.val <= MIN_GRADIENT {
        return ec_lda;
    }

    let kf = (rho * (3.0 * PI * PI)).cbrt();
    let ks = (kf * (4.0 / PI)).sqrt();
    let t2 = sigma / (phi * ks * rho * 2.0).powi(2);

    let a_denom = (-ec_lda / (phi3 * gamma)).expm1() * gamma;
    let a = beta / a_denom;

    let at2 = a * t2;
    let f1 = t2 + at2 * t2;
    let f2 = beta * f1 / ((a * f1 + 1.0) * gamma);
    let fh = phi3 * gamma * f2.ln_1p();

    ec_lda + fh
}

impl TpssCorrelation {
    pub fn new(spin: Spin) -> Self {
        Self::new_with_variant(spin, TpssCorrelationVariant::Tpss)
    }

    pub fn new_with_variant(spin: Spin, variant: TpssCorrelationVariant) -> Self {
        Self {
            spin,
            variant,
            beta: 0.06672455060314922,
            d: 2.8,
            c0_c: variant.c0_coeffs(),
        }
    }

    pub fn with_params(spin: Spin, beta: f64, d: f64, c0_c: [f64; 4]) -> Self {
        Self {
            spin,
            variant: TpssCorrelationVariant::Tpss,
            beta,
            d,
            c0_c,
        }
    }

    pub fn new_revtpss(spin: Spin) -> Self {
        Self::new_with_variant(spin, TpssCorrelationVariant::RevTpss)
    }

    #[inline(always)]
    fn is_revtpss(&self) -> bool {
        self.variant == TpssCorrelationVariant::RevTpss
    }

    /// Evaluates unpolarized TPSS/revTPSS correlation per particle.
    #[inline(always)]
    fn eval_unpol_dual(&self, rho: Dual, sigma: Dual, tau: Dual) -> Dual {
        if rho.val <= MIN_DENSITY {
            return Dual::constant(0.0);
        }
        let is_rev = self.is_revtpss();
        let ec_gga = gga_c_dual(rho, Dual::constant(0.0), sigma, false, is_rev, self.beta);
        if tau.val <= MIN_DENSITY {
            return ec_gga;
        }
        let ec_ferro = gga_c_dual(rho * 0.5, Dual::constant(1.0), sigma * 0.25, true, is_rev, self.beta);

        let tau_w = sigma / (rho * 8.0);
        let ratio = tau_w / tau;
        let aux = if ratio.val >= 1.0 {
            Dual::constant(1.0)
        } else {
            ratio
        };
        let aux2 = aux * aux;
        let aux3 = aux2 * aux;

        let c0 = self.c0_c[0];
        let f_max = if ec_ferro.val > ec_gga.val {
            ec_ferro
        } else {
            ec_gga
        };
        let perp = (aux2 * c0 + 1.0) * ec_gga;
        let par = -aux2 * (1.0 + c0) * f_max;
        let f0 = perp + par;
        f0 * (f0 * aux3 * self.d + 1.0)
    }

    /// Evaluates polarized TPSS/revTPSS correlation per particle.
    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    fn eval_pol_dual(
        &self,
        ra: Dual,
        rb: Dual,
        saa: Dual,
        sab: Dual,
        sbb: Dual,
        ta: Dual,
        tb: Dual,
    ) -> Dual {
        let rtot = ra + rb;
        if rtot.val <= MIN_DENSITY {
            return Dual::constant(0.0);
        }
        let stot = saa + sab * 2.0 + sbb;
        let ttot = ta + tb;
        let zeta = (ra - rb) / rtot;
        let is_rev = self.is_revtpss();

        let fully_pol = 1.0 - zeta.val.abs() <= 1e-12;
        let ec_tot = gga_c_dual(rtot, zeta, stot, fully_pol, is_rev, self.beta);
        if ttot.val <= MIN_DENSITY {
            return ec_tot;
        }

        // C0(z, xi^2)
        let cc = self.c0_c;
        let c0 = if fully_pol {
            Dual::constant(cc[0] + cc[1] + cc[2] + cc[3])
        } else {
            let z2 = zeta * zeta;
            let z4 = z2 * z2;
            let z6 = z4 * z2;
            let c00 = Dual::constant(cc[0]) + z2 * cc[1] + z4 * cc[2] + z6 * cc[3];
            let xi2_num = rb * rb * saa - ra * rb * sab * 2.0 + ra * ra * sbb;
            let xi2_den = rtot.powf(14.0 / 3.0) * (3.0 * PI * PI).powf(2.0 / 3.0);
            let xi2 = xi2_num / xi2_den;
            let opz_m43 = (zeta + 1.0).powf(-4.0 / 3.0);
            let omz_m43 = (Dual::constant(1.0) - zeta).powf(-4.0 / 3.0);
            let den = xi2 * (opz_m43 + omz_m43) * 0.5 + 1.0;
            c00 / den.powi(4)
        };

        let tau_w = stot / (rtot * 8.0);
        let ratio = tau_w / ttot;
        let aux = if ratio.val >= 1.0 {
            Dual::constant(1.0)
        } else {
            ratio
        };
        let aux2 = aux * aux;
        let aux3 = aux2 * aux;

        let par_s0 = if ra.val <= MIN_DENSITY {
            ec_tot * (ra / rtot)
        } else {
            let ec_s0 = gga_c_dual(ra, Dual::constant(1.0), saa, true, is_rev, self.beta);
            let m0 = if ec_s0.val > ec_tot.val { ec_s0 } else { ec_tot };
            m0 * (ra / rtot)
        };
        let par_s1 = if rb.val <= MIN_DENSITY {
            ec_tot * (rb / rtot)
        } else {
            let ec_s1 = gga_c_dual(rb, Dual::constant(1.0), sbb, true, is_rev, self.beta);
            let m1 = if ec_s1.val > ec_tot.val { ec_s1 } else { ec_tot };
            m1 * (rb / rtot)
        };

        let perp = (c0 * aux2 + 1.0) * ec_tot;
        let par = -(c0 + 1.0) * aux2 * (par_s0 + par_s1);
        let f0 = perp + par;
        f0 * (f0 * aux3 * self.d + 1.0)
    }
}

impl Functional for TpssCorrelation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.variant.id()).expect("TPSS correlation functional info")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for TpssCorrelation {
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
        let need_v = vrho.is_some() || vsigma.is_some() || vtau.is_some();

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
                        if let Some(v) = vrho.as_deref_mut() { v[i] = 0.0; }
                        if let Some(v) = vsigma.as_deref_mut() { v[i] = 0.0; }
                        if let Some(v) = vtau.as_deref_mut() { v[i] = 0.0; }
                        continue;
                    }
                    let s = sigma[i].min(8.0 * r * t);
                    let e0 = self.eval_unpol_dual(Dual::constant(r), Dual::constant(s), Dual::constant(t)).val;
                    if let Some(z) = zk.as_deref_mut() { z[i] = e0; }
                    if need_v {
                        if let Some(v) = vrho.as_deref_mut() {
                            let de_dr = self.eval_unpol_dual(Dual::var(r), Dual::constant(s), Dual::constant(t)).der;
                            v[i] = e0 + r * de_dr;
                        }
                        if let Some(v) = vsigma.as_deref_mut() {
                            let de_ds = self.eval_unpol_dual(Dual::constant(r), Dual::var(s), Dual::constant(t)).der;
                            v[i] = r * de_ds;
                        }
                        if let Some(v) = vtau.as_deref_mut() {
                            let de_dt = self.eval_unpol_dual(Dual::constant(r), Dual::constant(s), Dual::var(t)).der;
                            v[i] = r * de_dt;
                        }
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
                        if let Some(v) = vrho.as_deref_mut() { v[2 * i] = 0.0; v[2 * i + 1] = 0.0; }
                        if let Some(v) = vsigma.as_deref_mut() { v[3 * i..3 * i + 3].fill(0.0); }
                        if let Some(v) = vtau.as_deref_mut() { v[2 * i] = 0.0; v[2 * i + 1] = 0.0; }
                        continue;
                    }
                    let saa = sigma[3 * i].min(8.0 * ra * ta);
                    let sbb = sigma[3 * i + 2].min(8.0 * rb * tb);
                    let s_ave = 0.5 * (saa + sbb);
                    let sab = sigma[3 * i + 1].clamp(-s_ave, s_ave);

                    let base = [ra, rb, saa, sab, sbb, ta, tb];
                    let ev = |k: Option<usize>| {
                        let d = |j: usize| Dual::new(base[j], if Some(j) == k { 1.0 } else { 0.0 });
                        self.eval_pol_dual(d(0), d(1), d(2), d(3), d(4), d(5), d(6))
                    };
                    let e0 = ev(None).val;
                    if let Some(z) = zk.as_deref_mut() { z[i] = e0; }
                    if need_v {
                        if let Some(v) = vrho.as_deref_mut() {
                            v[2 * i] = e0 + rtot * ev(Some(0)).der;
                            v[2 * i + 1] = e0 + rtot * ev(Some(1)).der;
                        }
                        if let Some(v) = vsigma.as_deref_mut() {
                            v[3 * i] = rtot * ev(Some(2)).der;
                            v[3 * i + 1] = rtot * ev(Some(3)).der;
                            v[3 * i + 2] = rtot * ev(Some(4)).der;
                        }
                        if let Some(v) = vtau.as_deref_mut() {
                            v[2 * i] = rtot * ev(Some(5)).der;
                            v[2 * i + 1] = rtot * ev(Some(6)).der;
                        }
                    }
                }
            }
        }
    }
}
