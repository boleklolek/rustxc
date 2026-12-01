//! Strongly Constrained and Appropriately Normed (SCAN) meta-GGA functionals
//! (XC_MGGA_X_SCAN, ID = 263; XC_MGGA_C_SCAN, ID = 267;
//!  XC_MGGA_X_REVSCAN, ID = 581; XC_MGGA_C_REVSCAN, ID = 582)
//!
//! References:
//! - J. Sun, A. Ruzsinszky, and J. P. Perdew, Phys. Rev. Lett. 115, 036402 (2015)
//! - K. K. Saha et al., J. Chem. Theory Comput. 14, 2469 (2018) (revSCAN)

use std::f64::consts::PI;

use crate::autodiff::DualVec;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{K_FACTOR_C, MIN_DENSITY, MIN_GRADIENT, X2S_SPIN_SQ};
use crate::lda::pw92::PARAMS_PW_MOD;
use crate::mgga::common::{
    enforce_fhc_pol, enforce_fhc_unpol, eval_mgga_x_from_fx_xs2_ts, f_zeta_dv, f_zeta_k_dv,
    g_pw92_dv, mphi_dv, pw92_mod_dv, rs_3d_dv,
};
use crate::traits::{Functional, MggaFunctional};
use crate::types::{DerivativeFlags, Family, FunctionalInfo, Kind, Spin};

pub static SCAN_X_INFO: FunctionalInfo = FunctionalInfo {
    id: 263,
    codename: "XC_MGGA_X_SCAN",
    name: "SCAN (meta-GGA exchange)",
    family: Family::Mgga,
    kind: Kind::Exchange,
    flags: DerivativeFlags {
        exc: true,
        vxc: true,
        fxc: false,
        kxc: false,
        lxc: false,
    },
    references: &["J. Sun, A. Ruzsinszky, and J. P. Perdew, Phys. Rev. Lett. 115, 036402 (2015)"],
    doi: &["10.1103/PhysRevLett.115.036402"],
};

pub static SCAN_C_INFO: FunctionalInfo = FunctionalInfo {
    id: 267,
    codename: "XC_MGGA_C_SCAN",
    name: "SCAN (meta-GGA correlation)",
    family: Family::Mgga,
    kind: Kind::Correlation,
    flags: DerivativeFlags {
        exc: true,
        vxc: true,
        fxc: false,
        kxc: false,
        lxc: false,
    },
    references: &["J. Sun, A. Ruzsinszky, and J. P. Perdew, Phys. Rev. Lett. 115, 036402 (2015)"],
    doi: &["10.1103/PhysRevLett.115.036402"],
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ScanVariant {
    Scan,
    RevScan,
}

#[derive(Debug, Clone)]
pub struct ScanExchange {
    spin: Spin,
    variant: ScanVariant,
    c1x: f64,
    c2x: f64,
    dx: f64,
    k1: f64,
}

impl ScanExchange {
    pub fn new(spin: Spin) -> Self {
        Self {
            spin,
            variant: ScanVariant::Scan,
            c1x: 0.667,
            c2x: 0.8,
            dx: 1.24,
            k1: 0.065,
        }
    }

    pub fn new_revscan(spin: Spin) -> Self {
        Self {
            spin,
            variant: ScanVariant::RevScan,
            c1x: 0.607,
            c2x: 0.7,
            dx: 1.37,
            k1: 0.065,
        }
    }

    #[inline(always)]
    fn fx_dv<const N: usize>(&self, xs2: DualVec<N>, ts: DualVec<N>) -> DualVec<N> {
        let p = xs2 * X2S_SPIN_SQ;
        let alpha = (ts - xs2 * 0.125) / K_FACTOR_C;

        let f_alpha = if alpha.val <= 1.0 {
            let left_cutoff = 36.0 / (36.0 + self.c1x);
            if alpha.val >= left_cutoff {
                DualVec::constant(0.0)
            } else {
                (-alpha * self.c1x / (DualVec::constant(1.0) - alpha)).exp()
            }
        } else {
            let right_cutoff = (36.0 + self.c2x) / 36.0;
            if alpha.val <= right_cutoff {
                DualVec::constant(0.0)
            } else {
                (DualVec::constant(self.c2x) / (DualVec::constant(1.0) - alpha)).exp() * (-self.dx)
            }
        };

        let mu_ge = 10.0 / 81.0;
        let b2 = (5913.0_f64 / 405000.0).sqrt();
        let b1 = (511.0 / 13500.0) / (2.0 * b2);
        let b3 = 0.5;
        let b4 = mu_ge * mu_ge / self.k1 - 1606.0 / 18225.0 - b1 * b1;

        let one_minus_a = DualVec::constant(1.0) - alpha;
        let term_exp_b3 = (-one_minus_a * one_minus_a * b3).exp();
        let bracket = p * b1 + one_minus_a * term_exp_b3 * b2;

        let term_exp_b4 = (-p * (b4 / mu_ge)).exp();
        let y = p * mu_ge + p * p * b4 * term_exp_b4 + bracket * bracket;

        let h1x = DualVec::constant(1.0) + y * (self.k1 / (y + self.k1));

        let a1 = 4.9479;
        let gx = if p.val > 1e-24 {
            DualVec::constant(1.0) - (-DualVec::constant(a1) / p.sqrt().sqrt()).exp()
        } else {
            DualVec::constant(1.0)
        };
        let h0x = 1.174;

        (h1x * (DualVec::constant(1.0) - f_alpha) + f_alpha * h0x) * gx
    }
}

impl Functional for ScanExchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        match self.variant {
            ScanVariant::Scan => &SCAN_X_INFO,
            ScanVariant::RevScan => lookup_info_by_id(ids::XC_MGGA_X_REVSCAN)
                .expect("XC_MGGA_X_REVSCAN info exists"),
        }
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for ScanExchange {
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
        zk: Option<&mut [f64]>,
        vrho: Option<&mut [f64]>,
        vsigma: Option<&mut [f64]>,
        vlapl: Option<&mut [f64]>,
        vtau: Option<&mut [f64]>,
    ) {
        if let Some(vl) = vlapl {
            vl[..np * self.spin.channels()].fill(0.0);
        }
        eval_mgga_x_from_fx_xs2_ts(
            self.spin,
            np,
            rho,
            sigma,
            tau,
            zk,
            vrho,
            vsigma,
            vtau,
            |xs2, ts| self.fx_dv(xs2, ts),
        );
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ScanCorrelationVariant {
    Scan,
    RevScan,
}

#[derive(Debug, Clone)]
pub struct ScanCorrelation {
    spin: Spin,
    variant: ScanCorrelationVariant,
    c1c: f64,
    c2c: f64,
    dc: f64,
    b1c: f64,
    b2c: f64,
    b3c: f64,
}

impl ScanCorrelation {
    pub fn new(spin: Spin) -> Self {
        Self {
            spin,
            variant: ScanCorrelationVariant::Scan,
            c1c: 0.64,
            c2c: 1.5,
            dc: 0.7,
            b1c: 0.0285764,
            b2c: 0.0889,
            b3c: 0.125541,
        }
    }

    pub fn new_revscan(spin: Spin) -> Self {
        Self {
            spin,
            variant: ScanCorrelationVariant::RevScan,
            c1c: 1.131,
            c2c: 1.7,
            dc: 1.37,
            b1c: 0.030197,
            b2c: 0.06623,
            b3c: 0.16672,
        }
    }

    /// SCAN correlation energy per particle as a function of the iso-orbital
    /// indicator `alpha` (shared with deorbitalized variants such as SCAN-L).
    #[inline(always)]
    pub(crate) fn eval_point_alpha_dv<const N: usize>(
        &self,
        rtot: DualVec<N>,
        zeta: DualVec<N>,
        stot: DualVec<N>,
        ec_pw: DualVec<N>,
        alpha: DualVec<N>,
    ) -> DualVec<N> {
        let rs = rs_3d_dv(rtot);
        let beta_a = 0.06672455060314922;
        let beta = (rs * 0.1 + 1.0) * (beta_a / (rs * 0.1778 + 1.0));

        let gamma = (1.0 - 2.0_f64.ln()) / (PI * PI);
        let phi = mphi_dv(zeta);
        let phi3 = phi * phi * phi;

        let kf = (rtot * (3.0 * PI * PI)).cbrt();
        let ks2 = kf * (4.0 / PI);
        let t2 = if stot.val > MIN_GRADIENT {
            let denom = phi * rtot * 2.0;
            stot / (denom * denom * ks2)
        } else {
            DualVec::constant(0.0)
        };

        let expm1_arg = -ec_pw / (phi3 * gamma);
        let a_denom = expm1_arg.expm1() * gamma;
        let a = beta / a_denom;

        let one_minus_g = match self.variant {
            ScanCorrelationVariant::Scan => {
                DualVec::constant(1.0) - (a * t2 * 4.0 + 1.0).powf(-0.25)
            }
            ScanCorrelationVariant::RevScan => {
                let t4 = t2 * t2;
                DualVec::constant(1.0)
                    - (a * t2 * 8.0 + 1.0).powf(-0.25) * 0.5
                    - (a * a * t4 * 80.0 + 1.0).powf(-0.125) * 0.5
            }
        };

        let f2 = beta * one_minus_g / (a * gamma);
        let fh = phi3 * gamma * f2.ln_1p();
        let f_pbe = ec_pw + fh;

        let s2 = if stot.val > MIN_GRADIENT {
            let denom = kf * rtot * 2.0;
            stot / (denom * denom)
        } else {
            DualVec::constant(0.0)
        };

        let eclda0 = -DualVec::constant(self.b1c) / (rs.sqrt() * self.b2c + rs * self.b3c + 1.0);
        let chi_infty = 0.12802585262625815;

        let one_minus_g_infty = match self.variant {
            ScanCorrelationVariant::Scan => {
                DualVec::constant(1.0) - (s2 * (4.0 * chi_infty) + 1.0).powf(-0.25)
            }
            ScanCorrelationVariant::RevScan => {
                let s4 = s2 * s2;
                DualVec::constant(1.0)
                    - (s2 * (8.0 * chi_infty) + 1.0).powf(-0.25) * 0.5
                    - (s4 * (80.0 * chi_infty * chi_infty) + 1.0).powf(-0.125) * 0.5
            }
        };

        let h0 = ((-eclda0 / self.b1c).expm1() * one_minus_g_infty).ln_1p() * self.b1c;

        let fz = if zeta.val.abs() < 1e-15 {
            DualVec::constant(0.0)
        } else {
            f_zeta_dv(zeta)
        };
        let gc = (DualVec::constant(1.0) - fz * (2.363 * (2.0_f64.cbrt() - 1.0)))
            * (DualVec::constant(1.0) - zeta.powi(12));

        let e0 = (eclda0 + h0) * gc;

        let f_alpha = if alpha.val <= 1.0 {
            let left_cutoff = 36.0 / (36.0 + self.c1c);
            if alpha.val >= left_cutoff {
                DualVec::constant(0.0)
            } else {
                (-alpha * self.c1c / (DualVec::constant(1.0) - alpha)).exp()
            }
        } else {
            let right_cutoff = (36.0 + self.c2c) / 36.0;
            if alpha.val <= right_cutoff {
                DualVec::constant(0.0)
            } else {
                (DualVec::constant(self.c2c) / (DualVec::constant(1.0) - alpha)).exp() * (-self.dc)
            }
        };

        f_pbe + f_alpha * (e0 - f_pbe)
    }
}

impl Functional for ScanCorrelation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        match self.variant {
            ScanCorrelationVariant::Scan => &SCAN_C_INFO,
            ScanCorrelationVariant::RevScan => lookup_info_by_id(ids::XC_MGGA_C_REVSCAN)
                .expect("XC_MGGA_C_REVSCAN info exists"),
        }
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for ScanCorrelation {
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
        vlapl: Option<&mut [f64]>,
        mut vtau: Option<&mut [f64]>,
    ) {
        if let Some(vl) = vlapl {
            vl[..np * self.spin.channels()].fill(0.0);
        }
        let cf = 0.3 * (3.0 * PI * PI).powf(2.0 / 3.0);

        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    if r <= MIN_DENSITY {
                        if let Some(ref mut z) = zk { z[i] = 0.0; }
                        if let Some(ref mut vr) = vrho { vr[i] = 0.0; }
                        if let Some(ref mut vs) = vsigma { vs[i] = 0.0; }
                        if let Some(ref mut vt) = vtau { vt[i] = 0.0; }
                        continue;
                    }
                    let t = tau[i];
                    let s = enforce_fhc_unpol(r, sigma[i], t);
                    let rv = DualVec::<3>::var(r, 0);
                    let sv = DualVec::<3>::var(s, 1);
                    let tv = DualVec::<3>::var(t, 2);

                    let rs = rs_3d_dv(rv);
                    let ec_pw = g_pw92_dv(rs, &PARAMS_PW_MOD.para);
                    let tau_w = sv / (rv * 8.0);
                    let tau_unif = rv.powf(5.0 / 3.0) * cf;
                    let alpha = (tv - tau_w) / tau_unif;
                    let eps = self.eval_point_alpha_dv(
                        rv,
                        DualVec::constant(0.0),
                        sv,
                        ec_pw,
                        alpha,
                    );
                    let e = rv * eps;

                    if let Some(ref mut z) = zk { z[i] = eps.val; }
                    if let Some(ref mut vr) = vrho { vr[i] = e.der[0]; }
                    if let Some(ref mut vs) = vsigma { vs[i] = e.der[1]; }
                    if let Some(ref mut vt) = vtau { vt[i] = e.der[2]; }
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
                        if let Some(ref mut vt) = vtau {
                            vt[2 * i] = 0.0;
                            vt[2 * i + 1] = 0.0;
                        }
                        continue;
                    }
                    let ta = tau[2 * i];
                    let tb = tau[2 * i + 1];
                    let (saa, sab, sbb) = enforce_fhc_pol(
                        ra,
                        rb,
                        sigma[3 * i],
                        sigma[3 * i + 1],
                        sigma[3 * i + 2],
                        ta,
                        tb,
                    );
                    let stot = saa + 2.0 * sab + sbb;
                    let ttot = ta + tb;

                    let rav = DualVec::<4>::var(ra, 0);
                    let rbv = DualVec::<4>::var(rb, 1);
                    let sv = DualVec::<4>::var(stot, 2);
                    let tv = DualVec::<4>::var(ttot, 3);

                    let rv = rav + rbv;
                    let zeta = (rav - rbv) / rv;
                    let rs = rs_3d_dv(rv);
                    let ec_pw = pw92_mod_dv(rs, zeta);
                    let phi_tau = f_zeta_k_dv(zeta);
                    let tau_w = sv / (rv * 8.0);
                    let tau_unif = rv.powf(5.0 / 3.0) * phi_tau * cf;
                    let alpha = (tv - tau_w) / tau_unif;
                    let eps = self.eval_point_alpha_dv(rv, zeta, sv, ec_pw, alpha);
                    let e = rv * eps;

                    if let Some(ref mut z) = zk { z[i] = eps.val; }
                    if let Some(ref mut vr) = vrho {
                        vr[2 * i] = e.der[0];
                        vr[2 * i + 1] = e.der[1];
                    }
                    if let Some(ref mut vs) = vsigma {
                        let d_s = e.der[2];
                        vs[3 * i] = d_s;
                        vs[3 * i + 1] = 2.0 * d_s;
                        vs[3 * i + 2] = d_s;
                    }
                    if let Some(ref mut vt) = vtau {
                        let d_t = e.der[3];
                        vt[2 * i] = d_t;
                        vt[2 * i + 1] = d_t;
                    }
                }
            }
        }
    }
}
