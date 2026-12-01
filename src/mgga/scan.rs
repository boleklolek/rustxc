//! Strongly Constrained and Appropriately Normed (SCAN) meta-GGA functionals
//! (XC_MGGA_X_SCAN, ID = 263; XC_MGGA_C_SCAN, ID = 267;
//!  XC_MGGA_X_REVSCAN, ID = 581; XC_MGGA_C_REVSCAN, ID = 582)
//!
//! References:
//! - J. Sun, A. Ruzsinszky, and J. P. Perdew, Phys. Rev. Lett. 115, 036402 (2015)
//! - K. K. Saha et al., J. Chem. Theory Comput. 14, 2469 (2018) (revSCAN)

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{CX_SLATER, MIN_DENSITY, MIN_GRADIENT, ONE_THIRD};
use crate::lda::Pw92Correlation;
use crate::traits::{Functional, LdaFunctional, MggaFunctional};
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
    fn eval_channel_energy_dual(&self, rho: Dual, sigma: Dual, tau: Dual) -> Dual {
        if rho.val <= MIN_DENSITY {
            return Dual::constant(0.0);
        }

        // Enforce Fermi hole curvature: sigma <= 8 * rho * tau
        let max_sigma = (rho * tau).val * 8.0;
        let sigma = if sigma.val > max_sigma {
            Dual::new(max_sigma, sigma.der)
        } else {
            sigma
        };

        let cbrt_rho = rho.cbrt();
        let eps_x0 = Dual::constant(-CX_SLATER * 2.0_f64.powf(ONE_THIRD)) * cbrt_rho;

        let kf = (rho * Dual::constant(6.0 * PI * PI)).cbrt();
        let s = if sigma.val > MIN_GRADIENT {
            sigma.sqrt() / (kf * rho * 2.0)
        } else {
            Dual::constant(0.0)
        };
        let p = s * s;

        let tau_w = sigma / (rho * 8.0);
        let cf = 0.3 * (3.0 * PI * PI).powf(2.0 / 3.0);
        let tau_unif = (rho * 2.0).powf(5.0 / 3.0) * (0.5 * cf);
        let alpha = (tau - tau_w) / tau_unif;

        let f_alpha = if alpha.val <= 1.0 {
            let left_cutoff = 36.0 / (36.0 + self.c1x);
            if alpha.val >= left_cutoff {
                Dual::constant(0.0)
            } else {
                (-alpha * self.c1x / (Dual::constant(1.0) - alpha)).exp()
            }
        } else {
            let right_cutoff = (36.0 + self.c2x) / 36.0;
            if alpha.val <= right_cutoff {
                Dual::constant(0.0)
            } else {
                (Dual::constant(self.c2x) / (Dual::constant(1.0) - alpha)).exp() * (-self.dx)
            }
        };

        let mu_ge = 10.0 / 81.0;
        let b2 = (5913.0_f64 / 405000.0).sqrt();
        let b1 = (511.0 / 13500.0) / (2.0 * b2);
        let b3 = 0.5;
        let b4 = mu_ge * mu_ge / self.k1 - 1606.0 / 18225.0 - b1 * b1;

        let one_minus_a = Dual::constant(1.0) - alpha;
        let term_exp_b3 = (-one_minus_a * one_minus_a * b3).exp();
        let bracket = p * b1 + one_minus_a * term_exp_b3 * b2;

        let term_exp_b4 = (-p * (b4 / mu_ge)).exp();
        let y = p * mu_ge + p * p * b4 * term_exp_b4 + bracket * bracket;

        let h1x = Dual::constant(1.0) + y * (self.k1 / (y + self.k1));

        let a1 = 4.9479;
        let gx = if s.val > 1e-12 {
            Dual::constant(1.0) - (-Dual::constant(a1) / s.sqrt()).exp()
        } else {
            Dual::constant(1.0)
        };
        let h0x = 1.174;

        let fx = (h1x * (Dual::constant(1.0) - f_alpha) + f_alpha * h0x) * gx;

        rho * eps_x0 * fx
    }

    #[inline(always)]
    fn eval_channel_energy(&self, rho: f64, sigma: f64, tau: f64) -> f64 {
        self.eval_channel_energy_dual(
            Dual::constant(rho),
            Dual::constant(sigma),
            Dual::constant(tau),
        )
        .val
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
        _lapl: Option<&[f64]>,
        tau: &[f64],
        zk: &mut [f64],
    ) {
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    if r > MIN_DENSITY {
                        let e_chan = self.eval_channel_energy(0.5 * r, 0.25 * sigma[i], 0.5 * tau[i]);
                        zk[i] = (2.0 * e_chan) / r;
                    } else {
                        zk[i] = 0.0;
                    }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let rtot = ra + rb;
                    if rtot > MIN_DENSITY {
                        let ea = self.eval_channel_energy(ra, sigma[3 * i], tau[2 * i]);
                        let eb = self.eval_channel_energy(rb, sigma[3 * i + 2], tau[2 * i + 1]);
                        zk[i] = (ea + eb) / rtot;
                    } else {
                        zk[i] = 0.0;
                    }
                }
            }
        }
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
        _vlapl: Option<&mut [f64]>,
        mut vtau: Option<&mut [f64]>,
    ) {
        if let Some(ref mut z) = zk {
            self.eval_exc(np, rho, sigma, lapl, tau, z);
        }

        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    let t = tau[i];
                    let s = sigma[i].min(8.0 * r * t);

                    if r <= MIN_DENSITY {
                        if let Some(ref mut vr) = vrho { vr[i] = 0.0; }
                        if let Some(ref mut vs) = vsigma { vs[i] = 0.0; }
                        if let Some(ref mut vt) = vtau { vt[i] = 0.0; }
                        continue;
                    }

                    let rs = 0.5 * r;
                    let ss = 0.25 * s;
                    let ts = 0.5 * t;

                    if let Some(ref mut vr) = vrho {
                        let de_drs = self.eval_channel_energy_dual(Dual::var(rs), Dual::constant(ss), Dual::constant(ts)).der;
                        vr[i] = de_drs;
                    }

                    if let Some(ref mut vs) = vsigma {
                        let de_dss = self.eval_channel_energy_dual(Dual::constant(rs), Dual::var(ss), Dual::constant(ts)).der;
                        vs[i] = 0.5 * de_dss;
                    }

                    if let Some(ref mut vt) = vtau {
                        let de_dts = self.eval_channel_energy_dual(Dual::constant(rs), Dual::constant(ss), Dual::var(ts)).der;
                        vt[i] = de_dts;
                    }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let saa = sigma[3 * i];
                    let sbb = sigma[3 * i + 2];
                    let ta = tau[2 * i];
                    let tb = tau[2 * i + 1];
                    let rtot = ra + rb;

                    if rtot <= MIN_DENSITY {
                        if let Some(ref mut vr) = vrho { vr[2 * i] = 0.0; vr[2 * i + 1] = 0.0; }
                        if let Some(ref mut vs) = vsigma { vs[3 * i] = 0.0; vs[3 * i + 1] = 0.0; vs[3 * i + 2] = 0.0; }
                        if let Some(ref mut vt) = vtau { vt[2 * i] = 0.0; vt[2 * i + 1] = 0.0; }
                        continue;
                    }

                    if let Some(ref mut vr) = vrho {
                        vr[2 * i] = self.eval_channel_energy_dual(Dual::var(ra), Dual::constant(saa), Dual::constant(ta)).der;
                        vr[2 * i + 1] = self.eval_channel_energy_dual(Dual::var(rb), Dual::constant(sbb), Dual::constant(tb)).der;
                    }

                    if let Some(ref mut vs) = vsigma {
                        vs[3 * i] = self.eval_channel_energy_dual(Dual::constant(ra), Dual::var(saa), Dual::constant(ta)).der;
                        vs[3 * i + 1] = 0.0;
                        vs[3 * i + 2] = self.eval_channel_energy_dual(Dual::constant(rb), Dual::var(sbb), Dual::constant(tb)).der;
                    }

                    if let Some(ref mut vt) = vtau {
                        vt[2 * i] = self.eval_channel_energy_dual(Dual::constant(ra), Dual::constant(saa), Dual::var(ta)).der;
                        vt[2 * i + 1] = self.eval_channel_energy_dual(Dual::constant(rb), Dual::constant(sbb), Dual::var(tb)).der;
                    }
                }
            }
        }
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
    pw92: Pw92Correlation,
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
            pw92: Pw92Correlation::new_mod(spin),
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
            pw92: Pw92Correlation::new_mod(spin),
        }
    }

    #[inline(always)]
    fn eval_point_dual(
        &self,
        rtot: Dual,
        zeta: Dual,
        stot: Dual,
        ec_pw: Dual,
        tau_w: Dual,
        ttot: Dual,
        phi_tau: Dual,
    ) -> Dual {
        if rtot.val <= MIN_DENSITY {
            return Dual::constant(0.0);
        }
        let cf = 0.3 * (3.0 * PI * PI).powf(2.0 / 3.0);
        let tau_unif = rtot.powf(5.0 / 3.0) * phi_tau * cf;
        let alpha = (ttot - tau_w) / tau_unif;
        self.eval_point_alpha_dual(rtot, zeta, stot, ec_pw, alpha)
    }

    /// SCAN correlation energy per particle as a function of the iso-orbital
    /// indicator `alpha` (shared with deorbitalized variants such as SCAN-L).
    #[inline(always)]
    pub(crate) fn eval_point_alpha_dual(
        &self,
        rtot: Dual,
        zeta: Dual,
        stot: Dual,
        ec_pw: Dual,
        alpha: Dual,
    ) -> Dual {
        if rtot.val <= MIN_DENSITY {
            return Dual::constant(0.0);
        }

        let rs = (Dual::constant(3.0 / (4.0 * PI)) / rtot).cbrt();
        let beta_a = 0.06672455060314922;
        let beta_b = 0.1;
        let beta_c = 0.1778;
        let beta = (rs * beta_b + 1.0) * (beta_a / (rs * beta_c + 1.0));

        let gamma = (1.0 - 2.0_f64.ln()) / (PI * PI);
        let phi = ((zeta + 1.0).powf(2.0 / 3.0) + (Dual::constant(1.0) - zeta).powf(2.0 / 3.0)) * 0.5;
        let phi3 = phi * phi * phi;

        let kf = (rtot * (3.0 * PI * PI)).cbrt();
        let ks = (kf * (4.0 / PI)).sqrt();
        let t = if stot.val > MIN_GRADIENT {
            stot.sqrt() / (phi * ks * rtot * 2.0)
        } else {
            Dual::constant(0.0)
        };

        let expm1_arg = -ec_pw / (phi3 * gamma);
        let a_denom = expm1_arg.expm1() * gamma;
        let a = beta / a_denom;

        let t2 = t * t;
        let one_minus_g = match self.variant {
            ScanCorrelationVariant::Scan => {
                Dual::constant(1.0) - (a * t2 * 4.0 + 1.0).powf(-0.25)
            }
            ScanCorrelationVariant::RevScan => {
                let t4 = t2 * t2;
                Dual::constant(1.0)
                    - (a * t2 * 8.0 + 1.0).powf(-0.25) * 0.5
                    - (a * a * t4 * 80.0 + 1.0).powf(-0.125) * 0.5
            }
        };

        let f2 = beta * one_minus_g / (a * gamma);
        let fh = phi3 * gamma * f2.ln_1p();
        let f_pbe = ec_pw + fh;

        // e0
        let s = if stot.val > MIN_GRADIENT {
            stot.sqrt() / (kf * rtot * 2.0)
        } else {
            Dual::constant(0.0)
        };
        let s2 = s * s;

        let eclda0 = -Dual::constant(self.b1c) / (rs.sqrt() * self.b2c + rs * self.b3c + 1.0);
        let chi_infty = 0.12802585262625815;

        let one_minus_g_infty = match self.variant {
            ScanCorrelationVariant::Scan => {
                Dual::constant(1.0) - (s2 * (4.0 * chi_infty) + 1.0).powf(-0.25)
            }
            ScanCorrelationVariant::RevScan => {
                let s4 = s2 * s2;
                Dual::constant(1.0)
                    - (s2 * (8.0 * chi_infty) + 1.0).powf(-0.25) * 0.5
                    - (s4 * (80.0 * chi_infty * chi_infty) + 1.0).powf(-0.125) * 0.5
            }
        };

        let h0 = ((-eclda0 / self.b1c).expm1() * one_minus_g_infty).ln_1p() * self.b1c;

        let fz = if zeta.val.abs() < 1e-15 {
            Dual::constant(0.0)
        } else {
            ((zeta + 1.0).powf(4.0 / 3.0) + (Dual::constant(1.0) - zeta).powf(4.0 / 3.0) - 2.0)
                / (2.0_f64.powf(4.0 / 3.0) - 2.0)
        };
        let gc = (Dual::constant(1.0) - fz * (2.363 * (2.0_f64.cbrt() - 1.0)))
            * (Dual::constant(1.0) - zeta.powi(12));

        let e0 = (eclda0 + h0) * gc;

        let f_alpha = if alpha.val <= 1.0 {
            let left_cutoff = 36.0 / (36.0 + self.c1c);
            if alpha.val >= left_cutoff {
                Dual::constant(0.0)
            } else {
                (-alpha * self.c1c / (Dual::constant(1.0) - alpha)).exp()
            }
        } else {
            let right_cutoff = (36.0 + self.c2c) / 36.0;
            if alpha.val <= right_cutoff {
                Dual::constant(0.0)
            } else {
                (Dual::constant(self.c2c) / (Dual::constant(1.0) - alpha)).exp() * (-self.dc)
            }
        };

        f_pbe + f_alpha * (e0 - f_pbe)
    }

    #[inline(always)]
    fn eval_point(
        &self,
        rtot: f64,
        zeta: f64,
        stot: f64,
        ec_pw: f64,
        tau_w: f64,
        ttot: f64,
        phi_tau: f64,
    ) -> f64 {
        self.eval_point_dual(
            Dual::constant(rtot),
            Dual::constant(zeta),
            Dual::constant(stot),
            Dual::constant(ec_pw),
            Dual::constant(tau_w),
            Dual::constant(ttot),
            Dual::constant(phi_tau),
        )
        .val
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
        _lapl: Option<&[f64]>,
        tau: &[f64],
        zk: &mut [f64],
    ) {
        const CHUNK: usize = 256;
        let mut ec_lda = [0.0; CHUNK];
        let nch = self.spin.channels();

        let mut offset = 0;
        while offset < np {
            let len = (np - offset).min(CHUNK);
            let r_chunk = &rho[offset * nch..(offset + len) * nch];
            self.pw92.eval_exc(len, r_chunk, &mut ec_lda[..len]);

            match self.spin {
                Spin::Unpolarized => {
                    for (i, &elda) in ec_lda[..len].iter().enumerate() {
                        let gi = offset + i;
                        let r = rho[gi];
                        if r > MIN_DENSITY {
                            let t = tau[gi];
                            let s = sigma[gi].min(8.0 * r * t);
                            let tau_w = s / (8.0 * r);
                            zk[gi] = self.eval_point(r, 0.0, s, elda, tau_w, t, 1.0);
                        } else {
                            zk[gi] = 0.0;
                        }
                    }
                }
                Spin::Polarized => {
                    for (i, &elda) in ec_lda[..len].iter().enumerate() {
                        let gi = offset + i;
                        let ra = rho[2 * gi];
                        let rb = rho[2 * gi + 1];
                        let rtot = ra + rb;
                        if rtot > MIN_DENSITY {
                            let ta = tau[2 * gi];
                            let tb = tau[2 * gi + 1];
                            let saa = sigma[3 * gi].min(8.0 * ra * ta);
                            let sbb = sigma[3 * gi + 2].min(8.0 * rb * tb);
                            let s_ave = 0.5 * (saa + sbb);
                            let sab = sigma[3 * gi + 1].clamp(-s_ave, s_ave);
                            let stot = saa + 2.0 * sab + sbb;
                            let ttot = ta + tb;

                            let zeta = (ra - rb) / rtot;
                            let phi_tau = 0.5 * ((1.0 + zeta).powf(5.0 / 3.0) + (1.0 - zeta).powf(5.0 / 3.0));
                            let tau_w = stot / (8.0 * rtot);

                            zk[gi] = self.eval_point(rtot, zeta, stot, elda, tau_w, ttot, phi_tau);
                        } else {
                            zk[gi] = 0.0;
                        }
                    }
                }
            }
            offset += len;
        }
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
        _vlapl: Option<&mut [f64]>,
        mut vtau: Option<&mut [f64]>,
    ) {
        if let Some(ref mut z) = zk {
            self.eval_exc(np, rho, sigma, lapl, tau, z);
        }

        const CHUNK: usize = 256;
        let mut ec_lda = [0.0; CHUNK];
        let mut vlda = [0.0; 2 * CHUNK];
        let nch = self.spin.channels();

        let mut offset = 0;
        while offset < np {
            let len = (np - offset).min(CHUNK);
            let r_chunk = &rho[offset * nch..(offset + len) * nch];
            self.pw92.eval_exc_vxc(
                len,
                r_chunk,
                Some(&mut ec_lda[..len]),
                Some(&mut vlda[..len * nch]),
            );

            match self.spin {
                Spin::Unpolarized => {
                    for i in 0..len {
                        let gi = offset + i;
                        let r = rho[gi];
                        let t = tau[gi];
                        let s = sigma[gi].min(8.0 * r * t);

                        if r <= MIN_DENSITY {
                            if let Some(ref mut vr) = vrho { vr[gi] = 0.0; }
                            if let Some(ref mut vs) = vsigma { vs[gi] = 0.0; }
                            if let Some(ref mut vt) = vtau { vt[gi] = 0.0; }
                            continue;
                        }

                        let elda = ec_lda[i];
                        let v_lda = vlda[i];
                        let d_elda_dr = (v_lda - elda) / r;
                        let tau_w = s / (8.0 * r);
                        let eps = self.eval_point(r, 0.0, s, elda, tau_w, t, 1.0);

                        if let Some(ref mut vr) = vrho {
                            let d_tauw_dr = -s / (8.0 * r * r);
                            let de_dr = self.eval_point_dual(
                                Dual::var(r),
                                Dual::constant(0.0),
                                Dual::constant(s),
                                Dual::new(elda, d_elda_dr),
                                Dual::new(tau_w, d_tauw_dr),
                                Dual::constant(t),
                                Dual::constant(1.0),
                            ).der;
                            vr[gi] = eps + r * de_dr;
                        }

                        if let Some(ref mut vs) = vsigma {
                            let d_tauw_ds = 1.0 / (8.0 * r);
                            let de_ds = self.eval_point_dual(
                                Dual::constant(r),
                                Dual::constant(0.0),
                                Dual::var(s),
                                Dual::constant(elda),
                                Dual::new(tau_w, d_tauw_ds),
                                Dual::constant(t),
                                Dual::constant(1.0),
                            ).der;
                            vs[gi] = r * de_ds;
                        }

                        if let Some(ref mut vt) = vtau {
                            let de_dt = self.eval_point_dual(
                                Dual::constant(r),
                                Dual::constant(0.0),
                                Dual::constant(s),
                                Dual::constant(elda),
                                Dual::constant(tau_w),
                                Dual::var(t),
                                Dual::constant(1.0),
                            ).der;
                            vt[gi] = r * de_dt;
                        }
                    }
                }
                Spin::Polarized => {
                    for i in 0..len {
                        let gi = offset + i;
                        let ra = rho[2 * gi];
                        let rb = rho[2 * gi + 1];
                        let ta = tau[2 * gi];
                        let tb = tau[2 * gi + 1];
                        let saa = sigma[3 * gi].min(8.0 * ra * ta);
                        let sbb = sigma[3 * gi + 2].min(8.0 * rb * tb);
                        let s_ave = 0.5 * (saa + sbb);
                        let sab = sigma[3 * gi + 1].clamp(-s_ave, s_ave);
                        let rtot = ra + rb;

                        if rtot <= MIN_DENSITY {
                            if let Some(ref mut vr) = vrho { vr[2 * gi] = 0.0; vr[2 * gi + 1] = 0.0; }
                            if let Some(ref mut vs) = vsigma { vs[3 * gi] = 0.0; vs[3 * gi + 1] = 0.0; vs[3 * gi + 2] = 0.0; }
                            if let Some(ref mut vt) = vtau { vt[2 * gi] = 0.0; vt[2 * gi + 1] = 0.0; }
                            continue;
                        }

                        let stot = saa + 2.0 * sab + sbb;
                        let ttot = ta + tb;
                        let zeta = (ra - rb) / rtot;
                        let tau_w = stot / (8.0 * rtot);
                        let phi_tau = 0.5 * ((1.0 + zeta).powf(5.0 / 3.0) + (1.0 - zeta).powf(5.0 / 3.0));

                        let elda = ec_lda[i];
                        let vlda_a = vlda[2 * i];
                        let vlda_b = vlda[2 * i + 1];

                        let eps = self.eval_point(rtot, zeta, stot, elda, tau_w, ttot, phi_tau);

                        if let Some(ref mut vr) = vrho {
                            let d_zeta_dra = (1.0 - zeta) / rtot;
                            let d_elda_dra = (vlda_a - elda) / rtot;
                            let d_tauw_dra = -stot / (8.0 * rtot * rtot);
                            let d_phi_dra = 0.5 * (5.0 / 3.0) * ((1.0 + zeta).powf(2.0 / 3.0) - (1.0 - zeta).powf(2.0 / 3.0)) * d_zeta_dra;

                            let de_dra = self.eval_point_dual(
                                Dual::var(rtot),
                                Dual::new(zeta, d_zeta_dra),
                                Dual::constant(stot),
                                Dual::new(elda, d_elda_dra),
                                Dual::new(tau_w, d_tauw_dra),
                                Dual::constant(ttot),
                                Dual::new(phi_tau, d_phi_dra),
                            ).der;
                            vr[2 * gi] = eps + rtot * de_dra;

                            let d_zeta_drb = (-1.0 - zeta) / rtot;
                            let d_elda_drb = (vlda_b - elda) / rtot;
                            let d_tauw_drb = -stot / (8.0 * rtot * rtot);
                            let d_phi_drb = 0.5 * (5.0 / 3.0) * ((1.0 + zeta).powf(2.0 / 3.0) - (1.0 - zeta).powf(2.0 / 3.0)) * d_zeta_drb;

                            let de_drb = self.eval_point_dual(
                                Dual::var(rtot),
                                Dual::new(zeta, d_zeta_drb),
                                Dual::constant(stot),
                                Dual::new(elda, d_elda_drb),
                                Dual::new(tau_w, d_tauw_drb),
                                Dual::constant(ttot),
                                Dual::new(phi_tau, d_phi_drb),
                            ).der;
                            vr[2 * gi + 1] = eps + rtot * de_drb;
                        }

                        if let Some(ref mut vs) = vsigma {
                            let d_tauw_ds = 1.0 / (8.0 * rtot);
                            let de_ds = self.eval_point_dual(
                                Dual::constant(rtot),
                                Dual::constant(zeta),
                                Dual::var(stot),
                                Dual::constant(elda),
                                Dual::new(tau_w, d_tauw_ds),
                                Dual::constant(ttot),
                                Dual::constant(phi_tau),
                            ).der;
                            let val_vs = rtot * de_ds;
                            vs[3 * gi] = val_vs;
                            vs[3 * gi + 1] = 2.0 * val_vs;
                            vs[3 * gi + 2] = val_vs;
                        }

                        if let Some(ref mut vt) = vtau {
                            let de_dt = self.eval_point_dual(
                                Dual::constant(rtot),
                                Dual::constant(zeta),
                                Dual::constant(stot),
                                Dual::constant(elda),
                                Dual::constant(tau_w),
                                Dual::var(ttot),
                                Dual::constant(phi_tau),
                            ).der;
                            let val_vt = rtot * de_dt;
                            vt[2 * gi] = val_vt;
                            vt[2 * gi + 1] = val_vt;
                        }
                    }
                }
            }
            offset += len;
        }
    }
}
