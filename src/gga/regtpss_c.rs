//! Tao, Perdew, Staroverov & Scuseria regularized GGA correlation functional (XC_GGA_C_REGTPSS, ID = 83)
//!
//! References:
//! - J. P. Perdew et al., Phys. Rev. Lett. 100, 136406 (2008)
//! - J. P. Perdew et al., Phys. Rev. Lett. 103, 026403 (2009)

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::lookup_info_by_id;
use crate::constants::{MIN_DENSITY, MIN_GRADIENT};
use crate::lda::Pw92Correlation;
use crate::traits::{Functional, GgaFunctional, LdaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[derive(Debug, Clone)]
pub struct RegtpssCorrelation {
    spin: Spin,
    beta_a: f64,
    beta_b: f64,
    beta_c: f64,
    gamma: f64,
    pw92: Pw92Correlation,
}

impl RegtpssCorrelation {
    pub fn new(spin: Spin) -> Self {
        let gamma = (1.0 - 2.0_f64.ln()) / (PI * PI);
        Self {
            spin,
            beta_a: 0.06672455060314922,
            beta_b: 0.1,
            beta_c: 0.1778,
            gamma,
            pw92: Pw92Correlation::new_mod(spin),
        }
    }

    #[inline(always)]
    pub fn eval_point_scalar(&self, rho: f64, zeta: f64, sigma: f64, ec_lda: f64) -> f64 {
        if rho <= MIN_DENSITY {
            return 0.0;
        }

        let rs = (3.0 / (4.0 * PI * rho)).cbrt();
        let beta = self.beta_a * (1.0 + self.beta_b * rs) / (1.0 + self.beta_c * rs);

        let z = zeta.clamp(-1.0 + 1e-12, 1.0 - 1e-12);
        let phi = 0.5 * ((1.0 + z).powf(2.0 / 3.0) + (1.0 - z).powf(2.0 / 3.0));
        let phi3 = phi * phi * phi;

        let kf = (3.0 * PI * PI * rho).cbrt();
        let ks = (4.0 * kf / PI).sqrt();
        let grad_rho = sigma.max(MIN_GRADIENT).sqrt();
        let t = grad_rho / (2.0 * phi * ks * rho);
        let t2 = t * t;
        let t4 = t2 * t2;

        let exp_term = (-ec_lda / (self.gamma * phi3)).exp();
        let a = (beta / self.gamma) / (exp_term - 1.0).max(1e-15);

        let num = 1.0 + a * t2;
        let den = 1.0 + a * t2 + a * a * t4;
        let h = self.gamma * phi3 * (1.0 + (beta / self.gamma) * t2 * (num / den)).ln();

        ec_lda + h
    }

    #[inline(always)]
    fn eval_point_dual(&self, rho: Dual, zeta: Dual, sigma: Dual, ec_lda: Dual) -> Dual {
        if rho.val <= MIN_DENSITY {
            return Dual::constant(0.0);
        }

        let rs = (Dual::constant(3.0 / (4.0 * PI)) / rho).cbrt();
        let beta = (rs * self.beta_b + 1.0) * self.beta_a / (rs * self.beta_c + 1.0);

        let z = zeta;
        let phi = ((z + 1.0).powf(2.0 / 3.0) + (z * (-1.0) + 1.0).powf(2.0 / 3.0)) * 0.5;
        let phi3 = phi * phi * phi;

        let kf = (rho * (3.0 * PI * PI)).cbrt();
        let ks = (kf * (4.0 / PI)).sqrt();
        let grad_rho = sigma.sqrt();
        let t = grad_rho / (phi * ks * rho * 2.0);
        let t2 = t * t;
        let t4 = t2 * t2;

        let exp_term = (ec_lda * (-1.0) / (phi3 * self.gamma)).exp();
        let a = (beta / self.gamma) / (exp_term - 1.0);

        let num = t2 * a + 1.0;
        let den = t4 * (a * a) + t2 * a + 1.0;
        let h = phi3 * self.gamma * ((t2 * (beta / self.gamma) * (num / den) + 1.0).ln());

        ec_lda + h
    }
}

impl Functional for RegtpssCorrelation {
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(83).expect("regTPSS correlation info")
    }

    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for RegtpssCorrelation {
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]) {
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
                        if r <= MIN_DENSITY {
                            zk[gi] = 0.0;
                            continue;
                        }
                        zk[gi] = self.eval_point_scalar(r, 0.0, sigma[gi], elda);
                    }
                }
                Spin::Polarized => {
                    for (i, &elda) in ec_lda[..len].iter().enumerate() {
                        let gi = offset + i;
                        let ra = rho[2 * gi];
                        let rb = rho[2 * gi + 1];
                        let rtot = ra + rb;
                        if rtot <= MIN_DENSITY {
                            zk[gi] = 0.0;
                            continue;
                        }
                        let zeta = (ra - rb) / rtot;
                        let stot = sigma[3 * gi] + 2.0 * sigma[3 * gi + 1] + sigma[3 * gi + 2];
                        zk[gi] = self.eval_point_scalar(rtot, zeta, stot, elda);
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
        mut zk: Option<&mut [f64]>,
        mut vrho: Option<&mut [f64]>,
        mut vsigma: Option<&mut [f64]>,
    ) {
        const CHUNK: usize = 256;
        let mut ec_lda = [0.0; CHUNK];
        let mut vrho_lda = [0.0; 2 * CHUNK];
        let nch = self.spin.channels();

        let mut offset = 0;
        while offset < np {
            let len = (np - offset).min(CHUNK);
            let r_chunk = &rho[offset * nch..(offset + len) * nch];
            self.pw92.eval_exc_vxc(
                len,
                r_chunk,
                Some(&mut ec_lda[..len]),
                Some(&mut vrho_lda[..len * nch]),
            );

            match self.spin {
                Spin::Unpolarized => {
                    for i in 0..len {
                        let gi = offset + i;
                        let r = rho[gi];
                        if r <= MIN_DENSITY {
                            if let Some(ref mut z) = zk { z[gi] = 0.0; }
                            if let Some(ref mut vr) = vrho { vr[gi] = 0.0; }
                            if let Some(ref mut vs) = vsigma { vs[gi] = 0.0; }
                            continue;
                        }
                        let s = sigma[gi].max(MIN_GRADIENT);
                        let elda = ec_lda[i];
                        let vlda = vrho_lda[i];

                        let eps = self.eval_point_scalar(r, 0.0, s, elda);
                        if let Some(ref mut z) = zk {
                            z[gi] = eps;
                        }

                        if let Some(ref mut vr) = vrho {
                            let d_elda_dr = (vlda - elda) / r;
                            let de_dr = self.eval_point_dual(
                                Dual::var(r),
                                Dual::constant(0.0),
                                Dual::constant(s),
                                Dual::new(elda, d_elda_dr),
                            ).der;
                            vr[gi] = eps + r * de_dr;
                        }

                        if let Some(ref mut vs) = vsigma {
                            let de_ds = self.eval_point_dual(
                                Dual::constant(r),
                                Dual::constant(0.0),
                                Dual::var(s),
                                Dual::constant(elda),
                            ).der;
                            vs[gi] = r * de_ds;
                        }
                    }
                }
                Spin::Polarized => {
                    for i in 0..len {
                        let gi = offset + i;
                        let ra = rho[2 * gi];
                        let rb = rho[2 * gi + 1];
                        let rtot = ra + rb;
                        if rtot <= MIN_DENSITY {
                            if let Some(ref mut z) = zk { z[gi] = 0.0; }
                            if let Some(ref mut vr) = vrho { vr[2 * gi] = 0.0; vr[2 * gi + 1] = 0.0; }
                            if let Some(ref mut vs) = vsigma { vs[3 * gi] = 0.0; vs[3 * gi + 1] = 0.0; vs[3 * gi + 2] = 0.0; }
                            continue;
                        }

                        let zeta = (ra - rb) / rtot;
                        let stot = (sigma[3 * gi] + 2.0 * sigma[3 * gi + 1] + sigma[3 * gi + 2]).max(MIN_GRADIENT);
                        let elda = ec_lda[i];
                        let vlda_a = vrho_lda[2 * i];
                        let vlda_b = vrho_lda[2 * i + 1];

                        let eps = self.eval_point_scalar(rtot, zeta, stot, elda);
                        if let Some(ref mut z) = zk {
                            z[gi] = eps;
                        }

                        if let Some(ref mut vr) = vrho {
                            let d_zeta_dra = (1.0 - zeta) / rtot;
                            let d_elda_dra = (vlda_a - elda) / rtot;
                            let de_dra = self.eval_point_dual(
                                Dual::var(rtot),
                                Dual::new(zeta, d_zeta_dra),
                                Dual::constant(stot),
                                Dual::new(elda, d_elda_dra),
                            ).der;
                            vr[2 * gi] = eps + rtot * de_dra;

                            let d_zeta_drb = (-1.0 - zeta) / rtot;
                            let d_elda_drb = (vlda_b - elda) / rtot;
                            let de_drb = self.eval_point_dual(
                                Dual::var(rtot),
                                Dual::new(zeta, d_zeta_drb),
                                Dual::constant(stot),
                                Dual::new(elda, d_elda_drb),
                            ).der;
                            vr[2 * gi + 1] = eps + rtot * de_drb;
                        }

                        if let Some(ref mut vs) = vsigma {
                            let de_ds = self.eval_point_dual(
                                Dual::constant(rtot),
                                Dual::constant(zeta),
                                Dual::var(stot),
                                Dual::constant(elda),
                            ).der;
                            let val_vs = rtot * de_ds;
                            vs[3 * gi] = val_vs;
                            vs[3 * gi + 1] = 2.0 * val_vs;
                            vs[3 * gi + 2] = val_vs;
                        }
                    }
                }
            }
            offset += len;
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
