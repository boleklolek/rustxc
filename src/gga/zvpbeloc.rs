//! PBEloc and ZVPBEloc GGA correlation functionals
//! (XC_GGA_C_PBELOC, ID = 246; XC_GGA_C_ZVPBELOC, ID = 606)
//!
//! References:
//! - L. A. Constantin, E. Fabiano, and F. Della Sala, Phys. Rev. B 86, 035130 (2012) (PBEloc)
//! - E. Fabiano, L. A. Constantin, and F. Della Sala, J. Chem. Theory Comput. 10, 3151 (2014) (ZVPBEloc)

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{MIN_DENSITY, MIN_GRADIENT};
use crate::lda::Pw92Correlation;
use crate::traits::{Functional, GgaFunctional, LdaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PbelocVariant {
    Pbeloc,
    Zvpbeloc,
}

#[derive(Debug, Clone)]
pub struct PbelocCorrelation {
    spin: Spin,
    variant: PbelocVariant,
    pw92: Pw92Correlation,
}

impl PbelocCorrelation {
    pub fn new_pbeloc(spin: Spin) -> Self {
        Self {
            spin,
            variant: PbelocVariant::Pbeloc,
            pw92: Pw92Correlation::new_mod(spin),
        }
    }

    pub fn new_zvpbeloc(spin: Spin) -> Self {
        Self {
            spin,
            variant: PbelocVariant::Zvpbeloc,
            pw92: Pw92Correlation::new_mod(spin),
        }
    }

    #[inline(always)]
    fn eval_point_dual(&self, rtot: Dual, zeta: Dual, stot: Dual, ec_lda: Dual) -> Dual {
        if rtot.val <= MIN_DENSITY {
            return Dual::constant(0.0);
        }
        let rs = (Dual::constant(3.0 / (4.0 * PI)) / rtot).cbrt();
        let phi = if zeta.val == 0.0 && zeta.der == 0.0 {
            Dual::constant(1.0)
        } else {
            ((zeta + 1.0).powf(2.0 / 3.0) + (Dual::constant(1.0) - zeta).powf(2.0 / 3.0)) * 0.5
        };
        let phi3 = phi * phi * phi;
        let gamma = (1.0 - 2.0_f64.ln()) / (PI * PI);

        let f_pbeloc = if stot.val <= MIN_GRADIENT {
            ec_lda
        } else {
            let kf = (rtot * (3.0 * PI * PI)).cbrt();
            let ks = (kf * (4.0 / PI)).sqrt();
            let t2 = stot / (phi * ks * rtot * 2.0).powi(2);

            let beta = Dual::constant(0.0375) + t2 * (-(rs * rs)).expm1() * (-0.08);
            let a = beta / ((-ec_lda / (phi3 * gamma)).expm1() * gamma);
            let f1 = t2 + a * t2 * t2;
            let f2 = beta * f1 / ((a * f1 + 1.0) * gamma);
            ec_lda + phi3 * gamma * f2.ln_1p()
        };

        match self.variant {
            PbelocVariant::Pbeloc => f_pbeloc,
            PbelocVariant::Zvpbeloc => {
                if stot.val <= MIN_GRADIENT || (zeta.val == 0.0 && zeta.der == 0.0) {
                    return f_pbeloc;
                }
                let kv = rtot.powf(1.0 / 9.0) * (2.0 * (3.0 / (4.0 * PI.powi(4))).powf(1.0 / 18.0));
                let nu = stot.sqrt() / (kv * rtot * 2.0);
                let ff = (-nu.powi(3) * (zeta * zeta) * 0.5).exp();
                ff * f_pbeloc
            }
        }
    }
}

impl Functional for PbelocCorrelation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        let id = match self.variant {
            PbelocVariant::Pbeloc => ids::XC_GGA_C_PBELOC,
            PbelocVariant::Zvpbeloc => ids::XC_GGA_C_ZVPBELOC,
        };
        lookup_info_by_id(id).expect("PBEloc/ZVPBEloc info exists")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for PbelocCorrelation {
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
        const CHUNK: usize = 256;
        let nch = self.spin.channels();
        let mut ec_lda = [0.0; CHUNK];
        let mut vlda = [0.0; 2 * CHUNK];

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
                        let s = sigma[gi];
                        if r <= MIN_DENSITY {
                            if let Some(z) = zk.as_deref_mut() { z[gi] = 0.0; }
                            if let Some(vr) = vrho.as_deref_mut() { vr[gi] = 0.0; }
                            if let Some(vs) = vsigma.as_deref_mut() { vs[gi] = 0.0; }
                            continue;
                        }
                        let elda = ec_lda[i];
                        let eps = self.eval_point_dual(Dual::constant(r), Dual::constant(0.0), Dual::constant(s), Dual::constant(elda)).val;
                        if let Some(z) = zk.as_deref_mut() { z[gi] = eps; }
                        if let Some(vr) = vrho.as_deref_mut() {
                            let d_elda = (vlda[i] - elda) / r;
                            let de = self.eval_point_dual(Dual::var(r), Dual::constant(0.0), Dual::constant(s), Dual::new(elda, d_elda)).der;
                            vr[gi] = eps + r * de;
                        }
                        if let Some(vs) = vsigma.as_deref_mut() {
                            let de = self.eval_point_dual(Dual::constant(r), Dual::constant(0.0), Dual::var(s), Dual::constant(elda)).der;
                            vs[gi] = r * de;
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
                            if let Some(z) = zk.as_deref_mut() { z[gi] = 0.0; }
                            if let Some(vr) = vrho.as_deref_mut() { vr[2 * gi] = 0.0; vr[2 * gi + 1] = 0.0; }
                            if let Some(vs) = vsigma.as_deref_mut() { vs[3 * gi..3 * gi + 3].fill(0.0); }
                            continue;
                        }
                        let stot = sigma[3 * gi] + 2.0 * sigma[3 * gi + 1] + sigma[3 * gi + 2];
                        let zeta = (ra - rb) / rtot;
                        let elda = ec_lda[i];
                        let eps = self.eval_point_dual(Dual::constant(rtot), Dual::constant(zeta), Dual::constant(stot), Dual::constant(elda)).val;
                        if let Some(z) = zk.as_deref_mut() { z[gi] = eps; }
                        if let Some(vr) = vrho.as_deref_mut() {
                            let dza = (1.0 - zeta) / rtot;
                            let dzb = (-1.0 - zeta) / rtot;
                            let dea = self.eval_point_dual(Dual::var(rtot), Dual::new(zeta, dza), Dual::constant(stot), Dual::new(elda, (vlda[2 * i] - elda) / rtot)).der;
                            let deb = self.eval_point_dual(Dual::var(rtot), Dual::new(zeta, dzb), Dual::constant(stot), Dual::new(elda, (vlda[2 * i + 1] - elda) / rtot)).der;
                            vr[2 * gi] = eps + rtot * dea;
                            vr[2 * gi + 1] = eps + rtot * deb;
                        }
                        if let Some(vs) = vsigma.as_deref_mut() {
                            let val_vs = rtot * self.eval_point_dual(Dual::constant(rtot), Dual::constant(zeta), Dual::var(stot), Dual::constant(elda)).der;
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
