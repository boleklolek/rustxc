//! PBEloc and ZVPBEloc GGA correlation functionals
//! (XC_GGA_C_PBELOC, ID = 246; XC_GGA_C_ZVPBELOC, ID = 606)
//!
//! References:
//! - L. A. Constantin, E. Fabiano, and F. Della Sala, Phys. Rev. B 86, 035130 (2012) (PBEloc)
//! - E. Fabiano, L. A. Constantin, and F. Della Sala, J. Chem. Theory Comput. 10, 3151 (2014) (ZVPBEloc)

use std::f64::consts::PI;

use crate::autodiff::DualVec;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{MIN_DENSITY, MIN_GRADIENT};
use crate::lda::pw92::PARAMS_PW_MOD;
use crate::mgga::common::{g_pw92_dv, mphi_dv, pw92_mod_dv, rs_3d_dv};
use crate::traits::{Functional, GgaFunctional};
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
}

impl PbelocCorrelation {
    pub fn new_pbeloc(spin: Spin) -> Self {
        Self { spin, variant: PbelocVariant::Pbeloc }
    }

    pub fn new_zvpbeloc(spin: Spin) -> Self {
        Self { spin, variant: PbelocVariant::Zvpbeloc }
    }

    #[inline(always)]
    fn eval_eps_dv<const N: usize>(
        &self,
        rtot: DualVec<N>,
        zeta: DualVec<N>,
        stot: DualVec<N>,
        unpol: bool,
    ) -> DualVec<N> {
        let rs = rs_3d_dv(rtot);
        let ec_lda = if unpol {
            g_pw92_dv(rs, &PARAMS_PW_MOD.para)
        } else {
            pw92_mod_dv(rs, zeta)
        };
        if stot.val <= MIN_GRADIENT {
            return ec_lda;
        }

        let phi = if unpol {
            DualVec::constant(1.0)
        } else {
            mphi_dv(zeta)
        };
        let phi3 = phi * phi * phi;
        let gamma = (1.0 - 2.0_f64.ln()) / (PI * PI);

        let kf = (rtot * (3.0 * PI * PI)).cbrt();
        let ks2 = kf * (4.0 / PI);
        let denom = phi * rtot * 2.0;
        let t2 = stot / (denom * denom * ks2);

        let beta = DualVec::constant(0.0375) + t2 * (-(rs * rs)).expm1() * (-0.08);
        let a = beta / ((-ec_lda / (phi3 * gamma)).expm1() * gamma);
        let f1 = t2 + a * t2 * t2;
        let f2 = beta * f1 / ((a * f1 + 1.0) * gamma);
        let f_pbeloc = ec_lda + phi3 * gamma * f2.ln_1p();

        match self.variant {
            PbelocVariant::Pbeloc => f_pbeloc,
            PbelocVariant::Zvpbeloc => {
                if unpol {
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
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    if r <= MIN_DENSITY {
                        if let Some(ref mut z) = zk { z[i] = 0.0; }
                        if let Some(ref mut vr) = vrho { vr[i] = 0.0; }
                        if let Some(ref mut vs) = vsigma { vs[i] = 0.0; }
                        continue;
                    }
                    let rv = DualVec::<2>::var(r, 0);
                    let sv = DualVec::<2>::var(sigma[i].max(0.0), 1);
                    let eps = self.eval_eps_dv(rv, DualVec::constant(0.0), sv, true);
                    let e = rv * eps;
                    if let Some(ref mut z) = zk { z[i] = eps.val; }
                    if let Some(ref mut vr) = vrho { vr[i] = e.der[0]; }
                    if let Some(ref mut vs) = vsigma { vs[i] = e.der[1]; }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i].max(0.0);
                    let rb = rho[2 * i + 1].max(0.0);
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
                        continue;
                    }
                    let stot = (sigma[3 * i] + 2.0 * sigma[3 * i + 1] + sigma[3 * i + 2]).max(0.0);
                    let rav = DualVec::<3>::var(ra, 0);
                    let rbv = DualVec::<3>::var(rb, 1);
                    let sv = DualVec::<3>::var(stot, 2);
                    let rv = rav + rbv;
                    let zeta = (rav - rbv) / rv;
                    let eps = self.eval_eps_dv(rv, zeta, sv, false);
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
                }
            }
        }
    }
}
