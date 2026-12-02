//! Reparametrized LDA / Ghosh-Parr 1986 meta-GGA exchange functionals
//! (XC_MGGA_X_GP86, ID = 230; XC_MGGA_X_RLDA, ID = 688)
//!
//! References:
//! - S. K. Ghosh and R. G. Parr, Phys. Rev. A 34, 785 (1986)
//! - F. R. Manby and P. J. Knowles, J. Chem. Phys. 112, 7002 (2000)

use std::f64::consts::PI;

use crate::autodiff::DualVec;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::MIN_DENSITY;
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RldaVariant {
    Gp86,
    Rlda,
}

#[derive(Debug, Clone)]
pub struct RldaExchange {
    spin: Spin,
    variant: RldaVariant,
    prefactor: f64,
}

impl RldaExchange {
    pub fn new_gp86(spin: Spin) -> Self {
        Self { spin, variant: RldaVariant::Gp86, prefactor: 0.8 }
    }

    pub fn new_rlda(spin: Spin) -> Self {
        Self { spin, variant: RldaVariant::Rlda, prefactor: 1.0 }
    }

    /// Channel energy density: - (5/4) * 3 * Pi * prefactor * rho^3 / (2 * tau - lapl / 4)
    #[inline(always)]
    fn eval_channel_dv(&self, r_s: f64, l_s: f64, t_s: f64) -> DualVec<3> {
        if r_s <= MIN_DENSITY {
            return DualVec::constant(0.0);
        }
        let r = DualVec::<3>::var(r_s, 0);
        let l = DualVec::<3>::var(l_s, 1);
        let t = DualVec::<3>::var(t_s, 2);
        let a1 = 1.25 * 3.0 * PI * self.prefactor;
        let denom = t * 2.0 - l * 0.25;
        -(r.powi(3) * a1) / denom
    }
}

impl Functional for RldaExchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        let id = match self.variant {
            RldaVariant::Gp86 => ids::XC_MGGA_X_GP86,
            RldaVariant::Rlda => ids::XC_MGGA_X_RLDA,
        };
        lookup_info_by_id(id).expect("RLDA/GP86 info exists")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for RldaExchange {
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
        _sigma: &[f64],
        lapl: Option<&[f64]>,
        tau: &[f64],
        mut zk: Option<&mut [f64]>,
        mut vrho: Option<&mut [f64]>,
        vsigma: Option<&mut [f64]>,
        mut vlapl: Option<&mut [f64]>,
        mut vtau: Option<&mut [f64]>,
    ) {
        if let Some(vs) = vsigma {
            vs[..np * self.spin.sigma_channels()].fill(0.0);
        }
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    if r <= MIN_DENSITY {
                        if let Some(ref mut z) = zk { z[i] = 0.0; }
                        if let Some(ref mut vr) = vrho { vr[i] = 0.0; }
                        if let Some(ref mut vl) = vlapl { vl[i] = 0.0; }
                        if let Some(ref mut vt) = vtau { vt[i] = 0.0; }
                        continue;
                    }
                    let l = lapl.map_or(0.0, |v| v[i]);
                    let e_s = self.eval_channel_dv(0.5 * r, 0.5 * l, 0.5 * tau[i]);
                    if let Some(ref mut z) = zk { z[i] = 2.0 * e_s.val / r; }
                    if let Some(ref mut vr) = vrho { vr[i] = e_s.der[0]; }
                    if let Some(ref mut vl) = vlapl { vl[i] = e_s.der[1]; }
                    if let Some(ref mut vt) = vtau { vt[i] = e_s.der[2]; }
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
                    let ea = self.eval_channel_dv(ra, la, tau[2 * i]);
                    let eb = self.eval_channel_dv(rb, lb, tau[2 * i + 1]);
                    if let Some(ref mut z) = zk { z[i] = (ea.val + eb.val) / rtot; }
                    if let Some(ref mut vr) = vrho {
                        vr[2 * i] = ea.der[0];
                        vr[2 * i + 1] = eb.der[0];
                    }
                    if let Some(ref mut vl) = vlapl {
                        vl[2 * i] = ea.der[1];
                        vl[2 * i + 1] = eb.der[1];
                    }
                    if let Some(ref mut vt) = vtau {
                        vt[2 * i] = ea.der[2];
                        vt[2 * i + 1] = eb.der[2];
                    }
                }
            }
        }
    }
}
