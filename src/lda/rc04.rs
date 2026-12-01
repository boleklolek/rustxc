//! Ragot-Cortona LDA correlation functional (XC_LDA_C_RC04, ID = 27)
//!
//! Reference:
//! - S. Ragot and P. Cortona, J. Chem. Phys. 121, 7671 (2004)

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::MIN_DENSITY;
use crate::traits::{Functional, LdaFunctional};
use crate::types::{FunctionalInfo, Spin};

const AA: f64 = -0.655868;
const BB: f64 = 4.888270;
const CC: f64 = 3.177037;
const DD: f64 = 0.897889;

#[inline(always)]
pub(crate) fn rc04_dual(rs: Dual, zeta: Dual) -> Dual {
    let phi = if zeta.val == 0.0 && zeta.der == 0.0 {
        Dual::constant(1.0)
    } else {
        let opz = if 1.0 + zeta.val <= 1e-15 {
            Dual::constant(0.0)
        } else {
            (zeta + 1.0).powf(2.0 / 3.0)
        };
        let omz = if 1.0 - zeta.val <= 1e-15 {
            Dual::constant(0.0)
        } else {
            (Dual::constant(1.0) - zeta).powf(2.0 / 3.0)
        };
        (opz + omz) * 0.5
    };
    let phi3 = phi * phi * phi;
    phi3 * ((rs * CC + BB).atan() * AA + DD) / rs
}

#[derive(Debug, Clone)]
pub struct Rc04Correlation {
    spin: Spin,
}

impl Rc04Correlation {
    pub fn new(spin: Spin) -> Self {
        Self { spin }
    }

    #[inline(always)]
    fn eval_point_dual(rtot: Dual, zeta: Dual) -> Dual {
        if rtot.val <= MIN_DENSITY {
            return Dual::constant(0.0);
        }
        let rs = (Dual::constant(3.0 / (4.0 * PI)) / rtot).cbrt();
        let phi = if zeta.val == 0.0 && zeta.der == 0.0 {
            Dual::constant(1.0)
        } else {
            let opz = if 1.0 + zeta.val <= 1e-15 {
                Dual::constant(0.0)
            } else {
                (zeta + 1.0).powf(2.0 / 3.0)
            };
            let omz = if 1.0 - zeta.val <= 1e-15 {
                Dual::constant(0.0)
            } else {
                (Dual::constant(1.0) - zeta).powf(2.0 / 3.0)
            };
            (opz + omz) * 0.5
        };
        let phi3 = phi * phi * phi;
        phi3 * ((rs * CC + BB).atan() * AA + DD) / rs
    }
}

impl Functional for Rc04Correlation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(ids::XC_LDA_C_RC04).expect("XC_LDA_C_RC04 info exists")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl LdaFunctional for Rc04Correlation {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, Some(zk), None);
    }

    fn eval_exc_vxc(
        &self,
        np: usize,
        rho: &[f64],
        mut zk: Option<&mut [f64]>,
        mut vrho: Option<&mut [f64]>,
    ) {
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    if r <= MIN_DENSITY {
                        if let Some(z) = zk.as_deref_mut() { z[i] = 0.0; }
                        if let Some(v) = vrho.as_deref_mut() { v[i] = 0.0; }
                        continue;
                    }
                    let res = Self::eval_point_dual(Dual::var(r), Dual::constant(0.0));
                    if let Some(z) = zk.as_deref_mut() { z[i] = res.val; }
                    if let Some(v) = vrho.as_deref_mut() { v[i] = res.val + r * res.der; }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let rtot = ra + rb;
                    if rtot <= MIN_DENSITY {
                        if let Some(z) = zk.as_deref_mut() { z[i] = 0.0; }
                        if let Some(v) = vrho.as_deref_mut() { v[2 * i] = 0.0; v[2 * i + 1] = 0.0; }
                        continue;
                    }
                    let zeta = ((ra - rb) / rtot).clamp(-1.0, 1.0);
                    let eps = Self::eval_point_dual(Dual::constant(rtot), Dual::constant(zeta)).val;
                    if let Some(z) = zk.as_deref_mut() { z[i] = eps; }
                    if let Some(v) = vrho.as_deref_mut() {
                        let d_z_a = (1.0 - zeta) / rtot;
                        let d_z_b = (-1.0 - zeta) / rtot;
                        let da = Self::eval_point_dual(Dual::var(rtot), Dual::new(zeta, d_z_a)).der;
                        let db = Self::eval_point_dual(Dual::var(rtot), Dual::new(zeta, d_z_b)).der;
                        v[2 * i] = eps + rtot * da;
                        v[2 * i + 1] = eps + rtot * db;
                    }
                }
            }
        }
    }

    fn eval_fxc(&self, _np: usize, _rho: &[f64], _v2rho2: &mut [f64]) {}
}
