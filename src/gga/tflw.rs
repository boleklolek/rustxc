//! Thomas-Fermi + lambda von Weizsacker GGA kinetic energy functionals (`gga_k_tflw.c`):
//! - XC_GGA_K_TFVW (52), XC_GGA_K_VW (500), XC_GGA_K_GE2 (501), XC_GGA_K_GOLDEN (502)
//! - XC_GGA_K_YT65 (503), XC_GGA_K_BALTIN (504), XC_GGA_K_LIEB (505), XC_GGA_K_TFVW_OPT (635)
//! - XC_GGA_K_ABSP1 (506), XC_GGA_K_ABSP2 (507), XC_GGA_K_ABSP3 (277), XC_GGA_K_ABSP4 (278)
//! - XC_GGA_K_GR (508), XC_GGA_K_LUDENA (509), XC_GGA_K_GP85 (510)

use std::f64::consts::PI;

use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::gga::eval_gga_k_from_fk_s2;
use crate::traits::{Functional, GgaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[derive(Debug, Clone)]
pub struct TflwKinetic {
    id: i32,
    spin: Spin,
    lambda: f64,
    gamma: f64,
}

impl TflwKinetic {
    pub fn with_params(id: i32, spin: Spin, lambda: f64, gamma: f64) -> Self {
        Self { id, spin, lambda, gamma }
    }

    pub fn from_n(id: i32, spin: Spin, n: f64) -> Self {
        let c0 = (PI / 3.0).cbrt();
        let c1 = (PI * PI / 36.0).cbrt() / 6.0 - (PI * PI / 9.0).cbrt() / 4.0;
        let (lambda, gamma) = match id {
            ids::XC_GGA_K_ABSP1 => (1.0, 1.0 - 1.412 / n.cbrt()),
            ids::XC_GGA_K_ABSP2 => (1.0, 1.0 - 1.332 / n.cbrt()),
            ids::XC_GGA_K_ABSP3 => (1.0, 1.0 - 1.513 / n.powf(0.35)),
            ids::XC_GGA_K_ABSP4 => {
                let g = 1.0 / (1.0 + 1.332 / n.cbrt());
                (g, g)
            }
            ids::XC_GGA_K_GR => (
                1.0,
                (1.0 - 2.0 / n) * (1.0 - c0 / n.cbrt() + c1 * (n * n).cbrt()),
            ),
            ids::XC_GGA_K_LUDENA => (1.0, (6.0 * PI).cbrt() * PI * PI * (1.0 - 1.0 / (n * n))),
            ids::XC_GGA_K_GP85 => (
                1.0,
                (6.0 * PI * PI).cbrt() * PI * PI * 0.25
                    * (1.0 - 1.0 / n)
                    * (1.0 + 1.0 / n + 6.0 / (n * n)),
            ),
            _ => (1.0, 1.0),
        };
        Self { id, spin, lambda, gamma }
    }
}

impl Functional for TflwKinetic {
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.id).expect("TFLW kinetic info exists")
    }
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for TflwKinetic {
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, sigma, Some(zk), None, None);
    }

    fn eval_exc_vxc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        zk: Option<&mut [f64]>,
        vrho: Option<&mut [f64]>,
        vsigma: Option<&mut [f64]>,
    ) {
        let lam_53 = self.lambda * (5.0 / 3.0);
        let gam = self.gamma;
        eval_gga_k_from_fk_s2(self.spin, np, rho, sigma, zk, vrho, vsigma, |s2| {
            s2 * lam_53 + gam
        });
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
