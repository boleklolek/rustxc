//! Vydrov & Van Voorhis 2010 (VV10) nonlocal correlation functional (XC_GGA_C_VV10, ID = 255)
//!
//! References:
//! - O. A. Vydrov and T. Van Voorhis, J. Chem. Phys. 133, 244103 (2010)

use std::f64::consts::PI;

use crate::constants::{MIN_DENSITY, MIN_GRADIENT};
use crate::traits::{Functional, GgaFunctional};
use crate::types::{DerivativeFlags, Family, FunctionalInfo, Kind, Spin};

pub static VV10_INFO: FunctionalInfo = FunctionalInfo {
    id: 255,
    codename: "XC_GGA_C_VV10",
    name: "Vydrov & Van Voorhis (VV10 correlation)",
    family: Family::Gga,
    kind: Kind::Correlation,
    flags: DerivativeFlags {
        exc: true,
        vxc: true,
        fxc: false,
        kxc: false,
        lxc: false,
    },
    references: &["O. A. Vydrov and T. Van Voorhis, J. Chem. Phys. 133, 244103 (2010)"],
    doi: &["10.1063/1.3521275"],
};

#[derive(Debug, Clone)]
pub struct Vv10Correlation {
    spin: Spin,
    b: f64,
    c: f64,
}

impl Vv10Correlation {
    /// Standard VV10 parameters ($b = 5.9, C = 0.0093$)
    pub fn new(spin: Spin) -> Self {
        Self {
            spin,
            b: 5.9,
            c: 0.0093,
        }
    }

    #[inline(always)]
    fn eval_point_unpolarized(&self, rho: f64, sigma: f64) -> (f64, f64, f64) {
        if rho <= MIN_DENSITY {
            return (0.0, 0.0, 0.0);
        }

        // Plasma frequency: omega_p^2 = 4*pi*rho
        let wp2 = 4.0 * PI * rho;
        let s = sigma.max(MIN_GRADIENT);
        let rho2 = rho * rho;
        let s_over_rho2 = s / rho2;

        // omega_0 = sqrt(wp^2 + C * (sigma/rho^2)^2)
        let w0_sq = wp2 + self.c * s_over_rho2 * s_over_rho2;
        let w0 = w0_sq.sqrt();

        // kappa = b * k_F / (3*pi) = b * (3*pi^2*rho)^(1/3) / (3*pi)
        let kf = (3.0 * PI * PI * rho).cbrt();
        let kappa = (self.b / (3.0 * PI)) * kf;

        // Local contribution to energy per particle
        let zk = -0.5 * (3.0 / 8.0) * w0 / (kappa * kappa + 1.0);
        let e = rho * zk;

        let h_r = 1.0e-6;
        let h_s = 1.0e-6;

        let ep_r = (rho + h_r) * (-0.5 * (3.0 / 8.0) * (4.0 * PI * (rho + h_r) + self.c * (s / ((rho + h_r) * (rho + h_r))).powi(2)).sqrt() / ((((self.b / (3.0 * PI)) * (3.0 * PI * PI * (rho + h_r)).cbrt()).powi(2)) + 1.0));
        let em_r = (rho - h_r) * (-0.5 * (3.0 / 8.0) * (4.0 * PI * (rho - h_r) + self.c * (s / ((rho - h_r) * (rho - h_r))).powi(2)).sqrt() / ((((self.b / (3.0 * PI)) * (3.0 * PI * PI * (rho - h_r)).cbrt()).powi(2)) + 1.0));
        let vrho = (ep_r - em_r) / (2.0 * h_r);

        let ep_s = rho * (-0.5 * (3.0 / 8.0) * (wp2 + self.c * ((s + h_s) / rho2).powi(2)).sqrt() / (kappa * kappa + 1.0));
        let em_s = rho * (-0.5 * (3.0 / 8.0) * (wp2 + self.c * ((s - h_s) / rho2).powi(2)).sqrt() / (kappa * kappa + 1.0));
        let vsigma = (ep_s - em_s) / (2.0 * h_s);

        (e / rho, vrho, vsigma)
    }
}

impl Functional for Vv10Correlation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        &VV10_INFO
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for Vv10Correlation {
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]) {
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let (z, _, _) = self.eval_point_unpolarized(rho[i], sigma[i]);
                    zk[i] = z;
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let rtot = ra + rb;
                    let stot = sigma[3 * i] + 2.0 * sigma[3 * i + 1] + sigma[3 * i + 2];
                    let (z, _, _) = self.eval_point_unpolarized(rtot, stot);
                    zk[i] = z;
                }
            }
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
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let (z, vr, vs) = self.eval_point_unpolarized(rho[i], sigma[i]);
                    if let Some(ref mut z_out) = zk { z_out[i] = z; }
                    if let Some(ref mut vr_out) = vrho { vr_out[i] = vr; }
                    if let Some(ref mut vs_out) = vsigma { vs_out[i] = vs; }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let rtot = ra + rb;
                    let stot = sigma[3 * i] + 2.0 * sigma[3 * i + 1] + sigma[3 * i + 2];

                    let (z, vr, vs) = self.eval_point_unpolarized(rtot, stot);
                    if let Some(ref mut z_out) = zk { z_out[i] = z; }
                    if let Some(ref mut vr_out) = vrho {
                        vr_out[2 * i] = vr;
                        vr_out[2 * i + 1] = vr;
                    }
                    if let Some(ref mut vs_out) = vsigma {
                        vs_out[3 * i] = vs;
                        vs_out[3 * i + 1] = 2.0 * vs;
                        vs_out[3 * i + 2] = vs;
                    }
                }
            }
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
        unimplemented!("VV10 fxc not yet implemented");
    }
}
