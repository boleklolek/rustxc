//! Handy & Cohen OPTX 2001 exchange functional (XC_GGA_X_OPTX, ID = 110)
//!
//! References:
//! - N. C. Handy and A. J. Cohen, Mol. Phys. 99, 403 (2001)

use crate::catalog_generated::lookup_info_by_id;
use crate::constants::{CX_SLATER, FOUR_THIRDS, MIN_DENSITY, MIN_GRADIENT, ONE_THIRD};
use crate::traits::{Functional, GgaFunctional};
use crate::types::{FunctionalInfo, Spin};

const X_FACTOR_C: f64 = 0.9305257363491000250020102180716672510262;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OptxParams {
    pub a: f64,
    pub b: f64,
    pub gamma: f64,
}

pub const PARAMS_OPTX: OptxParams = OptxParams {
    a: 1.05151,
    b: 1.43169 / X_FACTOR_C,
    gamma: 0.006,
};

#[derive(Debug, Clone)]
pub struct OptxExchange {
    spin: Spin,
    params: OptxParams,
}

impl OptxExchange {
    /// Creates Handy & Cohen OPTX functional (XC_GGA_X_OPTX, ID = 110)
    pub fn new(spin: Spin) -> Self {
        Self {
            spin,
            params: PARAMS_OPTX,
        }
    }

    pub fn with_params(spin: Spin, a: f64, b: f64, gamma: f64) -> Self {
        Self {
            spin,
            params: OptxParams { a, b, gamma },
        }
    }

    /// Evaluates energy density and derivatives for a single spin channel
    ///
    /// For channel $\sigma$: $\rho = 2 \rho_\sigma$, $\sigma = 4 \sigma_{\sigma\sigma}$.
    #[inline(always)]
    fn eval_point_spin_channel(&self, rho_s: f64, sigma_s: f64) -> (f64, f64, f64) {
        if rho_s <= MIN_DENSITY {
            return (0.0, 0.0, 0.0);
        }

        let cbrt_2 = 2.0_f64.powf(ONE_THIRD);
        let cbrt_rho = rho_s.powf(ONE_THIRD);
        let eps_x0 = -CX_SLATER * cbrt_2 * cbrt_rho;

        let rho_8_3 = rho_s.powf(8.0 / 3.0);
        let x2 = if sigma_s > MIN_GRADIENT {
            sigma_s / rho_8_3
        } else {
            0.0
        };

        let denom = 1.0 + self.params.gamma * x2;
        let u = self.params.gamma * x2 / denom;
        let fx = self.params.a + self.params.b * u * u;

        let dfx_dx2 = 2.0 * self.params.b * u * (self.params.gamma / (denom * denom));

        let zk = eps_x0 * fx;
        let vsigma = eps_x0 * dfx_dx2 / (rho_8_3 / rho_s); // eps_x0 * dfx_dx2 * (1 / rho^(5/3))
        let vrho = eps_x0 * (FOUR_THIRDS * fx - (8.0 / 3.0) * x2 * dfx_dx2);

        (zk, vrho, vsigma)
    }

    #[inline(always)]
    fn eval_point_unpolarized(&self, rho: f64, sigma: f64) -> (f64, f64, f64) {
        if rho <= MIN_DENSITY {
            return (0.0, 0.0, 0.0);
        }
        // Unpolarized is two identical spin channels with na = rho/2, gaa = sigma/4
        // E = 2 * (na * eps_xa) = rho * eps_xa
        // vrho = vra
        // vsigma = 2 * (dE_a/dgaa) * (dgaa/dsigma) = 2 * vsa * (1/4) = vsa / 2?
        // Wait: sigma = 4 * gaa, so dgaa/dsigma = 1/4. E = 2 * Ea.
        // dE/dsigma = 2 * (dEa/dgaa) * (dgaa/dsigma) = 2 * vsa * (1/4) = vsa / 2.
        let (zk, vr, vs) = self.eval_point_spin_channel(0.5 * rho, 0.25 * sigma);
        (zk, vr, 0.5 * vs)
    }
}

impl Functional for OptxExchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(110).expect("Valid OPTX info")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for OptxExchange {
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
                    let sa = sigma[3 * i];
                    let sb = sigma[3 * i + 2];
                    let rtot = ra + rb;

                    if rtot > MIN_DENSITY {
                        let (za, _, _) = self.eval_point_spin_channel(ra, sa);
                        let (zb, _, _) = self.eval_point_spin_channel(rb, sb);
                        zk[i] = (ra * za + rb * zb) / rtot;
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
        mut zk: Option<&mut [f64]>,
        mut vrho: Option<&mut [f64]>,
        mut vsigma: Option<&mut [f64]>,
    ) {
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let (z, vr, vs) = self.eval_point_unpolarized(rho[i], sigma[i]);
                    if let Some(ref mut z_out) = zk {
                        z_out[i] = z;
                    }
                    if let Some(ref mut vr_out) = vrho {
                        vr_out[i] = vr;
                    }
                    if let Some(ref mut vs_out) = vsigma {
                        vs_out[i] = vs;
                    }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let sa = sigma[3 * i];
                    let sb = sigma[3 * i + 2];
                    let rtot = ra + rb;

                    if rtot > MIN_DENSITY {
                        let (za, vra, vsa) = self.eval_point_spin_channel(ra, sa);
                        let (zb, vrb, vsb) = self.eval_point_spin_channel(rb, sb);

                        if let Some(ref mut z_out) = zk {
                            z_out[i] = (ra * za + rb * zb) / rtot;
                        }
                        if let Some(ref mut vr_out) = vrho {
                            vr_out[2 * i] = vra;
                            vr_out[2 * i + 1] = vrb;
                        }
                        if let Some(ref mut vs_out) = vsigma {
                            vs_out[3 * i] = vsa;
                            vs_out[3 * i + 1] = 0.0;
                            vs_out[3 * i + 2] = vsb;
                        }
                    } else {
                        if let Some(ref mut z_out) = zk {
                            z_out[i] = 0.0;
                        }
                        if let Some(ref mut vr_out) = vrho {
                            vr_out[2 * i] = 0.0;
                            vr_out[2 * i + 1] = 0.0;
                        }
                        if let Some(ref mut vs_out) = vsigma {
                            vs_out[3 * i] = 0.0;
                            vs_out[3 * i + 1] = 0.0;
                            vs_out[3 * i + 2] = 0.0;
                        }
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
        unimplemented!("OPTX fxc (2nd derivatives) not yet implemented");
    }
}
