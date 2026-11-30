//! Correct Asymptotic Potential (CAP) exchange functionals
//! - XC_GGA_X_CAP (ID = 270)
//! - XC_GGA_X_NCAP (ID = 180)
//! - XC_GGA_X_NCAPR (ID = 324)
//!
//! References:
//! - J. Carmona-Espíndola et al., J. Chem. Theory Comput. 11, 54105 (2015) (CAP)
//! - J. Carmona-Espíndola et al., J. Chem. Phys. 150, 164104 (2019) (NCAP)

use std::f64::consts::PI;

use crate::constants::{CX_SLATER, FOUR_THIRDS, MIN_DENSITY, MIN_GRADIENT, ONE_THIRD};
use crate::traits::{Functional, GgaFunctional};
use crate::types::{DerivativeFlags, Family, FunctionalInfo, Kind, Spin};

pub static CAP_INFO: FunctionalInfo = FunctionalInfo {
    id: 270,
    codename: "XC_GGA_X_CAP",
    name: "Correct Asymptotic Potential",
    family: Family::Gga,
    kind: Kind::Exchange,
    flags: DerivativeFlags {
        exc: true,
        vxc: true,
        fxc: false,
        kxc: false,
        lxc: false,
    },
    references: &[
        "J. Carmona-Espindola, F. Weigend, and F. Bickelhaupt, J. Chem. Theory Comput. 11, 54105 (2015)",
    ],
    doi: &["10.1021/acs.jctc.5b00806"],
};

pub static NCAP_INFO: FunctionalInfo = FunctionalInfo {
    id: 180,
    codename: "XC_GGA_X_NCAP",
    name: "Nearly correct asymptotic potential",
    family: Family::Gga,
    kind: Kind::Exchange,
    flags: DerivativeFlags {
        exc: true,
        vxc: true,
        fxc: false,
        kxc: false,
        lxc: false,
    },
    references: &[
        "J. Carmona-Espindola et al., J. Chem. Phys. 150, 164104 (2019)",
    ],
    doi: &["10.1063/1.5085449"],
};

pub static NCAPR_INFO: FunctionalInfo = FunctionalInfo {
    id: 324,
    codename: "XC_GGA_X_NCAPR",
    name: "Nearly correct asymptotic potential revised",
    family: Family::Gga,
    kind: Kind::Exchange,
    flags: DerivativeFlags {
        exc: true,
        vxc: true,
        fxc: false,
        kxc: false,
        lxc: false,
    },
    references: &[
        "J. Carmona-Espindola et al., J. Chem. Phys. 150, 164104 (2019)",
    ],
    doi: &["10.1063/1.5085449"],
};

#[derive(Debug, Clone)]
pub struct CapExchange {
    spin: Spin,
    alpha_o_ax: f64,
    c: f64,
}

impl CapExchange {
    pub fn new(spin: Spin) -> Self {
        Self {
            spin,
            alpha_o_ax: -0.2195149727645171,
            c: 0.05240533950570443,
        }
    }

    #[inline(always)]
    fn eval_point_unpolarized(&self, rho: f64, sigma: f64) -> (f64, f64, f64) {
        if rho <= MIN_DENSITY {
            return (0.0, 0.0, 0.0);
        }

        let cbrt_rho = rho.powf(ONE_THIRD);
        let eps_x0 = -CX_SLATER * cbrt_rho;

        let factor_s2 = 4.0 * (3.0 * PI * PI).powf(2.0 / 3.0);
        let rho_8_3 = rho.powf(8.0 / 3.0);
        let s2 = if sigma > MIN_GRADIENT {
            sigma / (factor_s2 * rho_8_3)
        } else {
            0.0
        };

        let s = s2.sqrt();
        let (fx, dfx_ds2) = if s > 1e-12 {
            let ln1p_s = s.ln_1p();
            let u = s * ln1p_s;
            let v = 1.0 + self.c * ln1p_s;
            let fx = 1.0 - self.alpha_o_ax * u / v;

            let u_prime = ln1p_s + s / (1.0 + s);
            let v_prime = self.c / (1.0 + s);
            let dfx_ds = -self.alpha_o_ax * (u_prime * v - u * v_prime) / (v * v);
            let dfx_ds2 = dfx_ds / (2.0 * s);
            (fx, dfx_ds2)
        } else {
            // As s -> 0: u = s * ln(1+s) ~ s^2, so u/v ~ s^2.
            // dfx/ds ~ -alpha_o_ax * 2s, dfx/ds2 = -alpha_o_ax
            (1.0, -self.alpha_o_ax)
        };

        let zk = eps_x0 * fx;
        let ds2_dsigma = 1.0 / (factor_s2 * rho_8_3);
        let vsigma = rho * eps_x0 * dfx_ds2 * ds2_dsigma;
        let vrho = eps_x0 * (FOUR_THIRDS * fx - (8.0 / 3.0) * s2 * dfx_ds2);

        (zk, vrho, vsigma)
    }
}

impl Functional for CapExchange {
    fn info(&self) -> &FunctionalInfo {
        &CAP_INFO
    }

    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for CapExchange {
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
                        let (za, _, _) = self.eval_point_unpolarized(2.0 * ra, 4.0 * sa);
                        let (zb, _, _) = self.eval_point_unpolarized(2.0 * rb, 4.0 * sb);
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
                        let (za, vra, vsa) = self.eval_point_unpolarized(2.0 * ra, 4.0 * sa);
                        let (zb, vrb, vsb) = self.eval_point_unpolarized(2.0 * rb, 4.0 * sb);

                        if let Some(ref mut z_out) = zk {
                            z_out[i] = (ra * za + rb * zb) / rtot;
                        }
                        if let Some(ref mut vr_out) = vrho {
                            vr_out[2 * i] = vra;
                            vr_out[2 * i + 1] = vrb;
                        }
                        if let Some(ref mut vs_out) = vsigma {
                            vs_out[3 * i] = 2.0 * vsa;
                            vs_out[3 * i + 1] = 0.0;
                            vs_out[3 * i + 2] = 2.0 * vsb;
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
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum NcapVariant {
    Standard, // ID 180
    Revised,  // ID 324
}

#[derive(Debug, Clone)]
pub struct NcapExchange {
    spin: Spin,
    variant: NcapVariant,
    alpha: f64,
    beta: f64,
    mu: f64,
    zeta: f64,
}

impl NcapExchange {
    pub fn new(spin: Spin) -> Self {
        Self {
            spin,
            variant: NcapVariant::Standard,
            alpha: 0.3451117169263783,
            beta: 0.01808569669,
            mu: 0.2195149727645171,
            zeta: 0.30412141859531383,
        }
    }

    pub fn new_revised(spin: Spin) -> Self {
        Self {
            spin,
            variant: NcapVariant::Revised,
            alpha: 0.3431510377915187,
            beta: 0.017982946634292535,
            mu: 0.2195149727645171,
            zeta: 0.5,
        }
    }

    #[inline(always)]
    fn eval_point_unpolarized(&self, rho: f64, sigma: f64) -> (f64, f64, f64) {
        if rho <= MIN_DENSITY {
            return (0.0, 0.0, 0.0);
        }

        let cbrt_rho = rho.powf(ONE_THIRD);
        let eps_x0 = -CX_SLATER * cbrt_rho;

        let factor_s2 = 4.0 * (3.0 * PI * PI).powf(2.0 / 3.0);
        let rho_8_3 = rho.powf(8.0 / 3.0);
        let s2 = if sigma > MIN_GRADIENT {
            sigma / (factor_s2 * rho_8_3)
        } else {
            0.0
        };

        let s = s2.sqrt();
        let (fx, dfx_ds2) = if s > 1e-12 {
            let th = s.tanh();
            let dth_ds = 1.0 - th * th;
            let asinh_s = s.asinh();
            let dasinh_ds = 1.0 / (1.0 + s * s).sqrt();

            let d_th_asinh = dth_ds * asinh_s + th * dasinh_ds;
            let th_asinh = th * asinh_s;

            let ln1p_s = s.ln_1p();
            let d_poly = self.alpha * ((1.0 - self.zeta) * (ln1p_s + s / (1.0 + s)) + self.zeta);
            let poly = 1.0 + self.alpha * ((1.0 - self.zeta) * s * ln1p_s + self.zeta * s);

            let num = self.mu * th_asinh * poly;
            let d_num = self.mu * (d_th_asinh * poly + th_asinh * d_poly);

            let den = 1.0 + self.beta * th_asinh;
            let d_den = self.beta * d_th_asinh;

            let dfx_ds = (d_num * den - num * d_den) / (den * den);
            let dfx_ds2 = dfx_ds / (2.0 * s);
            let fx = 1.0 + num / den;
            (fx, dfx_ds2)
        } else {
            // As s -> 0: tanh(s)*asinh(s) ~ s^2, so dfx/ds2 = mu
            (1.0, self.mu)
        };

        let zk = eps_x0 * fx;
        let ds2_dsigma = 1.0 / (factor_s2 * rho_8_3);
        let vsigma = rho * eps_x0 * dfx_ds2 * ds2_dsigma;
        let vrho = eps_x0 * (FOUR_THIRDS * fx - (8.0 / 3.0) * s2 * dfx_ds2);

        (zk, vrho, vsigma)
    }
}

impl Functional for NcapExchange {
    fn info(&self) -> &FunctionalInfo {
        match self.variant {
            NcapVariant::Standard => &NCAP_INFO,
            NcapVariant::Revised => &NCAPR_INFO,
        }
    }

    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for NcapExchange {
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
                        let (za, _, _) = self.eval_point_unpolarized(2.0 * ra, 4.0 * sa);
                        let (zb, _, _) = self.eval_point_unpolarized(2.0 * rb, 4.0 * sb);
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
                        let (za, vra, vsa) = self.eval_point_unpolarized(2.0 * ra, 4.0 * sa);
                        let (zb, vrb, vsb) = self.eval_point_unpolarized(2.0 * rb, 4.0 * sb);

                        if let Some(ref mut z_out) = zk {
                            z_out[i] = (ra * za + rb * zb) / rtot;
                        }
                        if let Some(ref mut vr_out) = vrho {
                            vr_out[2 * i] = vra;
                            vr_out[2 * i + 1] = vrb;
                        }
                        if let Some(ref mut vs_out) = vsigma {
                            vs_out[3 * i] = 2.0 * vsa;
                            vs_out[3 * i + 1] = 0.0;
                            vs_out[3 * i + 2] = 2.0 * vsb;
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
    }
}
