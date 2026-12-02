//! Perdew, Burke & Ernzerhof GGA exchange functional (XC_GGA_X_PBE, ID = 101)
//!
//! References:
//! - J. P. Perdew, K. Burke, and M. Ernzerhof, Phys. Rev. Lett. 77, 3865 (1996)

use std::f64::consts::PI;

use crate::autodiff::Dual2;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{
    CX_SLATER, FOUR_THIRDS, MIN_DENSITY, MIN_GRADIENT, ONE_THIRD, X2S_SPIN_SQ, X_FACTOR_C,
};
use crate::traits::{Functional, GgaFunctional};
use crate::types::{DerivativeFlags, Family, FunctionalInfo, Kind, Spin};

pub static PBE_X_INFO: FunctionalInfo = FunctionalInfo {
    id: 101,
    codename: "XC_GGA_X_PBE",
    name: "Perdew, Burke & Ernzerhof exchange",
    family: Family::Gga,
    kind: Kind::Exchange,
    flags: DerivativeFlags {
        exc: true,
        vxc: true,
        fxc: false,
        kxc: false,
        lxc: false,
    },
    references: &["J. P. Perdew, K. Burke, and M. Ernzerhof, Phys. Rev. Lett. 77, 3865 (1996)"],
    doi: &["10.1103/PhysRevLett.77.3865"],
};

pub static PBESOL_X_INFO: FunctionalInfo = FunctionalInfo {
    id: 116,
    codename: "XC_GGA_X_PBE_SOL",
    name: "Perdew et al. 2008 (PBEsol exchange)",
    family: Family::Gga,
    kind: Kind::Exchange,
    flags: DerivativeFlags {
        exc: true,
        vxc: true,
        fxc: false,
        kxc: false,
        lxc: false,
    },
    references: &["J. P. Perdew et al., Phys. Rev. Lett. 100, 136406 (2008)"],
    doi: &["10.1103/PhysRevLett.100.136406"],
};

#[derive(Debug, Clone)]
pub struct PbeExchange {
    id: i32,
    spin: Spin,
    kappa: f64,
    mu: f64,
}

impl PbeExchange {
    /// Creates standard PBE exchange ($\kappa = 0.804, \mu = 0.2195149727645171$)
    pub fn new(spin: Spin) -> Self {
        Self {
            id: ids::XC_GGA_X_PBE,
            spin,
            kappa: 0.804,
            mu: 0.2195149727645171,
        }
    }

    /// Creates PBE exchange with custom parameters (e.g. revPBE with $\kappa = 1.245$, or PBEsol with $\mu = 10/81$)
    pub fn with_params(spin: Spin, kappa: f64, mu: f64) -> Self {
        Self { id: ids::XC_GGA_X_PBE, spin, kappa, mu }
    }

    /// Creates a PBE exchange variant with explicit catalog ID and parameters.
    pub fn with_id_params(id: i32, spin: Spin, kappa: f64, mu: f64) -> Self {
        Self { id, spin, kappa, mu }
    }

    /// Creates PBEsol exchange ($\mu = 10/81, \kappa = 0.804$)
    pub fn new_pbesol(spin: Spin) -> Self {
        Self {
            id: ids::XC_GGA_X_PBE_SOL,
            spin,
            kappa: 0.804,
            mu: 10.0 / 81.0,
        }
    }

    /// Creates PBE_MOL exchange ($\kappa = 0.804, \mu = 0.27583$)
    pub fn new_pbe_mol(spin: Spin) -> Self {
        Self::with_id_params(ids::XC_GGA_X_PBE_MOL, spin, 0.8040, 0.27583)
    }

    /// Creates APBE exchange ($\kappa = 0.804, \mu = 0.260$)
    pub fn new_apbe(spin: Spin) -> Self {
        Self::with_id_params(ids::XC_GGA_X_APBE, spin, 0.8040, 0.260)
    }

    #[inline(always)]
    fn eval_point_unpolarized(&self, rho: f64, sigma: f64) -> (f64, f64, f64) {
        if rho <= MIN_DENSITY {
            return (0.0, 0.0, 0.0);
        }

        // LDA exchange energy per particle: eps_x0 = -C_x * rho^(1/3)
        let cbrt_rho = rho.powf(ONE_THIRD);
        let eps_x0 = -CX_SLATER * cbrt_rho;

        // k_F = (3*pi^2*rho)^(1/3)
        // s^2 = sigma / (4 * (3*pi^2)^(2/3) * rho^(8/3))
        let factor_s2 = 4.0 * (3.0 * PI * PI).powf(2.0 / 3.0);
        let rho_8_3 = rho.powf(8.0 / 3.0);
        let s2 = if sigma > MIN_GRADIENT {
            sigma / (factor_s2 * rho_8_3)
        } else {
            0.0
        };

        // F_x(s) = 1 + kappa - kappa / (1 + mu * s^2 / kappa)
        let p = self.mu * s2 / self.kappa;
        let denom = 1.0 + p;
        let fx = 1.0 + self.kappa - self.kappa / denom;

        // zk = eps_x0 * Fx
        let zk = eps_x0 * fx;

        // dFx / d(s^2) = mu / denom^2
        let dfx_ds2 = self.mu / (denom * denom);

        // vsigma = d(e_x)/d(sigma) = rho * eps_x0 * (dFx/ds2) * (ds2/dsigma)
        // ds2 / dsigma = 1 / (factor_s2 * rho^(8/3))
        let ds2_dsigma = 1.0 / (factor_s2 * rho_8_3);
        let vsigma = rho * eps_x0 * dfx_ds2 * ds2_dsigma;

        // vrho = d(e_x)/d(rho) = eps_x0 * (4/3 * Fx - 8/3 * s^2 * dfx_ds2)
        let vrho = eps_x0 * (FOUR_THIRDS * fx - (8.0 / 3.0) * s2 * dfx_ds2);

        (zk, vrho, vsigma)
    }
}

impl Functional for PbeExchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.id).unwrap_or(&PBE_X_INFO)
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for PbeExchange {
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
                        let ea = ra * za;
                        let eb = rb * zb;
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
                            let ea = ra * za;
                            let eb = rb * zb;
                            z_out[i] = (ea + eb) / rtot;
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
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        mut v2rho2: Option<&mut [f64]>,
        mut v2rhosigma: Option<&mut [f64]>,
        mut v2sigma2: Option<&mut [f64]>,
    ) {
        let eval_chan = |r_s: f64, s_s: f64| -> Dual2<2> {
            if r_s <= MIN_DENSITY {
                return Dual2::constant(0.0);
            }
            let r = Dual2::<2>::var(r_s, 0);
            let s = Dual2::<2>::var(s_s.max(0.0), 1);
            let r43 = r.powf(4.0 / 3.0);
            let s2 = if s_s > MIN_GRADIENT {
                (s / (r43 * r43)) * X2S_SPIN_SQ
            } else {
                Dual2::constant(0.0)
            };
            let fx = 1.0 + self.kappa - self.kappa / (1.0 + s2 * (self.mu / self.kappa));
            -X_FACTOR_C * r43 * fx
        };

        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    if r <= MIN_DENSITY {
                        if let Some(ref mut v) = v2rho2 { v[i] = 0.0; }
                        if let Some(ref mut v) = v2rhosigma { v[i] = 0.0; }
                        if let Some(ref mut v) = v2sigma2 { v[i] = 0.0; }
                        continue;
                    }
                    let e = eval_chan(0.5 * r, 0.25 * sigma[i]);
                    if let Some(ref mut v) = v2rho2 { v[i] = 0.5 * e.hes[0][0]; }
                    if let Some(ref mut v) = v2rhosigma { v[i] = 0.25 * e.hes[0][1]; }
                    if let Some(ref mut v) = v2sigma2 { v[i] = 0.125 * e.hes[1][1]; }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    if ra + rb <= MIN_DENSITY {
                        if let Some(ref mut v) = v2rho2 { v[3 * i..3 * i + 3].fill(0.0); }
                        if let Some(ref mut v) = v2rhosigma { v[6 * i..6 * i + 6].fill(0.0); }
                        if let Some(ref mut v) = v2sigma2 { v[6 * i..6 * i + 6].fill(0.0); }
                        continue;
                    }
                    let ea = eval_chan(ra, sigma[3 * i]);
                    let eb = eval_chan(rb, sigma[3 * i + 2]);
                    if let Some(ref mut v) = v2rho2 {
                        v[3 * i] = ea.hes[0][0];
                        v[3 * i + 1] = 0.0;
                        v[3 * i + 2] = eb.hes[0][0];
                    }
                    if let Some(ref mut v) = v2rhosigma {
                        v[6 * i] = ea.hes[0][1];
                        v[6 * i + 1] = 0.0;
                        v[6 * i + 2] = 0.0;
                        v[6 * i + 3] = 0.0;
                        v[6 * i + 4] = 0.0;
                        v[6 * i + 5] = eb.hes[0][1];
                    }
                    if let Some(ref mut v) = v2sigma2 {
                        v[6 * i] = ea.hes[1][1];
                        v[6 * i + 1] = 0.0;
                        v[6 * i + 2] = 0.0;
                        v[6 * i + 3] = 0.0;
                        v[6 * i + 4] = 0.0;
                        v[6 * i + 5] = eb.hes[1][1];
                    }
                }
            }
        }
    }
}

pub static PBEINT_X_INFO: FunctionalInfo = FunctionalInfo {
    id: 60,
    codename: "XC_GGA_X_PBEINT",
    name: "PBE for hybrid interfaces",
    family: Family::Gga,
    kind: Kind::Exchange,
    flags: DerivativeFlags {
        exc: true,
        vxc: true,
        fxc: false,
        kxc: false,
        lxc: false,
    },
    references: &["E. Fabiano, L. A. Constantin, and F. Della Sala, Phys. Rev. B 82, 113104 (2010)"],
    doi: &["10.1103/PhysRevB.82.113104"],
};

#[derive(Debug, Clone)]
pub struct PbeintExchange {
    spin: Spin,
    kappa: f64,
    alpha: f64,
    mu_pbe: f64,
    mu_ge: f64,
}

impl PbeintExchange {
    pub fn new(spin: Spin) -> Self {
        Self {
            spin,
            kappa: 0.8040,
            alpha: 0.197,
            mu_pbe: 0.2195149727645171,
            mu_ge: 10.0 / 81.0,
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

        let p = s2;
        let denom_mu = 1.0 + self.alpha * p;
        let mu = self.mu_ge + (self.mu_pbe - self.mu_ge) * self.alpha * p / denom_mu;
        let dmu_dp = (self.mu_pbe - self.mu_ge) * self.alpha / (denom_mu * denom_mu);

        let g = mu * p;
        let dg_dp = dmu_dp * p + mu;

        let denom_f = self.kappa + g;
        let fx = 1.0 + self.kappa * g / denom_f;
        let dfx_dp = (self.kappa / denom_f).powi(2) * dg_dp;

        let zk = eps_x0 * fx;
        let ds2_dsigma = 1.0 / (factor_s2 * rho_8_3);
        let vsigma = rho * eps_x0 * dfx_dp * ds2_dsigma;
        let vrho = eps_x0 * (FOUR_THIRDS * fx - (8.0 / 3.0) * s2 * dfx_dp);

        (zk, vrho, vsigma)
    }
}

impl Functional for PbeintExchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        &PBEINT_X_INFO
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for PbeintExchange {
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
}
