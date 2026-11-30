//! Heyd, Scuseria & Ernzerhof range-separated hybrid functional (XC_HYB_GGA_XC_HSE06, ID = 428)
//!
//! References:
//! - J. Heyd, G. E. Scuseria, and M. Ernzerhof, J. Chem. Phys. 118, 8207 (2003)
//! - J. Heyd, G. E. Scuseria, and M. Ernzerhof, J. Chem. Phys. 124, 219906 (2006)

use crate::gga::{PbeCorrelation, PbeExchange};
use crate::traits::{Functional, GgaFunctional};
use crate::types::{DerivativeFlags, Family, FunctionalInfo, Kind, Spin};

pub static HSE06_INFO: FunctionalInfo = FunctionalInfo {
    id: 428,
    codename: "XC_HYB_GGA_XC_HSE06",
    name: "HSE06 (screened range-separated hybrid)",
    family: Family::HybGga,
    kind: Kind::ExchangeCorrelation,
    flags: DerivativeFlags {
        exc: true,
        vxc: true,
        fxc: false,
        kxc: false,
        lxc: false,
    },
    references: &[
        "J. Heyd, G. E. Scuseria, and M. Ernzerhof, J. Chem. Phys. 118, 8207 (2003)",
        "J. Heyd, G. E. Scuseria, and M. Ernzerhof, J. Chem. Phys. 124, 219906 (2006)",
    ],
    doi: &["10.1063/1.1564060", "10.1063/1.2204597"],
};

#[derive(Debug, Clone)]
pub struct Hse06Hybrid {
    spin: Spin,
    exact_exchange: f64,
    omega: f64,
    pbe_x: PbeExchange,
    pbe_c: PbeCorrelation,
}

impl Hse06Hybrid {
    /// Creates standard HSE06 ($a_x = 0.25, \omega = 0.11$)
    pub fn new(spin: Spin) -> Self {
        Self {
            spin,
            exact_exchange: 0.25,
            omega: 0.11,
            pbe_x: PbeExchange::new(spin),
            pbe_c: PbeCorrelation::new(spin),
        }
    }

    /// Creates HSE03 ($a_x = 0.25, \omega = 0.15$)
    pub fn new_hse03(spin: Spin) -> Self {
        Self {
            spin,
            exact_exchange: 0.25,
            omega: 0.15,
            pbe_x: PbeExchange::new(spin),
            pbe_c: PbeCorrelation::new(spin),
        }
    }

    #[inline(always)]
    pub fn exact_exchange_fraction(&self) -> f64 {
        self.exact_exchange
    }

    #[inline(always)]
    pub fn omega(&self) -> f64 {
        self.omega
    }
}

impl Functional for Hse06Hybrid {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        &HSE06_INFO
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for Hse06Hybrid {
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]) {
        let mut zk_x = vec![0.0; np];
        let mut zk_c = vec![0.0; np];

        self.pbe_x.eval_exc(np, rho, sigma, &mut zk_x);
        self.pbe_c.eval_exc(np, rho, sigma, &mut zk_c);

        let dft_x_factor = 1.0 - self.exact_exchange;
        for i in 0..np {
            zk[i] = dft_x_factor * zk_x[i] + zk_c[i];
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
        let rho_dim = np * self.spin.channels();
        let sigma_dim = np * self.spin.sigma_channels();

        let mut zk_x = zk.as_ref().map(|_| vec![0.0; np]);
        let mut vrho_x = vrho.as_ref().map(|_| vec![0.0; rho_dim]);
        let mut vsigma_x = vsigma.as_ref().map(|_| vec![0.0; sigma_dim]);

        let mut zk_c = zk.as_ref().map(|_| vec![0.0; np]);
        let mut vrho_c = vrho.as_ref().map(|_| vec![0.0; rho_dim]);
        let mut vsigma_c = vsigma.as_ref().map(|_| vec![0.0; sigma_dim]);

        self.pbe_x.eval_exc_vxc(
            np,
            rho,
            sigma,
            zk_x.as_deref_mut(),
            vrho_x.as_deref_mut(),
            vsigma_x.as_deref_mut(),
        );

        self.pbe_c.eval_exc_vxc(
            np,
            rho,
            sigma,
            zk_c.as_deref_mut(),
            vrho_c.as_deref_mut(),
            vsigma_c.as_deref_mut(),
        );

        let dft_x = 1.0 - self.exact_exchange;

        if let (Some(z_out), Some(zx), Some(zc)) = (&mut zk, zk_x, zk_c) {
            for i in 0..np {
                z_out[i] = dft_x * zx[i] + zc[i];
            }
        }

        if let (Some(vr_out), Some(vrx), Some(vrc)) = (&mut vrho, vrho_x, vrho_c) {
            for i in 0..rho_dim {
                vr_out[i] = dft_x * vrx[i] + vrc[i];
            }
        }

        if let (Some(vs_out), Some(vsx), Some(vsc)) = (&mut vsigma, vsigma_x, vsigma_c) {
            for i in 0..sigma_dim {
                vs_out[i] = dft_x * vsx[i] + vsc[i];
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
        unimplemented!("HSE06 fxc not yet implemented");
    }
}
