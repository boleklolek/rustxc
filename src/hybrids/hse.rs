//! Heyd, Scuseria & Ernzerhof range-separated hybrid functional (XC_HYB_GGA_XC_HSE06, ID = 428)
//!
//! References:
//! - J. Heyd, G. E. Scuseria, and M. Ernzerhof, J. Chem. Phys. 118, 8207 (2003)
//! - J. Heyd, G. E. Scuseria, and M. Ernzerhof, J. Chem. Phys. 124, 219906 (2006)

use crate::gga::{PbeCorrelation, WpbehExchange};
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
    wpbeh_full: WpbehExchange,
    wpbeh_sr: WpbehExchange,
    pbe_c: PbeCorrelation,
}

impl Hse06Hybrid {
    /// Creates standard HSE06 ($a_x = 0.25, \omega = 0.11$)
    pub fn new(spin: Spin) -> Self {
        Self::with_params(spin, 0.25, 0.11)
    }

    /// Creates HSE03 ($a_x = 0.25, \omega = 0.10606601717798213$)
    pub fn new_hse03(spin: Spin) -> Self {
        Self::with_params(spin, 0.25, 0.10606601717798213)
    }

    pub fn with_params(spin: Spin, exact_exchange: f64, omega: f64) -> Self {
        Self {
            spin,
            exact_exchange,
            omega,
            wpbeh_full: WpbehExchange::with_omega(spin, 0.0),
            wpbeh_sr: WpbehExchange::with_omega(spin, omega),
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
        let mut zk_full = vec![0.0; np];
        let mut zk_sr = vec![0.0; np];
        let mut zk_c = vec![0.0; np];

        self.wpbeh_full.eval_exc(np, rho, sigma, &mut zk_full);
        self.wpbeh_sr.eval_exc(np, rho, sigma, &mut zk_sr);
        self.pbe_c.eval_exc(np, rho, sigma, &mut zk_c);

        let beta = self.exact_exchange;
        for i in 0..np {
            zk[i] = zk_full[i] - beta * zk_sr[i] + zk_c[i];
        }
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
        let mut zk_full = zk.is_some().then(|| vec![0.0; np]);
        let mut vrho_full = vrho.as_ref().map(|vr| vec![0.0; vr.len()]);
        let mut vsigma_full = vsigma.as_ref().map(|vs| vec![0.0; vs.len()]);

        self.wpbeh_full.eval_exc_vxc(
            np,
            rho,
            sigma,
            zk_full.as_deref_mut(),
            vrho_full.as_deref_mut(),
            vsigma_full.as_deref_mut(),
        );

        let mut zk_sr = zk.is_some().then(|| vec![0.0; np]);
        let mut vrho_sr = vrho.as_ref().map(|vr| vec![0.0; vr.len()]);
        let mut vsigma_sr = vsigma.as_ref().map(|vs| vec![0.0; vs.len()]);

        self.wpbeh_sr.eval_exc_vxc(
            np,
            rho,
            sigma,
            zk_sr.as_deref_mut(),
            vrho_sr.as_deref_mut(),
            vsigma_sr.as_deref_mut(),
        );

        let mut zk_c = zk.is_some().then(|| vec![0.0; np]);
        let mut vrho_c = vrho.as_ref().map(|vr| vec![0.0; vr.len()]);
        let mut vsigma_c = vsigma.as_ref().map(|vs| vec![0.0; vs.len()]);

        self.pbe_c.eval_exc_vxc(
            np,
            rho,
            sigma,
            zk_c.as_deref_mut(),
            vrho_c.as_deref_mut(),
            vsigma_c.as_deref_mut(),
        );

        let beta = self.exact_exchange;

        if let Some(zk_out) = zk {
            let zf = zk_full.unwrap();
            let zs = zk_sr.unwrap();
            let zc = zk_c.unwrap();
            for i in 0..np {
                zk_out[i] = zf[i] - beta * zs[i] + zc[i];
            }
        }

        if let Some(vrho_out) = vrho {
            let vrf = vrho_full.unwrap();
            let vrs = vrho_sr.unwrap();
            let vrc = vrho_c.unwrap();
            for i in 0..vrho_out.len() {
                vrho_out[i] = vrf[i] - beta * vrs[i] + vrc[i];
            }
        }

        if let Some(vsigma_out) = vsigma {
            let vsf = vsigma_full.unwrap();
            let vss = vsigma_sr.unwrap();
            let vsc = vsigma_c.unwrap();
            for i in 0..vsigma_out.len() {
                vsigma_out[i] = vsf[i] - beta * vss[i] + vsc[i];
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
