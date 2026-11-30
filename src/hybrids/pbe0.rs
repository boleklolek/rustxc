//! PBE0 (PBEh) hybrid functional (XC_HYB_GGA_XC_PBEH, ID = 406)
//!
//! References:
//! - M. Ernzerhof and G. E. Scuseria, J. Chem. Phys. 110, 5029 (1999)
//! - C. Adamo and V. Barone, J. Chem. Phys. 110, 6158 (1999)

use crate::gga::{PbeCorrelation, PbeExchange};
use crate::traits::{Functional, GgaFunctional};
use crate::types::{DerivativeFlags, Family, FunctionalInfo, Kind, Spin};

pub static PBE0_INFO: FunctionalInfo = FunctionalInfo {
    id: 406,
    codename: "XC_HYB_GGA_XC_PBEH",
    name: "PBE0 (PBEh hybrid)",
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
        "M. Ernzerhof and G. E. Scuseria, J. Chem. Phys. 110, 5029 (1999)",
        "C. Adamo and V. Barone, J. Chem. Phys. 110, 6158 (1999)",
    ],
    doi: &["10.1063/1.478401", "10.1063/1.478522"],
};

#[derive(Debug, Clone)]
pub struct Pbe0Hybrid {
    spin: Spin,
    exact_exchange: f64,
    pbe_x: PbeExchange,
    pbe_c: PbeCorrelation,
}

impl Pbe0Hybrid {
    /// Creates standard PBE0 hybrid ($a_x = 0.25$)
    pub fn new(spin: Spin) -> Self {
        Self {
            spin,
            exact_exchange: 0.25,
            pbe_x: PbeExchange::new(spin),
            pbe_c: PbeCorrelation::new(spin),
        }
    }

    /// Creates PBE0 with custom exact exchange fraction (e.g. PBE50 with $a_x = 0.50$)
    pub fn with_exx(spin: Spin, exx: f64) -> Self {
        Self {
            spin,
            exact_exchange: exx,
            pbe_x: PbeExchange::new(spin),
            pbe_c: PbeCorrelation::new(spin),
        }
    }

    /// Fraction of Hartree-Fock exact exchange required by the SCF solver
    #[inline(always)]
    pub fn exact_exchange_fraction(&self) -> f64 {
        self.exact_exchange
    }
}

impl Functional for Pbe0Hybrid {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        &PBE0_INFO
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for Pbe0Hybrid {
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
        unimplemented!("PBE0 fxc not yet implemented");
    }
}
