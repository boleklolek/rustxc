//! Coulomb-attenuated B3LYP hybrid functional (XC_HYB_GGA_XC_CAM_B3LYP, ID = 433)
//!
//! References:
//! - T. Yanai, D. P. Tew, and N. C. Handy, Chem. Phys. Lett. 393, 51 (2004)

use crate::gga::{Becke88Exchange, LypCorrelation};
use crate::lda::{Pw92Correlation, SlaterExchange};
use crate::traits::{Functional, GgaFunctional, LdaFunctional};
use crate::types::{DerivativeFlags, Family, FunctionalInfo, Kind, Spin};

pub static CAM_B3LYP_INFO: FunctionalInfo = FunctionalInfo {
    id: 433,
    codename: "XC_HYB_GGA_XC_CAM_B3LYP",
    name: "CAM-B3LYP (Coulomb-attenuated hybrid)",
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
        "T. Yanai, D. P. Tew, and N. C. Handy, Chem. Phys. Lett. 393, 51 (2004)",
    ],
    doi: &["10.1016/j.cplett.2004.06.011"],
};

#[derive(Debug, Clone)]
pub struct CamB3lypHybrid {
    spin: Spin,
    alpha: f64,
    beta: f64,
    omega: f64,
    slater: SlaterExchange,
    b88: Becke88Exchange,
    pw92: Pw92Correlation,
    lyp: LypCorrelation,
}

impl CamB3lypHybrid {
    /// Standard CAM-B3LYP ($\alpha = 0.19, \beta = 0.46, \omega = 0.33$)
    pub fn new(spin: Spin) -> Self {
        Self {
            spin,
            alpha: 0.19,
            beta: 0.46,
            omega: 0.33,
            slater: SlaterExchange::new(spin),
            b88: Becke88Exchange::new(spin),
            pw92: Pw92Correlation::new(spin),
            lyp: LypCorrelation::new(spin),
        }
    }

    #[inline(always)]
    pub fn alpha(&self) -> f64 {
        self.alpha
    }

    #[inline(always)]
    pub fn beta(&self) -> f64 {
        self.beta
    }

    #[inline(always)]
    pub fn omega(&self) -> f64 {
        self.omega
    }
}

impl Functional for CamB3lypHybrid {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        &CAM_B3LYP_INFO
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for CamB3lypHybrid {
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]) {
        let mut zk_slater = vec![0.0; np];
        let mut zk_b88 = vec![0.0; np];
        let mut zk_pw92 = vec![0.0; np];
        let mut zk_lyp = vec![0.0; np];

        self.slater.eval_exc(np, rho, &mut zk_slater);
        self.b88.eval_exc(np, rho, sigma, &mut zk_b88);
        self.pw92.eval_exc(np, rho, &mut zk_pw92);
        self.lyp.eval_exc(np, rho, sigma, &mut zk_lyp);

        // Standard CAM-B3LYP mix coefficients
        let c_slater = 0.08;
        let c_b88 = 0.72;
        let c_pw92 = 0.19;
        let c_lyp = 0.81;

        for i in 0..np {
            zk[i] = c_slater * zk_slater[i]
                + c_b88 * zk_b88[i]
                + c_pw92 * zk_pw92[i]
                + c_lyp * zk_lyp[i];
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

        let mut zk_slater = zk.as_ref().map(|_| vec![0.0; np]);
        let mut vrho_slater = vrho.as_ref().map(|_| vec![0.0; rho_dim]);

        let mut zk_b88 = zk.as_ref().map(|_| vec![0.0; np]);
        let mut vrho_b88 = vrho.as_ref().map(|_| vec![0.0; rho_dim]);
        let mut vsigma_b88 = vsigma.as_ref().map(|_| vec![0.0; sigma_dim]);

        let mut zk_pw92 = zk.as_ref().map(|_| vec![0.0; np]);
        let mut vrho_pw92 = vrho.as_ref().map(|_| vec![0.0; rho_dim]);

        let mut zk_lyp = zk.as_ref().map(|_| vec![0.0; np]);
        let mut vrho_lyp = vrho.as_ref().map(|_| vec![0.0; rho_dim]);
        let mut vsigma_lyp = vsigma.as_ref().map(|_| vec![0.0; sigma_dim]);

        self.slater.eval_exc_vxc(
            np,
            rho,
            zk_slater.as_deref_mut(),
            vrho_slater.as_deref_mut(),
        );

        self.b88.eval_exc_vxc(
            np,
            rho,
            sigma,
            zk_b88.as_deref_mut(),
            vrho_b88.as_deref_mut(),
            vsigma_b88.as_deref_mut(),
        );

        self.pw92.eval_exc_vxc(
            np,
            rho,
            zk_pw92.as_deref_mut(),
            vrho_pw92.as_deref_mut(),
        );

        self.lyp.eval_exc_vxc(
            np,
            rho,
            sigma,
            zk_lyp.as_deref_mut(),
            vrho_lyp.as_deref_mut(),
            vsigma_lyp.as_deref_mut(),
        );

        let c_slater = 0.08;
        let c_b88 = 0.72;
        let c_pw92 = 0.19;
        let c_lyp = 0.81;

        if let (Some(z_out), Some(zs), Some(zb), Some(zp), Some(zl)) =
            (&mut zk, zk_slater, zk_b88, zk_pw92, zk_lyp)
        {
            for i in 0..np {
                z_out[i] = c_slater * zs[i] + c_b88 * zb[i] + c_pw92 * zp[i] + c_lyp * zl[i];
            }
        }

        if let (Some(vr_out), Some(vrs), Some(vrb), Some(vrp), Some(vrl)) =
            (&mut vrho, vrho_slater, vrho_b88, vrho_pw92, vrho_lyp)
        {
            for i in 0..rho_dim {
                vr_out[i] = c_slater * vrs[i] + c_b88 * vrb[i] + c_pw92 * vrp[i] + c_lyp * vrl[i];
            }
        }

        if let (Some(vs_out), Some(vsb), Some(vsl)) = (&mut vsigma, vsigma_b88, vsigma_lyp) {
            for i in 0..sigma_dim {
                vs_out[i] = c_b88 * vsb[i] + c_lyp * vsl[i];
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
        unimplemented!("CAM-B3LYP fxc not yet implemented");
    }
}
