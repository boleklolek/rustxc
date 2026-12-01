//! Lee, Yang & Parr GGA correlation functional (XC_GGA_C_LYP, ID = 131)
//!
//! References:
//! - C. Lee, W. Yang, and R. G. Parr, Phys. Rev. B 37, 785 (1988)
//! - B. Miehlich, A. Savin, H. Stoll, and H. Preuss, Chem. Phys. Lett. 157, 200 (1989)

use crate::autodiff::Dual;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{MIN_DENSITY, ONE_THIRD};
use crate::gga::eval_gga_from_spin_dual;
use crate::traits::{Functional, GgaFunctional};
use crate::types::{DerivativeFlags, Family, FunctionalInfo, Kind, Spin};

pub static LYP_INFO: FunctionalInfo = FunctionalInfo {
    id: 131,
    codename: "XC_GGA_C_LYP",
    name: "Lee, Yang & Parr correlation",
    family: Family::Gga,
    kind: Kind::Correlation,
    flags: DerivativeFlags {
        exc: true,
        vxc: true,
        fxc: false,
        kxc: false,
        lxc: false,
    },
    references: &[
        "C. Lee, W. Yang, and R. G. Parr, Phys. Rev. B 37, 785 (1988)",
        "B. Miehlich, A. Savin, H. Stoll, and H. Preuss, Chem. Phys. Lett. 157, 200 (1989)",
    ],
    doi: &["10.1103/PhysRevB.37.785", "10.1016/0009-2614(89)87234-3"],
};

#[derive(Debug, Clone)]
pub struct LypCorrelation {
    id: i32,
    spin: Spin,
    a: f64,
    b: f64,
    c: f64,
    d: f64,
}

impl LypCorrelation {
    /// Standard LYP functional ($a = 0.04918, b = 0.132, c = 0.2533, d = 0.349$)
    pub fn new(spin: Spin) -> Self {
        Self {
            id: ids::XC_GGA_C_LYP,
            spin,
            a: 0.04918,
            b: 0.132,
            c: 0.2533,
            d: 0.349,
        }
    }

    /// Thakkar-McCarthy LYP reparametrization (`XC_GGA_C_TM_LYP`, ID = 559)
    pub fn new_tm_lyp(spin: Spin) -> Self {
        Self {
            id: ids::XC_GGA_C_TM_LYP,
            spin,
            a: 0.0393,
            b: 0.21,
            c: 0.41,
            d: 0.15,
        }
    }

    pub fn with_params(spin: Spin, a: f64, b: f64, c: f64, d: f64) -> Self {
        Self { id: ids::XC_GGA_C_LYP, spin, a, b, c, d }
    }

    #[inline(always)]
    fn cf(&self) -> f64 {
        0.3 * (3.0 * std::f64::consts::PI * std::f64::consts::PI).powf(2.0 / 3.0)
    }

    /// Evaluates energy density $e_c(\rho_\alpha, \rho_\beta, \sigma_{\alpha\alpha}, \sigma_{\alpha\beta}, \sigma_{\beta\beta})$
    #[inline(always)]
    fn eval_energy_density_dual(
        &self,
        ra: Dual,
        rb: Dual,
        saa: Dual,
        sab: Dual,
        sbb: Dual,
    ) -> Dual {
        let rtot = ra + rb;
        if rtot.val <= MIN_DENSITY {
            return Dual::constant(0.0);
        }

        let r_m13 = rtot.powf(-ONE_THIRD);
        let den_d = r_m13 * self.d + 1.0;
        let exp_c = (-r_m13 * self.c).exp();

        let t1 = -(ra * rb) * (4.0 * self.a) / (rtot * den_d);

        let omega = (exp_c / den_d) * rtot.powf(-11.0 / 3.0);
        let delta = r_m13 * self.c + (r_m13 * self.d) / den_d;

        let cf = self.cf();
        let stot = saa + sab * 2.0 + sbb;

        let ra_8_3 = if ra.val > MIN_DENSITY { ra.powf(8.0 / 3.0) } else { Dual::constant(0.0) };
        let rb_8_3 = if rb.val > MIN_DENSITY { rb.powf(8.0 / 3.0) } else { Dual::constant(0.0) };
        let b1_cf = (ra_8_3 + rb_8_3) * (2.0_f64.powf(11.0 / 3.0) * cf);

        let b1_grad = (Dual::constant(47.0 / 18.0) - delta * (7.0 / 18.0)) * stot
            - (Dual::constant(2.5) - delta * (1.0 / 18.0)) * (saa + sbb)
            - ((delta - 11.0) / 9.0) * ((ra / rtot) * saa + (rb / rtot) * sbb);

        let part1 = ra * rb * (b1_cf + b1_grad);

        let rtot2 = rtot * rtot;
        let part2 = -rtot2 * stot * (2.0 / 3.0)
            + (rtot2 * (2.0 / 3.0) - ra * ra) * sbb
            + (rtot2 * (2.0 / 3.0) - rb * rb) * saa;

        let t2 = -omega * (part1 + part2) * (self.a * self.b);

        t1 + t2
    }
}

impl Functional for LypCorrelation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.id).unwrap_or(&LYP_INFO)
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for LypCorrelation {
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
        eval_gga_from_spin_dual(self.spin, np, rho, sigma, zk, vrho, vsigma, |ra, rb, saa, sab, sbb| {
            self.eval_energy_density_dual(ra, rb, saa, sab, sbb)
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
        unimplemented!("LYP fxc not yet implemented");
    }
}
