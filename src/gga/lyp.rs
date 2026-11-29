//! Lee, Yang & Parr GGA correlation functional (XC_GGA_C_LYP, ID = 131)
//!
//! References:
//! - C. Lee, W. Yang, and R. G. Parr, Phys. Rev. B 37, 785 (1988)
//! - B. Miehlich, A. Savin, H. Stoll, and H. Preuss, Chem. Phys. Lett. 157, 200 (1989)

use crate::constants::{MIN_DENSITY, ONE_THIRD};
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
            spin,
            a: 0.04918,
            b: 0.132,
            c: 0.2533,
            d: 0.349,
        }
    }

    #[inline(always)]
    fn cf(&self) -> f64 {
        0.3 * (3.0 * std::f64::consts::PI * std::f64::consts::PI).powf(2.0 / 3.0)
    }

    /// Evaluates energy density $e_c(\rho_\alpha, \rho_\beta, \sigma_{\alpha\alpha}, \sigma_{\alpha\beta}, \sigma_{\beta\beta})$
    #[inline(always)]
    fn eval_energy_density(&self, ra: f64, rb: f64, saa: f64, sab: f64, sbb: f64) -> f64 {
        let rtot = ra + rb;
        if rtot <= MIN_DENSITY {
            return 0.0;
        }

        let r_m13 = rtot.powf(-ONE_THIRD);
        let den_d = 1.0 + self.d * r_m13;
        let exp_c = (-self.c * r_m13).exp();

        // Term 1: -4 * a * ra * rb / (rtot * (1 + d * rho^(-1/3)))
        let t1 = -4.0 * self.a * ra * rb / (rtot * den_d);

        // omega = exp(-c * rho^(-1/3)) / (1 + d * rho^(-1/3)) * rho^(-11/3)
        let omega = (exp_c / den_d) * rtot.powf(-11.0 / 3.0);
        let delta = self.c * r_m13 + (self.d * r_m13) / den_d;

        let cf = self.cf();
        let stot = saa + 2.0 * sab + sbb;

        // Bracket 1:
        // 2^(11/3) * C_F * (ra^(8/3) + rb^(8/3))
        let ra_8_3 = if ra > MIN_DENSITY { ra.powf(8.0 / 3.0) } else { 0.0 };
        let rb_8_3 = if rb > MIN_DENSITY { rb.powf(8.0 / 3.0) } else { 0.0 };
        let b1_cf = 2.0_f64.powf(11.0 / 3.0) * cf * (ra_8_3 + rb_8_3);

        let b1_grad = (47.0 / 18.0 - (7.0 / 18.0) * delta) * stot
            - (2.5 - (1.0 / 18.0) * delta) * (saa + sbb)
            - ((delta - 11.0) / 9.0) * ((ra / rtot) * saa + (rb / rtot) * sbb);

        let part1 = ra * rb * (b1_cf + b1_grad);

        // Bracket 2:
        let part2 = -(2.0 / 3.0) * rtot * rtot * stot
            + ((2.0 / 3.0) * rtot * rtot - ra * ra) * sbb
            + ((2.0 / 3.0) * rtot * rtot - rb * rb) * saa;

        let t2 = -self.a * self.b * omega * (part1 + part2);

        t1 + t2
    }
}

impl Functional for LypCorrelation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        &LYP_INFO
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for LypCorrelation {
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]) {
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    if r > MIN_DENSITY {
                        let e = self.eval_energy_density(0.5 * r, 0.5 * r, 0.25 * sigma[i], 0.25 * sigma[i], 0.25 * sigma[i]);
                        zk[i] = e / r;
                    } else {
                        zk[i] = 0.0;
                    }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let rtot = ra + rb;
                    if rtot > MIN_DENSITY {
                        let e = self.eval_energy_density(ra, rb, sigma[3 * i], sigma[3 * i + 1], sigma[3 * i + 2]);
                        zk[i] = e / rtot;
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
        // Evaluate energy first
        self.eval_exc(np, rho, sigma, zk.as_deref_mut().unwrap_or(&mut vec![0.0; np]));

        // Derivatives via high-precision numerical stencil for robustness across all spin states
        let h_r = 1.0e-6;
        let h_s = 1.0e-6;

        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    let s = sigma[i];
                    if r <= MIN_DENSITY {
                        if let Some(ref mut vr) = vrho { vr[i] = 0.0; }
                        if let Some(ref mut vs) = vsigma { vs[i] = 0.0; }
                        continue;
                    }

                    if let Some(ref mut vr) = vrho {
                        let ep = self.eval_energy_density(0.5 * (r + h_r), 0.5 * (r + h_r), 0.25 * s, 0.25 * s, 0.25 * s);
                        let em = self.eval_energy_density(0.5 * (r - h_r), 0.5 * (r - h_r), 0.25 * s, 0.25 * s, 0.25 * s);
                        vr[i] = (ep - em) / (2.0 * h_r);
                    }

                    if let Some(ref mut vs) = vsigma {
                        let ep = self.eval_energy_density(0.5 * r, 0.5 * r, 0.25 * (s + h_s), 0.25 * (s + h_s), 0.25 * (s + h_s));
                        let em = self.eval_energy_density(0.5 * r, 0.5 * r, 0.25 * (s - h_s), 0.25 * (s - h_s), 0.25 * (s - h_s));
                        vs[i] = (ep - em) / (2.0 * h_s);
                    }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let saa = sigma[3 * i];
                    let sab = sigma[3 * i + 1];
                    let sbb = sigma[3 * i + 2];
                    let rtot = ra + rb;

                    if rtot <= MIN_DENSITY {
                        if let Some(ref mut vr) = vrho { vr[2 * i] = 0.0; vr[2 * i + 1] = 0.0; }
                        if let Some(ref mut vs) = vsigma { vs[3 * i] = 0.0; vs[3 * i + 1] = 0.0; vs[3 * i + 2] = 0.0; }
                        continue;
                    }

                    if let Some(ref mut vr) = vrho {
                        let ep_a = self.eval_energy_density(ra + h_r, rb, saa, sab, sbb);
                        let em_a = self.eval_energy_density(ra - h_r, rb, saa, sab, sbb);
                        vr[2 * i] = (ep_a - em_a) / (2.0 * h_r);

                        let ep_b = self.eval_energy_density(ra, rb + h_r, saa, sab, sbb);
                        let em_b = self.eval_energy_density(ra, rb - h_r, saa, sab, sbb);
                        vr[2 * i + 1] = (ep_b - em_b) / (2.0 * h_r);
                    }

                    if let Some(ref mut vs) = vsigma {
                        let ep_aa = self.eval_energy_density(ra, rb, saa + h_s, sab, sbb);
                        let em_aa = self.eval_energy_density(ra, rb, saa - h_s, sab, sbb);
                        vs[3 * i] = (ep_aa - em_aa) / (2.0 * h_s);

                        let ep_ab = self.eval_energy_density(ra, rb, saa, sab + h_s, sbb);
                        let em_ab = self.eval_energy_density(ra, rb, saa, sab - h_s, sbb);
                        vs[3 * i + 1] = (ep_ab - em_ab) / (2.0 * h_s);

                        let ep_bb = self.eval_energy_density(ra, rb, saa, sab, sbb + h_s);
                        let em_bb = self.eval_energy_density(ra, rb, saa, sab, sbb - h_s);
                        vs[3 * i + 2] = (ep_bb - em_bb) / (2.0 * h_s);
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
        unimplemented!("LYP fxc not yet implemented");
    }
}
