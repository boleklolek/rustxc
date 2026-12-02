//! Perdew 1986 GGA correlation functionals
//!
//! Implements:
//! - `XC_GGA_C_P86` (ID = 132): Perdew 1986 correlation
//! - `XC_GGA_C_P86_FT` (ID = 217): Perdew 1986 with more accurate ftilde parameter
//! - `XC_GGA_C_P86VWN` (ID = 252): Perdew 1986 correlation based on VWN5
//! - `XC_GGA_C_P86VWN_FT` (ID = 253): Perdew 1986 VWN5 with high-precision ftilde
//!
//! References:
//! - J. P. Perdew, Phys. Rev. B 33, 8822 (1986)
//! - J. P. Perdew, Phys. Rev. B 34, 7406 (1986) (Erratum)

use crate::autodiff::DualVec;
use crate::catalog_generated::lookup_info_by_id;
use crate::constants::{MIN_DENSITY, MIN_GRADIENT};
use crate::lda::vwn::vwn5_dv;
use crate::mgga::common::{f_zeta_dv, f_zeta_k_dv, rs_3d_dv};
use crate::traits::{Functional, GgaFunctional};
use crate::types::{FunctionalInfo, Spin};

const AA: f64 = 0.001667;
const BB: f64 = 0.002568;
const MALPHA: f64 = 0.023266;
const MBETA: f64 = 7.389e-6;
const MGAMMA: f64 = 8.723;
const MDELTA: f64 = 0.472;

pub const FTILDE_P86: f64 = 1.745 * 0.11;
pub const FTILDE_P86_FT: f64 = 1.7454151061251239789 * 0.11;

#[inline(always)]
fn pz_kernel_dv<const N: usize>(r: DualVec<N>, para: bool) -> DualVec<N> {
    if r.val >= 1.0 {
        let (gamma, beta1, beta2) = if para {
            (-0.1423, 1.0529, 0.3334)
        } else {
            (-0.0843, 1.3981, 0.2611)
        };
        DualVec::constant(gamma) / (DualVec::constant(1.0) + r.sqrt() * beta1 + r * beta2)
    } else {
        let (a, b, c, d) = if para {
            (0.0311, -0.0480, 0.0020, -0.0116)
        } else {
            (0.01555, -0.0269, 0.0007, -0.0048)
        };
        let lnr = r.ln();
        lnr * a + b + r * lnr * c + r * d
    }
}

#[derive(Debug, Clone)]
pub struct P86Correlation {
    spin: Spin,
    id: i32,
    ftilde: f64,
    pub lda_vwn: bool,
}

impl P86Correlation {
    /// Creates standard Perdew 86 correlation (XC_GGA_C_P86, ID = 132)
    pub fn new(spin: Spin) -> Self {
        Self { spin, id: 132, ftilde: FTILDE_P86, lda_vwn: false }
    }

    /// Creates Perdew 86 correlation with high-precision ftilde (XC_GGA_C_P86_FT, ID = 217)
    pub fn new_ft(spin: Spin) -> Self {
        Self { spin, id: 217, ftilde: FTILDE_P86_FT, lda_vwn: false }
    }

    /// Creates Perdew 86 correlation based on VWN5 (XC_GGA_C_P86VWN, ID = 252)
    pub fn new_vwn(spin: Spin) -> Self {
        Self { spin, id: 252, ftilde: FTILDE_P86, lda_vwn: true }
    }

    /// Creates Perdew 86 correlation based on VWN5 with high-precision ftilde (XC_GGA_C_P86VWN_FT, ID = 253)
    pub fn new_vwn_ft(spin: Spin) -> Self {
        Self { spin, id: 253, ftilde: FTILDE_P86_FT, lda_vwn: true }
    }

    #[inline(always)]
    fn eval_eps_dv<const N: usize>(
        &self,
        rtot: DualVec<N>,
        zeta: DualVec<N>,
        stot: DualVec<N>,
        unpol: bool,
    ) -> DualVec<N> {
        let rs = rs_3d_dv(rtot);
        let f_lda = if self.lda_vwn {
            vwn5_dv(rs, if unpol { DualVec::constant(0.0) } else { zeta })
        } else {
            let ec_para = pz_kernel_dv(rs, true);
            if unpol {
                ec_para
            } else {
                let ec_ferro = pz_kernel_dv(rs, false);
                ec_para + (ec_ferro - ec_para) * f_zeta_dv(zeta)
            }
        };

        if stot.val <= MIN_GRADIENT {
            return f_lda;
        }

        let dd = if unpol {
            DualVec::constant(1.0)
        } else {
            f_zeta_k_dv(zeta).sqrt()
        };

        let rs2 = rs * rs;
        let rs3 = rs2 * rs;
        let cc = DualVec::constant(AA)
            + (DualVec::constant(BB) + rs * MALPHA + rs2 * MBETA)
                / (DualVec::constant(1.0) + rs * MGAMMA + rs2 * MDELTA + rs3 * (1.0e4 * MBETA));
        let ccinf = AA + BB;

        let x1 = stot.sqrt() / rtot.powf(7.0 / 6.0);
        let m_phi = (DualVec::constant(self.ftilde * ccinf) / cc) * x1;
        let h = (x1 * x1) * (-m_phi).exp() * (cc / dd);
        f_lda + h
    }
}

impl Functional for P86Correlation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.id).expect("P86 info exists")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for P86Correlation {
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, sigma, Some(zk), None, None);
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
                    let r = rho[i];
                    if r <= MIN_DENSITY {
                        if let Some(ref mut z) = zk { z[i] = 0.0; }
                        if let Some(ref mut vr) = vrho { vr[i] = 0.0; }
                        if let Some(ref mut vs) = vsigma { vs[i] = 0.0; }
                        continue;
                    }
                    let rv = DualVec::<2>::var(r, 0);
                    let sv = DualVec::<2>::var(sigma[i].max(0.0), 1);
                    let eps = self.eval_eps_dv(rv, DualVec::constant(0.0), sv, true);
                    let e = rv * eps;
                    if let Some(ref mut z) = zk { z[i] = eps.val; }
                    if let Some(ref mut vr) = vrho { vr[i] = e.der[0]; }
                    if let Some(ref mut vs) = vsigma { vs[i] = e.der[1]; }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i].max(0.0);
                    let rb = rho[2 * i + 1].max(0.0);
                    let rtot = ra + rb;
                    if rtot <= MIN_DENSITY {
                        if let Some(ref mut z) = zk { z[i] = 0.0; }
                        if let Some(ref mut vr) = vrho {
                            vr[2 * i] = 0.0;
                            vr[2 * i + 1] = 0.0;
                        }
                        if let Some(ref mut vs) = vsigma {
                            vs[3 * i] = 0.0;
                            vs[3 * i + 1] = 0.0;
                            vs[3 * i + 2] = 0.0;
                        }
                        continue;
                    }
                    let stot = (sigma[3 * i] + 2.0 * sigma[3 * i + 1] + sigma[3 * i + 2]).max(0.0);
                    let rav = DualVec::<3>::var(ra, 0);
                    let rbv = DualVec::<3>::var(rb, 1);
                    let sv = DualVec::<3>::var(stot, 2);
                    let rv = rav + rbv;
                    let zeta = (rav - rbv) / rv;
                    let eps = self.eval_eps_dv(rv, zeta, sv, false);
                    let e = rv * eps;

                    if let Some(ref mut z) = zk { z[i] = eps.val; }
                    if let Some(ref mut vr) = vrho {
                        vr[2 * i] = e.der[0];
                        vr[2 * i + 1] = e.der[1];
                    }
                    if let Some(ref mut vs) = vsigma {
                        let d_s = e.der[2];
                        vs[3 * i] = d_s;
                        vs[3 * i + 1] = 2.0 * d_s;
                        vs[3 * i + 2] = d_s;
                    }
                }
            }
        }
    }
}
