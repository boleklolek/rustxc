//! Colle-Salvetti meta-GGA correlation functional (XC_MGGA_C_CS, ID = 72)
//!
//! Reference:
//! - R. Colle and O. Salvetti, Theor. Chim. Acta 37, 329 (1975)
//! - C. Lee, W. Yang, and R. G. Parr, Phys. Rev. B 37, 785 (1988)

use crate::autodiff::DualVec;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::MIN_DENSITY;
use crate::mgga::common::{enforce_fhc_pol, enforce_fhc_unpol};
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

const CS_A: f64 = -0.04918;
const CS_B: f64 = 0.132;
const CS_C: f64 = 0.2533;
const CS_D: f64 = 0.349;

#[derive(Debug, Clone)]
pub struct CsCorrelation {
    spin: Spin,
}

impl CsCorrelation {
    pub fn new(spin: Spin) -> Self {
        Self { spin }
    }

    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    fn eval_energy_dv<const N: usize>(
        ra: DualVec<N>,
        rb: DualVec<N>,
        stot: DualVec<N>,
        la: DualVec<N>,
        lb: DualVec<N>,
        ta: DualVec<N>,
        tb: DualVec<N>,
    ) -> DualVec<N> {
        let rtot = ra + rb;
        let rr = rtot.powf(-1.0 / 3.0);
        let omz2 = (ra * rb * 4.0) / (rtot * rtot);
        let ltot = la + lb;
        let r83 = rtot.powf(8.0 / 3.0);
        let r53 = rtot.powf(5.0 / 3.0);

        let thf_a = (ra / rtot) * (ta - la * 0.125) / r53;
        let thf_b = (rb / rtot) * (tb - lb * 0.125) / r53;
        let t_vw = (stot / r83 - ltot / r53) * 0.125;

        let inner = (thf_a + thf_b - t_vw) * (-rr * CS_C).exp() * (2.0 * CS_B) + 1.0;
        rtot * (omz2 * CS_A / (rr * CS_D + 1.0) * inner)
    }
}

impl Functional for CsCorrelation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(ids::XC_MGGA_C_CS).expect("XC_MGGA_C_CS info exists")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for CsCorrelation {
    fn eval_exc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        lapl: Option<&[f64]>,
        tau: &[f64],
        zk: &mut [f64],
    ) {
        self.eval_exc_vxc(np, rho, sigma, lapl, tau, Some(zk), None, None, None, None);
    }

    fn eval_exc_vxc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        lapl: Option<&[f64]>,
        tau: &[f64],
        mut zk: Option<&mut [f64]>,
        mut vrho: Option<&mut [f64]>,
        mut vsigma: Option<&mut [f64]>,
        mut vlapl: Option<&mut [f64]>,
        mut vtau: Option<&mut [f64]>,
    ) {
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    if r <= MIN_DENSITY {
                        if let Some(ref mut z) = zk { z[i] = 0.0; }
                        if let Some(ref mut vr) = vrho { vr[i] = 0.0; }
                        if let Some(ref mut vs) = vsigma { vs[i] = 0.0; }
                        if let Some(ref mut vl) = vlapl { vl[i] = 0.0; }
                        if let Some(ref mut vt) = vtau { vt[i] = 0.0; }
                        continue;
                    }
                    let t = tau[i];
                    let l = lapl.map_or(0.0, |v| v[i]);
                    let s = enforce_fhc_unpol(r, sigma[i], t);

                    let rv = DualVec::<4>::var(r, 0);
                    let sv = DualVec::<4>::var(s, 1);
                    let lv = DualVec::<4>::var(l, 2);
                    let tv = DualVec::<4>::var(t, 3);

                    let rs = rv * 0.5;
                    let ls = lv * 0.5;
                    let ts = tv * 0.5;
                    let e = Self::eval_energy_dv(rs, rs, sv, ls, ls, ts, ts);

                    if let Some(ref mut z) = zk { z[i] = e.val / r; }
                    if let Some(ref mut vr) = vrho { vr[i] = e.der[0]; }
                    if let Some(ref mut vs) = vsigma { vs[i] = e.der[1]; }
                    if let Some(ref mut vl) = vlapl { vl[i] = e.der[2]; }
                    if let Some(ref mut vt) = vtau { vt[i] = e.der[3]; }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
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
                        if let Some(ref mut vl) = vlapl {
                            vl[2 * i] = 0.0;
                            vl[2 * i + 1] = 0.0;
                        }
                        if let Some(ref mut vt) = vtau {
                            vt[2 * i] = 0.0;
                            vt[2 * i + 1] = 0.0;
                        }
                        continue;
                    }
                    let (la, lb) = lapl.map_or((0.0, 0.0), |v| (v[2 * i], v[2 * i + 1]));
                    let (ta, tb) = (tau[2 * i], tau[2 * i + 1]);
                    let (saa, sab, sbb) = enforce_fhc_pol(
                        ra,
                        rb,
                        sigma[3 * i],
                        sigma[3 * i + 1],
                        sigma[3 * i + 2],
                        ta,
                        tb,
                    );
                    let stot = saa + 2.0 * sab + sbb;

                    let e = Self::eval_energy_dv(
                        DualVec::<7>::var(ra, 0),
                        DualVec::<7>::var(rb, 1),
                        DualVec::<7>::var(stot, 2),
                        DualVec::<7>::var(la, 3),
                        DualVec::<7>::var(lb, 4),
                        DualVec::<7>::var(ta, 5),
                        DualVec::<7>::var(tb, 6),
                    );

                    if let Some(ref mut z) = zk { z[i] = e.val / rtot; }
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
                    if let Some(ref mut vl) = vlapl {
                        vl[2 * i] = e.der[3];
                        vl[2 * i + 1] = e.der[4];
                    }
                    if let Some(ref mut vt) = vtau {
                        vt[2 * i] = e.der[5];
                        vt[2 * i + 1] = e.der[6];
                    }
                }
            }
        }
    }
}
