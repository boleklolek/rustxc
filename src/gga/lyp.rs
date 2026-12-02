//! Lee, Yang & Parr GGA correlation functional (`XC_GGA_C_LYP`, ID = 131)
//!
//! References:
//! - C. Lee, W. Yang, and R. G. Parr, Phys. Rev. B 37, 785 (1988)
//! - B. Miehlich, A. Savin, H. Stoll, and H. Preuss, Chem. Phys. Lett. 157, 200 (1989)

use crate::autodiff::{Dual2, DualVec};
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::MIN_DENSITY;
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
        Self {
            id: ids::XC_GGA_C_LYP,
            spin,
            a,
            b,
            c,
            d,
        }
    }

    #[inline(always)]
    fn cf(&self) -> f64 {
        0.3 * (3.0 * std::f64::consts::PI * std::f64::consts::PI).powf(2.0 / 3.0)
    }

    /// Fast unpolarized LYP energy density $e_c(\rho, \sigma)$ using a single `DualVec<2>` pass
    /// and a single `cbrt()` + `exp()` (zero `powf`).
    #[inline(always)]
    fn eval_unpol_dv(&self, r: DualVec<2>, s: DualVec<2>) -> DualVec<2> {
        let r13 = r.cbrt();
        let r_m13 = r13.recip();
        let den_d = 1.0 + self.d * r_m13;
        let exp_c = (-self.c * r_m13).exp();

        let t1 = -self.a * r / den_d;

        let r2 = r * r;
        let omega = exp_c * r_m13 * r_m13 / (den_d * r2 * r);
        let delta = self.c * r_m13 + self.d * r_m13 / den_d;

        let cf = self.cf();
        // ra = rb = r/2 => ra^(8/3) + rb^(8/3) = 2 * (r/2)^(8/3) = 2^(-5/3) * r^(8/3)
        // 2^(11/3) * cf * 2^(-5/3) * r^(8/3) = 4 * cf * r^2 * r^(2/3)
        let b1_cf = (4.0 * cf) * r2 * (r13 * r13);
        // saa = sbb = s/4, stot = s => b1_grad = (47/18 - 7/18*delta - 5/4 + 1/36*delta - (delta-11)/36) * s
        //   = (47/18 - 5/4 + 11/36 + (-7/18 + 1/36 - 1/36)*delta) * s
        //   = (60/36 - 7/18*delta) * s = (5/3 - 7/18*delta) * s
        let b1_grad = ((5.0 / 3.0) - (7.0 / 18.0) * delta) * s;
        // part1 = (r^2 / 4) * (b1_cf + b1_grad)
        // part2 = (-2/3 * r^2 + 2*(2/3 - 1/4)*r^2/4) * s = (-2/3 + 5/24) * r^2 * s = -11/24 * r^2 * s
        let combined = 0.25 * r2 * (b1_cf + b1_grad) - (11.0 / 24.0) * r2 * s;
        t1 - (self.a * self.b) * omega * combined
    }

    /// Polarized LYP energy density $e_c(\rho_\alpha, \rho_\beta, \sigma_{\alpha\alpha}, \sigma_{\alpha\beta}, \sigma_{\beta\beta})$
    /// in a single `DualVec<5>` pass (zero `powf`, only `cbrt` + `exp`).
    #[inline(always)]
    fn eval_pol_dv(
        &self,
        ra: DualVec<5>,
        rb: DualVec<5>,
        saa: DualVec<5>,
        sab: DualVec<5>,
        sbb: DualVec<5>,
    ) -> DualVec<5> {
        let rtot = ra + rb;
        let r13 = rtot.cbrt();
        let r_m13 = r13.recip();
        let den_d = 1.0 + self.d * r_m13;
        let exp_c = (-self.c * r_m13).exp();

        let t1 = -(4.0 * self.a) * (ra * rb) / (rtot * den_d);

        let rtot2 = rtot * rtot;
        let omega = exp_c * r_m13 * r_m13 / (den_d * rtot2 * rtot);
        let delta = self.c * r_m13 + self.d * r_m13 / den_d;

        let cf = self.cf();
        let stot = saa + 2.0 * sab + sbb;

        let ra_83 = if ra.val > MIN_DENSITY {
            let a13 = ra.cbrt();
            ra * ra * a13 * a13
        } else {
            DualVec::constant(0.0)
        };
        let rb_83 = if rb.val > MIN_DENSITY {
            let b13 = rb.cbrt();
            rb * rb * b13 * b13
        } else {
            DualVec::constant(0.0)
        };
        let b1_cf = (2.0_f64.powf(11.0 / 3.0) * cf) * (ra_83 + rb_83);

        let b1_grad = ((47.0 / 18.0) - (7.0 / 18.0) * delta) * stot
            - (2.5 - (1.0 / 18.0) * delta) * (saa + sbb)
            - ((delta - 11.0) / 9.0) * ((ra / rtot) * saa + (rb / rtot) * sbb);

        let part1 = (ra * rb) * (b1_cf + b1_grad);
        let part2 = -(2.0 / 3.0) * rtot2 * stot
            + ((2.0 / 3.0) * rtot2 - ra * ra) * sbb
            + ((2.0 / 3.0) * rtot2 - rb * rb) * saa;

        t1 - (self.a * self.b) * omega * (part1 + part2)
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
                    let res = self.eval_unpol_dv(
                        DualVec::<2>::var(r, 0),
                        DualVec::<2>::var(sigma[i].max(0.0), 1),
                    );
                    if let Some(ref mut z) = zk { z[i] = res.val / r; }
                    if let Some(ref mut vr) = vrho { vr[i] = res.der[0]; }
                    if let Some(ref mut vs) = vsigma { vs[i] = res.der[1]; }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let rtot = ra + rb;
                    if rtot <= MIN_DENSITY {
                        if let Some(ref mut z) = zk { z[i] = 0.0; }
                        if let Some(ref mut vr) = vrho { vr[2 * i] = 0.0; vr[2 * i + 1] = 0.0; }
                        if let Some(ref mut vs) = vsigma {
                            vs[3 * i] = 0.0;
                            vs[3 * i + 1] = 0.0;
                            vs[3 * i + 2] = 0.0;
                        }
                        continue;
                    }
                    let res = self.eval_pol_dv(
                        DualVec::<5>::var(ra.max(0.0), 0),
                        DualVec::<5>::var(rb.max(0.0), 1),
                        DualVec::<5>::var(sigma[3 * i].max(0.0), 2),
                        DualVec::<5>::var(sigma[3 * i + 1], 3),
                        DualVec::<5>::var(sigma[3 * i + 2].max(0.0), 4),
                    );
                    if let Some(ref mut z) = zk { z[i] = res.val / rtot; }
                    if let Some(ref mut vr) = vrho {
                        vr[2 * i] = res.der[0];
                        vr[2 * i + 1] = res.der[1];
                    }
                    if let Some(ref mut vs) = vsigma {
                        vs[3 * i] = res.der[2];
                        vs[3 * i + 1] = res.der[3];
                        vs[3 * i + 2] = res.der[4];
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
        let cf = self.cf();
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
                    let rv = Dual2::<2>::var(r, 0);
                    let sv = Dual2::<2>::var(sigma[i].max(0.0), 1);
                    let r13 = rv.cbrt();
                    let r_m13 = r13.recip();
                    let den_d = 1.0 + self.d * r_m13;
                    let exp_c = (-self.c * r_m13).exp();
                    let t1 = -self.a * rv / den_d;
                    let r2 = rv * rv;
                    let omega = exp_c * r_m13 * r_m13 / (den_d * r2 * rv);
                    let delta = self.c * r_m13 + self.d * r_m13 / den_d;
                    let b1_cf = (4.0 * cf) * r2 * (r13 * r13);
                    let b1_grad = ((5.0 / 3.0) - (7.0 / 18.0) * delta) * sv;
                    let combined = 0.25 * r2 * (b1_cf + b1_grad) - (11.0 / 24.0) * r2 * sv;
                    let e = t1 - (self.a * self.b) * omega * combined;

                    if let Some(ref mut v) = v2rho2 { v[i] = e.hes[0][0]; }
                    if let Some(ref mut v) = v2rhosigma { v[i] = e.hes[0][1]; }
                    if let Some(ref mut v) = v2sigma2 { v[i] = e.hes[1][1]; }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra_f = rho[2 * i].max(0.0);
                    let rb_f = rho[2 * i + 1].max(0.0);
                    let rtot_f = ra_f + rb_f;
                    if rtot_f <= MIN_DENSITY {
                        if let Some(ref mut v) = v2rho2 { v[3 * i..3 * i + 3].fill(0.0); }
                        if let Some(ref mut v) = v2rhosigma { v[6 * i..6 * i + 6].fill(0.0); }
                        if let Some(ref mut v) = v2sigma2 { v[6 * i..6 * i + 6].fill(0.0); }
                        continue;
                    }
                    let ra = Dual2::<5>::var(ra_f, 0);
                    let rb = Dual2::<5>::var(rb_f, 1);
                    let saa = Dual2::<5>::var(sigma[3 * i].max(0.0), 2);
                    let sab = Dual2::<5>::var(sigma[3 * i + 1], 3);
                    let sbb = Dual2::<5>::var(sigma[3 * i + 2].max(0.0), 4);

                    let rtot = ra + rb;
                    let r13 = rtot.cbrt();
                    let r_m13 = Dual2::constant(1.0) / r13;
                    let den_d = 1.0 + self.d * r_m13;
                    let exp_c = (-self.c * r_m13).exp();
                    let t1 = -(4.0 * self.a) * (ra * rb) / (rtot * den_d);
                    let rtot2 = rtot * rtot;
                    let omega = exp_c * r_m13 * r_m13 / (den_d * rtot2 * rtot);
                    let delta = self.c * r_m13 + self.d * r_m13 / den_d;
                    let stot = saa + 2.0 * sab + sbb;
                    let ra_83 = if ra.val > MIN_DENSITY {
                        let a13 = ra.cbrt();
                        ra * ra * a13 * a13
                    } else {
                        Dual2::constant(0.0)
                    };
                    let rb_83 = if rb.val > MIN_DENSITY {
                        let b13 = rb.cbrt();
                        rb * rb * b13 * b13
                    } else {
                        Dual2::constant(0.0)
                    };
                    let b1_cf = (2.0_f64.powf(11.0 / 3.0) * cf) * (ra_83 + rb_83);
                    let b1_grad = ((47.0 / 18.0) - (7.0 / 18.0) * delta) * stot
                        - (2.5 - (1.0 / 18.0) * delta) * (saa + sbb)
                        - ((delta - 11.0) / 9.0) * ((ra / rtot) * saa + (rb / rtot) * sbb);
                    let part1 = (ra * rb) * (b1_cf + b1_grad);
                    let part2 = -(2.0 / 3.0) * rtot2 * stot
                        + ((2.0 / 3.0) * rtot2 - ra * ra) * sbb
                        + ((2.0 / 3.0) * rtot2 - rb * rb) * saa;
                    let e = t1 - (self.a * self.b) * omega * (part1 + part2);

                    if let Some(ref mut v) = v2rho2 {
                        v[3 * i] = e.hes[0][0];
                        v[3 * i + 1] = e.hes[0][1];
                        v[3 * i + 2] = e.hes[1][1];
                    }
                    if let Some(ref mut v) = v2rhosigma {
                        v[6 * i] = e.hes[0][2];
                        v[6 * i + 1] = e.hes[0][3];
                        v[6 * i + 2] = e.hes[0][4];
                        v[6 * i + 3] = e.hes[1][2];
                        v[6 * i + 4] = e.hes[1][3];
                        v[6 * i + 5] = e.hes[1][4];
                    }
                    if let Some(ref mut v) = v2sigma2 {
                        v[6 * i] = e.hes[2][2];
                        v[6 * i + 1] = e.hes[2][3];
                        v[6 * i + 2] = e.hes[2][4];
                        v[6 * i + 3] = e.hes[3][3];
                        v[6 * i + 4] = e.hes[3][4];
                        v[6 * i + 5] = e.hes[4][4];
                    }
                }
            }
        }
    }
}
