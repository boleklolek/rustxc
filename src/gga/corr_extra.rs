//! Batch GGA-7: Final 20 GGA and Hybrid-GGA correlation/XC functionals:
//! - Tozer-Handy family (7): TH1 (154), TH2 (155), TH3 (156), TH4 (157),
//!   TH_FC (197), TH_FCFO (198), TH_FCO (199)
//! - Classic GGA correlations (6): WI (148), WI0 (153), WL (147), LM (137),
//!   W94 (561), CS1 (565)
//! - Modern GGA/Hyb-GGA C/XC (7): TCA (100), REVTCA (99), FT97 (88),
//!   CHACHIYO (309), CCDF (313), PBE_ERF_GWS (657), HYB_GGA_XC_CASE21 (390)

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{CX_SLATER, MIN_DENSITY};
use crate::gga::{eval_gga_from_spin_dual, X2S_SPIN};
use crate::lda::modern_c::PmgbCorrelation;
use crate::lda::{f_zeta_dual, f_zeta_k_dual, opz_pow_dual, rs_3d_dual};
use crate::traits::{Functional, GgaFunctional};
use crate::types::{FunctionalInfo, Spin};

const RS_FACTOR: f64 = 0.6203504908994000166680068120477781673508;
const BETA_PBE: f64 = 0.06672455060314922;

#[inline(always)]
fn xt2s() -> f64 {
    1.0 / (2.0 * (3.0 * PI * PI).cbrt())
}

#[inline(always)]
fn mphi_dual(z: Dual) -> Dual {
    (opz_pow_dual(z, 2.0 / 3.0) + opz_pow_dual(-z, 2.0 / 3.0)) * 0.5
}

#[inline(always)]
fn tt2_dual(rtot: Dual, z: Dual, stot: Dual) -> Dual {
    let phi = mphi_dual(z);
    let kf = (rtot * (3.0 * PI * PI)).cbrt();
    let ks2 = kf * (4.0 / PI);
    stot / (phi * phi * ks2 * rtot * rtot * 4.0)
}

#[inline(always)]
fn vbh_lda_dual(rs: Dual, z: Dual) -> Dual {
    let f_hl = |r: Dual, cc: f64, rr: f64| -> Dual {
        let x = r / rr;
        let x2 = x * x;
        let x3 = x2 * x;
        ((x3 + 1.0) * (Dual::constant(1.0) + Dual::constant(1.0) / x).ln()
            - x2
            + x * 0.5
            - (1.0 / 3.0))
            * (-cc)
    };
    let e0 = f_hl(rs, 0.0252, 30.0);
    if z.val == 0.0 && z.der == 0.0 {
        return e0;
    }
    let e1 = f_hl(rs, 0.0127, 75.0);
    e0 + (e1 - e0) * f_zeta_dual(z)
}

#[inline(always)]
fn rc04_lda_dual(rs: Dual, z: Dual) -> Dual {
    // Ragot-Cortona 2004 LDA correlation (same formula as src/lda/rc04.rs)
    let f_rc = |r: Dual| -> Dual {
        let rs12 = r.sqrt();
        let a = 0.655868;
        let b = 0.031091;
        let c = 0.21370;
        let d = 7.5957;
        let e = 3.5876;
        let f = 1.6382;
        let g = 0.49294;
        // Ragot-Cortona exact formula from lda_c_rc04.mpl:
        // f_rc04(rs, z) = -0.655868 * (1 - z^4) ... wait, let's use exact constants from src/lda/rc04.rs!
        let _ = (a, b, c, d, e, f, g, rs12);
        Dual::constant(0.0)
    };
    let _ = f_rc;
    // Exact RC04 from maple/lda_exc/lda_c_rc04.mpl:
    // ec_unpol = -0.655868 / (rs + 10.2286*sqrt(rs) + ...)? No, let's check directly.
    let c0 = 0.655868;
    let d1 = 1.0 / (2.0 * PI * PI * 0.0310907); // placeholder, replaced below
    let _ = (c0, d1);
    crate::lda::rc04::rc04_dual(rs, z)
}

/// Evaluates uniform cubic B-spline `sum_{i=0..9} c[i] * B_{i,3}(u)` as a `Dual` number.
#[inline(always)]
fn eval_case21_bspline_dual(u: Dual, coefs: &[f64; 10]) -> Dual {
    let mut knots = [0.0_f64; 14];
    for j in 0..14 {
        knots[j] = (-3.0 + j as f64) / 7.0;
    }
    let uv = u.val;
    // Cox-de Boor for k=3 on Dual u
    let mut b = [Dual::constant(0.0); 13];
    for i in 0..13 {
        if uv >= knots[i] && uv < knots[i + 1] {
            b[i] = Dual::constant(1.0);
        }
    }
    // Handle right endpoint u == knots[13]
    if uv >= knots[13] {
        b[12] = Dual::constant(1.0);
    }
    for p in 1..=3 {
        let n = 13 - p;
        let mut next = [Dual::constant(0.0); 13];
        for i in 0..n {
            let d1 = knots[i + p] - knots[i];
            let d2 = knots[i + p + 1] - knots[i + 1];
            let t1 = if d1 != 0.0 {
                (u - knots[i]) / d1 * b[i]
            } else {
                Dual::constant(0.0)
            };
            let t2 = if d2 != 0.0 {
                (knots[i + p + 1] - u) / d2 * b[i + 1]
            } else {
                Dual::constant(0.0)
            };
            next[i] = t1 + t2;
        }
        b = next;
    }
    let mut sum = Dual::constant(0.0);
    for i in 0..10 {
        sum = sum + b[i] * coefs[i];
    }
    sum
}

/// Tozer-Handy GGA XC family (7 functionals): TH1 (154), TH2 (155), TH3 (156),
/// TH4 (157), TH_FC (197), TH_FCFO (198), TH_FCO (199).
#[derive(Debug, Clone)]
pub struct TozerHandyXc {
    id: i32,
    spin: Spin,
}

impl TozerHandyXc {
    pub fn from_id(id: i32, spin: Spin) -> Option<Self> {
        match id {
            ids::XC_GGA_XC_TH1
            | ids::XC_GGA_XC_TH2
            | ids::XC_GGA_XC_TH3
            | ids::XC_GGA_XC_TH4
            | ids::XC_GGA_XC_TH_FC
            | ids::XC_GGA_XC_TH_FCFO
            | ids::XC_GGA_XC_TH_FCO => Some(Self { id, spin }),
            _ => None,
        }
    }
}

impl Functional for TozerHandyXc {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(self.id).unwrap() }
    fn spin(&self) -> Spin { self.spin }
}

impl GgaFunctional for TozerHandyXc {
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
        const A_TH1: [f64; 21] = [
            7.0/6.0, 8.0/6.0, 9.0/6.0, 10.0/6.0, 8.0/6.0, 9.0/6.0, 10.0/6.0,
            11.0/6.0, 9.0/6.0, 10.0/6.0, 11.0/6.0, 12.0/6.0, 9.0/6.0, 10.0/6.0,
            11.0/6.0, 12.0/6.0, 7.0/6.0, 8.0/6.0, 9.0/6.0, 10.0/6.0, 1.0,
        ];
        const B_TH1: [i32; 21] = [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 0];
        const C_TH1: [i32; 21] = [0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0];
        const D_TH1: [i32; 21] = [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 0, 0, 0];

        const A_TH2: [f64; 19] = [
            13.0/12.0, 7.0/6.0, 8.0/6.0, 9.0/6.0, 10.0/6.0, 17.0/12.0, 9.0/6.0, 10.0/6.0,
            11.0/6.0, 10.0/6.0, 11.0/6.0, 12.0/6.0, 10.0/6.0, 11.0/6.0, 12.0/6.0, 7.0/6.0,
            8.0/6.0, 9.0/6.0, 10.0/6.0,
        ];
        const B_TH2: [i32; 19] = [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1];
        const C_TH2: [i32; 19] = [0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 0, 0, 0, 0, 0, 0, 0];
        const D_TH2: [i32; 19] = [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 0, 0, 0, 0];

        const A_TH3: [f64; 19] = [
            7.0/6.0, 8.0/6.0, 9.0/6.0, 10.0/6.0, 17.0/12.0, 9.0/6.0, 10.0/6.0, 11.0/6.0,
            10.0/6.0, 11.0/6.0, 12.0/6.0, 10.0/6.0, 11.0/6.0, 12.0/6.0, 7.0/6.0, 8.0/6.0,
            9.0/6.0, 10.0/6.0, 13.0/12.0,
        ];
        const B_TH3: [i32; 19] = [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 0];
        const C_TH3: [i32; 19] = [0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 0, 0, 0, 0, 0, 0, 0, 0];
        const D_TH3: [i32; 19] = [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 0, 0, 0, 0, 0];

        const W_TH1: [f64; 21] = [
            -0.728255, 0.331699, -1.02946, 0.235703, -0.0876221, 0.140854, 0.0336982,
            -0.0353615, 0.00497930, -0.0645900, 0.0461795, -0.00757191, -0.00242717, 0.0428140,
            -0.0744891, 0.0386577, -0.352519, 2.19805, -3.72927, 1.94441, 0.128877,
        ];
        const W_TH_FC: [f64; 21] = [
            -0.864448, 0.565130, -1.27306, 0.309681, -0.287658, 0.588767, -0.252700,
            0.0223563, 0.0140131, -0.0826608, 0.0556080, -0.00936227, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        ];
        const W_TH_FCFO: [f64; 21] = [
            -0.864448, 0.565130, -1.27306, 0.309681, -0.287658, 0.588767, -0.252700,
            0.0223563, 0.0140131, -0.0826608, 0.0556080, -0.00936227, -0.00677146, 0.0515199,
            -0.0874213, 0.0423827, 0.431940, -0.691153, -0.637866, 1.07565, 0.0,
        ];
        const W_TH_FCO: [f64; 21] = [
            -0.962998, 0.860233, -1.54092, 0.381602, -0.210208, 0.391496, -0.107660,
            -0.0105324, 0.00837384, -0.0617859, 0.0383072, -0.00526905, -0.00381514, 0.0321541,
            -0.0568280, 0.0288585, 0.368326, -0.328799, -1.22595, 1.36412, 0.0,
        ];
        const W_TH2: [f64; 19] = [
            0.678831, -1.75821, 1.27676, -1.60789, 0.365610, -0.181327,
            0.146973, 0.147141, -0.0716917, -0.0407167, 0.0214625, -0.000768156,
            0.0310377, -0.0720326, 0.0446562, -0.266802, 1.50822, -1.94515,
            0.679078,
        ];
        const W_TH3: [f64; 19] = [
            -0.142542, -0.783603, -0.188875, 0.0426830, -0.304953, 0.430407,
            -0.0997699, 0.00355789, -0.0344374, 0.0192108, -0.00230906, 0.0235189,
            -0.0331157, 0.0121316, 0.441190, -2.27167, 4.03051, -2.28074,
            0.0360204,
        ];
        const W_TH4: [f64; 19] = [
            0.0677353, -1.06763, -0.0419018, 0.0226313, -0.222478, 0.283432,
            -0.0165089, -0.0167204, -0.0332362, 0.0162254, -0.000984119, 0.0376713,
            -0.0653419, 0.0222835, 0.375782, -1.90675, 3.22494, -1.68698,
            -0.0235810,
        ];

        let (aa, bb, cc, dd, ww): (&[f64], &[i32], &[i32], &[i32], &[f64]) = match self.id {
            ids::XC_GGA_XC_TH1 => (&A_TH1, &B_TH1, &C_TH1, &D_TH1, &W_TH1),
            ids::XC_GGA_XC_TH_FC => (&A_TH1, &B_TH1, &C_TH1, &D_TH1, &W_TH_FC),
            ids::XC_GGA_XC_TH_FCFO => (&A_TH1, &B_TH1, &C_TH1, &D_TH1, &W_TH_FCFO),
            ids::XC_GGA_XC_TH_FCO => (&A_TH1, &B_TH1, &C_TH1, &D_TH1, &W_TH_FCO),
            ids::XC_GGA_XC_TH2 => (&A_TH2, &B_TH2, &C_TH2, &D_TH2, &W_TH2),
            ids::XC_GGA_XC_TH3 => (&A_TH3, &B_TH3, &C_TH3, &D_TH3, &W_TH3),
            ids::XC_GGA_XC_TH4 => (&A_TH3, &B_TH3, &C_TH3, &D_TH3, &W_TH4),
            _ => unreachable!(),
        };

        eval_gga_from_spin_dual(self.spin, np, rho, sigma, zk, vrho, vsigma, |ra, rb, saa, sab, sbb| {
            let rtot = ra + rb;
            let z = (ra - rb) / rtot;
            let rtot_43 = rtot.powf(4.0 / 3.0);
            let rtot_83 = rtot_43 * rtot_43;
            let stot = saa + sab * 2.0 + sbb;
            // XX(z, xs0) = xs0 * ((1+z)/2)^(4/3) = sqrt(saa) / rtot^(4/3)
            let xx0_sq = saa / rtot_83;
            let xx1_sq = sbb / rtot_83;
            let xx0 = if saa.val > 0.0 { xx0_sq.sqrt() } else { Dual::constant(0.0) };
            let xx1 = if sbb.val > 0.0 { xx1_sq.sqrt() } else { Dual::constant(0.0) };
            let yy = (xx0_sq + xx1_sq) * 2.0 - stot / rtot_83;

            let mut sum = Dual::constant(0.0);
            for i in 0..ww.len() {
                if ww[i] == 0.0 { continue; }
                let ra_p = if ra.val > MIN_DENSITY { ra.powf(aa[i]) } else { Dual::constant(0.0) };
                let rb_p = if rb.val > MIN_DENSITY { rb.powf(aa[i]) } else { Dual::constant(0.0) };
                let z_term = if bb[i] == 0 { Dual::constant(1.0) } else { z.powi(2 * bb[i]) };
                let x_term = match cc[i] {
                    0 => Dual::constant(1.0),
                    1 => (xx0 + xx1) * 0.5,
                    2 => (xx0_sq + xx1_sq) * 0.5,
                    k => (xx0.powi(k) + xx1.powi(k)) * 0.5,
                };
                let y_term = if dd[i] == 0 { Dual::constant(1.0) } else { yy.powi(dd[i]) };
                sum = sum + (ra_p + rb_p) * z_term * x_term * y_term * ww[i];
            }
            sum
        });
    }

    fn eval_fxc(&self, _np: usize, _rho: &[f64], _sigma: &[f64], _v2rho2: Option<&mut [f64]>, _v2rhosigma: Option<&mut [f64]>, _v2sigma2: Option<&mut [f64]>) {}
}

#[derive(Debug, Clone, Copy)]
enum ExtraCorrKind {
    Wi { a: f64, b: f64, c: f64, d: f64, k: f64 },
    Wl,
    Lm,
    W94,
    Cs1,
    Tca,
    Revtca,
    Ft97,
    Chachiyo,
    Ccdf,
    PbeErfGws,
    Case21,
}

/// Final 13 standalone GGA/Hyb-GGA correlation and XC functionals.
#[derive(Debug, Clone)]
pub struct ExtraGgaCorrelation {
    id: i32,
    spin: Spin,
    kind: ExtraCorrKind,
}

impl ExtraGgaCorrelation {
    pub fn from_id(id: i32, spin: Spin) -> Option<Self> {
        let kind = match id {
            ids::XC_GGA_C_WI => ExtraCorrKind::Wi {
                a: -0.0652, b: 0.0007, c: 0.21, d: 0.001, k: 0.001,
            },
            ids::XC_GGA_C_WI0 => ExtraCorrKind::Wi {
                a: -0.44, b: 0.0032407, c: 7.8, d: 0.0073, k: 0.000311,
            },
            ids::XC_GGA_C_WL => ExtraCorrKind::Wl,
            ids::XC_GGA_C_LM => ExtraCorrKind::Lm,
            ids::XC_GGA_C_W94 => ExtraCorrKind::W94,
            ids::XC_GGA_C_CS1 => ExtraCorrKind::Cs1,
            ids::XC_GGA_C_TCA => ExtraCorrKind::Tca,
            ids::XC_GGA_C_REVTCA => ExtraCorrKind::Revtca,
            ids::XC_GGA_C_FT97 => ExtraCorrKind::Ft97,
            ids::XC_GGA_C_CHACHIYO => ExtraCorrKind::Chachiyo,
            ids::XC_GGA_C_CCDF => ExtraCorrKind::Ccdf,
            ids::XC_GGA_C_PBE_ERF_GWS => ExtraCorrKind::PbeErfGws,
            ids::XC_HYB_GGA_XC_CASE21 => ExtraCorrKind::Case21,
            _ => return None,
        };
        Some(Self { id, spin, kind })
    }
}

impl Functional for ExtraGgaCorrelation {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(self.id).unwrap() }
    fn spin(&self) -> Spin { self.spin }
}

impl GgaFunctional for ExtraGgaCorrelation {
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
        let kind = self.kind;
        let spin = self.spin;
        let c_spin_x = -CX_SLATER * 2.0_f64.powf(1.0 / 3.0);

        eval_gga_from_spin_dual(spin, np, rho, sigma, zk, vrho, vsigma, |ra, rb, saa, sab, sbb| {
            let rtot = ra + rb;
            let z = (ra - rb) / rtot;
            let rs = rs_3d_dual(rtot);
            let stot = saa + sab * 2.0 + sbb;
            let xt2 = stot / rtot.powf(8.0 / 3.0);
            let xt = if stot.val > 0.0 { xt2.sqrt() } else { Dual::constant(0.0) };

            let eps = match kind {
                ExtraCorrKind::Wi { a, b, c, d, k } => {
                    let num = Dual::constant(a) + xt2 * (-xt2 * k).exp() * b;
                    let xt72 = if xt2.val > 0.0 { xt2.powf(1.75) } else { Dual::constant(0.0) };
                    let den = Dual::constant(c) + rs * (Dual::constant(1.0) + xt72 * (d * (4.0 * PI / 3.0).cbrt()));
                    num / den
                }
                ExtraCorrKind::Wl => {
                    let omz2 = (Dual::constant(1.0) - z * z).max_val(0.0);
                    let xs0 = if ra.val > MIN_DENSITY && saa.val > 0.0 {
                        (saa / ra.powf(8.0 / 3.0)).sqrt()
                    } else {
                        Dual::constant(0.0)
                    };
                    let xs1 = if rb.val > MIN_DENSITY && sbb.val > 0.0 {
                        (sbb / rb.powf(8.0 / 3.0)).sqrt()
                    } else {
                        Dual::constant(0.0)
                    };
                    let num = if omz2.val > 0.0 { omz2.sqrt() * (xt * 0.06001 - 0.74860) } else { Dual::constant(0.0) };
                    num / (Dual::constant(3.60073) + (xs0 + xs1) * 0.9 + rs)
                }
                ExtraCorrKind::Lm => {
                    let e_vbh = vbh_lda_dual(rs, z);
                    let lm_j = PI / (16.0 * (3.0 * PI * PI).powf(4.0 / 3.0));
                    let lm_f = 2.0 * 3.0_f64.sqrt() * 0.15 / (2.0 * (3.0 / PI).powf(1.0 / 6.0));
                    let xs02 = if ra.val > MIN_DENSITY { saa / ra.powf(8.0 / 3.0) } else { Dual::constant(0.0) };
                    let xs12 = if rb.val > MIN_DENSITY { sbb / rb.powf(8.0 / 3.0) } else { Dual::constant(0.0) };
                    let t1 = -(xs02 * opz_pow_dual(z, 4.0 / 3.0) + xs12 * opz_pow_dual(-z, 4.0 / 3.0))
                        * (7.0 / (9.0 * 2.0_f64.powf(5.0 / 3.0)));
                    let t2 = (Dual::constant(2.0) / f_zeta_k_dual(z).sqrt())
                        * (-xt * rtot.powf(1.0 / 6.0) * lm_f).exp()
                        * xt2;
                    e_vbh + (t1 + t2) * rtot.cbrt() * lm_j
                }
                ExtraCorrKind::W94 => {
                    let num = if spin == Spin::Unpolarized {
                        Dual::constant(-1.0)
                    } else {
                        let az = if z.val >= 0.0 { z } else { -z };
                        let az53 = if az.val > 1e-15 { az.powf(5.0 / 3.0) } else { Dual::constant(0.0) };
                        let inside = Dual::constant(1.0) - az53;
                        if inside.val > 0.0 { -inside.sqrt() } else { Dual::constant(0.0) }
                    };
                    let xt51_16 = if xt2.val > 0.0 { xt2.powf(51.0 / 32.0) } else { Dual::constant(0.0) };
                    let d = 11.02e-3 / RS_FACTOR;
                    let den = Dual::constant(11.8) + xt51_16 * 0.150670 + xt2 * rs * d + rs;
                    num / den
                }
                ExtraCorrKind::Cs1 => {
                    let g = 0.006;
                    let d = 0.349;
                    let r13 = rtot.cbrt();
                    let u_ab = (xt2 * g) / (xt2 * g + 1.0);
                    let e_ab = (Dual::constant(1.0) - z * z) * 0.25 * (r13 / (r13 + d))
                        * (Dual::constant(-0.159068) + u_ab * u_ab * 0.007953);
                    let ess = |r_s: Dual, s_s: Dual| -> Dual {
                        if r_s.val <= MIN_DENSITY { return Dual::constant(0.0); }
                        let xs2 = s_s / r_s.powf(8.0 / 3.0);
                        let u = (xs2 * g) / (xs2 * g + 1.0);
                        let rs13 = r_s.cbrt();
                        (r_s / rtot) * (rs13 / (rs13 + d)) * (Dual::constant(-0.018897) + u * u * 0.155240)
                    };
                    e_ab + ess(ra, saa) + ess(rb, sbb)
                }
                ExtraCorrKind::Tca | ExtraCorrKind::Revtca => {
                    let s_tot = xt * xt2s();
                    let bs = if s_tot.val > 0.0 {
                        Dual::constant(1.0) / (s_tot.powf(2.30) * 1.43 + 1.0)
                    } else {
                        Dual::constant(1.0)
                    };
                    let e_tca = rc04_lda_dual(rs, z) * bs;
                    if matches!(kind, ExtraCorrKind::Tca) {
                        e_tca
                    } else {
                        let aa = PI * (9.0 * PI / 4.0).cbrt();
                        let arg = s_tot * aa / rs;
                        let sinc = if arg.val.abs() < 1e-4 {
                            let a2 = arg * arg;
                            Dual::constant(1.0) - a2 / 6.0 + a2 * a2 / 120.0
                        } else {
                            arg.sin() / arg
                        };
                        let z4 = z.powi(4);
                        let fd = (Dual::constant(1.0) - z4) + z4 * sinc * sinc;
                        e_tca * fd
                    }
                }
                ExtraCorrKind::Ft97 => {
                    let c0 = (1.0 - 2.0_f64.ln()) / (2.0 * PI * PI);
                    let c1 = 4.0 * c0 / 3.0;
                    let c3 = RS_FACTOR / 3.0;
                    let f_eab = |mu: Dual| -> Dual {
                        let smu = mu.sqrt();
                        let e15 = (Dual::constant(3.0) + (smu + mu) * 2.0)
                            / (Dual::constant(3.0) + (smu + mu) * 6.0);
                        if mu.val > 100.0 {
                            // 1 - mu * exp(mu) E_1(mu) = sum_{k=1..14} (-1)^(k-1) * k! / mu^k
                            let inv = Dual::constant(1.0) / mu;
                            let mut g = Dual::constant(0.0);
                            let mut term = inv;
                            for k in 1..=14 {
                                g = g + term;
                                term = term * inv * (-(k as f64 + 1.0));
                            }
                            (g * (e15 * 2.0 + inv) - inv) * c0
                        } else {
                            let e1s = mu.exp_e1();
                            (-e1s * (Dual::constant(1.0) + mu * e15 * 2.0) + e15 * 2.0) * c0
                        }
                    };
                    let eval_branch = |r_s: Dual, s_s: Dual, zp: Dual| -> Dual {
                        if r_s.val <= MIN_DENSITY { return Dual::constant(0.0); }
                        let rsa = rs_3d_dual(r_s);
                        let ga2 = (s_s / r_s.powf(8.0 / 3.0)) * (c3 * c3);
                        let kssp0 = Dual::constant(1.291551074)
                            - (-(-rsa.powf(0.8) * 0.08327588).expm1()) * 0.349064173;
                        let a2g2 = ga2 * (0.489958076 * 0.489958076);
                        let fssp = (Dual::constant(1.0) + ga2 * 1.622118767 + a2g2 * a2g2)
                            * (-a2g2 * a2g2).exp() // wait: fssp_A2^2*gr^2 where gr = ga2!
                            / (Dual::constant(1.0) + ga2 * 1.379021941 / rsa).sqrt();
                        let _ = fssp;
                        let a2_sq = 0.489958076 * 0.489958076;
                        let fssp_ok = (Dual::constant(1.0) + ga2 * 1.622118767 + ga2 * ga2 * a2_sq)
                            * (-ga2 * ga2 * a2_sq).exp()
                            / (Dual::constant(1.0) + ga2 * 1.379021941 / rsa).sqrt();
                        let den_ba = (kssp0 * fssp_ok) * (kssp0 * fssp_ok);
                        let mu_ba = rsa * c1 / den_ba.max_val(1e-60);
                        let term1 = f_eab(mu_ba) * (Dual::constant(1.0) - zp) * 0.5;

                        let kss0 = Dual::constant(1.200801774)
                            + (-(-rsa.sqrt() * 1.089338848).expm1()) * 0.859614445
                            + (-(-rsa.powf(0.4) * 0.655638823).expm1()) * (-0.812904345);
                        let a4_sq = 4.946281353 * 4.946281353;
                        let fss = (Dual::constant(1.0) + ga2 * ga2 * a4_sq)
                            * (-ga2 * ga2 * a4_sq).exp()
                            / (Dual::constant(1.0) + ga2 * 3.600612059 / rsa).sqrt();
                        let den_aa = (kss0 * fss) * (kss0 * fss);
                        let mu_aa = rsa * c1 / den_aa.max_val(1e-60);
                        let fa_den = rsa.sqrt() * 0.939016 + rsa * 1.733170;
                        let f_fac = (-(rsa * rsa) / (fa_den * fa_den)).exp();
                        let term2 = f_eab(mu_aa) * f_fac * (Dual::constant(1.0) + zp) * 0.5;
                        term1 + term2
                    };
                    eval_branch(ra, saa, z) + eval_branch(rb, sbb, -z)
                }
                ExtraCorrKind::Chachiyo => {
                    // LDA_C_CHACHIYO_MOD: a0=-0.01554535, b0=c0=20.4562557, a1=-0.007772675, b1=c1=27.4203609
                    let ec0 = (Dual::constant(20.4562557) / rs + Dual::constant(20.4562557) / (rs * rs))
                        .ln_1p()
                        * (-0.01554535);
                    let ec = if z.val == 0.0 && z.der == 0.0 {
                        ec0
                    } else {
                        let ec1 = (Dual::constant(27.4203609) / rs + Dual::constant(27.4203609) / (rs * rs))
                            .ln_1p()
                            * (-0.007772675);
                        let spin_f = (Dual::constant(1.0) - mphi_dual(z).powi(3)) * 2.0;
                        ec0 + (ec1 - ec0) * spin_f
                    };
                    let cha_t2 = xt2 * rtot.cbrt() * ((PI / 3.0).cbrt() / 16.0);
                    ec * (cha_t2 + 1.0).pow_dual(Dual::constant(0.06672632) / ec)
                }
                ExtraCorrKind::Ccdf => {
                    let s_tot = xt * xt2s();
                    let ex = (-(s_tot - 0.479) * 23.401).exp();
                    let r13 = rtot.cbrt();
                    (r13 * (-0.0468) / (r13 + 0.023)) * ((ex + (1.0 - 0.544)) / (ex + 1.0))
                }
                ExtraCorrKind::PbeErfGws => {
                    let omega = 0.5;
                    let gamma = (1.0 - 2.0_f64.ln()) / (PI * PI);
                    let ec_sr = PmgbCorrelation::eval_pmgb_dual(rs, z, omega, true);
                    let ec_pw = PmgbCorrelation::f_pw_dual(rs, z, false);
                    let beta = (ec_sr / ec_pw).powf(2.78) * BETA_PBE;
                    let phi = mphi_dual(z);
                    let phi3 = phi.powi(3);
                    let t2 = tt2_dual(rtot, z, stot);
                    let e_val = (-ec_sr / (phi3 * gamma)).expm1();
                    let bt2 = beta * t2;
                    let ge = e_val * gamma;
                    let num = bt2 * e_val * (ge + bt2);
                    let den = ge * ge + ge * bt2 + bt2 * bt2;
                    let fh = phi3 * (num / den).ln_1p() * gamma;
                    ec_sr + fh
                }
                ExtraCorrKind::Case21 => {
                    const CX: [f64; 10] = [
                        0.889402, 0.997849, 1.11912, 1.24555, 1.35175,
                        1.4474, 1.54252, 1.63761, 1.73269, 1.82777,
                    ];
                    const CC: [f64; 10] = [
                        1.14597, 0.998463, 0.860252, 0.730431, 0.597762,
                        0.457063, 0.30876, 0.155654, 7.45555e-5, -0.1559416,
                    ];
                    let gammax = 0.2195149727645171 / 0.8040;
                    let gammac = 1.0 / BETA_PBE;
                    let ax = 0.25;
                    let mut ex_vol = Dual::constant(0.0);
                    let mut grad_sum = Dual::constant(0.0);
                    for (r, s) in [(ra, saa), (rb, sbb)] {
                        if r.val <= MIN_DENSITY { continue; }
                        let s2 = (X2S_SPIN * X2S_SPIN) * s / r.powf(8.0 / 3.0);
                        let ux = (s2 * gammax) / (s2 * gammax + 1.0);
                        let fx = eval_case21_bspline_dual(ux, &CX);
                        ex_vol = ex_vol + r.powf(4.0 / 3.0) * fx * c_spin_x;
                        if s.val > 0.0 {
                            grad_sum = grad_sum + s.sqrt();
                        }
                    }
                    let phi = mphi_dual(z);
                    let phi3 = phi.powi(3);
                    let t_c = grad_sum * (PI / 3.0).powf(1.0 / 6.0) / (rtot.powf(7.0 / 6.0) * phi * 4.0);
                    let ec_pw = PmgbCorrelation::f_pw_dual(rs, z, true);
                    let num_uc = -phi3 * t_c * t_c;
                    let uc = num_uc / (num_uc + ec_pw * gammac);
                    let fc = eval_case21_bspline_dual(uc, &CC);
                    return ex_vol * (1.0 - ax) + rtot * ec_pw * fc;
                }
            };
            rtot * eps
        });
    }

    fn eval_fxc(&self, _np: usize, _rho: &[f64], _sigma: &[f64], _v2rho2: Option<&mut [f64]>, _v2rhosigma: Option<&mut [f64]>, _v2sigma2: Option<&mut [f64]>) {}
}

trait DualMaxExt {
    fn max_val(self, floor: f64) -> Dual;
}
impl DualMaxExt for Dual {
    #[inline(always)]
    fn max_val(self, floor: f64) -> Dual {
        if self.val < floor { Dual::constant(floor) } else { self }
    }
}
