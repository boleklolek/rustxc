//! Batch GGA-6: 16 PBE-family, GAP, SOGGA11, OPTC, and AM05 GGA correlation functionals:
//! - ZPBEINT (61), ZPBESOL (63), ZVPBEINT (557), ZVPBESOL (558)
//! - PBE_VWN (216), Q2D (47), SG4 (534), SCAN_E0 (553)
//! - GAPC (555), GAPLOC (556), ACGGA (39), ACGGAP (176)
//! - SOGGA11 (152), SOGGA11_X (159), OPTC (200), AM05 (135)

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::MIN_DENSITY;
use crate::gga::{eval_gga_from_spin_dual, X2S_SPIN, X2S_SPIN_SQ};
use crate::lda::low_dim::amgb_2d_dual;
use crate::lda::modern_c::PmgbCorrelation;
use crate::lda::vwn::vwn5_dual;
use crate::lda::{f_zeta_dual, opz_pow_dual, rs_3d_dual};
use crate::traits::{Functional, GgaFunctional};
use crate::types::{FunctionalInfo, Spin};

const RS_FACTOR: f64 = 0.6203504908994000166680068120477781673508;
const BETA_PBE: f64 = 0.06672455060314922;

#[inline(always)]
fn gamma_pbe() -> f64 {
    (1.0 - 2.0_f64.ln()) / (PI * PI)
}

#[inline(always)]
fn mphi_dual(z: Dual) -> Dual {
    (opz_pow_dual(z, 2.0 / 3.0) + opz_pow_dual(-z, 2.0 / 3.0)) * 0.5
}

#[inline(always)]
fn tt2_dual(rtot: Dual, z: Dual, stot: Dual) -> Dual {
    // t^2 = sigma_tot / (4 * phi^2 * ks^2 * rho^2), ks^2 = 4 * (3*pi^2*rho)^(1/3) / pi
    let phi = mphi_dual(z);
    let kf = (rtot * (3.0 * PI * PI)).cbrt();
    let ks2 = kf * (4.0 / PI);
    stot / (phi * phi * ks2 * rtot * rtot * 4.0)
}

#[inline(always)]
fn beta_hu_langreth(rs: Dual) -> Dual {
    (rs * 0.1 + 1.0) / (rs * 0.1778 + 1.0) * BETA_PBE
}

#[inline(always)]
fn pbe_h_dual(ec_lda: Dual, phi: Dual, t2: Dual, beta: Dual, gamma: f64) -> Dual {
    let phi3 = phi.powi(3);
    let e_val = (-ec_lda / (phi3 * gamma)).expm1();
    let a = beta / (e_val * gamma);
    let at2 = a * t2;
    let f1 = t2 + at2 * t2;
    let af1 = a * f1;
    let om_g = af1 / (af1 + 1.0);
    phi3 * (om_g * e_val).ln_1p() * gamma
}

#[inline(always)]
fn pw91_c_dual(rtot: Dual, z: Dual, stot: Dual) -> Dual {
    let rs = rs_3d_dual(rtot);
    let ec = PmgbCorrelation::f_pw_dual(rs, z, false);
    let phi = mphi_dual(z);
    let phi3 = phi.powi(3);
    let t2 = tt2_dual(rtot, z, stot);

    let alpha = 0.09;
    let nu = (16.0 / PI) * (3.0 * PI * PI).cbrt();
    let beta = nu * 4.235e-3;
    let c1 = beta * beta / (2.0 * alpha);
    let c2 = 2.0 * alpha / beta;

    let u = -ec * (2.0 * alpha) / (phi3 * (beta * beta));
    let a = Dual::constant(c2) / u.expm1();
    let y = a * t2;
    let sat_defc = Dual::constant(1.0) / (Dual::constant(1.0) + y + y * y);
    let f_plus_h0 = phi3 * (sat_defc * (-u).expm1()).ln_1p() * c1;

    let rs2 = rs * rs;
    let rg_cxc = (Dual::constant(2.568) + rs * 23.266 + rs2 * 0.007389)
        / ((Dual::constant(1.0) + rs * 8.723 + rs2 * 0.472) * 1000.0);
    let c_xc0 = 2.568e-3;
    let c_x = -0.001667;
    let h_a1 = -100.0 * (4.0 / PI) * (4.0 / (9.0 * PI)).cbrt();
    let h1 = (rg_cxc - (c_xc0 + 3.0 * c_x / 7.0))
        * phi3
        * t2
        * (rs * phi.powi(4) * t2 * h_a1).exp()
        * nu;

    f_plus_h0 + h1
}

#[derive(Debug, Clone, Copy)]
enum GgaCorrKind {
    Zpbeint { beta: f64, alpha: f64 },
    Zvpbeint { beta: f64, alpha: f64, omega: f64 },
    PbeVwn,
    Q2d,
    Sg4,
    ScanE0,
    Gapc,
    Gaploc,
    Acgga { mod_rg: bool },
    Sogga11 { a: [f64; 6], b: [f64; 6] },
    Optc,
    Am05,
}

#[derive(Debug, Clone)]
pub struct PbeFamilyCorrelation {
    id: i32,
    spin: Spin,
    kind: GgaCorrKind,
}

impl PbeFamilyCorrelation {
    pub fn from_id(id: i32, spin: Spin) -> Option<Self> {
        let kind = match id {
            ids::XC_GGA_C_ZPBEINT => GgaCorrKind::Zpbeint { beta: 0.052, alpha: 2.4 },
            ids::XC_GGA_C_ZPBESOL => GgaCorrKind::Zpbeint { beta: 0.046, alpha: 4.8 },
            ids::XC_GGA_C_ZVPBEINT => GgaCorrKind::Zvpbeint { beta: 0.052, alpha: 1.0, omega: 4.5 },
            ids::XC_GGA_C_ZVPBESOL => GgaCorrKind::Zvpbeint { beta: 0.046, alpha: 1.8, omega: 4.5 },
            ids::XC_GGA_C_PBE_VWN => GgaCorrKind::PbeVwn,
            ids::XC_GGA_C_Q2D => GgaCorrKind::Q2d,
            ids::XC_GGA_C_SG4 => GgaCorrKind::Sg4,
            ids::XC_GGA_C_SCAN_E0 => GgaCorrKind::ScanE0,
            ids::XC_GGA_C_GAPC => GgaCorrKind::Gapc,
            ids::XC_GGA_C_GAPLOC => GgaCorrKind::Gaploc,
            ids::XC_GGA_C_ACGGA => GgaCorrKind::Acgga { mod_rg: false },
            ids::XC_GGA_C_ACGGAP => GgaCorrKind::Acgga { mod_rg: true },
            ids::XC_GGA_C_SOGGA11 => GgaCorrKind::Sogga11 {
                a: [0.50000, -4.62334, 8.00410, -130.226, 38.2685, 69.5599],
                b: [0.50000, 3.62334, 9.36393, 34.5114, -18.5684, -0.16519],
            },
            ids::XC_GGA_C_SOGGA11_X => GgaCorrKind::Sogga11 {
                a: [0.50000, 78.2439, 25.7211, -13.8830, -9.87375, -14.1357],
                b: [0.50000, -79.2439, 16.3725, 2.08129, 7.50769, -10.1861],
            },
            ids::XC_GGA_C_OPTC => GgaCorrKind::Optc,
            ids::XC_GGA_C_AM05 => GgaCorrKind::Am05,
            _ => return None,
        };
        Some(Self { id, spin, kind })
    }
}

impl Functional for PbeFamilyCorrelation {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(self.id).unwrap() }
    fn spin(&self) -> Spin { self.spin }
}

impl GgaFunctional for PbeFamilyCorrelation {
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
        let gpbe = gamma_pbe();

        eval_gga_from_spin_dual(self.spin, np, rho, sigma, zk, vrho, vsigma, |ra, rb, saa, sab, sbb| {
            let rtot = ra + rb;
            let z = (ra - rb) / rtot;
            let stot = saa + sab * 2.0 + sbb;
            let rs = rs_3d_dual(rtot);
            let phi = mphi_dual(z);
            let t2 = tt2_dual(rtot, z, stot);

            let eps = match kind {
                GgaCorrKind::Zpbeint { beta, alpha } => {
                    let ec = PmgbCorrelation::f_pw_dual(rs, z, true);
                    let fh = pbe_h_dual(ec, phi, t2, Dual::constant(beta), gpbe);
                    let t3 = if t2.val > 0.0 { t2.powf(1.5) } else { Dual::constant(0.0) };
                    let ff = (t3 * phi.ln() * alpha).exp();
                    ec + ff * fh
                }
                GgaCorrKind::Zvpbeint { beta, alpha, omega } => {
                    let ec = PmgbCorrelation::f_pw_dual(rs, z, true);
                    let fh = pbe_h_dual(ec, phi, t2, Dual::constant(beta), gpbe);
                    let nu = if t2.val > 0.0 {
                        t2.sqrt() * phi * (Dual::constant(3.0) / rs).powf(1.0 / 6.0)
                    } else {
                        Dual::constant(0.0)
                    };
                    let z_pow = if z.val.abs() > 1e-12 {
                        (z * z).powf(0.5 * omega)
                    } else {
                        Dual::constant(0.0)
                    };
                    let ff = (-nu.powi(3) * z_pow * alpha).exp();
                    ec + ff * fh
                }
                GgaCorrKind::PbeVwn => {
                    let ec = vwn5_dual(rs, z);
                    let fh = pbe_h_dual(ec, phi, t2, Dual::constant(BETA_PBE), gpbe);
                    ec + fh
                }
                GgaCorrKind::Q2d => {
                    let ec = PmgbCorrelation::f_pw_dual(rs, z, true);
                    let f_pbe = ec + pbe_h_dual(ec, phi, t2, Dual::constant(BETA_PBE), gpbe);
                    let t4 = t2 * t2;
                    let t6 = t4 * t2;
                    let dd = 1e6;
                    let fac = (t4 + t6) / (t6 + dd);
                    let om_fac = (Dual::constant(dd) - t4) / (t6 + dd);
                    let f_2d = if stot.val > 1e-30 {
                        let s_tot = (stot / rtot.powf(8.0 / 3.0)).sqrt() * X2S_SPIN;
                        let rs_2d = rs * s_tot.sqrt() * (1.704 / RS_FACTOR);
                        amgb_2d_dual(rs_2d, z)
                    } else {
                        Dual::constant(0.0)
                    };
                    om_fac * f_pbe + fac * f_2d
                }
                GgaCorrKind::Sg4 => {
                    let ec = PmgbCorrelation::f_pw_dual(rs, z, true);
                    let b0 = 3.0 * 0.26 / (PI * PI);
                    let t_val = if t2.val > 0.0 { t2.sqrt() } else { Dual::constant(0.0) };
                    let beta = Dual::constant(b0) + t_val * (-(-rs * rs).expm1()) * 0.07;
                    let fh = pbe_h_dual(ec, phi, t2, beta, gpbe);
                    let ff = (t_val.powi(3) * phi.ln() * 0.8).exp();
                    ec + ff * fh
                }
                GgaCorrKind::ScanE0 => {
                    let ec = PmgbCorrelation::f_pw_dual(rs, z, true);
                    let beta = beta_hu_langreth(rs);
                    let phi3 = phi.powi(3);
                    let e_val = (-ec / (phi3 * gpbe)).expm1();
                    let a = beta / (e_val * gpbe);
                    let om_g = -(-(a * t2 * 4.0).ln_1p() * 0.25).expm1();
                    ec + phi3 * (om_g * e_val).ln_1p() * gpbe
                }
                GgaCorrKind::Gapc | GgaCorrKind::Gaploc => {
                    const PAR0: [f64; 10] = [
                        0.04953, 1.07924, 0.07928,
                        -2.504e-2, 7.026e-3, -1.268e-3, 1.136e-4, -3.841e-6,
                        0.031091, 0.23878,
                    ];
                    const PAR1: [f64; 10] = [
                        0.0471985, 1.49676, 0.00179054,
                        -3.24091e-2, 9.99978e-3, -1.93483e-3, 1.79118e-4, -6.15798e-6,
                        0.015545, 0.064535,
                    ];
                    let is_loc = matches!(kind, GgaCorrKind::Gaploc);
                    let xt2 = stot / rtot.powf(8.0 / 3.0);
                    let s2_tot = xt2 / (4.0 * (3.0 * PI * PI).powf(2.0 / 3.0));
                    let gap_eps = |z_fix: f64, par: &[f64; 10]| -> Dual {
                        let zc = Dual::constant(z_fix);
                        let ec_lda = PmgbCorrelation::f_pw_dual(rs, zc, false);
                        let rsqrt = rs.sqrt();
                        let eps1 = rs * rsqrt * par[0] / (Dual::constant(1.0) + rsqrt * (Dual::constant(par[1]) + rsqrt * par[2] + rs * par[0]));
                        let rs2 = rs * rs;
                        let rs3 = rs2 * rs;
                        let eps2 = rs3 * (Dual::constant(par[3]) + rs * (Dual::constant(par[4]) + rs * (Dual::constant(par[5]) + rs * (Dual::constant(par[6]) + rs * par[7]))));
                        let cap_c = Dual::constant(par[9]) / rs2;
                        let denom_c = (cap_c * eps1 - ec_lda * ec_lda) * 2.0;
                        let c2 = (ec_lda * eps1 * 2.0 - cap_c * eps2) / denom_c;
                        let c3 = -(eps1 * eps1 * 2.0 - ec_lda * eps2) / denom_c;
                        let c1 = -cap_c * c3;

                        let phi_z = mphi_dual(zc);
                        let gt2 = xt2 * rtot.cbrt() / (phi_z * phi_z * (16.0 * (3.0 / PI).cbrt()));
                        let g_val = if is_loc {
                            let gt3 = if gt2.val > 0.0 { gt2.powf(1.5) } else { Dual::constant(0.0) };
                            let alpha_loc = (gt3 * 3.0 + (6.54613 + 2.0)) / (gt3 + 1.0);
                            if s2_tot.val > 1e-30 {
                                let s_pow = s2_tot.pow_dual(alpha_loc * 0.5);
                                (s_pow * (s2_tot + 14.709046) / (rs2 * (s_pow + 1.0)))
                                    * (0.5 * (9.0 * PI / 4.0).powf(2.0 / 3.0))
                            } else {
                                Dual::constant(0.0)
                            }
                        } else {
                            let bhl = beta_hu_langreth(rs);
                            let h_val = (Dual::constant(30.0) + rs * rs.ln() * gt2 * par[8] / bhl) / (gt2 + 30.0);
                            phi_z.powi(3) * bhl * gt2 * h_val / eps1
                        };
                        (ec_lda + c1 * g_val) / (Dual::constant(1.0) + c2 * g_val + c3 * g_val * g_val)
                    };
                    let e0 = gap_eps(0.0, &PAR0);
                    let e1 = gap_eps(1.0, &PAR1);
                    e0 + f_zeta_dual(z) * (e1 - e0)
                }
                GgaCorrKind::Acgga { mod_rg } => {
                    let ec = PmgbCorrelation::f_pw_dual(rs, z, true);
                    let t_val = if t2.val > 0.0 { t2.sqrt() } else { Dual::constant(0.0) };
                    let pt2 = t2 * (t_val + 4.5) / (t_val * 1.467 + 4.5);
                    let beta = if mod_rg {
                        let f_rg = (Dual::constant(1.0) + rs * (rs * 0.16667 + 1.0) * 0.5)
                            / (Dual::constant(1.0) + rs * (rs * 0.29633 + 1.0) * 0.5);
                        f_rg * BETA_PBE
                    } else {
                        Dual::constant(BETA_PBE)
                    };
                    ec + pbe_h_dual(ec, phi, pt2, beta, gpbe)
                }
                GgaCorrKind::Sogga11 { a, b } => {
                    let ec = PmgbCorrelation::f_pw_dual(rs, z, true);
                    let mbeta = 15.75592 * 0.004235;
                    let malpha = mbeta / (16.0 * 2.0_f64.powf(2.0 / 3.0));
                    let xt2 = stot / rtot.powf(8.0 / 3.0);
                    let yy = -phi * xt2 * malpha / (rs * ec);
                    let f0 = yy / (yy + 1.0);
                    let f1 = -(-yy).expm1();
                    let mut s0 = Dual::constant(a[5]);
                    let mut s1 = Dual::constant(b[5]);
                    for i in (0..5).rev() {
                        s0 = s0 * f0 + a[i];
                        s1 = s1 * f1 + b[i];
                    }
                    ec * (s0 + s1)
                }
                GgaCorrKind::Optc => {
                    let c1 = 1.1015;
                    let c2 = 0.6625;
                    let e_tot = pw91_c_dual(rtot, z, stot);
                    let e_a = if ra.val > MIN_DENSITY {
                        pw91_c_dual(ra, Dual::constant(1.0), saa) * (ra / rtot)
                    } else {
                        Dual::constant(0.0)
                    };
                    let e_b = if rb.val > MIN_DENSITY {
                        pw91_c_dual(rb, Dual::constant(-1.0), sbb) * (rb / rtot)
                    } else {
                        Dual::constant(0.0)
                    };
                    e_tot * c1 + (e_a + e_b) * (c2 - c1)
                }
                GgaCorrKind::Am05 => {
                    let ec = PmgbCorrelation::f_pw_dual(rs, z, true);
                    let alpha = 2.804;
                    let gamma = 0.8098;
                    let ff = |r_s: Dual, s_s: Dual| -> Dual {
                        if r_s.val <= MIN_DENSITY {
                            return Dual::constant(1.0);
                        }
                        let s2 = X2S_SPIN_SQ * s_s / r_s.powf(8.0 / 3.0);
                        (s2 * (gamma * alpha) + 1.0) / (s2 * alpha + 1.0)
                    };
                    let weight = (ra * ff(ra, saa) + rb * ff(rb, sbb)) / rtot;
                    ec * weight
                }
            };
            rtot * eps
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
    }
}
