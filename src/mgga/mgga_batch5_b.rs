//! Batch MGGA-5 Group B (5 XC functionals):
//! - `XC_MGGA_XC_B97M_V` (254)
//! - `XC_HYB_MGGA_XC_WB97M_V` (531)
//! - `XC_MGGA_XC_B98` (598)
//! - `XC_HYB_MGGA_XC_GAS22` (658)
//! - `XC_HYB_MGGA_XC_COACH` (771)

use std::f64::consts::PI;

use crate::autodiff::DualVec;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{K_FACTOR_C, MIN_DENSITY, X_FACTOR_C};
use crate::lda::pw92::{PARAMS_PW, PARAMS_PW_MOD};
use crate::mgga::common::{
    attenuation_erf_dv, eval_mgga_c_dualvec, eval_mgga_from_spin_dualvec, f_zeta_dv, g_pw92_dv,
    mphi_dv, pw92_mod_dv, rs_3d_dv,
};
use crate::mgga::tpss_tm_x::m_one_minus_recexp_dv;
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

const PBE_BETA: f64 = 0.06672455060314922;
const PBE_GAMMA: f64 = (1.0 - std::f64::consts::LN_2) / (PI * PI);

const COACH_CX: [(f64, usize, i32); 30] = [
    (0.7080650005052257, 0, 0),
    (5.973423554868972, 0, 2),
    (-17.33477136180401, 0, 3),
    (25.0, 0, 5),
    (-13.303231846931668, 0, 7),
    (-0.20577489944575586, 1, 0),
    (-0.10779574940300828, 2, 0),
    (5.491317004106042, 2, 2),
    (-6.658515516611359, 2, 3),
    (1.839797240566924, 3, 1),
    (-7.509521330876057, 3, 2),
    (18.654513589197446, 3, 3),
    (-12.139029019506687, 3, 4),
    (0.20195969717314624, 4, 0),
    (0.2600717991008879, 5, 0),
    (-3.463397249605392, 5, 2),
    (3.75514691066743, 5, 3),
    (0.2402820743898442, 6, 0),
    (-0.8660852096125707, 6, 1),
    (0.10480172805257999, 7, 0),
    (-0.5657722952687481, 7, 1),
    (-0.43586821950068677, 8, 1),
    (0.9891478454228174, 8, 4),
    (-0.09350557083826855, 9, 0),
    (0.2557276229171211, 9, 1),
    (-0.7171538898115716, 9, 2),
    (-0.034948386270515386, 10, 0),
    (-0.03464312342837082, 11, 0),
    (0.20050993281346377, 11, 1),
    (-0.3773473250434576, 11, 2),
];

const COACH_CSS: [(f64, usize, i32); 20] = [
    (-0.3039405655250467, 0, 0),
    (-1.2900096158738523, 0, 1),
    (17.715459474491766, 0, 4),
    (-13.929080028872658, 0, 7),
    (-1.8711635396581212, 1, 0),
    (-10.122833804966692, 1, 1),
    (22.05988705553151, 1, 2),
    (-1.8278556540465263, 2, 0),
    (6.994998018578696, 2, 1),
    (-8.349141007699943, 2, 4),
    (-2.226676731002602, 3, 1),
    (-2.7311170048590196, 3, 2),
    (-1.4633617968363573, 5, 0),
    (-0.8348281349925031, 7, 0),
    (0.4818154118907339, 8, 0),
    (-3.3444231176840256, 8, 1),
    (6.986341349369924, 8, 2),
    (14.980984577715752, 8, 3),
    (-25.0, 8, 4),
    (1.5676639733349753, 11, 3),
];

const COACH_COS: [(f64, usize, usize); 23] = [
    (2.0330833570991405, 0, 0),
    (-3.071472897617402, 0, 5),
    (-1.9671740896453935, 0, 7),
    (-3.124170248419258, 1, 0),
    (7.594716450411337, 1, 1),
    (4.618674090063557, 2, 4),
    (2.572431599509026, 3, 7),
    (-1.120055362237976, 4, 4),
    (-2.5762282779751264, 4, 7),
    (-1.4299548850828665, 5, 1),
    (-20.76844377770899, 5, 4),
    (25.0, 5, 5),
    (-22.533887529213906, 5, 6),
    (9.590467389102345, 5, 7),
    (4.4188486804036184, 6, 4),
    (4.293474773028771, 8, 4),
    (-1.5286479621022213, 9, 2),
    (2.3555422987546892, 9, 7),
    (0.7896380110221484, 10, 0),
    (-1.9225815901087469, 10, 3),
    (2.229310613916473, 11, 1),
    (-1.5811003317333285, 11, 6),
    (1.1456216634190832, 11, 7),
];

#[inline(always)]
fn legendre_12<const N: usize>(x: DualVec<N>) -> [DualVec<N>; 12] {
    let mut p = [DualVec::constant(0.0); 12];
    p[0] = DualVec::constant(1.0);
    p[1] = x;
    for k in 2..12 {
        let kf = k as f64;
        p[k] = ((2.0 * kf - 1.0) * x * p[k - 1] - (kf - 1.0) * p[k - 2]) / kf;
    }
    p
}

#[inline(always)]
fn mgga_w_dv<const N: usize>(ts: DualVec<N>) -> DualVec<N> {
    (K_FACTOR_C - ts) / (K_FACTOR_C + ts)
}

#[inline(always)]
fn b97mv_wx_os_dv<const N: usize>(ts0: DualVec<N>, ts1: DualVec<N>) -> DualVec<N> {
    let p0 = ts0 / (K_FACTOR_C + ts0);
    let p1 = ts1 / (K_FACTOR_C + ts1);
    (p0 * mgga_w_dv(ts1) + p1 * mgga_w_dv(ts0)) / (p0 + p1)
}

#[inline(always)]
fn b97_u_dv<const N: usize>(gamma: f64, xs2: DualVec<N>) -> DualVec<N> {
    let gx = gamma * xs2;
    gx / (1.0 + gx)
}

/// Evaluates `B97M_V`, `WB97M_V`, or `GAS22` total energy density `f = rho * exc`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MggaBatch5XcVariant {
    B97mV,
    Wb97mV,
    Coach,
    Gas22,
    B98,
}

impl MggaBatch5XcVariant {
    pub fn id(self) -> i32 {
        match self {
            Self::B97mV => ids::XC_MGGA_XC_B97M_V,
            Self::Wb97mV => ids::XC_HYB_MGGA_XC_WB97M_V,
            Self::Coach => ids::XC_HYB_MGGA_XC_COACH,
            Self::Gas22 => ids::XC_HYB_MGGA_XC_GAS22,
            Self::B98 => ids::XC_HYB_MGGA_XC_B98,
        }
    }
}

#[derive(Debug, Clone)]
pub struct MggaBatch5Xc {
    spin: Spin,
    variant: MggaBatch5XcVariant,
}

impl MggaBatch5Xc {
    pub fn new(spin: Spin, variant: MggaBatch5XcVariant) -> Self {
        Self { spin, variant }
    }

    pub fn from_id(id: i32, spin: Spin) -> Option<Self> {
        let variant = match id {
            ids::XC_MGGA_XC_B97M_V => MggaBatch5XcVariant::B97mV,
            ids::XC_HYB_MGGA_XC_WB97M_V => MggaBatch5XcVariant::Wb97mV,
            ids::XC_HYB_MGGA_XC_COACH => MggaBatch5XcVariant::Coach,
            ids::XC_HYB_MGGA_XC_GAS22 => MggaBatch5XcVariant::Gas22,
            ids::XC_HYB_MGGA_XC_B98 => MggaBatch5XcVariant::B98,
            _ => return None,
        };
        Some(Self::new(spin, variant))
    }
}

#[inline(always)]
fn eval_b97mv_family_dv<const N: usize>(
    ra: DualVec<N>,
    rb: DualVec<N>,
    saa: DualVec<N>,
    sbb: DualVec<N>,
    ta: DualVec<N>,
    tb: DualVec<N>,
    variant: MggaBatch5XcVariant,
) -> DualVec<N> {
    let rtot = ra + rb;
    let z = (ra - rb) / rtot;
    let rs = rs_3d_dv(rtot);

    let (gamma_x, gamma_ss, gamma_os, omega_opt) = match variant {
        MggaBatch5XcVariant::B97mV => (0.004, 0.2, 0.006, None),
        MggaBatch5XcVariant::Wb97mV => (0.004, 0.2, 0.006, Some(0.3)),
        MggaBatch5XcVariant::Gas22 => (0.003840616724010807, 0.46914023462026644, 0.006, Some(0.3)),
        _ => unreachable!(),
    };

    let eval_gx = |xs2: DualVec<N>, ts: DualVec<N>| -> DualVec<N> {
        let w = mgga_w_dv(ts);
        let u = b97_u_dv(gamma_x, xs2);
        match variant {
            MggaBatch5XcVariant::B97mV => {
                1.0 + 1.308 * u + 1.901 * u * u + 0.416 * w + 3.070 * w * u
            }
            MggaBatch5XcVariant::Wb97mV => 0.85 + 1.007 * u + 0.259 * w,
            MggaBatch5XcVariant::Gas22 => {
                0.862139736374172 + 0.936993691972698 * u + 0.317533683085033 * w
            }
            _ => unreachable!(),
        }
    };

    let eval_gss = |xs2: DualVec<N>, ts: DualVec<N>| -> DualVec<N> {
        let w = mgga_w_dv(ts);
        let u = b97_u_dv(gamma_ss, xs2);
        let u2 = u * u;
        let w2 = w * w;
        match variant {
            MggaBatch5XcVariant::B97mV => {
                1.0 - 1.855 * u2 - 5.668 * w - 20.497 * w2 * w * u2 - 20.364 * w2 * w2 * u2
            }
            MggaBatch5XcVariant::Wb97mV => {
                0.443 - 1.437 * u2 * u2 - 4.535 * w - 3.39 * w2 + 4.278 * w2 * w2 * u2 * u
            }
            MggaBatch5XcVariant::Gas22 => {
                let u6 = u2 * u2 * u2;
                u - 4.10753796482853 * w
                    - 5.24218990333846 * w2
                    - 1.76643208454076 * u6
                    + 7.5380689617542 * w2 * w2 * u6
            }
            _ => unreachable!(),
        }
    };

    let eval_gos = |xs02: DualVec<N>, xs12: DualVec<N>, ts0: DualVec<N>, ts1: DualVec<N>| -> DualVec<N> {
        let w = b97mv_wx_os_dv(ts0, ts1);
        let p_avg = 0.5 * (xs02 + xs12);
        match variant {
            MggaBatch5XcVariant::B97mV => {
                let u = b97_u_dv(gamma_os, p_avg);
                let u2 = u * u;
                1.0 + 1.573 * u - 6.298 * u2 * u + 2.535 * w - 6.427 * w * w * w * u2
            }
            MggaBatch5XcVariant::Wb97mV => {
                let u = b97_u_dv(gamma_os, p_avg);
                let w2 = w * w;
                let w6 = w2 * w2 * w2;
                1.0 + 1.358 * w + 2.924 * w2 - 8.812 * w2 * u - 1.39 * w6 + 9.142 * w6 * u
            }
            MggaBatch5XcVariant::Gas22 => {
                // ux_os = sqrt(p_avg), so ux_os^(2/3) = p_avg^(1/3)
                let u23 = if p_avg.val <= 0.0 {
                    DualVec::constant(0.0)
                } else {
                    p_avg.cbrt()
                };
                let w2 = w * w;
                let w6 = w2 * w2 * w2;
                0.805124374375355
                    + 7.98909430970845 * w2
                    - 7.54815900595292 * w6
                    + 2.00093961824784 * w6 * u23
                    - 1.76098915061634 * w2 * u23
            }
            _ => unreachable!(),
        }
    };

    let mut ex_tot = DualVec::constant(0.0);
    let mut ec_ss_tot = DualVec::constant(0.0);
    let mut ec_par_sum = DualVec::constant(0.0);

    let mut xs02 = DualVec::constant(0.0);
    let mut xs12 = DualVec::constant(0.0);
    let mut ts0 = DualVec::constant(0.0);
    let mut ts1 = DualVec::constant(0.0);

    if ra.val > MIN_DENSITY {
        let ra43 = ra.powf(4.0 / 3.0);
        let ra53 = ra * ra.powf(2.0 / 3.0);
        xs02 = saa / (ra43 * ra43);
        ts0 = ta / ra53;
        let att = if let Some(om) = omega_opt {
            let kf = (6.0 * PI * PI * ra).cbrt();
            attenuation_erf_dv(om / (2.0 * kf))
        } else {
            DualVec::constant(1.0)
        };
        ex_tot -= X_FACTOR_C * ra43 * att * eval_gx(xs02, ts0);
        let ec_a = ra * g_pw92_dv(rs_3d_dv(ra), &PARAMS_PW_MOD.ferro);
        ec_par_sum += ec_a;
        ec_ss_tot += ec_a * eval_gss(xs02, ts0);
    }

    if rb.val > MIN_DENSITY {
        let rb43 = rb.powf(4.0 / 3.0);
        let rb53 = rb * rb.powf(2.0 / 3.0);
        xs12 = sbb / (rb43 * rb43);
        ts1 = tb / rb53;
        let att = if let Some(om) = omega_opt {
            let kf = (6.0 * PI * PI * rb).cbrt();
            attenuation_erf_dv(om / (2.0 * kf))
        } else {
            DualVec::constant(1.0)
        };
        ex_tot -= X_FACTOR_C * rb43 * att * eval_gx(xs12, ts1);
        let ec_b = rb * g_pw92_dv(rs_3d_dv(rb), &PARAMS_PW_MOD.ferro);
        ec_par_sum += ec_b;
        ec_ss_tot += ec_b * eval_gss(xs12, ts1);
    }

    let ec_lda_tot = rtot * pw92_mod_dv(rs, z);
    let ec_os_base = ec_lda_tot - ec_par_sum;
    let ec_os = if ra.val > MIN_DENSITY && rb.val > MIN_DENSITY {
        ec_os_base * eval_gos(xs02, xs12, ts0, ts1)
    } else {
        DualVec::constant(0.0)
    };

    ex_tot + ec_ss_tot + ec_os
}

/// SCAN `alpha = 1` (`gga_c_scan_e0`) correlation energy per particle for COACH.
#[inline(always)]
fn scan_e1_dv<const N: usize>(
    rho: DualVec<N>,
    z: DualVec<N>,
    sigma: DualVec<N>,
    ferro_only: bool,
) -> DualVec<N> {
    let rs = rs_3d_dv(rho);
    let ec_lda = if ferro_only {
        g_pw92_dv(rs, &PARAMS_PW_MOD.ferro)
    } else if z.val == 0.0 && z.der.iter().all(|&d| d == 0.0) {
        g_pw92_dv(rs, &PARAMS_PW_MOD.para)
    } else {
        pw92_mod_dv(rs, z)
    };
    let phi = if ferro_only {
        DualVec::constant(0.5 * 2.0_f64.powf(2.0 / 3.0))
    } else if z.val == 0.0 && z.der.iter().all(|&d| d == 0.0) {
        DualVec::constant(1.0)
    } else {
        mphi_dv(z)
    };
    let phi3 = phi * phi * phi;
    let kf = (3.0 * PI * PI * rho).cbrt();
    let ks = (4.0 * kf / PI).sqrt();
    let t2 = sigma / (2.0 * phi * ks * rho).powi(2);
    let beta = PBE_BETA * (1.0 + 0.1 * rs) / (1.0 + 0.1778 * rs);
    let w1 = (-ec_lda / (PBE_GAMMA * phi3)).expm1();
    let a = beta / (PBE_GAMMA * w1);
    let one_m_g = -(-0.25 * (4.0 * a * t2).ln_1p()).expm1();
    ec_lda + PBE_GAMMA * phi3 * (w1 * one_m_g).ln_1p()
}

/// COACH (`XC_HYB_MGGA_XC_COACH`, ID 771) total energy density `f = rho * exc`.
#[inline(always)]
fn eval_coach_dv<const N: usize>(
    ra: DualVec<N>,
    rb: DualVec<N>,
    saa: DualVec<N>,
    sab: DualVec<N>,
    sbb: DualVec<N>,
    ta: DualVec<N>,
    tb: DualVec<N>,
) -> DualVec<N> {
    const OMEGA: f64 = 0.27;
    const GAMMA_X: f64 = 0.004;
    const GAMMA_SS: f64 = 0.01;
    const GAMMA_OS: f64 = 0.006;
    let floor2 = f64::EPSILON.powf(4.0 / 3.0);

    let g_lv = |gamma: f64, cc: &[(f64, usize, i32)], xs2: DualVec<N>, ts: DualVec<N>| -> DualVec<N> {
        let beta = (ts - xs2 / 8.0) / (ts + K_FACTOR_C);
        let v = 2.0 * beta - 1.0;
        let pv = legendre_12(v);
        let u = b97_u_dv(gamma, xs2);
        let mut sum = DualVec::constant(0.0);
        for &(c, i, j) in cc {
            sum += c * pv[i] * u.powi(j);
        }
        sum
    };

    let rtot = ra + rb;
    let stot = saa + 2.0 * sab + sbb;
    let z = (ra - rb) / rtot;

    let mut ex_tot = DualVec::constant(0.0);
    let mut ec_ss_tot = DualVec::constant(0.0);
    let mut ec_par_sum = DualVec::constant(0.0);

    let mut xs02 = DualVec::constant(0.0);
    let mut xs12 = DualVec::constant(0.0);
    let mut ts0 = DualVec::constant(0.0);
    let mut ts1 = DualVec::constant(0.0);

    if ra.val > MIN_DENSITY {
        let ra43 = ra.powf(4.0 / 3.0);
        let ra53 = ra * ra.powf(2.0 / 3.0);
        xs02 = saa / (ra43 * ra43);
        ts0 = ta / ra53;
        let kf = (6.0 * PI * PI * ra).cbrt();
        let att = attenuation_erf_dv(OMEGA / (2.0 * kf));
        let xs02_fl = xs02.max_val(floor2);
        let nusc = m_one_minus_recexp_dv(xs02_fl.powf(0.25) / 13.815);
        ex_tot -= X_FACTOR_C * ra43 * att * g_lv(GAMMA_X, &COACH_CX, xs02, ts0) * nusc;

        let ec_a = ra * scan_e1_dv(ra, DualVec::constant(1.0), saa, true);
        ec_par_sum += ec_a;
        let beta_a = (ts0 - xs02 / 8.0) / (ts0 + K_FACTOR_C);
        ec_ss_tot += ec_a * (2.0 * beta_a) * g_lv(GAMMA_SS, &COACH_CSS, xs02, ts0);
    }

    if rb.val > MIN_DENSITY {
        let rb43 = rb.powf(4.0 / 3.0);
        let rb53 = rb * rb.powf(2.0 / 3.0);
        xs12 = sbb / (rb43 * rb43);
        ts1 = tb / rb53;
        let kf = (6.0 * PI * PI * rb).cbrt();
        let att = attenuation_erf_dv(OMEGA / (2.0 * kf));
        let xs12_fl = xs12.max_val(floor2);
        let nusc = m_one_minus_recexp_dv(xs12_fl.powf(0.25) / 13.815);
        ex_tot -= X_FACTOR_C * rb43 * att * g_lv(GAMMA_X, &COACH_CX, xs12, ts1) * nusc;

        let ec_b = rb * scan_e1_dv(rb, DualVec::constant(1.0), sbb, true);
        ec_par_sum += ec_b;
        let beta_b = (ts1 - xs12 / 8.0) / (ts1 + K_FACTOR_C);
        ec_ss_tot += ec_b * (2.0 * beta_b) * g_lv(GAMMA_SS, &COACH_CSS, xs12, ts1);
    }

    let fully_pol = 1.0 - z.val.abs() <= 1e-12;
    let ec_tot = rtot * scan_e1_dv(rtot, z, stot, fully_pol);
    let ec_os_base = ec_tot - ec_par_sum;
    let ec_os = if ra.val > MIN_DENSITY && rb.val > MIN_DENSITY {
        let wos = b97mv_wx_os_dv(ts0, ts1);
        let uos = b97_u_dv(GAMMA_OS, 0.5 * (xs02 + xs12));
        let pw = legendre_12(wos);
        let pu = legendre_12(uos);
        let mut g_os = DualVec::constant(0.0);
        for &(c, i, j) in &COACH_COS {
            g_os += c * pw[i] * pu[j];
        }
        ec_os_base * g_os
    } else {
        DualVec::constant(0.0)
    };

    ex_tot + ec_ss_tot + ec_os
}

/// B98 (`XC_MGGA_XC_B98`, ID 598) total energy density `f = rho * exc` (depends on lapl + tau).
#[inline(always)]
fn pw92_std_dv<const N: usize>(rs: DualVec<N>, z: DualVec<N>) -> DualVec<N> {
    let e0 = g_pw92_dv(rs, &PARAMS_PW.para);
    let e1 = g_pw92_dv(rs, &PARAMS_PW.ferro);
    let ac = -g_pw92_dv(rs, &PARAMS_PW.alpha);
    let fz = f_zeta_dv(z);
    let fpp0 = 1.709921;
    let z4 = z.powi(4);
    e0 + ac * (fz / fpp0) * (1.0 - z4) + (e1 - e0) * fz * z4
}

#[inline(always)]
fn eval_b98_dv<const N: usize>(
    ra: DualVec<N>,
    rb: DualVec<N>,
    saa: DualVec<N>,
    sbb: DualVec<N>,
    la: DualVec<N>,
    lb: DualVec<N>,
    ta: DualVec<N>,
    tb: DualVec<N>,
) -> DualVec<N> {
    const GAMMA_X: f64 = 0.11;
    const GAMMA_SS: f64 = 1.6;
    const GAMMA_AB: f64 = 0.14;
    const CX: [f64; 3] = [0.8085, 0.6682, 0.1420];
    const CSS: [f64; 3] = [0.2606, -0.9608, 0.9023];
    const CAB: [f64; 3] = [1.2033, -2.2717, 0.9596];

    let b98_g = |gamma: f64, cc: [f64; 3], q: DualVec<N>| -> DualVec<N> {
        let gq = gamma * q;
        let b = gq / (1.0 + gq * gq).sqrt();
        cc[0] + b * (cc[1] + b * cc[2])
    };

    let rtot = ra + rb;
    let z = (ra - rb) / rtot;
    let rs = rs_3d_dv(rtot);

    let mut ex_tot = DualVec::constant(0.0);
    let mut ec_ss_tot = DualVec::constant(0.0);
    let mut ec_par_sum = DualVec::constant(0.0);
    let mut qa = DualVec::constant(0.0);
    let mut qb = DualVec::constant(0.0);

    if ra.val > MIN_DENSITY {
        let ra43 = ra.powf(4.0 / 3.0);
        let ra53 = ra * ra.powf(2.0 / 3.0);
        let xs02 = saa / (ra43 * ra43);
        let us0 = la / ra53;
        let ts0 = ta / ra53;
        qa = (K_FACTOR_C - ts0 + xs02 / 8.0 + us0 / 4.0) / K_FACTOR_C;
        ex_tot -= X_FACTOR_C * ra43 * b98_g(GAMMA_X, CX, qa);
        let ec_a = ra * g_pw92_dv(rs_3d_dv(ra), &PARAMS_PW.ferro);
        ec_par_sum += ec_a;
        let fermi_d = (8.0 * ts0 - xs02) / (8.0 * ts0);
        ec_ss_tot += ec_a * b98_g(GAMMA_SS, CSS, qa) * fermi_d;
    }

    if rb.val > MIN_DENSITY {
        let rb43 = rb.powf(4.0 / 3.0);
        let rb53 = rb * rb.powf(2.0 / 3.0);
        let xs12 = sbb / (rb43 * rb43);
        let us1 = lb / rb53;
        let ts1 = tb / rb53;
        qb = (K_FACTOR_C - ts1 + xs12 / 8.0 + us1 / 4.0) / K_FACTOR_C;
        ex_tot -= X_FACTOR_C * rb43 * b98_g(GAMMA_X, CX, qb);
        let ec_b = rb * g_pw92_dv(rs_3d_dv(rb), &PARAMS_PW.ferro);
        ec_par_sum += ec_b;
        let fermi_d = (8.0 * ts1 - xs12) / (8.0 * ts1);
        ec_ss_tot += ec_b * b98_g(GAMMA_SS, CSS, qb) * fermi_d;
    }

    let ec_lda_tot = rtot * pw92_std_dv(rs, z);
    let ec_ab = if ra.val > MIN_DENSITY && rb.val > MIN_DENSITY {
        (ec_lda_tot - ec_par_sum) * b98_g(GAMMA_AB, CAB, 0.5 * (qa + qb))
    } else {
        DualVec::constant(0.0)
    };

    ex_tot + ec_ss_tot + ec_ab
}

impl Functional for MggaBatch5Xc {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.variant.id()).expect("MGGA Batch 5B XC info")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for MggaBatch5Xc {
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
        zk: Option<&mut [f64]>,
        vrho: Option<&mut [f64]>,
        vsigma: Option<&mut [f64]>,
        vlapl: Option<&mut [f64]>,
        vtau: Option<&mut [f64]>,
    ) {
        let variant = self.variant;
        if variant == MggaBatch5XcVariant::B98 {
            eval_mgga_from_spin_dualvec(
                self.spin,
                np,
                rho,
                sigma,
                lapl,
                tau,
                zk,
                vrho,
                vsigma,
                vlapl,
                vtau,
                |r, s, l, t| {
                    let rh = 0.5 * r;
                    let sh = 0.25 * s;
                    let lh = 0.5 * l;
                    let th = 0.5 * t;
                    eval_b98_dv(rh, rh, sh, sh, lh, lh, th, th)
                },
                |ra, rb, saa, _sab, sbb, la, lb, ta, tb| {
                    eval_b98_dv(ra, rb, saa, sbb, la, lb, ta, tb)
                },
            );
            return;
        }

        if let Some(vl) = vlapl {
            vl.fill(0.0);
        }
        eval_mgga_c_dualvec(
            self.spin,
            np,
            rho,
            sigma,
            tau,
            zk,
            vrho,
            vsigma,
            vtau,
            |r, s, t| {
                let rh = 0.5 * r;
                let sh = 0.25 * s;
                let th = 0.5 * t;
                if variant == MggaBatch5XcVariant::Coach {
                    eval_coach_dv(rh, rh, sh, sh, sh, th, th)
                } else {
                    eval_b97mv_family_dv(rh, rh, sh, sh, th, th, variant)
                }
            },
            |ra, rb, saa, sab, sbb, ta, tb| {
                if variant == MggaBatch5XcVariant::Coach {
                    eval_coach_dv(ra, rb, saa, sab, sbb, ta, tb)
                } else {
                    eval_b97mv_family_dv(ra, rb, saa, sbb, ta, tb, variant)
                }
            },
        );
    }
}
