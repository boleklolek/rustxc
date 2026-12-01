//! Complete Minnesota Meta-GGA Correlation Functionals (23 functionals):
//! - VSXC (232)
//! - M05 family (3): DLDF (37), M05 (237), M05_2X (238)
//! - M06 family (9): M06_L (233), M06_HF (234), M06 (235), M06_2X (236),
//!   REVM06_L (294), REVM06 (306), M06_SX (311), PI_M06_2X_DL (768), PI_M06_2X (770)
//! - M08/M11/MN12/MN15/CF22D family (10): MN12_SX (73), MN12_L (74), M11_L (75),
//!   M11 (76), M08_SO (77), M08_HX (78), REVM11 (172), MN15_L (261), MN15 (269), CF22D (341)

use std::f64::consts::PI;

use crate::autodiff::DualVec;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{BETA_PBE, GAMMA_PBE, K_FACTOR_C, MIN_DENSITY};
use crate::lda::pw92::PARAMS_PW_MOD;
use crate::mgga::minnesota_x::{gvt4_dv, mgga_w_dv};
use crate::mgga::{eval_mgga_c_dualvec, g_pw92_dv, mphi_dv, pw92_mod_dv, rs_3d_dv};
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[inline(always)]
fn b97_g_dv<const N: usize>(gamma: f64, c: &[f64; 5], x2: DualVec<N>) -> DualVec<N> {
    let u = (gamma * x2) / (1.0 + gamma * x2);
    let mut res = DualVec::constant(c[4]);
    for &ci in c[..4].iter().rev() {
        res = res * u + ci;
    }
    res
}

#[inline(always)]
fn fermi_d_dv<const N: usize>(xs2: DualVec<N>, ts: DualVec<N>) -> DualVec<N> {
    (8.0 * ts - xs2) / (8.0 * ts)
}

#[inline(always)]
fn fermi_d_corrected_dv<const N: usize>(xs2: DualVec<N>, ts: DualVec<N>, cnst: f64) -> DualVec<N> {
    let d = fermi_d_dv(xs2, ts);
    let arg = -4.0 * ts * ts / (cnst * cnst);
    if arg.val < -700.0 {
        d
    } else {
        d * (-arg.expm1())
    }
}

#[inline(always)]
fn mgga_series_w12_dv<const N: usize>(a: &[f64; 12], ts: DualVec<N>) -> DualVec<N> {
    let w = mgga_w_dv(ts);
    let mut res = DualVec::constant(a[11]);
    for &c in a[..11].iter().rev() {
        res = res * w + c;
    }
    res
}

#[derive(Debug, Clone, Copy)]
struct M06CParams {
    gamma_ss: f64,
    gamma_ab: f64,
    alpha_ss: f64,
    alpha_ab: f64,
    css: [f64; 5],
    cab: [f64; 5],
    dss: [f64; 6],
    dab: [f64; 6],
    fermi_d_cnst: f64,
    has_m05: bool,
    has_vsxc: bool,
}

#[derive(Debug, Clone, Copy)]
enum MinnesotaCKind {
    Stoll(M06CParams),
    M08 { a: [f64; 12], b: [f64; 12] },
}

const fn m05_params(css: [f64; 5], cab: [f64; 5]) -> M06CParams {
    M06CParams {
        gamma_ss: 0.06,
        gamma_ab: 0.0031,
        alpha_ss: 0.0,
        alpha_ab: 0.0,
        css,
        cab,
        dss: [0.0; 6],
        dab: [0.0; 6],
        fermi_d_cnst: 1e-10,
        has_m05: true,
        has_vsxc: false,
    }
}

const fn m06_params(
    css: [f64; 5],
    cab: [f64; 5],
    dss: [f64; 6],
    dab: [f64; 6],
) -> M06CParams {
    M06CParams {
        gamma_ss: 0.06,
        gamma_ab: 0.0031,
        alpha_ss: 0.00515088,
        alpha_ab: 0.00304966,
        css,
        cab,
        dss,
        dab,
        fermi_d_cnst: 1e-10,
        has_m05: true,
        has_vsxc: true,
    }
}

#[derive(Debug, Clone)]
pub struct MinnesotaCorrelation {
    spin: Spin,
    id: i32,
    kind: MinnesotaCKind,
}

impl MinnesotaCorrelation {
    pub fn from_id(id: i32, spin: Spin) -> Option<Self> {
        let kind = match id {
            ids::XC_MGGA_C_VSXC => MinnesotaCKind::Stoll(M06CParams {
                gamma_ss: 0.0,
                gamma_ab: 0.0,
                alpha_ss: 0.00515088,
                alpha_ab: 0.00304966,
                css: [0.0; 5],
                cab: [0.0; 5],
                dss: [
                    3.270912e-01, -3.228915e-02, -2.942406e-02, 2.134222e-03, -5.451559e-03,
                    1.577575e-02,
                ],
                dab: [
                    7.035010e-01, 7.694574e-03, 5.152765e-02, 3.394308e-05, -1.269420e-03,
                    1.296118e-03,
                ],
                fermi_d_cnst: 1e-10,
                has_m05: false,
                has_vsxc: true,
            }),
            ids::XC_MGGA_C_M05 => MinnesotaCKind::Stoll(m05_params(
                [1.0, 3.77344, -26.04463, 30.69913, -9.22695],
                [1.0, 3.78569, -14.15261, -7.46589, 17.94491],
            )),
            ids::XC_MGGA_C_M05_2X => MinnesotaCKind::Stoll(m05_params(
                [1.0, -3.05430, 7.61854, 1.47665, -11.92365],
                [1.0, 1.09297, -3.79171, 2.82810, -10.58909],
            )),
            ids::XC_MGGA_C_DLDF => MinnesotaCKind::Stoll(m05_params(
                [1.0, -2.5960897, 2.2233793, 0.0, 0.0],
                [1.0, 5.9515308, -11.1602877, 0.0, 0.0],
            )),
            ids::XC_MGGA_C_M06_L => MinnesotaCKind::Stoll(m06_params(
                [5.349466e-01, 5.396620e-01, -3.161217e+01, 5.149592e+01, -2.919613e+01],
                [6.042374e-01, 1.776783e+02, -2.513252e+02, 7.635173e+01, -1.255699e+01],
                [4.650534e-01, 1.617589e-01, 1.833657e-01, 4.692100e-04, -4.990573e-03, 0.0],
                [3.957626e-01, -5.614546e-01, 1.403963e-02, 9.831442e-04, -3.577176e-03, 0.0],
            )),
            ids::XC_MGGA_C_M06_HF => MinnesotaCKind::Stoll(m06_params(
                [1.023254e-01, -2.453783e+00, 2.913180e+01, -3.494358e+01, 2.315955e+01],
                [1.674634e+00, 5.732017e+01, 5.955416e+01, -2.311007e+02, 1.255199e+02],
                [8.976746e-01, -2.345830e-01, 2.368173e-01, -9.913890e-04, -1.146165e-02, 0.0],
                [-6.746338e-01, -1.534002e-01, -9.021521e-02, -1.292037e-03, -2.352983e-04, 0.0],
            )),
            ids::XC_MGGA_C_M06 => MinnesotaCKind::Stoll(m06_params(
                [5.094055e-01, -1.491085e+00, 1.723922e+01, -3.859018e+01, 2.845044e+01],
                [3.741539e+00, 2.187098e+02, -4.531252e+02, 2.936479e+02, -6.287470e+01],
                [4.905945e-01, -1.437348e-01, 2.357824e-01, 1.871015e-03, -3.788963e-03, 0.0],
                [-2.741539e+00, -6.720113e-01, -7.932688e-02, 1.918681e-03, -2.032902e-03, 0.0],
            )),
            ids::XC_MGGA_C_M06_2X => MinnesotaCKind::Stoll(m06_params(
                [3.097855e-01, -5.528642e+00, 1.347420e+01, -3.213623e+01, 2.846742e+01],
                [8.833596e-01, 3.357972e+01, -7.043548e+01, 4.978271e+01, -1.852891e+01],
                [6.902145e-01, 9.847204e-02, 2.214797e-01, -1.968264e-03, -6.775479e-03, 0.0],
                [1.166404e-01, -9.120847e-02, -6.726189e-02, 6.720580e-05, 8.448011e-04, 0.0],
            )),
            ids::XC_MGGA_C_REVM06_L => MinnesotaCKind::Stoll(m06_params(
                [1.227659748, 0.855201283, -3.113346677, -2.239678026, 0.354638962],
                [0.344360696, -0.557080242, -2.009821162, -1.857641887, -1.076639864],
                [-0.538821292, -0.028296030, 0.023889696, 0.0, 0.0, -0.002437902],
                [0.400714600, 0.015796569, -0.032680984, 0.0, 0.0, 0.001260132],
            )),
            ids::XC_MGGA_C_REVM06 => MinnesotaCKind::Stoll(m06_params(
                [0.9017224575, 0.2079991827, -1.823747562, -1.384430429, -0.4423253381],
                [1.222401598, 0.6613907336, -1.884581043, -2.780360568, -3.068579344],
                [-0.1467095900, -0.0001832187007, 0.08484372430, 0.0, 0.0, 0.0002280677172],
                [-0.3390666720, 0.003790156384, -0.02762485975, 0.0, 0.0, 0.0004076285162],
            )),
            ids::XC_MGGA_C_M06_SX => MinnesotaCKind::Stoll(m06_params(
                [
                    1.17575011057022e+00, 6.58083496678423e-01, -2.78913774852905e+00,
                    -1.18597601856255e+00, 1.16439928209688e+00,
                ],
                [
                    1.63738167314691e-01, -4.36481171027951e-01, -1.90232628449712e+00,
                    -1.42432902881841e+00, -9.05909137360893e-01,
                ],
                [
                    8.17322574473352e-02, -2.88531085759385e-02, 9.05917734868130e-02, 0.0, 0.0,
                    -4.86297499082106e-04,
                ],
                [
                    7.40594619832397e-01, 1.23306511345974e-02, -1.88253421850249e-02, 0.0, 0.0,
                    4.87276242162303e-04,
                ],
            )),
            ids::XC_MGGA_C_PI_M06_2X_DL => MinnesotaCKind::Stoll(m06_params(
                [2.70283368e+01, -2.20733555e+00, -2.28984013e+01, 3.66739237e+01, -3.70195328e+01],
                [2.95107885e+01, -6.43287326e+01, 4.33840077e+01, -1.36853427e+01, 5.09108510e+00],
                [-2.63995705e+01, 2.04900938e-01, -1.28889658e-01, -9.75282842e-04, 4.50949166e-04, 0.0],
                [-2.85255664e+01, 1.08768648e-01, -1.05521341e-01, -8.72951987e-05, 7.99015876e-04, 0.0],
            )),
            ids::XC_MGGA_C_PI_M06_2X => MinnesotaCKind::Stoll(m06_params(
                [-8.05221504e+01, -8.39774959e+00, 1.22023642e+02, -2.24496186e+02, 1.86914316e+02],
                [3.18795645e+00, 9.16748052e+01, -7.69104553e+01, -8.38251785e+00, -1.24255278e+01],
                [8.27200920e+01, -4.05032800e-01, 7.26404883e-01, 2.16125420e-03, -1.31463880e-02, 0.0],
                [-2.35239666e+00, -2.86778663e-01, -1.43194201e-02, -2.15170742e-04, -2.17407873e-03, 0.0],
            )),
            ids::XC_MGGA_C_M08_HX => MinnesotaCKind::M08 {
                a: [
                    1.0, -4.0661387e-01, -3.3232530e+00, 1.5540980e+00, 4.4248033e+01,
                    -8.4351930e+01, -1.1955581e+02, 3.9147081e+02, 1.8363851e+02, -6.3268223e+02,
                    -1.1297403e+02, 3.3629312e+02,
                ],
                b: [
                    1.3812334e+00, -2.4683806e+00, -1.1901501e+01, -5.4112667e+01, 1.0055846e+01,
                    1.4800687e+02, 1.1561420e+02, 2.5591815e+02, 2.1320772e+02, -4.8412067e+02,
                    -4.3430813e+02, 5.6627964e+01,
                ],
            },
            ids::XC_MGGA_C_M08_SO => MinnesotaCKind::M08 {
                a: [
                    1.0, 0.0, -3.9980886e+00, 1.2982340e+01, 1.0117507e+02, -8.9541984e+01,
                    -3.5640242e+02, 2.0698803e+02, 4.6037780e+02, -2.4510559e+02, -1.9638425e+02,
                    1.1881459e+02,
                ],
                b: [
                    1.0, -4.4117403e+00, -6.4128622e+00, 4.7583635e+01, 1.8630053e+02,
                    -1.2800784e+02, -5.5385258e+02, 1.3873727e+02, 4.1646537e+02, -2.6626577e+02,
                    5.6676300e+01, 3.1673746e+02,
                ],
            },
            ids::XC_MGGA_C_M11 => MinnesotaCKind::M08 {
                a: [
                    1.0, 0.0, -3.8933250e+00, -2.1688455e+00, 9.3497200e+00, -1.9845140e+01,
                    2.3455253e+00, 7.9246513e+01, 9.6042757e+00, -6.7856719e+01, -9.1841067e+00,
                    0.0,
                ],
                b: [
                    7.2239798e-01, 4.3730564e-01, -1.6088809e+01, -6.5542437e+01, 3.2057230e+01,
                    1.8617888e+02, 2.0483468e+01, -7.0853739e+01, 4.4483915e+01, -9.4484747e+01,
                    -1.1459868e+02, 0.0,
                ],
            },
            ids::XC_MGGA_C_M11_L => MinnesotaCKind::M08 {
                a: [
                    1.0, 0.0, 2.750880e+00, -1.562287e+01, 9.363381e+00, 2.141024e+01,
                    -1.424975e+01, -1.134712e+01, 1.022365e+01, 0.0, 0.0, 0.0,
                ],
                b: [
                    1.0, -9.082060e+00, 6.134682e+00, -1.333216e+01, -1.464115e+01, 1.713143e+01,
                    2.480738e+00, -1.007036e+01, -1.117521e-01, 0.0, 0.0, 0.0,
                ],
            },
            ids::XC_MGGA_C_MN12_L => MinnesotaCKind::M08 {
                a: [
                    8.844610e-01, -2.202279e-01, 5.701372e+00, -2.562378e+00, -9.646827e-01,
                    1.982183e-01, 1.019976e+01, 9.789352e-01, -1.512722e+00, 0.0, 0.0, 0.0,
                ],
                b: [
                    5.323948e-01, -5.831909e+00, 3.882386e+00, 5.878488e+00, 1.493228e+01,
                    -1.374636e+01, -8.492327e+00, -2.486548e+00, -1.822346e+01, 0.0, 0.0, 0.0,
                ],
            },
            ids::XC_MGGA_C_MN12_SX => MinnesotaCKind::M08 {
                a: [
                    7.171161e-01, -2.380914e+00, 5.793565e+00, -1.243624e+00, 1.364920e+01,
                    -2.110812e+01, -1.598767e+01, 1.429208e+01, 6.149191e+00, 0.0, 0.0, 0.0,
                ],
                b: [
                    4.663699e-01, -9.110685e+00, 8.705051e+00, -1.813949e+00, -4.147211e-01,
                    -1.021527e+01, 8.240270e-01, 4.993815e+00, -2.563930e+01, 0.0, 0.0, 0.0,
                ],
            },
            ids::XC_MGGA_C_MN15_L => MinnesotaCKind::M08 {
                a: [
                    0.952058087, -0.756954364, 5.677396094, -5.017104782, -5.10654071,
                    -4.812053335, 3.397640087, 1.980041517, 10.1231046, 0.0, 0.0, 0.0,
                ],
                b: [
                    0.819504932, -7.689358913, -0.70532663, -0.600096421, 11.03332527,
                    5.861969337, 8.913865465, 5.74529876, 4.254880837, 0.0, 0.0, 0.0,
                ],
            },
            ids::XC_MGGA_C_MN15 => MinnesotaCKind::M08 {
                a: [
                    1.093250748, -0.269735037, 6.368997613, -0.245337101, -1.587103441,
                    0.124698862, 1.605819855, 0.466206031, 3.484978654, 0.0, 0.0, 0.0,
                ],
                b: [
                    1.427424993, -3.57883682, 7.398727547, 3.927810559, 2.789804639, 4.988320462,
                    3.079464318, 3.521636859, 4.769671992, 0.0, 0.0, 0.0,
                ],
            },
            ids::XC_MGGA_C_REVM11 => MinnesotaCKind::M08 {
                a: [
                    1.0, 0.0, -0.7860212983, -5.1132585425, -4.0716488878, 1.5806421214,
                    8.4135687567, 0.0, 0.0, 0.0, 0.0, 0.0,
                ],
                b: [
                    0.97328390240, -2.16744503960, -9.33183245720, -12.9399606617, -2.21293206600,
                    -2.95085491000, -1.50663193600, 0.0, 0.0, 0.0, 0.0, 0.0,
                ],
            },
            ids::XC_MGGA_C_CF22D => MinnesotaCKind::M08 {
                a: [
                    0.873863376, 0.078066142, 6.576550257, -1.126030147, -3.244797887,
                    -2.186090839, -3.489135041, 3.090689716, 3.866592474, 0.0, 0.0, 0.0,
                ],
                b: [
                    0.828203832, -2.518707202, 10.436806314, 3.588267084, -5.789404145,
                    3.353560215, -2.432384384, -1.147183331, 2.991316045, 0.0, 0.0, 0.0,
                ],
            },
            _ => return None,
        };
        Some(Self { spin, id, kind })
    }

    #[inline(always)]
    fn eval_stoll_unpol(p: &M06CParams, r: DualVec<3>, s: DualVec<3>, t: DualVec<3>) -> DualVec<3> {
        let rs_tot = rs_3d_dv(r);
        let e_unpol = g_pw92_dv(rs_tot, &PARAMS_PW_MOD.para);
        let rs_s = rs_tot * 2.0_f64.cbrt();
        let e_pol = g_pw92_dv(rs_s, &PARAMS_PW_MOD.ferro);
        let e_ab = e_unpol - e_pol;

        let na = 0.5 * r;
        let gaa = 0.25 * s;
        let ta = 0.5 * t;
        let na43 = na.powf(4.0 / 3.0);
        let na53 = na * na.powf(2.0 / 3.0);
        let xs2 = gaa / (na43 * na43);
        let ts = ta / na53;

        let mut eps = DualVec::constant(0.0);
        if p.has_m05 {
            let f_par = e_pol * b97_g_dv(p.gamma_ss, &p.css, xs2) * fermi_d_corrected_dv(xs2, ts, p.fermi_d_cnst);
            let f_perp = e_ab * b97_g_dv(p.gamma_ab, &p.cab, 2.0 * xs2);
            eps += f_par + f_perp;
        }
        if p.has_vsxc {
            let zs = 2.0 * (ts - K_FACTOR_C);
            let f_par = e_pol * gvt4_dv(p.alpha_ss, &p.dss, xs2, zs) * fermi_d_dv(xs2, ts);
            let f_perp = e_ab * gvt4_dv(p.alpha_ab, &p.dab, 2.0 * xs2, 2.0 * zs);
            eps += f_par + f_perp;
        }
        r * eps
    }

    #[inline(always)]
    #[allow(clippy::too_many_arguments)]
    fn eval_stoll_pol(
        p: &M06CParams,
        ra: DualVec<7>,
        rb: DualVec<7>,
        saa: DualVec<7>,
        _sab: DualVec<7>,
        sbb: DualVec<7>,
        ta: DualVec<7>,
        tb: DualVec<7>,
    ) -> DualVec<7> {
        let rtot = ra + rb;
        let z = (ra - rb) / rtot;
        let rs_tot = rs_3d_dv(rtot);
        let e_tot = pw92_mod_dv(rs_tot, z);

        let (e_aa, xa2, tsa, has_a) = if ra.val > MIN_DENSITY {
            let rsa = rs_3d_dv(ra);
            let e_pol_a = (ra / rtot) * g_pw92_dv(rsa, &PARAMS_PW_MOD.ferro);
            let ra43 = ra.powf(4.0 / 3.0);
            let ra53 = ra * ra.powf(2.0 / 3.0);
            (e_pol_a, saa / (ra43 * ra43), ta / ra53, true)
        } else {
            (
                DualVec::constant(0.0),
                DualVec::constant(0.0),
                DualVec::constant(0.0),
                false,
            )
        };

        let (e_bb, xb2, tsb, has_b) = if rb.val > MIN_DENSITY {
            let rsb = rs_3d_dv(rb);
            let e_pol_b = (rb / rtot) * g_pw92_dv(rsb, &PARAMS_PW_MOD.ferro);
            let rb43 = rb.powf(4.0 / 3.0);
            let rb53 = rb * rb.powf(2.0 / 3.0);
            (e_pol_b, sbb / (rb43 * rb43), tb / rb53, true)
        } else {
            (
                DualVec::constant(0.0),
                DualVec::constant(0.0),
                DualVec::constant(0.0),
                false,
            )
        };

        let e_ab = e_tot - e_aa - e_bb;
        let mut eps = DualVec::constant(0.0);

        if p.has_m05 {
            if has_a {
                eps += e_aa
                    * b97_g_dv(p.gamma_ss, &p.css, xa2)
                    * fermi_d_corrected_dv(xa2, tsa, p.fermi_d_cnst);
            }
            if has_b {
                eps += e_bb
                    * b97_g_dv(p.gamma_ss, &p.css, xb2)
                    * fermi_d_corrected_dv(xb2, tsb, p.fermi_d_cnst);
            }
            eps += e_ab * b97_g_dv(p.gamma_ab, &p.cab, xa2 + xb2);
        }
        if p.has_vsxc {
            if has_a {
                eps += e_aa
                    * gvt4_dv(p.alpha_ss, &p.dss, xa2, 2.0 * (tsa - K_FACTOR_C))
                    * fermi_d_dv(xa2, tsa);
            }
            if has_b {
                eps += e_bb
                    * gvt4_dv(p.alpha_ss, &p.dss, xb2, 2.0 * (tsb - K_FACTOR_C))
                    * fermi_d_dv(xb2, tsb);
            }
            eps += e_ab
                * gvt4_dv(
                    p.alpha_ab,
                    &p.dab,
                    xa2 + xb2,
                    2.0 * (tsa + tsb - 2.0 * K_FACTOR_C),
                );
        }
        rtot * eps
    }

    #[inline(always)]
    fn eval_m08<const N: usize>(
        a: &[f64; 12],
        b: &[f64; 12],
        rtot: DualVec<N>,
        z: DualVec<N>,
        stot: DualVec<N>,
        ttot: DualVec<N>,
    ) -> DualVec<N> {
        let rs = rs_3d_dv(rtot);
        let f_pw = pw92_mod_dv(rs, z);
        let phi = mphi_dv(z);
        let phi3 = phi * phi * phi;
        let kf = (3.0 * PI * PI * rtot).cbrt();
        let ks2 = (4.0 / PI) * kf;
        let t2 = stot / (4.0 * phi * phi * ks2 * rtot * rtot);
        let a_pbe = (BETA_PBE / GAMMA_PBE) / (-f_pw / (GAMMA_PBE * phi3)).expm1();
        let at2 = a_pbe * t2;
        let h_pbe = GAMMA_PBE
            * phi3
            * ((BETA_PBE / GAMMA_PBE) * t2 * (1.0 + at2) / (1.0 + at2 + at2 * at2)).ln_1p();

        let r53 = rtot * rtot.powf(2.0 / 3.0);
        let t_scaled = 2.0_f64.powf(2.0 / 3.0) * (ttot / r53);

        let eps = mgga_series_w12_dv(a, t_scaled) * f_pw + mgga_series_w12_dv(b, t_scaled) * h_pbe;
        rtot * eps
    }
}

impl Functional for MinnesotaCorrelation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.id).expect("Minnesota correlation ID exists in catalog")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for MinnesotaCorrelation {
    fn eval_exc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        _lapl: Option<&[f64]>,
        tau: &[f64],
        zk: &mut [f64],
    ) {
        self.eval_exc_vxc(np, rho, sigma, None, tau, Some(zk), None, None, None, None);
    }

    fn eval_exc_vxc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        _lapl: Option<&[f64]>,
        tau: &[f64],
        zk: Option<&mut [f64]>,
        vrho: Option<&mut [f64]>,
        vsigma: Option<&mut [f64]>,
        _vlapl: Option<&mut [f64]>,
        vtau: Option<&mut [f64]>,
    ) {
        let kind = self.kind;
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
            |r, s, t| match kind {
                MinnesotaCKind::Stoll(ref p) => Self::eval_stoll_unpol(p, r, s, t),
                MinnesotaCKind::M08 { ref a, ref b } => {
                    Self::eval_m08(a, b, r, DualVec::constant(0.0), s, t)
                }
            },
            |ra, rb, saa, sab, sbb, ta, tb| match kind {
                MinnesotaCKind::Stoll(ref p) => {
                    Self::eval_stoll_pol(p, ra, rb, saa, sab, sbb, ta, tb)
                }
                MinnesotaCKind::M08 { ref a, ref b } => {
                    let rtot = ra + rb;
                    let z = (ra - rb) / rtot;
                    let stot = (saa + 2.0 * sab + sbb).max_val(0.0);
                    let ttot = ta + tb;
                    Self::eval_m08(a, b, rtot, z, stot, ttot)
                }
            },
        );
    }
}
