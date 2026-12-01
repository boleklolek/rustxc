//! Complete Minnesota Meta-GGA & Hybrid Meta-GGA Exchange Functionals (23 functionals):
//! - GVT4 (204)
//! - M05 family (5): HYB_M05 (438), HYB_M05_2X (439), HYB_M06_2X (450),
//!   HYB_PI_M06_2X_DL (767), HYB_PI_M06_2X (769)
//! - DLDF (36)
//! - M06-L family (6): M06_L (203), REVM06_L (293), HYB_REVM06 (305),
//!   HYB_M06_SX (310), HYB_M06_HF (444), HYB_M06 (449)
//! - M08 family (2): HYB_M08_HX (295), HYB_M08_SO (296)
//! - M11 family (3): HYB_M11 (297), HYB_REVM11 (304), M11_L (226)
//! - MN12/MN15/CF22D family (5): MN12_L (227), HYB_MN12_SX (248),
//!   MN15_L (260), HYB_MN15 (268), HYB_CF22D (340)

use std::f64::consts::PI;

use crate::autodiff::DualVec;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{KAPPA_PBE, K_FACTOR_C, MU_GE, MU_PBE, X2S_SPIN_SQ, X_FACTOR_C};
use crate::mgga::{attenuation_erf_dv, eval_mgga_x_from_fx_rho_xs2_ts};
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

/// GVT4 rational function of `(x^2, z)`, shared with VSXC and M06 correlation.
#[inline(always)]
pub(crate) fn gvt4_dv<const N: usize>(
    alpha: f64,
    d: &[f64; 6],
    x2: DualVec<N>,
    z: DualVec<N>,
) -> DualVec<N> {
    let g = 1.0 + alpha * (x2 + z);
    let g2 = g * g;
    let g3 = g2 * g;
    d[0] / g + (d[1] * x2 + d[2] * z) / g2 + (d[3] * x2 * x2 + d[4] * x2 * z + d[5] * z * z) / g3
}

/// Minnesota bounded kinetic variable $w(t_s) = (C_F - t_s) / (C_F + t_s)$ and power series $\sum a_i w^i$.
#[inline(always)]
pub(crate) fn mgga_w_dv<const N: usize>(ts: DualVec<N>) -> DualVec<N> {
    (K_FACTOR_C - ts) / (K_FACTOR_C + ts)
}

#[inline(always)]
fn mgga_series_w_dv<const N: usize>(a: &[f64], ts: DualVec<N>) -> DualVec<N> {
    let w = mgga_w_dv(ts);
    let mut res = DualVec::constant(*a.last().unwrap());
    for &c in a[..a.len() - 1].iter().rev() {
        res = res * w + c;
    }
    res
}

#[inline(always)]
fn pbe_fx_dv<const N: usize>(p: DualVec<N>, kappa: f64, mu: f64) -> DualVec<N> {
    1.0 + kappa * mu * p / (kappa + mu * p)
}

#[inline(always)]
fn rpbe_fx_dv<const N: usize>(p: DualVec<N>, kappa: f64, mu: f64) -> DualVec<N> {
    1.0 - kappa * (-mu * p / kappa).expm1()
}

#[inline(always)]
fn m08_f0_dv<const N: usize>(
    a: &[f64; 12],
    b: &[f64; 12],
    p: DualVec<N>,
    ts: DualVec<N>,
) -> DualVec<N> {
    let pbe = pbe_fx_dv(p, KAPPA_PBE, 0.21951);
    let rpbe = rpbe_fx_dv(p, 0.552, MU_GE);
    pbe * mgga_series_w_dv(a, ts) + rpbe * mgga_series_w_dv(b, ts)
}

#[inline(always)]
fn eval_poly_w<const N: usize>(c: &[f64], w: DualVec<N>) -> DualVec<N> {
    let mut res = DualVec::constant(*c.last().unwrap());
    for &v in c[..c.len() - 1].iter().rev() {
        res = res * w + v;
    }
    res
}

#[derive(Debug, Clone, Copy)]
enum MinnesotaXKind {
    Gvt4,
    M05 {
        a: [f64; 12],
        csi_hf: f64,
        kappa: f64,
        mu: f64,
    },
    Dldf,
    M06L {
        a: [f64; 12],
        d: [f64; 6],
    },
    M08 {
        a: [f64; 12],
        b: [f64; 12],
    },
    M11 {
        a: [f64; 12],
        b: [f64; 12],
        omega: f64,
    },
    M11L {
        a: [f64; 12],
        b: [f64; 12],
        c: [f64; 12],
        d: [f64; 12],
        omega: f64,
    },
    Mn12 {
        c: &'static [f64; 40],
    },
}

const PAR_MN12_L: [f64; 40] = [
    6.735981e-01, -2.270598e+00, -2.613712e+00, 3.993609e+00, 4.635575e+00, 1.250676e+00,
    8.444920e-01, -1.301173e+01, -1.777730e+01, -4.627211e+00, 5.976605e+00,
    1.142897e+00, -2.040226e+01, -2.382843e+01, 7.119109e+00,
    -2.335726e+01, -1.622633e+01, 1.482732e+01,
    1.449285e+00, 1.020598e+01, 4.407450e+00, -2.008193e+01, -1.253561e+01,
    -5.435031e+00, 1.656736e+01, 2.000229e+01, -2.513105e+00,
    9.658436e+00, -3.825281e+00, -2.500000e+01,
    -2.070080e+00, -9.951913e+00, 8.731211e-01, 2.210891e+01,
    8.822633e+00, 2.499949e+01, 2.500000e+01,
    6.851693e-01, -7.406948e-02, -6.788000e-01,
];

const PAR_MN12_SX: [f64; 40] = [
    5.226556e-01, -2.681208e-01, -4.670705e+00, 3.067320e+00, 4.095370e+00, 2.653023e+00,
    5.165969e-01, -2.035442e+01, -9.946472e+00, 2.938637e+00, 1.131100e+01,
    4.752452e+00, -3.061331e+00, -2.523173e+01, 1.710903e+01,
    -2.357480e+01, -2.727754e+01, 1.603291e+01,
    1.842503e+00, 1.927120e+00, 1.107987e+01, -1.182087e+01, -1.117768e+01,
    -5.821000e+00, 2.266545e+01, 8.246708e+00, -4.778364e+00,
    5.329122e-01, -6.666755e+00, 1.671429e+00,
    -3.311409e+00, 3.415913e-01, -6.413076e+00, 1.038584e+01,
    9.026277e+00, 1.929689e+01, 2.669232e+01,
    1.517278e+00, -3.442503e+00, 1.100161e+00,
];

const PAR_MN15_L: [f64; 40] = [
    0.670864162, -0.822003903, -1.022407046, 1.689460986, -0.00562032, -0.110293849,
    0.972245178, -6.697641991, -4.322814495, -6.786641376, -5.687461462,
    9.419643818, 11.83939406, 5.086951311, 4.302369948,
    -8.07344065, 2.429988978, 11.09485698,
    1.247333909, 3.700485291, 0.867791614, -0.591190518, -0.295305435,
    -5.825759145, 2.537532196, 3.143390933, 2.939126332,
    0.599342114, 2.241702738, 2.035713838,
    -1.525344043, -2.325875691, 1.141940663, -1.563165026,
    7.882032871, 11.93400684, 9.852928303,
    0.584030245, -0.720941131, -2.836037078,
];

const PAR_MN15: [f64; 40] = [
    0.073852235, -0.839976156, -3.082660125, -1.02881285, -0.811697255, -0.063404387,
    2.54805518, -5.031578906, 0.31702159, 2.981868205, -0.749503735,
    0.231825661, 1.261961411, 1.665920815, 7.483304941,
    -2.544245723, 1.384720031, 6.902569885,
    1.657399451, 2.98526709, 6.89391326, 2.489813993, 1.454724691,
    -5.054324071, 2.35273334, 1.299104132, 1.203168217,
    0.121595877, 8.048348238, 21.91203659,
    -1.852335832, -3.4722735, -1.564591493, -2.29578769,
    3.666482991, 10.87074639, 9.696691388,
    0.630701064, -0.505825216, -3.562354535,
];

const PAR_CF22D: [f64; 40] = [
    0.24416116, -0.389728151, -1.829675858, 1.396044771, 2.315047133, 0.397552547,
    1.082144406, -7.894560034, -3.656253030, 2.574496508, 4.031038406,
    -3.931389433, 0.333519075, -3.032270318, 3.673752289,
    3.005997956, -6.463733874, -4.596755225,
    0.964839180, 0.363791944, 1.646506623, -3.504641550, -3.922228074,
    0.843718076, 10.779373313, 2.293612669, 7.088363286,
    2.598770741, -0.088522116, 7.180809030,
    -1.017514009, 1.735020310, 3.499241561, 0.922224945,
    -2.212903920, 0.243080429, 17.306321840,
    0.311402396, -3.257126009, -3.372399742,
];

#[derive(Debug, Clone)]
pub struct MinnesotaExchange {
    spin: Spin,
    id: i32,
    kind: MinnesotaXKind,
}

impl MinnesotaExchange {
    pub fn from_id(id: i32, spin: Spin) -> Option<Self> {
        let kind = match id {
            ids::XC_MGGA_X_GVT4 => MinnesotaXKind::Gvt4,
            ids::XC_HYB_MGGA_X_M05 => MinnesotaXKind::M05 {
                a: [
                    1.0, 0.08151, -0.43956, -3.22422, 2.01819, 8.79431, -0.00295, 9.82029,
                    -4.82351, -48.17574, 3.64802, 34.02248,
                ],
                csi_hf: 1.0 - 0.28,
                kappa: KAPPA_PBE,
                mu: MU_PBE,
            },
            ids::XC_HYB_MGGA_X_M05_2X => MinnesotaXKind::M05 {
                a: [
                    1.0, -0.56833, -1.30057, 5.50070, 9.06402, -32.21075, -23.73298, 70.22996,
                    29.88614, -60.25778, -13.22205, 15.23694,
                ],
                csi_hf: 1.0 - 0.56,
                kappa: KAPPA_PBE,
                mu: MU_PBE,
            },
            ids::XC_HYB_MGGA_X_M06_2X => MinnesotaXKind::M05 {
                a: [
                    4.600000e-01, -2.206052e-01, -9.431788e-02, 2.164494e+00, -2.556466e+00,
                    -1.422133e+01, 1.555044e+01, 3.598078e+01, -2.722754e+01, -3.924093e+01,
                    1.522808e+01, 1.522227e+01,
                ],
                csi_hf: 1.0,
                kappa: KAPPA_PBE,
                mu: MU_PBE,
            },
            ids::XC_HYB_MGGA_X_PI_M06_2X_DL => MinnesotaXKind::M05 {
                a: [
                    4.60000000e-01, -3.09008258e-04, -2.70748981e-03, 1.01431165e-02,
                    1.84599297e-02, -6.09892330e-02, -4.21257200e-02, 1.34832794e-01,
                    4.03138146e-02, -1.26515975e-01, -1.41390790e-02, 4.30423110e-02,
                ],
                csi_hf: 1.0,
                kappa: KAPPA_PBE,
                mu: MU_PBE,
            },
            ids::XC_HYB_MGGA_X_PI_M06_2X => MinnesotaXKind::M05 {
                a: [
                    4.60000000e-01, -1.24505449e-01, 5.84211450e-03, 2.08896213e+00,
                    -5.15824176e-01, -1.06018021e+01, 3.13539083e+00, 2.17306097e+01,
                    -5.62098212e+00, -1.89586861e+01, 3.04206869e+00, 5.83055526e+00,
                ],
                csi_hf: 1.0,
                kappa: KAPPA_PBE,
                mu: MU_PBE,
            },
            ids::XC_HYB_MGGA_X_DLDF => MinnesotaXKind::Dldf,
            ids::XC_MGGA_X_M06_L => MinnesotaXKind::M06L {
                a: [
                    0.3987756, 0.2548219, 0.3923994, -2.103655, -6.302147, 10.97615, 30.97273,
                    -23.18489, -56.73480, 21.60364, 34.21814, -9.049762,
                ],
                d: [
                    0.6012244, 0.004748822, -0.008635108, -0.000009308062, 0.00004482811, 0.0,
                ],
            },
            ids::XC_HYB_MGGA_X_M06_HF => MinnesotaXKind::M06L {
                a: [
                    1.179732e-01, -1.066708e+00, -1.462405e-01, 7.481848e+00, 3.776679e+00,
                    -4.436118e+01, -1.830962e+01, 1.003903e+02, 3.864360e+01, -9.806018e+01,
                    -2.557716e+01, 3.590404e+01,
                ],
                d: [-1.179732e-01, -2.500000e-03, -1.180065e-02, 0.0, 0.0, 0.0],
            },
            ids::XC_HYB_MGGA_X_M06 => MinnesotaXKind::M06L {
                a: [
                    5.877943e-01, -1.371776e-01, 2.682367e-01, -2.515898e+00, -2.978892e+00,
                    8.710679e+00, 1.688195e+01, -4.489724e+00, -3.299983e+01, -1.449050e+01,
                    2.043747e+01, 1.256504e+01,
                ],
                d: [1.422057e-01, 7.370319e-04, -1.601373e-02, 0.0, 0.0, 0.0],
            },
            ids::XC_MGGA_X_REVM06_L => MinnesotaXKind::M06L {
                a: [
                    1.423227252, 0.471820438, -0.167555701, -0.250154262, 0.062487588,
                    0.733501240, -2.359736776, -1.436594372, 0.444643793, 1.529925054,
                    2.053941717, -0.036536031,
                ],
                d: [-0.423227252, 0.0, 0.003724234, 0.0, 0.0, 0.0],
            },
            ids::XC_HYB_MGGA_X_REVM06 => MinnesotaXKind::M06L {
                a: [
                    0.6511394014, -0.1214497763, -0.1367041135, 0.3987218551, 0.6056741356,
                    -2.379738662, -1.492098351, 3.031473420, 0.5149637108, 2.633751911,
                    0.9886749252, -4.243714128,
                ],
                d: [-0.05523940140, 0.0, -0.003782631233, 0.0, 0.0, 0.0],
            },
            ids::XC_HYB_MGGA_X_M06_SX => MinnesotaXKind::M06L {
                a: [
                    9.96501680264007e-01, 3.01264933631367e-02, -1.03366758333673e-01,
                    -1.55653062500239e-01, 7.95768051149902e-03, 8.71986277454856e-02,
                    -8.16152625764469e-01, 6.72773006612420e-01, 5.21127186174968e-01,
                    3.99466945122217e-01, 5.19400018999204e-01, -9.65261552636835e-01,
                ],
                d: [-3.47792307472902e-01, 0.0, -2.70366787478266e-03, 0.0, 0.0, 0.0],
            },
            ids::XC_HYB_MGGA_X_M08_HX => MinnesotaXKind::M08 {
                a: [
                    1.3340172e+00, -9.4751087e+00, -1.2541893e+01, 9.1369974e+00, 3.4717204e+01,
                    5.8831807e+01, 7.1369574e+01, 2.3312961e+01, 4.8314679e+00, -6.5044167e+00,
                    -1.4058265e+01, 1.2880570e+01,
                ],
                b: [
                    -8.5631823e-01, 9.2810354e+00, 1.2260749e+01, -5.5189665e+00, -3.5534989e+01,
                    -8.2049996e+01, -6.8586558e+01, 3.6085694e+01, -9.3740983e+00, -5.9731688e+01,
                    1.6587868e+01, 1.3993203e+01,
                ],
            },
            ids::XC_HYB_MGGA_X_M08_SO => MinnesotaXKind::M08 {
                a: [
                    -3.4888428e-01, -5.8157416e+00, 3.7550810e+01, 6.3727406e+01, -5.3742313e+01,
                    -9.8595529e+01, 1.6282216e+01, 1.7513468e+01, -6.7627553e+00, 1.1106658e+01,
                    1.5663545e+00, 8.7603470e+00,
                ],
                b: [
                    7.8098428e-01, 5.4538178e+00, -3.7853348e+01, -6.2295080e+01, 4.6713254e+01,
                    8.7321376e+01, 1.6053446e+01, 2.0126920e+01, -4.0343695e+01, -5.8577565e+01,
                    2.0890272e+01, 1.0946903e+01,
                ],
            },
            ids::XC_HYB_MGGA_X_M11 => MinnesotaXKind::M11 {
                a: [
                    -0.18399900e+00, -1.39046703e+01, 1.18206837e+01, 3.10098465e+01,
                    -5.19625696e+01, 1.55750312e+01, -6.94775730e+00, -1.58465014e+02,
                    -1.48447565e+00, 5.51042124e+01, -1.34714184e+01, 0.0,
                ],
                b: [
                    0.75599900e+00, 1.37137944e+01, -1.27998304e+01, -2.93428814e+01,
                    5.91075674e+01, -2.27604866e+01, -1.02769340e+01, 1.64752731e+02,
                    1.85349258e+01, -5.56825639e+01, 7.47980859e+00, 0.0,
                ],
                omega: 0.25,
            },
            ids::XC_HYB_MGGA_X_REVM11 => MinnesotaXKind::M11 {
                a: [
                    -0.3288860885e+00, -8.3888150476e+00, 0.7123891057e+00, 3.6196212952e+00,
                    4.3941708207e+00, 5.0453345584e+00, 7.8667061191e+00, 0.0, 0.0, 0.0, 0.0, 0.0,
                ],
                b: [
                    1.1038860885e+00, 8.0476369587e+00, -0.7353624773e+00, -2.4735275550e+00,
                    -4.7319060355e+00, -5.8502502096e+00, -7.5059975327e+00, 0.0, 0.0, 0.0, 0.0,
                    0.0,
                ],
                omega: 0.40,
            },
            ids::XC_MGGA_X_M11_L => MinnesotaXKind::M11L {
                a: [
                    8.121131e-01, 1.738124e+01, 1.154007e+00, 6.869556e+01, 1.016864e+02,
                    -5.887467e+00, 4.517409e+01, -2.773149e+00, -2.617211e+01, 0.0, 0.0, 0.0,
                ],
                b: [
                    1.878869e-01, -1.653877e+01, 6.755753e-01, -7.567572e+01, -1.040272e+02,
                    1.831853e+01, -5.573352e+01, -3.520210e+00, 3.724276e+01, 0.0, 0.0, 0.0,
                ],
                c: [
                    -4.386615e-01, -1.214016e+02, -1.393573e+02, -2.046649e+00, 2.804098e+01,
                    -1.312258e+01, -6.361819e+00, -8.055758e-01, 3.736551e+00, 0.0, 0.0, 0.0,
                ],
                d: [
                    1.438662e+00, 1.209465e+02, 1.328252e+02, 1.296355e+01, 5.854866e+00,
                    -3.378162e+00, -4.423393e+01, 6.844475e+00, 1.949541e+01, 0.0, 0.0, 0.0,
                ],
                omega: 0.25,
            },
            ids::XC_MGGA_X_MN12_L => MinnesotaXKind::Mn12 { c: &PAR_MN12_L },
            ids::XC_HYB_MGGA_X_MN12_SX => MinnesotaXKind::Mn12 { c: &PAR_MN12_SX },
            ids::XC_MGGA_X_MN15_L => MinnesotaXKind::Mn12 { c: &PAR_MN15_L },
            ids::XC_HYB_MGGA_X_MN15 => MinnesotaXKind::Mn12 { c: &PAR_MN15 },
            ids::XC_HYB_MGGA_X_CF22D => MinnesotaXKind::Mn12 { c: &PAR_CF22D },
            _ => return None,
        };
        Some(Self { spin, id, kind })
    }
}

impl Functional for MinnesotaExchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.id).expect("Minnesota exchange ID exists in catalog")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for MinnesotaExchange {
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
        eval_mgga_x_from_fx_rho_xs2_ts(
            self.spin,
            np,
            rho,
            sigma,
            tau,
            zk,
            vrho,
            vsigma,
            vtau,
            |rho_s, xs2, ts| match kind {
                MinnesotaXKind::Gvt4 => {
                    let d = [
                        -9.800683e-01,
                        -3.556788e-03,
                        6.250326e-03,
                        -2.354518e-05,
                        -1.282732e-04,
                        3.574822e-04,
                    ];
                    -gvt4_dv(0.00186726, &d, xs2, 2.0 * (ts - K_FACTOR_C)) / X_FACTOR_C
                }
                MinnesotaXKind::M05 {
                    a,
                    csi_hf,
                    kappa,
                    mu,
                } => {
                    let p = xs2 * X2S_SPIN_SQ;
                    csi_hf * pbe_fx_dv(p, kappa, mu) * mgga_series_w_dv(&a, ts)
                }
                MinnesotaXKind::Dldf => {
                    let p = xs2 * X2S_SPIN_SQ;
                    let a = [1.0, -0.1637571, -0.1880028, -0.4490609, -0.0082359];
                    (1.0 - 0.6144129)
                        * pbe_fx_dv(p, 4.8827323, 0.3511128)
                        * mgga_series_w_dv(&a, ts)
                }
                MinnesotaXKind::M06L { a, d } => {
                    let p = xs2 * X2S_SPIN_SQ;
                    pbe_fx_dv(p, KAPPA_PBE, MU_PBE) * mgga_series_w_dv(&a, ts)
                        + gvt4_dv(0.00186726, &d, xs2, 2.0 * (ts - K_FACTOR_C))
                }
                MinnesotaXKind::M08 { a, b } => m08_f0_dv(&a, &b, xs2 * X2S_SPIN_SQ, ts),
                MinnesotaXKind::M11 { a, b, omega } => {
                    let kf = (rho_s * (6.0 * PI * PI)).cbrt();
                    let aa = omega / (2.0 * kf);
                    attenuation_erf_dv(aa) * m08_f0_dv(&a, &b, xs2 * X2S_SPIN_SQ, ts)
                }
                MinnesotaXKind::M11L { a, b, c, d, omega } => {
                    let kf = (rho_s * (6.0 * PI * PI)).cbrt();
                    let aa = omega / (2.0 * kf);
                    let att = attenuation_erf_dv(aa);
                    let p = xs2 * X2S_SPIN_SQ;
                    att * m08_f0_dv(&a, &b, p, ts) + (1.0 - att) * m08_f0_dv(&c, &d, p, ts)
                }
                MinnesotaXKind::Mn12 { c } => {
                    let r13 = rho_s.cbrt();
                    let vx = (2.5 * r13) / (1.0 + 2.5 * r13);
                    let ux = (0.004 * xs2) / (1.0 + 0.004 * xs2);
                    let w = mgga_w_dv(ts);
                    let ux2 = ux * ux;
                    let ux3 = ux2 * ux;
                    let vx2 = vx * vx;
                    let vx3 = vx2 * vx;
                    eval_poly_w(&c[0..6], w)
                        + eval_poly_w(&c[6..11], w) * ux
                        + eval_poly_w(&c[11..15], w) * ux2
                        + eval_poly_w(&c[15..18], w) * ux3
                        + eval_poly_w(&c[18..23], w) * vx
                        + eval_poly_w(&c[23..27], w) * ux * vx
                        + eval_poly_w(&c[27..30], w) * ux2 * vx
                        + eval_poly_w(&c[30..34], w) * vx2
                        + eval_poly_w(&c[34..37], w) * ux * vx2
                        + eval_poly_w(&c[37..40], w) * vx3
                }
            },
        );
    }
}
