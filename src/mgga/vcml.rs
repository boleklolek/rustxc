//! MCML and VCML meta-GGA exchange functionals
//! (XC_MGGA_X_MCML, ID = 644; XC_MGGA_X_VCML, ID = 651)
//!
//! Reference:
//! - K. Trepte and J. Voss, J. Comput. Chem. 43, 1104 (2022)

use crate::autodiff::DualVec;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{K_FACTOR_C, X2S_SPIN_SQ};
use crate::mgga::common::{eval_mgga_x_from_fx_xs2_ts, legendre_array};
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

const MBEEF_K: f64 = 6.5124;

const MCML_COEFS: [[f64; 8]; 8] = [
    [ 1.067841267592822e+00, -1.587224228252040e-01, -2.372737447003859e-01,  2.558752743285125e-03,
      6.748483298726394e-03,  1.199436228162263e-03,  1.552846614645878e-03,  5.848922069964790e-04],
    [ 2.032399091383024e-01,  1.179363564823021e-01, -1.437960658302686e-02, -1.030571429426108e-02,
      1.683215086686233e-02, -2.577333382727080e-04,  2.334616776649133e-03,  3.837976998664341e-04],
    [-6.952718706718514e-04,  1.794638556864410e-03, -1.153807045825489e-03, -7.090296813211244e-04,
      1.370288635457470e-04,  6.670848599065867e-03, -5.498112922165805e-03,  1.421391023843761e-03],
    [-2.565692477269114e-03,  2.125332357775206e-03, -9.641371299507833e-04,  3.712786171321043e-03,
      1.282471852770764e-03,  2.262886186270548e-04, -6.510071882485726e-03,  1.243327883803539e-02],
    [-2.170152177993684e-03,  2.915285520983635e-03, -1.863882881010248e-03, -2.494950550547465e-03,
      4.187827907710905e-04, -1.009981263546227e-03,  4.230264400260503e-04,  2.457525918536260e-03],
    [-2.723387704355568e-03,  2.007295399058147e-03, -1.189668304951413e-03,  1.672905908063297e-04,
     -2.721968500889238e-04, -5.869916483960576e-04,  1.136485825094485e-03,  1.522474179598972e-03],
    [-1.977607215613360e-03,  1.491587478361034e-03, -1.288306127279617e-03, -6.058496834176058e-04,
      2.776060240069905e-04, -1.622621390953226e-03,  4.260858412001439e-04, -3.682519432462936e-04],
    [-2.516160322803815e-03,  1.940164714223896e-03, -1.175614476758423e-03,  4.312411759243052e-04,
      3.212943141118693e-06, -2.202759704065197e-04,  3.807158595350892e-04, -3.695503801501715e-04],
];

const VCML_COEFS: [[f64; 8]; 8] = [
    [ 1.1050362267560025,    -0.1304673327239498,    -0.25273044468938444,   0.0020345583050872945,
      0.009705556829333915,  -0.0018727613481398786,  0.005056319358478653, -0.0014994572626212954],
    [ 0.19526954394443446,    0.12131628073942294,   -0.013135604251829597, -0.016823429546012295,
     -0.0021100890252897446, -0.0016609256494831233,  0.0028206838819829017, 0.00017309630990864668],
    [-0.00068200282327089,    0.0012341314639045392, -0.000835331263170036, -7.823588139015819e-05,
     -0.0014878680171769923,  0.005061925051098745,  -0.007631605623646023, -0.01006770315965861],
    [-0.00217177716567727,    0.0024977311122498513, -0.0008670535705479461, 0.0027822064319562786,
     -0.0002571281595426713, -3.656012084198544e-05, -0.009195715678311926,  0.010726279571787276],
    [-0.001432652476750007,   0.0050995906979556666,  0.0003180493235941731,-0.004704436332280876,
      0.0009891355730978566, -0.0010249162124576494,  0.0008367073496483024,-0.00031389079758955066],
    [-0.004500541251076788,   0.0016437722411542371,  8.482767148525194e-05,-0.00019375881298946268,
     -7.261106354828029e-05, -0.0038541498256550073, -0.0031296536914037784, 0.0038758929812102785],
    [ 0.00030574929164576756, 0.0005970286163074767, -0.0009048853909642742,-0.000689695394243961,
      0.0001331797359718674, -0.007555456486598222,   0.001864317026752979, -0.00019095139973664826],
    [-0.002025317083565653,   0.0023160016166370034,  0.00018939021743243079,0.0004308565933608885,
     -1.792697304428732e-05, -0.0005194058669188706, -0.00018156466410673526,-0.00029476504977320184],
];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VcmlVariant {
    Mcml,
    Vcml,
}

#[derive(Debug, Clone)]
pub struct VcmlExchange {
    spin: Spin,
    variant: VcmlVariant,
}

impl VcmlExchange {
    pub fn new_mcml(spin: Spin) -> Self {
        Self { spin, variant: VcmlVariant::Mcml }
    }

    pub fn new_vcml(spin: Spin) -> Self {
        Self { spin, variant: VcmlVariant::Vcml }
    }

    #[inline(always)]
    fn fx_dv<const N: usize>(&self, xs2: DualVec<N>, ts: DualVec<N>) -> DualVec<N> {
        let p = xs2 * X2S_SPIN_SQ;
        let a = (ts - xs2 * 0.125) / K_FACTOR_C;

        let xi = DualVec::constant(1.0) - DualVec::constant(2.0 * MBEEF_K) / (p + MBEEF_K);
        let a2 = a * a;
        let a3 = a2 * a;
        let xj = (DualVec::constant(1.0) - a2).powi(3) / (a3 * (a3 * 4.0 + 1.0) + 1.0);

        let p_xi = legendre_array::<8, N>(xi);
        let p_xj = legendre_array::<8, N>(xj);

        let coefs = match self.variant {
            VcmlVariant::Mcml => &MCML_COEFS,
            VcmlVariant::Vcml => &VCML_COEFS,
        };
        let mut fx = DualVec::constant(0.0);
        for (i, coef_row) in coefs.iter().enumerate() {
            let mut row = DualVec::constant(0.0);
            for (j, &c) in coef_row.iter().enumerate() {
                row += p_xi[j] * c;
            }
            fx += row * p_xj[i];
        }
        fx
    }
}

impl Functional for VcmlExchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        let id = match self.variant {
            VcmlVariant::Mcml => ids::XC_MGGA_X_MCML,
            VcmlVariant::Vcml => ids::XC_MGGA_X_VCML,
        };
        lookup_info_by_id(id).expect("MCML/VCML info exists")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for VcmlExchange {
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
        _lapl: Option<&[f64]>,
        tau: &[f64],
        zk: Option<&mut [f64]>,
        vrho: Option<&mut [f64]>,
        vsigma: Option<&mut [f64]>,
        vlapl: Option<&mut [f64]>,
        vtau: Option<&mut [f64]>,
    ) {
        if let Some(vl) = vlapl {
            vl[..np * self.spin.channels()].fill(0.0);
        }
        eval_mgga_x_from_fx_xs2_ts(
            self.spin,
            np,
            rho,
            sigma,
            tau,
            zk,
            vrho,
            vsigma,
            vtau,
            |xs2, ts| self.fx_dv(xs2, ts),
        );
    }
}
