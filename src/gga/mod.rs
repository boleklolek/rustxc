//! Generalized Gradient Approximation (GGA) functionals

pub mod b86;
pub mod b88;
pub mod b97;
pub mod beefvdw;
pub mod cap;
pub mod corr_extra;
pub mod corr_pbe_family;
pub mod exchange_extra;
pub mod exchange_special;
pub mod gg99;
pub mod hjs;
pub mod ityh;
pub mod kinetic;
pub mod kt1;
pub mod lyp;
pub mod lypr;
pub mod op;
pub mod optx;
pub mod p86_c;
pub mod pbe;
pub mod pbe_c;
pub mod pw86;
pub mod pw91_c;
pub mod pw91_x;
pub mod regtpss_c;
pub mod rpbe;
pub mod sfat;
pub mod ssb_sw;
pub mod tflw;
pub mod wc;
pub mod wpbeh;
pub mod zvpbeloc;

pub use b86::B86Exchange;
pub use b88::Becke88Exchange;
pub use b97::B97Functional;
pub use beefvdw::BeefvdwExchange;
pub use cap::{CapExchange, NcapExchange};
pub use corr_extra::{ExtraGgaCorrelation, TozerHandyXc};
pub use corr_pbe_family::PbeFamilyCorrelation;
pub use exchange_extra::ExtraGgaExchange;
pub use exchange_special::{
    Am05Exchange, CamS12Exchange, FdLb94Exchange, Ft97Exchange, Gga2dExchange, LbExchange,
    N12Exchange, PbeErfGwsExchange,
};
pub use gg99::Gg99Exchange;
pub use hjs::HjsExchange;
pub use ityh::ItyhExchange;
pub use kinetic::{Gds08Kinetic, GgaKinetic};
pub use kt1::Kt1Exchange;
pub use lyp::LypCorrelation;
pub use lypr::LyprCorrelation;
pub use op::{OpCorrelation, OpVariant};
pub use optx::OptxExchange;
pub use p86_c::P86Correlation;
pub use pbe::{PbeExchange, PbeintExchange};
pub use pbe_c::PbeCorrelation;
pub use pw86::Pw86Exchange;
pub use pw91_c::Pw91Correlation;
pub use pw91_x::Pw91Exchange;
pub use regtpss_c::RegtpssCorrelation;
pub use rpbe::RpbeExchange;
pub use sfat::SfatExchange;
pub use ssb_sw::SsbSwExchange;
pub use tflw::TflwKinetic;
pub use wc::WcExchange;
pub use wpbeh::WpbehExchange;
pub use zvpbeloc::{PbelocCorrelation, PbelocVariant};

use std::f64::consts::PI;

use crate::autodiff::{Dual, DualVec};
use crate::constants::{CX_SLATER, MIN_DENSITY};
use crate::types::Spin;

/// `1 / (2 * (6 * pi^2)^(1/3))` — spin-resolved conversion `s_sigma = X2S_SPIN * x_sigma`.
pub(crate) use crate::constants::{X2S_SPIN, X2S_SPIN_SQ};
/// Thomas-Fermi constant `C_F = (3/10) * (3 * pi^2)^(2/3)`.
pub(crate) fn cf_tf() -> f64 {
    0.3 * (3.0 * PI * PI).powf(2.0 / 3.0)
}

/// Evaluates any 3D spin-separable GGA exchange functional defined by `F_x(s^2)`.
#[inline(always)]
pub(crate) fn eval_gga_x_from_fx_s2<F>(
    spin: Spin,
    np: usize,
    rho: &[f64],
    sigma: &[f64],
    mut zk: Option<&mut [f64]>,
    mut vrho: Option<&mut [f64]>,
    mut vsigma: Option<&mut [f64]>,
    fx_s2: F,
) where
    F: Fn(Dual) -> Dual,
{
    let c_spin = -CX_SLATER * 2.0_f64.powf(1.0 / 3.0);
    match spin {
        Spin::Unpolarized => {
            for i in 0..np {
                let r = rho[i];
                if r <= MIN_DENSITY {
                    if let Some(z) = zk.as_deref_mut() { z[i] = 0.0; }
                    if let Some(v) = vrho.as_deref_mut() { v[i] = 0.0; }
                    if let Some(vs) = vsigma.as_deref_mut() { vs[i] = 0.0; }
                    continue;
                }
                let rs = 0.5 * r;
                let ss = (0.25 * sigma[i]).max(0.0);
                let rs_13 = rs.cbrt();
                let rs_43 = rs * rs_13;
                let rs_83 = rs_43 * rs_43;
                let s2 = X2S_SPIN_SQ * ss / rs_83;
                let res = fx_s2(Dual::var(s2));
                let f = res.val;
                let df = res.der;
                if let Some(z) = zk.as_deref_mut() {
                    z[i] = (2.0 * c_spin * rs_43 * f) / r;
                }
                if let Some(v) = vrho.as_deref_mut() {
                    v[i] = c_spin * rs_13 * ((4.0 / 3.0) * f - (8.0 / 3.0) * s2 * df);
                }
                if let Some(vs) = vsigma.as_deref_mut() {
                    // d(2 * e_s)/d(sigma) = 2 * (de_s/d(sigma_s)) * (1/4) = 0.5 * de_s/d(sigma_s)
                    vs[i] = 0.5 * c_spin * (X2S_SPIN_SQ / rs_43) * df;
                }
            }
        }
        Spin::Polarized => {
            for i in 0..np {
                let ra = rho[2 * i];
                let rb = rho[2 * i + 1];
                let rtot = ra + rb;
                if rtot <= MIN_DENSITY {
                    if let Some(z) = zk.as_deref_mut() { z[i] = 0.0; }
                    if let Some(v) = vrho.as_deref_mut() { v[2 * i] = 0.0; v[2 * i + 1] = 0.0; }
                    if let Some(vs) = vsigma.as_deref_mut() {
                        vs[3 * i] = 0.0; vs[3 * i + 1] = 0.0; vs[3 * i + 2] = 0.0;
                    }
                    continue;
                }
                let mut e_tot = 0.0;
                for (ch, &(rs, ss)) in [(ra, sigma[3 * i].max(0.0)), (rb, sigma[3 * i + 2].max(0.0))].iter().enumerate() {
                    if rs <= MIN_DENSITY {
                        if let Some(v) = vrho.as_deref_mut() { v[2 * i + ch] = 0.0; }
                        if let Some(vs) = vsigma.as_deref_mut() { vs[3 * i + 2 * ch] = 0.0; }
                        continue;
                    }
                    let rs_13 = rs.cbrt();
                    let rs_43 = rs * rs_13;
                    let rs_83 = rs_43 * rs_43;
                    let s2 = X2S_SPIN_SQ * ss / rs_83;
                    let res = fx_s2(Dual::var(s2));
                    let f = res.val;
                    let df = res.der;
                    e_tot += c_spin * rs_43 * f;
                    if let Some(v) = vrho.as_deref_mut() {
                        v[2 * i + ch] = c_spin * rs_13 * ((4.0 / 3.0) * f - (8.0 / 3.0) * s2 * df);
                    }
                    if let Some(vs) = vsigma.as_deref_mut() {
                        vs[3 * i + 2 * ch] = c_spin * (X2S_SPIN_SQ / rs_43) * df;
                    }
                }
                if let Some(z) = zk.as_deref_mut() { z[i] = e_tot / rtot; }
                if let Some(vs) = vsigma.as_deref_mut() { vs[3 * i + 1] = 0.0; }
            }
        }
    }
}

/// Evaluates any 3D spin-separable GGA kinetic energy functional defined by `F_k(s^2)`.
#[inline(always)]
pub(crate) fn eval_gga_k_from_fk_s2<F>(
    spin: Spin,
    np: usize,
    rho: &[f64],
    sigma: &[f64],
    mut zk: Option<&mut [f64]>,
    mut vrho: Option<&mut [f64]>,
    mut vsigma: Option<&mut [f64]>,
    fk_s2: F,
) where
    F: Fn(Dual) -> Dual,
{
    let c_spin = cf_tf() * 2.0_f64.powf(2.0 / 3.0);
    match spin {
        Spin::Unpolarized => {
            for i in 0..np {
                let r = rho[i];
                if r <= MIN_DENSITY {
                    if let Some(z) = zk.as_deref_mut() { z[i] = 0.0; }
                    if let Some(v) = vrho.as_deref_mut() { v[i] = 0.0; }
                    if let Some(vs) = vsigma.as_deref_mut() { vs[i] = 0.0; }
                    continue;
                }
                let rs = 0.5 * r;
                let ss = (0.25 * sigma[i]).max(0.0);
                let rs_13 = rs.cbrt();
                let rs_23 = rs_13 * rs_13;
                let rs_53 = rs * rs_23;
                let rs_83 = rs_53 * rs;
                let s2 = X2S_SPIN_SQ * ss / rs_83;
                let res = fk_s2(Dual::var(s2));
                let f = res.val;
                let df = res.der;
                if let Some(z) = zk.as_deref_mut() {
                    z[i] = (2.0 * c_spin * rs_53 * f) / r;
                }
                if let Some(v) = vrho.as_deref_mut() {
                    v[i] = c_spin * rs_23 * ((5.0 / 3.0) * f - (8.0 / 3.0) * s2 * df);
                }
                if let Some(vs) = vsigma.as_deref_mut() {
                    vs[i] = 0.5 * c_spin * (X2S_SPIN_SQ / rs) * df;
                }
            }
        }
        Spin::Polarized => {
            for i in 0..np {
                let ra = rho[2 * i];
                let rb = rho[2 * i + 1];
                let rtot = ra + rb;
                if rtot <= MIN_DENSITY {
                    if let Some(z) = zk.as_deref_mut() { z[i] = 0.0; }
                    if let Some(v) = vrho.as_deref_mut() { v[2 * i] = 0.0; v[2 * i + 1] = 0.0; }
                    if let Some(vs) = vsigma.as_deref_mut() {
                        vs[3 * i] = 0.0; vs[3 * i + 1] = 0.0; vs[3 * i + 2] = 0.0;
                    }
                    continue;
                }
                let mut e_tot = 0.0;
                for (ch, &(rs, ss)) in [(ra, sigma[3 * i].max(0.0)), (rb, sigma[3 * i + 2].max(0.0))].iter().enumerate() {
                    if rs <= MIN_DENSITY {
                        if let Some(v) = vrho.as_deref_mut() { v[2 * i + ch] = 0.0; }
                        if let Some(vs) = vsigma.as_deref_mut() { vs[3 * i + 2 * ch] = 0.0; }
                        continue;
                    }
                    let rs_13 = rs.cbrt();
                    let rs_23 = rs_13 * rs_13;
                    let rs_53 = rs * rs_23;
                    let rs_83 = rs_53 * rs;
                    let s2 = X2S_SPIN_SQ * ss / rs_83;
                    let res = fk_s2(Dual::var(s2));
                    let f = res.val;
                    let df = res.der;
                    e_tot += c_spin * rs_53 * f;
                    if let Some(v) = vrho.as_deref_mut() {
                        v[2 * i + ch] = c_spin * rs_23 * ((5.0 / 3.0) * f - (8.0 / 3.0) * s2 * df);
                    }
                    if let Some(vs) = vsigma.as_deref_mut() {
                        vs[3 * i + 2 * ch] = c_spin * (X2S_SPIN_SQ / rs) * df;
                    }
                }
                if let Some(z) = zk.as_deref_mut() { z[i] = e_tot / rtot; }
                if let Some(vs) = vsigma.as_deref_mut() { vs[3 * i + 1] = 0.0; }
            }
        }
    }
}

/// Evaluates any general GGA functional from energy-density-per-volume `f(ra, rb, saa, sab, sbb)`.
#[inline(always)]
pub(crate) fn eval_gga_from_spin_dual<F>(
    spin: Spin,
    np: usize,
    rho: &[f64],
    sigma: &[f64],
    mut zk: Option<&mut [f64]>,
    mut vrho: Option<&mut [f64]>,
    mut vsigma: Option<&mut [f64]>,
    f: F,
) where
    F: Fn(Dual, Dual, Dual, Dual, Dual) -> Dual,
{
    match spin {
        Spin::Unpolarized => {
            for i in 0..np {
                let r = rho[i];
                if r <= MIN_DENSITY {
                    if let Some(z) = zk.as_deref_mut() { z[i] = 0.0; }
                    if let Some(v) = vrho.as_deref_mut() { v[i] = 0.0; }
                    if let Some(vs) = vsigma.as_deref_mut() { vs[i] = 0.0; }
                    continue;
                }
                let s = sigma[i].max(0.0);
                let hr = 0.5 * r;
                let qs = 0.25 * s;
                let e_r = f(
                    Dual::new(hr, 0.5),
                    Dual::new(hr, 0.5),
                    Dual::constant(qs),
                    Dual::constant(qs),
                    Dual::constant(qs),
                );
                if let Some(z) = zk.as_deref_mut() { z[i] = e_r.val / r; }
                if let Some(v) = vrho.as_deref_mut() { v[i] = e_r.der; }
                if let Some(vs) = vsigma.as_deref_mut() {
                    let e_s = f(
                        Dual::constant(hr),
                        Dual::constant(hr),
                        Dual::new(qs, 0.25),
                        Dual::new(qs, 0.25),
                        Dual::new(qs, 0.25),
                    );
                    vs[i] = e_s.der;
                }
            }
        }
        Spin::Polarized => {
            for i in 0..np {
                let ra = rho[2 * i].max(0.0);
                let rb = rho[2 * i + 1].max(0.0);
                let rtot = ra + rb;
                if rtot <= MIN_DENSITY {
                    if let Some(z) = zk.as_deref_mut() { z[i] = 0.0; }
                    if let Some(v) = vrho.as_deref_mut() { v[2 * i] = 0.0; v[2 * i + 1] = 0.0; }
                    if let Some(vs) = vsigma.as_deref_mut() {
                        vs[3 * i] = 0.0; vs[3 * i + 1] = 0.0; vs[3 * i + 2] = 0.0;
                    }
                    continue;
                }
                let saa = sigma[3 * i].max(0.0);
                let sbb = sigma[3 * i + 2].max(0.0);
                let sab = sigma[3 * i + 1];
                let e_ra = f(
                    Dual::var(ra),
                    Dual::constant(rb),
                    Dual::constant(saa),
                    Dual::constant(sab),
                    Dual::constant(sbb),
                );
                if let Some(z) = zk.as_deref_mut() { z[i] = e_ra.val / rtot; }
                if let Some(v) = vrho.as_deref_mut() {
                    v[2 * i] = e_ra.der;
                    v[2 * i + 1] = f(
                        Dual::constant(ra),
                        Dual::var(rb),
                        Dual::constant(saa),
                        Dual::constant(sab),
                        Dual::constant(sbb),
                    )
                    .der;
                }
                if let Some(vs) = vsigma.as_deref_mut() {
                    vs[3 * i] = f(
                        Dual::constant(ra),
                        Dual::constant(rb),
                        Dual::var(saa),
                        Dual::constant(sab),
                        Dual::constant(sbb),
                    )
                    .der;
                    vs[3 * i + 1] = f(
                        Dual::constant(ra),
                        Dual::constant(rb),
                        Dual::constant(saa),
                        Dual::var(sab),
                        Dual::constant(sbb),
                    )
                    .der;
                    vs[3 * i + 2] = f(
                        Dual::constant(ra),
                        Dual::constant(rb),
                        Dual::constant(saa),
                        Dual::constant(sab),
                        Dual::var(sbb),
                    )
                    .der;
                }
            }
        }
    }
}

/// Evaluates any general GGA functional from energy-density-per-volume
/// `f(ra, rb, saa, sab, sbb)` in a **single** vectorized `DualVec<5>` pass.
#[inline(always)]
pub(crate) fn eval_gga_from_spin_dv<F>(
    spin: Spin,
    np: usize,
    rho: &[f64],
    sigma: &[f64],
    mut zk: Option<&mut [f64]>,
    mut vrho: Option<&mut [f64]>,
    mut vsigma: Option<&mut [f64]>,
    f: F,
) where
    F: Fn(DualVec<5>, DualVec<5>, DualVec<5>, DualVec<5>, DualVec<5>) -> DualVec<5>,
{
    match spin {
        Spin::Unpolarized => {
            for i in 0..np {
                let r = rho[i];
                if r <= MIN_DENSITY {
                    if let Some(z) = zk.as_deref_mut() { z[i] = 0.0; }
                    if let Some(v) = vrho.as_deref_mut() { v[i] = 0.0; }
                    if let Some(vs) = vsigma.as_deref_mut() { vs[i] = 0.0; }
                    continue;
                }
                let s = sigma[i].max(0.0);
                let hr = DualVec { val: 0.5 * r, der: [0.5, 0.0, 0.0, 0.0, 0.0] };
                let qs = DualVec { val: 0.25 * s, der: [0.0, 0.25, 0.0, 0.0, 0.0] };
                let e = f(hr, hr, qs, qs, qs);
                if let Some(z) = zk.as_deref_mut() { z[i] = e.val / r; }
                if let Some(v) = vrho.as_deref_mut() { v[i] = e.der[0]; }
                if let Some(vs) = vsigma.as_deref_mut() { vs[i] = e.der[1]; }
            }
        }
        Spin::Polarized => {
            for i in 0..np {
                let ra = rho[2 * i].max(0.0);
                let rb = rho[2 * i + 1].max(0.0);
                let rtot = ra + rb;
                if rtot <= MIN_DENSITY {
                    if let Some(z) = zk.as_deref_mut() { z[i] = 0.0; }
                    if let Some(v) = vrho.as_deref_mut() { v[2 * i] = 0.0; v[2 * i + 1] = 0.0; }
                    if let Some(vs) = vsigma.as_deref_mut() {
                        vs[3 * i] = 0.0; vs[3 * i + 1] = 0.0; vs[3 * i + 2] = 0.0;
                    }
                    continue;
                }
                let saa = sigma[3 * i].max(0.0);
                let sab = sigma[3 * i + 1];
                let sbb = sigma[3 * i + 2].max(0.0);
                let e = f(
                    DualVec::var(ra, 0),
                    DualVec::var(rb, 1),
                    DualVec::var(saa, 2),
                    DualVec::var(sab, 3),
                    DualVec::var(sbb, 4),
                );
                if let Some(z) = zk.as_deref_mut() { z[i] = e.val / rtot; }
                if let Some(v) = vrho.as_deref_mut() {
                    v[2 * i] = e.der[0];
                    v[2 * i + 1] = e.der[1];
                }
                if let Some(vs) = vsigma.as_deref_mut() {
                    vs[3 * i] = e.der[2];
                    vs[3 * i + 1] = e.der[3];
                    vs[3 * i + 2] = e.der[4];
                }
            }
        }
    }
}
