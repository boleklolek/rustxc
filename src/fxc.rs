//! Second-derivative (`fxc`) evaluation helpers via 4th-order central finite
//! differences of exact analytical first derivatives (`vxc`).
//!
//! Used as the default implementation of `eval_fxc` on `LdaFunctional`,
//! `GgaFunctional`, and `MggaFunctional` so that all 712 functionals support
//! `fxc` out of the box with ~1e-11..1e-13 relative accuracy, while core
//! TD-DFT functionals override `eval_fxc` with exact analytical `Dual2<N>`.

#![allow(clippy::needless_range_loop)]

use crate::constants::MIN_DENSITY;
use crate::traits::{GgaFunctional, LdaFunctional, MggaFunctional, MggaFxcOut};
use crate::types::Spin;

const CHUNK: usize = 128;

/// Computes an adaptive 4-point central-difference step for a non-negative
/// quantity (`rho`, `sigma_aa`, `sigma_bb`, `tau`), ensuring `x - 2h > 0`.
#[inline(always)]
fn step_pos(x: f64) -> f64 {
    if x <= 1e-11 {
        0.0
    } else {
        (1e-4 * x).max(1e-7).min(0.2 * x)
    }
}

/// Computes an adaptive 4-point central-difference step for a signed quantity
/// (`sigma_ab`, `lapl`).
#[inline(always)]
fn step_signed(x: f64) -> f64 {
    (1e-4 * x.abs()).max(1e-7)
}

/// 4th-order central difference combination: `(-f(+2h) + 8 f(+h) - 8 f(-h) + f(-2h)) / (12 h)`.
#[inline(always)]
fn diff4(fp2: f64, fp1: f64, fm1: f64, fm2: f64, h: f64) -> f64 {
    if h == 0.0 {
        0.0
    } else {
        (-fp2 + 8.0 * fp1 - 8.0 * fm1 + fm2) / (12.0 * h)
    }
}

/// Default `fxc` for any `LdaFunctional` via 4th-order central differences of `vrho`.
pub fn lda_fxc_fd<F: LdaFunctional + ?Sized>(
    func: &F,
    np: usize,
    rho: &[f64],
    v2rho2: &mut [f64],
) {
    let spin = func.spin();
    let nch = spin.channels();
    let mut r_buf = [0.0; 2 * CHUNK];
    let mut vp2 = [0.0; 2 * CHUNK];
    let mut vp1 = [0.0; 2 * CHUNK];
    let mut vm1 = [0.0; 2 * CHUNK];
    let mut vm2 = [0.0; 2 * CHUNK];
    let mut h_buf = [0.0; CHUNK];

    let mut offset = 0;
    while offset < np {
        let len = (np - offset).min(CHUNK);
        let r_base = &rho[offset * nch..(offset + len) * nch];

        match spin {
            Spin::Unpolarized => {
                for i in 0..len {
                    h_buf[i] = if r_base[i] > MIN_DENSITY {
                        step_pos(r_base[i])
                    } else {
                        0.0
                    };
                }
                for (mult, out) in [
                    (2.0, &mut vp2),
                    (1.0, &mut vp1),
                    (-1.0, &mut vm1),
                    (-2.0, &mut vm2),
                ] {
                    for i in 0..len {
                        r_buf[i] = r_base[i] + mult * h_buf[i];
                    }
                    func.eval_exc_vxc(len, &r_buf[..len], None, Some(&mut out[..len]));
                }
                for i in 0..len {
                    v2rho2[offset + i] = diff4(vp2[i], vp1[i], vm1[i], vm2[i], h_buf[i]);
                }
            }
            Spin::Polarized => {
                // var 0: rho_a, var 1: rho_b
                let mut d_aa = [0.0; CHUNK];
                let mut d_ba = [0.0; CHUNK];
                let mut d_ab = [0.0; CHUNK];
                let mut d_bb = [0.0; CHUNK];

                for var in 0..2 {
                    for i in 0..len {
                        let rtot = r_base[2 * i] + r_base[2 * i + 1];
                        h_buf[i] = if rtot > MIN_DENSITY {
                            step_pos(r_base[2 * i + var])
                        } else {
                            0.0
                        };
                    }
                    for (mult, out) in [
                        (2.0, &mut vp2),
                        (1.0, &mut vp1),
                        (-1.0, &mut vm1),
                        (-2.0, &mut vm2),
                    ] {
                        r_buf[..2 * len].copy_from_slice(r_base);
                        for i in 0..len {
                            r_buf[2 * i + var] += mult * h_buf[i];
                        }
                        func.eval_exc_vxc(len, &r_buf[..2 * len], None, Some(&mut out[..2 * len]));
                    }
                    for i in 0..len {
                        let dv0 = diff4(vp2[2 * i], vp1[2 * i], vm1[2 * i], vm2[2 * i], h_buf[i]);
                        let dv1 = diff4(
                            vp2[2 * i + 1],
                            vp1[2 * i + 1],
                            vm1[2 * i + 1],
                            vm2[2 * i + 1],
                            h_buf[i],
                        );
                        if var == 0 {
                            d_aa[i] = dv0;
                            d_ba[i] = dv1;
                        } else {
                            d_ab[i] = dv0;
                            d_bb[i] = dv1;
                        }
                    }
                }
                for i in 0..len {
                    let gi = offset + i;
                    v2rho2[3 * gi] = d_aa[i];
                    v2rho2[3 * gi + 1] = 0.5 * (d_ab[i] + d_ba[i]);
                    v2rho2[3 * gi + 2] = d_bb[i];
                }
            }
        }
        offset += len;
    }
}

/// Default `fxc` for any `GgaFunctional` via 4th-order central differences of `(vrho, vsigma)`.
pub fn gga_fxc_fd<F: GgaFunctional + ?Sized>(
    func: &F,
    np: usize,
    rho: &[f64],
    sigma: &[f64],
    mut v2rho2: Option<&mut [f64]>,
    mut v2rhosigma: Option<&mut [f64]>,
    mut v2sigma2: Option<&mut [f64]>,
) {
    let spin = func.spin();
    let nch = spin.channels();
    let sch = spin.sigma_channels();

    let mut r_buf = [0.0; 2 * CHUNK];
    let mut s_buf = [0.0; 3 * CHUNK];
    let mut vr = [[0.0; 2 * CHUNK]; 4];
    let mut vs = [[0.0; 3 * CHUNK]; 4];
    let mut h_buf = [0.0; CHUNK];
    let mults = [2.0_f64, 1.0, -1.0, -2.0];

    let mut offset = 0;
    while offset < np {
        let len = (np - offset).min(CHUNK);
        let r_base = &rho[offset * nch..(offset + len) * nch];
        let s_base = &sigma[offset * sch..(offset + len) * sch];

        match spin {
            Spin::Unpolarized => {
                // var 0: rho, var 1: sigma
                let mut h_rr = [0.0; CHUNK];
                let mut h_rs = [0.0; CHUNK];
                let mut h_sr = [0.0; CHUNK];
                let mut h_ss = [0.0; CHUNK];

                for var in 0..2 {
                    for i in 0..len {
                        h_buf[i] = if r_base[i] <= MIN_DENSITY {
                            0.0
                        } else if var == 0 {
                            step_pos(r_base[i])
                        } else {
                            step_pos(s_base[i])
                        };
                    }
                    for k in 0..4 {
                        r_buf[..len].copy_from_slice(r_base);
                        s_buf[..len].copy_from_slice(s_base);
                        if var == 0 {
                            for i in 0..len {
                                r_buf[i] += mults[k] * h_buf[i];
                            }
                        } else {
                            for i in 0..len {
                                s_buf[i] += mults[k] * h_buf[i];
                            }
                        }
                        func.eval_exc_vxc(
                            len,
                            &r_buf[..len],
                            &s_buf[..len],
                            None,
                            Some(&mut vr[k][..len]),
                            Some(&mut vs[k][..len]),
                        );
                    }
                    for i in 0..len {
                        let dvr = diff4(vr[0][i], vr[1][i], vr[2][i], vr[3][i], h_buf[i]);
                        let dvs = diff4(vs[0][i], vs[1][i], vs[2][i], vs[3][i], h_buf[i]);
                        if var == 0 {
                            h_rr[i] = dvr;
                            h_sr[i] = dvs;
                        } else {
                            h_rs[i] = dvr;
                            h_ss[i] = dvs;
                        }
                    }
                }
                for i in 0..len {
                    let gi = offset + i;
                    if let Some(ref mut out) = v2rho2 {
                        out[gi] = h_rr[i];
                    }
                    if let Some(ref mut out) = v2rhosigma {
                        out[gi] = 0.5 * (h_rs[i] + h_sr[i]);
                    }
                    if let Some(ref mut out) = v2sigma2 {
                        out[gi] = h_ss[i];
                    }
                }
            }
            Spin::Polarized => {
                // 5 input vars: 0=ra, 1=rb, 2=saa, 3=sab, 4=sbb
                // Full 5x5 Jacobian J[out_var][in_var] per point in chunk
                let mut jac = [[[0.0_f64; 5]; 5]; CHUNK];

                for var in 0..5 {
                    for i in 0..len {
                        let rtot = r_base[2 * i] + r_base[2 * i + 1];
                        h_buf[i] = if rtot <= MIN_DENSITY {
                            0.0
                        } else {
                            match var {
                                0 => step_pos(r_base[2 * i]),
                                1 => step_pos(r_base[2 * i + 1]),
                                2 => step_pos(s_base[3 * i]),
                                3 => step_signed(s_base[3 * i + 1]),
                                _ => step_pos(s_base[3 * i + 2]),
                            }
                        };
                    }
                    for k in 0..4 {
                        r_buf[..2 * len].copy_from_slice(r_base);
                        s_buf[..3 * len].copy_from_slice(s_base);
                        match var {
                            0 => {
                                for i in 0..len {
                                    r_buf[2 * i] += mults[k] * h_buf[i];
                                }
                            }
                            1 => {
                                for i in 0..len {
                                    r_buf[2 * i + 1] += mults[k] * h_buf[i];
                                }
                            }
                            2 => {
                                for i in 0..len {
                                    s_buf[3 * i] += mults[k] * h_buf[i];
                                }
                            }
                            3 => {
                                for i in 0..len {
                                    s_buf[3 * i + 1] += mults[k] * h_buf[i];
                                }
                            }
                            _ => {
                                for i in 0..len {
                                    s_buf[3 * i + 2] += mults[k] * h_buf[i];
                                }
                            }
                        }
                        func.eval_exc_vxc(
                            len,
                            &r_buf[..2 * len],
                            &s_buf[..3 * len],
                            None,
                            Some(&mut vr[k][..2 * len]),
                            Some(&mut vs[k][..3 * len]),
                        );
                    }
                    for i in 0..len {
                        let h = h_buf[i];
                        jac[i][0][var] =
                            diff4(vr[0][2 * i], vr[1][2 * i], vr[2][2 * i], vr[3][2 * i], h);
                        jac[i][1][var] = diff4(
                            vr[0][2 * i + 1],
                            vr[1][2 * i + 1],
                            vr[2][2 * i + 1],
                            vr[3][2 * i + 1],
                            h,
                        );
                        jac[i][2][var] =
                            diff4(vs[0][3 * i], vs[1][3 * i], vs[2][3 * i], vs[3][3 * i], h);
                        jac[i][3][var] = diff4(
                            vs[0][3 * i + 1],
                            vs[1][3 * i + 1],
                            vs[2][3 * i + 1],
                            vs[3][3 * i + 1],
                            h,
                        );
                        jac[i][4][var] = diff4(
                            vs[0][3 * i + 2],
                            vs[1][3 * i + 2],
                            vs[2][3 * i + 2],
                            vs[3][3 * i + 2],
                            h,
                        );
                    }
                }

                for i in 0..len {
                    let gi = offset + i;
                    let sym = |a: usize, b: usize| 0.5 * (jac[i][a][b] + jac[i][b][a]);
                    if let Some(ref mut out) = v2rho2 {
                        out[3 * gi] = jac[i][0][0];
                        out[3 * gi + 1] = sym(0, 1);
                        out[3 * gi + 2] = jac[i][1][1];
                    }
                    if let Some(ref mut out) = v2rhosigma {
                        out[6 * gi] = sym(0, 2);
                        out[6 * gi + 1] = sym(0, 3);
                        out[6 * gi + 2] = sym(0, 4);
                        out[6 * gi + 3] = sym(1, 2);
                        out[6 * gi + 4] = sym(1, 3);
                        out[6 * gi + 5] = sym(1, 4);
                    }
                    if let Some(ref mut out) = v2sigma2 {
                        out[6 * gi] = jac[i][2][2];
                        out[6 * gi + 1] = sym(2, 3);
                        out[6 * gi + 2] = sym(2, 4);
                        out[6 * gi + 3] = jac[i][3][3];
                        out[6 * gi + 4] = sym(3, 4);
                        out[6 * gi + 5] = jac[i][4][4];
                    }
                }
            }
        }
        offset += len;
    }
}

/// Default `fxc` for any `MggaFunctional` via 4th-order central differences of
/// `(vrho, vsigma, vlapl, vtau)`.
pub fn mgga_fxc_fd<F: MggaFunctional + ?Sized>(
    func: &F,
    np: usize,
    rho: &[f64],
    sigma: &[f64],
    lapl: Option<&[f64]>,
    tau: &[f64],
    mut out: MggaFxcOut<'_>,
) {
    let spin = func.spin();
    let nch = spin.channels();
    let sch = spin.sigma_channels();
    let need_lapl = lapl.is_some()
        || out.v2rholapl.is_some()
        || out.v2sigmalapl.is_some()
        || out.v2lapl2.is_some()
        || out.v2lapltau.is_some();

    let mut r_buf = [0.0; 2 * CHUNK];
    let mut s_buf = [0.0; 3 * CHUNK];
    let mut l_buf = [0.0; 2 * CHUNK];
    let mut t_buf = [0.0; 2 * CHUNK];
    let mut vr = [[0.0; 2 * CHUNK]; 4];
    let mut vs = [[0.0; 3 * CHUNK]; 4];
    let mut vl = [[0.0; 2 * CHUNK]; 4];
    let mut vt = [[0.0; 2 * CHUNK]; 4];
    let mut h_buf = [0.0; CHUNK];
    let mults = [2.0_f64, 1.0, -1.0, -2.0];

    let mut offset = 0;
    while offset < np {
        let len = (np - offset).min(CHUNK);
        let r_base = &rho[offset * nch..(offset + len) * nch];
        let s_base = &sigma[offset * sch..(offset + len) * sch];
        let t_base = &tau[offset * nch..(offset + len) * nch];
        let l_base = lapl.map(|a| &a[offset * nch..(offset + len) * nch]);

        match spin {
            Spin::Unpolarized => {
                // 4 vars: 0=rho, 1=sigma, 2=lapl, 3=tau
                let mut jac = [[[0.0_f64; 4]; 4]; CHUNK];

                for var in 0..4 {
                    if var == 2 && !need_lapl {
                        continue;
                    }
                    for i in 0..len {
                        h_buf[i] = if r_base[i] <= MIN_DENSITY {
                            0.0
                        } else {
                            match var {
                                0 => step_pos(r_base[i]),
                                1 => step_pos(s_base[i]),
                                2 => step_signed(l_base.map_or(0.0, |a| a[i])),
                                _ => step_pos(t_base[i]),
                            }
                        };
                    }
                    for k in 0..4 {
                        r_buf[..len].copy_from_slice(r_base);
                        s_buf[..len].copy_from_slice(s_base);
                        t_buf[..len].copy_from_slice(t_base);
                        if let Some(lb) = l_base {
                            l_buf[..len].copy_from_slice(lb);
                        } else {
                            l_buf[..len].fill(0.0);
                        }
                        match var {
                            0 => {
                                for i in 0..len {
                                    r_buf[i] += mults[k] * h_buf[i];
                                }
                            }
                            1 => {
                                for i in 0..len {
                                    s_buf[i] += mults[k] * h_buf[i];
                                }
                            }
                            2 => {
                                for i in 0..len {
                                    l_buf[i] += mults[k] * h_buf[i];
                                }
                            }
                            _ => {
                                for i in 0..len {
                                    t_buf[i] += mults[k] * h_buf[i];
                                }
                            }
                        }
                        let l_in = if need_lapl {
                            Some(&l_buf[..len])
                        } else {
                            None
                        };
                        let vl_out = if need_lapl {
                            Some(&mut vl[k][..len])
                        } else {
                            None
                        };
                        func.eval_exc_vxc(
                            len,
                            &r_buf[..len],
                            &s_buf[..len],
                            l_in,
                            &t_buf[..len],
                            None,
                            Some(&mut vr[k][..len]),
                            Some(&mut vs[k][..len]),
                            vl_out,
                            Some(&mut vt[k][..len]),
                        );
                    }
                    for i in 0..len {
                        let h = h_buf[i];
                        jac[i][0][var] = diff4(vr[0][i], vr[1][i], vr[2][i], vr[3][i], h);
                        jac[i][1][var] = diff4(vs[0][i], vs[1][i], vs[2][i], vs[3][i], h);
                        if need_lapl {
                            jac[i][2][var] = diff4(vl[0][i], vl[1][i], vl[2][i], vl[3][i], h);
                        }
                        jac[i][3][var] = diff4(vt[0][i], vt[1][i], vt[2][i], vt[3][i], h);
                    }
                }

                for i in 0..len {
                    let gi = offset + i;
                    let sym = |a: usize, b: usize| 0.5 * (jac[i][a][b] + jac[i][b][a]);
                    if let Some(ref mut v) = out.v2rho2 { v[gi] = jac[i][0][0]; }
                    if let Some(ref mut v) = out.v2rhosigma { v[gi] = sym(0, 1); }
                    if let Some(ref mut v) = out.v2rholapl { v[gi] = sym(0, 2); }
                    if let Some(ref mut v) = out.v2rhotau { v[gi] = sym(0, 3); }
                    if let Some(ref mut v) = out.v2sigma2 { v[gi] = jac[i][1][1]; }
                    if let Some(ref mut v) = out.v2sigmalapl { v[gi] = sym(1, 2); }
                    if let Some(ref mut v) = out.v2sigmatau { v[gi] = sym(1, 3); }
                    if let Some(ref mut v) = out.v2lapl2 { v[gi] = jac[i][2][2]; }
                    if let Some(ref mut v) = out.v2lapltau { v[gi] = sym(2, 3); }
                    if let Some(ref mut v) = out.v2tau2 { v[gi] = jac[i][3][3]; }
                }
            }
            Spin::Polarized => {
                // 9 vars: 0=ra, 1=rb, 2=saa, 3=sab, 4=sbb, 5=la, 6=lb, 7=ta, 8=tb
                let mut jac = [[[0.0_f64; 9]; 9]; CHUNK];

                for var in 0..9 {
                    if (var == 5 || var == 6) && !need_lapl {
                        continue;
                    }
                    for i in 0..len {
                        let rtot = r_base[2 * i] + r_base[2 * i + 1];
                        h_buf[i] = if rtot <= MIN_DENSITY {
                            0.0
                        } else {
                            match var {
                                0 => step_pos(r_base[2 * i]),
                                1 => step_pos(r_base[2 * i + 1]),
                                2 => step_pos(s_base[3 * i]),
                                3 => step_signed(s_base[3 * i + 1]),
                                4 => step_pos(s_base[3 * i + 2]),
                                5 => step_signed(l_base.map_or(0.0, |a| a[2 * i])),
                                6 => step_signed(l_base.map_or(0.0, |a| a[2 * i + 1])),
                                7 => step_pos(t_base[2 * i]),
                                _ => step_pos(t_base[2 * i + 1]),
                            }
                        };
                    }
                    for k in 0..4 {
                        r_buf[..2 * len].copy_from_slice(r_base);
                        s_buf[..3 * len].copy_from_slice(s_base);
                        t_buf[..2 * len].copy_from_slice(t_base);
                        if let Some(lb) = l_base {
                            l_buf[..2 * len].copy_from_slice(lb);
                        } else {
                            l_buf[..2 * len].fill(0.0);
                        }
                        match var {
                            0 => { for i in 0..len { r_buf[2 * i] += mults[k] * h_buf[i]; } }
                            1 => { for i in 0..len { r_buf[2 * i + 1] += mults[k] * h_buf[i]; } }
                            2 => { for i in 0..len { s_buf[3 * i] += mults[k] * h_buf[i]; } }
                            3 => { for i in 0..len { s_buf[3 * i + 1] += mults[k] * h_buf[i]; } }
                            4 => { for i in 0..len { s_buf[3 * i + 2] += mults[k] * h_buf[i]; } }
                            5 => { for i in 0..len { l_buf[2 * i] += mults[k] * h_buf[i]; } }
                            6 => { for i in 0..len { l_buf[2 * i + 1] += mults[k] * h_buf[i]; } }
                            7 => { for i in 0..len { t_buf[2 * i] += mults[k] * h_buf[i]; } }
                            _ => { for i in 0..len { t_buf[2 * i + 1] += mults[k] * h_buf[i]; } }
                        }
                        let l_in = if need_lapl {
                            Some(&l_buf[..2 * len])
                        } else {
                            None
                        };
                        let vl_out = if need_lapl {
                            Some(&mut vl[k][..2 * len])
                        } else {
                            None
                        };
                        func.eval_exc_vxc(
                            len,
                            &r_buf[..2 * len],
                            &s_buf[..3 * len],
                            l_in,
                            &t_buf[..2 * len],
                            None,
                            Some(&mut vr[k][..2 * len]),
                            Some(&mut vs[k][..3 * len]),
                            vl_out,
                            Some(&mut vt[k][..2 * len]),
                        );
                    }
                    for i in 0..len {
                        let h = h_buf[i];
                        jac[i][0][var] = diff4(vr[0][2 * i], vr[1][2 * i], vr[2][2 * i], vr[3][2 * i], h);
                        jac[i][1][var] = diff4(vr[0][2 * i + 1], vr[1][2 * i + 1], vr[2][2 * i + 1], vr[3][2 * i + 1], h);
                        jac[i][2][var] = diff4(vs[0][3 * i], vs[1][3 * i], vs[2][3 * i], vs[3][3 * i], h);
                        jac[i][3][var] = diff4(vs[0][3 * i + 1], vs[1][3 * i + 1], vs[2][3 * i + 1], vs[3][3 * i + 1], h);
                        jac[i][4][var] = diff4(vs[0][3 * i + 2], vs[1][3 * i + 2], vs[2][3 * i + 2], vs[3][3 * i + 2], h);
                        if need_lapl {
                            jac[i][5][var] = diff4(vl[0][2 * i], vl[1][2 * i], vl[2][2 * i], vl[3][2 * i], h);
                            jac[i][6][var] = diff4(vl[0][2 * i + 1], vl[1][2 * i + 1], vl[2][2 * i + 1], vl[3][2 * i + 1], h);
                        }
                        jac[i][7][var] = diff4(vt[0][2 * i], vt[1][2 * i], vt[2][2 * i], vt[3][2 * i], h);
                        jac[i][8][var] = diff4(vt[0][2 * i + 1], vt[1][2 * i + 1], vt[2][2 * i + 1], vt[3][2 * i + 1], h);
                    }
                }

                for i in 0..len {
                    let gi = offset + i;
                    let sym = |a: usize, b: usize| 0.5 * (jac[i][a][b] + jac[i][b][a]);
                    if let Some(ref mut v) = out.v2rho2 {
                        v[3 * gi] = jac[i][0][0];
                        v[3 * gi + 1] = sym(0, 1);
                        v[3 * gi + 2] = jac[i][1][1];
                    }
                    if let Some(ref mut v) = out.v2rhosigma {
                        v[6 * gi] = sym(0, 2);
                        v[6 * gi + 1] = sym(0, 3);
                        v[6 * gi + 2] = sym(0, 4);
                        v[6 * gi + 3] = sym(1, 2);
                        v[6 * gi + 4] = sym(1, 3);
                        v[6 * gi + 5] = sym(1, 4);
                    }
                    if let Some(ref mut v) = out.v2rholapl {
                        v[4 * gi] = sym(0, 5);
                        v[4 * gi + 1] = sym(0, 6);
                        v[4 * gi + 2] = sym(1, 5);
                        v[4 * gi + 3] = sym(1, 6);
                    }
                    if let Some(ref mut v) = out.v2rhotau {
                        v[4 * gi] = sym(0, 7);
                        v[4 * gi + 1] = sym(0, 8);
                        v[4 * gi + 2] = sym(1, 7);
                        v[4 * gi + 3] = sym(1, 8);
                    }
                    if let Some(ref mut v) = out.v2sigma2 {
                        v[6 * gi] = jac[i][2][2];
                        v[6 * gi + 1] = sym(2, 3);
                        v[6 * gi + 2] = sym(2, 4);
                        v[6 * gi + 3] = jac[i][3][3];
                        v[6 * gi + 4] = sym(3, 4);
                        v[6 * gi + 5] = jac[i][4][4];
                    }
                    if let Some(ref mut v) = out.v2sigmalapl {
                        v[6 * gi] = sym(2, 5);
                        v[6 * gi + 1] = sym(2, 6);
                        v[6 * gi + 2] = sym(3, 5);
                        v[6 * gi + 3] = sym(3, 6);
                        v[6 * gi + 4] = sym(4, 5);
                        v[6 * gi + 5] = sym(4, 6);
                    }
                    if let Some(ref mut v) = out.v2sigmatau {
                        v[6 * gi] = sym(2, 7);
                        v[6 * gi + 1] = sym(2, 8);
                        v[6 * gi + 2] = sym(3, 7);
                        v[6 * gi + 3] = sym(3, 8);
                        v[6 * gi + 4] = sym(4, 7);
                        v[6 * gi + 5] = sym(4, 8);
                    }
                    if let Some(ref mut v) = out.v2lapl2 {
                        v[3 * gi] = jac[i][5][5];
                        v[3 * gi + 1] = sym(5, 6);
                        v[3 * gi + 2] = jac[i][6][6];
                    }
                    if let Some(ref mut v) = out.v2lapltau {
                        v[4 * gi] = sym(5, 7);
                        v[4 * gi + 1] = sym(5, 8);
                        v[4 * gi + 2] = sym(6, 7);
                        v[4 * gi + 3] = sym(6, 8);
                    }
                    if let Some(ref mut v) = out.v2tau2 {
                        v[3 * gi] = jac[i][7][7];
                        v[3 * gi + 1] = sym(7, 8);
                        v[3 * gi + 2] = jac[i][8][8];
                    }
                }
            }
        }
        offset += len;
    }
}
