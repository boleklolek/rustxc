//! Third-derivative (`kxc`) evaluation helpers via central finite differences of `eval_fxc`.
//!
//! Used as the default implementation of `eval_kxc` on `LdaFunctional`,
//! `GgaFunctional`, and `MggaFunctional` so that all 712 functionals support
//! 3rd derivatives (`kxc`) with exact LibXC 7.1.2 tensor ordering.

#![allow(clippy::needless_range_loop)]

use crate::constants::MIN_DENSITY;
use crate::traits::{GgaFunctional, LdaFunctional, MggaFunctional, MggaFxcOut, MggaKxcOut};
use crate::types::Spin;

const CHUNK: usize = 64;

#[inline(always)]
fn step_pos(x: f64) -> f64 {
    if x <= 1e-10 {
        0.0
    } else {
        (5e-5 * x).max(1e-6).min(0.1 * x)
    }
}

#[inline(always)]
fn step_signed(x: f64) -> f64 {
    (5e-5 * x.abs()).max(1e-6)
}

#[inline(always)]
fn diff2(fp: f64, fm: f64, h: f64) -> f64 {
    if h == 0.0 {
        0.0
    } else {
        (fp - fm) / (2.0 * h)
    }
}

/// Default `kxc` for any `LdaFunctional`: `v3rho3` (1 per point unpol, 4 per point pol: `uuu, uud, udd, ddd`).
pub fn lda_kxc_fd<F: LdaFunctional + ?Sized>(
    func: &F,
    np: usize,
    rho: &[f64],
    v3rho3: &mut [f64],
) {
    let spin = func.spin();
    let nch = spin.channels();
    let r2_ch = spin.v2rho2_channels();
    let mut r_buf = [0.0; 2 * CHUNK];
    let mut fp = [0.0; 3 * CHUNK];
    let mut fm = [0.0; 3 * CHUNK];
    let mut h_buf = [0.0; CHUNK];

    let mut offset = 0;
    while offset < np {
        let len = (np - offset).min(CHUNK);
        let r_base = &rho[offset * nch..(offset + len) * nch];
        match spin {
            Spin::Unpolarized => {
                for i in 0..len {
                    h_buf[i] = if r_base[i] > MIN_DENSITY { step_pos(r_base[i]) } else { 0.0 };
                }
                for (sign, out) in [(1.0, &mut fp), (-1.0, &mut fm)] {
                    for i in 0..len {
                        r_buf[i] = r_base[i] + sign * h_buf[i];
                    }
                    func.eval_fxc(len, &r_buf[..len], &mut out[..len]);
                }
                for i in 0..len {
                    v3rho3[offset + i] = diff2(fp[i], fm[i], h_buf[i]);
                }
            }
            Spin::Polarized => {
                // var 0 = rho_a -> d(v2_aa, v2_ab, v2_bb)/dr_a = (uuu, uud, udd)
                // var 1 = rho_b -> d(v2_aa, v2_ab, v2_bb)/dr_b = (uud, udd, ddd)
                let mut d0 = [[0.0; 3]; CHUNK];
                let mut d1 = [[0.0; 3]; CHUNK];
                for var in 0..2 {
                    for i in 0..len {
                        let rtot = r_base[2 * i] + r_base[2 * i + 1];
                        h_buf[i] = if rtot > MIN_DENSITY { step_pos(r_base[2 * i + var]) } else { 0.0 };
                    }
                    for (sign, out) in [(1.0, &mut fp), (-1.0, &mut fm)] {
                        r_buf[..2 * len].copy_from_slice(r_base);
                        for i in 0..len {
                            r_buf[2 * i + var] += sign * h_buf[i];
                        }
                        func.eval_fxc(len, &r_buf[..2 * len], &mut out[..len * r2_ch]);
                    }
                    for i in 0..len {
                        let dst = if var == 0 { &mut d0[i] } else { &mut d1[i] };
                        for k in 0..3 {
                            dst[k] = diff2(fp[3 * i + k], fm[3 * i + k], h_buf[i]);
                        }
                    }
                }
                for i in 0..len {
                    let gi = offset + i;
                    v3rho3[4 * gi] = d0[i][0];
                    v3rho3[4 * gi + 1] = 0.5 * (d0[i][1] + d1[i][0]);
                    v3rho3[4 * gi + 2] = 0.5 * (d0[i][2] + d1[i][1]);
                    v3rho3[4 * gi + 3] = d1[i][2];
                }
            }
        }
        offset += len;
    }
}

/// Default `kxc` for any `GgaFunctional` via central differences of `eval_fxc`.
#[allow(clippy::too_many_arguments)]
pub fn gga_kxc_fd<F: GgaFunctional + ?Sized>(
    func: &F,
    np: usize,
    rho: &[f64],
    sigma: &[f64],
    mut v3rho3: Option<&mut [f64]>,
    mut v3rho2sigma: Option<&mut [f64]>,
    mut v3rhosigma2: Option<&mut [f64]>,
    mut v3sigma3: Option<&mut [f64]>,
) {
    let spin = func.spin();
    let nch = spin.channels();
    let sch = spin.sigma_channels();
    let r2_ch = spin.v2rho2_channels();
    let rs_ch = if spin == Spin::Polarized { 6 } else { 1 };

    let mut r_buf = [0.0; 2 * CHUNK];
    let mut s_buf = [0.0; 3 * CHUNK];
    let mut r2_p = [0.0; 3 * CHUNK];
    let mut r2_m = [0.0; 3 * CHUNK];
    let mut rs_p = [0.0; 6 * CHUNK];
    let mut rs_m = [0.0; 6 * CHUNK];
    let mut s2_p = [0.0; 6 * CHUNK];
    let mut s2_m = [0.0; 6 * CHUNK];
    let mut h_buf = [0.0; CHUNK];

    let mut offset = 0;
    while offset < np {
        let len = (np - offset).min(CHUNK);
        let r_base = &rho[offset * nch..(offset + len) * nch];
        let s_base = &sigma[offset * sch..(offset + len) * sch];

        match spin {
            Spin::Unpolarized => {
                // var 0 = rho -> (v3rho3, v3rho2sigma, v3rhosigma2)
                // var 1 = sigma -> (v3rho2sigma, v3rhosigma2, v3sigma3)
                let mut dr_r2 = [0.0; CHUNK];
                let mut dr_rs = [0.0; CHUNK];
                let mut dr_s2 = [0.0; CHUNK];
                let mut ds_r2 = [0.0; CHUNK];
                let mut ds_rs = [0.0; CHUNK];
                let mut ds_s2 = [0.0; CHUNK];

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
                    for (sign, or2, ors, os2) in [
                        (1.0, &mut r2_p, &mut rs_p, &mut s2_p),
                        (-1.0, &mut r2_m, &mut rs_m, &mut s2_m),
                    ] {
                        r_buf[..len].copy_from_slice(r_base);
                        s_buf[..len].copy_from_slice(s_base);
                        if var == 0 {
                            for i in 0..len { r_buf[i] += sign * h_buf[i]; }
                        } else {
                            for i in 0..len { s_buf[i] += sign * h_buf[i]; }
                        }
                        func.eval_fxc(
                            len,
                            &r_buf[..len],
                            &s_buf[..len],
                            Some(&mut or2[..len]),
                            Some(&mut ors[..len]),
                            Some(&mut os2[..len]),
                        );
                    }
                    for i in 0..len {
                        let h = h_buf[i];
                        if var == 0 {
                            dr_r2[i] = diff2(r2_p[i], r2_m[i], h);
                            dr_rs[i] = diff2(rs_p[i], rs_m[i], h);
                            dr_s2[i] = diff2(s2_p[i], s2_m[i], h);
                        } else {
                            ds_r2[i] = diff2(r2_p[i], r2_m[i], h);
                            ds_rs[i] = diff2(rs_p[i], rs_m[i], h);
                            ds_s2[i] = diff2(s2_p[i], s2_m[i], h);
                        }
                    }
                }
                for i in 0..len {
                    let gi = offset + i;
                    if let Some(ref mut v) = v3rho3 { v[gi] = dr_r2[i]; }
                    if let Some(ref mut v) = v3rho2sigma { v[gi] = 0.5 * (dr_rs[i] + ds_r2[i]); }
                    if let Some(ref mut v) = v3rhosigma2 { v[gi] = 0.5 * (dr_s2[i] + ds_rs[i]); }
                    if let Some(ref mut v) = v3sigma3 { v[gi] = ds_s2[i]; }
                }
            }
            Spin::Polarized => {
                // Differentiate v2rho2 (3), v2rhosigma (6), v2sigma2 (6) wrt 5 vars: ra, rb, saa, sab, sbb
                let mut dr2 = [[[0.0_f64; 3]; 5]; CHUNK];
                let mut ds2 = [[[0.0_f64; 6]; 5]; CHUNK];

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
                    for (sign, or2, os2) in [
                        (1.0, &mut r2_p, &mut s2_p),
                        (-1.0, &mut r2_m, &mut s2_m),
                    ] {
                        r_buf[..2 * len].copy_from_slice(r_base);
                        s_buf[..3 * len].copy_from_slice(s_base);
                        match var {
                            0 => { for i in 0..len { r_buf[2 * i] += sign * h_buf[i]; } }
                            1 => { for i in 0..len { r_buf[2 * i + 1] += sign * h_buf[i]; } }
                            2 => { for i in 0..len { s_buf[3 * i] += sign * h_buf[i]; } }
                            3 => { for i in 0..len { s_buf[3 * i + 1] += sign * h_buf[i]; } }
                            _ => { for i in 0..len { s_buf[3 * i + 2] += sign * h_buf[i]; } }
                        }
                        func.eval_fxc(
                            len,
                            &r_buf[..2 * len],
                            &s_buf[..3 * len],
                            Some(&mut or2[..len * r2_ch]),
                            None,
                            Some(&mut os2[..len * rs_ch]),
                        );
                    }
                    for i in 0..len {
                        let h = h_buf[i];
                        for k in 0..3 {
                            dr2[i][var][k] = diff2(r2_p[3 * i + k], r2_m[3 * i + k], h);
                        }
                        for k in 0..6 {
                            ds2[i][var][k] = diff2(s2_p[6 * i + k], s2_m[6 * i + k], h);
                        }
                    }
                }

                for i in 0..len {
                    let gi = offset + i;
                    if let Some(ref mut v) = v3rho3 {
                        v[4 * gi] = dr2[i][0][0];
                        v[4 * gi + 1] = 0.5 * (dr2[i][0][1] + dr2[i][1][0]);
                        v[4 * gi + 2] = 0.5 * (dr2[i][0][2] + dr2[i][1][1]);
                        v[4 * gi + 3] = dr2[i][1][2];
                    }
                    if let Some(ref mut v) = v3rho2sigma {
                        // (uu, ud, dd) x (saa, sab, sbb)
                        for rr in 0..3 {
                            for sg in 0..3 {
                                v[9 * gi + 3 * rr + sg] = dr2[i][2 + sg][rr];
                            }
                        }
                    }
                    if let Some(ref mut v) = v3rhosigma2 {
                        // (u, d) x (6 sigma2 entries)
                        for sp in 0..2 {
                            for ss in 0..6 {
                                v[12 * gi + 6 * sp + ss] = ds2[i][sp][ss];
                            }
                        }
                    }
                    if let Some(ref mut v) = v3sigma3 {
                        // 10 symmetric sigma3 entries from d(v2sigma2[6])/d(saa, sab, sbb):
                        // v2sigma2 indices: 0=(0,0), 1=(0,1), 2=(0,2), 3=(1,1), 4=(1,2), 5=(2,2)
                        let s = &ds2[i];
                        v[10 * gi] = s[2][0];                                 // 000
                        v[10 * gi + 1] = (s[2][1] + s[3][0]) * 0.5;           // 001
                        v[10 * gi + 2] = (s[2][2] + s[4][0]) * 0.5;           // 002
                        v[10 * gi + 3] = (s[2][3] + s[3][1]) * 0.5;           // 011
                        v[10 * gi + 4] = (s[2][4] + s[3][2] + s[4][1]) / 3.0; // 012
                        v[10 * gi + 5] = (s[2][5] + s[4][2]) * 0.5;           // 022
                        v[10 * gi + 6] = s[3][3];                             // 111
                        v[10 * gi + 7] = (s[3][4] + s[4][3]) * 0.5;           // 112
                        v[10 * gi + 8] = (s[3][5] + s[4][4]) * 0.5;           // 122
                        v[10 * gi + 9] = s[4][5];                             // 222
                    }
                }
            }
        }
        offset += len;
    }
}

/// Default `kxc` for any `MggaFunctional` via central differences of `eval_fxc`.
pub fn mgga_kxc_fd<F: MggaFunctional + ?Sized>(
    func: &F,
    np: usize,
    rho: &[f64],
    sigma: &[f64],
    lapl: Option<&[f64]>,
    tau: &[f64],
    mut out: MggaKxcOut<'_>,
) {
    let spin = func.spin();
    let nch = spin.channels();
    let sch = spin.sigma_channels();
    let c3 = spin.v2rho2_channels();
    let c4 = if spin == Spin::Polarized { 4 } else { 1 };
    let c6 = if spin == Spin::Polarized { 6 } else { 1 };
    let need_lapl = lapl.is_some()
        || out.v3rho2lapl.is_some()
        || out.v3rhosigmalapl.is_some()
        || out.v3rholapl2.is_some()
        || out.v3rholapltau.is_some()
        || out.v3sigma2lapl.is_some()
        || out.v3sigmalapl2.is_some()
        || out.v3sigmalapltau.is_some()
        || out.v3lapl3.is_some()
        || out.v3lapl2tau.is_some()
        || out.v3lapltau2.is_some();

    let mut r_buf = [0.0; 2 * CHUNK];
    let mut s_buf = [0.0; 3 * CHUNK];
    let mut l_buf = [0.0; 2 * CHUNK];
    let mut t_buf = [0.0; 2 * CHUNK];
    let mut h_buf = [0.0; CHUNK];

    // Heap-backed buffers for +h and -h fxc evaluations (avoids ~170 KB stack frames
    // on constrained worker threads, e.g. musl 128 KB stacks or nested lxc calls)
    let mut b_p = (
        vec![0.0; 3 * CHUNK], vec![0.0; 6 * CHUNK], vec![0.0; 4 * CHUNK], vec![0.0; 4 * CHUNK], vec![0.0; 6 * CHUNK],
        vec![0.0; 6 * CHUNK], vec![0.0; 6 * CHUNK], vec![0.0; 3 * CHUNK], vec![0.0; 4 * CHUNK], vec![0.0; 3 * CHUNK],
    );
    let mut b_m = (
        vec![0.0; 3 * CHUNK], vec![0.0; 6 * CHUNK], vec![0.0; 4 * CHUNK], vec![0.0; 4 * CHUNK], vec![0.0; 6 * CHUNK],
        vec![0.0; 6 * CHUNK], vec![0.0; 6 * CHUNK], vec![0.0; 3 * CHUNK], vec![0.0; 4 * CHUNK], vec![0.0; 3 * CHUNK],
    );

    // Derivatives of the fxc blocks wrt each variable (allocated once per call)
    let mut dr2 = vec![[[0.0_f64; 3]; 9]; CHUNK];
    let mut drs = vec![[[0.0_f64; 6]; 9]; CHUNK];
    let mut drl = vec![[[0.0_f64; 4]; 9]; CHUNK];
    let mut ds2 = vec![[[0.0_f64; 6]; 9]; CHUNK];
    let mut dsl_t = vec![[[0.0_f64; 6]; 2]; CHUNK];
    let mut dl2 = vec![[[0.0_f64; 3]; 9]; CHUNK];
    let mut dt2 = vec![[[0.0_f64; 3]; 9]; CHUNK];

    let mut offset = 0;
    while offset < np {
        let len = (np - offset).min(CHUNK);
        let r_base = &rho[offset * nch..(offset + len) * nch];
        let s_base = &sigma[offset * sch..(offset + len) * sch];
        let t_base = &tau[offset * nch..(offset + len) * nch];
        let l_base = lapl.map(|a| &a[offset * nch..(offset + len) * nch]);

        let nvars = if spin == Spin::Polarized { 9 } else { 4 };

        for var in 0..nvars {
            let is_lapl_var = match spin {
                Spin::Unpolarized => var == 2,
                Spin::Polarized => var == 5 || var == 6,
            };
            if is_lapl_var && !need_lapl {
                continue;
            }
            for i in 0..len {
                let active = match spin {
                    Spin::Unpolarized => r_base[i] > MIN_DENSITY,
                    Spin::Polarized => r_base[2 * i] + r_base[2 * i + 1] > MIN_DENSITY,
                };
                h_buf[i] = if !active {
                    0.0
                } else {
                    match (spin, var) {
                        (Spin::Unpolarized, 0) => step_pos(r_base[i]),
                        (Spin::Unpolarized, 1) => step_pos(s_base[i]),
                        (Spin::Unpolarized, 2) => step_signed(l_base.map_or(0.0, |a| a[i])),
                        (Spin::Unpolarized, _) => step_pos(t_base[i]),
                        (Spin::Polarized, 0) => step_pos(r_base[2 * i]),
                        (Spin::Polarized, 1) => step_pos(r_base[2 * i + 1]),
                        (Spin::Polarized, 2) => step_pos(s_base[3 * i]),
                        (Spin::Polarized, 3) => step_signed(s_base[3 * i + 1]),
                        (Spin::Polarized, 4) => step_pos(s_base[3 * i + 2]),
                        (Spin::Polarized, 5) => step_signed(l_base.map_or(0.0, |a| a[2 * i])),
                        (Spin::Polarized, 6) => step_signed(l_base.map_or(0.0, |a| a[2 * i + 1])),
                        (Spin::Polarized, 7) => step_pos(t_base[2 * i]),
                        (Spin::Polarized, _) => step_pos(t_base[2 * i + 1]),
                    }
                };
            }

            for (sign, b) in [(1.0, &mut b_p), (-1.0, &mut b_m)] {
                r_buf[..len * nch].copy_from_slice(r_base);
                s_buf[..len * sch].copy_from_slice(s_base);
                t_buf[..len * nch].copy_from_slice(t_base);
                if let Some(lb) = l_base {
                    l_buf[..len * nch].copy_from_slice(lb);
                } else {
                    l_buf[..len * nch].fill(0.0);
                }
                match (spin, var) {
                    (Spin::Unpolarized, 0) => { for i in 0..len { r_buf[i] += sign * h_buf[i]; } }
                    (Spin::Unpolarized, 1) => { for i in 0..len { s_buf[i] += sign * h_buf[i]; } }
                    (Spin::Unpolarized, 2) => { for i in 0..len { l_buf[i] += sign * h_buf[i]; } }
                    (Spin::Unpolarized, _) => { for i in 0..len { t_buf[i] += sign * h_buf[i]; } }
                    (Spin::Polarized, 0) => { for i in 0..len { r_buf[2 * i] += sign * h_buf[i]; } }
                    (Spin::Polarized, 1) => { for i in 0..len { r_buf[2 * i + 1] += sign * h_buf[i]; } }
                    (Spin::Polarized, 2) => { for i in 0..len { s_buf[3 * i] += sign * h_buf[i]; } }
                    (Spin::Polarized, 3) => { for i in 0..len { s_buf[3 * i + 1] += sign * h_buf[i]; } }
                    (Spin::Polarized, 4) => { for i in 0..len { s_buf[3 * i + 2] += sign * h_buf[i]; } }
                    (Spin::Polarized, 5) => { for i in 0..len { l_buf[2 * i] += sign * h_buf[i]; } }
                    (Spin::Polarized, 6) => { for i in 0..len { l_buf[2 * i + 1] += sign * h_buf[i]; } }
                    (Spin::Polarized, 7) => { for i in 0..len { t_buf[2 * i] += sign * h_buf[i]; } }
                    (Spin::Polarized, _) => { for i in 0..len { t_buf[2 * i + 1] += sign * h_buf[i]; } }
                }
                let l_in = if need_lapl { Some(&l_buf[..len * nch]) } else { None };
                func.eval_fxc(
                    len,
                    &r_buf[..len * nch],
                    &s_buf[..len * sch],
                    l_in,
                    &t_buf[..len * nch],
                    MggaFxcOut {
                        v2rho2: Some(&mut b.0[..len * c3]),
                        v2rhosigma: Some(&mut b.1[..len * c6]),
                        v2rholapl: if need_lapl { Some(&mut b.2[..len * c4]) } else { None },
                        v2rhotau: Some(&mut b.3[..len * c4]),
                        v2sigma2: Some(&mut b.4[..len * c6]),
                        v2sigmalapl: if need_lapl { Some(&mut b.5[..len * c6]) } else { None },
                        v2sigmatau: Some(&mut b.6[..len * c6]),
                        v2lapl2: if need_lapl { Some(&mut b.7[..len * c3]) } else { None },
                        v2lapltau: if need_lapl { Some(&mut b.8[..len * c4]) } else { None },
                        v2tau2: Some(&mut b.9[..len * c3]),
                    },
                );
            }

            for i in 0..len {
                let h = h_buf[i];
                for k in 0..c3 {
                    dr2[i][var][k] = diff2(b_p.0[c3 * i + k], b_m.0[c3 * i + k], h);
                    if need_lapl {
                        dl2[i][var][k] = diff2(b_p.7[c3 * i + k], b_m.7[c3 * i + k], h);
                    }
                    dt2[i][var][k] = diff2(b_p.9[c3 * i + k], b_m.9[c3 * i + k], h);
                }
                for k in 0..c6 {
                    drs[i][var][k] = diff2(b_p.1[c6 * i + k], b_m.1[c6 * i + k], h);
                    ds2[i][var][k] = diff2(b_p.4[c6 * i + k], b_m.4[c6 * i + k], h);
                    if need_lapl {
                        match (spin, var) {
                            (Spin::Unpolarized, 3) => {
                                dsl_t[i][0][k] = diff2(b_p.5[c6 * i + k], b_m.5[c6 * i + k], h);
                            }
                            (Spin::Polarized, 7) => {
                                dsl_t[i][0][k] = diff2(b_p.5[c6 * i + k], b_m.5[c6 * i + k], h);
                            }
                            (Spin::Polarized, 8) => {
                                dsl_t[i][1][k] = diff2(b_p.5[c6 * i + k], b_m.5[c6 * i + k], h);
                            }
                            _ => {}
                        }
                    }
                }
                for k in 0..c4 {
                    if need_lapl {
                        drl[i][var][k] = diff2(b_p.2[c4 * i + k], b_m.2[c4 * i + k], h);
                    }
                }
            }
        }

        match spin {
            Spin::Unpolarized => {
                for i in 0..len {
                    let gi = offset + i;
                    if let Some(ref mut v) = out.v3rho3 { v[gi] = dr2[i][0][0]; }
                    if let Some(ref mut v) = out.v3rho2sigma { v[gi] = dr2[i][1][0]; }
                    if let Some(ref mut v) = out.v3rho2lapl { v[gi] = dr2[i][2][0]; }
                    if let Some(ref mut v) = out.v3rho2tau { v[gi] = dr2[i][3][0]; }
                    if let Some(ref mut v) = out.v3rhosigma2 { v[gi] = ds2[i][0][0]; }
                    if let Some(ref mut v) = out.v3rhosigmalapl { v[gi] = drs[i][2][0]; }
                    if let Some(ref mut v) = out.v3rhosigmatau { v[gi] = drs[i][3][0]; }
                    if let Some(ref mut v) = out.v3rholapl2 { v[gi] = dl2[i][0][0]; }
                    if let Some(ref mut v) = out.v3rholapltau { v[gi] = drl[i][3][0]; }
                    if let Some(ref mut v) = out.v3rhotau2 { v[gi] = dt2[i][0][0]; }
                    if let Some(ref mut v) = out.v3sigma3 { v[gi] = ds2[i][1][0]; }
                    if let Some(ref mut v) = out.v3sigma2lapl { v[gi] = ds2[i][2][0]; }
                    if let Some(ref mut v) = out.v3sigma2tau { v[gi] = ds2[i][3][0]; }
                    if let Some(ref mut v) = out.v3sigmalapl2 { v[gi] = dl2[i][1][0]; }
                    if let Some(ref mut v) = out.v3sigmalapltau { v[gi] = dsl_t[i][0][0]; }
                    if let Some(ref mut v) = out.v3sigmatau2 { v[gi] = dt2[i][1][0]; }
                    if let Some(ref mut v) = out.v3lapl3 { v[gi] = dl2[i][2][0]; }
                    if let Some(ref mut v) = out.v3lapl2tau { v[gi] = dl2[i][3][0]; }
                    if let Some(ref mut v) = out.v3lapltau2 { v[gi] = dt2[i][2][0]; }
                    if let Some(ref mut v) = out.v3tau3 { v[gi] = dt2[i][3][0]; }
                }
            }
            Spin::Polarized => {
                for i in 0..len {
                    let gi = offset + i;
                    if let Some(ref mut v) = out.v3rho3 {
                        v[4 * gi] = dr2[i][0][0];
                        v[4 * gi + 1] = 0.5 * (dr2[i][0][1] + dr2[i][1][0]);
                        v[4 * gi + 2] = 0.5 * (dr2[i][0][2] + dr2[i][1][1]);
                        v[4 * gi + 3] = dr2[i][1][2];
                    }
                    if let Some(ref mut v) = out.v3rho2sigma {
                        for rr in 0..3 { for sg in 0..3 { v[9 * gi + 3 * rr + sg] = dr2[i][2 + sg][rr]; } }
                    }
                    if let Some(ref mut v) = out.v3rho2lapl {
                        for rr in 0..3 { for lp in 0..2 { v[6 * gi + 2 * rr + lp] = dr2[i][5 + lp][rr]; } }
                    }
                    if let Some(ref mut v) = out.v3rho2tau {
                        for rr in 0..3 { for tp in 0..2 { v[6 * gi + 2 * rr + tp] = dr2[i][7 + tp][rr]; } }
                    }
                    if let Some(ref mut v) = out.v3rhosigma2 {
                        for sp in 0..2 { for ss in 0..6 { v[12 * gi + 6 * sp + ss] = ds2[i][sp][ss]; } }
                    }
                    if let Some(ref mut v) = out.v3rhosigmalapl {
                        for rs in 0..6 { for lp in 0..2 { v[12 * gi + 2 * rs + lp] = drs[i][5 + lp][rs]; } }
                    }
                    if let Some(ref mut v) = out.v3rhosigmatau {
                        for rs in 0..6 { for tp in 0..2 { v[12 * gi + 2 * rs + tp] = drs[i][7 + tp][rs]; } }
                    }
                    if let Some(ref mut v) = out.v3rholapl2 {
                        for sp in 0..2 { for ll in 0..3 { v[6 * gi + 3 * sp + ll] = dl2[i][sp][ll]; } }
                    }
                    if let Some(ref mut v) = out.v3rholapltau {
                        for rl in 0..4 { for tp in 0..2 { v[8 * gi + 2 * rl + tp] = drl[i][7 + tp][rl]; } }
                    }
                    if let Some(ref mut v) = out.v3rhotau2 {
                        for sp in 0..2 { for tt in 0..3 { v[6 * gi + 3 * sp + tt] = dt2[i][sp][tt]; } }
                    }
                    if let Some(ref mut v) = out.v3sigma3 {
                        let s = &ds2[i];
                        v[10 * gi] = s[2][0];
                        v[10 * gi + 1] = (s[2][1] + s[3][0]) * 0.5;
                        v[10 * gi + 2] = (s[2][2] + s[4][0]) * 0.5;
                        v[10 * gi + 3] = (s[2][3] + s[3][1]) * 0.5;
                        v[10 * gi + 4] = (s[2][4] + s[3][2] + s[4][1]) / 3.0;
                        v[10 * gi + 5] = (s[2][5] + s[4][2]) * 0.5;
                        v[10 * gi + 6] = s[3][3];
                        v[10 * gi + 7] = (s[3][4] + s[4][3]) * 0.5;
                        v[10 * gi + 8] = (s[3][5] + s[4][4]) * 0.5;
                        v[10 * gi + 9] = s[4][5];
                    }
                    if let Some(ref mut v) = out.v3sigma2lapl {
                        for ss in 0..6 { for lp in 0..2 { v[12 * gi + 2 * ss + lp] = ds2[i][5 + lp][ss]; } }
                    }
                    if let Some(ref mut v) = out.v3sigma2tau {
                        for ss in 0..6 { for tp in 0..2 { v[12 * gi + 2 * ss + tp] = ds2[i][7 + tp][ss]; } }
                    }
                    if let Some(ref mut v) = out.v3sigmalapl2 {
                        for sg in 0..3 { for ll in 0..3 { v[9 * gi + 3 * sg + ll] = dl2[i][2 + sg][ll]; } }
                    }
                    if let Some(ref mut v) = out.v3sigmalapltau {
                        for sl in 0..6 { for tp in 0..2 { v[12 * gi + 2 * sl + tp] = dsl_t[i][tp][sl]; } }
                    }
                    if let Some(ref mut v) = out.v3sigmatau2 {
                        for sg in 0..3 { for tt in 0..3 { v[9 * gi + 3 * sg + tt] = dt2[i][2 + sg][tt]; } }
                    }
                    if let Some(ref mut v) = out.v3lapl3 {
                        v[4 * gi] = dl2[i][5][0];
                        v[4 * gi + 1] = 0.5 * (dl2[i][5][1] + dl2[i][6][0]);
                        v[4 * gi + 2] = 0.5 * (dl2[i][5][2] + dl2[i][6][1]);
                        v[4 * gi + 3] = dl2[i][6][2];
                    }
                    if let Some(ref mut v) = out.v3lapl2tau {
                        for ll in 0..3 { for tp in 0..2 { v[6 * gi + 2 * ll + tp] = dl2[i][7 + tp][ll]; } }
                    }
                    if let Some(ref mut v) = out.v3lapltau2 {
                        for lp in 0..2 { for tt in 0..3 { v[6 * gi + 3 * lp + tt] = dt2[i][5 + lp][tt]; } }
                    }
                    if let Some(ref mut v) = out.v3tau3 {
                        v[4 * gi] = dt2[i][7][0];
                        v[4 * gi + 1] = 0.5 * (dt2[i][7][1] + dt2[i][8][0]);
                        v[4 * gi + 2] = 0.5 * (dt2[i][7][2] + dt2[i][8][1]);
                        v[4 * gi + 3] = dt2[i][8][2];
                    }
                }
            }
        }
        offset += len;
    }
}
