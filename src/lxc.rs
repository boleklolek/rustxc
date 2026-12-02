//! Universal 4th-order functional derivatives (`lxc`) for all 712 functionals.
//!
//! Uses central finite differences of `eval_kxc` (and direct 2nd-order central
//! differences of `eval_fxc` for LDA) with stack-allocated L1-resident chunk
//! buffers and exact LibXC polarized tensor ordering.

use crate::constants::MIN_DENSITY;
use crate::traits::{GgaFunctional, LdaFunctional, MggaFunctional, MggaKxcOut, MggaLxcOut};
use crate::types::Spin;

const CHUNK: usize = 32;
const H_REL: f64 = 5e-4;
const H_FLOOR: f64 = 1e-4;

#[inline]
fn step_pos(x: f64) -> f64 {
    let h = (H_REL * x.abs()).max(H_FLOOR);
    if x > 0.0 && h >= 0.4 * x {
        0.25 * x
    } else {
        h
    }
}

#[inline]
fn step_signed(x: f64) -> f64 {
    (H_REL * x.abs()).max(H_FLOOR)
}

#[inline]
fn diff2(fp: f64, fm: f64, h: f64) -> f64 {
    if h == 0.0 {
        0.0
    } else {
        (fp - fm) / (2.0 * h)
    }
}

/// Universal LDA 4th derivative (`v4rho4`: 1 ch unpol, 5 ch pol).
///
/// Polarized LibXC ordering: `[aaaa, aaab, aabb, abbb, bbbb]`.
pub fn lda_lxc_fd<F: LdaFunctional + ?Sized>(
    func: &F,
    np: usize,
    rho: &[f64],
    v4rho4: &mut [f64],
) {
    let spin = func.spin();
    let nch = spin.channels();
    let c4 = if spin == Spin::Polarized { 4 } else { 1 };

    let mut r_buf = [0.0_f64; 2 * CHUNK];
    let mut h_buf = [0.0_f64; CHUNK];
    let mut kp = [0.0_f64; 4 * CHUNK];
    let mut km = [0.0_f64; 4 * CHUNK];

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
                for (sign, k_out) in [(1.0, &mut kp), (-1.0, &mut km)] {
                    for i in 0..len {
                        r_buf[i] = r_base[i] + sign * h_buf[i];
                    }
                    func.eval_kxc(len, &r_buf[..len], &mut k_out[..len]);
                }
                for i in 0..len {
                    v4rho4[offset + i] = diff2(kp[i], km[i], h_buf[i]);
                }
            }
            Spin::Polarized => {
                // var 0 = rho_a, var 1 = rho_b; kxc has 4 channels [aaa, aab, abb, bbb]
                let mut dk = [[[0.0_f64; 4]; 2]; CHUNK];
                for var in 0..2 {
                    for i in 0..len {
                        let active = r_base[2 * i] + r_base[2 * i + 1] > MIN_DENSITY;
                        h_buf[i] = if active {
                            step_pos(r_base[2 * i + var])
                        } else {
                            0.0
                        };
                    }
                    for (sign, k_out) in [(1.0, &mut kp), (-1.0, &mut km)] {
                        r_buf[..2 * len].copy_from_slice(r_base);
                        for i in 0..len {
                            r_buf[2 * i + var] += sign * h_buf[i];
                        }
                        func.eval_kxc(len, &r_buf[..2 * len], &mut k_out[..4 * len]);
                    }
                    for i in 0..len {
                        for k in 0..c4 {
                            dk[i][var][k] = diff2(kp[4 * i + k], km[4 * i + k], h_buf[i]);
                        }
                    }
                }
                for (i, dki) in dk.iter().enumerate().take(len) {
                    let gi = offset + i;
                    v4rho4[5 * gi] = dki[0][0];
                    v4rho4[5 * gi + 1] = 0.5 * (dki[0][1] + dki[1][0]);
                    v4rho4[5 * gi + 2] = 0.5 * (dki[0][2] + dki[1][1]);
                    v4rho4[5 * gi + 3] = 0.5 * (dki[0][3] + dki[1][2]);
                    v4rho4[5 * gi + 4] = dki[1][3];
                }
            }
        }
        offset += len;
    }
}

/// Universal GGA 4th derivatives.
///
/// Polarized LibXC channel counts:
/// - `v4rho4`: 5
/// - `v4rho3sigma`: 12 (4 rho3 × 3 sigma)
/// - `v4rho2sigma2`: 18 (3 rho2 × 6 sigma2)
/// - `v4rhosigma3`: 20 (2 rho × 10 sigma3)
/// - `v4sigma4`: 15
#[allow(clippy::too_many_arguments)]
pub fn gga_lxc_fd<F: GgaFunctional + ?Sized>(
    func: &F,
    np: usize,
    rho: &[f64],
    sigma: &[f64],
    mut v4rho4: Option<&mut [f64]>,
    mut v4rho3sigma: Option<&mut [f64]>,
    mut v4rho2sigma2: Option<&mut [f64]>,
    mut v4rhosigma3: Option<&mut [f64]>,
    mut v4sigma4: Option<&mut [f64]>,
) {
    let spin = func.spin();
    let nch = spin.channels();
    let sch = spin.sigma_channels();
    let nvars = if spin == Spin::Polarized { 5 } else { 2 };
    let c_r3 = if spin == Spin::Polarized { 4 } else { 1 };
    let c_r2s = if spin == Spin::Polarized { 9 } else { 1 };
    let c_rs2 = if spin == Spin::Polarized { 12 } else { 1 };
    let c_s3 = if spin == Spin::Polarized { 10 } else { 1 };

    let mut r_buf = [0.0_f64; 2 * CHUNK];
    let mut s_buf = [0.0_f64; 3 * CHUNK];
    let mut h_buf = [0.0_f64; CHUNK];

    let mut kp_r3 = [0.0_f64; 4 * CHUNK];
    let mut km_r3 = [0.0_f64; 4 * CHUNK];
    let mut kp_r2s = [0.0_f64; 9 * CHUNK];
    let mut km_r2s = [0.0_f64; 9 * CHUNK];
    let mut kp_rs2 = [0.0_f64; 12 * CHUNK];
    let mut km_rs2 = [0.0_f64; 12 * CHUNK];
    let mut kp_s3 = [0.0_f64; 10 * CHUNK];
    let mut km_s3 = [0.0_f64; 10 * CHUNK];

    let mut offset = 0;
    while offset < np {
        let len = (np - offset).min(CHUNK);
        let r_base = &rho[offset * nch..(offset + len) * nch];
        let s_base = &sigma[offset * sch..(offset + len) * sch];

        let mut dr3 = [[[0.0_f64; 4]; 5]; CHUNK];
        let mut drs2 = [[[0.0_f64; 12]; 5]; CHUNK];
        let mut ds3 = [[[0.0_f64; 10]; 5]; CHUNK];

        for var in 0..nvars {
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
                        (Spin::Unpolarized, _) => step_pos(s_base[i]),
                        (Spin::Polarized, 0) => step_pos(r_base[2 * i]),
                        (Spin::Polarized, 1) => step_pos(r_base[2 * i + 1]),
                        (Spin::Polarized, 2) => step_pos(s_base[3 * i]),
                        (Spin::Polarized, 3) => step_signed(s_base[3 * i + 1]),
                        (Spin::Polarized, _) => step_pos(s_base[3 * i + 2]),
                    }
                };
            }

            for (sign, b_r3, b_r2s, b_rs2, b_s3) in [
                (1.0, &mut kp_r3, &mut kp_r2s, &mut kp_rs2, &mut kp_s3),
                (-1.0, &mut km_r3, &mut km_r2s, &mut km_rs2, &mut km_s3),
            ] {
                r_buf[..len * nch].copy_from_slice(r_base);
                s_buf[..len * sch].copy_from_slice(s_base);
                match (spin, var) {
                    (Spin::Unpolarized, 0) => {
                        for i in 0..len {
                            r_buf[i] += sign * h_buf[i];
                        }
                    }
                    (Spin::Unpolarized, _) => {
                        for i in 0..len {
                            s_buf[i] += sign * h_buf[i];
                        }
                    }
                    (Spin::Polarized, 0) => {
                        for i in 0..len {
                            r_buf[2 * i] += sign * h_buf[i];
                        }
                    }
                    (Spin::Polarized, 1) => {
                        for i in 0..len {
                            r_buf[2 * i + 1] += sign * h_buf[i];
                        }
                    }
                    (Spin::Polarized, 2) => {
                        for i in 0..len {
                            s_buf[3 * i] += sign * h_buf[i];
                        }
                    }
                    (Spin::Polarized, 3) => {
                        for i in 0..len {
                            s_buf[3 * i + 1] += sign * h_buf[i];
                        }
                    }
                    (Spin::Polarized, _) => {
                        for i in 0..len {
                            s_buf[3 * i + 2] += sign * h_buf[i];
                        }
                    }
                }
                func.eval_kxc(
                    len,
                    &r_buf[..len * nch],
                    &s_buf[..len * sch],
                    Some(&mut b_r3[..len * c_r3]),
                    Some(&mut b_r2s[..len * c_r2s]),
                    Some(&mut b_rs2[..len * c_rs2]),
                    Some(&mut b_s3[..len * c_s3]),
                );
            }

            for i in 0..len {
                let h = h_buf[i];
                for k in 0..c_r3 {
                    dr3[i][var][k] = diff2(kp_r3[c_r3 * i + k], km_r3[c_r3 * i + k], h);
                }
                for k in 0..c_rs2 {
                    drs2[i][var][k] = diff2(kp_rs2[c_rs2 * i + k], km_rs2[c_rs2 * i + k], h);
                }
                for k in 0..c_s3 {
                    ds3[i][var][k] = diff2(kp_s3[c_s3 * i + k], km_s3[c_s3 * i + k], h);
                }
            }
        }

        match spin {
            Spin::Unpolarized => {
                for i in 0..len {
                    let gi = offset + i;
                    if let Some(ref mut v) = v4rho4 { v[gi] = dr3[i][0][0]; }
                    if let Some(ref mut v) = v4rho3sigma { v[gi] = dr3[i][1][0]; }
                    if let Some(ref mut v) = v4rho2sigma2 { v[gi] = drs2[i][0][0]; }
                    if let Some(ref mut v) = v4rhosigma3 { v[gi] = ds3[i][0][0]; }
                    if let Some(ref mut v) = v4sigma4 { v[gi] = ds3[i][1][0]; }
                }
            }
            Spin::Polarized => {
                // Polarized sigma4 indices (15 symmetric 4-tuples from 3 sigma components {0,1,2}):
                // (0,0,0,0), (0,0,0,1), (0,0,0,2), (0,0,1,1), (0,0,1,2), (0,0,2,2),
                // (0,1,1,1), (0,1,1,2), (0,1,2,2), (0,2,2,2),
                // (1,1,1,1), (1,1,1,2), (1,1,2,2), (1,2,2,2), (2,2,2,2)
                // Maps to (var_offset 2+sg, s3_idx):
                // s3 ordering: 0:(0,0,0) 1:(0,0,1) 2:(0,0,2) 3:(0,1,1) 4:(0,1,2)
                //              5:(0,2,2) 6:(1,1,1) 7:(1,1,2) 8:(1,2,2) 9:(2,2,2)
                for i in 0..len {
                    let gi = offset + i;
                    if let Some(ref mut v) = v4rho4 {
                        v[5 * gi] = dr3[i][0][0];
                        v[5 * gi + 1] = 0.5 * (dr3[i][0][1] + dr3[i][1][0]);
                        v[5 * gi + 2] = 0.5 * (dr3[i][0][2] + dr3[i][1][1]);
                        v[5 * gi + 3] = 0.5 * (dr3[i][0][3] + dr3[i][1][2]);
                        v[5 * gi + 4] = dr3[i][1][3];
                    }
                    if let Some(ref mut v) = v4rho3sigma {
                        for r3 in 0..4 {
                            for sg in 0..3 {
                                v[12 * gi + 3 * r3 + sg] = dr3[i][2 + sg][r3];
                            }
                        }
                    }
                    if let Some(ref mut v) = v4rho2sigma2 {
                        // rr in {aa(0), ab(1), bb(2)}, ss in 0..6
                        for ss in 0..6 {
                            v[18 * gi + ss] = drs2[i][0][ss];
                            v[18 * gi + 6 + ss] = 0.5 * (drs2[i][0][6 + ss] + drs2[i][1][ss]);
                            v[18 * gi + 12 + ss] = drs2[i][1][6 + ss];
                        }
                    }
                    if let Some(ref mut v) = v4rhosigma3 {
                        for sp in 0..2 {
                            for s3 in 0..10 {
                                v[20 * gi + 10 * sp + s3] = ds3[i][sp][s3];
                            }
                        }
                    }
                    if let Some(ref mut v) = v4sigma4 {
                        let s = &ds3[i];
                        v[15 * gi] = s[2][0];
                        v[15 * gi + 1] = 0.5 * (s[2][1] + s[3][0]);
                        v[15 * gi + 2] = 0.5 * (s[2][2] + s[4][0]);
                        v[15 * gi + 3] = 0.5 * (s[2][3] + s[3][1]);
                        v[15 * gi + 4] = (s[2][4] + s[3][2] + s[4][1]) / 3.0;
                        v[15 * gi + 5] = 0.5 * (s[2][5] + s[4][2]);
                        v[15 * gi + 6] = 0.5 * (s[2][6] + s[3][3]);
                        v[15 * gi + 7] = (s[2][7] + s[3][4] + s[4][3]) / 3.0;
                        v[15 * gi + 8] = (s[2][8] + s[3][5] + s[4][4]) / 3.0;
                        v[15 * gi + 9] = 0.5 * (s[2][9] + s[4][5]);
                        v[15 * gi + 10] = s[3][6];
                        v[15 * gi + 11] = 0.5 * (s[3][7] + s[4][6]);
                        v[15 * gi + 12] = 0.5 * (s[3][8] + s[4][7]);
                        v[15 * gi + 13] = 0.5 * (s[3][9] + s[4][8]);
                        v[15 * gi + 14] = s[4][9];
                    }
                }
            }
        }
        offset += len;
    }
}

/// Universal MGGA 4th derivatives (all 35 LibXC tensors).
///
/// Computes central differences of `eval_kxc` point-by-chunk using heap-backed
/// workspace (only allocated when `eval_lxc` is actually called, avoiding large
/// stack frames for 35 polarized tensors).
pub fn mgga_lxc_fd<F: MggaFunctional + ?Sized>(
    func: &F,
    np: usize,
    rho: &[f64],
    sigma: &[f64],
    lapl: Option<&[f64]>,
    tau: &[f64],
    mut out: MggaLxcOut<'_>,
) {
    let spin = func.spin();
    let pol = spin == Spin::Polarized;
    let nch = spin.channels();
    let sch = spin.sigma_channels();
    let nvars = if pol { 9 } else { 4 };
    let need_lapl = lapl.is_some()
        || out.v4rho3lapl.is_some()
        || out.v4rho2sigmalapl.is_some()
        || out.v4rho2lapl2.is_some()
        || out.v4rho2lapltau.is_some()
        || out.v4rhosigma2lapl.is_some()
        || out.v4rhosigmalapl2.is_some()
        || out.v4rhosigmalapltau.is_some()
        || out.v4rholapl3.is_some()
        || out.v4rholapl2tau.is_some()
        || out.v4rholapltau2.is_some()
        || out.v4sigma3lapl.is_some()
        || out.v4sigma2lapl2.is_some()
        || out.v4sigma2lapltau.is_some()
        || out.v4sigmalapl3.is_some()
        || out.v4sigmalapl2tau.is_some()
        || out.v4sigmalapltau2.is_some()
        || out.v4lapl4.is_some()
        || out.v4lapl3tau.is_some()
        || out.v4lapl2tau2.is_some()
        || out.v4lapltau3.is_some();

    let (c4, c6, c8, c9, c10, c12) = if pol {
        (4, 6, 8, 9, 10, 12)
    } else {
        (1, 1, 1, 1, 1, 1)
    };

    let mut r_buf = vec![0.0_f64; nch * CHUNK];
    let mut s_buf = vec![0.0_f64; sch * CHUNK];
    let mut l_buf = vec![0.0_f64; nch * CHUNK];
    let mut t_buf = vec![0.0_f64; nch * CHUNK];
    let mut h_buf = [0.0_f64; CHUNK];

    // Helper struct for the 20 kxc blocks
    struct KxcBuf {
        r3: Vec<f64>, r2s: Vec<f64>, r2l: Vec<f64>, r2t: Vec<f64>,
        rs2: Vec<f64>, rsl: Vec<f64>, rst: Vec<f64>, rl2: Vec<f64>, rlt: Vec<f64>, rt2: Vec<f64>,
        s3: Vec<f64>, s2l: Vec<f64>, s2t: Vec<f64>, sl2: Vec<f64>, slt: Vec<f64>, st2: Vec<f64>,
        l3: Vec<f64>, l2t: Vec<f64>, lt2: Vec<f64>, t3: Vec<f64>,
    }
    let mk = || KxcBuf {
        r3: vec![0.0; c4 * CHUNK], r2s: vec![0.0; c9 * CHUNK], r2l: vec![0.0; c6 * CHUNK], r2t: vec![0.0; c6 * CHUNK],
        rs2: vec![0.0; c12 * CHUNK], rsl: vec![0.0; c12 * CHUNK], rst: vec![0.0; c12 * CHUNK],
        rl2: vec![0.0; c6 * CHUNK], rlt: vec![0.0; c8 * CHUNK], rt2: vec![0.0; c6 * CHUNK],
        s3: vec![0.0; c10 * CHUNK], s2l: vec![0.0; c12 * CHUNK], s2t: vec![0.0; c12 * CHUNK],
        sl2: vec![0.0; c9 * CHUNK], slt: vec![0.0; c12 * CHUNK], st2: vec![0.0; c9 * CHUNK],
        l3: vec![0.0; c4 * CHUNK], l2t: vec![0.0; c6 * CHUNK], lt2: vec![0.0; c6 * CHUNK], t3: vec![0.0; c4 * CHUNK],
    };
    let mut kp = mk();
    let mut km = mk();

    // Per-variable derivatives of the key kxc blocks for the current chunk
    let mut d_r3 = vec![[[0.0_f64; 4]; 9]; CHUNK];
    let mut d_rs2 = vec![[[0.0_f64; 12]; 9]; CHUNK];
    let mut d_rsl = vec![[[0.0_f64; 12]; 9]; CHUNK];
    let mut d_rst = vec![[[0.0_f64; 12]; 9]; CHUNK];
    let mut d_rl2 = vec![[[0.0_f64; 6]; 9]; CHUNK];
    let mut d_rlt = vec![[[0.0_f64; 8]; 9]; CHUNK];
    let mut d_rt2 = vec![[[0.0_f64; 6]; 9]; CHUNK];
    let mut d_s3 = vec![[[0.0_f64; 10]; 9]; CHUNK];
    let mut d_s2l = vec![[[0.0_f64; 12]; 9]; CHUNK];
    let mut d_s2t = vec![[[0.0_f64; 12]; 9]; CHUNK];
    let mut d_sl2 = vec![[[0.0_f64; 9]; 9]; CHUNK];
    let mut d_slt = vec![[[0.0_f64; 12]; 9]; CHUNK];
    let mut d_st2 = vec![[[0.0_f64; 9]; 9]; CHUNK];
    let mut d_l3 = vec![[[0.0_f64; 4]; 9]; CHUNK];
    let mut d_lt2 = vec![[[0.0_f64; 6]; 9]; CHUNK];
    let mut d_t3 = vec![[[0.0_f64; 4]; 9]; CHUNK];

    let mut offset = 0;
    while offset < np {
        let len = (np - offset).min(CHUNK);
        let r_base = &rho[offset * nch..(offset + len) * nch];
        let s_base = &sigma[offset * sch..(offset + len) * sch];
        let t_base = &tau[offset * nch..(offset + len) * nch];
        let l_base = lapl.map(|a| &a[offset * nch..(offset + len) * nch]);

        for var in 0..nvars {
            let is_lapl = if pol { var == 5 || var == 6 } else { var == 2 };
            if is_lapl && !need_lapl {
                continue;
            }
            for i in 0..len {
                let active = if pol {
                    r_base[2 * i] + r_base[2 * i + 1] > MIN_DENSITY
                } else {
                    r_base[i] > MIN_DENSITY
                };
                h_buf[i] = if !active {
                    0.0
                } else {
                    match (pol, var) {
                        (false, 0) => step_pos(r_base[i]),
                        (false, 1) => step_pos(s_base[i]),
                        (false, 2) => step_signed(l_base.map_or(0.0, |a| a[i])),
                        (false, _) => step_pos(t_base[i]),
                        (true, 0) => step_pos(r_base[2 * i]),
                        (true, 1) => step_pos(r_base[2 * i + 1]),
                        (true, 2) => step_pos(s_base[3 * i]),
                        (true, 3) => step_signed(s_base[3 * i + 1]),
                        (true, 4) => step_pos(s_base[3 * i + 2]),
                        (true, 5) => step_signed(l_base.map_or(0.0, |a| a[2 * i])),
                        (true, 6) => step_signed(l_base.map_or(0.0, |a| a[2 * i + 1])),
                        (true, 7) => step_pos(t_base[2 * i]),
                        (true, _) => step_pos(t_base[2 * i + 1]),
                    }
                };
            }

            for (sign, kb) in [(1.0, &mut kp), (-1.0, &mut km)] {
                r_buf[..len * nch].copy_from_slice(r_base);
                s_buf[..len * sch].copy_from_slice(s_base);
                t_buf[..len * nch].copy_from_slice(t_base);
                if let Some(lb) = l_base {
                    l_buf[..len * nch].copy_from_slice(lb);
                } else {
                    l_buf[..len * nch].fill(0.0);
                }
                match (pol, var) {
                    (false, 0) => { for i in 0..len { r_buf[i] += sign * h_buf[i]; } }
                    (false, 1) => { for i in 0..len { s_buf[i] += sign * h_buf[i]; } }
                    (false, 2) => { for i in 0..len { l_buf[i] += sign * h_buf[i]; } }
                    (false, _) => { for i in 0..len { t_buf[i] += sign * h_buf[i]; } }
                    (true, 0) => { for i in 0..len { r_buf[2 * i] += sign * h_buf[i]; } }
                    (true, 1) => { for i in 0..len { r_buf[2 * i + 1] += sign * h_buf[i]; } }
                    (true, 2) => { for i in 0..len { s_buf[3 * i] += sign * h_buf[i]; } }
                    (true, 3) => { for i in 0..len { s_buf[3 * i + 1] += sign * h_buf[i]; } }
                    (true, 4) => { for i in 0..len { s_buf[3 * i + 2] += sign * h_buf[i]; } }
                    (true, 5) => { for i in 0..len { l_buf[2 * i] += sign * h_buf[i]; } }
                    (true, 6) => { for i in 0..len { l_buf[2 * i + 1] += sign * h_buf[i]; } }
                    (true, 7) => { for i in 0..len { t_buf[2 * i] += sign * h_buf[i]; } }
                    (true, _) => { for i in 0..len { t_buf[2 * i + 1] += sign * h_buf[i]; } }
                }
                let l_in = if need_lapl { Some(&l_buf[..len * nch]) } else { None };
                func.eval_kxc(
                    len,
                    &r_buf[..len * nch],
                    &s_buf[..len * sch],
                    l_in,
                    &t_buf[..len * nch],
                    MggaKxcOut {
                        v3rho3: Some(&mut kb.r3[..len * c4]),
                        v3rho2sigma: Some(&mut kb.r2s[..len * c9]),
                        v3rho2lapl: if need_lapl { Some(&mut kb.r2l[..len * c6]) } else { None },
                        v3rho2tau: Some(&mut kb.r2t[..len * c6]),
                        v3rhosigma2: Some(&mut kb.rs2[..len * c12]),
                        v3rhosigmalapl: if need_lapl { Some(&mut kb.rsl[..len * c12]) } else { None },
                        v3rhosigmatau: Some(&mut kb.rst[..len * c12]),
                        v3rholapl2: if need_lapl { Some(&mut kb.rl2[..len * c6]) } else { None },
                        v3rholapltau: if need_lapl { Some(&mut kb.rlt[..len * c8]) } else { None },
                        v3rhotau2: Some(&mut kb.rt2[..len * c6]),
                        v3sigma3: Some(&mut kb.s3[..len * c10]),
                        v3sigma2lapl: if need_lapl { Some(&mut kb.s2l[..len * c12]) } else { None },
                        v3sigma2tau: Some(&mut kb.s2t[..len * c12]),
                        v3sigmalapl2: if need_lapl { Some(&mut kb.sl2[..len * c9]) } else { None },
                        v3sigmalapltau: if need_lapl { Some(&mut kb.slt[..len * c12]) } else { None },
                        v3sigmatau2: Some(&mut kb.st2[..len * c9]),
                        v3lapl3: if need_lapl { Some(&mut kb.l3[..len * c4]) } else { None },
                        v3lapl2tau: if need_lapl { Some(&mut kb.l2t[..len * c6]) } else { None },
                        v3lapltau2: if need_lapl { Some(&mut kb.lt2[..len * c6]) } else { None },
                        v3tau3: Some(&mut kb.t3[..len * c4]),
                    },
                );
            }

            for i in 0..len {
                let h = h_buf[i];
                for k in 0..c4 {
                    d_r3[i][var][k] = diff2(kp.r3[c4 * i + k], km.r3[c4 * i + k], h);
                    if need_lapl { d_l3[i][var][k] = diff2(kp.l3[c4 * i + k], km.l3[c4 * i + k], h); }
                    d_t3[i][var][k] = diff2(kp.t3[c4 * i + k], km.t3[c4 * i + k], h);
                }
                for k in 0..c6 {
                    if need_lapl {
                        d_rl2[i][var][k] = diff2(kp.rl2[c6 * i + k], km.rl2[c6 * i + k], h);
                        d_lt2[i][var][k] = diff2(kp.lt2[c6 * i + k], km.lt2[c6 * i + k], h);
                    }
                    d_rt2[i][var][k] = diff2(kp.rt2[c6 * i + k], km.rt2[c6 * i + k], h);
                }
                for k in 0..c8 {
                    if need_lapl { d_rlt[i][var][k] = diff2(kp.rlt[c8 * i + k], km.rlt[c8 * i + k], h); }
                }
                for k in 0..c9 {
                    if need_lapl { d_sl2[i][var][k] = diff2(kp.sl2[c9 * i + k], km.sl2[c9 * i + k], h); }
                    d_st2[i][var][k] = diff2(kp.st2[c9 * i + k], km.st2[c9 * i + k], h);
                }
                for k in 0..c10 {
                    d_s3[i][var][k] = diff2(kp.s3[c10 * i + k], km.s3[c10 * i + k], h);
                }
                for k in 0..c12 {
                    d_rs2[i][var][k] = diff2(kp.rs2[c12 * i + k], km.rs2[c12 * i + k], h);
                    d_rst[i][var][k] = diff2(kp.rst[c12 * i + k], km.rst[c12 * i + k], h);
                    d_s2t[i][var][k] = diff2(kp.s2t[c12 * i + k], km.s2t[c12 * i + k], h);
                    if need_lapl {
                        d_rsl[i][var][k] = diff2(kp.rsl[c12 * i + k], km.rsl[c12 * i + k], h);
                        d_s2l[i][var][k] = diff2(kp.s2l[c12 * i + k], km.s2l[c12 * i + k], h);
                        d_slt[i][var][k] = diff2(kp.slt[c12 * i + k], km.slt[c12 * i + k], h);
                    }
                }
            }
        }

        if !pol {
            for i in 0..len {
                let gi = offset + i;
                if let Some(ref mut v) = out.v4rho4 { v[gi] = d_r3[i][0][0]; }
                if let Some(ref mut v) = out.v4rho3sigma { v[gi] = d_r3[i][1][0]; }
                if let Some(ref mut v) = out.v4rho3lapl { v[gi] = d_r3[i][2][0]; }
                if let Some(ref mut v) = out.v4rho3tau { v[gi] = d_r3[i][3][0]; }
                if let Some(ref mut v) = out.v4rho2sigma2 { v[gi] = d_rs2[i][0][0]; }
                if let Some(ref mut v) = out.v4rho2sigmalapl { v[gi] = d_rsl[i][0][0]; }
                if let Some(ref mut v) = out.v4rho2sigmatau { v[gi] = d_rst[i][0][0]; }
                if let Some(ref mut v) = out.v4rho2lapl2 { v[gi] = d_rl2[i][0][0]; }
                if let Some(ref mut v) = out.v4rho2lapltau { v[gi] = d_rlt[i][0][0]; }
                if let Some(ref mut v) = out.v4rho2tau2 { v[gi] = d_rt2[i][0][0]; }
                if let Some(ref mut v) = out.v4rhosigma3 { v[gi] = d_s3[i][0][0]; }
                if let Some(ref mut v) = out.v4rhosigma2lapl { v[gi] = d_s2l[i][0][0]; }
                if let Some(ref mut v) = out.v4rhosigma2tau { v[gi] = d_s2t[i][0][0]; }
                if let Some(ref mut v) = out.v4rhosigmalapl2 { v[gi] = d_sl2[i][0][0]; }
                if let Some(ref mut v) = out.v4rhosigmalapltau { v[gi] = d_slt[i][0][0]; }
                if let Some(ref mut v) = out.v4rhosigmatau2 { v[gi] = d_st2[i][0][0]; }
                if let Some(ref mut v) = out.v4rholapl3 { v[gi] = d_l3[i][0][0]; }
                if let Some(ref mut v) = out.v4rholapl2tau { v[gi] = d_rl2[i][3][0]; }
                if let Some(ref mut v) = out.v4rholapltau2 { v[gi] = d_lt2[i][0][0]; }
                if let Some(ref mut v) = out.v4rhotau3 { v[gi] = d_t3[i][0][0]; }
                if let Some(ref mut v) = out.v4sigma4 { v[gi] = d_s3[i][1][0]; }
                if let Some(ref mut v) = out.v4sigma3lapl { v[gi] = d_s3[i][2][0]; }
                if let Some(ref mut v) = out.v4sigma3tau { v[gi] = d_s3[i][3][0]; }
                if let Some(ref mut v) = out.v4sigma2lapl2 { v[gi] = d_sl2[i][1][0]; }
                if let Some(ref mut v) = out.v4sigma2lapltau { v[gi] = d_s2l[i][3][0]; }
                if let Some(ref mut v) = out.v4sigma2tau2 { v[gi] = d_st2[i][1][0]; }
                if let Some(ref mut v) = out.v4sigmalapl3 { v[gi] = d_l3[i][1][0]; }
                if let Some(ref mut v) = out.v4sigmalapl2tau { v[gi] = d_sl2[i][3][0]; }
                if let Some(ref mut v) = out.v4sigmalapltau2 { v[gi] = d_lt2[i][1][0]; }
                if let Some(ref mut v) = out.v4sigmatau3 { v[gi] = d_t3[i][1][0]; }
                if let Some(ref mut v) = out.v4lapl4 { v[gi] = d_l3[i][2][0]; }
                if let Some(ref mut v) = out.v4lapl3tau { v[gi] = d_l3[i][3][0]; }
                if let Some(ref mut v) = out.v4lapl2tau2 { v[gi] = d_lt2[i][2][0]; }
                if let Some(ref mut v) = out.v4lapltau3 { v[gi] = d_t3[i][2][0]; }
                if let Some(ref mut v) = out.v4tau4 { v[gi] = d_t3[i][3][0]; }
            }
        } else {
            for i in 0..len {
                let gi = offset + i;
                if let Some(ref mut v) = out.v4rho4 {
                    v[5 * gi] = d_r3[i][0][0];
                    v[5 * gi + 1] = 0.5 * (d_r3[i][0][1] + d_r3[i][1][0]);
                    v[5 * gi + 2] = 0.5 * (d_r3[i][0][2] + d_r3[i][1][1]);
                    v[5 * gi + 3] = 0.5 * (d_r3[i][0][3] + d_r3[i][1][2]);
                    v[5 * gi + 4] = d_r3[i][1][3];
                }
                if let Some(ref mut v) = out.v4rho3sigma {
                    for r3 in 0..4 { for sg in 0..3 { v[12 * gi + 3 * r3 + sg] = d_r3[i][2 + sg][r3]; } }
                }
                if let Some(ref mut v) = out.v4rho3lapl {
                    for r3 in 0..4 { for lp in 0..2 { v[8 * gi + 2 * r3 + lp] = d_r3[i][5 + lp][r3]; } }
                }
                if let Some(ref mut v) = out.v4rho3tau {
                    for r3 in 0..4 { for tp in 0..2 { v[8 * gi + 2 * r3 + tp] = d_r3[i][7 + tp][r3]; } }
                }
                if let Some(ref mut v) = out.v4rho2sigma2 {
                    for ss in 0..6 {
                        v[18 * gi + ss] = d_rs2[i][0][ss];
                        v[18 * gi + 6 + ss] = 0.5 * (d_rs2[i][0][6 + ss] + d_rs2[i][1][ss]);
                        v[18 * gi + 12 + ss] = d_rs2[i][1][6 + ss];
                    }
                }
                if let Some(ref mut v) = out.v4rho2sigmalapl {
                    for sl in 0..6 {
                        v[18 * gi + sl] = d_rsl[i][0][sl];
                        v[18 * gi + 6 + sl] = 0.5 * (d_rsl[i][0][6 + sl] + d_rsl[i][1][sl]);
                        v[18 * gi + 12 + sl] = d_rsl[i][1][6 + sl];
                    }
                }
                if let Some(ref mut v) = out.v4rho2sigmatau {
                    for st in 0..6 {
                        v[18 * gi + st] = d_rst[i][0][st];
                        v[18 * gi + 6 + st] = 0.5 * (d_rst[i][0][6 + st] + d_rst[i][1][st]);
                        v[18 * gi + 12 + st] = d_rst[i][1][6 + st];
                    }
                }
                if let Some(ref mut v) = out.v4rho2lapl2 {
                    for ll in 0..3 {
                        v[9 * gi + ll] = d_rl2[i][0][ll];
                        v[9 * gi + 3 + ll] = 0.5 * (d_rl2[i][0][3 + ll] + d_rl2[i][1][ll]);
                        v[9 * gi + 6 + ll] = d_rl2[i][1][3 + ll];
                    }
                }
                if let Some(ref mut v) = out.v4rho2lapltau {
                    for lt in 0..4 {
                        v[12 * gi + lt] = d_rlt[i][0][lt];
                        v[12 * gi + 4 + lt] = 0.5 * (d_rlt[i][0][4 + lt] + d_rlt[i][1][lt]);
                        v[12 * gi + 8 + lt] = d_rlt[i][1][4 + lt];
                    }
                }
                if let Some(ref mut v) = out.v4rho2tau2 {
                    for tt in 0..3 {
                        v[9 * gi + tt] = d_rt2[i][0][tt];
                        v[9 * gi + 3 + tt] = 0.5 * (d_rt2[i][0][3 + tt] + d_rt2[i][1][tt]);
                        v[9 * gi + 6 + tt] = d_rt2[i][1][3 + tt];
                    }
                }
                if let Some(ref mut v) = out.v4rhosigma3 {
                    for sp in 0..2 { for s3 in 0..10 { v[20 * gi + 10 * sp + s3] = d_s3[i][sp][s3]; } }
                }
                if let Some(ref mut v) = out.v4rhosigma2lapl {
                    for sp in 0..2 { for s2l in 0..12 { v[24 * gi + 12 * sp + s2l] = d_s2l[i][sp][s2l]; } }
                }
                if let Some(ref mut v) = out.v4rhosigma2tau {
                    for sp in 0..2 { for s2t in 0..12 { v[24 * gi + 12 * sp + s2t] = d_s2t[i][sp][s2t]; } }
                }
                if let Some(ref mut v) = out.v4rhosigmalapl2 {
                    for sp in 0..2 { for sl2 in 0..9 { v[18 * gi + 9 * sp + sl2] = d_sl2[i][sp][sl2]; } }
                }
                if let Some(ref mut v) = out.v4rhosigmalapltau {
                    for sp in 0..2 { for slt in 0..12 { v[24 * gi + 12 * sp + slt] = d_slt[i][sp][slt]; } }
                }
                if let Some(ref mut v) = out.v4rhosigmatau2 {
                    for sp in 0..2 { for st2 in 0..9 { v[18 * gi + 9 * sp + st2] = d_st2[i][sp][st2]; } }
                }
                if let Some(ref mut v) = out.v4rholapl3 {
                    for sp in 0..2 { for l3 in 0..4 { v[8 * gi + 4 * sp + l3] = d_l3[i][sp][l3]; } }
                }
                if let Some(ref mut v) = out.v4rholapl2tau {
                    for rl2 in 0..6 { for tp in 0..2 { v[12 * gi + 2 * rl2 + tp] = d_rl2[i][7 + tp][rl2]; } }
                }
                if let Some(ref mut v) = out.v4rholapltau2 {
                    for sp in 0..2 { for lt2 in 0..6 { v[12 * gi + 6 * sp + lt2] = d_lt2[i][sp][lt2]; } }
                }
                if let Some(ref mut v) = out.v4rhotau3 {
                    for sp in 0..2 { for t3 in 0..4 { v[8 * gi + 4 * sp + t3] = d_t3[i][sp][t3]; } }
                }
                if let Some(ref mut v) = out.v4sigma4 {
                    let s = &d_s3[i];
                    v[15 * gi] = s[2][0];
                    v[15 * gi + 1] = 0.5 * (s[2][1] + s[3][0]);
                    v[15 * gi + 2] = 0.5 * (s[2][2] + s[4][0]);
                    v[15 * gi + 3] = 0.5 * (s[2][3] + s[3][1]);
                    v[15 * gi + 4] = (s[2][4] + s[3][2] + s[4][1]) / 3.0;
                    v[15 * gi + 5] = 0.5 * (s[2][5] + s[4][2]);
                    v[15 * gi + 6] = 0.5 * (s[2][6] + s[3][3]);
                    v[15 * gi + 7] = (s[2][7] + s[3][4] + s[4][3]) / 3.0;
                    v[15 * gi + 8] = (s[2][8] + s[3][5] + s[4][4]) / 3.0;
                    v[15 * gi + 9] = 0.5 * (s[2][9] + s[4][5]);
                    v[15 * gi + 10] = s[3][6];
                    v[15 * gi + 11] = 0.5 * (s[3][7] + s[4][6]);
                    v[15 * gi + 12] = 0.5 * (s[3][8] + s[4][7]);
                    v[15 * gi + 13] = 0.5 * (s[3][9] + s[4][8]);
                    v[15 * gi + 14] = s[4][9];
                }
                if let Some(ref mut v) = out.v4sigma3lapl {
                    for s3 in 0..10 { for lp in 0..2 { v[20 * gi + 2 * s3 + lp] = d_s3[i][5 + lp][s3]; } }
                }
                if let Some(ref mut v) = out.v4sigma3tau {
                    for s3 in 0..10 { for tp in 0..2 { v[20 * gi + 2 * s3 + tp] = d_s3[i][7 + tp][s3]; } }
                }
                if let Some(ref mut v) = out.v4sigma2lapl2 {
                    for ll in 0..3 {
                        let s = &d_sl2[i];
                        v[18 * gi + ll] = s[2][ll];
                        v[18 * gi + 3 + ll] = 0.5 * (s[2][3 + ll] + s[3][ll]);
                        v[18 * gi + 6 + ll] = 0.5 * (s[2][6 + ll] + s[4][ll]);
                        v[18 * gi + 9 + ll] = s[3][3 + ll];
                        v[18 * gi + 12 + ll] = 0.5 * (s[3][6 + ll] + s[4][3 + ll]);
                        v[18 * gi + 15 + ll] = s[4][6 + ll];
                    }
                }
                if let Some(ref mut v) = out.v4sigma2lapltau {
                    for s2l in 0..12 { for tp in 0..2 { v[24 * gi + 2 * s2l + tp] = d_s2l[i][7 + tp][s2l]; } }
                }
                if let Some(ref mut v) = out.v4sigma2tau2 {
                    for tt in 0..3 {
                        let s = &d_st2[i];
                        v[18 * gi + tt] = s[2][tt];
                        v[18 * gi + 3 + tt] = 0.5 * (s[2][3 + tt] + s[3][tt]);
                        v[18 * gi + 6 + tt] = 0.5 * (s[2][6 + tt] + s[4][tt]);
                        v[18 * gi + 9 + tt] = s[3][3 + tt];
                        v[18 * gi + 12 + tt] = 0.5 * (s[3][6 + tt] + s[4][3 + tt]);
                        v[18 * gi + 15 + tt] = s[4][6 + tt];
                    }
                }
                if let Some(ref mut v) = out.v4sigmalapl3 {
                    for sg in 0..3 { for l3 in 0..4 { v[12 * gi + 4 * sg + l3] = d_l3[i][2 + sg][l3]; } }
                }
                if let Some(ref mut v) = out.v4sigmalapl2tau {
                    for sl2 in 0..9 { for tp in 0..2 { v[18 * gi + 2 * sl2 + tp] = d_sl2[i][7 + tp][sl2]; } }
                }
                if let Some(ref mut v) = out.v4sigmalapltau2 {
                    for sg in 0..3 { for lt2 in 0..6 { v[18 * gi + 6 * sg + lt2] = d_lt2[i][2 + sg][lt2]; } }
                }
                if let Some(ref mut v) = out.v4sigmatau3 {
                    for sg in 0..3 { for t3 in 0..4 { v[12 * gi + 4 * sg + t3] = d_t3[i][2 + sg][t3]; } }
                }
                if let Some(ref mut v) = out.v4lapl4 {
                    v[5 * gi] = d_l3[i][5][0];
                    v[5 * gi + 1] = 0.5 * (d_l3[i][5][1] + d_l3[i][6][0]);
                    v[5 * gi + 2] = 0.5 * (d_l3[i][5][2] + d_l3[i][6][1]);
                    v[5 * gi + 3] = 0.5 * (d_l3[i][5][3] + d_l3[i][6][2]);
                    v[5 * gi + 4] = d_l3[i][6][3];
                }
                if let Some(ref mut v) = out.v4lapl3tau {
                    for l3 in 0..4 { for tp in 0..2 { v[8 * gi + 2 * l3 + tp] = d_l3[i][7 + tp][l3]; } }
                }
                if let Some(ref mut v) = out.v4lapl2tau2 {
                    for tt in 0..3 {
                        v[9 * gi + tt] = d_lt2[i][5][tt];
                        v[9 * gi + 3 + tt] = 0.5 * (d_lt2[i][5][3 + tt] + d_lt2[i][6][tt]);
                        v[9 * gi + 6 + tt] = d_lt2[i][6][3 + tt];
                    }
                }
                if let Some(ref mut v) = out.v4lapltau3 {
                    for lp in 0..2 { for t3 in 0..4 { v[8 * gi + 4 * lp + t3] = d_t3[i][5 + lp][t3]; } }
                }
                if let Some(ref mut v) = out.v4tau4 {
                    v[5 * gi] = d_t3[i][7][0];
                    v[5 * gi + 1] = 0.5 * (d_t3[i][7][1] + d_t3[i][8][0]);
                    v[5 * gi + 2] = 0.5 * (d_t3[i][7][2] + d_t3[i][8][1]);
                    v[5 * gi + 3] = 0.5 * (d_t3[i][7][3] + d_t3[i][8][2]);
                    v[5 * gi + 4] = d_t3[i][8][3];
                }
            }
        }
        offset += len;
    }
}
