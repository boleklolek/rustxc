use std::mem::MaybeUninit;
use approx::assert_relative_eq;
use rustxc::ffi::*;

#[test]
fn test_c_abi_lda_slater() {
    unsafe {
        let mut func = MaybeUninit::<XcFuncType>::uninit();
        let ret = xc_func_init(func.as_mut_ptr(), 1, XC_UNPOLARIZED); // 1 = XC_LDA_X
        assert_eq!(ret, 0);

        let mut func = func.assume_init();

        let rho = [0.1, 0.4];
        let mut zk = [0.0, 0.0];
        let mut vrho = [0.0, 0.0];

        xc_lda_exc_vxc(&func, 2, rho.as_ptr(), zk.as_mut_ptr(), vrho.as_mut_ptr());

        assert!(zk[0] < 0.0);
        assert!(vrho[0] < 0.0);
        assert!(zk[1] < 0.0);

        xc_func_end(&mut func);
        assert!(func.instance.is_null());
    }
}

#[test]
fn test_c_abi_hierarchy_dispatch() {
    unsafe {
        // An LDA functional evaluated via xc_gga_exc_vxc must work with vsigma = 0!
        let p = xc_func_alloc();
        assert!(!p.is_null());
        assert_eq!(xc_func_init(p, 1, XC_UNPOLARIZED), 0);

        let rho = [0.2];
        let sigma = [0.05];
        let mut zk = [0.0];
        let mut vrho = [0.0];
        let mut vsigma = [999.0];

        xc_gga_exc_vxc(
            p,
            1,
            rho.as_ptr(),
            sigma.as_ptr(),
            zk.as_mut_ptr(),
            vrho.as_mut_ptr(),
            vsigma.as_mut_ptr(),
        );

        assert!(zk[0] < 0.0);
        assert!(vrho[0] < 0.0);
        assert_eq!(vsigma[0], 0.0); // vsigma must be zero for LDA

        xc_func_free(p);
    }
}

#[test]
fn test_c_abi_gga_pbe() {
    unsafe {
        let mut func = MaybeUninit::<XcFuncType>::uninit();
        let ret = xc_func_init(func.as_mut_ptr(), 101, XC_UNPOLARIZED); // 101 = XC_GGA_X_PBE
        assert_eq!(ret, 0);

        let mut func = func.assume_init();

        let rho = [0.2];
        let sigma = [0.05];
        let mut zk = [0.0];
        let mut vrho = [0.0];
        let mut vsigma = [0.0];

        xc_gga_exc_vxc(
            &func,
            1,
            rho.as_ptr(),
            sigma.as_ptr(),
            zk.as_mut_ptr(),
            vrho.as_mut_ptr(),
            vsigma.as_mut_ptr(),
        );

        assert!(zk[0] < 0.0);
        assert!(vrho[0] < 0.0);
        assert!(vsigma[0] < 0.0);

        xc_func_end(&mut func);
    }
}

#[test]
fn test_c_abi_hybrid_and_aux_getters() {
    unsafe {
        let p = xc_func_alloc();
        assert_eq!(xc_func_init(p, 402, XC_UNPOLARIZED), 0); // 402 = B3LYP

        let exx = xc_hyb_exx_coef(p);
        assert_relative_eq!(exx, 0.2, epsilon = 1e-12);

        let n_aux = xc_num_aux_funcs(p);
        assert_eq!(n_aux, 4);

        let mut aux_ids = [0; 4];
        let mut aux_weights = [0.0; 4];
        xc_aux_func_ids(p, aux_ids.as_mut_ptr());
        xc_aux_func_weights(p, aux_weights.as_mut_ptr());

        assert_eq!(aux_ids, [1, 106, 8, 131]); // Slater, B88, VWN_RPA, LYP
        assert_relative_eq!(aux_weights[1], 0.72, epsilon = 1e-12);
        assert_relative_eq!(aux_weights[3], 0.81, epsilon = 1e-12);

        xc_func_free(p);
    }
}

#[test]
fn test_c_abi_lookup_and_version() {
    unsafe {
        let mut major = 0;
        let mut minor = 0;
        let mut micro = 0;
        xc_version(&mut major, &mut minor, &mut micro);
        assert_eq!(major, 7);
        assert_eq!(minor, 1);
        assert_eq!(micro, 2);

        let name = std::ffi::CString::new("XC_GGA_X_PBE").unwrap();
        let num = xc_functional_get_number(name.as_ptr());
        assert_eq!(num, 101);

        let mut family = 0;
        let mut number = 0;
        let ret = xc_family_from_id(101, &mut family, &mut number);
        assert_eq!(ret, 0);
        assert_eq!(family, 2); // GGA = 2
        assert_eq!(number, 101);

        // Verify LibXC bitmask family codes for hybrids
        assert_eq!(xc_family_from_id(402, &mut family, &mut number), 0);
        assert_eq!(family, 32); // HYB_GGA = 32
        assert_eq!(xc_family_from_id(450, &mut family, &mut number), 0);
        assert_eq!(family, 64); // HYB_MGGA = 64
        assert_eq!(xc_family_from_id(653, &mut family, &mut number), 0);
        assert_eq!(family, 128); // HYB_LDA = 128
    }
}

#[test]
fn test_c_abi_atomic_hybrids_and_vxc_only_getters() {
    use rustxc::ffi::{
        xc_func_alloc, xc_func_end, xc_func_free, xc_func_init, xc_gga_vxc, xc_hyb_cam_coef,
        xc_hyb_exx_coef, xc_lda_vxc, xc_mgga_vxc, xc_nlc_coef, xc_version_string,
    };
    use std::ffi::CStr;

    unsafe {
        let ver = CStr::from_ptr(xc_version_string()).to_str().unwrap();
        assert_eq!(ver, "7.1.2");

        // Atomic hybrid MGGA: wB97M-V (531) has cam_omega=0.3, cam_alpha=1.0, cam_beta=-0.85, nlc_b=6.0, nlc_c=0.01
        let p = xc_func_alloc();
        assert_eq!(xc_func_init(p, 531, 1), 0);
        assert!((xc_hyb_exx_coef(p) - 1.0).abs() < 1e-12);
        let (mut om, mut al, mut be) = (0.0, 0.0, 0.0);
        xc_hyb_cam_coef(p, &mut om, &mut al, &mut be);
        assert!((om - 0.3).abs() < 1e-12);
        assert!((al - 1.0).abs() < 1e-12);
        assert!((be - (-0.85)).abs() < 1e-12);
        let (mut nb, mut nc) = (0.0, 0.0);
        xc_nlc_coef(p, &mut nb, &mut nc);
        assert!((nb - 6.0).abs() < 1e-12);
        assert!((nc - 0.01).abs() < 1e-12);

        // xc_mgga_vxc
        let rho = [0.25_f64];
        let sigma = [0.05_f64];
        let lapl = [0.1_f64];
        let tau = [0.2_f64];
        let (mut vr, mut vs, mut vl, mut vt) = ([0.0], [0.0], [0.0], [0.0]);
        xc_mgga_vxc(
            p,
            1,
            rho.as_ptr(),
            sigma.as_ptr(),
            lapl.as_ptr(),
            tau.as_ptr(),
            vr.as_mut_ptr(),
            vs.as_mut_ptr(),
            vl.as_mut_ptr(),
            vt.as_mut_ptr(),
        );
        assert!(vr[0].is_finite() && vr[0] != 0.0);
        assert!(vs[0].is_finite());
        assert!(vt[0].is_finite());
        xc_func_end(p);

        // xc_lda_vxc on Slater (1)
        assert_eq!(xc_func_init(p, 1, 1), 0);
        let mut vr_lda = [0.0];
        xc_lda_vxc(p, 1, rho.as_ptr(), vr_lda.as_mut_ptr());
        assert!(vr_lda[0] < 0.0);
        xc_func_end(p);

        // xc_gga_vxc on PBE_X (101)
        assert_eq!(xc_func_init(p, 101, 1), 0);
        let (mut vr_g, mut vs_g) = ([0.0], [0.0]);
        xc_gga_vxc(p, 1, rho.as_ptr(), sigma.as_ptr(), vr_g.as_mut_ptr(), vs_g.as_mut_ptr());
        assert!(vr_g[0] < 0.0);
        xc_func_end(p);
        xc_func_free(p);
    }
}

#[test]
fn test_c_abi_fxc_lda_gga_mgga() {
    unsafe {
        let p = xc_func_alloc();

        // LDA PW92 (12), polarized: analytical Dual2<2>
        assert_eq!(xc_func_init(p, 12, XC_POLARIZED), 0);
        let rho = [0.35_f64, 0.20];
        let mut v2r2 = [0.0_f64; 3];
        xc_lda_fxc(p, 1, rho.as_ptr(), v2r2.as_mut_ptr());
        assert!(v2r2.iter().all(|v| v.is_finite() && *v != 0.0));
        xc_func_end(p);

        // GGA B3LYP (402), polarized: mixed analytical + FD
        assert_eq!(xc_func_init(p, 402, XC_POLARIZED), 0);
        let sigma = [0.25_f64, 0.05, 0.15];
        let mut v2r2_g = [0.0_f64; 3];
        let mut v2rs_g = [0.0_f64; 6];
        let mut v2s2_g = [0.0_f64; 6];
        xc_gga_fxc(
            p,
            1,
            rho.as_ptr(),
            sigma.as_ptr(),
            v2r2_g.as_mut_ptr(),
            v2rs_g.as_mut_ptr(),
            v2s2_g.as_mut_ptr(),
        );
        assert!(v2r2_g.iter().all(|v| v.is_finite() && *v != 0.0));
        assert!(v2rs_g.iter().all(|v| v.is_finite()));
        assert!(v2s2_g.iter().all(|v| v.is_finite()));
        xc_func_end(p);

        // MGGA SCAN_X (263), unpolarized
        assert_eq!(xc_func_init(p, 263, XC_UNPOLARIZED), 0);
        let r_u = [0.4_f64];
        let s_u = [0.15_f64];
        let t_u = [0.5_f64];
        let (mut r2, mut rs, mut rt, mut s2, mut st, mut t2) =
            ([0.0], [0.0], [0.0], [0.0], [0.0], [0.0]);
        xc_mgga_fxc(
            p,
            1,
            r_u.as_ptr(),
            s_u.as_ptr(),
            std::ptr::null(),
            t_u.as_ptr(),
            r2.as_mut_ptr(),
            rs.as_mut_ptr(),
            std::ptr::null_mut(),
            rt.as_mut_ptr(),
            s2.as_mut_ptr(),
            std::ptr::null_mut(),
            st.as_mut_ptr(),
            std::ptr::null_mut(),
            std::ptr::null_mut(),
            t2.as_mut_ptr(),
        );
        for v in [r2[0], rs[0], rt[0], s2[0], st[0], t2[0]] {
            assert!(v.is_finite() && v != 0.0);
        }
        xc_func_end(p);
        xc_func_free(p);
    }
}

#[test]
fn test_c_abi_thresholds_and_ext_params() {
    unsafe {
        let p = xc_func_alloc();

        // 1. Density threshold screening on LDA_X (1)
        assert_eq!(xc_func_init(p, 1, XC_UNPOLARIZED), 0);
        xc_func_set_dens_threshold(p, 0.1);
        let rho = [0.05_f64, 0.5];
        let mut zk = [0.0_f64; 2];
        let mut vr = [0.0_f64; 2];
        xc_lda_exc_vxc(p, 2, rho.as_ptr(), zk.as_mut_ptr(), vr.as_mut_ptr());
        assert_eq!(zk[0], 0.0);
        assert_eq!(vr[0], 0.0);
        assert!(zk[1] < 0.0 && vr[1] < 0.0);
        xc_func_end(p);

        // 2. External parameters on B3LYP (402): _a0, _ax, _ac
        assert_eq!(xc_func_init(p, 402, XC_UNPOLARIZED), 0);
        let info = xc_func_get_info(p);
        assert_eq!(xc_func_info_get_n_ext_params(info), 3);
        assert!((xc_func_info_get_ext_params_default_value(info, 0) - 0.2).abs() < 1e-12);
        assert!((xc_func_get_ext_params_name(p, c"_a0".as_ptr()) - 0.2).abs() < 1e-12);

        let r = [0.4_f64];
        let s = [0.1_f64];
        let mut zk_default = [0.0];
        xc_gga_exc(p, 1, r.as_ptr(), s.as_ptr(), zk_default.as_mut_ptr());

        // Tune _a0 from 0.20 -> 0.25 by name
        xc_func_set_ext_params_name(p, c"_a0".as_ptr(), 0.25);
        assert!((xc_hyb_exx_coef(p) - 0.25).abs() < 1e-12);
        assert!((xc_func_get_ext_params_value(p, 0) - 0.25).abs() < 1e-12);

        let mut zk_tuned = [0.0];
        xc_gga_exc(p, 1, r.as_ptr(), s.as_ptr(), zk_tuned.as_mut_ptr());
        assert!((zk_tuned[0] - zk_default[0]).abs() > 1e-4);

        xc_func_end(p);
        xc_func_free(p);
    }
}

#[test]
fn test_c_abi_kxc_and_catalog_info() {
    use rustxc::ffi::{
        xc_available_functional_numbers, xc_func_info_get_family, xc_func_info_get_flags,
        xc_func_info_get_kind, xc_func_info_get_number, xc_gga_kxc, xc_lda_kxc,
        xc_maximum_name_length, xc_mgga_kxc, xc_number_of_functionals,
    };

    unsafe {
        // 1. Catalog discovery & xc_func_info_get_*
        let n_funcs = xc_number_of_functionals();
        assert_eq!(n_funcs, rustxc::ALL_FUNCTIONALS.len() as i32);
        assert!(n_funcs >= 700);
        let max_len = xc_maximum_name_length();
        assert!(max_len >= 20);
        let mut nums = vec![0i32; n_funcs as usize];
        xc_available_functional_numbers(nums.as_mut_ptr());
        assert!(nums.contains(&1));
        assert!(nums.contains(&101));
        assert!(nums.contains(&402));
        assert!(nums.contains(&531));

        let p = xc_func_alloc();
        assert_eq!(xc_func_init(p, 402, XC_UNPOLARIZED), 0);
        let info = xc_func_get_info(p);
        assert_eq!(xc_func_info_get_number(info), 402);
        assert_eq!(xc_func_info_get_kind(info), 2); // XC_EXCHANGE_CORRELATION
        assert_eq!(xc_func_info_get_family(info), 32); // XC_FAMILY_HYB_GGA
        assert_ne!(xc_func_info_get_flags(info), 0);
        xc_func_end(p);

        // 2. LDA_X (1) kxc vs exact analytical 3rd derivative:
        // e(rho) = -Cx * rho^(4/3), Cx = (3/4)*(3/pi)^(1/3)
        // d^3e/drho^3 = (8/27) * Cx * rho^(-5/3)
        let cx = 0.75 * (3.0 / std::f64::consts::PI).cbrt();
        assert_eq!(xc_func_init(p, 1, XC_UNPOLARIZED), 0);
        let rho_u = [0.5_f64];
        let mut v3_u = [0.0_f64];
        xc_lda_kxc(p, 1, rho_u.as_ptr(), v3_u.as_mut_ptr());
        let expected_u = (8.0 / 27.0) * cx * rho_u[0].powf(-5.0 / 3.0);
        assert!(
            (v3_u[0] - expected_u).abs() / expected_u.abs() < 1e-7,
            "LDA_X unpol kxc: got {}, expected {}",
            v3_u[0],
            expected_u
        );
        xc_func_end(p);

        // LDA_X polarized: d^3e/drho_a^3 = (8/27) * Cx * 2^(1/3) * rho_a^(-5/3), mixed = 0
        assert_eq!(xc_func_init(p, 1, XC_POLARIZED), 0);
        let rho_p = [0.35_f64, 0.20];
        let mut v3_p = [0.0_f64; 4];
        xc_lda_kxc(p, 1, rho_p.as_ptr(), v3_p.as_mut_ptr());
        let exp_aaa = (8.0 / 27.0) * cx * 2.0_f64.cbrt() * rho_p[0].powf(-5.0 / 3.0);
        let exp_bbb = (8.0 / 27.0) * cx * 2.0_f64.cbrt() * rho_p[1].powf(-5.0 / 3.0);
        assert!((v3_p[0] - exp_aaa).abs() / exp_aaa.abs() < 1e-7);
        assert!(v3_p[1].abs() < 1e-10);
        assert!(v3_p[2].abs() < 1e-10);
        assert!((v3_p[3] - exp_bbb).abs() / exp_bbb.abs() < 1e-7);
        xc_func_end(p);

        // 3. GGA B3LYP (402) kxc polarized: check finite & matches FD of fxc
        assert_eq!(xc_func_init(p, 402, XC_POLARIZED), 0);
        let sig_p = [0.25_f64, 0.05, 0.15];
        let mut v3r3 = [0.0_f64; 4];
        let mut v3r2s = [0.0_f64; 9];
        let mut v3rs2 = [0.0_f64; 12];
        let mut v3s3 = [0.0_f64; 10];
        xc_gga_kxc(
            p,
            1,
            rho_p.as_ptr(),
            sig_p.as_ptr(),
            v3r3.as_mut_ptr(),
            v3r2s.as_mut_ptr(),
            v3rs2.as_mut_ptr(),
            v3s3.as_mut_ptr(),
        );
        assert!(v3r3.iter().all(|v| v.is_finite() && *v != 0.0));
        assert!(v3r2s.iter().all(|v| v.is_finite()));
        assert!(v3rs2.iter().all(|v| v.is_finite()));
        assert!(v3s3.iter().all(|v| v.is_finite()));

        // Cross-check v3r3[0] against manual FD of xc_gga_fxc
        let h = 1e-5;
        let rho_plus = [rho_p[0] + h, rho_p[1]];
        let rho_minus = [rho_p[0] - h, rho_p[1]];
        let (mut fp, mut fm) = ([0.0; 3], [0.0; 3]);
        let (mut dp1, mut dp2) = ([0.0; 6], [0.0; 6]);
        xc_gga_fxc(
            p, 1, rho_plus.as_ptr(), sig_p.as_ptr(),
            fp.as_mut_ptr(), dp1.as_mut_ptr(), dp2.as_mut_ptr(),
        );
        xc_gga_fxc(
            p, 1, rho_minus.as_ptr(), sig_p.as_ptr(),
            fm.as_mut_ptr(), dp1.as_mut_ptr(), dp2.as_mut_ptr(),
        );
        let fd_aaa = (fp[0] - fm[0]) / (2.0 * h);
        assert!(
            (v3r3[0] - fd_aaa).abs() / fd_aaa.abs().max(1.0) < 1e-5,
            "B3LYP v3rho3[0]: got {}, fd {}",
            v3r3[0],
            fd_aaa
        );
        xc_func_end(p);

        // 4. MGGA SCAN_X (263) kxc unpolarized
        assert_eq!(xc_func_init(p, 263, XC_UNPOLARIZED), 0);
        let r_u = [0.4_f64];
        let s_u = [0.15_f64];
        let t_u = [0.5_f64];
        let (mut r3, mut r2s, mut r2t, mut rs2, mut rst, mut rt2, mut s3, mut s2t, mut st2, mut t3) =
            ([0.0], [0.0], [0.0], [0.0], [0.0], [0.0], [0.0], [0.0], [0.0], [0.0]);
        xc_mgga_kxc(
            p,
            1,
            r_u.as_ptr(),
            s_u.as_ptr(),
            std::ptr::null(),
            t_u.as_ptr(),
            r3.as_mut_ptr(),
            r2s.as_mut_ptr(),
            std::ptr::null_mut(),
            r2t.as_mut_ptr(),
            rs2.as_mut_ptr(),
            std::ptr::null_mut(),
            rst.as_mut_ptr(),
            std::ptr::null_mut(),
            std::ptr::null_mut(),
            rt2.as_mut_ptr(),
            s3.as_mut_ptr(),
            std::ptr::null_mut(),
            s2t.as_mut_ptr(),
            std::ptr::null_mut(),
            std::ptr::null_mut(),
            st2.as_mut_ptr(),
            std::ptr::null_mut(),
            std::ptr::null_mut(),
            std::ptr::null_mut(),
            t3.as_mut_ptr(),
        );
        for v in [r3[0], r2s[0], r2t[0], rs2[0], rst[0], rt2[0], s3[0], s2t[0], st2[0], t3[0]] {
            assert!(v.is_finite() && v != 0.0, "SCAN kxc component not finite/nonzero");
        }
        xc_func_end(p);
        xc_func_free(p);
    }
}

#[test]
fn test_c_abi_lxc_lda_gga_mgga() {
    use rustxc::ffi::{xc_gga_lxc, xc_lda_lxc, xc_mgga_lxc};

    unsafe {
        let p = xc_func_alloc();

        // 1. LDA_X (1) 4th derivative vs exact analytical formula:
        // e(rho) = -Cx * rho^(4/3) => d^4e/drho^4 = -(40/81) * Cx * rho^(-8/3)
        let cx = 0.75 * (3.0 / std::f64::consts::PI).cbrt();
        assert_eq!(xc_func_init(p, 1, XC_UNPOLARIZED), 0);
        let rho_u = [0.5_f64];
        let mut v4_u = [0.0_f64];
        xc_lda_lxc(p, 1, rho_u.as_ptr(), v4_u.as_mut_ptr());
        let expected_u = -(40.0 / 81.0) * cx * rho_u[0].powf(-8.0 / 3.0);
        assert!(
            (v4_u[0] - expected_u).abs() / expected_u.abs() < 1e-4,
            "LDA_X unpol lxc: got {}, expected {}",
            v4_u[0],
            expected_u
        );
        xc_func_end(p);

        // LDA_X polarized
        assert_eq!(xc_func_init(p, 1, XC_POLARIZED), 0);
        let rho_p = [0.4_f64, 0.25];
        let mut v4_p = [0.0_f64; 5];
        xc_lda_lxc(p, 1, rho_p.as_ptr(), v4_p.as_mut_ptr());
        let exp_aaaa = -(40.0 / 81.0) * cx * 2.0_f64.cbrt() * rho_p[0].powf(-8.0 / 3.0);
        let exp_bbbb = -(40.0 / 81.0) * cx * 2.0_f64.cbrt() * rho_p[1].powf(-8.0 / 3.0);
        assert!((v4_p[0] - exp_aaaa).abs() / exp_aaaa.abs() < 1e-4);
        assert!(v4_p[1].abs() < 1e-6 && v4_p[2].abs() < 1e-6 && v4_p[3].abs() < 1e-6);
        assert!((v4_p[4] - exp_bbbb).abs() / exp_bbbb.abs() < 1e-4);
        xc_func_end(p);

        // 2. GGA B3LYP (402) lxc polarized
        assert_eq!(xc_func_init(p, 402, XC_POLARIZED), 0);
        let sig_p = [0.25_f64, 0.05, 0.15];
        let mut v4r4 = [0.0_f64; 5];
        let mut v4r3s = [0.0_f64; 12];
        let mut v4r2s2 = [0.0_f64; 18];
        let mut v4rs3 = [0.0_f64; 20];
        let mut v4s4 = [0.0_f64; 15];
        xc_gga_lxc(
            p, 1, rho_p.as_ptr(), sig_p.as_ptr(),
            v4r4.as_mut_ptr(), v4r3s.as_mut_ptr(), v4r2s2.as_mut_ptr(),
            v4rs3.as_mut_ptr(), v4s4.as_mut_ptr(),
        );
        assert!(v4r4.iter().all(|v| v.is_finite() && *v != 0.0));
        assert!(v4r3s.iter().all(|v| v.is_finite()));
        assert!(v4r2s2.iter().all(|v| v.is_finite()));
        assert!(v4rs3.iter().all(|v| v.is_finite()));
        assert!(v4s4.iter().all(|v| v.is_finite()));
        xc_func_end(p);

        // 3. MGGA SCAN_X (263) lxc unpolarized
        assert_eq!(xc_func_init(p, 263, XC_UNPOLARIZED), 0);
        let r_u = [0.5_f64];
        let s_u = [0.15_f64];
        let t_u = [0.6_f64];
        let mut r4 = [0.0_f64];
        let mut s4 = [0.0_f64];
        let mut t4 = [0.0_f64];
        xc_mgga_lxc(
            p, 1, r_u.as_ptr(), s_u.as_ptr(), std::ptr::null(), t_u.as_ptr(),
            r4.as_mut_ptr(),
            std::ptr::null_mut(), std::ptr::null_mut(), std::ptr::null_mut(),
            std::ptr::null_mut(), std::ptr::null_mut(), std::ptr::null_mut(),
            std::ptr::null_mut(), std::ptr::null_mut(), std::ptr::null_mut(),
            std::ptr::null_mut(), std::ptr::null_mut(), std::ptr::null_mut(),
            std::ptr::null_mut(), std::ptr::null_mut(), std::ptr::null_mut(),
            std::ptr::null_mut(), std::ptr::null_mut(), std::ptr::null_mut(),
            std::ptr::null_mut(),
            s4.as_mut_ptr(),
            std::ptr::null_mut(), std::ptr::null_mut(), std::ptr::null_mut(),
            std::ptr::null_mut(), std::ptr::null_mut(), std::ptr::null_mut(),
            std::ptr::null_mut(), std::ptr::null_mut(), std::ptr::null_mut(),
            std::ptr::null_mut(), std::ptr::null_mut(), std::ptr::null_mut(),
            std::ptr::null_mut(),
            t4.as_mut_ptr(),
        );
        for v in [r4[0], s4[0], t4[0]] {
            assert!(v.is_finite() && v != 0.0, "SCAN lxc component not finite/nonzero");
        }
        xc_func_end(p);
        xc_func_free(p);
    }
}

#[test]
fn test_ffi_security_hardening() {
    use rustxc::ffi::{xc_free_name, xc_gga_kxc, xc_lda_kxc, xc_lda_lxc};

    unsafe {
        let p = xc_func_alloc();
        assert_eq!(xc_func_init(p, 402, XC_UNPOLARIZED), 0);

        // 1. Overflowing np (usize::MAX) and np == 0 must safely no-op without UB/crash
        let rho = [0.5_f64];
        let sig = [0.1_f64];
        let mut out = [42.0_f64];
        xc_lda_exc(p, usize::MAX, rho.as_ptr(), out.as_mut_ptr());
        xc_lda_fxc(p, usize::MAX, rho.as_ptr(), out.as_mut_ptr());
        xc_lda_kxc(p, usize::MAX, rho.as_ptr(), out.as_mut_ptr());
        xc_lda_lxc(p, usize::MAX, rho.as_ptr(), out.as_mut_ptr());
        xc_gga_exc(p, 0, rho.as_ptr(), sig.as_ptr(), out.as_mut_ptr());
        xc_gga_kxc(
            p,
            usize::MAX,
            rho.as_ptr(),
            sig.as_ptr(),
            out.as_mut_ptr(),
            std::ptr::null_mut(),
            std::ptr::null_mut(),
            std::ptr::null_mut(),
        );
        assert_eq!(out[0], 42.0);

        // 2. Non-finite ext_params and thresholds must be rejected (value unchanged)
        let orig_a0 = xc_func_get_ext_params_name(p, c"_a0".as_ptr());
        xc_func_set_ext_params_name(p, c"_a0".as_ptr(), f64::NAN);
        xc_func_set_ext_params_name(p, c"_a0".as_ptr(), f64::INFINITY);
        assert_eq!(xc_func_get_ext_params_name(p, c"_a0".as_ptr()), orig_a0);

        let bad_pars = [f64::NAN, 0.72, 0.81];
        xc_func_set_ext_params(p, bad_pars.as_ptr());
        assert_eq!(xc_func_get_ext_params_name(p, c"_a0".as_ptr()), orig_a0);

        xc_func_set_dens_threshold(p, f64::NAN);
        xc_func_set_dens_threshold(p, f64::INFINITY);
        xc_gga_exc(p, 1, rho.as_ptr(), sig.as_ptr(), out.as_mut_ptr());
        assert!(out[0].is_finite() && out[0] != 0.0);

        // 3. Null safety on free/end
        xc_free_name(std::ptr::null_mut());
        xc_func_end(std::ptr::null_mut());
        xc_func_free(std::ptr::null_mut());

        xc_func_end(p);
        xc_func_free(p);
    }
}
