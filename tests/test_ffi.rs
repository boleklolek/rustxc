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
