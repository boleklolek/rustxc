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
