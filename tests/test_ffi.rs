use std::mem::MaybeUninit;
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
fn test_c_abi_lookup_and_version() {
    use std::ffi::CString;

    unsafe {
        let name = CString::new("XC_GGA_X_PBE").unwrap();
        let num = xc_functional_get_number(name.as_ptr());
        assert_eq!(num, 101);

        let mut family = 0;
        let mut number = 0;
        let ret = xc_family_from_id(101, &mut family, &mut number);
        assert_eq!(ret, 0);
        assert_eq!(family, 2); // 2 = Family::Gga
        assert_eq!(number, 101);

        let mut maj = 0;
        let mut min = 0;
        let mut mic = 0;
        xc_version(&mut maj, &mut min, &mut mic);
        assert_eq!(maj, 7);
        assert_eq!(min, 1);
        assert_eq!(mic, 2);
    }
}
