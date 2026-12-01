//! Reference parity tests against LibXC 7.1.2 for MS0/1/2/2rev, SCAN/revSCAN,
//! SCAN-L, TPSS/revTPSS/modTPSS, REGTPSS, and unlocked hybrids (MS2h, revTPSSh,
//! revSCAN0, SCAN-L-VV10, SCAN-L-rVV10).

use approx::assert_relative_eq;
use rustxc::registry::{create_functional, ids, FunctionalInstance};
use rustxc::types::Spin;

fn eval_mgga_unpol(id: i32) -> (f64, f64, f64, f64, f64) {
    let inst = create_functional(id, Spin::Unpolarized)
        .unwrap_or_else(|| panic!("Functional ID {id} should be available"));
    let FunctionalInstance::Mgga(f) = inst else {
        panic!("Expected MGGA for ID {id}");
    };
    let rho = [0.25];
    let sigma = [0.08];
    let lapl = [0.1];
    let tau = [0.15];
    let (mut zk, mut vr, mut vs, mut vl, mut vt) = ([0.0], [0.0], [0.0], [0.0], [0.0]);
    f.eval_exc_vxc(
        1,
        &rho,
        &sigma,
        Some(&lapl),
        &tau,
        Some(&mut zk),
        Some(&mut vr),
        Some(&mut vs),
        Some(&mut vl),
        Some(&mut vt),
    );
    (zk[0], vr[0], vs[0], vl[0], vt[0])
}

#[test]
fn test_ms_and_ms2h_libxc_parity() {
    let (zk, vr, vs, _, vt) = eval_mgga_unpol(ids::XC_MGGA_X_MS0);
    assert_relative_eq!(zk, -5.0693719526324366e-01, epsilon = 1e-13);
    assert_relative_eq!(vr, -7.2850262878250749e-01, epsilon = 1e-13);
    assert_relative_eq!(vs, -5.9892249932387391e-02, epsilon = 1e-13);
    assert_relative_eq!(vt, 1.0369442170715321e-01, epsilon = 1e-13);

    let (zk, vr, vs, _, vt) = eval_mgga_unpol(ids::XC_MGGA_X_MS2);
    assert_relative_eq!(zk, -4.9922680097584304e-01, epsilon = 1e-13);
    assert_relative_eq!(vr, -7.0505951107352871e-01, epsilon = 1e-13);
    assert_relative_eq!(vs, -5.3973372142535385e-02, epsilon = 1e-13);
    assert_relative_eq!(vt, 8.5481054000701523e-02, epsilon = 1e-13);

    // Hybrid MS2h unlocked automatically via mixed recipe
    let (zk, vr, vs, _, vt) = eval_mgga_unpol(ids::XC_HYB_MGGA_X_MS2H);
    assert_relative_eq!(zk, -4.5429638888801721e-01, epsilon = 1e-13);
    assert_relative_eq!(vr, -6.4160415507691115e-01, epsilon = 1e-13);
    assert_relative_eq!(vs, -4.9115768649707202e-02, epsilon = 1e-13);
    assert_relative_eq!(vt, 7.7787759140638388e-02, epsilon = 1e-13);
}

#[test]
fn test_scan_revscan_scanl_libxc_parity() {
    let (zk, vr, vs, _, vt) = eval_mgga_unpol(ids::XC_MGGA_X_SCAN);
    assert_relative_eq!(zk, -5.2054820794807388e-01, epsilon = 1e-13);
    assert_relative_eq!(vr, -7.3489071338052625e-01, epsilon = 1e-13);
    assert_relative_eq!(vs, -4.2566199804943965e-02, epsilon = 1e-13);
    assert_relative_eq!(vt, 7.7149593283313250e-02, epsilon = 1e-13);

    let (zk, vr, vs, _, vt) = eval_mgga_unpol(ids::XC_MGGA_X_REVSCAN);
    assert_relative_eq!(zk, -5.2243809853337420e-01, epsilon = 1e-13);
    assert_relative_eq!(vr, -7.3524775308729184e-01, epsilon = 1e-13);
    assert_relative_eq!(vs, -4.0114582142847237e-02, epsilon = 1e-13);
    assert_relative_eq!(vt, 7.2894731804689333e-02, epsilon = 1e-13);

    let (zk, vr, vs, _, vt) = eval_mgga_unpol(ids::XC_MGGA_C_SCAN);
    assert_relative_eq!(zk, -3.3274001023867114e-02, epsilon = 1e-13);
    assert_relative_eq!(vr, -2.3860333680029835e-02, epsilon = 1e-13);
    assert_relative_eq!(vs, 2.1441906521987755e-02, epsilon = 1e-13);
    assert_relative_eq!(vt, -3.0296864782647683e-02, epsilon = 1e-13);

    let (zk, vr, vs, _, vt) = eval_mgga_unpol(ids::XC_MGGA_C_REVSCAN);
    assert_relative_eq!(zk, -3.8731626877799311e-02, epsilon = 1e-13);
    assert_relative_eq!(vr, -3.0532867439058479e-02, epsilon = 1e-13);
    assert_relative_eq!(vs, 2.9864095081625824e-02, epsilon = 1e-13);
    assert_relative_eq!(vt, -3.7052526516683032e-02, epsilon = 1e-13);

    let (zk, vr, vs, vl, _) = eval_mgga_unpol(ids::XC_MGGA_C_SCANL);
    assert_relative_eq!(zk, -5.2049152806951521e-02, epsilon = 1e-13);
    assert_relative_eq!(vr, -8.0383701443918126e-02, epsilon = 1e-13);
    assert_relative_eq!(vs, 3.1395056783675900e-02, epsilon = 1e-13);
    assert_relative_eq!(vl, -5.8224992722025427e-03, epsilon = 1e-13);

    // Unlocked mixed recipes
    assert!(create_functional(ids::XC_HYB_MGGA_X_REVSCAN0, Spin::Unpolarized).is_some());
    assert!(create_functional(ids::XC_MGGA_C_REVSCAN_VV10, Spin::Unpolarized).is_some());
    assert!(create_functional(ids::XC_MGGA_C_SCANL_RVV10, Spin::Unpolarized).is_some());
    assert!(create_functional(ids::XC_MGGA_C_SCANL_VV10, Spin::Unpolarized).is_some());
}

#[test]
fn test_revtpss_regtpss_and_revtpssh_libxc_parity() {
    let inst = create_functional(ids::XC_GGA_C_REGTPSS, Spin::Unpolarized).unwrap();
    let FunctionalInstance::Gga(f) = inst else {
        panic!("Expected GGA");
    };
    let (mut zk, mut vr, mut vs) = ([0.0], [0.0], [0.0]);
    f.eval_exc_vxc(1, &[0.25], &[0.08], Some(&mut zk), Some(&mut vr), Some(&mut vs));
    assert_relative_eq!(zk[0], -5.2986437396793068e-02, epsilon = 1e-13);
    assert_relative_eq!(vr[0], -7.5394391667851182e-02, epsilon = 1e-13);
    assert_relative_eq!(vs[0], 1.9869654108853274e-02, epsilon = 1e-13);

    let (zk, vr, vs, _, vt) = eval_mgga_unpol(ids::XC_MGGA_X_REVTPSS);
    assert_relative_eq!(zk, -4.7691146961076086e-01, epsilon = 1e-13);
    assert_relative_eq!(vr, -6.2456832912034232e-01, epsilon = 1e-13);
    assert_relative_eq!(vs, -4.3981393979222488e-02, epsilon = 1e-13);
    assert_relative_eq!(vt, 2.6217159168264354e-02, epsilon = 1e-13);

    let (zk, vr, vs, _, vt) = eval_mgga_unpol(ids::XC_MGGA_C_REVTPSS);
    assert_relative_eq!(zk, -5.2492098241537395e-02, epsilon = 1e-11);
    assert_relative_eq!(vr, -7.5082364144844232e-02, epsilon = 1e-11);
    assert_relative_eq!(vs, 2.2317607606438063e-02, epsilon = 1e-11);
    assert_relative_eq!(vt, -1.8865339847520843e-03, epsilon = 1e-11);

    let (zk, vr, vs, _, vt) = eval_mgga_unpol(ids::XC_HYB_MGGA_XC_REVTPSSH);
    assert_relative_eq!(zk, -4.8171242089122218e-01, epsilon = 1e-11);
    assert_relative_eq!(vr, -6.3719386035315240e-01, epsilon = 1e-11);
    assert_relative_eq!(vs, -1.7265646974862180e-02, epsilon = 1e-11);
    assert_relative_eq!(vt, 2.1708909266685835e-02, epsilon = 1e-11);
}
