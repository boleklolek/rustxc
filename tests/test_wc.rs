use approx::assert_relative_eq;
use rustxc::gga::WcExchange;
use rustxc::registry::{create_functional, FunctionalInstance};
use rustxc::traits::GgaFunctional;
use rustxc::types::Spin;

#[test]
fn test_wc_unpolarized() {
    let func = WcExchange::new(Spin::Unpolarized);
    let rho = [0.1];
    let sigma = [0.02];
    let mut zk = [0.0];
    let mut vrho = [0.0];
    let mut vsigma = [0.0];

    func.eval_exc_vxc(
        1,
        &rho,
        &sigma,
        Some(&mut zk),
        Some(&mut vrho),
        Some(&mut vsigma),
    );

    // Reference values computed from LibXC 7.1.2 (XC_GGA_X_WC)
    let ref_zk = -0.35854401696711335;
    let ref_vrho = -0.44171630635581693;
    let ref_vsigma = -0.06814196800062654;

    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-12);
    assert_relative_eq!(vrho[0], ref_vrho, epsilon = 1e-12);
    assert_relative_eq!(vsigma[0], ref_vsigma, epsilon = 1e-12);
}

#[test]
fn test_wc_polarized() {
    let func = WcExchange::new(Spin::Polarized);
    let rho = [0.06, 0.04];
    let sigma = [0.015, 0.005, 0.008];
    let mut zk = [0.0];
    let mut vrho = [0.0, 0.0];
    let mut vsigma = [0.0, 0.0, 0.0];

    func.eval_exc_vxc(
        1,
        &rho,
        &sigma,
        Some(&mut zk),
        Some(&mut vrho),
        Some(&mut vsigma),
    );

    // Reference values computed from LibXC 7.1.2 (XC_GGA_X_WC)
    let ref_zk = -0.3762376708382619;
    let ref_vrho0 = -0.4642140153582957;
    let ref_vrho1 = -0.4033721289339451;
    let ref_vsigma0 = -0.0878406503393557;
    let ref_vsigma1 = 0.0;
    let ref_vsigma2 = -0.12485956340649121;

    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-12);
    assert_relative_eq!(vrho[0], ref_vrho0, epsilon = 1e-12);
    assert_relative_eq!(vrho[1], ref_vrho1, epsilon = 1e-12);
    assert_relative_eq!(vsigma[0], ref_vsigma0, epsilon = 1e-12);
    assert_relative_eq!(vsigma[1], ref_vsigma1, epsilon = 1e-12);
    assert_relative_eq!(vsigma[2], ref_vsigma2, epsilon = 1e-12);
}

#[test]
fn test_b1wc_unlocked() {
    // XC_HYB_GGA_XC_B1WC has ID 412
    let inst = create_functional(412, Spin::Unpolarized);
    assert!(inst.is_some(), "B1WC (412) must be instantiable now");
    if let Some(FunctionalInstance::Gga(func)) = inst {
        let rho = [0.1];
        let sigma = [0.02];
        let mut zk = [0.0];
        let mut vrho = [0.0];
        let mut vsigma = [0.0];
        func.eval_exc_vxc(1, &rho, &sigma, Some(&mut zk), Some(&mut vrho), Some(&mut vsigma));
        assert!(zk[0] < 0.0);
    } else {
        panic!("B1WC must instantiate as a GGA FunctionalInstance");
    }
}
