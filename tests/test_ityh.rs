use approx::assert_relative_eq;
use rustxc::gga::ItyhExchange;
use rustxc::traits::GgaFunctional;
use rustxc::types::Spin;

#[test]
fn test_ityh_unpolarized_nitrogen() {
    let func = ItyhExchange::new(Spin::Unpolarized);
    let rho = [179.0866770249757];
    let sigma = [6258966.057744224];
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

    // Reference values from LibXC 7.1.2
    let ref_zk = -4.204635722584239e+00;
    let ref_vrho = -5.275761923230889e+00;
    let ref_vsigma = -3.963929739543137e-06;

    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-12);
    assert_relative_eq!(vrho[0], ref_vrho, epsilon = 1e-12);
    assert_relative_eq!(vsigma[0], ref_vsigma, epsilon = 1e-12);
}

#[test]
fn test_ityh_polarized_nitrogen() {
    let func = ItyhExchange::new(Spin::Polarized);
    let rho = [89.54442844, 89.54224859];
    let sigma = [1564215.12256281, 1564741.47015797, 1565267.99486547];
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

    let ref_zk = -4.204635725913922e+00;
    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-10);
}

#[test]
fn test_ityh_optx_unpolarized() {
    let func = ItyhExchange::new_optx(Spin::Unpolarized);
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

    let ref_zk = -0.5005560299476091;
    let ref_vrho = -0.7526597735683411;
    let ref_vsigma = -0.023304518984572305;

    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-12);
    assert_relative_eq!(vrho[0], ref_vrho, epsilon = 1e-12);
    assert_relative_eq!(vsigma[0], ref_vsigma, epsilon = 1e-12);
}

#[test]
fn test_ityh_optx_polarized() {
    let func = ItyhExchange::new_optx(Spin::Polarized);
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

    let ref_zk = -0.5104937812132454;
    let ref_vrho0 = -0.8311757222406828;
    let ref_vrho1 = -0.6865896964099168;
    let ref_vsigma0 = -0.011544312644178262;
    let ref_vsigma1 = 0.0;
    let ref_vsigma2 = -0.007007756810782865;

    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-12);
    assert_relative_eq!(vrho[0], ref_vrho0, epsilon = 1e-12);
    assert_relative_eq!(vrho[1], ref_vrho1, epsilon = 1e-12);
    assert_relative_eq!(vsigma[0], ref_vsigma0, epsilon = 1e-12);
    assert_relative_eq!(vsigma[1], ref_vsigma1, epsilon = 1e-12);
    assert_relative_eq!(vsigma[2], ref_vsigma2, epsilon = 1e-12);
}

#[test]
fn test_ityh_pbe_unpolarized() {
    let func = ItyhExchange::new_pbe(Spin::Unpolarized);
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

    let ref_zk = -0.19880341070180085;
    let ref_vrho = -0.2899059648208246;
    let ref_vsigma = -0.030570615826009107;

    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-12);
    assert_relative_eq!(vrho[0], ref_vrho, epsilon = 1e-12);
    assert_relative_eq!(vsigma[0], ref_vsigma, epsilon = 1e-12);
}

#[test]
fn test_cam_o3lyp_unlocked() {
    use rustxc::registry::{create_functional, FunctionalInstance};
    // XC_HYB_GGA_XC_CAM_O3LYP has ID 395
    let inst = create_functional(395, Spin::Unpolarized);
    assert!(inst.is_some(), "CAM_O3LYP (395) must now be instantiable");
    if let Some(FunctionalInstance::Gga(func)) = inst {
        let rho = [0.1];
        let sigma = [0.02];
        let mut zk = [0.0];
        let mut vrho = [0.0];
        let mut vsigma = [0.0];
        func.eval_exc_vxc(1, &rho, &sigma, Some(&mut zk), Some(&mut vrho), Some(&mut vsigma));
        assert!(zk[0] < 0.0);
    } else {
        panic!("CAM_O3LYP must instantiate as GGA FunctionalInstance");
    }
}
