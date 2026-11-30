use approx::assert_relative_eq;
use rustxc::gga::{PbeCorrelation, PbeintExchange};
use rustxc::registry::{create_functional, FunctionalInstance};
use rustxc::traits::GgaFunctional;
use rustxc::types::Spin;

#[test]
fn test_pbeint_x_unpolarized() {
    let func = PbeintExchange::new(Spin::Unpolarized);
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

    let ref_zk = -0.35304072818753446;
    let ref_vrho = -0.44358925764604884;
    let ref_vsigma = -0.0508719623824945;

    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-12);
    assert_relative_eq!(vrho[0], ref_vrho, epsilon = 1e-12);
    assert_relative_eq!(vsigma[0], ref_vsigma, epsilon = 1e-12);
}

#[test]
fn test_pbeint_c_unpolarized() {
    let func = PbeCorrelation::new_pbeint(Spin::Unpolarized);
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

    let ref_zk = -0.041629679637296274;
    let ref_vrho = -0.07111547135212896;
    let ref_vsigma = 0.047638098898014215;

    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-12);
    assert_relative_eq!(vrho[0], ref_vrho, epsilon = 1e-12);
    assert_relative_eq!(vsigma[0], ref_vsigma, epsilon = 1e-12);
}

#[test]
fn test_hpbeint_unlocked() {
    // XC_HYB_GGA_XC_HPBEINT has ID 472
    let inst = create_functional(472, Spin::Unpolarized);
    assert!(inst.is_some(), "HPBEINT (472) must be instantiable");
    if let Some(FunctionalInstance::Gga(func)) = inst {
        let rho = [0.1];
        let sigma = [0.02];
        let mut zk = [0.0];
        let mut vrho = [0.0];
        let mut vsigma = [0.0];
        func.eval_exc_vxc(1, &rho, &sigma, Some(&mut zk), Some(&mut vrho), Some(&mut vsigma));
        assert!(zk[0] < 0.0);
    } else {
        panic!("HPBEINT must instantiate as GGA FunctionalInstance");
    }
}
