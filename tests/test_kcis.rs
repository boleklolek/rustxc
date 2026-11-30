use approx::assert_relative_eq;
use rustxc::mgga::KcisCorrelation;
use rustxc::registry::{create_functional, FunctionalInstance};
use rustxc::traits::MggaFunctional;
use rustxc::types::Spin;

#[test]
fn test_kcis_unpolarized() {
    let func = KcisCorrelation::new(Spin::Unpolarized);
    let rho = [0.1];
    let sigma = [0.02];
    let tau = [0.15];
    let mut zk = [0.0];
    let mut vrho = [0.0];
    let mut vsigma = [0.0];
    let mut vtau = [0.0];

    func.eval_exc_vxc(
        1,
        &rho,
        &sigma,
        None,
        &tau,
        Some(&mut zk),
        Some(&mut vrho),
        Some(&mut vsigma),
        None,
        Some(&mut vtau),
    );

    let ref_zk = -3.8947257427190851e-02;
    let ref_vrho = -6.2423295874230102e-02;
    let ref_vsigma = 4.4598363083650928e-02;
    let ref_vtau = -1.8776868924116987e-03;

    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-12);
    assert_relative_eq!(vrho[0], ref_vrho, epsilon = 1e-11);
    assert_relative_eq!(vsigma[0], ref_vsigma, epsilon = 1e-11);
    assert_relative_eq!(vtau[0], ref_vtau, epsilon = 1e-11);
}

#[test]
fn test_kcis_polarized() {
    let func = KcisCorrelation::new(Spin::Polarized);
    let rho = [0.06, 0.04];
    let sigma = [0.015, 0.005, 0.008];
    let tau = [0.09, 0.06];
    let mut zk = [0.0];
    let mut vrho = [0.0, 0.0];
    let mut vsigma = [0.0, 0.0, 0.0];
    let mut vtau = [0.0, 0.0];

    func.eval_exc_vxc(
        1,
        &rho,
        &sigma,
        None,
        &tau,
        Some(&mut zk),
        Some(&mut vrho),
        Some(&mut vsigma),
        None,
        Some(&mut vtau),
    );

    let ref_zk = -3.2461676315091829e-02;
    let ref_vrho = [-5.2199077283226487e-02, -6.5351261220673029e-02];
    let ref_vsigma = [
        3.6999136830798536e-02,
        5.0123775937813385e-02,
        3.7561625114625824e-02,
    ];
    let ref_vtau = [-3.2475016164639791e-03, -3.1109364463481125e-03];

    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-12);
    assert_relative_eq!(vrho[0], ref_vrho[0], epsilon = 1e-11);
    assert_relative_eq!(vrho[1], ref_vrho[1], epsilon = 1e-11);
    assert_relative_eq!(vsigma[0], ref_vsigma[0], epsilon = 1e-11);
    assert_relative_eq!(vsigma[1], ref_vsigma[1], epsilon = 1e-11);
    assert_relative_eq!(vsigma[2], ref_vsigma[2], epsilon = 1e-11);
    assert_relative_eq!(vtau[0], ref_vtau[0], epsilon = 1e-11);
    assert_relative_eq!(vtau[1], ref_vtau[1], epsilon = 1e-11);
}

#[test]
fn test_kcis_hybrids_unlocked() {
    // Check that XC_HYB_MGGA_XC_B0KCIS (563) is successfully instantiated and computed
    let func = create_functional(563, Spin::Unpolarized).expect("B0KCIS (563) must be instantiable");
    if let FunctionalInstance::Mgga(mgga) = func {
        let rho = [0.1];
        let sigma = [0.02];
        let tau = [0.15];
        let mut zk = [0.0];
        mgga.eval_exc(1, &rho, &sigma, None, &tau, &mut zk);

        let ref_zk = -3.1031891729685179e-01;
        assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-11);
    } else {
        panic!("B0KCIS must be an Mgga functional instance");
    }

    // Check the other 4 hybrids based on KCIS can be instantiated
    assert!(create_functional(566, Spin::Unpolarized).is_some(), "MPW1KCIS (566) instantiable");
    assert!(create_functional(567, Spin::Unpolarized).is_some(), "MPWKCIS1K (567) instantiable");
    assert!(create_functional(568, Spin::Unpolarized).is_some(), "PBE1KCIS (568) instantiable");
    assert!(create_functional(569, Spin::Unpolarized).is_some(), "TPSS1KCIS (569) instantiable");
}
