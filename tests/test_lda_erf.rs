use approx::assert_relative_eq;
use rustxc::lda::ErfLdaExchange;
use rustxc::traits::LdaFunctional;
use rustxc::types::Spin;

#[test]
fn test_lda_x_erf_unpolarized() {
    let func = ErfLdaExchange::with_omega(Spin::Unpolarized, 0.3);
    let rho = [0.15];
    let mut zk = [0.0];
    let mut vrho = [0.0];

    func.eval_exc_vxc(1, &rho, Some(&mut zk), Some(&mut vrho));

    // Reference from LibXC 7.1.2
    let ref_zk = -0.24901322353439362;
    let ref_vrho = -0.371395300521684;

    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-12);
    assert_relative_eq!(vrho[0], ref_vrho, epsilon = 1e-12);
}

#[test]
fn test_lda_x_erf_polarized() {
    let func = ErfLdaExchange::with_omega(Spin::Polarized, 0.3);
    let rho = [0.1, 0.05];
    let mut zk = [0.0];
    let mut vrho = [0.0, 0.0];

    func.eval_exc_vxc(1, &rho, Some(&mut zk), Some(&mut vrho));

    // Reference from LibXC 7.1.2
    let ref_zk = -0.2584734740312648;
    let ref_vrho_a = -0.42246017557488313;
    let ref_vrho_b = -0.3077717066321999;

    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-12);
    assert_relative_eq!(vrho[0], ref_vrho_a, epsilon = 1e-12);
    assert_relative_eq!(vrho[1], ref_vrho_b, epsilon = 1e-12);
}
