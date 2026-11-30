use approx::assert_relative_eq;
use rustxc::mgga::Bc95Correlation;
use rustxc::traits::MggaFunctional;
use rustxc::types::Spin;

#[test]
fn test_bc95_unpolarized_nitrogen() {
    let func = Bc95Correlation::new(Spin::Unpolarized);
    let rho = [179.0866770249757];
    let sigma = [6258966.057744224];
    let tau = [4402.18044398944];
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

    let ref_zk = -5.688836639135335e-02;
    let ref_vrho = -7.831786755689392e-02;

    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-12);
    assert_relative_eq!(vrho[0], ref_vrho, epsilon = 1e-5);
}

#[test]
fn test_bc95_polarized_nitrogen() {
    let func = Bc95Correlation::new(Spin::Polarized);
    let rho = [89.54442844, 89.54224859];
    let sigma = [1564215.12256281, 1564741.47015797, 1565267.99486547];
    let tau = [2217.06757908, 2185.11286491];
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

    let ref_zk = -5.688837812680212e-02;
    let ref_vrho_a = -7.836640937086847e-02;
    let ref_vrho_b = -7.826929580218134e-02;

    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-10);
    assert_relative_eq!(vrho[0], ref_vrho_a, epsilon = 1e-5);
    assert_relative_eq!(vrho[1], ref_vrho_b, epsilon = 1e-5);
}
