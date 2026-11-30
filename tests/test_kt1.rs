use approx::assert_relative_eq;
use rustxc::gga::Kt1Exchange;
use rustxc::traits::GgaFunctional;
use rustxc::types::Spin;

#[test]
fn test_kt1_unpolarized_nitrogen() {
    let func = Kt1Exchange::new(Spin::Unpolarized);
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

    let ref_zk = -4.424659786898422e+00;
    let ref_vrho = -5.201867353397183e+00;
    let ref_vsigma = -7.486896233558249e-06;

    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-12);
    assert_relative_eq!(vrho[0], ref_vrho, epsilon = 1e-12);
    assert_relative_eq!(vsigma[0], ref_vsigma, epsilon = 1e-12);
}
