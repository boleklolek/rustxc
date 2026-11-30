use approx::assert_relative_eq;
use rustxc::prelude::*;

#[test]
fn test_optx_libxc_nitrogen_point() {
    let func = OptxExchange::new(Spin::Polarized);
    let rho = [89.544428436703157, 89.542248588272528];
    let sigma = [1.5642151225628094e+06, 0.0, 1.5652679948654694e+06];
    let mut zk = [0.0];
    let mut vrho = [0.0, 0.0];
    let mut vsigma = [0.0, 0.0, 0.0];

    func.eval_exc_vxc(1, &rho, &sigma, Some(&mut zk), Some(&mut vrho), Some(&mut vsigma));

    assert_relative_eq!(zk[0], -4.396998818410679, epsilon = 1e-12);
    assert_relative_eq!(vrho[0], -5.764155850797286, epsilon = 1e-11);
    assert_relative_eq!(vrho[1], -5.764012038196842, epsilon = 1e-11);
    assert_relative_eq!(vsigma[0], -2.114827897632991e-06, epsilon = 1e-14);
    assert_relative_eq!(vsigma[2], -2.116198578502237e-06, epsilon = 1e-14);
}

#[test]
fn test_optx_unpolarized_numerical_derivatives() {
    let func = OptxExchange::new(Spin::Unpolarized);
    let h = 1e-6;

    let points = [
        (0.2, 0.05),
        (0.5, 0.2),
        (1.0, 0.8),
        (2.0, 1.5),
    ];

    for &(r, s) in &points {
        let mut zk = [0.0];
        let mut vrho = [0.0];
        let mut vsigma = [0.0];
        func.eval_exc_vxc(1, &[r], &[s], Some(&mut zk), Some(&mut vrho), Some(&mut vsigma));

        // Numerical d(e)/drho:
        let mut zk_rp = [0.0];
        let mut zk_rm = [0.0];
        func.eval_exc(1, &[r + h], &[s], &mut zk_rp);
        func.eval_exc(1, &[r - h], &[s], &mut zk_rm);
        let num_vr = ((r + h) * zk_rp[0] - (r - h) * zk_rm[0]) / (2.0 * h);
        assert_relative_eq!(vrho[0], num_vr, epsilon = 1e-6);

        // Numerical d(e)/dsigma:
        let mut zk_sp = [0.0];
        let mut zk_sm = [0.0];
        func.eval_exc(1, &[r], &[s + h], &mut zk_sp);
        func.eval_exc(1, &[r], &[s - h], &mut zk_sm);
        let num_vs = (r * zk_sp[0] - r * zk_sm[0]) / (2.0 * h);
        assert_relative_eq!(vsigma[0], num_vs, epsilon = 1e-6);
    }
}
