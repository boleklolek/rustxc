use approx::assert_relative_eq;
use rustxc::prelude::*;

#[test]
fn test_p86_libxc_nitrogen_point() {
    let func = P86Correlation::new(Spin::Polarized);
    let rho = [89.544428436703157, 89.542248588272528];
    let sigma = [1.5642151225628094e+06, 1.5647414701579725e+06, 1.5652679948654694e+06];
    let mut zk = [0.0];
    let mut vrho = [0.0, 0.0];
    let mut vsigma = [0.0, 0.0, 0.0];

    func.eval_exc_vxc(1, &rho, &sigma, Some(&mut zk), Some(&mut vrho), Some(&mut vsigma));

    assert_relative_eq!(zk[0], -7.002435563778861e-02, epsilon = 1e-12);
    assert_relative_eq!(vrho[0], -1.297145330495868e-01, epsilon = 1e-11);
    assert_relative_eq!(vrho[1], -1.297162299222083e-01, epsilon = 1e-11);
    assert_relative_eq!(vsigma[0], 6.098774701212826e-07, epsilon = 1e-14);
    assert_relative_eq!(vsigma[1], 1.219754940242565e-06, epsilon = 1e-14);
    assert_relative_eq!(vsigma[2], 6.098774701212826e-07, epsilon = 1e-14);
}

#[test]
fn test_p86_unpolarized_numerical_derivatives() {
    let func = P86Correlation::new(Spin::Unpolarized);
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

#[test]
fn test_p86_variants_consistency() {
    let p86 = P86Correlation::new(Spin::Unpolarized);
    let p86_ft = P86Correlation::new_ft(Spin::Unpolarized);

    let rho = [0.5];
    let sigma = [0.2];
    let mut zk1 = [0.0];
    let mut zk2 = [0.0];

    p86.eval_exc(1, &rho, &sigma, &mut zk1);
    p86_ft.eval_exc(1, &rho, &sigma, &mut zk2);

    assert_relative_eq!(zk1[0], zk2[0], epsilon = 1e-4);
}

#[test]
fn test_p86vwn_unpolarized() {
    let func = P86Correlation::new_vwn(Spin::Unpolarized);
    let rho = [0.1];
    let sigma = [0.02];
    let mut zk = [0.0];
    let mut vrho = [0.0];
    let mut vsigma = [0.0];

    func.eval_exc_vxc(1, &rho, &sigma, Some(&mut zk), Some(&mut vrho), Some(&mut vsigma));

    let ref_zk = -0.04157398504410449;
    let ref_vrho = -0.07064082710762083;
    let ref_vsigma = 0.047037108765630414;

    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-12);
    assert_relative_eq!(vrho[0], ref_vrho, epsilon = 1e-11);
    assert_relative_eq!(vsigma[0], ref_vsigma, epsilon = 1e-11);
}
