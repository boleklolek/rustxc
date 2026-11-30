use approx::assert_relative_eq;
use rustxc::prelude::*;

#[test]
fn test_pw91_df_repo_point() {
    // df_repo: rhoa = 1.7, rhob = 1.7, sigmaaa = 1.7, sigmabb = 1.7
    // zk_total = -0.378095444846E+01 -> zk = zk_total / 3.4
    let func = Pw91Exchange::new(Spin::Polarized);
    let rho = [1.7, 1.7];
    let sigma = [1.7, 0.0, 1.7];
    let mut zk = [0.0];
    let mut vrho = [0.0, 0.0];
    let mut vsigma = [0.0, 0.0, 0.0];

    func.eval_exc_vxc(1, &rho, &sigma, Some(&mut zk), Some(&mut vrho), Some(&mut vsigma));

    let expected_zk = -3.7809544484555113 / 3.4;
    assert_relative_eq!(zk[0], expected_zk, epsilon = 1e-11);
    assert_relative_eq!(vrho[0], -1.477785919282487, epsilon = 1e-10);
    assert_relative_eq!(vrho[1], -1.477785919282487, epsilon = 1e-10);
    assert_relative_eq!(vsigma[0], -0.0018529932772308588, epsilon = 1e-11);
    assert_relative_eq!(vsigma[2], -0.0018529932772308588, epsilon = 1e-11);
}

#[test]
fn test_pw91_unpolarized_numerical_derivatives() {
    let func = Pw91Exchange::new(Spin::Unpolarized);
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
fn test_pw91_variants_consistency() {
    let variants = [
        Pw91Exchange::new(Spin::Unpolarized),
        Pw91Exchange::new_mpw91(Spin::Unpolarized),
        Pw91Exchange::new_mod(Spin::Unpolarized),
    ];

    let h = 1e-6;
    let r = 0.6;
    let s = 0.25;

    for func in &variants {
        let mut zk = [0.0];
        let mut vrho = [0.0];
        let mut vsigma = [0.0];
        func.eval_exc_vxc(1, &[r], &[s], Some(&mut zk), Some(&mut vrho), Some(&mut vsigma));

        let mut zk_rp = [0.0];
        let mut zk_rm = [0.0];
        func.eval_exc(1, &[r + h], &[s], &mut zk_rp);
        func.eval_exc(1, &[r - h], &[s], &mut zk_rm);
        let num_vr = ((r + h) * zk_rp[0] - (r - h) * zk_rm[0]) / (2.0 * h);
        assert_relative_eq!(vrho[0], num_vr, epsilon = 1e-6);
    }
}
