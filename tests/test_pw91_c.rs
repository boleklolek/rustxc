use approx::assert_relative_eq;
use rustxc::prelude::*;

#[test]
fn test_pw91_c_df_repo_point() {
    // df_repo point 1: rhoa = 1.7, rhob = 1.7, sigmaaa = sigmabb = sigmaab = 0.81e-11
    // zk_total = -0.277344423214E+00 -> zk = zk_total / 3.4
    let func = Pw91Correlation::new(Spin::Polarized);
    let rho = [1.7, 1.7];
    let sigma = [0.81e-11, 0.81e-11, 0.81e-11];
    let mut zk = [0.0];
    let mut vrho = [0.0, 0.0];
    let mut vsigma = [0.0, 0.0, 0.0];

    func.eval_exc_vxc(1, &rho, &sigma, Some(&mut zk), Some(&mut vrho), Some(&mut vsigma));

    let expected_zk = -0.2773444232139957 / 3.4;
    assert_relative_eq!(zk[0], expected_zk, epsilon = 1e-11);
    assert_relative_eq!(vrho[0], -0.0902549628505, epsilon = 1e-8);
    assert_relative_eq!(vrho[1], -0.0902549628505, epsilon = 1e-8);
    println!("vsigma[0]: {}, target: 0.000973880560793", vsigma[0]);
    assert_relative_eq!(vsigma[0], 0.000973880560793, epsilon = 1e-5);
}

#[test]
fn test_pw91_c_unpolarized_numerical_derivatives() {
    let func = Pw91Correlation::new(Spin::Unpolarized);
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
fn test_pw91_c_polarized_numerical_derivatives() {
    let func = Pw91Correlation::new(Spin::Polarized);
    let h = 1e-6;

    let points = [
        (0.3, 0.2, 0.05, 0.01, 0.04),
        (0.6, 0.4, 0.2, 0.05, 0.15),
    ];

    for &(ra, rb, sa, sab, sb) in &points {
        let rho = [ra, rb];
        let sigma = [sa, sab, sb];
        let mut zk = [0.0];
        let mut vrho = [0.0, 0.0];
        let mut vsigma = [0.0, 0.0, 0.0];

        func.eval_exc_vxc(1, &rho, &sigma, Some(&mut zk), Some(&mut vrho), Some(&mut vsigma));

        // Perturb ra:
        let mut zk_rap = [0.0];
        let mut zk_ram = [0.0];
        func.eval_exc(1, &[ra + h, rb], &sigma, &mut zk_rap);
        func.eval_exc(1, &[ra - h, rb], &sigma, &mut zk_ram);
        let num_vra = ((ra + h + rb) * zk_rap[0] - (ra - h + rb) * zk_ram[0]) / (2.0 * h);
        assert_relative_eq!(vrho[0], num_vra, epsilon = 1e-6);

        // Perturb rb:
        let mut zk_rbp = [0.0];
        let mut zk_rbm = [0.0];
        func.eval_exc(1, &[ra, rb + h], &sigma, &mut zk_rbp);
        func.eval_exc(1, &[ra, rb - h], &sigma, &mut zk_rbm);
        let num_vrb = ((ra + rb + h) * zk_rbp[0] - (ra + rb - h) * zk_rbm[0]) / (2.0 * h);
        assert_relative_eq!(vrho[1], num_vrb, epsilon = 1e-6);
    }
}
