use approx::assert_relative_eq;
use rustxc::prelude::*;

#[test]
fn test_pbe_c_unpolarized_numerical_derivatives() {
    let func = PbeCorrelation::new(Spin::Unpolarized);
    let h_r = 1e-6;
    let h_s = 1e-6;

    let test_points = [
        (0.05, 0.01),
        (0.2, 0.08),
        (0.8, 0.5),
        (1.5, 1.2),
    ];

    for &(r, s) in &test_points {
        let mut zk = [0.0];
        let mut vrho = [0.0];
        let mut vsigma = [0.0];

        func.eval_exc_vxc(
            1,
            &[r],
            &[s],
            Some(&mut zk),
            Some(&mut vrho),
            Some(&mut vsigma),
        );

        // e(rho, sigma) = rho * zk
        // Test vrho = d(e) / d(rho)
        let mut zk_rp = [0.0];
        let mut zk_rm = [0.0];
        func.eval_exc(1, &[r + h_r], &[s], &mut zk_rp);
        func.eval_exc(1, &[r - h_r], &[s], &mut zk_rm);
        let e_rp = (r + h_r) * zk_rp[0];
        let e_rm = (r - h_r) * zk_rm[0];
        let num_vrho = (e_rp - e_rm) / (2.0 * h_r);

        assert_relative_eq!(vrho[0], num_vrho, epsilon = 1e-5);

        // Test vsigma = d(e) / d(sigma)
        let mut zk_sp = [0.0];
        let mut zk_sm = [0.0];
        func.eval_exc(1, &[r], &[s + h_s], &mut zk_sp);
        func.eval_exc(1, &[r], &[s - h_s], &mut zk_sm);
        let e_sp = r * zk_sp[0];
        let e_sm = r * zk_sm[0];
        let num_vsigma = (e_sp - e_sm) / (2.0 * h_s);

        assert_relative_eq!(vsigma[0], num_vsigma, epsilon = 1e-6);
    }
}

#[test]
fn test_pbe_c_polarized_numerical_derivatives() {
    let func = PbeCorrelation::new(Spin::Polarized);
    let h_r = 1e-6;
    let h_s = 1e-6;

    let (ra, rb) = (0.35, 0.15);
    let (saa, sab, sbb) = (0.2, 0.05, 0.1);

    let rho = [ra, rb];
    let sigma = [saa, sab, sbb];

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

    // Perturb rho_alpha
    let mut zk_rap = [0.0];
    let mut zk_ram = [0.0];
    func.eval_exc(1, &[ra + h_r, rb], &sigma, &mut zk_rap);
    func.eval_exc(1, &[ra - h_r, rb], &sigma, &mut zk_ram);
    let e_rap = (ra + h_r + rb) * zk_rap[0];
    let e_ram = (ra - h_r + rb) * zk_ram[0];
    let num_vra = (e_rap - e_ram) / (2.0 * h_r);
    assert_relative_eq!(vrho[0], num_vra, epsilon = 1e-5);

    // Perturb rho_beta
    let mut zk_rbp = [0.0];
    let mut zk_rbm = [0.0];
    func.eval_exc(1, &[ra, rb + h_r], &sigma, &mut zk_rbp);
    func.eval_exc(1, &[ra, rb - h_r], &sigma, &mut zk_rbm);
    let e_rbp = (ra + rb + h_r) * zk_rbp[0];
    let e_rbm = (ra + rb - h_r) * zk_rbm[0];
    let num_vrb = (e_rbp - e_rbm) / (2.0 * h_r);
    assert_relative_eq!(vrho[1], num_vrb, epsilon = 1e-5);

    // Perturb sigma_alpha_alpha
    let mut zk_sap = [0.0];
    let mut zk_sam = [0.0];
    func.eval_exc(1, &rho, &[saa + h_s, sab, sbb], &mut zk_sap);
    func.eval_exc(1, &rho, &[saa - h_s, sab, sbb], &mut zk_sam);
    let e_sap = (ra + rb) * zk_sap[0];
    let e_sam = (ra + rb) * zk_sam[0];
    let num_vsaa = (e_sap - e_sam) / (2.0 * h_s);
    assert_relative_eq!(vsigma[0], num_vsaa, epsilon = 1e-6);
}
