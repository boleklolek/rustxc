use approx::assert_relative_eq;
use rustxc::prelude::*;

#[test]
fn test_r2scan_unpolarized_numerical_derivatives() {
    let func = R2scanExchange::new(Spin::Unpolarized);
    let h_r = 1e-6;
    let h_s = 1e-6;
    let h_t = 1e-6;

    let test_points = [
        (0.2, 0.05, 0.15),
        (0.8, 0.4, 0.9),
    ];

    for &(r, s, t) in &test_points {
        let mut zk = [0.0];
        let mut vrho = [0.0];
        let mut vsigma = [0.0];
        let mut vtau = [0.0];

        func.eval_exc_vxc(
            1,
            &[r],
            &[s],
            None,
            &[t],
            Some(&mut zk),
            Some(&mut vrho),
            Some(&mut vsigma),
            None,
            Some(&mut vtau),
        );

        // Test vrho = d(e) / d(rho)
        let mut zk_rp = [0.0];
        let mut zk_rm = [0.0];
        func.eval_exc(1, &[r + h_r], &[s], None, &[t], &mut zk_rp);
        func.eval_exc(1, &[r - h_r], &[s], None, &[t], &mut zk_rm);
        let e_rp = (r + h_r) * zk_rp[0];
        let e_rm = (r - h_r) * zk_rm[0];
        let num_vrho = (e_rp - e_rm) / (2.0 * h_r);
        assert_relative_eq!(vrho[0], num_vrho, epsilon = 1e-5);

        // Test vsigma = d(e) / d(sigma)
        let mut zk_sp = [0.0];
        let mut zk_sm = [0.0];
        func.eval_exc(1, &[r], &[s + h_s], None, &[t], &mut zk_sp);
        func.eval_exc(1, &[r], &[s - h_s], None, &[t], &mut zk_sm);
        let e_sp = r * zk_sp[0];
        let e_sm = r * zk_sm[0];
        let num_vsigma = (e_sp - e_sm) / (2.0 * h_s);
        assert_relative_eq!(vsigma[0], num_vsigma, epsilon = 1e-5);

        // Test vtau = d(e) / d(tau)
        let mut zk_tp = [0.0];
        let mut zk_tm = [0.0];
        func.eval_exc(1, &[r], &[s], None, &[t + h_t], &mut zk_tp);
        func.eval_exc(1, &[r], &[s], None, &[t - h_t], &mut zk_tm);
        let e_tp = r * zk_tp[0];
        let e_tm = r * zk_tm[0];
        let num_vtau = (e_tp - e_tm) / (2.0 * h_t);
        assert_relative_eq!(vtau[0], num_vtau, epsilon = 1e-5);
    }
}

#[test]
fn test_r2scan_polarized_numerical_derivatives() {
    let func = R2scanExchange::new(Spin::Polarized);
    let h_r = 1e-6;

    let (ra, rb) = (0.35, 0.15);
    let (saa, sab, sbb) = (0.1, 0.02, 0.06);
    let (ta, tb) = (0.2, 0.1);

    let rho = [ra, rb];
    let sigma = [saa, sab, sbb];
    let tau = [ta, tb];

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

    // Perturb rho_alpha
    let mut zk_rap = [0.0];
    let mut zk_ram = [0.0];
    func.eval_exc(1, &[ra + h_r, rb], &sigma, None, &tau, &mut zk_rap);
    func.eval_exc(1, &[ra - h_r, rb], &sigma, None, &tau, &mut zk_ram);
    let e_rap = (ra + h_r + rb) * zk_rap[0];
    let e_ram = (ra - h_r + rb) * zk_ram[0];
    let num_vra = (e_rap - e_ram) / (2.0 * h_r);
    assert_relative_eq!(vrho[0], num_vra, epsilon = 1e-5);
}
