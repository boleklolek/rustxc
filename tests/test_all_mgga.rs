use rustxc::catalog_generated::ALL_FUNCTIONALS;
use rustxc::prelude::*;

#[test]
fn test_all_mgga_functionals_instantiate_and_evaluate() {
    let rho_u = [0.2, 0.5, 0.02];
    let sigma_u = [0.04, 0.25, 0.0005];
    let lapl_u = [0.1, 0.3, 0.01];
    let tau_u = [0.15, 0.45, 0.015];

    let rho_p = [0.1, 0.2, 0.5, 0.1, 0.01, 0.005];
    let sigma_p = [0.03, 0.01, 0.06, 0.3, 0.05, 0.04, 0.0003, 0.0001, 0.00007];
    let lapl_p = [0.1, 0.2, 0.3, 0.05, 0.01, 0.005];
    let tau_p = [0.05, 0.12, 0.4, 0.06, 0.005, 0.002];

    let mut mgga_count = 0usize;
    let mut total_count = 0usize;

    for info in ALL_FUNCTIONALS.iter() {
        let id = info.id;
        let inst = create_functional(id, Spin::Unpolarized)
            .unwrap_or_else(|| panic!("Functional {} ({}) not implemented", id, info.codename));
        total_count += 1;

        if matches!(info.family, Family::Mgga | Family::HybMgga) {
            mgga_count += 1;
            let FunctionalInstance::Mgga(f_u) = inst else {
                panic!("MGGA functional {} ({}) did not return Mgga instance", id, info.codename);
            };
            let mut zk_u = [0.0; 3];
            let mut vr_u = [0.0; 3];
            let mut vs_u = [0.0; 3];
            let mut vl_u = [0.0; 3];
            let mut vt_u = [0.0; 3];
            f_u.eval_exc_vxc(
                3,
                &rho_u,
                &sigma_u,
                Some(&lapl_u),
                &tau_u,
                Some(&mut zk_u),
                Some(&mut vr_u),
                Some(&mut vs_u),
                Some(&mut vl_u),
                Some(&mut vt_u),
            );
            for i in 0..3 {
                assert!(zk_u[i].is_finite(), "unpol zk NaN/inf for {} ({})", id, info.codename);
                assert!(vr_u[i].is_finite(), "unpol vrho NaN/inf for {} ({})", id, info.codename);
                assert!(vs_u[i].is_finite(), "unpol vsigma NaN/inf for {} ({})", id, info.codename);
                assert!(vl_u[i].is_finite(), "unpol vlapl NaN/inf for {} ({})", id, info.codename);
                assert!(vt_u[i].is_finite(), "unpol vtau NaN/inf for {} ({})", id, info.codename);
            }

            let FunctionalInstance::Mgga(f_p) = create_functional(id, Spin::Polarized)
                .unwrap_or_else(|| panic!("Polarized {} ({}) missing", id, info.codename))
            else {
                panic!("Polarized MGGA {} did not return Mgga", id);
            };
            let mut zk_p = [0.0; 3];
            let mut vr_p = [0.0; 6];
            let mut vs_p = [0.0; 9];
            let mut vl_p = [0.0; 6];
            let mut vt_p = [0.0; 6];
            f_p.eval_exc_vxc(
                3,
                &rho_p,
                &sigma_p,
                Some(&lapl_p),
                &tau_p,
                Some(&mut zk_p),
                Some(&mut vr_p),
                Some(&mut vs_p),
                Some(&mut vl_p),
                Some(&mut vt_p),
            );
            for v in zk_p
                .iter()
                .chain(vr_p.iter())
                .chain(vs_p.iter())
                .chain(vl_p.iter())
                .chain(vt_p.iter())
            {
                assert!(v.is_finite(), "pol NaN/inf for {} ({})", id, info.codename);
            }
        }
    }

    assert!(mgga_count >= 240, "Expected >= 240 MGGA/HYB_MGGA functionals, got {}", mgga_count);
    assert_eq!(total_count, ALL_FUNCTIONALS.len(), "Expected 100% catalog coverage");
}
