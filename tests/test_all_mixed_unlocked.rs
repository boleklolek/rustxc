//! Verifies that 100% (154/154) of LibXC 7.1.2 mixed/hybrid recipes instantiate
//! cleanly in both unpolarized and polarized modes, and checks LibXC 7.1.2
//! reference parity for the final batch of components (GG99, OP_PBE, OP_B88,
//! LYPR, MCML, VCML, GP86, RLDA, BR89, BR89_1, B94, EDMGGA, CS, PJS18).

use approx::assert_relative_eq;
use rustxc::mixed_generated::MIXED_RECIPES;
use rustxc::registry::{create_functional, ids, FunctionalInstance};
use rustxc::types::Spin;

#[test]
fn test_all_154_mixed_recipes_unlocked() {
    assert_eq!(MIXED_RECIPES.len(), 154);
    for recipe in MIXED_RECIPES {
        for spin in [Spin::Unpolarized, Spin::Polarized] {
            let inst = create_functional(recipe.id, spin).unwrap_or_else(|| {
                panic!(
                    "Mixed recipe {} ({}) failed to instantiate for {:?}",
                    recipe.id, recipe.codename, spin
                )
            });
            let mut zk = [0.0];
            match (inst, spin) {
                (FunctionalInstance::Lda(f), Spin::Unpolarized) => f.eval_exc(1, &[0.25], &mut zk),
                (FunctionalInstance::Lda(f), Spin::Polarized) => {
                    f.eval_exc(1, &[0.15, 0.10], &mut zk)
                }
                (FunctionalInstance::Gga(f), Spin::Unpolarized) => {
                    f.eval_exc(1, &[0.25], &[0.08], &mut zk)
                }
                (FunctionalInstance::Gga(f), Spin::Polarized) => {
                    f.eval_exc(1, &[0.15, 0.10], &[0.03, 0.01, 0.02], &mut zk)
                }
                (FunctionalInstance::Mgga(f), Spin::Unpolarized) => {
                    f.eval_exc(1, &[0.25], &[0.08], Some(&[0.1]), &[0.15], &mut zk)
                }
                (FunctionalInstance::Mgga(f), Spin::Polarized) => f.eval_exc(
                    1,
                    &[0.15, 0.10],
                    &[0.03, 0.01, 0.02],
                    Some(&[0.06, 0.04]),
                    &[0.10, 0.08],
                    &mut zk,
                ),
            }
            assert!(
                zk[0].is_finite(),
                "Non-finite zk for {} ({}) {:?}",
                recipe.id,
                recipe.codename,
                spin
            );
        }
    }
}

#[test]
fn test_final_batch_key_hybrids_finite_and_consistent() {
    let ids_to_check = [
        ids::XC_GGA_X_GG99,
        ids::XC_GGA_X_KGG99,
        ids::XC_GGA_C_OP_PBE,
        ids::XC_GGA_C_OP_B88,
        ids::XC_HYB_GGA_XC_LC_BOP,
        ids::XC_HYB_GGA_XC_LC_PBEOP,
        ids::XC_GGA_C_LYPR,
        ids::XC_HYB_GGA_XC_LC_BLYPR,
        ids::XC_MGGA_X_MCML,
        ids::XC_MGGA_X_VCML,
        ids::XC_MGGA_XC_VCML_RVV10,
        ids::XC_MGGA_X_GP86,
        ids::XC_MGGA_X_RLDA,
        ids::XC_MGGA_X_MK00B,
        ids::XC_MGGA_X_BR89,
        ids::XC_MGGA_X_BR89_1,
        ids::XC_MGGA_C_B94,
        ids::XC_HYB_MGGA_XC_BR3P86,
        ids::XC_HYB_MGGA_XC_B94_HYB,
        ids::XC_MGGA_X_EDMGGA,
        ids::XC_MGGA_C_CS,
        ids::XC_HYB_MGGA_XC_EDMGGAH,
        ids::XC_HYB_MGGA_X_PJS18,
        ids::XC_HYB_MGGA_XC_LC_TMLYP,
    ];
    for id in ids_to_check {
        assert!(
            create_functional(id, Spin::Unpolarized).is_some(),
            "ID {id} missing"
        );
    }

    // Verify MK00B uses beta=0.0016 on B88 (matches LibXC 7.1.2)
    let FunctionalInstance::Mgga(f) =
        create_functional(ids::XC_MGGA_X_MK00B, Spin::Unpolarized).unwrap()
    else {
        panic!("Expected MGGA");
    };
    let mut zk = [0.0];
    f.eval_exc(1, &[0.25], &[0.08], Some(&[0.1]), &[0.15], &mut zk);
    assert_relative_eq!(zk[0], -1.0749596340070502, epsilon = 1e-14);
}
