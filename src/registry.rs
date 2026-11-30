//! Functional registry and lookup by LibXC identifier or name

use crate::gga::{Becke88Exchange, LypCorrelation, OptxExchange, P86Correlation, PbeCorrelation, PbeExchange, Pw91Correlation, Pw91Exchange, RpbeExchange, Vv10Correlation};
use crate::hybrids::{B3lypHybrid, CamB3lypHybrid, Hse06Hybrid, Pbe0Hybrid};
use crate::lda::{Pw92Correlation, PzCorrelation, SlaterExchange, ThomasFermiKinetic, VwnCorrelation};
use crate::mgga::{R2scanCorrelation, R2scanExchange, ScanCorrelation, ScanExchange, TpssCorrelation, TpssExchange};
use crate::types::{FunctionalInfo, Spin};

pub enum FunctionalInstance {
    Lda(Box<dyn crate::traits::LdaFunctional>),
    Gga(Box<dyn crate::traits::GgaFunctional>),
    Mgga(Box<dyn crate::traits::MggaFunctional>),
}

pub use crate::catalog_generated::ids;

/// Returns the metadata `FunctionalInfo` for a given LibXC functional ID, for ALL 702 functionals.
pub fn get_info(id: i32) -> Option<&'static FunctionalInfo> {
    crate::catalog_generated::lookup_info_by_id(id)
}

/// Returns the metadata `FunctionalInfo` by LibXC codename or name for ALL 702 functionals.
pub fn get_info_by_name(name: &str) -> Option<&'static FunctionalInfo> {
    crate::catalog_generated::lookup_info_by_name(name)
}

/// Instantiates a functional by its LibXC ID
pub fn create_functional(id: i32, spin: Spin) -> Option<FunctionalInstance> {
    match id {
        ids::XC_LDA_X => Some(FunctionalInstance::Lda(Box::new(SlaterExchange::new(spin)))),
        ids::XC_LDA_C_VWN => Some(FunctionalInstance::Lda(Box::new(VwnCorrelation::new(spin)))),
        ids::XC_LDA_C_VWN_RPA => Some(FunctionalInstance::Lda(Box::new(VwnCorrelation::new_rpa(spin)))),
        ids::XC_LDA_C_PZ => Some(FunctionalInstance::Lda(Box::new(PzCorrelation::new(spin)))),
        ids::XC_LDA_C_PW => Some(FunctionalInstance::Lda(Box::new(Pw92Correlation::new(spin)))),
        ids::XC_LDA_C_PW_MOD => Some(FunctionalInstance::Lda(Box::new(Pw92Correlation::new_mod(spin)))),
        ids::XC_LDA_C_OB_PW => Some(FunctionalInstance::Lda(Box::new(Pw92Correlation::new_ob(spin)))),
        ids::XC_LDA_C_PW_RPA => Some(FunctionalInstance::Lda(Box::new(Pw92Correlation::new_rpa(spin)))),
        ids::XC_LDA_C_UPW92 => Some(FunctionalInstance::Lda(Box::new(Pw92Correlation::new_upw92(spin)))),
        ids::XC_LDA_C_RPW92 => Some(FunctionalInstance::Lda(Box::new(Pw92Correlation::new_rpw92(spin)))),
        ids::XC_LDA_K_TF => Some(FunctionalInstance::Lda(Box::new(ThomasFermiKinetic::new(spin)))),
        ids::XC_GGA_X_PBE => Some(FunctionalInstance::Gga(Box::new(PbeExchange::new(spin)))),
        ids::XC_GGA_X_PBE_R => Some(FunctionalInstance::Gga(Box::new(PbeExchange::with_params(spin, 1.245, 0.2195149727645171)))),
        ids::XC_GGA_X_B88 => Some(FunctionalInstance::Gga(Box::new(Becke88Exchange::new(spin)))),
        ids::XC_GGA_X_OPTX => Some(FunctionalInstance::Gga(Box::new(OptxExchange::new(spin)))),
        ids::XC_GGA_X_PW91 => Some(FunctionalInstance::Gga(Box::new(Pw91Exchange::new(spin)))),
        ids::XC_GGA_X_MPW91 => Some(FunctionalInstance::Gga(Box::new(Pw91Exchange::new_mpw91(spin)))),
        ids::XC_GGA_X_PW91_MOD => Some(FunctionalInstance::Gga(Box::new(Pw91Exchange::new_mod(spin)))),
        ids::XC_GGA_X_PBE_SOL => Some(FunctionalInstance::Gga(Box::new(PbeExchange::new_pbesol(spin)))),
        ids::XC_GGA_X_ITYH => Some(FunctionalInstance::Gga(Box::new(crate::gga::ItyhExchange::new(spin)))),
        ids::XC_GGA_X_HJS_PBE => Some(FunctionalInstance::Gga(Box::new(crate::gga::HjsExchange::new_pbe(spin)))),
        ids::XC_GGA_X_HJS_PBE_SOL => Some(FunctionalInstance::Gga(Box::new(crate::gga::HjsExchange::new_pbe_sol(spin)))),
        ids::XC_GGA_X_HJS_B88 => Some(FunctionalInstance::Gga(Box::new(crate::gga::HjsExchange::new_b88(spin)))),
        ids::XC_GGA_X_HJS_B97X => Some(FunctionalInstance::Gga(Box::new(crate::gga::HjsExchange::new_b97x(spin)))),
        ids::XC_GGA_X_KT1 => Some(FunctionalInstance::Gga(Box::new(crate::gga::Kt1Exchange::new(spin)))),
        ids::XC_GGA_X_RPBE => Some(FunctionalInstance::Gga(Box::new(RpbeExchange::new(spin)))),
        ids::XC_GGA_C_PBE => Some(FunctionalInstance::Gga(Box::new(PbeCorrelation::new(spin)))),
        ids::XC_GGA_C_P86 => Some(FunctionalInstance::Gga(Box::new(P86Correlation::new(spin)))),
        ids::XC_GGA_C_P86_FT => Some(FunctionalInstance::Gga(Box::new(P86Correlation::new_ft(spin)))),
        ids::XC_GGA_C_PW91 => Some(FunctionalInstance::Gga(Box::new(Pw91Correlation::new(spin)))),
        ids::XC_GGA_C_LYP => Some(FunctionalInstance::Gga(Box::new(LypCorrelation::new(spin)))),
        ids::XC_GGA_C_PBE_SOL => Some(FunctionalInstance::Gga(Box::new(PbeCorrelation::new_pbesol(spin)))),
        ids::XC_GGA_XC_VV10 => Some(FunctionalInstance::Gga(Box::new(Vv10Correlation::new(spin)))),
        ids::XC_MGGA_X_TPSS => Some(FunctionalInstance::Mgga(Box::new(TpssExchange::new(spin)))),
        ids::XC_MGGA_C_TPSS => Some(FunctionalInstance::Mgga(Box::new(TpssCorrelation::new(spin)))),
        ids::XC_MGGA_X_SCAN => Some(FunctionalInstance::Mgga(Box::new(ScanExchange::new(spin)))),
        ids::XC_MGGA_C_SCAN => Some(FunctionalInstance::Mgga(Box::new(ScanCorrelation::new(spin)))),
        ids::XC_HYB_GGA_XC_B3LYP => Some(FunctionalInstance::Gga(Box::new(B3lypHybrid::new(spin)))),
        ids::XC_HYB_GGA_XC_CAM_B3LYP => Some(FunctionalInstance::Gga(Box::new(CamB3lypHybrid::new(spin)))),
        ids::XC_HYB_GGA_XC_PBEH => Some(FunctionalInstance::Gga(Box::new(Pbe0Hybrid::new(spin)))),
        ids::XC_HYB_GGA_XC_HSE06 => Some(FunctionalInstance::Gga(Box::new(Hse06Hybrid::new(spin)))),
        ids::XC_HYB_GGA_XC_HSE03 => Some(FunctionalInstance::Gga(Box::new(Hse06Hybrid::new_hse03(spin)))),
        ids::XC_MGGA_X_R2SCAN => Some(FunctionalInstance::Mgga(Box::new(R2scanExchange::new(spin)))),
        ids::XC_MGGA_C_R2SCAN => Some(FunctionalInstance::Mgga(Box::new(R2scanCorrelation::new(spin)))),
        ids::XC_MGGA_C_BC95 => Some(FunctionalInstance::Mgga(Box::new(crate::mgga::Bc95Correlation::new(spin)))),
        _ => {
            if let Some(recipe) = crate::mixed_generated::lookup_mixed_recipe(id) {
                let info = get_info(id).cloned().expect("FunctionalInfo exists for all 702 functionals");

                let mut components = Vec::with_capacity(recipe.components.len());
                for spec in recipe.components {
                    if let Some(comp_instance) = create_functional(spec.id, spin) {
                        components.push((spec.weight, comp_instance));
                    } else {
                        return None;
                    }
                }

                let mixed = crate::mixed::MixedFunctional::new(
                    info,
                    spin,
                    recipe.cam_omega,
                    recipe.cam_alpha,
                    recipe.cam_beta,
                    recipe.nlc_b,
                    recipe.nlc_c,
                    components,
                );

                match recipe.family {
                    crate::types::Family::Lda | crate::types::Family::HybLda => {
                        Some(FunctionalInstance::Lda(Box::new(mixed)))
                    }
                    crate::types::Family::Gga | crate::types::Family::HybGga => {
                        Some(FunctionalInstance::Gga(Box::new(mixed)))
                    }
                    crate::types::Family::Mgga | crate::types::Family::HybMgga => {
                        Some(FunctionalInstance::Mgga(Box::new(mixed)))
                    }
                }
            } else {
                None
            }
        }
    }
}
