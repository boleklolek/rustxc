//! Functional registry and lookup by LibXC identifier or name

use crate::gga::{Becke88Exchange, LypCorrelation, PbeCorrelation, PbeExchange};
use crate::hybrids::{B3lypHybrid, Pbe0Hybrid};
use crate::lda::{Pw92Correlation, SlaterExchange, VwnCorrelation};
use crate::mgga::R2scanExchange;
use crate::types::{FunctionalInfo, Spin};

pub enum FunctionalInstance {
    Lda(Box<dyn crate::traits::LdaFunctional>),
    Gga(Box<dyn crate::traits::GgaFunctional>),
    Mgga(Box<dyn crate::traits::MggaFunctional>),
}

/// Known functional identifiers in LibXC
pub mod ids {
    pub const XC_LDA_X: i32 = 1;
    pub const XC_LDA_C_VWN: i32 = 7;
    pub const XC_LDA_C_VWN_RPA: i32 = 8;
    pub const XC_LDA_C_PW: i32 = 12;
    pub const XC_GGA_X_PBE: i32 = 101;
    pub const XC_GGA_X_B88: i32 = 106;
    pub const XC_GGA_X_PBE_SOL: i32 = 116;
    pub const XC_GGA_C_PBE: i32 = 130;
    pub const XC_GGA_C_LYP: i32 = 131;
    pub const XC_GGA_C_PBE_SOL: i32 = 133;
    pub const XC_HYB_GGA_XC_B3LYP: i32 = 402;
    pub const XC_HYB_GGA_XC_PBEH: i32 = 406;
    pub const XC_MGGA_X_R2SCAN: i32 = 497;
}

/// Returns the metadata `FunctionalInfo` for a given LibXC functional ID, if known.
pub fn get_info(id: i32) -> Option<&'static FunctionalInfo> {
    match id {
        ids::XC_LDA_X => Some(&crate::lda::slater::SLATER_INFO),
        ids::XC_LDA_C_VWN => Some(&crate::lda::vwn::VWN5_INFO),
        ids::XC_LDA_C_VWN_RPA => Some(&crate::lda::vwn::VWN_RPA_INFO),
        ids::XC_LDA_C_PW => Some(&crate::lda::pw92::PW92_INFO),
        ids::XC_GGA_X_PBE => Some(&crate::gga::pbe::PBE_X_INFO),
        ids::XC_GGA_X_B88 => Some(&crate::gga::b88::B88_INFO),
        ids::XC_GGA_X_PBE_SOL => Some(&crate::gga::pbe::PBESOL_X_INFO),
        ids::XC_GGA_C_PBE => Some(&crate::gga::pbe_c::PBE_C_INFO),
        ids::XC_GGA_C_LYP => Some(&crate::gga::lyp::LYP_INFO),
        ids::XC_GGA_C_PBE_SOL => Some(&crate::gga::pbe_c::PBESOL_C_INFO),
        ids::XC_HYB_GGA_XC_B3LYP => Some(&crate::hybrids::b3lyp::B3LYP_INFO),
        ids::XC_HYB_GGA_XC_PBEH => Some(&crate::hybrids::pbe0::PBE0_INFO),
        ids::XC_MGGA_X_R2SCAN => Some(&crate::mgga::r2scan::R2SCAN_X_INFO),
        _ => None,
    }
}

/// Instantiates a functional by its LibXC ID
pub fn create_functional(id: i32, spin: Spin) -> Option<FunctionalInstance> {
    match id {
        ids::XC_LDA_X => Some(FunctionalInstance::Lda(Box::new(SlaterExchange::new(spin)))),
        ids::XC_LDA_C_VWN => Some(FunctionalInstance::Lda(Box::new(VwnCorrelation::new(spin)))),
        ids::XC_LDA_C_VWN_RPA => Some(FunctionalInstance::Lda(Box::new(VwnCorrelation::new_rpa(spin)))),
        ids::XC_LDA_C_PW => Some(FunctionalInstance::Lda(Box::new(Pw92Correlation::new(spin)))),
        ids::XC_GGA_X_PBE => Some(FunctionalInstance::Gga(Box::new(PbeExchange::new(spin)))),
        ids::XC_GGA_X_B88 => Some(FunctionalInstance::Gga(Box::new(Becke88Exchange::new(spin)))),
        ids::XC_GGA_X_PBE_SOL => Some(FunctionalInstance::Gga(Box::new(PbeExchange::new_pbesol(spin)))),
        ids::XC_GGA_C_PBE => Some(FunctionalInstance::Gga(Box::new(PbeCorrelation::new(spin)))),
        ids::XC_GGA_C_LYP => Some(FunctionalInstance::Gga(Box::new(LypCorrelation::new(spin)))),
        ids::XC_GGA_C_PBE_SOL => Some(FunctionalInstance::Gga(Box::new(PbeCorrelation::new_pbesol(spin)))),
        ids::XC_HYB_GGA_XC_B3LYP => Some(FunctionalInstance::Gga(Box::new(B3lypHybrid::new(spin)))),
        ids::XC_HYB_GGA_XC_PBEH => Some(FunctionalInstance::Gga(Box::new(Pbe0Hybrid::new(spin)))),
        ids::XC_MGGA_X_R2SCAN => Some(FunctionalInstance::Mgga(Box::new(R2scanExchange::new(spin)))),
        _ => None,
    }
}
