//! Functional registry and lookup by LibXC identifier or name

use crate::gga::{Becke88Exchange, LypCorrelation, PbeCorrelation, PbeExchange};
use crate::lda::{Pw92Correlation, SlaterExchange};
use crate::types::{FunctionalInfo, Spin};

pub enum FunctionalInstance {
    Lda(Box<dyn crate::traits::LdaFunctional>),
    Gga(Box<dyn crate::traits::GgaFunctional>),
}

/// Known functional identifiers in LibXC
pub mod ids {
    pub const XC_LDA_X: i32 = 1;
    pub const XC_LDA_C_PW: i32 = 12;
    pub const XC_GGA_X_PBE: i32 = 101;
    pub const XC_GGA_X_B88: i32 = 106;
    pub const XC_GGA_C_PBE: i32 = 130;
    pub const XC_GGA_C_LYP: i32 = 131;
}

/// Returns the metadata `FunctionalInfo` for a given LibXC functional ID, if known.
pub fn get_info(id: i32) -> Option<&'static FunctionalInfo> {
    match id {
        ids::XC_LDA_X => Some(&crate::lda::slater::SLATER_INFO),
        ids::XC_LDA_C_PW => Some(&crate::lda::pw92::PW92_INFO),
        ids::XC_GGA_X_PBE => Some(&crate::gga::pbe::PBE_X_INFO),
        ids::XC_GGA_X_B88 => Some(&crate::gga::b88::B88_INFO),
        ids::XC_GGA_C_PBE => Some(&crate::gga::pbe_c::PBE_C_INFO),
        ids::XC_GGA_C_LYP => Some(&crate::gga::lyp::LYP_INFO),
        _ => None,
    }
}

/// Instantiates a functional by its LibXC ID
pub fn create_functional(id: i32, spin: Spin) -> Option<FunctionalInstance> {
    match id {
        ids::XC_LDA_X => Some(FunctionalInstance::Lda(Box::new(SlaterExchange::new(spin)))),
        ids::XC_LDA_C_PW => Some(FunctionalInstance::Lda(Box::new(Pw92Correlation::new(spin)))),
        ids::XC_GGA_X_PBE => Some(FunctionalInstance::Gga(Box::new(PbeExchange::new(spin)))),
        ids::XC_GGA_X_B88 => Some(FunctionalInstance::Gga(Box::new(Becke88Exchange::new(spin)))),
        ids::XC_GGA_C_PBE => Some(FunctionalInstance::Gga(Box::new(PbeCorrelation::new(spin)))),
        ids::XC_GGA_C_LYP => Some(FunctionalInstance::Gga(Box::new(LypCorrelation::new(spin)))),
        _ => None,
    }
}
