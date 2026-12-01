//! Functional registry and lookup by LibXC identifier or name

use crate::gga::{Becke88Exchange, LypCorrelation, OptxExchange, P86Correlation, PbeCorrelation, PbeExchange, Pw91Correlation, Pw91Exchange, RpbeExchange};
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
        ids::XC_LDA_C_VWN_1 => Some(FunctionalInstance::Lda(Box::new(VwnCorrelation::new_vwn1(spin)))),
        ids::XC_LDA_C_VWN_2 => Some(FunctionalInstance::Lda(Box::new(VwnCorrelation::new_vwn2(spin)))),
        ids::XC_LDA_C_VWN_3 => Some(FunctionalInstance::Lda(Box::new(VwnCorrelation::new_vwn3(spin)))),
        ids::XC_LDA_C_VWN_4 => Some(FunctionalInstance::Lda(Box::new(VwnCorrelation::new_vwn4(spin)))),
        ids::XC_LDA_C_PZ => Some(FunctionalInstance::Lda(Box::new(PzCorrelation::new(spin)))),
        ids::XC_LDA_C_PZ_MOD => Some(FunctionalInstance::Lda(Box::new(PzCorrelation::new_mod(spin)))),
        ids::XC_LDA_C_OB_PZ => Some(FunctionalInstance::Lda(Box::new(PzCorrelation::new_ob(spin)))),
        ids::XC_LDA_C_XALPHA => Some(FunctionalInstance::Lda(Box::new(crate::lda::LdaXScaled::new_xalpha(spin)))),
        ids::XC_LDA_X_RAE => Some(FunctionalInstance::Lda(Box::new(crate::lda::LdaXScaled::new_rae(spin)))),
        ids::XC_LDA_X_2D => Some(FunctionalInstance::Lda(Box::new(crate::lda::LdaX2d::new(spin)))),
        ids::XC_LDA_K_LP => Some(FunctionalInstance::Lda(Box::new(crate::lda::LdaKZp::new_lp(spin)))),
        ids::XC_LDA_K_ZLP => Some(FunctionalInstance::Lda(Box::new(crate::lda::LdaKZp::new_zlp(spin)))),
        ids::XC_LDA_C_LP96 => Some(FunctionalInstance::Lda(Box::new(crate::lda::LdaLp96::new_c_lp96(spin)))),
        ids::XC_LDA_C_LP96_B => Some(FunctionalInstance::Lda(Box::new(crate::lda::LdaLp96::new_c_lp96_b(spin)))),
        ids::XC_LDA_K_LP96 => Some(FunctionalInstance::Lda(Box::new(crate::lda::LdaLp96::new_k_lp96(spin)))),
        ids::XC_LDA_K_LP96_B => Some(FunctionalInstance::Lda(Box::new(crate::lda::LdaLp96::new_k_lp96_b(spin)))),
        ids::XC_LDA_X_SLOC => Some(FunctionalInstance::Lda(Box::new(crate::lda::LdaXSloc::new_sloc(spin)))),
        ids::XC_LDA_X_T_SLOC => Some(FunctionalInstance::Lda(Box::new(crate::lda::LdaXSloc::new_t_sloc(spin)))),
        ids::XC_LDA_X_REL => Some(FunctionalInstance::Lda(Box::new(crate::lda::LdaXRel::new(spin)))),
        ids::XC_LDA_X_YUKAWA => Some(FunctionalInstance::Lda(Box::new(crate::lda::LdaXYukawa::new(spin)))),
        ids::XC_LDA_C_WIGNER => Some(FunctionalInstance::Lda(Box::new(crate::lda::WignerCorrelation::new_wigner(spin)))),
        ids::XC_LDA_C_MCWEENY => Some(FunctionalInstance::Lda(Box::new(crate::lda::WignerCorrelation::new_mcweeny(spin)))),
        ids::XC_LDA_C_BR78 => Some(FunctionalInstance::Lda(Box::new(crate::lda::WignerCorrelation::new_br78(spin)))),
        ids::XC_LDA_C_BJ89 => Some(FunctionalInstance::Lda(Box::new(crate::lda::WignerCorrelation::new_bj89(spin)))),
        ids::XC_LDA_C_RPA => Some(FunctionalInstance::Lda(Box::new(crate::lda::SimpleLdaCorrelation::new_rpa(spin)))),
        ids::XC_LDA_C_GOMBAS => Some(FunctionalInstance::Lda(Box::new(crate::lda::SimpleLdaCorrelation::new_gombas(spin)))),
        ids::XC_LDA_C_GK72 => Some(FunctionalInstance::Lda(Box::new(crate::lda::SimpleLdaCorrelation::new_gk72(spin)))),
        ids::XC_LDA_C_RPAF => Some(FunctionalInstance::Lda(Box::new(crate::lda::RpafCorrelation::new(spin)))),
        ids::XC_LDA_C_HL => Some(FunctionalInstance::Lda(Box::new(crate::lda::HlCorrelation::new_hl(spin)))),
        ids::XC_LDA_C_GL => Some(FunctionalInstance::Lda(Box::new(crate::lda::HlCorrelation::new_gl(spin)))),
        ids::XC_LDA_C_VBH => Some(FunctionalInstance::Lda(Box::new(crate::lda::HlCorrelation::new_vbh(spin)))),
        ids::XC_LDA_C_ML1 => Some(FunctionalInstance::Lda(Box::new(crate::lda::Ml1Correlation::new_ml1(spin)))),
        ids::XC_LDA_C_ML2 => Some(FunctionalInstance::Lda(Box::new(crate::lda::Ml1Correlation::new_ml2(spin)))),
        ids::XC_LDA_C_CHACHIYO => Some(FunctionalInstance::Lda(Box::new(crate::lda::ChachiyoCorrelation::new_chachiyo(spin)))),
        ids::XC_LDA_C_CHACHIYO_MOD => Some(FunctionalInstance::Lda(Box::new(crate::lda::ChachiyoCorrelation::new_chachiyo_mod(spin)))),
        ids::XC_LDA_C_KARASIEV => Some(FunctionalInstance::Lda(Box::new(crate::lda::ChachiyoCorrelation::new_karasiev(spin)))),
        ids::XC_LDA_C_KARASIEV_MOD => Some(FunctionalInstance::Lda(Box::new(crate::lda::ChachiyoCorrelation::new_karasiev_mod(spin)))),
        ids::XC_LDA_C_PK09 => Some(FunctionalInstance::Lda(Box::new(crate::lda::Pk09Correlation::new(spin)))),
        ids::XC_LDA_XC_LP_A => Some(FunctionalInstance::Lda(Box::new(crate::lda::WignerCorrelation::new_lp_a(spin)))),
        ids::XC_LDA_XC_LP_B => Some(FunctionalInstance::Lda(Box::new(crate::lda::WignerCorrelation::new_lp_b(spin)))),
        ids::XC_LDA_C_OW_LYP => Some(FunctionalInstance::Lda(Box::new(crate::lda::WignerCorrelation::new_ow_lyp(spin)))),
        ids::XC_LDA_C_OW => Some(FunctionalInstance::Lda(Box::new(crate::lda::WignerCorrelation::new_ow(spin)))),
        ids::XC_LDA_XC_TETER93 => Some(FunctionalInstance::Lda(Box::new(crate::lda::Teter93Xc::new(spin)))),
        ids::XC_LDA_XC_ZLP => Some(FunctionalInstance::Lda(Box::new(crate::lda::ZlpXc::new(spin)))),
        ids::XC_LDA_XC_TH_FL => Some(FunctionalInstance::Lda(Box::new(crate::lda::ThFlXc::new(spin)))),
        ids::XC_LDA_XC_TIH => Some(FunctionalInstance::Lda(Box::new(crate::lda::TihXc::new(spin)))),
        ids::XC_LDA_C_W20 => Some(FunctionalInstance::Lda(Box::new(crate::lda::W20Correlation::new(spin)))),
        ids::XC_LDA_C_EPC17 => Some(FunctionalInstance::Lda(Box::new(crate::lda::EpcCorrelation::new_epc17(spin)))),
        ids::XC_LDA_C_EPC17_2 => Some(FunctionalInstance::Lda(Box::new(crate::lda::EpcCorrelation::new_epc17_2(spin)))),
        ids::XC_LDA_C_EPC18_1 => Some(FunctionalInstance::Lda(Box::new(crate::lda::EpcCorrelation::new_epc18_1(spin)))),
        ids::XC_LDA_C_EPC18_2 => Some(FunctionalInstance::Lda(Box::new(crate::lda::EpcCorrelation::new_epc18_2(spin)))),
        ids::XC_LDA_C_PMGB06 => Some(FunctionalInstance::Lda(Box::new(crate::lda::PmgbCorrelation::new_pmgb06(spin)))),
        ids::XC_LDA_C_PW_ERF => Some(FunctionalInstance::Lda(Box::new(crate::lda::PmgbCorrelation::new_pw_erf(spin)))),
        ids::XC_LDA_XC_KSDT => Some(FunctionalInstance::Lda(Box::new(crate::lda::KsdtXc::new_ksdt(spin)))),
        ids::XC_LDA_XC_CORRKSDT => Some(FunctionalInstance::Lda(Box::new(crate::lda::KsdtXc::new_corrksdt(spin)))),
        ids::XC_LDA_XC_GDSMFB => Some(FunctionalInstance::Lda(Box::new(crate::lda::KsdtXc::new_gdsmfb(spin)))),
        ids::XC_LDA_C_2D_AMGB => Some(FunctionalInstance::Lda(Box::new(crate::lda::LdaC2dAmgb::new(spin)))),
        ids::XC_LDA_C_2D_PRM => Some(FunctionalInstance::Lda(Box::new(crate::lda::LdaC2dPrm::new(spin)))),
        ids::XC_LDA_C_1D_CSS => Some(FunctionalInstance::Lda(Box::new(crate::lda::LdaC1dCss::new(spin)))),
        ids::XC_LDA_C_1D_LOOS => Some(FunctionalInstance::Lda(Box::new(crate::lda::LdaC1dLoos::new(spin)))),
        ids::XC_LDA_XC_1D_EHWLRG_1 => Some(FunctionalInstance::Lda(Box::new(crate::lda::LdaXc1dEhwlrg::new_1(spin)))),
        ids::XC_LDA_XC_1D_EHWLRG_2 => Some(FunctionalInstance::Lda(Box::new(crate::lda::LdaXc1dEhwlrg::new_2(spin)))),
        ids::XC_LDA_XC_1D_EHWLRG_3 => Some(FunctionalInstance::Lda(Box::new(crate::lda::LdaXc1dEhwlrg::new_3(spin)))),
        ids::XC_LDA_X_1D_SOFT => Some(FunctionalInstance::Lda(Box::new(crate::lda::LdaX1d::new_soft(spin)))),
        ids::XC_LDA_X_1D_EXPONENTIAL => Some(FunctionalInstance::Lda(Box::new(crate::lda::LdaX1d::new_exponential(spin)))),
        ids::XC_LDA_C_PW => Some(FunctionalInstance::Lda(Box::new(Pw92Correlation::new(spin)))),
        ids::XC_LDA_C_PW_MOD => Some(FunctionalInstance::Lda(Box::new(Pw92Correlation::new_mod(spin)))),
        ids::XC_LDA_C_RC04 => Some(FunctionalInstance::Lda(Box::new(crate::lda::Rc04Correlation::new(spin)))),
        ids::XC_LDA_C_OB_PW => Some(FunctionalInstance::Lda(Box::new(Pw92Correlation::new_ob(spin)))),
        ids::XC_LDA_C_PW_RPA => Some(FunctionalInstance::Lda(Box::new(Pw92Correlation::new_rpa(spin)))),
        ids::XC_LDA_C_UPW92 => Some(FunctionalInstance::Lda(Box::new(Pw92Correlation::new_upw92(spin)))),
        ids::XC_LDA_C_RPW92 => Some(FunctionalInstance::Lda(Box::new(Pw92Correlation::new_rpw92(spin)))),
        ids::XC_LDA_K_TF => Some(FunctionalInstance::Lda(Box::new(ThomasFermiKinetic::new(spin)))),
        ids::XC_LDA_X_ERF => Some(FunctionalInstance::Lda(Box::new(crate::lda::ErfLdaExchange::new(spin)))),
        ids::XC_HYB_LDA_X_ERF => Some(FunctionalInstance::Lda(Box::new(crate::lda::ErfLdaExchange::new_hyb(spin)))),
        ids::XC_HYB_LDA_XC_BN05 => Some(FunctionalInstance::Lda(Box::new(crate::lda::HybLdaBn05::new(spin)))),
        ids::XC_GGA_X_PBE => Some(FunctionalInstance::Gga(Box::new(PbeExchange::new(spin)))),
        ids::XC_GGA_X_PBE_R => Some(FunctionalInstance::Gga(Box::new(PbeExchange::with_id_params(ids::XC_GGA_X_PBE_R, spin, 1.245, 0.2195149727645171)))),
        ids::XC_GGA_X_PBE_MOD => Some(FunctionalInstance::Gga(Box::new(PbeExchange::with_id_params(ids::XC_GGA_X_PBE_MOD, spin, 0.8040, 0.066725 * std::f64::consts::PI * std::f64::consts::PI / 3.0)))),
        ids::XC_GGA_X_PBE_GAUSSIAN => Some(FunctionalInstance::Gga(Box::new(PbeExchange::with_id_params(ids::XC_GGA_X_PBE_GAUSSIAN, spin, 0.804000423825475, 0.219510240580611)))),
        ids::XC_GGA_X_XPBE => Some(FunctionalInstance::Gga(Box::new(PbeExchange::with_id_params(ids::XC_GGA_X_XPBE, spin, 0.91954, 0.23214)))),
        ids::XC_GGA_X_PBE_JSJR => Some(FunctionalInstance::Gga(Box::new(PbeExchange::with_id_params(ids::XC_GGA_X_PBE_JSJR, spin, 0.8040, 0.046 * std::f64::consts::PI * std::f64::consts::PI / 3.0)))),
        ids::XC_GGA_X_PBEK1_VDW => Some(FunctionalInstance::Gga(Box::new(PbeExchange::with_id_params(ids::XC_GGA_X_PBEK1_VDW, spin, 1.0, 0.2195149727645171)))),
        ids::XC_GGA_X_PBE_TCA => Some(FunctionalInstance::Gga(Box::new(PbeExchange::with_id_params(ids::XC_GGA_X_PBE_TCA, spin, 1.227, 0.2195149727645171)))),
        ids::XC_GGA_X_BCGP => Some(FunctionalInstance::Gga(Box::new(PbeExchange::with_id_params(ids::XC_GGA_X_BCGP, spin, 0.8040, 0.249)))),
        ids::XC_GGA_X_PBEFE => Some(FunctionalInstance::Gga(Box::new(PbeExchange::with_id_params(ids::XC_GGA_X_PBEFE, spin, 0.437, 0.346)))),
        ids::XC_GGA_X_T_PBE1 => Some(FunctionalInstance::Gga(Box::new(PbeExchange::with_id_params(ids::XC_GGA_X_T_PBE1, spin, 3.0 + 1.0 / 6.0, 2.0 / 3.0)))),
        ids::XC_GGA_X_T_PBE2 => Some(FunctionalInstance::Gga(Box::new(PbeExchange::with_id_params(ids::XC_GGA_X_T_PBE2, spin, 12.0 + 5.0 / 6.0, 1.0 / 3.0)))),
        ids::XC_GGA_X_LAMBDA_LO_N => Some(FunctionalInstance::Gga(Box::new(PbeExchange::with_id_params(ids::XC_GGA_X_LAMBDA_LO_N, spin, 2.273 / 2.0_f64.cbrt() - 1.0, 0.2195149727645171)))),
        ids::XC_GGA_X_LAMBDA_CH_N => Some(FunctionalInstance::Gga(Box::new(PbeExchange::with_id_params(ids::XC_GGA_X_LAMBDA_CH_N, spin, 2.215 / 2.0_f64.cbrt() - 1.0, 0.2195149727645171)))),
        ids::XC_GGA_X_LAMBDA_OC2_N => Some(FunctionalInstance::Gga(Box::new(PbeExchange::with_id_params(ids::XC_GGA_X_LAMBDA_OC2_N, spin, 2.00 / 2.0_f64.cbrt() - 1.0, 0.2195149727645171)))),
        ids::XC_GGA_X_B88 => Some(FunctionalInstance::Gga(Box::new(Becke88Exchange::new(spin)))),
        ids::XC_GGA_X_OPTB88_VDW => Some(FunctionalInstance::Gga(Box::new(Becke88Exchange::with_id_params(ids::XC_GGA_X_OPTB88_VDW, spin, 0.00336865923905927, 6.98131700797731)))),
        ids::XC_GGA_X_MB88 => Some(FunctionalInstance::Gga(Box::new(Becke88Exchange::with_id_params(ids::XC_GGA_X_MB88, spin, 0.0011, 6.0)))),
        ids::XC_GGA_X_EB88 => Some(FunctionalInstance::Gga(Box::new(Becke88Exchange::with_id_params(ids::XC_GGA_X_EB88, spin, 0.0050 / 2.0_f64.cbrt(), 6.0)))),
        ids::XC_GGA_X_LLP => Some(FunctionalInstance::Gga(Box::new(Becke88Exchange::with_id_params(ids::XC_GGA_X_LLP, spin, 0.004089846716401564, 6.186050909570544)))),
        ids::XC_GGA_X_B88M => Some(FunctionalInstance::Gga(Box::new(Becke88Exchange::with_id_params(ids::XC_GGA_X_B88M, spin, 0.0045, 6.0)))),
        ids::XC_GGA_X_B88_6311G => Some(FunctionalInstance::Gga(Box::new(Becke88Exchange::with_id_params(ids::XC_GGA_X_B88_6311G, spin, 0.0051, 6.0)))),
        ids::XC_GGA_X_DF3_OPT1 => Some(FunctionalInstance::Gga(Box::new(Becke88Exchange::with_id_params(ids::XC_GGA_X_DF3_OPT1, spin, 0.0018903811666999262, 7.61598219052071)))),
        ids::XC_GGA_X_B86 => Some(FunctionalInstance::Gga(Box::new(crate::gga::B86Exchange::new(spin)))),
        ids::XC_GGA_X_B86_MGC => Some(FunctionalInstance::Gga(Box::new(crate::gga::B86Exchange::new_mgc(spin)))),
        ids::XC_GGA_X_B86_R => Some(FunctionalInstance::Gga(Box::new(crate::gga::B86Exchange::new_b86_r(spin)))),
        ids::XC_GGA_X_OPTB86B_VDW => Some(FunctionalInstance::Gga(Box::new(crate::gga::B86Exchange::new_optb86b(spin)))),
        ids::XC_GGA_X_PW86 => Some(FunctionalInstance::Gga(Box::new(crate::gga::Pw86Exchange::new(spin)))),
        ids::XC_GGA_X_RPW86 => Some(FunctionalInstance::Gga(Box::new(crate::gga::Pw86Exchange::new_rpw86(spin)))),
        ids::XC_GGA_X_OPTX => Some(FunctionalInstance::Gga(Box::new(OptxExchange::new(spin)))),
        ids::XC_GGA_X_PW91 => Some(FunctionalInstance::Gga(Box::new(Pw91Exchange::new(spin)))),
        ids::XC_GGA_X_MPW91 => Some(FunctionalInstance::Gga(Box::new(Pw91Exchange::new_mpw91(spin)))),
        ids::XC_GGA_X_PW91_MOD => Some(FunctionalInstance::Gga(Box::new(Pw91Exchange::new_mod(spin)))),
        ids::XC_GGA_X_PBE_SOL => Some(FunctionalInstance::Gga(Box::new(PbeExchange::new_pbesol(spin)))),
        ids::XC_GGA_X_PBE_MOL => Some(FunctionalInstance::Gga(Box::new(PbeExchange::new_pbe_mol(spin)))),
        ids::XC_GGA_X_PBEINT => Some(FunctionalInstance::Gga(Box::new(crate::gga::PbeintExchange::new(spin)))),
        ids::XC_GGA_X_APBE => Some(FunctionalInstance::Gga(Box::new(PbeExchange::new_apbe(spin)))),
        ids::XC_GGA_X_ITYH => Some(FunctionalInstance::Gga(Box::new(crate::gga::ItyhExchange::new(spin)))),
        ids::XC_GGA_X_ITYH_OPTX => Some(FunctionalInstance::Gga(Box::new(crate::gga::ItyhExchange::new_optx(spin)))),
        ids::XC_GGA_X_ITYH_PBE => Some(FunctionalInstance::Gga(Box::new(crate::gga::ItyhExchange::new_pbe(spin)))),
        ids::XC_GGA_X_WPBEH => Some(FunctionalInstance::Gga(Box::new(crate::gga::WpbehExchange::new(spin)))),
        ids::XC_GGA_X_HJS_PBE => Some(FunctionalInstance::Gga(Box::new(crate::gga::HjsExchange::new_pbe(spin)))),
        ids::XC_GGA_X_HJS_PBE_SOL => Some(FunctionalInstance::Gga(Box::new(crate::gga::HjsExchange::new_pbe_sol(spin)))),
        ids::XC_GGA_X_HJS_B88 => Some(FunctionalInstance::Gga(Box::new(crate::gga::HjsExchange::new_b88(spin)))),
        ids::XC_GGA_X_HJS_B97X => Some(FunctionalInstance::Gga(Box::new(crate::gga::HjsExchange::new_b97x(spin)))),
        ids::XC_GGA_X_SFAT => Some(FunctionalInstance::Gga(Box::new(crate::gga::SfatExchange::new_b88(spin)))),
        ids::XC_GGA_X_SFAT_PBE => Some(FunctionalInstance::Gga(Box::new(crate::gga::SfatExchange::new_pbe(spin)))),
        ids::XC_GGA_X_SSB_SW => Some(FunctionalInstance::Gga(Box::new(crate::gga::SsbSwExchange::new(spin)))),
        ids::XC_GGA_X_WC => Some(FunctionalInstance::Gga(Box::new(crate::gga::WcExchange::new(spin)))),
        ids::XC_GGA_X_CAP => Some(FunctionalInstance::Gga(Box::new(crate::gga::CapExchange::new(spin)))),
        ids::XC_GGA_X_NCAP => Some(FunctionalInstance::Gga(Box::new(crate::gga::NcapExchange::new(spin)))),
        ids::XC_GGA_X_NCAPR => Some(FunctionalInstance::Gga(Box::new(crate::gga::NcapExchange::new_revised(spin)))),
        ids::XC_GGA_X_KT1 => Some(FunctionalInstance::Gga(Box::new(crate::gga::Kt1Exchange::new(spin)))),
        ids::XC_GGA_X_RPBE => Some(FunctionalInstance::Gga(Box::new(RpbeExchange::new(spin)))),
        ids::XC_GGA_C_PBE => Some(FunctionalInstance::Gga(Box::new(PbeCorrelation::new(spin)))),
        ids::XC_GGA_C_PBE_GAUSSIAN => Some(FunctionalInstance::Gga(Box::new(PbeCorrelation::with_full_params(ids::XC_GGA_C_PBE_GAUSSIAN, spin, 15.75592 * 0.004235, (1.0 - 2.0_f64.ln()) / (std::f64::consts::PI * std::f64::consts::PI), 1.0, 1.0)))),
        ids::XC_GGA_C_XPBE => Some(FunctionalInstance::Gga(Box::new(PbeCorrelation::with_full_params(ids::XC_GGA_C_XPBE, spin, 0.089809, 0.02043355766025040154436241848776113050572, 1.0, 1.0)))),
        ids::XC_GGA_C_PBE_JRGX => Some(FunctionalInstance::Gga(Box::new(PbeCorrelation::with_full_params(ids::XC_GGA_C_PBE_JRGX, spin, 0.037526364314979061530, (1.0 - 2.0_f64.ln()) / (std::f64::consts::PI * std::f64::consts::PI), 1.0, 1.0)))),
        ids::XC_GGA_C_RGE2 => Some(FunctionalInstance::Gga(Box::new(PbeCorrelation::with_full_params(ids::XC_GGA_C_RGE2, spin, 0.053, (1.0 - 2.0_f64.ln()) / (std::f64::consts::PI * std::f64::consts::PI), 1.0, 1.0)))),
        ids::XC_GGA_C_SPBE => Some(FunctionalInstance::Gga(Box::new(PbeCorrelation::with_full_params(ids::XC_GGA_C_SPBE, spin, 0.06672455060314922, (1.0 - 2.0_f64.ln()) / (std::f64::consts::PI * std::f64::consts::PI), 0.0, 1.0)))),
        ids::XC_GGA_C_PBEFE => Some(FunctionalInstance::Gga(Box::new(PbeCorrelation::with_full_params(ids::XC_GGA_C_PBEFE, spin, 0.043, (1.0 - 2.0_f64.ln()) / (std::f64::consts::PI * std::f64::consts::PI), 1.0, 1.0)))),
        ids::XC_GGA_C_TM_PBE => Some(FunctionalInstance::Gga(Box::new(PbeCorrelation::with_full_params(ids::XC_GGA_C_TM_PBE, spin, -0.052728, -0.0156, 1.0, 1.0)))),
        ids::XC_GGA_C_MGGAC => Some(FunctionalInstance::Gga(Box::new(PbeCorrelation::with_full_params(ids::XC_GGA_C_MGGAC, spin, 0.030, (1.0 - 2.0_f64.ln()) / (std::f64::consts::PI * std::f64::consts::PI), 1.0, 1.0)))),
        ids::XC_GGA_C_BKL1 => Some(FunctionalInstance::Gga(Box::new(PbeCorrelation::with_full_params(ids::XC_GGA_C_BKL1, spin, 0.06672455060314922, (1.0 - 2.0_f64.ln()) / (std::f64::consts::PI * std::f64::consts::PI), 1.0, 2.5)))),
        ids::XC_GGA_C_BKL2 => Some(FunctionalInstance::Gga(Box::new(PbeCorrelation::with_full_params(ids::XC_GGA_C_BKL2, spin, 0.06672455060314922, (1.0 - 2.0_f64.ln()) / (std::f64::consts::PI * std::f64::consts::PI), 1.0, 0.5)))),
        ids::XC_GGA_K_TFVW => Some(FunctionalInstance::Gga(Box::new(crate::gga::TflwKinetic::with_params(ids::XC_GGA_K_TFVW, spin, 1.0, 1.0)))),
        ids::XC_GGA_K_VW => Some(FunctionalInstance::Gga(Box::new(crate::gga::TflwKinetic::with_params(ids::XC_GGA_K_VW, spin, 1.0, 0.0)))),
        ids::XC_GGA_K_GE2 => Some(FunctionalInstance::Gga(Box::new(crate::gga::TflwKinetic::with_params(ids::XC_GGA_K_GE2, spin, 1.0 / 9.0, 1.0)))),
        ids::XC_GGA_K_GOLDEN => Some(FunctionalInstance::Gga(Box::new(crate::gga::TflwKinetic::with_params(ids::XC_GGA_K_GOLDEN, spin, 13.0 / 45.0, 1.0)))),
        ids::XC_GGA_K_YT65 => Some(FunctionalInstance::Gga(Box::new(crate::gga::TflwKinetic::with_params(ids::XC_GGA_K_YT65, spin, 1.0 / 5.0, 1.0)))),
        ids::XC_GGA_K_BALTIN => Some(FunctionalInstance::Gga(Box::new(crate::gga::TflwKinetic::with_params(ids::XC_GGA_K_BALTIN, spin, 5.0 / 9.0, 1.0)))),
        ids::XC_GGA_K_LIEB => Some(FunctionalInstance::Gga(Box::new(crate::gga::TflwKinetic::with_params(ids::XC_GGA_K_LIEB, spin, 0.185909191, 1.0)))),
        ids::XC_GGA_K_TFVW_OPT => Some(FunctionalInstance::Gga(Box::new(crate::gga::TflwKinetic::with_params(ids::XC_GGA_K_TFVW_OPT, spin, 0.599, 0.697)))),
        ids::XC_GGA_K_ABSP1 => Some(FunctionalInstance::Gga(Box::new(crate::gga::TflwKinetic::from_n(ids::XC_GGA_K_ABSP1, spin, 1.0)))),
        ids::XC_GGA_K_ABSP2 => Some(FunctionalInstance::Gga(Box::new(crate::gga::TflwKinetic::from_n(ids::XC_GGA_K_ABSP2, spin, 1.0)))),
        ids::XC_GGA_K_ABSP3 => Some(FunctionalInstance::Gga(Box::new(crate::gga::TflwKinetic::from_n(ids::XC_GGA_K_ABSP3, spin, 1.0)))),
        ids::XC_GGA_K_ABSP4 => Some(FunctionalInstance::Gga(Box::new(crate::gga::TflwKinetic::from_n(ids::XC_GGA_K_ABSP4, spin, 1.0)))),
        ids::XC_GGA_K_GR => Some(FunctionalInstance::Gga(Box::new(crate::gga::TflwKinetic::from_n(ids::XC_GGA_K_GR, spin, 1.0)))),
        ids::XC_GGA_K_LUDENA => Some(FunctionalInstance::Gga(Box::new(crate::gga::TflwKinetic::from_n(ids::XC_GGA_K_LUDENA, spin, 1.0)))),
        ids::XC_GGA_K_GP85 => Some(FunctionalInstance::Gga(Box::new(crate::gga::TflwKinetic::from_n(ids::XC_GGA_K_GP85, spin, 1.0)))),
        ids::XC_GGA_K_GDS08
        | ids::XC_GGA_K_GHDS10
        | ids::XC_GGA_K_GHDS10R
        | ids::XC_GGA_K_TKVLN => Some(FunctionalInstance::Gga(Box::new(
            crate::gga::Gds08Kinetic::from_id(id, spin).unwrap(),
        ))),
        ids::XC_GGA_K_APBE
        | ids::XC_GGA_K_REVAPBE
        | ids::XC_GGA_K_TW1
        | ids::XC_GGA_K_TW2
        | ids::XC_GGA_K_TW3
        | ids::XC_GGA_K_TW4
        | ids::XC_GGA_K_APBEINT
        | ids::XC_GGA_K_REVAPBEINT
        | ids::XC_GGA_K_DK
        | ids::XC_GGA_K_PERDEW
        | ids::XC_GGA_K_VSK
        | ids::XC_GGA_K_VJKS
        | ids::XC_GGA_K_ERNZERHOF
        | ids::XC_GGA_K_PBE2
        | ids::XC_GGA_K_PBE3
        | ids::XC_GGA_K_PBE4
        | ids::XC_GGA_K_LLP
        | ids::XC_GGA_K_FR_B88
        | ids::XC_GGA_K_FR_PW86
        | ids::XC_GGA_K_LC94
        | ids::XC_GGA_K_PEARSON
        | ids::XC_GGA_K_OL1
        | ids::XC_GGA_K_OL2
        | ids::XC_GGA_K_THAKKAR
        | ids::XC_GGA_K_MEYER
        | ids::XC_GGA_K_RATIONAL_P
        | ids::XC_GGA_K_PG1
        | ids::XC_GGA_K_EXP4
        | ids::XC_GGA_K_LKT
        | ids::XC_GGA_K_VT84F
        | ids::XC_GGA_K_LGAP
        | ids::XC_GGA_K_LGAP_GE => Some(FunctionalInstance::Gga(Box::new(
            crate::gga::GgaKinetic::from_id(id, spin).unwrap(),
        ))),
        ids::XC_HYB_GGA_XC_B97
        | ids::XC_HYB_GGA_XC_B97_1
        | ids::XC_HYB_GGA_XC_B97_2
        | ids::XC_GGA_XC_B97_D
        | ids::XC_GGA_XC_B97_3C
        | ids::XC_HYB_GGA_XC_B97_K
        | ids::XC_HYB_GGA_XC_B97_3
        | ids::XC_GGA_XC_HCTH_93
        | ids::XC_GGA_XC_HCTH_120
        | ids::XC_GGA_XC_HCTH_147
        | ids::XC_GGA_XC_HCTH_407
        | ids::XC_HYB_GGA_XC_SB98_1A
        | ids::XC_HYB_GGA_XC_SB98_1B
        | ids::XC_HYB_GGA_XC_SB98_1C
        | ids::XC_HYB_GGA_XC_SB98_2A
        | ids::XC_HYB_GGA_XC_SB98_2B
        | ids::XC_HYB_GGA_XC_SB98_2C
        | ids::XC_GGA_XC_B97_GGA1
        | ids::XC_GGA_XC_HCTH_P14
        | ids::XC_GGA_XC_HCTH_P76
        | ids::XC_GGA_XC_HCTH_407P
        | ids::XC_HYB_GGA_XC_B97_1P
        | ids::XC_GGA_XC_HLE16
        | ids::XC_GGA_XC_DLB97
        | ids::XC_HYB_GGA_XC_WB97
        | ids::XC_HYB_GGA_XC_WB97X
        | ids::XC_HYB_GGA_XC_WB97X_V
        | ids::XC_HYB_GGA_XC_WB97X_D
        | ids::XC_HYB_GGA_XC_WB97X_D3
        | ids::XC_GGA_C_N12
        | ids::XC_GGA_C_N12_SX
        | ids::XC_GGA_C_GAM
        | ids::XC_GGA_C_BMK
        | ids::XC_GGA_C_TAU_HCTH
        | ids::XC_GGA_C_HYB_TAU_HCTH
        | ids::XC_GGA_C_HCTH_A => Some(FunctionalInstance::Gga(Box::new(
            crate::gga::B97Functional::from_id(id, spin).unwrap(),
        ))),
        ids::XC_GGA_X_HCTH_A
        | ids::XC_GGA_X_EV93
        | ids::XC_GGA_X_ECMV92
        | ids::XC_GGA_X_Q2D
        | ids::XC_GGA_X_AK13
        | ids::XC_GGA_X_LV_RPW86
        | ids::XC_GGA_X_VMT_GE
        | ids::XC_GGA_X_VMT_PBE
        | ids::XC_GGA_X_VMT84_GE
        | ids::XC_GGA_X_VMT84_PBE
        | ids::XC_GGA_X_BPCCAC
        | ids::XC_GGA_X_G96
        | ids::XC_GGA_X_DK87_R1
        | ids::XC_GGA_X_DK87_R2
        | ids::XC_GGA_X_LG93
        | ids::XC_GGA_X_PBEA
        | ids::XC_GGA_X_MPBE
        | ids::XC_GGA_X_BAYESIAN
        | ids::XC_GGA_X_RGE2
        | ids::XC_GGA_X_SOGGA11
        | ids::XC_HYB_GGA_X_SOGGA11_X
        | ids::XC_GGA_X_C09X
        | ids::XC_GGA_X_LSPBE
        | ids::XC_GGA_X_LSRPBE
        | ids::XC_GGA_X_OL2
        | ids::XC_GGA_X_HTBS
        | ids::XC_GGA_X_AIRY
        | ids::XC_GGA_X_LAG
        | ids::XC_GGA_X_PBETRANS
        | ids::XC_GGA_X_CHACHIYO
        | ids::XC_GGA_X_BKL1
        | ids::XC_GGA_X_BKL2
        | ids::XC_GGA_X_DF3_OPT2
        | ids::XC_GGA_X_S12G
        | ids::XC_HYB_GGA_X_S12H
        | ids::XC_GGA_X_SG4
        | ids::XC_GGA_X_PBEPOW
        | ids::XC_GGA_X_Q1D => Some(FunctionalInstance::Gga(Box::new(
            crate::gga::ExtraGgaExchange::from_id(id, spin).unwrap(),
        ))),
        ids::XC_GGA_X_HJS_B88_V2 => Some(FunctionalInstance::Gga(Box::new(crate::gga::HjsExchange::new_b88_v2(spin)))),
        ids::XC_GGA_X_N12 | ids::XC_HYB_GGA_X_N12_SX | ids::XC_GGA_X_GAM => Some(
            FunctionalInstance::Gga(Box::new(crate::gga::N12Exchange::from_id(id, spin).unwrap())),
        ),
        ids::XC_GGA_X_FT97_A => Some(FunctionalInstance::Gga(Box::new(crate::gga::Ft97Exchange::new_a(spin)))),
        ids::XC_GGA_X_FT97_B => Some(FunctionalInstance::Gga(Box::new(crate::gga::Ft97Exchange::new_b(spin)))),
        ids::XC_GGA_X_AM05 => Some(FunctionalInstance::Gga(Box::new(crate::gga::Am05Exchange::new(spin)))),
        ids::XC_HYB_GGA_X_CAM_S12G => Some(FunctionalInstance::Gga(Box::new(crate::gga::CamS12Exchange::new_g(spin)))),
        ids::XC_HYB_GGA_X_CAM_S12H => Some(FunctionalInstance::Gga(Box::new(crate::gga::CamS12Exchange::new_h(spin)))),
        ids::XC_GGA_X_PBE_ERF_GWS => Some(FunctionalInstance::Gga(Box::new(crate::gga::PbeErfGwsExchange::new(spin)))),
        ids::XC_HYB_GGA_X_PBE_ERF_GWS => Some(FunctionalInstance::Gga(Box::new(crate::gga::PbeErfGwsExchange::new_hyb(spin)))),
        ids::XC_GGA_X_FD_LB94 => Some(FunctionalInstance::Gga(Box::new(crate::gga::FdLb94Exchange::new_lb94(spin)))),
        ids::XC_GGA_X_FD_REVLB94 => Some(FunctionalInstance::Gga(Box::new(crate::gga::FdLb94Exchange::new_revlb94(spin)))),
        ids::XC_GGA_X_LB => Some(FunctionalInstance::Gga(Box::new(crate::gga::LbExchange::new_lb(spin)))),
        ids::XC_GGA_X_LBM => Some(FunctionalInstance::Gga(Box::new(crate::gga::LbExchange::new_lbm(spin)))),
        ids::XC_GGA_X_2D_B86_MGC
        | ids::XC_GGA_X_2D_B88
        | ids::XC_GGA_X_2D_B86
        | ids::XC_GGA_X_2D_PBE => Some(FunctionalInstance::Gga(Box::new(
            crate::gga::Gga2dExchange::from_id(id, spin).unwrap(),
        ))),
        ids::XC_GGA_C_P86 => Some(FunctionalInstance::Gga(Box::new(P86Correlation::new(spin)))),
        ids::XC_GGA_C_P86_FT => Some(FunctionalInstance::Gga(Box::new(P86Correlation::new_ft(spin)))),
        ids::XC_GGA_C_P86VWN => Some(FunctionalInstance::Gga(Box::new(P86Correlation::new_vwn(spin)))),
        ids::XC_GGA_C_P86VWN_FT => Some(FunctionalInstance::Gga(Box::new(P86Correlation::new_vwn_ft(spin)))),
        ids::XC_GGA_C_PW91 => Some(FunctionalInstance::Gga(Box::new(Pw91Correlation::new(spin)))),
        ids::XC_GGA_C_LYP => Some(FunctionalInstance::Gga(Box::new(LypCorrelation::new(spin)))),
        ids::XC_GGA_C_TM_LYP => Some(FunctionalInstance::Gga(Box::new(LypCorrelation::new_tm_lyp(spin)))),
        ids::XC_GGA_C_OP_XALPHA => Some(FunctionalInstance::Gga(Box::new(crate::gga::OpCorrelation::new_op_xalpha(spin)))),
        ids::XC_GGA_C_OP_G96 => Some(FunctionalInstance::Gga(Box::new(crate::gga::OpCorrelation::new_op_g96(spin)))),
        ids::XC_GGA_C_OP_PW91 => Some(FunctionalInstance::Gga(Box::new(crate::gga::OpCorrelation::new_op_pw91(spin)))),
        ids::XC_GGA_C_ZPBEINT
        | ids::XC_GGA_C_ZPBESOL
        | ids::XC_GGA_C_ZVPBEINT
        | ids::XC_GGA_C_ZVPBESOL
        | ids::XC_GGA_C_PBE_VWN
        | ids::XC_GGA_C_Q2D
        | ids::XC_GGA_C_SG4
        | ids::XC_GGA_C_SCAN_E0
        | ids::XC_GGA_C_GAPC
        | ids::XC_GGA_C_GAPLOC
        | ids::XC_GGA_C_ACGGA
        | ids::XC_GGA_C_ACGGAP
        | ids::XC_GGA_C_SOGGA11
        | ids::XC_GGA_C_SOGGA11_X
        | ids::XC_GGA_C_OPTC
        | ids::XC_GGA_C_AM05 => Some(FunctionalInstance::Gga(Box::new(
            crate::gga::PbeFamilyCorrelation::from_id(id, spin).unwrap(),
        ))),
        ids::XC_GGA_XC_TH1
        | ids::XC_GGA_XC_TH2
        | ids::XC_GGA_XC_TH3
        | ids::XC_GGA_XC_TH4
        | ids::XC_GGA_XC_TH_FC
        | ids::XC_GGA_XC_TH_FCFO
        | ids::XC_GGA_XC_TH_FCO => Some(FunctionalInstance::Gga(Box::new(
            crate::gga::TozerHandyXc::from_id(id, spin).unwrap(),
        ))),
        ids::XC_GGA_C_WI
        | ids::XC_GGA_C_WI0
        | ids::XC_GGA_C_WL
        | ids::XC_GGA_C_LM
        | ids::XC_GGA_C_W94
        | ids::XC_GGA_C_CS1
        | ids::XC_GGA_C_TCA
        | ids::XC_GGA_C_REVTCA
        | ids::XC_GGA_C_FT97
        | ids::XC_GGA_C_CHACHIYO
        | ids::XC_GGA_C_CCDF
        | ids::XC_GGA_C_PBE_ERF_GWS
        | ids::XC_HYB_GGA_XC_CASE21 => Some(FunctionalInstance::Gga(Box::new(
            crate::gga::ExtraGgaCorrelation::from_id(id, spin).unwrap(),
        ))),
        ids::XC_GGA_C_PBE_SOL => Some(FunctionalInstance::Gga(Box::new(PbeCorrelation::new_pbesol(spin)))),
        ids::XC_GGA_C_PBEINT => Some(FunctionalInstance::Gga(Box::new(PbeCorrelation::new_pbeint(spin)))),
        ids::XC_GGA_C_PBE_MOL => Some(FunctionalInstance::Gga(Box::new(PbeCorrelation::new_pbe_mol(spin)))),
        ids::XC_GGA_C_APBE => Some(FunctionalInstance::Gga(Box::new(PbeCorrelation::new_apbe(spin)))),
        ids::XC_GGA_C_REGTPSS => Some(FunctionalInstance::Gga(Box::new(crate::gga::RegtpssCorrelation::new(spin)))),
        ids::XC_GGA_C_PBELOC => Some(FunctionalInstance::Gga(Box::new(crate::gga::PbelocCorrelation::new_pbeloc(spin)))),
        ids::XC_GGA_C_ZVPBELOC => Some(FunctionalInstance::Gga(Box::new(crate::gga::PbelocCorrelation::new_zvpbeloc(spin)))),
        ids::XC_GGA_X_BEEFVDW => Some(FunctionalInstance::Gga(Box::new(crate::gga::BeefvdwExchange::new(spin)))),
        ids::XC_GGA_X_GG99 => Some(FunctionalInstance::Gga(Box::new(crate::gga::Gg99Exchange::new(spin)))),
        ids::XC_GGA_C_OP_PBE => Some(FunctionalInstance::Gga(Box::new(crate::gga::OpCorrelation::new_op_pbe(spin)))),
        ids::XC_GGA_C_OP_B88 => Some(FunctionalInstance::Gga(Box::new(crate::gga::OpCorrelation::new_op_b88(spin)))),
        ids::XC_GGA_C_LYPR => Some(FunctionalInstance::Gga(Box::new(crate::gga::LyprCorrelation::new(spin)))),
        ids::XC_MGGA_X_TPSS => Some(FunctionalInstance::Mgga(Box::new(TpssExchange::new(spin)))),
        ids::XC_MGGA_X_REVTPSS => Some(FunctionalInstance::Mgga(Box::new(TpssExchange::new_revtpss(spin)))),
        ids::XC_MGGA_X_MODTPSS => Some(FunctionalInstance::Mgga(Box::new(TpssExchange::new_modtpss(spin)))),
        ids::XC_MGGA_C_TPSS => Some(FunctionalInstance::Mgga(Box::new(TpssCorrelation::new(spin)))),
        ids::XC_MGGA_C_REVTPSS => Some(FunctionalInstance::Mgga(Box::new(TpssCorrelation::new_revtpss(spin)))),
        ids::XC_MGGA_X_MS0 => Some(FunctionalInstance::Mgga(Box::new(crate::mgga::MsExchange::new_ms0(spin)))),
        ids::XC_MGGA_X_MS1 => Some(FunctionalInstance::Mgga(Box::new(crate::mgga::MsExchange::new_ms1(spin)))),
        ids::XC_MGGA_X_MS2 => Some(FunctionalInstance::Mgga(Box::new(crate::mgga::MsExchange::new_ms2(spin)))),
        ids::XC_MGGA_X_MS2_REV => Some(FunctionalInstance::Mgga(Box::new(crate::mgga::MsExchange::new_ms2_rev(spin)))),
        ids::XC_MGGA_X_MVS => Some(FunctionalInstance::Mgga(Box::new(crate::mgga::MvsExchange::new(spin)))),
        ids::XC_MGGA_X_MCML => Some(FunctionalInstance::Mgga(Box::new(crate::mgga::VcmlExchange::new_mcml(spin)))),
        ids::XC_MGGA_X_VCML => Some(FunctionalInstance::Mgga(Box::new(crate::mgga::VcmlExchange::new_vcml(spin)))),
        ids::XC_MGGA_X_SCAN => Some(FunctionalInstance::Mgga(Box::new(ScanExchange::new(spin)))),
        ids::XC_MGGA_X_REVSCAN => Some(FunctionalInstance::Mgga(Box::new(ScanExchange::new_revscan(spin)))),
        ids::XC_MGGA_C_SCAN => Some(FunctionalInstance::Mgga(Box::new(ScanCorrelation::new(spin)))),
        ids::XC_MGGA_C_REVSCAN => Some(FunctionalInstance::Mgga(Box::new(ScanCorrelation::new_revscan(spin)))),
        ids::XC_MGGA_C_SCANL => Some(FunctionalInstance::Mgga(Box::new(crate::mgga::ScanlCorrelation::new(spin)))),
        ids::XC_MGGA_X_R2SCAN => Some(FunctionalInstance::Mgga(Box::new(R2scanExchange::new(spin)))),
        ids::XC_MGGA_C_R2SCAN => Some(FunctionalInstance::Mgga(Box::new(R2scanCorrelation::new(spin)))),
        ids::XC_MGGA_C_BC95 => Some(FunctionalInstance::Mgga(Box::new(crate::mgga::Bc95Correlation::new(spin)))),
        ids::XC_MGGA_C_KCIS => Some(FunctionalInstance::Mgga(Box::new(crate::mgga::KcisCorrelation::new(spin)))),
        ids::XC_MGGA_X_GP86 => Some(FunctionalInstance::Mgga(Box::new(crate::mgga::RldaExchange::new_gp86(spin)))),
        ids::XC_MGGA_X_RLDA => Some(FunctionalInstance::Mgga(Box::new(crate::mgga::RldaExchange::new_rlda(spin)))),
        ids::XC_MGGA_X_BR89 => Some(FunctionalInstance::Mgga(Box::new(crate::mgga::Br89Exchange::new(spin)))),
        ids::XC_MGGA_X_BR89_1 => Some(FunctionalInstance::Mgga(Box::new(crate::mgga::Br89Exchange::new_gamma1(spin)))),
        ids::XC_MGGA_C_B94 => Some(FunctionalInstance::Mgga(Box::new(crate::mgga::B94Correlation::new(spin)))),
        ids::XC_MGGA_X_EDMGGA => Some(FunctionalInstance::Mgga(Box::new(crate::mgga::EdmggaExchange::new(spin)))),
        ids::XC_MGGA_C_CS => Some(FunctionalInstance::Mgga(Box::new(crate::mgga::CsCorrelation::new(spin)))),
        ids::XC_HYB_MGGA_X_PJS18 => Some(FunctionalInstance::Mgga(Box::new(crate::mgga::Pjs18Exchange::new(spin)))),
        735..=760 => crate::mgga::KtbmExchange::from_id(id, spin)
            .map(|f| FunctionalInstance::Mgga(Box::new(f))),
        ids::XC_MGGA_K_CSK1
        | ids::XC_MGGA_K_CSK4
        | ids::XC_MGGA_K_CSK_LOC1
        | ids::XC_MGGA_K_CSK_LOC4
        | ids::XC_MGGA_K_L04
        | ids::XC_MGGA_K_L06
        | ids::XC_MGGA_K_PC07
        | ids::XC_MGGA_K_PC07_OPT
        | ids::XC_MGGA_K_GEA2
        | ids::XC_MGGA_K_GEA4
        | ids::XC_MGGA_K_PGSL025
        | ids::XC_MGGA_K_RDA => crate::mgga::MggaKinetic::from_id(id, spin)
            .map(|f| FunctionalInstance::Mgga(Box::new(f))),
        ids::XC_MGGA_X_GVT4
        | ids::XC_HYB_MGGA_X_M05
        | ids::XC_HYB_MGGA_X_M05_2X
        | ids::XC_HYB_MGGA_X_M06_2X
        | ids::XC_HYB_MGGA_X_PI_M06_2X_DL
        | ids::XC_HYB_MGGA_X_PI_M06_2X
        | ids::XC_HYB_MGGA_X_DLDF
        | ids::XC_MGGA_X_M06_L
        | ids::XC_HYB_MGGA_X_M06_HF
        | ids::XC_HYB_MGGA_X_M06
        | ids::XC_MGGA_X_REVM06_L
        | ids::XC_HYB_MGGA_X_REVM06
        | ids::XC_HYB_MGGA_X_M06_SX
        | ids::XC_HYB_MGGA_X_M08_HX
        | ids::XC_HYB_MGGA_X_M08_SO
        | ids::XC_HYB_MGGA_X_M11
        | ids::XC_HYB_MGGA_X_REVM11
        | ids::XC_MGGA_X_M11_L
        | ids::XC_MGGA_X_MN12_L
        | ids::XC_HYB_MGGA_X_MN12_SX
        | ids::XC_MGGA_X_MN15_L
        | ids::XC_HYB_MGGA_X_MN15
        | ids::XC_HYB_MGGA_X_CF22D => crate::mgga::MinnesotaExchange::from_id(id, spin)
            .map(|f| FunctionalInstance::Mgga(Box::new(f))),
        ids::XC_MGGA_C_VSXC
        | ids::XC_MGGA_C_M05
        | ids::XC_MGGA_C_M05_2X
        | ids::XC_MGGA_C_DLDF
        | ids::XC_MGGA_C_M06_L
        | ids::XC_MGGA_C_M06_HF
        | ids::XC_MGGA_C_M06
        | ids::XC_MGGA_C_M06_2X
        | ids::XC_MGGA_C_REVM06_L
        | ids::XC_MGGA_C_REVM06
        | ids::XC_MGGA_C_M06_SX
        | ids::XC_MGGA_C_PI_M06_2X_DL
        | ids::XC_MGGA_C_PI_M06_2X
        | ids::XC_MGGA_C_M08_HX
        | ids::XC_MGGA_C_M08_SO
        | ids::XC_MGGA_C_M11
        | ids::XC_MGGA_C_M11_L
        | ids::XC_MGGA_C_MN12_L
        | ids::XC_MGGA_C_MN12_SX
        | ids::XC_MGGA_C_MN15_L
        | ids::XC_MGGA_C_MN15
        | ids::XC_MGGA_C_REVM11
        | ids::XC_MGGA_C_CF22D => crate::mgga::MinnesotaCorrelation::from_id(id, spin)
            .map(|f| FunctionalInstance::Mgga(Box::new(f))),
        ids::XC_MGGA_X_R2SCAN01
        | ids::XC_MGGA_X_RSCAN
        | ids::XC_MGGA_X_RPPSCAN
        | ids::XC_MGGA_X_R4SCAN
        | ids::XC_MGGA_X_SCANL
        | ids::XC_MGGA_X_REVSCANL
        | ids::XC_MGGA_X_R2SCANL
        | ids::XC_MGGA_X_MSCAN
        | ids::XC_HYB_MGGA_X_WR2SCAN => crate::mgga::ScanFamilyExchange::from_id(id, spin)
            .map(|f| FunctionalInstance::Mgga(Box::new(f))),
        ids::XC_MGGA_C_R2SCAN01
        | ids::XC_MGGA_C_RSCAN
        | ids::XC_MGGA_C_RPPSCAN
        | ids::XC_MGGA_C_R2SCANL
        | ids::XC_MGGA_C_MSCAN => crate::mgga::ScanFamilyCorrelation::from_id(id, spin)
            .map(|f| FunctionalInstance::Mgga(Box::new(f))),
        ids::XC_MGGA_X_MS2B
        | ids::XC_MGGA_X_MSPBEL
        | ids::XC_MGGA_X_RMSPBEL
        | ids::XC_MGGA_X_MSRPBEL
        | ids::XC_MGGA_X_RMSRPBEL
        | ids::XC_MGGA_X_MSB86BL
        | ids::XC_MGGA_X_RMSB86BL => crate::mgga::MsFamilyExchange::from_id(id, spin)
            .map(|f| FunctionalInstance::Mgga(Box::new(f))),
        ids::XC_MGGA_X_PKZB => Some(FunctionalInstance::Mgga(Box::new(
            crate::mgga::TpssTmExchange::new(spin, crate::mgga::TpssTmExchangeVariant::Pkzb),
        ))),
        ids::XC_MGGA_X_BLOC => Some(FunctionalInstance::Mgga(Box::new(
            crate::mgga::TpssTmExchange::new(spin, crate::mgga::TpssTmExchangeVariant::Bloc),
        ))),
        ids::XC_MGGA_X_RTPSS => Some(FunctionalInstance::Mgga(Box::new(
            crate::mgga::TpssTmExchange::new(spin, crate::mgga::TpssTmExchangeVariant::Rtpss),
        ))),
        ids::XC_MGGA_X_SA_TPSS => Some(FunctionalInstance::Mgga(Box::new(
            crate::mgga::TpssTmExchange::new(spin, crate::mgga::TpssTmExchangeVariant::SaTpss),
        ))),
        ids::XC_MGGA_X_REGTPSS => Some(FunctionalInstance::Mgga(Box::new(
            crate::mgga::TpssTmExchange::new(spin, crate::mgga::TpssTmExchangeVariant::RegTpss),
        ))),
        ids::XC_MGGA_X_TM => Some(FunctionalInstance::Mgga(Box::new(
            crate::mgga::TpssTmExchange::new(spin, crate::mgga::TpssTmExchangeVariant::Tm),
        ))),
        ids::XC_MGGA_X_REGTM => Some(FunctionalInstance::Mgga(Box::new(
            crate::mgga::TpssTmExchange::new(spin, crate::mgga::TpssTmExchangeVariant::RegTm),
        ))),
        ids::XC_MGGA_X_REVTM => Some(FunctionalInstance::Mgga(Box::new(
            crate::mgga::TpssTmExchange::new(spin, crate::mgga::TpssTmExchangeVariant::RevTm),
        ))),
        ids::XC_MGGA_X_SREGTM_V1 => Some(FunctionalInstance::Mgga(Box::new(
            crate::mgga::TpssTmExchange::new(spin, crate::mgga::TpssTmExchangeVariant::SregTmV1),
        ))),
        ids::XC_MGGA_X_SREGTM_V2 => Some(FunctionalInstance::Mgga(Box::new(
            crate::mgga::TpssTmExchange::new(spin, crate::mgga::TpssTmExchangeVariant::SregTmV2),
        ))),
        ids::XC_MGGA_X_SREGTM_V3 => Some(FunctionalInstance::Mgga(Box::new(
            crate::mgga::TpssTmExchange::new(spin, crate::mgga::TpssTmExchangeVariant::SregTmV3),
        ))),
        ids::XC_MGGA_X_TASK => Some(FunctionalInstance::Mgga(Box::new(
            crate::mgga::TpssTmExchange::new(spin, crate::mgga::TpssTmExchangeVariant::Task),
        ))),
        ids::XC_MGGA_X_MTASK => Some(FunctionalInstance::Mgga(Box::new(
            crate::mgga::TpssTmExchange::new(spin, crate::mgga::TpssTmExchangeVariant::MTask),
        ))),
        ids::XC_MGGA_X_LAK => Some(FunctionalInstance::Mgga(Box::new(
            crate::mgga::TpssTmExchange::new(spin, crate::mgga::TpssTmExchangeVariant::Lak),
        ))),
        ids::XC_MGGA_X_VT84 => Some(FunctionalInstance::Mgga(Box::new(
            crate::mgga::TpssTmExchange::new(spin, crate::mgga::TpssTmExchangeVariant::Vt84),
        ))),
        ids::XC_MGGA_C_PKZB => Some(FunctionalInstance::Mgga(Box::new(
            crate::mgga::TpssTmCorrelation::new(spin, crate::mgga::TpssTmCorrelationVariant::Pkzb),
        ))),
        ids::XC_MGGA_C_TPSSLOC => Some(FunctionalInstance::Mgga(Box::new(
            crate::mgga::TpssTmCorrelation::new(
                spin,
                crate::mgga::TpssTmCorrelationVariant::TpssLoc,
            ),
        ))),
        ids::XC_MGGA_C_TM => Some(FunctionalInstance::Mgga(Box::new(
            crate::mgga::TpssTmCorrelation::new(spin, crate::mgga::TpssTmCorrelationVariant::Tm),
        ))),
        ids::XC_MGGA_C_TPSS_GAUSSIAN => Some(FunctionalInstance::Mgga(Box::new(
            crate::mgga::TpssTmCorrelation::new(
                spin,
                crate::mgga::TpssTmCorrelationVariant::TpssGaussian,
            ),
        ))),
        ids::XC_MGGA_C_LAK => Some(FunctionalInstance::Mgga(Box::new(
            crate::mgga::TpssTmCorrelation::new(spin, crate::mgga::TpssTmCorrelationVariant::Lak),
        ))),
        ids::XC_MGGA_C_RREGTM => Some(FunctionalInstance::Mgga(Box::new(
            crate::mgga::TpssTmCorrelation::new(
                spin,
                crate::mgga::TpssTmCorrelationVariant::RregTm,
            ),
        ))),
        ids::XC_MGGA_C_REVTM => Some(FunctionalInstance::Mgga(Box::new(
            crate::mgga::TpssTmCorrelation::new(spin, crate::mgga::TpssTmCorrelationVariant::RevTm),
        ))),
        _ => {
            let recipe = crate::mixed_generated::lookup_mixed_recipe(id)?;
            let info = get_info(id).cloned().expect("FunctionalInfo exists in catalog");

            let mut components = Vec::with_capacity(recipe.components.len());
            for (idx, spec) in recipe.components.iter().enumerate() {
                let instance = instantiate_mixed_component(id, idx, spec, recipe, spin)?;
                components.push((spec.weight, instance));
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
        }
    }
}

/// Instantiates a single component of a mixed/hybrid recipe, applying LibXC's
/// `cam_omega` propagation and `ext_params` overrides where required.
fn instantiate_mixed_component(
    id: i32,
    idx: usize,
    spec: &crate::mixed_generated::MixedComponentSpec,
    recipe: &crate::mixed_generated::MixedRecipe,
    spin: Spin,
) -> Option<FunctionalInstance> {
    let is_hjs = matches!(
        spec.id,
        ids::XC_GGA_X_HJS_PBE
            | ids::XC_GGA_X_HJS_PBE_SOL
            | ids::XC_GGA_X_HJS_B88
            | ids::XC_GGA_X_HJS_B97X
    );
    if spec.id == ids::XC_GGA_X_WPBEH {
        let omega = if id == ids::XC_HYB_GGA_XC_HSE03 {
            if idx == 0 { 0.0 } else { 0.188988157484230974715081591092 }
        } else if id == ids::XC_HYB_GGA_XC_WHPBE0 {
            if idx == 0 { recipe.cam_omega } else { 0.0 }
        } else if recipe.components.len() >= 2
            && recipe.components[0].id == ids::XC_GGA_X_WPBEH
            && recipe.components[1].id == ids::XC_GGA_X_WPBEH
        {
            if idx == 0 { 0.0 } else { recipe.cam_omega }
        } else if recipe.cam_omega > 0.0 {
            recipe.cam_omega
        } else {
            0.0
        };
        return Some(FunctionalInstance::Gga(Box::new(
            crate::gga::WpbehExchange::with_omega(spin, omega),
        )));
    }
    if is_hjs {
        let dup_hjs = recipe.components.len() >= 2
            && recipe.components[0].id == spec.id
            && recipe.components[1].id == spec.id;
        let omega = if dup_hjs {
            if idx == 0 { 0.0 } else { recipe.cam_omega }
        } else if recipe.cam_omega > 0.0 {
            recipe.cam_omega
        } else {
            0.11
        };
        let hjs = match spec.id {
            ids::XC_GGA_X_HJS_PBE => crate::gga::HjsExchange::new_pbe(spin).with_omega(omega),
            ids::XC_GGA_X_HJS_PBE_SOL => crate::gga::HjsExchange::new_pbe_sol(spin).with_omega(omega),
            ids::XC_GGA_X_HJS_B88 => crate::gga::HjsExchange::new_b88(spin).with_omega(omega),
            _ => crate::gga::HjsExchange::new_b97x(spin).with_omega(omega),
        };
        return Some(FunctionalInstance::Gga(Box::new(hjs)));
    }
    if recipe.cam_omega > 0.0 {
        match spec.id {
            ids::XC_LDA_X_ERF => {
                return Some(FunctionalInstance::Lda(Box::new(
                    crate::lda::ErfLdaExchange::with_omega(spin, recipe.cam_omega),
                )));
            }
            ids::XC_GGA_X_SFAT | ids::XC_GGA_X_SFAT_PBE => {
                return Some(FunctionalInstance::Gga(Box::new(
                    crate::gga::SfatExchange::with_omega(spin, spec.id, recipe.cam_omega),
                )));
            }
            ids::XC_GGA_X_ITYH => {
                return Some(FunctionalInstance::Gga(Box::new(
                    crate::gga::ItyhExchange::with_omega(spin, recipe.cam_omega),
                )));
            }
            ids::XC_GGA_X_ITYH_OPTX => {
                return Some(FunctionalInstance::Gga(Box::new(
                    crate::gga::ItyhExchange::with_optx_omega(spin, recipe.cam_omega),
                )));
            }
            ids::XC_GGA_X_ITYH_PBE => {
                return Some(FunctionalInstance::Gga(Box::new(
                    crate::gga::ItyhExchange::with_pbe_omega(spin, recipe.cam_omega),
                )));
            }
            ids::XC_GGA_C_LYPR => {
                return Some(FunctionalInstance::Gga(Box::new(
                    crate::gga::LyprCorrelation::with_omega(spin, recipe.cam_omega),
                )));
            }
            ids::XC_HYB_MGGA_X_PJS18 => {
                return Some(FunctionalInstance::Mgga(Box::new(
                    crate::mgga::Pjs18Exchange::with_omega(spin, recipe.cam_omega),
                )));
            }
            _ => {}
        }
    }

    let x2s = crate::constants::X2S_SPIN;
    let x_factor_c = crate::constants::X_FACTOR_C;
    match (id, spec.id) {
        // === Mixed MGGA/Hyb-MGGA component ext_params overrides ===
        (ids::XC_HYB_MGGA_XC_B94_HYB, ids::XC_MGGA_X_BR89) => Some(FunctionalInstance::Mgga(
            Box::new(crate::mgga::Br89Exchange::with_gamma(spin, 1.0)),
        )),
        (ids::XC_HYB_MGGA_XC_B94_HYB, ids::XC_MGGA_C_B94) => Some(FunctionalInstance::Mgga(
            Box::new(crate::mgga::B94Correlation::with_params(spin, 1.0, 0.88, 0.66)),
        )),
        (ids::XC_MGGA_X_MK00B, ids::XC_GGA_X_B88) => Some(FunctionalInstance::Gga(Box::new(
            Becke88Exchange::with_beta(spin, 0.0016),
        ))),
        (ids::XC_MGGA_XC_OTPSS_D, ids::XC_MGGA_X_TPSS) => Some(FunctionalInstance::Mgga(Box::new(
            TpssExchange::with_params(spin, 3.43, 0.75896, 0.165, 0.778, 0.41567),
        ))),
        (ids::XC_MGGA_XC_OTPSS_D, ids::XC_MGGA_C_TPSS) => Some(FunctionalInstance::Mgga(Box::new(
            TpssCorrelation::with_params(spin, 0.08861, 0.7, [0.53, 0.87, 0.50, 2.26]),
        ))),
        (ids::XC_HYB_MGGA_XC_PW6B95, ids::XC_GGA_X_MPW91) => Some(FunctionalInstance::Gga(
            Box::new(Pw91Exchange::with_mpw_params(spin, 0.00538, 1.7382 / (x2s * x2s), 3.8901)),
        )),
        (ids::XC_HYB_MGGA_XC_PW6B95, ids::XC_MGGA_C_BC95) => Some(FunctionalInstance::Mgga(
            Box::new(crate::mgga::Bc95Correlation::with_params(spin, 0.03668, 0.00262)),
        )),
        (ids::XC_HYB_MGGA_XC_PWB6K, ids::XC_GGA_X_MPW91) => Some(FunctionalInstance::Gga(
            Box::new(Pw91Exchange::with_mpw_params(spin, 0.00539, 1.7077 / (x2s * x2s), 4.0876)),
        )),
        (ids::XC_HYB_MGGA_XC_PWB6K, ids::XC_MGGA_C_BC95) => Some(FunctionalInstance::Mgga(
            Box::new(crate::mgga::Bc95Correlation::with_params(spin, 0.04120, 0.00353)),
        )),
        // === Mixed GGA/Hyb-GGA component ext_params overrides ===
        (ids::XC_GGA_XC_OBLYP_D, ids::XC_GGA_X_B88) => Some(FunctionalInstance::Gga(Box::new(
            Becke88Exchange::with_beta(spin, 0.00401),
        ))),
        (ids::XC_GGA_XC_OBLYP_D, ids::XC_GGA_C_LYP) => Some(FunctionalInstance::Gga(Box::new(
            LypCorrelation::with_params(spin, 0.05047, 0.140, 0.2196, 0.363),
        ))),
        (ids::XC_GGA_XC_OPWLYP_D, ids::XC_GGA_X_MPW91) => Some(FunctionalInstance::Gga(Box::new(
            Pw91Exchange::with_mpw_params(spin, 0.00402, 0.8894 / (x2s * x2s), 0.79),
        ))),
        (ids::XC_GGA_XC_OPWLYP_D, ids::XC_GGA_C_LYP) => Some(FunctionalInstance::Gga(Box::new(
            LypCorrelation::with_params(spin, 0.04960, 0.144, 0.2262, 0.346),
        ))),
        (ids::XC_GGA_XC_OPBE_D, ids::XC_GGA_X_PBE) => Some(FunctionalInstance::Gga(Box::new(
            PbeExchange::with_params(spin, 1.2010, 0.21198),
        ))),
        (ids::XC_GGA_XC_OPBE_D, ids::XC_GGA_C_PBE) => Some(FunctionalInstance::Gga(Box::new(
            PbeCorrelation::with_params(spin, 0.04636),
        ))),
        (ids::XC_GGA_XC_EDF1, ids::XC_GGA_X_B88) if idx == 1 => Some(FunctionalInstance::Gga(
            Box::new(Becke88Exchange::with_beta(spin, 0.0035)),
        )),
        (ids::XC_GGA_XC_EDF1, ids::XC_GGA_C_LYP) => Some(FunctionalInstance::Gga(Box::new(
            LypCorrelation::with_params(spin, 0.055, 0.158, 0.25, 0.3505),
        ))),
        (ids::XC_HYB_GGA_XC_EDF2, ids::XC_GGA_X_B88) if idx == 2 => Some(FunctionalInstance::Gga(
            Box::new(Becke88Exchange::with_beta(spin, 0.0035)),
        )),
        (ids::XC_HYB_GGA_XC_EDF2, ids::XC_GGA_C_LYP) if idx == 5 => Some(FunctionalInstance::Gga(
            Box::new(LypCorrelation::with_params(spin, 0.055, 0.158, 0.25, 0.3505)),
        )),
        (ids::XC_GGA_X_OPTPBE_VDW, ids::XC_GGA_X_PBE) => Some(FunctionalInstance::Gga(Box::new(
            PbeExchange::with_params(spin, 1.04804, 0.175519),
        ))),
        (ids::XC_GGA_X_OPTPBE_VDW, ids::XC_GGA_X_RPBE) => Some(FunctionalInstance::Gga(Box::new(
            RpbeExchange::with_params(spin, 1.04804, 0.175519),
        ))),
        (ids::XC_GGA_X_SOGGA, ids::XC_GGA_X_PBE) => Some(FunctionalInstance::Gga(Box::new(
            PbeExchange::with_params(spin, 0.552, 10.0 / 81.0),
        ))),
        (ids::XC_GGA_X_SOGGA, ids::XC_GGA_X_RPBE) => Some(FunctionalInstance::Gga(Box::new(
            RpbeExchange::with_params(spin, 0.552, 10.0 / 81.0),
        ))),
        (ids::XC_GGA_XC_MOHLYP, ids::XC_GGA_X_OPTX) => Some(FunctionalInstance::Gga(Box::new(
            OptxExchange::with_params(spin, 1.0, 1.292 / x_factor_c, 0.006),
        ))),
        (ids::XC_GGA_XC_MOHLYP2, ids::XC_GGA_X_OPTX) => Some(FunctionalInstance::Gga(Box::new(
            OptxExchange::with_params(spin, 1.05151, 1.8497564 / x_factor_c, 0.006),
        ))),
        (ids::XC_GGA_XC_KT3, ids::XC_GGA_X_KT1) => Some(FunctionalInstance::Gga(Box::new(
            crate::gga::Kt1Exchange::with_params(spin, -0.004, 0.1),
        ))),
        (ids::XC_HYB_GGA_XC_PBEB0, ids::XC_GGA_C_PBE) => Some(FunctionalInstance::Gga(Box::new(
            PbeCorrelation::with_params(spin, 0.050044),
        ))),
        (ids::XC_HYB_GGA_XC_PBE_MOLB0, ids::XC_GGA_C_PBE) => Some(FunctionalInstance::Gga(
            Box::new(PbeCorrelation::with_params(spin, 0.06288)),
        )),
        (ids::XC_HYB_GGA_XC_CAP0, ids::XC_GGA_C_PBE) => Some(FunctionalInstance::Gga(Box::new(
            PbeCorrelation::with_params(spin, 0.75 * crate::constants::BETA_PBE),
        ))),
        (ids::XC_HYB_GGA_XC_RELPBE0, ids::XC_GGA_X_PBE) => Some(FunctionalInstance::Gga(Box::new(
            PbeExchange::with_params(spin, 1.009008835630956, 0.04102242166916949),
        ))),
        (ids::XC_HYB_GGA_XC_RELPBE0, ids::XC_GGA_C_PBE) => Some(FunctionalInstance::Gga(Box::new(
            PbeCorrelation::with_params(spin, 0.06791249476107648),
        ))),
        (
            ids::XC_GGA_X_SSB | ids::XC_GGA_X_SSB_D | ids::XC_GGA_X_REVSSB_D,
            ids::XC_GGA_X_SSB_SW | ids::XC_GGA_X_KT1,
        ) => {
            let (a, b, c, d, e, f, u, delta) = match id {
                ids::XC_GGA_X_SSB => (1.071769, 0.137574, 0.187883, 0.137574, 6.635315, 0.995010, -1.205643, 0.1),
                ids::XC_GGA_X_SSB_D => (1.079966, 0.197465, 0.272729, 0.197465, 5.873645, 0.949488, -0.749940, 0.1),
                _ => (1.082138, 0.177998, 0.246582, 0.177998, 6.284673, 1.0, -0.618168, 0.1),
            };
            if spec.id == ids::XC_GGA_X_SSB_SW {
                Some(FunctionalInstance::Gga(Box::new(
                    crate::gga::SsbSwExchange::with_params(spin, a, b, c, d * (1.0 - u), e),
                )))
            } else {
                let kt_gamma = u * f * b * crate::constants::X2S_SPIN_SQ * x_factor_c;
                Some(FunctionalInstance::Gga(Box::new(
                    crate::gga::Kt1Exchange::with_params(spin, kt_gamma, delta),
                )))
            }
        }
        _ => create_functional(spec.id, spin),
    }
}
