//! Automatically generated complete catalog of all 702 functionals in LibXC 7.1.2

use crate::types::{DerivativeFlags, Family, FunctionalInfo, Kind};


pub mod ids {
    /// Slater exchange
    pub const XC_LDA_X: i32 = 1;
    /// Wigner
    pub const XC_LDA_C_WIGNER: i32 = 2;
    /// Random Phase Approximation (RPA)
    pub const XC_LDA_C_RPA: i32 = 3;
    /// Hedin & Lundqvist
    pub const XC_LDA_C_HL: i32 = 4;
    /// Gunnarsson & Lundqvist
    pub const XC_LDA_C_GL: i32 = 5;
    /// Slater's Xalpha
    pub const XC_LDA_C_XALPHA: i32 = 6;
    /// Vosko, Wilk & Nusair (VWN5)
    pub const XC_LDA_C_VWN: i32 = 7;
    /// Vosko, Wilk & Nusair (VWN5_RPA)
    pub const XC_LDA_C_VWN_RPA: i32 = 8;
    /// Perdew & Zunger
    pub const XC_LDA_C_PZ: i32 = 9;
    /// Perdew & Zunger (Modified)
    pub const XC_LDA_C_PZ_MOD: i32 = 10;
    /// Ortiz & Ballone (PZ parametrization)
    pub const XC_LDA_C_OB_PZ: i32 = 11;
    /// Perdew & Wang
    pub const XC_LDA_C_PW: i32 = 12;
    /// Perdew & Wang (modified)
    pub const XC_LDA_C_PW_MOD: i32 = 13;
    /// Ortiz & Ballone (PW parametrization)
    pub const XC_LDA_C_OB_PW: i32 = 14;
    /// AMGB (for 2D systems)
    pub const XC_LDA_C_2D_AMGB: i32 = 15;
    /// PRM (for 2D systems)
    pub const XC_LDA_C_2D_PRM: i32 = 16;
    /// von Barth & Hedin
    pub const XC_LDA_C_VBH: i32 = 17;
    /// Casula, Sorella & Senatore
    pub const XC_LDA_C_1D_CSS: i32 = 18;
    /// Slater exchange
    pub const XC_LDA_X_2D: i32 = 19;
    /// Teter 93
    pub const XC_LDA_XC_TETER93: i32 = 20;
    /// Exchange in 1D for an soft-Coulomb interaction
    pub const XC_LDA_X_1D_SOFT: i32 = 21;
    /// Modified LSD (version 1) of Proynov and Salahub
    pub const XC_LDA_C_ML1: i32 = 22;
    /// Modified LSD (version 2) of Proynov and Salahub
    pub const XC_LDA_C_ML2: i32 = 23;
    /// Gombas
    pub const XC_LDA_C_GOMBAS: i32 = 24;
    /// Perdew & Wang (fit to the RPA energy)
    pub const XC_LDA_C_PW_RPA: i32 = 25;
    /// P-F Loos correlation LDA
    pub const XC_LDA_C_1D_LOOS: i32 = 26;
    /// Ragot-Cortona
    pub const XC_LDA_C_RC04: i32 = 27;
    /// Vosko, Wilk & Nusair (VWN1)
    pub const XC_LDA_C_VWN_1: i32 = 28;
    /// Vosko, Wilk & Nusair (VWN2)
    pub const XC_LDA_C_VWN_2: i32 = 29;
    /// Vosko, Wilk & Nusair (VWN3)
    pub const XC_LDA_C_VWN_3: i32 = 30;
    /// Vosko, Wilk & Nusair (VWN4)
    pub const XC_LDA_C_VWN_4: i32 = 31;
    /// Minnesota GAM exhange functional
    pub const XC_GGA_X_GAM: i32 = 32;
    /// Minnesota GAM correlation functional
    pub const XC_GGA_C_GAM: i32 = 33;
    /// HCTH-A
    pub const XC_GGA_X_HCTH_A: i32 = 34;
    /// Engel and Vosko
    pub const XC_GGA_X_EV93: i32 = 35;
    /// Dispersionless Density Functional
    pub const XC_HYB_MGGA_X_DLDF: i32 = 36;
    /// Dispersionless Density Functional
    pub const XC_MGGA_C_DLDF: i32 = 37;
    /// Burke, Cancio, Gould, and Pittalis
    pub const XC_GGA_X_BCGP: i32 = 38;
    /// acGGA, asymptotically corrected GGA correlation
    pub const XC_GGA_C_ACGGA: i32 = 39;
    /// lambda_OC2(N) version of PBE
    pub const XC_GGA_X_LAMBDA_OC2_N: i32 = 40;
    /// Revised Becke 86 with modified gradient correction
    pub const XC_GGA_X_B86_R: i32 = 41;
    /// Zhao, Levy & Parr, Eq. (21)
    pub const XC_MGGA_XC_ZLP: i32 = 42;
    /// Zhao, Levy & Parr, Eq. (20)
    pub const XC_LDA_XC_ZLP: i32 = 43;
    /// lambda_CH(N) version of PBE
    pub const XC_GGA_X_LAMBDA_CH_N: i32 = 44;
    /// lambda_LO(N) version of PBE
    pub const XC_GGA_X_LAMBDA_LO_N: i32 = 45;
    /// HJS screened exchange B88 corrected version
    pub const XC_GGA_X_HJS_B88_V2: i32 = 46;
    /// Chiodo et al
    pub const XC_GGA_C_Q2D: i32 = 47;
    /// Chiodo et al
    pub const XC_GGA_X_Q2D: i32 = 48;
    /// Reparametrized PBE by del Campo, Gazquez, Trickey & Vela
    pub const XC_GGA_X_PBE_MOL: i32 = 49;
    /// Thomas-Fermi kinetic energy
    pub const XC_LDA_K_TF: i32 = 50;
    /// Lee and Parr Gaussian ansatz for the kinetic energy
    pub const XC_LDA_K_LP: i32 = 51;
    /// Thomas-Fermi plus von Weiszaecker correction
    pub const XC_GGA_K_TFVW: i32 = 52;
    /// interpolated version of revAPBE
    pub const XC_GGA_K_REVAPBEINT: i32 = 53;
    /// interpolated version of APBE
    pub const XC_GGA_K_APBEINT: i32 = 54;
    /// revised APBE
    pub const XC_GGA_K_REVAPBE: i32 = 55;
    /// Armiento & Kuemmel 2013
    pub const XC_GGA_X_AK13: i32 = 56;
    /// Meyer,  Wang, and Young
    pub const XC_GGA_K_MEYER: i32 = 57;
    /// Berland and Hyldgaard
    pub const XC_GGA_X_LV_RPW86: i32 = 58;
    /// PBE revised by Tognetti et al
    pub const XC_GGA_X_PBE_TCA: i32 = 59;
    /// PBE for hybrid interfaces
    pub const XC_GGA_X_PBEINT: i32 = 60;
    /// spin-dependent gradient correction to PBEint
    pub const XC_GGA_C_ZPBEINT: i32 = 61;
    /// PBE for hybrid interfaces
    pub const XC_GGA_C_PBEINT: i32 = 62;
    /// spin-dependent gradient correction to PBEsol
    pub const XC_GGA_C_ZPBESOL: i32 = 63;
    /// oTPSS-D functional of Goerigk and Grimme
    pub const XC_MGGA_XC_OTPSS_D: i32 = 64;
    /// oPBE-D functional of Goerigk and Grimme
    pub const XC_GGA_XC_OPBE_D: i32 = 65;
    /// oPWLYP-D functional of Goerigk and Grimme
    pub const XC_GGA_XC_OPWLYP_D: i32 = 66;
    /// oBLYP-D functional of Goerigk and Grimme
    pub const XC_GGA_XC_OBLYP_D: i32 = 67;
    /// VMT{8,4} with constraint satisfaction with mu = mu_GE
    pub const XC_GGA_X_VMT84_GE: i32 = 68;
    /// VMT{8,4} with constraint satisfaction with mu = mu_PBE
    pub const XC_GGA_X_VMT84_PBE: i32 = 69;
    /// Vela, Medel, and Trickey with mu = mu_GE
    pub const XC_GGA_X_VMT_GE: i32 = 70;
    /// Vela, Medel, and Trickey with mu = mu_PBE
    pub const XC_GGA_X_VMT_PBE: i32 = 71;
    /// Colle and Salvetti
    pub const XC_MGGA_C_CS: i32 = 72;
    /// Minnesota MN12-SX correlation functional
    pub const XC_MGGA_C_MN12_SX: i32 = 73;
    /// Minnesota MN12-L correlation functional
    pub const XC_MGGA_C_MN12_L: i32 = 74;
    /// Minnesota M11-L correlation functional
    pub const XC_MGGA_C_M11_L: i32 = 75;
    /// Minnesota M11 correlation functional
    pub const XC_MGGA_C_M11: i32 = 76;
    /// Minnesota M08-SO correlation functional
    pub const XC_MGGA_C_M08_SO: i32 = 77;
    /// Minnesota M08 correlation functional
    pub const XC_MGGA_C_M08_HX: i32 = 78;
    /// Minnesota N12-SX correlation functional
    pub const XC_GGA_C_N12_SX: i32 = 79;
    /// Minnesota N12 correlation functional
    pub const XC_GGA_C_N12: i32 = 80;
    /// Minnesota N12-SX exchange functional
    pub const XC_HYB_GGA_X_N12_SX: i32 = 81;
    /// Minnesota N12 exchange functional
    pub const XC_GGA_X_N12: i32 = 82;
    /// regularized TPSS correlation
    pub const XC_GGA_C_REGTPSS: i32 = 83;
    /// one-parameter progressive functional (Xalpha version)
    pub const XC_GGA_C_OP_XALPHA: i32 = 84;
    /// one-parameter progressive functional (G96 version)
    pub const XC_GGA_C_OP_G96: i32 = 85;
    /// one-parameter progressive functional (PBE version)
    pub const XC_GGA_C_OP_PBE: i32 = 86;
    /// one-parameter progressive functional (B88 version)
    pub const XC_GGA_C_OP_B88: i32 = 87;
    /// Filatov & Thiel correlation
    pub const XC_GGA_C_FT97: i32 = 88;
    /// PBE correlation to be used with the SSB exchange
    pub const XC_GGA_C_SPBE: i32 = 89;
    /// Swart, Sola and Bickelhaupt correction to PBE
    pub const XC_GGA_X_SSB_SW: i32 = 90;
    /// Swart, Sola and Bickelhaupt
    pub const XC_GGA_X_SSB: i32 = 91;
    /// Swart, Sola and Bickelhaupt dispersion
    pub const XC_GGA_X_SSB_D: i32 = 92;
    /// HCTH/407+
    pub const XC_GGA_XC_HCTH_407P: i32 = 93;
    /// HCTH p=7/6
    pub const XC_GGA_XC_HCTH_P76: i32 = 94;
    /// HCTH p=1/4
    pub const XC_GGA_XC_HCTH_P14: i32 = 95;
    /// Becke 97 GGA-1
    pub const XC_GGA_XC_B97_GGA1: i32 = 96;
    /// HCTH-A
    pub const XC_GGA_C_HCTH_A: i32 = 97;
    /// BPCCAC (GRAC for the energy)
    pub const XC_GGA_X_BPCCAC: i32 = 98;
    /// Tognetti, Cortona, Adamo (revised)
    pub const XC_GGA_C_REVTCA: i32 = 99;
    /// Tognetti, Cortona, Adamo
    pub const XC_GGA_C_TCA: i32 = 100;
    /// Perdew, Burke & Ernzerhof
    pub const XC_GGA_X_PBE: i32 = 101;
    /// Revised PBE from Zhang & Yang
    pub const XC_GGA_X_PBE_R: i32 = 102;
    /// Becke 86
    pub const XC_GGA_X_B86: i32 = 103;
    /// Becke's original half-and-half functional: 50% HF and 50% LDA xc
    pub const XC_HYB_LDA_XC_B93: i32 = 104;
    /// Becke 86 with modified gradient correction
    pub const XC_GGA_X_B86_MGC: i32 = 105;
    /// Becke 88
    pub const XC_GGA_X_B88: i32 = 106;
    /// Gill 96
    pub const XC_GGA_X_G96: i32 = 107;
    /// Perdew & Wang 86
    pub const XC_GGA_X_PW86: i32 = 108;
    /// Perdew & Wang 91
    pub const XC_GGA_X_PW91: i32 = 109;
    /// Handy & Cohen OPTX 01
    pub const XC_GGA_X_OPTX: i32 = 110;
    /// dePristo & Kress 87 version R1
    pub const XC_GGA_X_DK87_R1: i32 = 111;
    /// dePristo & Kress 87 version R2
    pub const XC_GGA_X_DK87_R2: i32 = 112;
    /// Lacks & Gordon 93
    pub const XC_GGA_X_LG93: i32 = 113;
    /// Filatov & Thiel 97 (version A)
    pub const XC_GGA_X_FT97_A: i32 = 114;
    /// Filatov & Thiel 97 (version B)
    pub const XC_GGA_X_FT97_B: i32 = 115;
    /// Perdew, Burke & Ernzerhof SOL
    pub const XC_GGA_X_PBE_SOL: i32 = 116;
    /// Hammer, Hansen, and Norskov
    pub const XC_GGA_X_RPBE: i32 = 117;
    /// Wu & Cohen
    pub const XC_GGA_X_WC: i32 = 118;
    /// mPW91 of Adamo & Barone
    pub const XC_GGA_X_MPW91: i32 = 119;
    /// Armiento & Mattsson 05
    pub const XC_GGA_X_AM05: i32 = 120;
    /// Madsen 07
    pub const XC_GGA_X_PBEA: i32 = 121;
    /// Adamo & Barone modification to PBE
    pub const XC_GGA_X_MPBE: i32 = 122;
    /// Extended PBE by Xu & Goddard III
    pub const XC_GGA_X_XPBE: i32 = 123;
    /// Becke 86 with modified gradient correction for 2D
    pub const XC_GGA_X_2D_B86_MGC: i32 = 124;
    /// Bayesian best fit for the enhancement factor
    pub const XC_GGA_X_BAYESIAN: i32 = 125;
    /// Reparametrized PBE by Pedroza, Silva & Capelle
    pub const XC_GGA_X_PBE_JSJR: i32 = 126;
    /// Becke 88 in 2D
    pub const XC_GGA_X_2D_B88: i32 = 127;
    /// Becke 86 in 2D
    pub const XC_GGA_X_2D_B86: i32 = 128;
    /// Perdew, Burke & Ernzerhof in 2D
    pub const XC_GGA_X_2D_PBE: i32 = 129;
    /// Perdew, Burke & Ernzerhof
    pub const XC_GGA_C_PBE: i32 = 130;
    /// Lee, Yang & Parr
    pub const XC_GGA_C_LYP: i32 = 131;
    /// Perdew 86
    pub const XC_GGA_C_P86: i32 = 132;
    /// Perdew, Burke & Ernzerhof SOL
    pub const XC_GGA_C_PBE_SOL: i32 = 133;
    /// Perdew & Wang 91
    pub const XC_GGA_C_PW91: i32 = 134;
    /// Armiento & Mattsson 05
    pub const XC_GGA_C_AM05: i32 = 135;
    /// Extended PBE by Xu & Goddard III
    pub const XC_GGA_C_XPBE: i32 = 136;
    /// Langreth & Mehl
    pub const XC_GGA_C_LM: i32 = 137;
    /// Reparametrized PBE by Pedroza, Silva & Capelle
    pub const XC_GGA_C_PBE_JRGX: i32 = 138;
    /// opt-Becke 88 for vdW
    pub const XC_GGA_X_OPTB88_VDW: i32 = 139;
    /// Reparametrized PBE for vdW
    pub const XC_GGA_X_PBEK1_VDW: i32 = 140;
    /// Reparametrized PBE for vdW
    pub const XC_GGA_X_OPTPBE_VDW: i32 = 141;
    /// Regularized PBE
    pub const XC_GGA_X_RGE2: i32 = 142;
    /// Regularized PBE
    pub const XC_GGA_C_RGE2: i32 = 143;
    /// Refitted Perdew & Wang 86
    pub const XC_GGA_X_RPW86: i32 = 144;
    /// Exchange part of Keal and Tozer version 1
    pub const XC_GGA_X_KT1: i32 = 145;
    /// Keal and Tozer, version 2
    pub const XC_GGA_XC_KT2: i32 = 146;
    /// Wilson & Levy
    pub const XC_GGA_C_WL: i32 = 147;
    /// Wilson & Ivanov
    pub const XC_GGA_C_WI: i32 = 148;
    /// Modified Becke 88 for proton transfer
    pub const XC_GGA_X_MB88: i32 = 149;
    /// Second-order generalized gradient approximation
    pub const XC_GGA_X_SOGGA: i32 = 150;
    /// Second-order generalized gradient approximation 2011
    pub const XC_GGA_X_SOGGA11: i32 = 151;
    /// Second-order generalized gradient approximation 2011
    pub const XC_GGA_C_SOGGA11: i32 = 152;
    /// Wilson & Ivanov initial version
    pub const XC_GGA_C_WI0: i32 = 153;
    /// Tozer and Handy v. 1
    pub const XC_GGA_XC_TH1: i32 = 154;
    /// Tozer and Handy v. 2
    pub const XC_GGA_XC_TH2: i32 = 155;
    /// Tozer and Handy v. 3
    pub const XC_GGA_XC_TH3: i32 = 156;
    /// Tozer and Handy v. 4
    pub const XC_GGA_XC_TH4: i32 = 157;
    /// C09x to be used with the VdW of Rutgers-Chalmers
    pub const XC_GGA_X_C09X: i32 = 158;
    /// To be used with HYB_GGA_X_SOGGA11_X
    pub const XC_GGA_C_SOGGA11_X: i32 = 159;
    /// van Leeuwen & Baerends
    pub const XC_GGA_X_LB: i32 = 160;
    /// HCTH/93
    pub const XC_GGA_XC_HCTH_93: i32 = 161;
    /// HCTH/120
    pub const XC_GGA_XC_HCTH_120: i32 = 162;
    /// HCTH/147
    pub const XC_GGA_XC_HCTH_147: i32 = 163;
    /// HCTH/407
    pub const XC_GGA_XC_HCTH_407: i32 = 164;
    /// EDF1
    pub const XC_GGA_XC_EDF1: i32 = 165;
    /// XLYP
    pub const XC_GGA_XC_XLYP: i32 = 166;
    /// Keal and Tozer, version 1
    pub const XC_GGA_XC_KT1: i32 = 167;
    /// lsPBE, a PW91-like modification of PBE exchange
    pub const XC_GGA_X_LSPBE: i32 = 168;
    /// lsRPBE, a PW91-like modification of RPBE
    pub const XC_GGA_X_LSRPBE: i32 = 169;
    /// Becke 97-D
    pub const XC_GGA_XC_B97_D: i32 = 170;
    /// Becke 86 reoptimized for use with vdW functional of Dion et al
    pub const XC_GGA_X_OPTB86B_VDW: i32 = 171;
    /// Revised Minnesota M11 correlation functional
    pub const XC_MGGA_C_REVM11: i32 = 172;
    /// PBE1W
    pub const XC_GGA_XC_PBE1W: i32 = 173;
    /// mPWLYP1w
    pub const XC_GGA_XC_MPWLYP1W: i32 = 174;
    /// PBELYP1W
    pub const XC_GGA_XC_PBELYP1W: i32 = 175;
    /// acGGA+, asymptotically corrected GGA correlation+
    pub const XC_GGA_C_ACGGAP: i32 = 176;
    /// LDA hybrid exchange (LDA0)
    pub const XC_HYB_LDA_XC_LDA0: i32 = 177;
    /// CAM version of LDA0
    pub const XC_HYB_LDA_XC_CAM_LDA0: i32 = 178;
    /// Becke 88 reoptimized with the 6-311G** basis set
    pub const XC_GGA_X_B88_6311G: i32 = 179;
    /// Nearly correct asymptotic potential
    pub const XC_GGA_X_NCAP: i32 = 180;
    /// NCAP exchange + P86 correlation
    pub const XC_GGA_XC_NCAP: i32 = 181;
    /// van Leeuwen & Baerends modified
    pub const XC_GGA_X_LBM: i32 = 182;
    /// Exchange form based on Ou-Yang and Levy v.2
    pub const XC_GGA_X_OL2: i32 = 183;
    /// mu fixed from the semiclassical neutral atom
    pub const XC_GGA_X_APBE: i32 = 184;
    /// mu fixed from the semiclassical neutral atom
    pub const XC_GGA_K_APBE: i32 = 185;
    /// mu fixed from the semiclassical neutral atom
    pub const XC_GGA_C_APBE: i32 = 186;
    /// Tran and Wesolowski set 1 (Table II)
    pub const XC_GGA_K_TW1: i32 = 187;
    /// Tran and Wesolowski set 2 (Table II)
    pub const XC_GGA_K_TW2: i32 = 188;
    /// Tran and Wesolowski set 3 (Table II)
    pub const XC_GGA_K_TW3: i32 = 189;
    /// Tran and Wesolowski set 4 (Table II)
    pub const XC_GGA_K_TW4: i32 = 190;
    /// Haas, Tran, Blaha, and Schwarz
    pub const XC_GGA_X_HTBS: i32 = 191;
    /// Constantin et al based on the Airy gas
    pub const XC_GGA_X_AIRY: i32 = 192;
    /// Local Airy Gas
    pub const XC_GGA_X_LAG: i32 = 193;
    /// Functional for organometallic chemistry
    pub const XC_GGA_XC_MOHLYP: i32 = 194;
    /// Functional for barrier heights
    pub const XC_GGA_XC_MOHLYP2: i32 = 195;
    /// Tozer and Handy v. FL
    pub const XC_LDA_XC_TH_FL: i32 = 196;
    /// Tozer and Handy v. FC
    pub const XC_GGA_XC_TH_FC: i32 = 197;
    /// Tozer and Handy v. FCFO
    pub const XC_GGA_XC_TH_FCFO: i32 = 198;
    /// Tozer and Handy v. FCO
    pub const XC_GGA_XC_TH_FCO: i32 = 199;
    /// Optimized correlation functional of Cohen and Handy
    pub const XC_GGA_C_OPTC: i32 = 200;
    /// Local tau approximation
    pub const XC_MGGA_X_LTA: i32 = 201;
    /// Tao, Perdew, Staroverov & Scuseria
    pub const XC_MGGA_X_TPSS: i32 = 202;
    /// Minnesota M06-L exchange functional
    pub const XC_MGGA_X_M06_L: i32 = 203;
    /// GVT4 (X part of VSXC)
    pub const XC_MGGA_X_GVT4: i32 = 204;
    /// tau-HCTH from Boese and Handy
    pub const XC_MGGA_X_TAU_HCTH: i32 = 205;
    /// Becke-Roussel 89, gamma = 0.8
    pub const XC_MGGA_X_BR89: i32 = 206;
    /// Becke & Johnson 06
    pub const XC_MGGA_X_BJ06: i32 = 207;
    /// Tran & Blaha 09
    pub const XC_MGGA_X_TB09: i32 = 208;
    /// Rasanen, Pittalis & Proetto 09
    pub const XC_MGGA_X_RPP09: i32 = 209;
    /// Pittalis-Rasanen-Helbig-Gross 2007
    pub const XC_MGGA_X_2D_PRHG07: i32 = 210;
    /// PRHG07 with Pittalis-Rasanen-Proetto 2010 correction
    pub const XC_MGGA_X_2D_PRHG07_PRP10: i32 = 211;
    /// revised Tao, Perdew, Staroverov & Scuseria
    pub const XC_MGGA_X_REVTPSS: i32 = 212;
    /// Perdew, Kurth, Zupan, and Blaha
    pub const XC_MGGA_X_PKZB: i32 = 213;
    /// Becke-Roussel 89, gamma = 1.0
    pub const XC_MGGA_X_BR89_1: i32 = 214;
    /// Engel, Chevary, Macdonald and Vosko
    pub const XC_GGA_X_ECMV92: i32 = 215;
    /// Perdew, Burke & Ernzerhof based on VWN correlation
    pub const XC_GGA_C_PBE_VWN: i32 = 216;
    /// Perdew 86 with more accurate value for ftilde
    pub const XC_GGA_C_P86_FT: i32 = 217;
    /// RATIONAL$^{p}$ by Lehtomaki and Lopez-Acevedo (by default $p=3/2$, $C_{2}=0.7687$)
    pub const XC_GGA_K_RATIONAL_P: i32 = 218;
    /// PG1 (Pauli-Gaussian) functional by Constantin, Fabiano, and Della Sala
    pub const XC_GGA_K_PG1: i32 = 219;
    /// PGSL025 (Pauli-Gaussian) functional by Constantin, Fabiano, and Della Sala
    pub const XC_MGGA_K_PGSL025: i32 = 220;
    /// MS exchange of Sun, Xiao, and Ruzsinszky
    pub const XC_MGGA_X_MS0: i32 = 221;
    /// MS1 exchange of Sun, et al
    pub const XC_MGGA_X_MS1: i32 = 222;
    /// MS2 exchange of Sun, et al
    pub const XC_MGGA_X_MS2: i32 = 223;
    /// MS2 hybrid exchange of Sun, et al
    pub const XC_HYB_MGGA_X_MS2H: i32 = 224;
    /// Tsuneda and Hirao
    pub const XC_MGGA_X_TH: i32 = 225;
    /// Minnesota M11-L exchange functional
    pub const XC_MGGA_X_M11_L: i32 = 226;
    /// Minnesota MN12-L exchange functional
    pub const XC_MGGA_X_MN12_L: i32 = 227;
    /// MS2 exchange of Sun, et al with revised value for c
    pub const XC_MGGA_X_MS2_REV: i32 = 228;
    /// Cancio and Chou 2006
    pub const XC_MGGA_XC_CC06: i32 = 229;
    /// Ghosh-Parr 1986 meta-GGA exchange, later reinvestigated by Manby and Knowles
    pub const XC_MGGA_X_GP86: i32 = 230;
    /// Tao, Perdew, Staroverov & Scuseria
    pub const XC_MGGA_C_TPSS: i32 = 231;
    /// VSXC (correlation part)
    pub const XC_MGGA_C_VSXC: i32 = 232;
    /// Minnesota M06-L correlation functional
    pub const XC_MGGA_C_M06_L: i32 = 233;
    /// Minnesota M06-HF correlation functional
    pub const XC_MGGA_C_M06_HF: i32 = 234;
    /// Minnesota M06 correlation functional
    pub const XC_MGGA_C_M06: i32 = 235;
    /// Minnesota M06-2X correlation functional
    pub const XC_MGGA_C_M06_2X: i32 = 236;
    /// Minnesota M05 correlation functional
    pub const XC_MGGA_C_M05: i32 = 237;
    /// Minnesota M05-2X correlation functional
    pub const XC_MGGA_C_M05_2X: i32 = 238;
    /// Perdew, Kurth, Zupan, and Blaha
    pub const XC_MGGA_C_PKZB: i32 = 239;
    /// Becke correlation 95
    pub const XC_MGGA_C_BC95: i32 = 240;
    /// revised TPSS correlation
    pub const XC_MGGA_C_REVTPSS: i32 = 241;
    /// TPSSLYP1W
    pub const XC_MGGA_XC_TPSSLYP1W: i32 = 242;
    /// Exchange for accurate virtual orbital energies (v. B)
    pub const XC_MGGA_X_MK00B: i32 = 243;
    /// functional with balanced localization
    pub const XC_MGGA_X_BLOC: i32 = 244;
    /// Modified Tao, Perdew, Staroverov & Scuseria
    pub const XC_MGGA_X_MODTPSS: i32 = 245;
    /// Semilocal dynamical correlation
    pub const XC_GGA_C_PBELOC: i32 = 246;
    /// Semilocal dynamical correlation
    pub const XC_MGGA_C_TPSSLOC: i32 = 247;
    /// Minnesota MN12-SX hybrid exchange functional
    pub const XC_HYB_MGGA_X_MN12_SX: i32 = 248;
    /// mBEEF exchange
    pub const XC_MGGA_X_MBEEF: i32 = 249;
    /// mBEEF-vdW exchange
    pub const XC_MGGA_X_MBEEFVDW: i32 = 250;
    /// Tao and Mo 2016 correlation
    pub const XC_MGGA_C_TM: i32 = 251;
    /// Perdew 86 based on VWN5 correlation
    pub const XC_GGA_C_P86VWN: i32 = 252;
    /// Perdew 86 based on VWN5 correlation, with more accurate value for ftilde
    pub const XC_GGA_C_P86VWN_FT: i32 = 253;
    /// B97M-V exchange-correlation functional
    pub const XC_MGGA_XC_B97M_V: i32 = 254;
    /// Vydrov and Van Voorhis
    pub const XC_GGA_XC_VV10: i32 = 255;
    /// Jemmer-Knowles meta-GGA exchange
    pub const XC_MGGA_X_JK: i32 = 256;
    /// MVS exchange of Sun, Perdew, and Ruzsinszky
    pub const XC_MGGA_X_MVS: i32 = 257;
    /// PBE for formation energies
    pub const XC_GGA_C_PBEFE: i32 = 258;
    /// Karasiev, Sjostrom, Dufty & Trickey
    pub const XC_LDA_XC_KSDT: i32 = 259;
    /// Minnesota MN15-L exchange functional
    pub const XC_MGGA_X_MN15_L: i32 = 260;
    /// Minnesota MN15-L correlation functional
    pub const XC_MGGA_C_MN15_L: i32 = 261;
    /// one-parameter progressive functional (PW91 version)
    pub const XC_GGA_C_OP_PW91: i32 = 262;
    /// SCAN exchange of Sun, Ruzsinszky, and Perdew
    pub const XC_MGGA_X_SCAN: i32 = 263;
    /// SCAN hybrid exchange (SCAN0)
    pub const XC_HYB_MGGA_X_SCAN0: i32 = 264;
    /// PBE for formation energies
    pub const XC_GGA_X_PBEFE: i32 = 265;
    /// version of B97 by Cohen and Handy
    pub const XC_HYB_GGA_XC_B97_1P: i32 = 266;
    /// SCAN correlation of Sun, Ruzsinszky, and Perdew
    pub const XC_MGGA_C_SCAN: i32 = 267;
    /// Minnesota MN15 hybrid exchange functional
    pub const XC_HYB_MGGA_X_MN15: i32 = 268;
    /// Minnesota MN15 correlation functional
    pub const XC_MGGA_C_MN15: i32 = 269;
    /// Correct Asymptotic Potential
    pub const XC_GGA_X_CAP: i32 = 270;
    /// Non-empirical (excogitated) B88 functional of Becke and Elliott
    pub const XC_GGA_X_EB88: i32 = 271;
    /// Reparametrized PBE by del Campo, Gazquez, Trickey & Vela
    pub const XC_GGA_C_PBE_MOL: i32 = 272;
    /// PBEmol0
    pub const XC_HYB_GGA_XC_PBE_MOL0: i32 = 273;
    /// PBEsol0
    pub const XC_HYB_GGA_XC_PBE_SOL0: i32 = 274;
    /// PBEbeta0
    pub const XC_HYB_GGA_XC_PBEB0: i32 = 275;
    /// PBEmolbeta0
    pub const XC_HYB_GGA_XC_PBE_MOLB0: i32 = 276;
    /// gamma-TFvW form by Acharya et al [$g = 1 - 1.513/N^{0.35}]$
    pub const XC_GGA_K_ABSP3: i32 = 277;
    /// gamma-TFvW form by Acharya et al [$g = l = 1/(1 + 1.332/N^{1/3})$]
    pub const XC_GGA_K_ABSP4: i32 = 278;
    /// Boese-Martin for kinetics
    pub const XC_HYB_MGGA_X_BMK: i32 = 279;
    /// Boese-Martin correlation for kinetics
    pub const XC_GGA_C_BMK: i32 = 280;
    /// correlation part of tau-hcth
    pub const XC_GGA_C_TAU_HCTH: i32 = 281;
    /// Hybrid version of tau-HCTH
    pub const XC_HYB_MGGA_X_TAU_HCTH: i32 = 282;
    /// correlation part of hyb-tau-hcth
    pub const XC_GGA_C_HYB_TAU_HCTH: i32 = 283;
    /// Becke 2000
    pub const XC_MGGA_X_B00: i32 = 284;
    /// BEEF-vdW exchange
    pub const XC_GGA_X_BEEFVDW: i32 = 285;
    /// BEEF-vdW exchange-correlation
    pub const XC_GGA_XC_BEEFVDW: i32 = 286;
    /// Chachiyo simple 2 parameter correlation
    pub const XC_LDA_C_CHACHIYO: i32 = 287;
    /// high local exchange 2017
    pub const XC_MGGA_XC_HLE17: i32 = 288;
    /// Liu-Parr correlation
    pub const XC_LDA_C_LP96: i32 = 289;
    /// PBE50
    pub const XC_HYB_GGA_XC_PBE50: i32 = 290;
    /// Gradient-regulated connection-based correction for the PBE exchange
    pub const XC_GGA_X_PBETRANS: i32 = 291;
    /// SCAN + rVV10 correlation
    pub const XC_MGGA_C_SCAN_RVV10: i32 = 292;
    /// Minnesota revM06-L exchange functional
    pub const XC_MGGA_X_REVM06_L: i32 = 293;
    /// Minnesota revM06-L correlation functional
    pub const XC_MGGA_C_REVM06_L: i32 = 294;
    /// Minnesota M08-HX hybrid exchange functional
    pub const XC_HYB_MGGA_X_M08_HX: i32 = 295;
    /// Minnesota M08-SO hybrid exchange functional
    pub const XC_HYB_MGGA_X_M08_SO: i32 = 296;
    /// Minnesota M11 hybrid exchange functional
    pub const XC_HYB_MGGA_X_M11: i32 = 297;
    /// Chachiyo exchange
    pub const XC_GGA_X_CHACHIYO: i32 = 298;
    /// TPSS for surface adsorption
    pub const XC_MGGA_X_RTPSS: i32 = 299;
    /// MS2beta exchange of Furness and Sun
    pub const XC_MGGA_X_MS2B: i32 = 300;
    /// Revised Minnesota M11 hybrid exchange functional
    pub const XC_HYB_MGGA_X_REVM11: i32 = 304;
    /// Revised Minnesota M06 hybrid exchange functional
    pub const XC_HYB_MGGA_X_REVM06: i32 = 305;
    /// Revised Minnesota M06 correlation functional
    pub const XC_MGGA_C_REVM06: i32 = 306;
    /// Chachiyo simple 2 parameter correlation with modified spin scaling
    pub const XC_LDA_C_CHACHIYO_MOD: i32 = 307;
    /// Karasiev reparameterization of Chachiyo
    pub const XC_LDA_C_KARASIEV_MOD: i32 = 308;
    /// Chachiyo simple GGA correlation
    pub const XC_GGA_C_CHACHIYO: i32 = 309;
    /// Minnesota M06-SX short-range hybrid exchange functional
    pub const XC_HYB_MGGA_X_M06_SX: i32 = 310;
    /// Minnesota M06-SX correlation functional
    pub const XC_MGGA_C_M06_SX: i32 = 311;
    /// Revised Swart, Sola and Bickelhaupt dispersion
    pub const XC_GGA_X_REVSSB_D: i32 = 312;
    /// ccDF: coupled-cluster motivated density functional
    pub const XC_GGA_C_CCDF: i32 = 313;
    /// HF + LYP correlation
    pub const XC_HYB_GGA_XC_HFLYP: i32 = 314;
    /// B3P86, NWChem version
    pub const XC_HYB_GGA_XC_B3P86_NWCHEM: i32 = 315;
    /// PW91, alternate version with more digits
    pub const XC_GGA_X_PW91_MOD: i32 = 316;
    /// Xie, Wu, and Zhao interpolation ansatz without fitting parameters
    pub const XC_LDA_C_W20: i32 = 317;
    /// Corrected KSDT by Karasiev, Dufty and Trickey
    pub const XC_LDA_XC_CORRKSDT: i32 = 318;
    /// Filatov and Thiel 1998 meta-GGA exchange
    pub const XC_MGGA_X_FT98: i32 = 319;
    /// Perdew, Burke & Ernzerhof with less precise value for beta
    pub const XC_GGA_X_PBE_MOD: i32 = 320;
    /// Perdew, Burke & Ernzerhof with parameter values used in Gaussian
    pub const XC_GGA_X_PBE_GAUSSIAN: i32 = 321;
    /// Perdew, Burke & Ernzerhof with parameters from Gaussian
    pub const XC_GGA_C_PBE_GAUSSIAN: i32 = 322;
    /// Tao, Perdew, Staroverov & Scuseria with parameters from Gaussian
    pub const XC_MGGA_C_TPSS_GAUSSIAN: i32 = 323;
    /// Nearly correct asymptotic potential revised
    pub const XC_GGA_X_NCAPR: i32 = 324;
    /// relPBE0 a.k.a. relPBE: PBE0 refitted for actinide compounds
    pub const XC_HYB_GGA_XC_RELPBE0: i32 = 325;
    /// Exact exchange-like exchange of Aschebrock et al
    pub const XC_MGGA_X_EEL: i32 = 326;
    /// Becke 97-3c by Grimme et. al.
    pub const XC_GGA_XC_B97_3C: i32 = 327;
    /// epc17(-1): electron-proton correlation 2017
    pub const XC_LDA_C_EPC17: i32 = 328;
    /// epc17-2: electron-proton correlation 2017 for proton affinities
    pub const XC_LDA_C_EPC17_2: i32 = 329;
    /// epc18-1: electron-proton correlation 2018
    pub const XC_LDA_C_EPC18_1: i32 = 330;
    /// epc18-2: electron-proton correlation 2018 for proton affinities
    pub const XC_LDA_C_EPC18_2: i32 = 331;
    /// dispersionless-optimized B97
    pub const XC_GGA_XC_DLB97: i32 = 332;
    /// Modified SCAN (mSCAN) exchange of Desmarais, Erba, Vignale, and Pittalis
    pub const XC_MGGA_X_MSCAN: i32 = 333;
    /// Modified SCAN (mSCAN) correlation of Desmarais, Erba, Vignale, and Pittalis
    pub const XC_MGGA_C_MSCAN: i32 = 334;
    /// PBE reparametrization (version 1) for band gaps
    pub const XC_GGA_X_T_PBE1: i32 = 335;
    /// PBE reparametrization (version 2) for band gaps
    pub const XC_GGA_X_T_PBE2: i32 = 336;
    /// SLOC reparametrization for band gaps
    pub const XC_LDA_X_T_SLOC: i32 = 337;
    /// Exchange part of type-I band gap functional by Bhattacharjee, Koshi and Lee
    pub const XC_GGA_X_BKL1: i32 = 338;
    /// Exchange part of type-II band gap functional by Bhattacharjee, Koshi and Lee
    pub const XC_GGA_X_BKL2: i32 = 339;
    /// Minnesota CF22D hybrid exchange functional
    pub const XC_HYB_MGGA_X_CF22D: i32 = 340;
    /// Minnesota CF22D correlation functional
    pub const XC_MGGA_C_CF22D: i32 = 341;
    /// Lebeda-Aschebrock-Kummel meta-GGA exchange
    pub const XC_MGGA_X_LAK: i32 = 342;
    /// Correlation part of type-I band gap functional by Bhattacharjee, Koshi and Lee
    pub const XC_GGA_C_BKL1: i32 = 343;
    /// Correlation part of type-II band gap functional by Bhattacharjee, Koshi and Lee
    pub const XC_GGA_C_BKL2: i32 = 344;
    /// Lebeda-Aschebrock-Kummel meta-GGA correlation
    pub const XC_MGGA_C_LAK: i32 = 345;
    /// Becke 88 reoptimized by Chakraborty et al for use with vdW functional
    pub const XC_GGA_X_DF3_OPT1: i32 = 346;
    /// Becke 86 reoptimized by Chakraborty et al for use with vdW functional
    pub const XC_GGA_X_DF3_OPT2: i32 = 347;
    /// HLE17 reparametrization for band gaps
    pub const XC_MGGA_XC_T_HLE17: i32 = 348;
    /// Barbiellini & Jarlborg 89
    pub const XC_LDA_C_BJ89: i32 = 349;
    /// Lee, Lee & Parr reparametrization of B88
    pub const XC_GGA_X_LLP: i32 = 350;
    /// Liu-Parr correlation with 4 parameters
    pub const XC_LDA_C_LP96_B: i32 = 351;
    /// Liu-Parr kinetic with 4 parameters
    pub const XC_LDA_K_LP96_B: i32 = 352;
    /// Random Phase Approximation based Functional (RPAF)
    pub const XC_LDA_C_RPAF: i32 = 353;
    /// CAM-B3LYP retuned for core electron ionization energies
    pub const XC_HYB_GGA_XC_CQTP25: i32 = 385;
    /// Self-interaction corrected correlation functional by Schmidt et al
    pub const XC_MGGA_C_CC: i32 = 387;
    /// Iso-orbital corrected LDA correlation by Lebeda et al
    pub const XC_MGGA_C_CCALDA: i32 = 388;
    /// BR3P86 hybrid meta-GGA from Neumann and Handy
    pub const XC_HYB_MGGA_XC_BR3P86: i32 = 389;
    /// CASE21: Constrained And Smoothed semi-Empirical 2021 functional
    pub const XC_HYB_GGA_XC_CASE21: i32 = 390;
    /// Revised regTM correlation by Jana et al
    pub const XC_MGGA_C_RREGTM: i32 = 391;
    /// PBE-2X: PBE0 with 56% exact exchange
    pub const XC_HYB_GGA_XC_PBE_2X: i32 = 392;
    /// PBE38: PBE0 with 3/8 = 37.5% exact exchange
    pub const XC_HYB_GGA_XC_PBE38: i32 = 393;
    /// B3LYP with VWN functional 3 instead of RPA
    pub const XC_HYB_GGA_XC_B3LYP3: i32 = 394;
    /// CAM-O3LYP
    pub const XC_HYB_GGA_XC_CAM_O3LYP: i32 = 395;
    /// TPSS0 with 25% exact exchange
    pub const XC_HYB_MGGA_XC_TPSS0: i32 = 396;
    /// Becke 1994 meta-GGA correlation
    pub const XC_MGGA_C_B94: i32 = 397;
    /// Becke 1994 hybrid meta-GGA
    pub const XC_HYB_MGGA_XC_B94_HYB: i32 = 398;
    /// wB97X-D3 range-separated functional
    pub const XC_HYB_GGA_XC_WB97X_D3: i32 = 399;
    /// LC version of BLYP
    pub const XC_HYB_GGA_XC_LC_BLYP: i32 = 400;
    /// The original (ACM, B3PW91) hybrid of Becke
    pub const XC_HYB_GGA_XC_B3PW91: i32 = 401;
    /// B3LYP
    pub const XC_HYB_GGA_XC_B3LYP: i32 = 402;
    /// B3P86
    pub const XC_HYB_GGA_XC_B3P86: i32 = 403;
    /// O3LYP
    pub const XC_HYB_GGA_XC_O3LYP: i32 = 404;
    /// mPW1K
    pub const XC_HYB_GGA_XC_MPW1K: i32 = 405;
    /// PBEH (PBE0)
    pub const XC_HYB_GGA_XC_PBEH: i32 = 406;
    /// Becke 97
    pub const XC_HYB_GGA_XC_B97: i32 = 407;
    /// Becke 97-1
    pub const XC_HYB_GGA_XC_B97_1: i32 = 408;
    /// APF hybrid functional
    pub const XC_HYB_GGA_XC_APF: i32 = 409;
    /// Becke 97-2
    pub const XC_HYB_GGA_XC_B97_2: i32 = 410;
    /// X3LYP
    pub const XC_HYB_GGA_XC_X3LYP: i32 = 411;
    /// B1WC
    pub const XC_HYB_GGA_XC_B1WC: i32 = 412;
    /// Boese-Martin for Kinetics
    pub const XC_HYB_GGA_XC_B97_K: i32 = 413;
    /// Becke 97-3
    pub const XC_HYB_GGA_XC_B97_3: i32 = 414;
    /// MPW3PW of Adamo & Barone
    pub const XC_HYB_GGA_XC_MPW3PW: i32 = 415;
    /// B1LYP
    pub const XC_HYB_GGA_XC_B1LYP: i32 = 416;
    /// B1PW91
    pub const XC_HYB_GGA_XC_B1PW91: i32 = 417;
    /// mPW1PW
    pub const XC_HYB_GGA_XC_MPW1PW: i32 = 418;
    /// MPW3LYP
    pub const XC_HYB_GGA_XC_MPW3LYP: i32 = 419;
    /// SB98 (1a)
    pub const XC_HYB_GGA_XC_SB98_1A: i32 = 420;
    /// SB98 (1b)
    pub const XC_HYB_GGA_XC_SB98_1B: i32 = 421;
    /// SB98 (1c)
    pub const XC_HYB_GGA_XC_SB98_1C: i32 = 422;
    /// SB98 (2a)
    pub const XC_HYB_GGA_XC_SB98_2A: i32 = 423;
    /// SB98 (2b)
    pub const XC_HYB_GGA_XC_SB98_2B: i32 = 424;
    /// SB98 (2c)
    pub const XC_HYB_GGA_XC_SB98_2C: i32 = 425;
    /// Hybrid based on SOGGA11 form
    pub const XC_HYB_GGA_X_SOGGA11_X: i32 = 426;
    /// HSE03
    pub const XC_HYB_GGA_XC_HSE03: i32 = 427;
    /// HSE06
    pub const XC_HYB_GGA_XC_HSE06: i32 = 428;
    /// HJS hybrid screened exchange PBE version
    pub const XC_HYB_GGA_XC_HJS_PBE: i32 = 429;
    /// HJS hybrid screened exchange PBE_SOL version
    pub const XC_HYB_GGA_XC_HJS_PBE_SOL: i32 = 430;
    /// HJS hybrid screened exchange B88 version
    pub const XC_HYB_GGA_XC_HJS_B88: i32 = 431;
    /// HJS hybrid screened exchange B97x version
    pub const XC_HYB_GGA_XC_HJS_B97X: i32 = 432;
    /// CAM version of B3LYP
    pub const XC_HYB_GGA_XC_CAM_B3LYP: i32 = 433;
    /// CAM version of B3LYP, tuned for excitations and properties
    pub const XC_HYB_GGA_XC_TUNED_CAM_B3LYP: i32 = 434;
    /// BHandH: 50% LDA exchange and 50% HF exchange with 100% LYP correlation
    pub const XC_HYB_GGA_XC_BHANDH: i32 = 435;
    /// BHandHLYP a.k.a. BHLYP: 50% B88 exchange and 50% HF exchange with 100% LYP correlation
    pub const XC_HYB_GGA_XC_BHANDHLYP: i32 = 436;
    /// B3LYP with RC04 LDA
    pub const XC_HYB_GGA_XC_MB3LYP_RC04: i32 = 437;
    /// Minnesota M05 hybrid exchange functional
    pub const XC_HYB_MGGA_X_M05: i32 = 438;
    /// Minnesota M05-2X hybrid exchange functional
    pub const XC_HYB_MGGA_X_M05_2X: i32 = 439;
    /// Mixture of B88 with BC95 (B1B95)
    pub const XC_HYB_MGGA_XC_B88B95: i32 = 440;
    /// Mixture of B86 with BC95
    pub const XC_HYB_MGGA_XC_B86B95: i32 = 441;
    /// Mixture of PW86 with BC95
    pub const XC_HYB_MGGA_XC_PW86B95: i32 = 442;
    /// Mixture of B88 with BC95 from Zhao and Truhlar
    pub const XC_HYB_MGGA_XC_BB1K: i32 = 443;
    /// Minnesota M06-HF hybrid exchange functional
    pub const XC_HYB_MGGA_X_M06_HF: i32 = 444;
    /// Mixture of mPW91 with BC95 from Zhao and Truhlar
    pub const XC_HYB_MGGA_XC_MPW1B95: i32 = 445;
    /// Mixture of mPW91 with BC95 for kinetics
    pub const XC_HYB_MGGA_XC_MPWB1K: i32 = 446;
    /// Mixture of X with BC95
    pub const XC_HYB_MGGA_XC_X1B95: i32 = 447;
    /// Mixture of X with BC95 for kinetics
    pub const XC_HYB_MGGA_XC_XB1K: i32 = 448;
    /// Minnesota M06 hybrid exchange functional
    pub const XC_HYB_MGGA_X_M06: i32 = 449;
    /// Minnesota M06-2X hybrid exchange functional
    pub const XC_HYB_MGGA_X_M06_2X: i32 = 450;
    /// Mixture of PW91 with BC95 from Zhao and Truhlar
    pub const XC_HYB_MGGA_XC_PW6B95: i32 = 451;
    /// Mixture of PW91 with BC95 from Zhao and Truhlar for kinetics
    pub const XC_HYB_MGGA_XC_PWB6K: i32 = 452;
    /// MPW with 1 par. for metals/LYP
    pub const XC_HYB_GGA_XC_MPWLYP1M: i32 = 453;
    /// Revised B3LYP a.k.a. OpB3LYP; B3LYP reoptimized in 6-311++G(2d,2p) basis set
    pub const XC_HYB_GGA_XC_REVB3LYP: i32 = 454;
    /// CAMY version of BLYP
    pub const XC_HYB_GGA_XC_CAMY_BLYP: i32 = 455;
    /// PBE0-1/3
    pub const XC_HYB_GGA_XC_PBE0_13: i32 = 456;
    /// TPSSh
    pub const XC_HYB_MGGA_XC_TPSSH: i32 = 457;
    /// revTPSSh
    pub const XC_HYB_MGGA_XC_REVTPSSH: i32 = 458;
    /// B3LYP*
    pub const XC_HYB_GGA_XC_B3LYPS: i32 = 459;
    /// Global hybrid for vertical ionization potentials
    pub const XC_HYB_GGA_XC_QTP17: i32 = 460;
    /// B3LYP-MCM1
    pub const XC_HYB_GGA_XC_B3LYP_MCM1: i32 = 461;
    /// B3LYP-MCM2
    pub const XC_HYB_GGA_XC_B3LYP_MCM2: i32 = 462;
    /// wB97 range-separated functional
    pub const XC_HYB_GGA_XC_WB97: i32 = 463;
    /// wB97X range-separated functional
    pub const XC_HYB_GGA_XC_WB97X: i32 = 464;
    /// Long-range corrected short-range hybrid PBE (LRC-wPBEh) by Rohrdanz, Martins and Herbert
    pub const XC_HYB_GGA_XC_LRC_WPBEH: i32 = 465;
    /// wB97X-V range-separated functional
    pub const XC_HYB_GGA_XC_WB97X_V: i32 = 466;
    /// LCY version of PBE
    pub const XC_HYB_GGA_XC_LCY_PBE: i32 = 467;
    /// LCY version of BLYP
    pub const XC_HYB_GGA_XC_LCY_BLYP: i32 = 468;
    /// Vydrov and Van Voorhis
    pub const XC_HYB_GGA_XC_LC_VV10: i32 = 469;
    /// CAMY version of B3LYP
    pub const XC_HYB_GGA_XC_CAMY_B3LYP: i32 = 470;
    /// wB97X-D range-separated functional
    pub const XC_HYB_GGA_XC_WB97X_D: i32 = 471;
    /// hPBEint
    pub const XC_HYB_GGA_XC_HPBEINT: i32 = 472;
    /// Long-range corrected PBE (LRC-wPBE) by Rohrdanz, Martins and Herbert
    pub const XC_HYB_GGA_XC_LRC_WPBE: i32 = 473;
    /// MVSh hybrid exchange functional
    pub const XC_HYB_MGGA_X_MVSH: i32 = 474;
    /// B3LYP with VWN functional 5 instead of RPA
    pub const XC_HYB_GGA_XC_B3LYP5: i32 = 475;
    /// EDF2
    pub const XC_HYB_GGA_XC_EDF2: i32 = 476;
    /// Correct Asymptotic Potential hybrid
    pub const XC_HYB_GGA_XC_CAP0: i32 = 477;
    /// Long-range corrected PBE (LC-wPBE) by Vydrov and Scuseria
    pub const XC_HYB_GGA_XC_LC_WPBE: i32 = 478;
    /// HSE12
    pub const XC_HYB_GGA_XC_HSE12: i32 = 479;
    /// HSE12 (short-range version)
    pub const XC_HYB_GGA_XC_HSE12S: i32 = 480;
    /// HSEsol
    pub const XC_HYB_GGA_XC_HSE_SOL: i32 = 481;
    /// CAM-B3LYP retuned using ionization potentials of water
    pub const XC_HYB_GGA_XC_CAM_QTP_01: i32 = 482;
    /// mPW1LYP
    pub const XC_HYB_GGA_XC_MPW1LYP: i32 = 483;
    /// mPW1PBE
    pub const XC_HYB_GGA_XC_MPW1PBE: i32 = 484;
    /// Kang-Musgrave hybrid
    pub const XC_HYB_GGA_XC_KMLYP: i32 = 485;
    /// Long-range corrected PBE (LC-wPBE) by Weintraub, Henderson and Scuseria
    pub const XC_HYB_GGA_XC_LC_WPBE_WHS: i32 = 486;
    /// Long-range corrected short-range hybrid PBE (LC-wPBE) by Weintraub, Henderson and Scuseria
    pub const XC_HYB_GGA_XC_LC_WPBEH_WHS: i32 = 487;
    /// Long-range corrected PBE (LC-wPBE) by Weintraub, Henderson and Scuseria
    pub const XC_HYB_GGA_XC_LC_WPBE08_WHS: i32 = 488;
    /// Long-range corrected PBE (LC-wPBE) by Weintraub, Henderson and Scuseria
    pub const XC_HYB_GGA_XC_LC_WPBESOL_WHS: i32 = 489;
    /// CAM-B3LYP retuned using ionization potentials of water
    pub const XC_HYB_GGA_XC_CAM_QTP_00: i32 = 490;
    /// CAM-B3LYP retuned using ionization potentials of water
    pub const XC_HYB_GGA_XC_CAM_QTP_02: i32 = 491;
    /// CAM-B3LYP retuned using ionization potentials of water
    pub const XC_HYB_GGA_XC_LC_QTP: i32 = 492;
    /// Regularized SCAN exchange by Bartok and Yates
    pub const XC_MGGA_X_RSCAN: i32 = 493;
    /// Regularized SCAN correlation by Bartok and Yates
    pub const XC_MGGA_C_RSCAN: i32 = 494;
    /// Swart 2012 GGA exchange
    pub const XC_GGA_X_S12G: i32 = 495;
    /// Swart 2012 hybrid GGA exchange
    pub const XC_HYB_GGA_X_S12H: i32 = 496;
    /// Re-regularized SCAN exchange by Furness et al
    pub const XC_MGGA_X_R2SCAN: i32 = 497;
    /// Re-regularized SCAN correlation by Furness et al
    pub const XC_MGGA_C_R2SCAN: i32 = 498;
    /// BLYP35
    pub const XC_HYB_GGA_XC_BLYP35: i32 = 499;
    /// von Weiszaecker correction to Thomas-Fermi
    pub const XC_GGA_K_VW: i32 = 500;
    /// Second-order gradient expansion of the kinetic energy density
    pub const XC_GGA_K_GE2: i32 = 501;
    /// TF-lambda-vW form by Golden (l = 13/45)
    pub const XC_GGA_K_GOLDEN: i32 = 502;
    /// TF-lambda-vW form by Yonei and Tomishima (l = 1/5)
    pub const XC_GGA_K_YT65: i32 = 503;
    /// TF-lambda-vW form by Baltin (l = 5/9)
    pub const XC_GGA_K_BALTIN: i32 = 504;
    /// TF-lambda-vW form by Lieb (l = 0.185909191)
    pub const XC_GGA_K_LIEB: i32 = 505;
    /// gamma-TFvW form by Acharya et al [$g = 1 - 1.412/N^{1/3}$]
    pub const XC_GGA_K_ABSP1: i32 = 506;
    /// gamma-TFvW form by Acharya et al [$g = 1 - 1.332/N^{1/3}$]
    pub const XC_GGA_K_ABSP2: i32 = 507;
    /// gamma-TFvW form by Gazquez and Robles
    pub const XC_GGA_K_GR: i32 = 508;
    /// gamma-TFvW form by Ludena
    pub const XC_GGA_K_LUDENA: i32 = 509;
    /// gamma-TFvW form by Ghosh and Parr
    pub const XC_GGA_K_GP85: i32 = 510;
    /// Pearson 1992
    pub const XC_GGA_K_PEARSON: i32 = 511;
    /// Ou-Yang and Levy v.1
    pub const XC_GGA_K_OL1: i32 = 512;
    /// Ou-Yang and Levy v.2
    pub const XC_GGA_K_OL2: i32 = 513;
    /// Fuentealba & Reyes (B88 version)
    pub const XC_GGA_K_FR_B88: i32 = 514;
    /// Fuentealba & Reyes (PW86 version)
    pub const XC_GGA_K_FR_PW86: i32 = 515;
    /// DePristo and Kress
    pub const XC_GGA_K_DK: i32 = 516;
    /// Perdew
    pub const XC_GGA_K_PERDEW: i32 = 517;
    /// Vitos, Skriver, and Kollar
    pub const XC_GGA_K_VSK: i32 = 518;
    /// Vitos, Johansson, Kollar, and Skriver
    pub const XC_GGA_K_VJKS: i32 = 519;
    /// Ernzerhof
    pub const XC_GGA_K_ERNZERHOF: i32 = 520;
    /// Lembarki & Chermette
    pub const XC_GGA_K_LC94: i32 = 521;
    /// Lee, Lee & Parr
    pub const XC_GGA_K_LLP: i32 = 522;
    /// Thakkar 1992
    pub const XC_GGA_K_THAKKAR: i32 = 523;
    /// short-range part of the PBE (default w=0 gives PBEh)
    pub const XC_GGA_X_WPBEH: i32 = 524;
    /// HJS screened exchange PBE version
    pub const XC_GGA_X_HJS_PBE: i32 = 525;
    /// HJS screened exchange PBE_SOL version
    pub const XC_GGA_X_HJS_PBE_SOL: i32 = 526;
    /// HJS screened exchange B88 version
    pub const XC_GGA_X_HJS_B88: i32 = 527;
    /// HJS screened exchange B97x version
    pub const XC_GGA_X_HJS_B97X: i32 = 528;
    /// Short-range recipe for B88 functional - erf
    pub const XC_GGA_X_ITYH: i32 = 529;
    /// Short-range recipe for B88 functional - Yukawa
    pub const XC_GGA_X_SFAT: i32 = 530;
    /// wB97M-V exchange-correlation functional
    pub const XC_HYB_MGGA_XC_WB97M_V: i32 = 531;
    /// Slater exchange with relativistic corrections
    pub const XC_LDA_X_REL: i32 = 532;
    /// Semiclassical GGA at fourth order
    pub const XC_GGA_X_SG4: i32 = 533;
    /// Semiclassical GGA at fourth order
    pub const XC_GGA_C_SG4: i32 = 534;
    /// Gilbert and Gill 1999
    pub const XC_GGA_X_GG99: i32 = 535;
    /// LDA constructed from slab-like systems of 1 electron
    pub const XC_LDA_XC_1D_EHWLRG_1: i32 = 536;
    /// LDA constructed from slab-like systems of 2 electrons
    pub const XC_LDA_XC_1D_EHWLRG_2: i32 = 537;
    /// LDA constructed from slab-like systems of 3 electrons
    pub const XC_LDA_XC_1D_EHWLRG_3: i32 = 538;
    /// PBE power
    pub const XC_GGA_X_PBEPOW: i32 = 539;
    /// Tao and Mo 2016 exchange
    pub const XC_MGGA_X_TM: i32 = 540;
    /// meta-GGA version of VT{8,4} GGA
    pub const XC_MGGA_X_VT84: i32 = 541;
    /// TPSS with correct surface asymptotics
    pub const XC_MGGA_X_SA_TPSS: i32 = 542;
    /// Perdew and Constantin 2007
    pub const XC_MGGA_K_PC07: i32 = 543;
    /// Gilbert and Gill 1999 (mixed)
    pub const XC_GGA_X_KGG99: i32 = 544;
    /// high local exchange 2016
    pub const XC_GGA_XC_HLE16: i32 = 545;
    /// Short-range LDA exchange with error function kernel (erfc)
    pub const XC_LDA_X_ERF: i32 = 546;
    /// Lee-Parr reparametrization A
    pub const XC_LDA_XC_LP_A: i32 = 547;
    /// Lee-Parr reparametrization B
    pub const XC_LDA_XC_LP_B: i32 = 548;
    /// Rae self-energy corrected exchange
    pub const XC_LDA_X_RAE: i32 = 549;
    /// Wigner including kinetic energy contribution
    pub const XC_LDA_K_ZLP: i32 = 550;
    /// McWeeny 76
    pub const XC_LDA_C_MCWEENY: i32 = 551;
    /// Brual & Rothstein 78
    pub const XC_LDA_C_BR78: i32 = 552;
    /// GGA component of SCAN
    pub const XC_GGA_C_SCAN_E0: i32 = 553;
    /// Proynov and Kong 2009
    pub const XC_LDA_C_PK09: i32 = 554;
    /// GapC
    pub const XC_GGA_C_GAPC: i32 = 555;
    /// Gaploc
    pub const XC_GGA_C_GAPLOC: i32 = 556;
    /// another spin-dependent correction to PBEint
    pub const XC_GGA_C_ZVPBEINT: i32 = 557;
    /// another spin-dependent correction to PBEsol
    pub const XC_GGA_C_ZVPBESOL: i32 = 558;
    /// Thakkar and McCarthy reparametrization, also known as reLYP
    pub const XC_GGA_C_TM_LYP: i32 = 559;
    /// Thakkar and McCarthy reparametrization
    pub const XC_GGA_C_TM_PBE: i32 = 560;
    /// Wilson 94 (Eq. 25)
    pub const XC_GGA_C_W94: i32 = 561;
    /// Krieger, Chen, Iafrate, and Savin
    pub const XC_MGGA_C_KCIS: i32 = 562;
    /// Hybrid based on KCIS
    pub const XC_HYB_MGGA_XC_B0KCIS: i32 = 563;
    /// Lee & Parr, Eq. (60)
    pub const XC_MGGA_XC_LP90: i32 = 564;
    /// A dynamical correlation functional
    pub const XC_GGA_C_CS1: i32 = 565;
    /// MPW1KCIS for barrier heights
    pub const XC_HYB_MGGA_XC_MPW1KCIS: i32 = 566;
    /// MPWKCIS1K for barrier heights
    pub const XC_HYB_MGGA_XC_MPWKCIS1K: i32 = 567;
    /// PBE1KCIS for binding energies
    pub const XC_HYB_MGGA_XC_PBE1KCIS: i32 = 568;
    /// TPSS1KCIS for thermochemistry and kinetics
    pub const XC_HYB_MGGA_XC_TPSS1KCIS: i32 = 569;
    /// Becke 88 reoptimized to be used with tau1
    pub const XC_GGA_X_B88M: i32 = 570;
    /// Meta-GGA correlation by Becke
    pub const XC_MGGA_C_B88: i32 = 571;
    /// B5050LYP
    pub const XC_HYB_GGA_XC_B5050LYP: i32 = 572;
    /// Wigner with corresponding LYP parameters
    pub const XC_LDA_C_OW_LYP: i32 = 573;
    /// Optimized Wigner
    pub const XC_LDA_C_OW: i32 = 574;
    /// GX functional of Loos
    pub const XC_MGGA_X_GX: i32 = 575;
    /// PBE-GX functional of Loos
    pub const XC_MGGA_X_PBE_GX: i32 = 576;
    /// Groth, Dornheim, Sjostrom, Malone, Foulkes, Bonitz
    pub const XC_LDA_XC_GDSMFB: i32 = 577;
    /// Gordon and Kim 1972
    pub const XC_LDA_C_GK72: i32 = 578;
    /// Karasiev reparameterization of Chachiyo
    pub const XC_LDA_C_KARASIEV: i32 = 579;
    /// Liu-Parr kinetic
    pub const XC_LDA_K_LP96: i32 = 580;
    /// revised SCAN
    pub const XC_MGGA_X_REVSCAN: i32 = 581;
    /// revised SCAN
    pub const XC_MGGA_C_REVSCAN: i32 = 582;
    /// revised SCAN hybrid exchange (SCAN0)
    pub const XC_HYB_MGGA_X_REVSCAN0: i32 = 583;
    /// SCAN + VV10 correlation
    pub const XC_MGGA_C_SCAN_VV10: i32 = 584;
    /// REVSCAN + VV10 correlation
    pub const XC_MGGA_C_REVSCAN_VV10: i32 = 585;
    /// Becke-Roussel 89 with an explicit inversion of x(y), gamma = 0.8
    pub const XC_MGGA_X_BR89_EXPLICIT: i32 = 586;
    /// Keal and Tozer, version 3
    pub const XC_GGA_XC_KT3: i32 = 587;
    /// Baer and Neuhauser, gamma=1
    pub const XC_HYB_LDA_XC_BN05: i32 = 588;
    /// Livshits and Baer, empirical functional also used for IP tuning
    pub const XC_HYB_GGA_XC_LB07: i32 = 589;
    /// Long-range LDA correlation functional
    pub const XC_LDA_C_PMGB06: i32 = 590;
    /// Combined analytical theory with Monte Carlo sampling
    pub const XC_GGA_K_GDS08: i32 = 591;
    /// As GDS08 but for an electron gas with spin
    pub const XC_GGA_K_GHDS10: i32 = 592;
    /// Reparametrized GHDS10
    pub const XC_GGA_K_GHDS10R: i32 = 593;
    /// Trickey, Karasiev, and Vela
    pub const XC_GGA_K_TKVLN: i32 = 594;
    /// Three parameter PBE-like expansion
    pub const XC_GGA_K_PBE3: i32 = 595;
    /// Four parameter PBE-like expansion
    pub const XC_GGA_K_PBE4: i32 = 596;
    /// Intermediate form between PBE3 and PBE4
    pub const XC_GGA_K_EXP4: i32 = 597;
    /// Becke 98
    pub const XC_HYB_MGGA_XC_B98: i32 = 598;
    /// Neural network LDA from Tozer et al
    pub const XC_LDA_XC_TIH: i32 = 599;
    /// Exchange in 1D for an exponentially screened interaction
    pub const XC_LDA_X_1D_EXPONENTIAL: i32 = 600;
    /// Short-range recipe for PBE functional - Yukawa
    pub const XC_GGA_X_SFAT_PBE: i32 = 601;
    /// Becke-Roussel 89 with an explicit inversion of x(y), gamma = 1.0
    pub const XC_MGGA_X_BR89_EXPLICIT_1: i32 = 602;
    /// Regularized TPSS
    pub const XC_MGGA_X_REGTPSS: i32 = 603;
    /// Functional derivative recovered from the stray LB94 potential
    pub const XC_GGA_X_FD_LB94: i32 = 604;
    /// Revised FD_LB94
    pub const XC_GGA_X_FD_REVLB94: i32 = 605;
    /// PBEloc variation with enhanced compatibility with exact exchange
    pub const XC_GGA_C_ZVPBELOC: i32 = 606;
    /// Hybrid based on APBE
    pub const XC_HYB_GGA_XC_APBE0: i32 = 607;
    /// Hybrid based in APBE and zvPBEloc
    pub const XC_HYB_GGA_XC_HAPBE: i32 = 608;
    /// JS17 meta-GGA for 2D
    pub const XC_MGGA_X_2D_JS17: i32 = 609;
    /// Similar to CAM-B3LYP, but trying to reduce the many-electron self-interaction
    pub const XC_HYB_GGA_XC_RCAM_B3LYP: i32 = 610;
    /// hybrid fitted to carbon NMR shifts
    pub const XC_HYB_GGA_XC_WC04: i32 = 611;
    /// hybrid fitted to proton NMR shifts
    pub const XC_HYB_GGA_XC_WP04: i32 = 612;
    /// Luo-Karasiev-Trickey GGA kinetic
    pub const XC_GGA_K_LKT: i32 = 613;
    /// CAM version of B3LYP, tuned for TDDFT
    pub const XC_HYB_GGA_XC_CAMH_B3LYP: i32 = 614;
    /// Long-range corrected short-range hybrid PBE (whPBE0) by Shao et al
    pub const XC_HYB_GGA_XC_WHPBE0: i32 = 615;
    /// Three parameter PBE-like expansion
    pub const XC_GGA_K_PBE2: i32 = 616;
    /// L0.4 by Laricchia et al
    pub const XC_MGGA_K_L04: i32 = 617;
    /// L0.6 by Laricchia et al
    pub const XC_MGGA_K_L06: i32 = 618;
    /// VT84F by Karasiev et al
    pub const XC_GGA_K_VT84F: i32 = 619;
    /// LGAP by Constantin et al
    pub const XC_GGA_K_LGAP: i32 = 620;
    /// Reduced derivative approximation by Karasiev et al
    pub const XC_MGGA_K_RDA: i32 = 621;
    /// Short-range recipe for OPTX functional
    pub const XC_GGA_X_ITYH_OPTX: i32 = 622;
    /// Short-range recipe for PBE functional
    pub const XC_GGA_X_ITYH_PBE: i32 = 623;
    /// Short-range LYP by Ai, Fang, and Su
    pub const XC_GGA_C_LYPR: i32 = 624;
    /// LC version of BLYP for electron affinities
    pub const XC_HYB_GGA_XC_LC_BLYP_EA: i32 = 625;
    /// Regularized Tao and Mo exchange
    pub const XC_MGGA_X_REGTM: i32 = 626;
    /// Second-order gradient expansion
    pub const XC_MGGA_K_GEA2: i32 = 627;
    /// Fourth-order gradient expansion
    pub const XC_MGGA_K_GEA4: i32 = 628;
    /// mGGA-rev functional by Cancio, Stewart, and Kuna (a=1)
    pub const XC_MGGA_K_CSK1: i32 = 629;
    /// mGGA-rev functional by Cancio, Stewart, and Kuna (a=4)
    pub const XC_MGGA_K_CSK4: i32 = 630;
    /// mGGAloc-rev functional by Cancio, Stewart, and Kuna (a=1)
    pub const XC_MGGA_K_CSK_LOC1: i32 = 631;
    /// mGGAloc-rev functional by Cancio, Stewart, and Kuna (a=4)
    pub const XC_MGGA_K_CSK_LOC4: i32 = 632;
    /// LGAP-GE by Constantin et al
    pub const XC_GGA_K_LGAP_GE: i32 = 633;
    /// Reoptimized PC07 by Mejia-Rodriguez and Trickey
    pub const XC_MGGA_K_PC07_OPT: i32 = 634;
    /// empirically optimized gamma-TFvW form
    pub const XC_GGA_K_TFVW_OPT: i32 = 635;
    /// LC version of B88
    pub const XC_HYB_GGA_XC_LC_BOP: i32 = 636;
    /// LC version of PBE
    pub const XC_HYB_GGA_XC_LC_PBEOP: i32 = 637;
    /// Krieger, Chen, and Kurth
    pub const XC_MGGA_C_KCISK: i32 = 638;
    /// LC version of BLYP with correlation only in the short range
    pub const XC_HYB_GGA_XC_LC_BLYPR: i32 = 639;
    /// Modified CAM-B3LYP by Day, Nguyen and Pachter
    pub const XC_HYB_GGA_XC_MCAM_B3LYP: i32 = 640;
    /// Short-range LDA exchange with Yukawa attenuation
    pub const XC_LDA_X_YUKAWA: i32 = 641;
    /// Re-regularized SCAN correlation with larger value for eta
    pub const XC_MGGA_C_R2SCAN01: i32 = 642;
    /// Revised correlation energy for MGGAC exchange functional
    pub const XC_MGGA_C_RMGGAC: i32 = 643;
    /// MCML exchange
    pub const XC_MGGA_X_MCML: i32 = 644;
    /// Re-regularized SCAN exchange by Furness et al with larger value for eta
    pub const XC_MGGA_X_R2SCAN01: i32 = 645;
    /// Swart 2012 range-separated hybrid GGA exchange
    pub const XC_HYB_GGA_X_CAM_S12G: i32 = 646;
    /// Swart 2012 range-separated hybrid GGA exchange
    pub const XC_HYB_GGA_X_CAM_S12H: i32 = 647;
    /// r++SCAN: rSCAN with uniform density limit and coordinate scaling behavior
    pub const XC_MGGA_X_RPPSCAN: i32 = 648;
    /// r++SCAN: rSCAN with uniform density limit and coordinate scaling behavior
    pub const XC_MGGA_C_RPPSCAN: i32 = 649;
    /// r$^{4}$SCAN, a functional that satisfies the same exact constraints that SCAN does
    pub const XC_MGGA_X_R4SCAN: i32 = 650;
    /// Exchange part of VCML-rVV10 by Trepte and Voss
    pub const XC_MGGA_X_VCML: i32 = 651;
    /// VCML-rVV10 by Trepte and Voss
    pub const XC_MGGA_XC_VCML_RVV10: i32 = 652;
    /// Long-range corrected functional based on short-range LDA exchange (erfc)
    pub const XC_HYB_LDA_X_ERF: i32 = 653;
    /// Short ranged correlation LDA (erfc)
    pub const XC_LDA_C_PW_ERF: i32 = 654;
    /// Short ranged PBE exchange (erfc)
    pub const XC_GGA_X_PBE_ERF_GWS: i32 = 655;
    /// Short-range PBE (GWS) exchange (erfc) + long-range exact exchange
    pub const XC_HYB_GGA_X_PBE_ERF_GWS: i32 = 656;
    /// Short ranged PBE correlation (erfc)
    pub const XC_GGA_C_PBE_ERF_GWS: i32 = 657;
    /// Google Accelerated Science 22
    pub const XC_HYB_MGGA_XC_GAS22: i32 = 658;
    /// r2SCANh: r2SCAN hybrid like TPSSh with 10% exact exchange
    pub const XC_HYB_MGGA_XC_R2SCANH: i32 = 659;
    /// r2SCAN0: r2SCAN hybrid like PBE0 with 25% exact exchange
    pub const XC_HYB_MGGA_XC_R2SCAN0: i32 = 660;
    /// r2SCAN50: r2SCAN hybrid like PBE50 with 50% exact exchange
    pub const XC_HYB_MGGA_XC_R2SCAN50: i32 = 661;
    /// Range-separated re-regularized SCAN exchange by Wittmann et al
    pub const XC_HYB_MGGA_X_WR2SCAN: i32 = 662;
    /// CAM hybrid screened exchange PBE version
    pub const XC_HYB_GGA_XC_CAM_PBEH: i32 = 681;
    /// CAMY hybrid screened exchange PBE version
    pub const XC_HYB_GGA_XC_CAMY_PBEH: i32 = 682;
    /// Ruggeri, Rios, and Alavi unrestricted fit
    pub const XC_LDA_C_UPW92: i32 = 683;
    /// Ruggeri, Rios, and Alavi restricted fit
    pub const XC_LDA_C_RPW92: i32 = 684;
    /// LDA-type exchange with tau-dependent potential
    pub const XC_MGGA_X_TLDA: i32 = 685;
    /// Tao 2001
    pub const XC_MGGA_X_EDMGGA: i32 = 686;
    /// Generalized density-matrix with a=1/2
    pub const XC_MGGA_X_GDME_NV: i32 = 687;
    /// Reparametrized local-density approximation
    pub const XC_MGGA_X_RLDA: i32 = 688;
    /// Generalized density-matrix with a=0
    pub const XC_MGGA_X_GDME_0: i32 = 689;
    /// Generalized density-matrix with a=0.00638
    pub const XC_MGGA_X_GDME_KOS: i32 = 690;
    /// Varied-terms (VT) mGGA of Koehl, Odom, and Scuseria
    pub const XC_MGGA_X_GDME_VT: i32 = 691;
    /// simple local model for Slater potential
    pub const XC_LDA_X_SLOC: i32 = 692;
    /// revised Tao and Mo 2016 exchange
    pub const XC_MGGA_X_REVTM: i32 = 693;
    /// revised Tao and Mo 2016 exchange
    pub const XC_MGGA_C_REVTM: i32 = 694;
    /// EDMGGA hybrid
    pub const XC_HYB_MGGA_XC_EDMGGAH: i32 = 695;
    /// Modified Becke-Roussel for band gaps - cuspless hole
    pub const XC_MGGA_X_MBRXC_BG: i32 = 696;
    /// Modified Becke-Roussel for band gaps - hydrogen hole
    pub const XC_MGGA_X_MBRXH_BG: i32 = 697;
    /// Half-and-half meta-LDAized LDA exchange by Lehtola and Marques
    pub const XC_MGGA_X_HLTA: i32 = 698;
    /// Half-and-half meta-LDAized PW correlation by Lehtola and Marques
    pub const XC_MGGA_C_HLTAPW: i32 = 699;
    /// Deorbitalized SCAN (SCAN-L) exchange
    pub const XC_MGGA_X_SCANL: i32 = 700;
    /// Deorbitalized revised SCAN (revSCAN-L) exchange
    pub const XC_MGGA_X_REVSCANL: i32 = 701;
    /// Deorbitalized SCAN (SCAN-L) correlation
    pub const XC_MGGA_C_SCANL: i32 = 702;
    /// SCAN-L + rVV10 correlation
    pub const XC_MGGA_C_SCANL_RVV10: i32 = 703;
    /// SCAN-L + VV10 correlation
    pub const XC_MGGA_C_SCANL_VV10: i32 = 704;
    /// Jana and Samal 2018, screened range-separated TM exchange
    pub const XC_HYB_MGGA_X_JS18: i32 = 705;
    /// Patra, Jana and Samal 2018, screened range-separated TM exchange
    pub const XC_HYB_MGGA_X_PJS18: i32 = 706;
    /// TASK exchange of Aschebrock and Kuemmel
    pub const XC_MGGA_X_TASK: i32 = 707;
    /// MGGAC exchange of Patra et al
    pub const XC_MGGA_X_MGGAC: i32 = 711;
    /// beta fitted to LC20 to be used with MGGAC
    pub const XC_GGA_C_MGGAC: i32 = 712;
    /// modified Becke-Roussel by Patra et al
    pub const XC_MGGA_X_MBR: i32 = 716;
    /// Deorbitalized re-regularized SCAN (r2SCAN-L) exchange
    pub const XC_MGGA_X_R2SCANL: i32 = 718;
    /// Deorbitalized re-regularized SCAN (r2SCAN-L) correlation
    pub const XC_MGGA_C_R2SCANL: i32 = 719;
    /// Long-range corrected TM-LYP by Jana et al
    pub const XC_HYB_MGGA_XC_LC_TMLYP: i32 = 720;
    /// modified TASK exchange
    pub const XC_MGGA_X_MTASK: i32 = 724;
    /// Functional for quasi-1D systems
    pub const XC_GGA_X_Q1D: i32 = 734;
    /// KTBM learned exchange - 0
    pub const XC_MGGA_X_KTBM_0: i32 = 735;
    /// KTBM learned exchange - 1
    pub const XC_MGGA_X_KTBM_1: i32 = 736;
    /// KTBM learned exchange - 2
    pub const XC_MGGA_X_KTBM_2: i32 = 737;
    /// KTBM learned exchange - 3
    pub const XC_MGGA_X_KTBM_3: i32 = 738;
    /// KTBM learned exchange - 4
    pub const XC_MGGA_X_KTBM_4: i32 = 739;
    /// KTBM learned exchange - 5
    pub const XC_MGGA_X_KTBM_5: i32 = 740;
    /// KTBM learned exchange - 6
    pub const XC_MGGA_X_KTBM_6: i32 = 741;
    /// KTBM learned exchange - 7
    pub const XC_MGGA_X_KTBM_7: i32 = 742;
    /// KTBM learned exchange - 8
    pub const XC_MGGA_X_KTBM_8: i32 = 743;
    /// KTBM learned exchange - 9
    pub const XC_MGGA_X_KTBM_9: i32 = 744;
    /// KTBM learned exchange - 10
    pub const XC_MGGA_X_KTBM_10: i32 = 745;
    /// KTBM learned exchange - 11
    pub const XC_MGGA_X_KTBM_11: i32 = 746;
    /// KTBM learned exchange - 12
    pub const XC_MGGA_X_KTBM_12: i32 = 747;
    /// KTBM learned exchange - 13
    pub const XC_MGGA_X_KTBM_13: i32 = 748;
    /// KTBM learned exchange - 14
    pub const XC_MGGA_X_KTBM_14: i32 = 749;
    /// KTBM learned exchange - 15
    pub const XC_MGGA_X_KTBM_15: i32 = 750;
    /// KTBM learned exchange - 16
    pub const XC_MGGA_X_KTBM_16: i32 = 751;
    /// KTBM learned exchange - 17
    pub const XC_MGGA_X_KTBM_17: i32 = 752;
    /// KTBM learned exchange - 18
    pub const XC_MGGA_X_KTBM_18: i32 = 753;
    /// KTBM learned exchange - 19
    pub const XC_MGGA_X_KTBM_19: i32 = 754;
    /// KTBM learned exchange - 20
    pub const XC_MGGA_X_KTBM_20: i32 = 755;
    /// KTBM learned exchange - 21
    pub const XC_MGGA_X_KTBM_21: i32 = 756;
    /// KTBM learned exchange - 22
    pub const XC_MGGA_X_KTBM_22: i32 = 757;
    /// KTBM learned exchange - 23
    pub const XC_MGGA_X_KTBM_23: i32 = 758;
    /// KTBM learned exchange - 24
    pub const XC_MGGA_X_KTBM_24: i32 = 759;
    /// KTBM learned exchange - GAP
    pub const XC_MGGA_X_KTBM_GAP: i32 = 760;
    /// MS-PBEl, a PBE-like meta-GGA exchange
    pub const XC_MGGA_X_MSPBEL: i32 = 761;
    /// regularized MS-PBEl
    pub const XC_MGGA_X_RMSPBEL: i32 = 762;
    /// MS-RPBEl, a RPBE-like meta-GGA exchange
    pub const XC_MGGA_X_MSRPBEL: i32 = 763;
    /// regularized MS-RPBEl
    pub const XC_MGGA_X_RMSRPBEL: i32 = 764;
    /// MS-B86bl, a B86b-like meta-GGA exchange
    pub const XC_MGGA_X_MSB86BL: i32 = 765;
    /// regularized MS-B86bl
    pub const XC_MGGA_X_RMSB86BL: i32 = 766;
    /// Dispersionless physically-informed Minnesota M06-2X hybrid exchange functional
    pub const XC_HYB_MGGA_X_PI_M06_2X_DL: i32 = 767;
    /// Dispersionless physically-informed Minnesota M06-2X correlation functional
    pub const XC_MGGA_C_PI_M06_2X_DL: i32 = 768;
    /// Physically-informed Minnesota M06-2X hybrid exchange functional
    pub const XC_HYB_MGGA_X_PI_M06_2X: i32 = 769;
    /// Physically-informed Minnesota M06-2X correlation functional
    pub const XC_MGGA_C_PI_M06_2X: i32 = 770;
    /// COACH exchange-correlation functional
    pub const XC_HYB_MGGA_XC_COACH: i32 = 771;
    /// Simplified regularized Tao-Mo exchange (v1)
    pub const XC_MGGA_X_SREGTM_V1: i32 = 772;
    /// Simplified regularized Tao-Mo exchange (v2)
    pub const XC_MGGA_X_SREGTM_V2: i32 = 773;
    /// Simplified regularized Tao-Mo exchange (v3)
    pub const XC_MGGA_X_SREGTM_V3: i32 = 774;
}

pub static ALL_FUNCTIONALS: [FunctionalInfo; 702] = [
    FunctionalInfo {
        id: 1,
        codename: "XC_LDA_X",
        name: "Slater exchange",
        family: Family::Lda,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. A. M. Dirac,  Math. Proc. Cambridge Philos. Soc. 26, 376 (1930)", "F. Bloch,  Z. Phys. 57, 545 (1929)"],
        doi: &["10.1017/S0305004100016108", "10.1007/BF01340281"],
    },
    FunctionalInfo {
        id: 2,
        codename: "XC_LDA_C_WIGNER",
        name: "Wigner",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. Wigner,  Trans. Faraday Soc. 34, 678 (1938)", "P. A. Stewart and P. M. W. Gill,  J. Chem. Soc, Faraday Trans. 91, 4337–4341 (1995)"],
        doi: &["10.1039/TF9383400678", "10.1039/FT9959104337"],
    },
    FunctionalInfo {
        id: 3,
        codename: "XC_LDA_C_RPA",
        name: "Random Phase Approximation (RPA)",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. Gell-Mann and K. A. Brueckner,  Phys. Rev. 106, 364 (1957)", "W. J. Carr and A. A. Maradudin,  Phys. Rev. 133, A371–A374 (1964)"],
        doi: &["10.1103/PhysRev.106.364", "10.1103/PhysRev.133.A371"],
    },
    FunctionalInfo {
        id: 4,
        codename: "XC_LDA_C_HL",
        name: "Hedin & Lundqvist",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. Hedin and B. I. Lundqvist,  J. Phys. C: Solid State Phys. 4, 2064 (1971)"],
        doi: &["10.1088/0022-3719/4/14/022"],
    },
    FunctionalInfo {
        id: 5,
        codename: "XC_LDA_C_GL",
        name: "Gunnarsson & Lundqvist",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["O. Gunnarsson and B. I. Lundqvist,  Phys. Rev. B 13, 4274 (1976)"],
        doi: &["10.1103/PhysRevB.13.4274"],
    },
    FunctionalInfo {
        id: 6,
        codename: "XC_LDA_C_XALPHA",
        name: "Slater's Xalpha",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. C. Slater,  Phys. Rev. 81, 385 (1951)"],
        doi: &["10.1103/PhysRev.81.385"],
    },
    FunctionalInfo {
        id: 7,
        codename: "XC_LDA_C_VWN",
        name: "Vosko, Wilk & Nusair (VWN5)",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. H. Vosko, L. Wilk, and M. Nusair,  Can. J. Phys. 58, 1200 (1980)"],
        doi: &["10.1139/p80-159"],
    },
    FunctionalInfo {
        id: 8,
        codename: "XC_LDA_C_VWN_RPA",
        name: "Vosko, Wilk & Nusair (VWN5_RPA)",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. H. Vosko, L. Wilk, and M. Nusair,  Can. J. Phys. 58, 1200 (1980)"],
        doi: &["10.1139/p80-159"],
    },
    FunctionalInfo {
        id: 9,
        codename: "XC_LDA_C_PZ",
        name: "Perdew & Zunger",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. P. Perdew and A. Zunger,  Phys. Rev. B 23, 5048 (1981)"],
        doi: &["10.1103/PhysRevB.23.5048"],
    },
    FunctionalInfo {
        id: 10,
        codename: "XC_LDA_C_PZ_MOD",
        name: "Perdew & Zunger (Modified)",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. P. Perdew and A. Zunger,  Phys. Rev. B 23, 5048 (1981)"],
        doi: &["10.1103/PhysRevB.23.5048"],
    },
    FunctionalInfo {
        id: 11,
        codename: "XC_LDA_C_OB_PZ",
        name: "Ortiz & Ballone (PZ parametrization)",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["G. Ortiz and P. Ballone,  Phys. Rev. B 50, 1391 (1994)", "G. Ortiz and P. Ballone,  Phys. Rev. B 56, 9970 (1997)"],
        doi: &["10.1103/PhysRevB.50.1391", "10.1103/PhysRevB.56.9970"],
    },
    FunctionalInfo {
        id: 12,
        codename: "XC_LDA_C_PW",
        name: "Perdew & Wang",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. P. Perdew and Y. Wang,  Phys. Rev. B 45, 13244 (1992)"],
        doi: &["10.1103/PhysRevB.45.13244"],
    },
    FunctionalInfo {
        id: 13,
        codename: "XC_LDA_C_PW_MOD",
        name: "Perdew & Wang (modified)",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. P. Perdew and Y. Wang,  Phys. Rev. B 45, 13244 (1992)", "Added extra digits to some constants as in the PBE routine (http://dft.rutgers.edu/pubs/PBE.asc)."],
        doi: &["10.1103/PhysRevB.45.13244"],
    },
    FunctionalInfo {
        id: 14,
        codename: "XC_LDA_C_OB_PW",
        name: "Ortiz & Ballone (PW parametrization)",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["G. Ortiz and P. Ballone,  Phys. Rev. B 50, 1391 (1994)", "G. Ortiz and P. Ballone,  Phys. Rev. B 56, 9970 (1997)", "J. P. Perdew and Y. Wang,  Phys. Rev. B 45, 13244 (1992)", "Added extra digits to some constants as in the PBE routine (http://dft.rutgers.edu/pubs/PBE.asc)."],
        doi: &["10.1103/PhysRevB.50.1391", "10.1103/PhysRevB.56.9970", "10.1103/PhysRevB.45.13244"],
    },
    FunctionalInfo {
        id: 15,
        codename: "XC_LDA_C_2D_AMGB",
        name: "AMGB (for 2D systems)",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["C. Attaccalite, S. Moroni, P. Gori-Giorgi, and G. B. Bachelet,  Phys. Rev. Lett. 88, 256601 (2002)"],
        doi: &["10.1103/PhysRevLett.88.256601"],
    },
    FunctionalInfo {
        id: 16,
        codename: "XC_LDA_C_2D_PRM",
        name: "PRM (for 2D systems)",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Pittalis, E. Räsänen, and M. A. L. Marques,  Phys. Rev. B 78, 195322 (2008)"],
        doi: &["10.1103/PhysRevB.78.195322"],
    },
    FunctionalInfo {
        id: 17,
        codename: "XC_LDA_C_VBH",
        name: "von Barth & Hedin",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["U. von Barth and L. Hedin,  J. Phys. C: Solid State Phys. 5, 1629 (1972)"],
        doi: &["10.1088/0022-3719/5/13/012"],
    },
    FunctionalInfo {
        id: 18,
        codename: "XC_LDA_C_1D_CSS",
        name: "Casula, Sorella & Senatore",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. Casula, S. Sorella, and G. Senatore,  Phys. Rev. B 74, 245427 (2006)"],
        doi: &["10.1103/PhysRevB.74.245427"],
    },
    FunctionalInfo {
        id: 19,
        codename: "XC_LDA_X_2D",
        name: "Slater exchange",
        family: Family::Lda,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. A. M. Dirac,  Math. Proc. Cambridge Philos. Soc. 26, 376 (1930)", "F. Bloch,  Z. Phys. 57, 545 (1929)"],
        doi: &["10.1017/S0305004100016108", "10.1007/BF01340281"],
    },
    FunctionalInfo {
        id: 20,
        codename: "XC_LDA_XC_TETER93",
        name: "Teter 93",
        family: Family::Lda,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Goedecker, M. Teter, and J. Hutter,  Phys. Rev. B 54, 1703 (1996)"],
        doi: &["10.1103/PhysRevB.54.1703"],
    },
    FunctionalInfo {
        id: 21,
        codename: "XC_LDA_X_1D_SOFT",
        name: "Exchange in 1D for an soft-Coulomb interaction",
        family: Family::Lda,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["N. Helbig, J. I. Fuks, M. Casula, M. J. Verstraete, M. A. L. Marques, I. V. Tokatly, and A. Rubio,  Phys. Rev. A 83, 032503 (2011)"],
        doi: &["10.1103/PhysRevA.83.032503"],
    },
    FunctionalInfo {
        id: 22,
        codename: "XC_LDA_C_ML1",
        name: "Modified LSD (version 1) of Proynov and Salahub",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. I. Proynov and D. R. Salahub,  Phys. Rev. B 49, 7874 (1994)", "E. I. Proynov and D. R. Salahub,  Phys. Rev. B 57, 12616–12616 (1998)"],
        doi: &["10.1103/PhysRevB.49.7874", "10.1103/PhysRevB.57.12616"],
    },
    FunctionalInfo {
        id: 23,
        codename: "XC_LDA_C_ML2",
        name: "Modified LSD (version 2) of Proynov and Salahub",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. I. Proynov and D. R. Salahub,  Phys. Rev. B 49, 7874 (1994)", "E. I. Proynov and D. R. Salahub,  Phys. Rev. B 57, 12616–12616 (1998)"],
        doi: &["10.1103/PhysRevB.49.7874", "10.1103/PhysRevB.57.12616"],
    },
    FunctionalInfo {
        id: 24,
        codename: "XC_LDA_C_GOMBAS",
        name: "Gombas",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Gombás,  Fortschr. Phys. 13, 137–156 (1965)"],
        doi: &["10.1002/prop.19650130402"],
    },
    FunctionalInfo {
        id: 25,
        codename: "XC_LDA_C_PW_RPA",
        name: "Perdew & Wang (fit to the RPA energy)",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. P. Perdew and Y. Wang,  Phys. Rev. B 45, 13244 (1992)"],
        doi: &["10.1103/PhysRevB.45.13244"],
    },
    FunctionalInfo {
        id: 26,
        codename: "XC_LDA_C_1D_LOOS",
        name: "P-F Loos correlation LDA",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P.-F. Loos,  J. Chem. Phys. 138, 064108 (2013)"],
        doi: &["10.1063/1.4790613"],
    },
    FunctionalInfo {
        id: 27,
        codename: "XC_LDA_C_RC04",
        name: "Ragot-Cortona",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Ragot and P. Cortona,  J. Chem. Phys. 121, 7671 (2004)"],
        doi: &["10.1063/1.1792153"],
    },
    FunctionalInfo {
        id: 28,
        codename: "XC_LDA_C_VWN_1",
        name: "Vosko, Wilk & Nusair (VWN1)",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. H. Vosko, L. Wilk, and M. Nusair,  Can. J. Phys. 58, 1200 (1980)"],
        doi: &["10.1139/p80-159"],
    },
    FunctionalInfo {
        id: 29,
        codename: "XC_LDA_C_VWN_2",
        name: "Vosko, Wilk & Nusair (VWN2)",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. H. Vosko, L. Wilk, and M. Nusair,  Can. J. Phys. 58, 1200 (1980)"],
        doi: &["10.1139/p80-159"],
    },
    FunctionalInfo {
        id: 30,
        codename: "XC_LDA_C_VWN_3",
        name: "Vosko, Wilk & Nusair (VWN3)",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. H. Vosko, L. Wilk, and M. Nusair,  Can. J. Phys. 58, 1200 (1980)"],
        doi: &["10.1139/p80-159"],
    },
    FunctionalInfo {
        id: 31,
        codename: "XC_LDA_C_VWN_4",
        name: "Vosko, Wilk & Nusair (VWN4)",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. H. Vosko, L. Wilk, and M. Nusair,  Can. J. Phys. 58, 1200 (1980)"],
        doi: &["10.1139/p80-159"],
    },
    FunctionalInfo {
        id: 32,
        codename: "XC_GGA_X_GAM",
        name: "Minnesota GAM exhange functional",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["H. S. Yu, W. Zhang, P. Verma, X. He, and D. G. Truhlar,  Phys. Chem. Chem. Phys. 17, 12146–12160 (2015)"],
        doi: &["10.1039/C5CP01425E"],
    },
    FunctionalInfo {
        id: 33,
        codename: "XC_GGA_C_GAM",
        name: "Minnesota GAM correlation functional",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["H. S. Yu, W. Zhang, P. Verma, X. He, and D. G. Truhlar,  Phys. Chem. Chem. Phys. 17, 12146–12160 (2015)"],
        doi: &["10.1039/C5CP01425E"],
    },
    FunctionalInfo {
        id: 34,
        codename: "XC_GGA_X_HCTH_A",
        name: "HCTH-A",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["F. A. Hamprecht, A. J. Cohen, D. J. Tozer, and N. C. Handy,  J. Chem. Phys. 109, 6264 (1998)"],
        doi: &["10.1063/1.477267"],
    },
    FunctionalInfo {
        id: 35,
        codename: "XC_GGA_X_EV93",
        name: "Engel and Vosko",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. Engel and S. H. Vosko,  Phys. Rev. B 47, 13164–13174 (1993)"],
        doi: &["10.1103/PhysRevB.47.13164"],
    },
    FunctionalInfo {
        id: 36,
        codename: "XC_HYB_MGGA_X_DLDF",
        name: "Dispersionless Density Functional",
        family: Family::HybMgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["K. Pernal, R. Podeszwa, K. Patkowski, and K. Szalewicz,  Phys. Rev. Lett. 103, 263201 (2009)"],
        doi: &["10.1103/PhysRevLett.103.263201"],
    },
    FunctionalInfo {
        id: 37,
        codename: "XC_MGGA_C_DLDF",
        name: "Dispersionless Density Functional",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["K. Pernal, R. Podeszwa, K. Patkowski, and K. Szalewicz,  Phys. Rev. Lett. 103, 263201 (2009)"],
        doi: &["10.1103/PhysRevLett.103.263201"],
    },
    FunctionalInfo {
        id: 38,
        codename: "XC_GGA_X_BCGP",
        name: "Burke, Cancio, Gould, and Pittalis",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["K. Burke, A. Cancio, T. Gould, and S. Pittalis,  ArXiv e-prints  (2014)"],
        doi: &["10.48550/arXiv.1409.4834"],
    },
    FunctionalInfo {
        id: 39,
        codename: "XC_GGA_C_ACGGA",
        name: "acGGA, asymptotically corrected GGA correlation",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. Cancio, G. P. Chen, B. T. Krull, and K. Burke,  J. Chem. Phys. 149, 084116 (2018)", "K. Burke, A. Cancio, T. Gould, and S. Pittalis,  ArXiv e-prints  (2014)"],
        doi: &["10.1063/1.5021597", "10.48550/arXiv.1409.4834"],
    },
    FunctionalInfo {
        id: 40,
        codename: "XC_GGA_X_LAMBDA_OC2_N",
        name: "lambda_OC2(N) version of PBE",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. M. Odashima, K. Capelle, and S. B. Trickey,  J. Chem. Theory Comput. 5, 798–807 (2009)"],
        doi: &["10.1021/ct8005634"],
    },
    FunctionalInfo {
        id: 41,
        codename: "XC_GGA_X_B86_R",
        name: "Revised Becke 86 with modified gradient correction",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["I. Hamada,  Phys. Rev. B 89, 121103 (2014)", "A. D. Becke,  J. Chem. Phys. 84, 4524 (1986)", "A. D. Becke,  J. Chem. Phys. 85, 7184 (1986)"],
        doi: &["10.1103/PhysRevB.89.121103", "10.1063/1.450025", "10.1063/1.451353"],
    },
    FunctionalInfo {
        id: 42,
        codename: "XC_MGGA_XC_ZLP",
        name: "Zhao, Levy & Parr, Eq. (21)",
        family: Family::Mgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Q. Zhao, M. Levy, and R. G. Parr,  Phys. Rev. A 47, 918–922 (1993)"],
        doi: &["10.1103/PhysRevA.47.918"],
    },
    FunctionalInfo {
        id: 43,
        codename: "XC_LDA_XC_ZLP",
        name: "Zhao, Levy & Parr, Eq. (20)",
        family: Family::Lda,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Q. Zhao, M. Levy, and R. G. Parr,  Phys. Rev. A 47, 918–922 (1993)"],
        doi: &["10.1103/PhysRevA.47.918"],
    },
    FunctionalInfo {
        id: 44,
        codename: "XC_GGA_X_LAMBDA_CH_N",
        name: "lambda_CH(N) version of PBE",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. M. Odashima, K. Capelle, and S. B. Trickey,  J. Chem. Theory Comput. 5, 798–807 (2009)"],
        doi: &["10.1021/ct8005634"],
    },
    FunctionalInfo {
        id: 45,
        codename: "XC_GGA_X_LAMBDA_LO_N",
        name: "lambda_LO(N) version of PBE",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. M. Odashima, K. Capelle, and S. B. Trickey,  J. Chem. Theory Comput. 5, 798–807 (2009)"],
        doi: &["10.1021/ct8005634"],
    },
    FunctionalInfo {
        id: 46,
        codename: "XC_GGA_X_HJS_B88_V2",
        name: "HJS screened exchange B88 corrected version",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. Weintraub, T. M. Henderson, and G. E. Scuseria,  J. Chem. Theory Comput. 5, 754–762 (2009)"],
        doi: &["10.1021/ct800530u"],
    },
    FunctionalInfo {
        id: 47,
        codename: "XC_GGA_C_Q2D",
        name: "Chiodo et al",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. Chiodo, L. A. Constantin, E. Fabiano, and F. Della Sala,  Phys. Rev. Lett. 108, 126402 (2012)"],
        doi: &["10.1103/PhysRevLett.108.126402"],
    },
    FunctionalInfo {
        id: 48,
        codename: "XC_GGA_X_Q2D",
        name: "Chiodo et al",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. Chiodo, L. A. Constantin, E. Fabiano, and F. Della Sala,  Phys. Rev. Lett. 108, 126402 (2012)"],
        doi: &["10.1103/PhysRevLett.108.126402"],
    },
    FunctionalInfo {
        id: 49,
        codename: "XC_GGA_X_PBE_MOL",
        name: "Reparametrized PBE by del Campo, Gazquez, Trickey & Vela",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. M. del Campo, J. L. Gázquez, S. B. Trickey, and A. Vela,  J. Chem. Phys. 136, 104108 (2012)"],
        doi: &["10.1063/1.3691197"],
    },
    FunctionalInfo {
        id: 50,
        codename: "XC_LDA_K_TF",
        name: "Thomas-Fermi kinetic energy",
        family: Family::Lda,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. H. Thomas,  Math. Proc. Cambridge Philos. Soc. 23, 542 (1927)", "E. Fermi,  Rend. Accad. Naz. Lincei 6, 602 (1927)"],
        doi: &["10.1017/S0305004100011683"],
    },
    FunctionalInfo {
        id: 51,
        codename: "XC_LDA_K_LP",
        name: "Lee and Parr Gaussian ansatz for the kinetic energy",
        family: Family::Lda,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["C. Lee and R. G. Parr,  Phys. Rev. A 35, 2377 (1987)"],
        doi: &["10.1103/PhysRevA.35.2377"],
    },
    FunctionalInfo {
        id: 52,
        codename: "XC_GGA_K_TFVW",
        name: "Thomas-Fermi plus von Weiszaecker correction",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["C. F. von Weizsäcker,  Z. Phys. 96, 431 (1935)"],
        doi: &["10.1007/BF01337700"],
    },
    FunctionalInfo {
        id: 53,
        codename: "XC_GGA_K_REVAPBEINT",
        name: "interpolated version of revAPBE",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Laricchia, E. Fabiano, L. A. Constantin, and F. Della Sala,  J. Chem. Theory Comput. 7, 2439 (2011)"],
        doi: &["10.1021/ct200382w"],
    },
    FunctionalInfo {
        id: 54,
        codename: "XC_GGA_K_APBEINT",
        name: "interpolated version of APBE",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Laricchia, E. Fabiano, L. A. Constantin, and F. Della Sala,  J. Chem. Theory Comput. 7, 2439 (2011)"],
        doi: &["10.1021/ct200382w"],
    },
    FunctionalInfo {
        id: 55,
        codename: "XC_GGA_K_REVAPBE",
        name: "revised APBE",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. A. Constantin, E. Fabiano, S. Laricchia, and F. Della Sala,  Phys. Rev. Lett. 106, 186406 (2011)"],
        doi: &["10.1103/PhysRevLett.106.186406"],
    },
    FunctionalInfo {
        id: 56,
        codename: "XC_GGA_X_AK13",
        name: "Armiento & Kuemmel 2013",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. Armiento and S. Kümmel,  Phys. Rev. Lett. 111, 036402 (2013)"],
        doi: &["10.1103/PhysRevLett.111.036402"],
    },
    FunctionalInfo {
        id: 57,
        codename: "XC_GGA_K_MEYER",
        name: "Meyer,  Wang, and Young",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. Meyer, G. C. Wang, and W. H. Young,  Z. Naturforsch. A 31, 898 (1976)"],
        doi: &["10.1515/zna-1976-0804"],
    },
    FunctionalInfo {
        id: 58,
        codename: "XC_GGA_X_LV_RPW86",
        name: "Berland and Hyldgaard",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["K. Berland and P. Hyldgaard,  Phys. Rev. B 89, 035412 (2014)"],
        doi: &["10.1103/PhysRevB.89.035412"],
    },
    FunctionalInfo {
        id: 59,
        codename: "XC_GGA_X_PBE_TCA",
        name: "PBE revised by Tognetti et al",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["V. Tognetti, P. Cortona, and C. Adamo,  Chem. Phys. Lett. 460, 536 (2008)"],
        doi: &["10.1016/j.cplett.2008.06.032"],
    },
    FunctionalInfo {
        id: 60,
        codename: "XC_GGA_X_PBEINT",
        name: "PBE for hybrid interfaces",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. Fabiano, L. A. Constantin, and F. Della Sala,  Phys. Rev. B 82, 113104 (2010)"],
        doi: &["10.1103/PhysRevB.82.113104"],
    },
    FunctionalInfo {
        id: 61,
        codename: "XC_GGA_C_ZPBEINT",
        name: "spin-dependent gradient correction to PBEint",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. A. Constantin, E. Fabiano, and F. Della Sala,  Phys. Rev. B 84, 233103 (2011)"],
        doi: &["10.1103/PhysRevB.84.233103"],
    },
    FunctionalInfo {
        id: 62,
        codename: "XC_GGA_C_PBEINT",
        name: "PBE for hybrid interfaces",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. Fabiano, L. A. Constantin, and F. Della Sala,  Phys. Rev. B 82, 113104 (2010)"],
        doi: &["10.1103/PhysRevB.82.113104"],
    },
    FunctionalInfo {
        id: 63,
        codename: "XC_GGA_C_ZPBESOL",
        name: "spin-dependent gradient correction to PBEsol",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. A. Constantin, E. Fabiano, and F. Della Sala,  Phys. Rev. B 84, 233103 (2011)"],
        doi: &["10.1103/PhysRevB.84.233103"],
    },
    FunctionalInfo {
        id: 64,
        codename: "XC_MGGA_XC_OTPSS_D",
        name: "oTPSS-D functional of Goerigk and Grimme",
        family: Family::Mgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. Goerigk and S. Grimme,  J. Chem. Theory Comput. 6, 107 (2010)"],
        doi: &["10.1021/ct900489g"],
    },
    FunctionalInfo {
        id: 65,
        codename: "XC_GGA_XC_OPBE_D",
        name: "oPBE-D functional of Goerigk and Grimme",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. Goerigk and S. Grimme,  J. Chem. Theory Comput. 6, 107 (2010)"],
        doi: &["10.1021/ct900489g"],
    },
    FunctionalInfo {
        id: 66,
        codename: "XC_GGA_XC_OPWLYP_D",
        name: "oPWLYP-D functional of Goerigk and Grimme",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. Goerigk and S. Grimme,  J. Chem. Theory Comput. 6, 107 (2010)"],
        doi: &["10.1021/ct900489g"],
    },
    FunctionalInfo {
        id: 67,
        codename: "XC_GGA_XC_OBLYP_D",
        name: "oBLYP-D functional of Goerigk and Grimme",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. Goerigk and S. Grimme,  J. Chem. Theory Comput. 6, 107 (2010)"],
        doi: &["10.1021/ct900489g"],
    },
    FunctionalInfo {
        id: 68,
        codename: "XC_GGA_X_VMT84_GE",
        name: "VMT{8,4} with constraint satisfaction with mu = mu_GE",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. Vela, J. C. Pacheco-Kato, J. L. Gázquez, J. M. del Campo, and S. B. Trickey,  J. Chem. Phys. 136, 144115 (2012)"],
        doi: &["10.1063/1.3701132"],
    },
    FunctionalInfo {
        id: 69,
        codename: "XC_GGA_X_VMT84_PBE",
        name: "VMT{8,4} with constraint satisfaction with mu = mu_PBE",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. Vela, J. C. Pacheco-Kato, J. L. Gázquez, J. M. del Campo, and S. B. Trickey,  J. Chem. Phys. 136, 144115 (2012)"],
        doi: &["10.1063/1.3701132"],
    },
    FunctionalInfo {
        id: 70,
        codename: "XC_GGA_X_VMT_GE",
        name: "Vela, Medel, and Trickey with mu = mu_GE",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. Vela, V. Medel, and S. B. Trickey,  J. Chem. Phys. 130, 244103 (2009)"],
        doi: &["10.1063/1.3152713"],
    },
    FunctionalInfo {
        id: 71,
        codename: "XC_GGA_X_VMT_PBE",
        name: "Vela, Medel, and Trickey with mu = mu_PBE",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. Vela, V. Medel, and S. B. Trickey,  J. Chem. Phys. 130, 244103 (2009)"],
        doi: &["10.1063/1.3152713"],
    },
    FunctionalInfo {
        id: 72,
        codename: "XC_MGGA_C_CS",
        name: "Colle and Salvetti",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. Colle and O. Salvetti,  Theor. Chim. Acta 37, 329 (1975)", "C. Lee, W. Yang, and R. G. Parr,  Phys. Rev. B 37, 785 (1988)"],
        doi: &["10.1007/BF01028401", "10.1103/PhysRevB.37.785"],
    },
    FunctionalInfo {
        id: 73,
        codename: "XC_MGGA_C_MN12_SX",
        name: "Minnesota MN12-SX correlation functional",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. Peverati and D. G. Truhlar,  Phys. Chem. Chem. Phys. 14, 16187 (2012)"],
        doi: &["10.1039/C2CP42576A"],
    },
    FunctionalInfo {
        id: 74,
        codename: "XC_MGGA_C_MN12_L",
        name: "Minnesota MN12-L correlation functional",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. Peverati and D. G. Truhlar,  Phys. Chem. Chem. Phys. 14, 13171 (2012)"],
        doi: &["10.1039/C2CP42025B"],
    },
    FunctionalInfo {
        id: 75,
        codename: "XC_MGGA_C_M11_L",
        name: "Minnesota M11-L correlation functional",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. Peverati and D. G. Truhlar,  J. Phys. Chem. Lett. 3, 117 (2012)"],
        doi: &["10.1021/jz201525m"],
    },
    FunctionalInfo {
        id: 76,
        codename: "XC_MGGA_C_M11",
        name: "Minnesota M11 correlation functional",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. Peverati and D. G. Truhlar,  J. Phys. Chem. Lett. 2, 2810 (2011)"],
        doi: &["10.1021/jz201170d"],
    },
    FunctionalInfo {
        id: 77,
        codename: "XC_MGGA_C_M08_SO",
        name: "Minnesota M08-SO correlation functional",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Zhao and D. G. Truhlar,  J. Chem. Theory Comput. 4, 1849 (2008)"],
        doi: &["10.1021/ct800246v"],
    },
    FunctionalInfo {
        id: 78,
        codename: "XC_MGGA_C_M08_HX",
        name: "Minnesota M08 correlation functional",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Zhao and D. G. Truhlar,  J. Chem. Theory Comput. 4, 1849 (2008)"],
        doi: &["10.1021/ct800246v"],
    },
    FunctionalInfo {
        id: 79,
        codename: "XC_GGA_C_N12_SX",
        name: "Minnesota N12-SX correlation functional",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. Peverati and D. G. Truhlar,  Phys. Chem. Chem. Phys. 14, 16187 (2012)"],
        doi: &["10.1039/C2CP42576A"],
    },
    FunctionalInfo {
        id: 80,
        codename: "XC_GGA_C_N12",
        name: "Minnesota N12 correlation functional",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. Peverati and D. G. Truhlar,  J. Chem. Theory Comput. 8, 2310 (2012)"],
        doi: &["10.1021/ct3002656"],
    },
    FunctionalInfo {
        id: 81,
        codename: "XC_HYB_GGA_X_N12_SX",
        name: "Minnesota N12-SX exchange functional",
        family: Family::HybGga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. Peverati and D. G. Truhlar,  Phys. Chem. Chem. Phys. 14, 16187 (2012)"],
        doi: &["10.1039/C2CP42576A"],
    },
    FunctionalInfo {
        id: 82,
        codename: "XC_GGA_X_N12",
        name: "Minnesota N12 exchange functional",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. Peverati and D. G. Truhlar,  J. Chem. Theory Comput. 8, 2310 (2012)"],
        doi: &["10.1021/ct3002656"],
    },
    FunctionalInfo {
        id: 83,
        codename: "XC_GGA_C_REGTPSS",
        name: "regularized TPSS correlation",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. P. Perdew, A. Ruzsinszky, G. I. Csonka, L. A. Constantin, and J. Sun,  Phys. Rev. Lett. 103, 026403 (2009)"],
        doi: &["10.1103/PhysRevLett.103.026403"],
    },
    FunctionalInfo {
        id: 84,
        codename: "XC_GGA_C_OP_XALPHA",
        name: "one-parameter progressive functional (Xalpha version)",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. Tsuneda, T. Suzumura, and K. Hirao,  J. Chem. Phys. 110, 10664 (1999)", "T. Tsuneda, T. Suzumura, and K. Hirao,  J. Chem. Phys. 111, 5656–5667 (1999)"],
        doi: &["10.1063/1.479012", "10.1063/1.479954"],
    },
    FunctionalInfo {
        id: 85,
        codename: "XC_GGA_C_OP_G96",
        name: "one-parameter progressive functional (G96 version)",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. Tsuneda, T. Suzumura, and K. Hirao,  J. Chem. Phys. 110, 10664 (1999)", "T. Tsuneda, T. Suzumura, and K. Hirao,  J. Chem. Phys. 111, 5656–5667 (1999)"],
        doi: &["10.1063/1.479012", "10.1063/1.479954"],
    },
    FunctionalInfo {
        id: 86,
        codename: "XC_GGA_C_OP_PBE",
        name: "one-parameter progressive functional (PBE version)",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. Tsuneda, T. Suzumura, and K. Hirao,  J. Chem. Phys. 110, 10664 (1999)", "T. Tsuneda, T. Suzumura, and K. Hirao,  J. Chem. Phys. 111, 5656–5667 (1999)"],
        doi: &["10.1063/1.479012", "10.1063/1.479954"],
    },
    FunctionalInfo {
        id: 87,
        codename: "XC_GGA_C_OP_B88",
        name: "one-parameter progressive functional (B88 version)",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. Tsuneda, T. Suzumura, and K. Hirao,  J. Chem. Phys. 110, 10664 (1999)"],
        doi: &["10.1063/1.479012"],
    },
    FunctionalInfo {
        id: 88,
        codename: "XC_GGA_C_FT97",
        name: "Filatov & Thiel correlation",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. Filatov and W. Thiel,  Int. J. Quantum Chem. 62, 603 (1997)", "M. Filatov and W. Thiel,  Mol. Phys. 91, 847 (1997)"],
        doi: &["10.1002/(SICI)1097-461X(1997)62\\%3A6<603\\%3A\\%3AAID-QUA4>3.0.CO\\%3B2-\\%23", "10.1080/002689797170950"],
    },
    FunctionalInfo {
        id: 89,
        codename: "XC_GGA_C_SPBE",
        name: "PBE correlation to be used with the SSB exchange",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. Swart, M. Solá, and F. M. Bickelhaupt,  J. Chem. Phys. 131, 094103 (2009)"],
        doi: &["10.1063/1.3213193"],
    },
    FunctionalInfo {
        id: 90,
        codename: "XC_GGA_X_SSB_SW",
        name: "Swart, Sola and Bickelhaupt correction to PBE",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. Swart, M. Solá, and F. M. Bickelhaupt,  J. Comput. Methods Sci. Eng. 9, 69 (2009)"],
        doi: &["10.3233/JCM-2009-0230"],
    },
    FunctionalInfo {
        id: 91,
        codename: "XC_GGA_X_SSB",
        name: "Swart, Sola and Bickelhaupt",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. Swart, M. Solá, and F. M. Bickelhaupt,  J. Chem. Phys. 131, 094103 (2009)"],
        doi: &["10.1063/1.3213193"],
    },
    FunctionalInfo {
        id: 92,
        codename: "XC_GGA_X_SSB_D",
        name: "Swart, Sola and Bickelhaupt dispersion",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. Swart, M. Solá, and F. M. Bickelhaupt,  J. Chem. Phys. 131, 094103 (2009)"],
        doi: &["10.1063/1.3213193"],
    },
    FunctionalInfo {
        id: 93,
        codename: "XC_GGA_XC_HCTH_407P",
        name: "HCTH/407+",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Boese, A. Chandra, J. M. L. Martin, and D. Marx,  J. Chem. Phys. 119, 5965 (2003)"],
        doi: &["10.1063/1.1599338"],
    },
    FunctionalInfo {
        id: 94,
        codename: "XC_GGA_XC_HCTH_P76",
        name: "HCTH p=7/6",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["G. Menconi, P. J. Wilson, and D. J. Tozer,  J. Chem. Phys. 114, 3958 (2001)"],
        doi: &["10.1063/1.1342776"],
    },
    FunctionalInfo {
        id: 95,
        codename: "XC_GGA_XC_HCTH_P14",
        name: "HCTH p=1/4",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["G. Menconi, P. J. Wilson, and D. J. Tozer,  J. Chem. Phys. 114, 3958 (2001)"],
        doi: &["10.1063/1.1342776"],
    },
    FunctionalInfo {
        id: 96,
        codename: "XC_GGA_XC_B97_GGA1",
        name: "Becke 97 GGA-1",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. J. Cohen and N. C. Handy,  Chem. Phys. Lett. 316, 160 (2000)"],
        doi: &["10.1016/S0009-2614(99)01273-7"],
    },
    FunctionalInfo {
        id: 97,
        codename: "XC_GGA_C_HCTH_A",
        name: "HCTH-A",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["F. A. Hamprecht, A. J. Cohen, D. J. Tozer, and N. C. Handy,  J. Chem. Phys. 109, 6264 (1998)"],
        doi: &["10.1063/1.477267"],
    },
    FunctionalInfo {
        id: 98,
        codename: "XC_GGA_X_BPCCAC",
        name: "BPCCAC (GRAC for the energy)",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["É. Brémond, D. Pilard, I. Ciofini, H. Chermette, C. Adamo, and P. Cortona,  Theor. Chem. Acc. 131, 1184 (2012)"],
        doi: &["10.1007/s00214-012-1184-0"],
    },
    FunctionalInfo {
        id: 99,
        codename: "XC_GGA_C_REVTCA",
        name: "Tognetti, Cortona, Adamo (revised)",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["V. Tognetti, P. Cortona, and C. Adamo,  Chem. Phys. Lett. 460, 536 (2008)"],
        doi: &["10.1016/j.cplett.2008.06.032"],
    },
    FunctionalInfo {
        id: 100,
        codename: "XC_GGA_C_TCA",
        name: "Tognetti, Cortona, Adamo",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["V. Tognetti, P. Cortona, and C. Adamo,  J. Chem. Phys. 128, 034101 (2008)"],
        doi: &["10.1063/1.2816137"],
    },
    FunctionalInfo {
        id: 101,
        codename: "XC_GGA_X_PBE",
        name: "Perdew, Burke & Ernzerhof",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. P. Perdew, K. Burke, and M. Ernzerhof,  Phys. Rev. Lett. 77, 3865 (1996)", "J. P. Perdew, K. Burke, and M. Ernzerhof,  Phys. Rev. Lett. 78, 1396 (1997)"],
        doi: &["10.1103/PhysRevLett.77.3865", "10.1103/PhysRevLett.78.1396"],
    },
    FunctionalInfo {
        id: 102,
        codename: "XC_GGA_X_PBE_R",
        name: "Revised PBE from Zhang & Yang",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Zhang and W. Yang,  Phys. Rev. Lett. 80, 890 (1998)"],
        doi: &["10.1103/PhysRevLett.80.890"],
    },
    FunctionalInfo {
        id: 103,
        codename: "XC_GGA_X_B86",
        name: "Becke 86",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Becke,  J. Chem. Phys. 84, 4524 (1986)"],
        doi: &["10.1063/1.450025"],
    },
    FunctionalInfo {
        id: 104,
        codename: "XC_HYB_LDA_XC_B93",
        name: "Becke's original half-and-half functional: 50% HF and 50% LDA xc",
        family: Family::HybLda,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Becke,  J. Chem. Phys. 98, 1372 (1993)"],
        doi: &["10.1063/1.464304"],
    },
    FunctionalInfo {
        id: 105,
        codename: "XC_GGA_X_B86_MGC",
        name: "Becke 86 with modified gradient correction",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Becke,  J. Chem. Phys. 84, 4524 (1986)", "A. D. Becke,  J. Chem. Phys. 85, 7184 (1986)"],
        doi: &["10.1063/1.450025", "10.1063/1.451353"],
    },
    FunctionalInfo {
        id: 106,
        codename: "XC_GGA_X_B88",
        name: "Becke 88",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Becke,  Phys. Rev. A 38, 3098 (1988)"],
        doi: &["10.1103/PhysRevA.38.3098"],
    },
    FunctionalInfo {
        id: 107,
        codename: "XC_GGA_X_G96",
        name: "Gill 96",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. M. W. Gill,  Mol. Phys. 89, 433 (1996)"],
        doi: &["10.1080/002689796173813"],
    },
    FunctionalInfo {
        id: 108,
        codename: "XC_GGA_X_PW86",
        name: "Perdew & Wang 86",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. P. Perdew and W. Yue,  Phys. Rev. B 33, 8800 (1986)"],
        doi: &["10.1103/PhysRevB.33.8800"],
    },
    FunctionalInfo {
        id: 109,
        codename: "XC_GGA_X_PW91",
        name: "Perdew & Wang 91",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. P. Perdew. In P. Ziesche and H. Eschrig, editors, Proceedings of the 75. WE-Heraeus-Seminar and 21st Annual International Symposium on Electronic Structure of Solids, 11. Berlin, 1991. Akademie Verlag.", "J. P. Perdew, J. A. Chevary, S. H. Vosko, K. A. Jackson, M. R. Pederson, D. J. Singh, and C. Fiolhais,  Phys. Rev. B 46, 6671 (1992)", "J. P. Perdew, J. A. Chevary, S. H. Vosko, K. A. Jackson, M. R. Pederson, D. J. Singh, and C. Fiolhais,  Phys. Rev. B 48, 4978 (1993)"],
        doi: &["10.1103/PhysRevB.46.6671", "10.1103/PhysRevB.48.4978.2"],
    },
    FunctionalInfo {
        id: 110,
        codename: "XC_GGA_X_OPTX",
        name: "Handy & Cohen OPTX 01",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["N. C. Handy and A. J. Cohen,  Mol. Phys. 99, 403 (2001)"],
        doi: &["10.1080/00268970010018431"],
    },
    FunctionalInfo {
        id: 111,
        codename: "XC_GGA_X_DK87_R1",
        name: "dePristo & Kress 87 version R1",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. E. DePristo and J. D. Kress,  J. Chem. Phys. 86, 1425 (1987)"],
        doi: &["10.1063/1.452230"],
    },
    FunctionalInfo {
        id: 112,
        codename: "XC_GGA_X_DK87_R2",
        name: "dePristo & Kress 87 version R2",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. E. DePristo and J. D. Kress,  J. Chem. Phys. 86, 1425 (1987)"],
        doi: &["10.1063/1.452230"],
    },
    FunctionalInfo {
        id: 113,
        codename: "XC_GGA_X_LG93",
        name: "Lacks & Gordon 93",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["D. J. Lacks and R. G. Gordon,  Phys. Rev. A 47, 4681 (1993)"],
        doi: &["10.1103/PhysRevA.47.4681"],
    },
    FunctionalInfo {
        id: 114,
        codename: "XC_GGA_X_FT97_A",
        name: "Filatov & Thiel 97 (version A)",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. Filatov and W. Thiel,  Mol. Phys. 91, 847 (1997)"],
        doi: &["10.1080/002689797170950"],
    },
    FunctionalInfo {
        id: 115,
        codename: "XC_GGA_X_FT97_B",
        name: "Filatov & Thiel 97 (version B)",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. Filatov and W. Thiel,  Mol. Phys. 91, 847 (1997)"],
        doi: &["10.1080/002689797170950"],
    },
    FunctionalInfo {
        id: 116,
        codename: "XC_GGA_X_PBE_SOL",
        name: "Perdew, Burke & Ernzerhof SOL",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. P. Perdew, A. Ruzsinszky, G. I. Csonka, O. A. Vydrov, G. E. Scuseria, L. A. Constantin, X. Zhou, and K. Burke,  Phys. Rev. Lett. 100, 136406 (2008)"],
        doi: &["10.1103/PhysRevLett.100.136406"],
    },
    FunctionalInfo {
        id: 117,
        codename: "XC_GGA_X_RPBE",
        name: "Hammer, Hansen, and Norskov",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["B. Hammer, L. B. Hansen, and J. K. Nørskov,  Phys. Rev. B 59, 7413 (1999)"],
        doi: &["10.1103/PhysRevB.59.7413"],
    },
    FunctionalInfo {
        id: 118,
        codename: "XC_GGA_X_WC",
        name: "Wu & Cohen",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Z. Wu and R. E. Cohen,  Phys. Rev. B 73, 235116 (2006)"],
        doi: &["10.1103/PhysRevB.73.235116"],
    },
    FunctionalInfo {
        id: 119,
        codename: "XC_GGA_X_MPW91",
        name: "mPW91 of Adamo & Barone",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["C. Adamo and V. Barone,  J. Chem. Phys. 108, 664 (1998)"],
        doi: &["10.1063/1.475428"],
    },
    FunctionalInfo {
        id: 120,
        codename: "XC_GGA_X_AM05",
        name: "Armiento & Mattsson 05",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. Armiento and A. E. Mattsson,  Phys. Rev. B 72, 085108 (2005)", "A. E. Mattsson, R. Armiento, J. Paier, G. Kresse, J. M. Wills, and T. R. Mattsson,  J. Chem. Phys. 128, 084714 (2008)"],
        doi: &["10.1103/PhysRevB.72.085108", "10.1063/1.2835596"],
    },
    FunctionalInfo {
        id: 121,
        codename: "XC_GGA_X_PBEA",
        name: "Madsen 07",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["G. K. H. Madsen,  Phys. Rev. B 75, 195108 (2007)"],
        doi: &["10.1103/PhysRevB.75.195108"],
    },
    FunctionalInfo {
        id: 122,
        codename: "XC_GGA_X_MPBE",
        name: "Adamo & Barone modification to PBE",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["C. Adamo and V. Barone,  J. Chem. Phys. 116, 5933 (2002)"],
        doi: &["10.1063/1.1458927"],
    },
    FunctionalInfo {
        id: 123,
        codename: "XC_GGA_X_XPBE",
        name: "Extended PBE by Xu & Goddard III",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["X. Xu and W. A. Goddard,  J. Chem. Phys. 121, 4068 (2004)"],
        doi: &["10.1063/1.1771632"],
    },
    FunctionalInfo {
        id: 124,
        codename: "XC_GGA_X_2D_B86_MGC",
        name: "Becke 86 with modified gradient correction for 2D",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Pittalis, E. Räsänen, J. G. Vilhena, and M. A. L. Marques,  Phys. Rev. A 79, 012503 (2009)"],
        doi: &["10.1103/PhysRevA.79.012503"],
    },
    FunctionalInfo {
        id: 125,
        codename: "XC_GGA_X_BAYESIAN",
        name: "Bayesian best fit for the enhancement factor",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. J. Mortensen, K. Kaasbjerg, S. L. Frederiksen, J. K. Nørskov, J. P. Sethna, and K. W. Jacobsen,  Phys. Rev. Lett. 95, 216401 (2005)"],
        doi: &["10.1103/PhysRevLett.95.216401"],
    },
    FunctionalInfo {
        id: 126,
        codename: "XC_GGA_X_PBE_JSJR",
        name: "Reparametrized PBE by Pedroza, Silva & Capelle",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. S. Pedroza, A. J. R. da Silva, and K. Capelle,  Phys. Rev. B 79, 201106 (2009)"],
        doi: &["10.1103/PhysRevB.79.201106"],
    },
    FunctionalInfo {
        id: 127,
        codename: "XC_GGA_X_2D_B88",
        name: "Becke 88 in 2D",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. G. Vilhena, E. Räsänen, M. A. L. Marques, and S. Pittalis,  J. Chem. Theory Comput. 10, 1837–1842 (2014)"],
        doi: &["10.1021/ct4010728"],
    },
    FunctionalInfo {
        id: 128,
        codename: "XC_GGA_X_2D_B86",
        name: "Becke 86 in 2D",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. G. Vilhena, E. Räsänen, M. A. L. Marques, and S. Pittalis,  J. Chem. Theory Comput. 10, 1837–1842 (2014)"],
        doi: &["10.1021/ct4010728"],
    },
    FunctionalInfo {
        id: 129,
        codename: "XC_GGA_X_2D_PBE",
        name: "Perdew, Burke & Ernzerhof in 2D",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. G. Vilhena, E. Räsänen, M. A. L. Marques, and S. Pittalis,  J. Chem. Theory Comput. 10, 1837–1842 (2014)"],
        doi: &["10.1021/ct4010728"],
    },
    FunctionalInfo {
        id: 130,
        codename: "XC_GGA_C_PBE",
        name: "Perdew, Burke & Ernzerhof",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. P. Perdew, K. Burke, and M. Ernzerhof,  Phys. Rev. Lett. 77, 3865 (1996)", "J. P. Perdew, K. Burke, and M. Ernzerhof,  Phys. Rev. Lett. 78, 1396 (1997)"],
        doi: &["10.1103/PhysRevLett.77.3865", "10.1103/PhysRevLett.78.1396"],
    },
    FunctionalInfo {
        id: 131,
        codename: "XC_GGA_C_LYP",
        name: "Lee, Yang & Parr",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["C. Lee, W. Yang, and R. G. Parr,  Phys. Rev. B 37, 785 (1988)", "B. Miehlich, A. Savin, H. Stoll, and H. Preuss,  Chem. Phys. Lett. 157, 200 (1989)"],
        doi: &["10.1103/PhysRevB.37.785", "10.1016/0009-2614(89)87234-3"],
    },
    FunctionalInfo {
        id: 132,
        codename: "XC_GGA_C_P86",
        name: "Perdew 86",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. P. Perdew,  Phys. Rev. B 33, 8822 (1986)", "J. P. Perdew,  Phys. Rev. B 34, 7406–7406 (1986)"],
        doi: &["10.1103/PhysRevB.33.8822", "10.1103/PhysRevB.34.7406"],
    },
    FunctionalInfo {
        id: 133,
        codename: "XC_GGA_C_PBE_SOL",
        name: "Perdew, Burke & Ernzerhof SOL",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. P. Perdew, A. Ruzsinszky, G. I. Csonka, O. A. Vydrov, G. E. Scuseria, L. A. Constantin, X. Zhou, and K. Burke,  Phys. Rev. Lett. 100, 136406 (2008)"],
        doi: &["10.1103/PhysRevLett.100.136406"],
    },
    FunctionalInfo {
        id: 134,
        codename: "XC_GGA_C_PW91",
        name: "Perdew & Wang 91",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. P. Perdew. In P. Ziesche and H. Eschrig, editors, Proceedings of the 75. WE-Heraeus-Seminar and 21st Annual International Symposium on Electronic Structure of Solids, 11. Berlin, 1991. Akademie Verlag.", "J. P. Perdew, J. A. Chevary, S. H. Vosko, K. A. Jackson, M. R. Pederson, D. J. Singh, and C. Fiolhais,  Phys. Rev. B 46, 6671 (1992)", "J. P. Perdew, J. A. Chevary, S. H. Vosko, K. A. Jackson, M. R. Pederson, D. J. Singh, and C. Fiolhais,  Phys. Rev. B 48, 4978 (1993)"],
        doi: &["10.1103/PhysRevB.46.6671", "10.1103/PhysRevB.48.4978.2"],
    },
    FunctionalInfo {
        id: 135,
        codename: "XC_GGA_C_AM05",
        name: "Armiento & Mattsson 05",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. Armiento and A. E. Mattsson,  Phys. Rev. B 72, 085108 (2005)", "A. E. Mattsson, R. Armiento, J. Paier, G. Kresse, J. M. Wills, and T. R. Mattsson,  J. Chem. Phys. 128, 084714 (2008)"],
        doi: &["10.1103/PhysRevB.72.085108", "10.1063/1.2835596"],
    },
    FunctionalInfo {
        id: 136,
        codename: "XC_GGA_C_XPBE",
        name: "Extended PBE by Xu & Goddard III",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["X. Xu and W. A. Goddard,  J. Chem. Phys. 121, 4068 (2004)"],
        doi: &["10.1063/1.1771632"],
    },
    FunctionalInfo {
        id: 137,
        codename: "XC_GGA_C_LM",
        name: "Langreth & Mehl",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["D. C. Langreth and M. J. Mehl,  Phys. Rev. Lett. 47, 446 (1981)", "C. D. Hu and D. C. Langreth,  Phys. Scr. 32, 391 (1985)"],
        doi: &["10.1103/PhysRevLett.47.446", "10.1088/0031-8949/32/4/024"],
    },
    FunctionalInfo {
        id: 138,
        codename: "XC_GGA_C_PBE_JRGX",
        name: "Reparametrized PBE by Pedroza, Silva & Capelle",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. S. Pedroza, A. J. R. da Silva, and K. Capelle,  Phys. Rev. B 79, 201106 (2009)"],
        doi: &["10.1103/PhysRevB.79.201106"],
    },
    FunctionalInfo {
        id: 139,
        codename: "XC_GGA_X_OPTB88_VDW",
        name: "opt-Becke 88 for vdW",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Klimeš, D. R. Bowler, and A. Michaelides,  J. Phys.: Condens. Matter 22, 022201 (2010)"],
        doi: &["10.1088/0953-8984/22/2/022201"],
    },
    FunctionalInfo {
        id: 140,
        codename: "XC_GGA_X_PBEK1_VDW",
        name: "Reparametrized PBE for vdW",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Klimeš, D. R. Bowler, and A. Michaelides,  J. Phys.: Condens. Matter 22, 022201 (2010)"],
        doi: &["10.1088/0953-8984/22/2/022201"],
    },
    FunctionalInfo {
        id: 141,
        codename: "XC_GGA_X_OPTPBE_VDW",
        name: "Reparametrized PBE for vdW",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Klimeš, D. R. Bowler, and A. Michaelides,  J. Phys.: Condens. Matter 22, 022201 (2010)"],
        doi: &["10.1088/0953-8984/22/2/022201"],
    },
    FunctionalInfo {
        id: 142,
        codename: "XC_GGA_X_RGE2",
        name: "Regularized PBE",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. Ruzsinszky, G. I. Csonka, and G. E. Scuseria,  J. Chem. Theory Comput. 5, 763 (2009)"],
        doi: &["10.1021/ct8005369"],
    },
    FunctionalInfo {
        id: 143,
        codename: "XC_GGA_C_RGE2",
        name: "Regularized PBE",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. Ruzsinszky, G. I. Csonka, and G. E. Scuseria,  J. Chem. Theory Comput. 5, 763 (2009)"],
        doi: &["10.1021/ct8005369"],
    },
    FunctionalInfo {
        id: 144,
        codename: "XC_GGA_X_RPW86",
        name: "Refitted Perdew & Wang 86",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["É. D. Murray, K. Lee, and D. C. Langreth,  J. Chem. Theory Comput. 5, 2754 (2009)"],
        doi: &["10.1021/ct900365q"],
    },
    FunctionalInfo {
        id: 145,
        codename: "XC_GGA_X_KT1",
        name: "Exchange part of Keal and Tozer version 1",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. W. Keal and D. J. Tozer,  J. Chem. Phys. 119, 3015 (2003)"],
        doi: &["10.1063/1.1590634"],
    },
    FunctionalInfo {
        id: 146,
        codename: "XC_GGA_XC_KT2",
        name: "Keal and Tozer, version 2",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. W. Keal and D. J. Tozer,  J. Chem. Phys. 119, 3015 (2003)"],
        doi: &["10.1063/1.1590634"],
    },
    FunctionalInfo {
        id: 147,
        codename: "XC_GGA_C_WL",
        name: "Wilson & Levy",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. C. Wilson and M. Levy,  Phys. Rev. B 41, 12930 (1990)"],
        doi: &["10.1103/PhysRevB.41.12930"],
    },
    FunctionalInfo {
        id: 148,
        codename: "XC_GGA_C_WI",
        name: "Wilson & Ivanov",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. C. Wilson and S. Ivanov,  Int. J. Quantum Chem. 69, 523 (1998)"],
        doi: &["10.1002/(SICI)1097-461X(1998)69:4<523::AID-QUA9>3.0.CO;2-X"],
    },
    FunctionalInfo {
        id: 149,
        codename: "XC_GGA_X_MB88",
        name: "Modified Becke 88 for proton transfer",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["V. Tognetti and C. Adamo,  J. Phys. Chem. A 113, 14415 (2009)"],
        doi: &["10.1021/jp903672e"],
    },
    FunctionalInfo {
        id: 150,
        codename: "XC_GGA_X_SOGGA",
        name: "Second-order generalized gradient approximation",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Zhao and D. G. Truhlar,  J. Chem. Phys. 128, 184109 (2008)"],
        doi: &["10.1063/1.2912068"],
    },
    FunctionalInfo {
        id: 151,
        codename: "XC_GGA_X_SOGGA11",
        name: "Second-order generalized gradient approximation 2011",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. Peverati, Y. Zhao, and D. G. Truhlar,  J. Phys. Chem. Lett. 2, 1991 (2011)"],
        doi: &["10.1021/jz200616w"],
    },
    FunctionalInfo {
        id: 152,
        codename: "XC_GGA_C_SOGGA11",
        name: "Second-order generalized gradient approximation 2011",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. Peverati, Y. Zhao, and D. G. Truhlar,  J. Phys. Chem. Lett. 2, 1991 (2011)"],
        doi: &["10.1021/jz200616w"],
    },
    FunctionalInfo {
        id: 153,
        codename: "XC_GGA_C_WI0",
        name: "Wilson & Ivanov initial version",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. C. Wilson and S. Ivanov,  Int. J. Quantum Chem. 69, 523 (1998)"],
        doi: &["10.1002/(SICI)1097-461X(1998)69:4<523::AID-QUA9>3.0.CO;2-X"],
    },
    FunctionalInfo {
        id: 154,
        codename: "XC_GGA_XC_TH1",
        name: "Tozer and Handy v. 1",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["D. J. Tozer and N. C. Handy,  J. Chem. Phys. 108, 2545 (1998)"],
        doi: &["10.1063/1.475638"],
    },
    FunctionalInfo {
        id: 155,
        codename: "XC_GGA_XC_TH2",
        name: "Tozer and Handy v. 2",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["D. J. Tozer and N. C. Handy,  J. Phys. Chem. A 102, 3162 (1998)"],
        doi: &["10.1021/jp980259s"],
    },
    FunctionalInfo {
        id: 156,
        codename: "XC_GGA_XC_TH3",
        name: "Tozer and Handy v. 3",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["N. C. Handy and D. J. Tozer,  Mol. Phys. 94, 707 (1998)"],
        doi: &["10.1080/002689798167863"],
    },
    FunctionalInfo {
        id: 157,
        codename: "XC_GGA_XC_TH4",
        name: "Tozer and Handy v. 4",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["N. C. Handy and D. J. Tozer,  Mol. Phys. 94, 707 (1998)"],
        doi: &["10.1080/002689798167863"],
    },
    FunctionalInfo {
        id: 158,
        codename: "XC_GGA_X_C09X",
        name: "C09x to be used with the VdW of Rutgers-Chalmers",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["V. R. Cooper,  Phys. Rev. B 81, 161104 (2010)"],
        doi: &["10.1103/PhysRevB.81.161104"],
    },
    FunctionalInfo {
        id: 159,
        codename: "XC_GGA_C_SOGGA11_X",
        name: "To be used with HYB_GGA_X_SOGGA11_X",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. Peverati and D. G. Truhlar,  J. Chem. Phys. 135, 191102 (2011)"],
        doi: &["10.1063/1.3663871"],
    },
    FunctionalInfo {
        id: 160,
        codename: "XC_GGA_X_LB",
        name: "van Leeuwen & Baerends",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. van Leeuwen and E. J. Baerends,  Phys. Rev. A 49, 2421 (1994)"],
        doi: &["10.1103/PhysRevA.49.2421"],
    },
    FunctionalInfo {
        id: 161,
        codename: "XC_GGA_XC_HCTH_93",
        name: "HCTH/93",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["F. A. Hamprecht, A. J. Cohen, D. J. Tozer, and N. C. Handy,  J. Chem. Phys. 109, 6264 (1998)"],
        doi: &["10.1063/1.477267"],
    },
    FunctionalInfo {
        id: 162,
        codename: "XC_GGA_XC_HCTH_120",
        name: "HCTH/120",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Boese, N. L. Doltsinis, N. C. Handy, and M. Sprik,  J. Chem. Phys. 112, 1670 (2000)"],
        doi: &["10.1063/1.480732"],
    },
    FunctionalInfo {
        id: 163,
        codename: "XC_GGA_XC_HCTH_147",
        name: "HCTH/147",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Boese, N. L. Doltsinis, N. C. Handy, and M. Sprik,  J. Chem. Phys. 112, 1670 (2000)"],
        doi: &["10.1063/1.480732"],
    },
    FunctionalInfo {
        id: 164,
        codename: "XC_GGA_XC_HCTH_407",
        name: "HCTH/407",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Boese and N. C. Handy,  J. Chem. Phys. 114, 5497 (2001)"],
        doi: &["10.1063/1.1347371"],
    },
    FunctionalInfo {
        id: 165,
        codename: "XC_GGA_XC_EDF1",
        name: "EDF1",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. D. Adamson, P. M. W. Gill, and J. A. Pople,  Chem. Phys. Lett. 284, 6 (1998)"],
        doi: &["10.1016/S0009-2614(97)01282-7"],
    },
    FunctionalInfo {
        id: 166,
        codename: "XC_GGA_XC_XLYP",
        name: "XLYP",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["X. Xu and W. A. Goddard,  Proc. Natl. Acad. Sci. U. S. A. 101, 2673 (2004)"],
        doi: &["10.1073/pnas.0308730100"],
    },
    FunctionalInfo {
        id: 167,
        codename: "XC_GGA_XC_KT1",
        name: "Keal and Tozer, version 1",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. W. Keal and D. J. Tozer,  J. Chem. Phys. 119, 3015 (2003)"],
        doi: &["10.1063/1.1590634"],
    },
    FunctionalInfo {
        id: 168,
        codename: "XC_GGA_X_LSPBE",
        name: "lsPBE, a PW91-like modification of PBE exchange",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. C. Pacheco-Kato, J. M. del Campo, J. L. Gázquez, S. B. Trickey, and A. Vela,  Chem. Phys. Lett. 651, 268–273 (2016)"],
        doi: &["10.1016/j.cplett.2016.03.028"],
    },
    FunctionalInfo {
        id: 169,
        codename: "XC_GGA_X_LSRPBE",
        name: "lsRPBE, a PW91-like modification of RPBE",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. C. Pacheco-Kato, J. M. del Campo, J. L. Gázquez, S. B. Trickey, and A. Vela,  Chem. Phys. Lett. 651, 268–273 (2016)"],
        doi: &["10.1016/j.cplett.2016.03.028"],
    },
    FunctionalInfo {
        id: 170,
        codename: "XC_GGA_XC_B97_D",
        name: "Becke 97-D",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Grimme,  J. Comput. Chem. 27, 1787 (2006)"],
        doi: &["10.1002/jcc.20495"],
    },
    FunctionalInfo {
        id: 171,
        codename: "XC_GGA_X_OPTB86B_VDW",
        name: "Becke 86 reoptimized for use with vdW functional of Dion et al",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Klimeš, D. R. Bowler, and A. Michaelides,  Phys. Rev. B 83, 195131 (2011)"],
        doi: &["10.1103/PhysRevB.83.195131"],
    },
    FunctionalInfo {
        id: 172,
        codename: "XC_MGGA_C_REVM11",
        name: "Revised Minnesota M11 correlation functional",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Verma, Y. Wang, S. Ghosh, X. He, and D. G. Truhlar,  J. Phys. Chem. A 123, 2966–2990 (2019)"],
        doi: &["10.1021/acs.jpca.8b11499"],
    },
    FunctionalInfo {
        id: 173,
        codename: "XC_GGA_XC_PBE1W",
        name: "PBE1W",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. E. Dahlke and D. G. Truhlar,  J. Phys. Chem. B 109, 15677 (2005)"],
        doi: &["10.1021/jp052436c"],
    },
    FunctionalInfo {
        id: 174,
        codename: "XC_GGA_XC_MPWLYP1W",
        name: "mPWLYP1w",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. E. Dahlke and D. G. Truhlar,  J. Phys. Chem. B 109, 15677 (2005)"],
        doi: &["10.1021/jp052436c"],
    },
    FunctionalInfo {
        id: 175,
        codename: "XC_GGA_XC_PBELYP1W",
        name: "PBELYP1W",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. E. Dahlke and D. G. Truhlar,  J. Phys. Chem. B 109, 15677 (2005)"],
        doi: &["10.1021/jp052436c"],
    },
    FunctionalInfo {
        id: 176,
        codename: "XC_GGA_C_ACGGAP",
        name: "acGGA+, asymptotically corrected GGA correlation+",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. Cancio, G. P. Chen, B. T. Krull, and K. Burke,  J. Chem. Phys. 149, 084116 (2018)", "K. Burke, A. Cancio, T. Gould, and S. Pittalis,  ArXiv e-prints  (2014)"],
        doi: &["10.1063/1.5021597", "10.48550/arXiv.1409.4834"],
    },
    FunctionalInfo {
        id: 177,
        codename: "XC_HYB_LDA_XC_LDA0",
        name: "LDA hybrid exchange (LDA0)",
        family: Family::HybLda,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Rinke, A. Schleife, E. Kioupakis, A. Janotti, C. Rödl, F. Bechstedt, M. Scheffler, and C. G. Van de Walle,  Phys. Rev. Lett. 108, 126404 (2012)"],
        doi: &["10.1103/PhysRevLett.108.126404"],
    },
    FunctionalInfo {
        id: 178,
        codename: "XC_HYB_LDA_XC_CAM_LDA0",
        name: "CAM version of LDA0",
        family: Family::HybLda,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. A. Mosquera, C. H. Borca, M. A. Ratner, and G. C. Schatz,  J. Phys. Chem. A 120, 1605–1612 (2016)"],
        doi: &["10.1021/acs.jpca.5b10864"],
    },
    FunctionalInfo {
        id: 179,
        codename: "XC_GGA_X_B88_6311G",
        name: "Becke 88 reoptimized with the 6-311G** basis set",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. M. Ugalde, C. Sarasola, and M. Aguado,  J. Phys. B: At, Mol. Opt. Phys. 27, 423–427 (1994)"],
        doi: &["10.1088/0953-4075/27/3/009"],
    },
    FunctionalInfo {
        id: 180,
        codename: "XC_GGA_X_NCAP",
        name: "Nearly correct asymptotic potential",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Carmona-Espíndola, J. L. Gázquez, A. Vela, and S. B. Trickey,  J. Chem. Theory Comput. 15, 303–310 (2019)"],
        doi: &["10.1021/acs.jctc.8b00998"],
    },
    FunctionalInfo {
        id: 181,
        codename: "XC_GGA_XC_NCAP",
        name: "NCAP exchange + P86 correlation",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Carmona-Espíndola, J. L. Gázquez, A. Vela, and S. B. Trickey,  J. Chem. Theory Comput. 15, 303–310 (2019)"],
        doi: &["10.1021/acs.jctc.8b00998"],
    },
    FunctionalInfo {
        id: 182,
        codename: "XC_GGA_X_LBM",
        name: "van Leeuwen & Baerends modified",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. R. T. Schipper, O. V. Gritsenko, S. J. A. van Gisbergen, and E. J. Baerends,  J. Chem. Phys. 112, 1344 (2000)"],
        doi: &["10.1063/1.480688"],
    },
    FunctionalInfo {
        id: 183,
        codename: "XC_GGA_X_OL2",
        name: "Exchange form based on Ou-Yang and Levy v.2",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Fuentealba and O. Reyes,  Chem. Phys. Lett. 232, 31 (1995)", "H. Ou-Yang and M. Levy,  Int. J. Quantum Chem. 40, 379 (1991)"],
        doi: &["10.1016/0009-2614(94)01321-L", "10.1002/qua.560400309"],
    },
    FunctionalInfo {
        id: 184,
        codename: "XC_GGA_X_APBE",
        name: "mu fixed from the semiclassical neutral atom",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. A. Constantin, E. Fabiano, S. Laricchia, and F. Della Sala,  Phys. Rev. Lett. 106, 186406 (2011)"],
        doi: &["10.1103/PhysRevLett.106.186406"],
    },
    FunctionalInfo {
        id: 185,
        codename: "XC_GGA_K_APBE",
        name: "mu fixed from the semiclassical neutral atom",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. A. Constantin, E. Fabiano, S. Laricchia, and F. Della Sala,  Phys. Rev. Lett. 106, 186406 (2011)"],
        doi: &["10.1103/PhysRevLett.106.186406"],
    },
    FunctionalInfo {
        id: 186,
        codename: "XC_GGA_C_APBE",
        name: "mu fixed from the semiclassical neutral atom",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. A. Constantin, E. Fabiano, S. Laricchia, and F. Della Sala,  Phys. Rev. Lett. 106, 186406 (2011)"],
        doi: &["10.1103/PhysRevLett.106.186406"],
    },
    FunctionalInfo {
        id: 187,
        codename: "XC_GGA_K_TW1",
        name: "Tran and Wesolowski set 1 (Table II)",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["F. Tran and T. A. Wesołowski,  Int. J. Quantum Chem. 89, 441 (2002)"],
        doi: &["10.1002/qua.10306"],
    },
    FunctionalInfo {
        id: 188,
        codename: "XC_GGA_K_TW2",
        name: "Tran and Wesolowski set 2 (Table II)",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["F. Tran and T. A. Wesołowski,  Int. J. Quantum Chem. 89, 441 (2002)"],
        doi: &["10.1002/qua.10306"],
    },
    FunctionalInfo {
        id: 189,
        codename: "XC_GGA_K_TW3",
        name: "Tran and Wesolowski set 3 (Table II)",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["F. Tran and T. A. Wesołowski,  Int. J. Quantum Chem. 89, 441 (2002)"],
        doi: &["10.1002/qua.10306"],
    },
    FunctionalInfo {
        id: 190,
        codename: "XC_GGA_K_TW4",
        name: "Tran and Wesolowski set 4 (Table II)",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["F. Tran and T. A. Wesołowski,  Int. J. Quantum Chem. 89, 441 (2002)"],
        doi: &["10.1002/qua.10306"],
    },
    FunctionalInfo {
        id: 191,
        codename: "XC_GGA_X_HTBS",
        name: "Haas, Tran, Blaha, and Schwarz",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Haas, F. Tran, P. Blaha, and K. Schwarz,  Phys. Rev. B 83, 205117 (2011)"],
        doi: &["10.1103/PhysRevB.83.205117"],
    },
    FunctionalInfo {
        id: 192,
        codename: "XC_GGA_X_AIRY",
        name: "Constantin et al based on the Airy gas",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. A. Constantin, A. Ruzsinszky, and J. P. Perdew,  Phys. Rev. B 80, 035125 (2009)"],
        doi: &["10.1103/PhysRevB.80.035125"],
    },
    FunctionalInfo {
        id: 193,
        codename: "XC_GGA_X_LAG",
        name: "Local Airy Gas",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. Vitos, B. Johansson, J. Kollár, and H. L. Skriver,  Phys. Rev. B 62, 10046 (2000)"],
        doi: &["10.1103/PhysRevB.62.10046"],
    },
    FunctionalInfo {
        id: 194,
        codename: "XC_GGA_XC_MOHLYP",
        name: "Functional for organometallic chemistry",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["N. E. Schultz, Y. Zhao, and D. G. Truhlar,  J. Phys. Chem. A 109, 11127 (2005)"],
        doi: &["10.1021/jp0539223"],
    },
    FunctionalInfo {
        id: 195,
        codename: "XC_GGA_XC_MOHLYP2",
        name: "Functional for barrier heights",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Zheng, Y. Zhao, and D. G. Truhlar,  J. Chem. Theory Comput. 5, 808 (2009)"],
        doi: &["10.1021/ct800568m"],
    },
    FunctionalInfo {
        id: 196,
        codename: "XC_LDA_XC_TH_FL",
        name: "Tozer and Handy v. FL",
        family: Family::Lda,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["D. J. Tozer and N. C. Handy,  J. Chem. Phys. 108, 2545 (1998)"],
        doi: &["10.1063/1.475638"],
    },
    FunctionalInfo {
        id: 197,
        codename: "XC_GGA_XC_TH_FC",
        name: "Tozer and Handy v. FC",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["D. J. Tozer, N. C. Handy, and W. H. Green,  Chem. Phys. Lett. 273, 183 (1997)"],
        doi: &["10.1016/S0009-2614(97)00586-1"],
    },
    FunctionalInfo {
        id: 198,
        codename: "XC_GGA_XC_TH_FCFO",
        name: "Tozer and Handy v. FCFO",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["D. J. Tozer, N. C. Handy, and W. H. Green,  Chem. Phys. Lett. 273, 183 (1997)"],
        doi: &["10.1016/S0009-2614(97)00586-1"],
    },
    FunctionalInfo {
        id: 199,
        codename: "XC_GGA_XC_TH_FCO",
        name: "Tozer and Handy v. FCO",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["D. J. Tozer, N. C. Handy, and W. H. Green,  Chem. Phys. Lett. 273, 183 (1997)"],
        doi: &["10.1016/S0009-2614(97)00586-1"],
    },
    FunctionalInfo {
        id: 200,
        codename: "XC_GGA_C_OPTC",
        name: "Optimized correlation functional of Cohen and Handy",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. J. Cohen and N. C. Handy,  Mol. Phys. 99, 607 (2001)"],
        doi: &["10.1080/00268970010023435"],
    },
    FunctionalInfo {
        id: 201,
        codename: "XC_MGGA_X_LTA",
        name: "Local tau approximation",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. Ernzerhof and G. E. Scuseria,  J. Chem. Phys. 111, 911 (1999)"],
        doi: &["10.1063/1.479374"],
    },
    FunctionalInfo {
        id: 202,
        codename: "XC_MGGA_X_TPSS",
        name: "Tao, Perdew, Staroverov & Scuseria",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Tao, J. P. Perdew, V. N. Staroverov, and G. E. Scuseria,  Phys. Rev. Lett. 91, 146401 (2003)", "J. P. Perdew, J. Tao, V. N. Staroverov, and G. E. Scuseria,  J. Chem. Phys. 120, 6898 (2004)"],
        doi: &["10.1103/PhysRevLett.91.146401", "10.1063/1.1665298"],
    },
    FunctionalInfo {
        id: 203,
        codename: "XC_MGGA_X_M06_L",
        name: "Minnesota M06-L exchange functional",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Zhao and D. G. Truhlar,  J. Chem. Phys. 125, 194101 (2006)"],
        doi: &["10.1063/1.2370993"],
    },
    FunctionalInfo {
        id: 204,
        codename: "XC_MGGA_X_GVT4",
        name: "GVT4 (X part of VSXC)",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. Van Voorhis and G. E. Scuseria,  J. Chem. Phys. 109, 400–410 (1998)", "T. Van Voorhis and G. E. Scuseria,  J. Chem. Phys. 129, 219901 (2008)"],
        doi: &["10.1063/1.476577", "10.1063/1.3005348"],
    },
    FunctionalInfo {
        id: 205,
        codename: "XC_MGGA_X_TAU_HCTH",
        name: "tau-HCTH from Boese and Handy",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Boese and N. C. Handy,  J. Chem. Phys. 116, 9559 (2002)"],
        doi: &["10.1063/1.1476309"],
    },
    FunctionalInfo {
        id: 206,
        codename: "XC_MGGA_X_BR89",
        name: "Becke-Roussel 89, gamma = 0.8",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Becke and M. R. Roussel,  Phys. Rev. A 39, 3761 (1989)"],
        doi: &["10.1103/PhysRevA.39.3761"],
    },
    FunctionalInfo {
        id: 207,
        codename: "XC_MGGA_X_BJ06",
        name: "Becke & Johnson 06",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Becke and E. R. Johnson,  J. Chem. Phys. 124, 221101 (2006)"],
        doi: &["10.1063/1.2213970"],
    },
    FunctionalInfo {
        id: 208,
        codename: "XC_MGGA_X_TB09",
        name: "Tran & Blaha 09",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["F. Tran and P. Blaha,  Phys. Rev. Lett. 102, 226401 (2009)"],
        doi: &["10.1103/PhysRevLett.102.226401"],
    },
    FunctionalInfo {
        id: 209,
        codename: "XC_MGGA_X_RPP09",
        name: "Rasanen, Pittalis & Proetto 09",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. Räsänen, S. Pittalis, and C. R. Proetto,  J. Chem. Phys. 132, 044112 (2010)"],
        doi: &["10.1063/1.3300063"],
    },
    FunctionalInfo {
        id: 210,
        codename: "XC_MGGA_X_2D_PRHG07",
        name: "Pittalis-Rasanen-Helbig-Gross 2007",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Pittalis, E. Räsänen, N. Helbig, and E. K. U. Gross,  Phys. Rev. B 76, 235314 (2007)"],
        doi: &["10.1103/PhysRevB.76.235314"],
    },
    FunctionalInfo {
        id: 211,
        codename: "XC_MGGA_X_2D_PRHG07_PRP10",
        name: "PRHG07 with Pittalis-Rasanen-Proetto 2010 correction",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Pittalis, E. Räsänen, N. Helbig, and E. K. U. Gross,  Phys. Rev. B 76, 235314 (2007)", "S. Pittalis, E. Räsänen, and C. R. Proetto,  Phys. Rev. B 81, 115108 (2010)"],
        doi: &["10.1103/PhysRevB.76.235314", "10.1103/PhysRevB.81.115108"],
    },
    FunctionalInfo {
        id: 212,
        codename: "XC_MGGA_X_REVTPSS",
        name: "revised Tao, Perdew, Staroverov & Scuseria",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. P. Perdew, A. Ruzsinszky, G. I. Csonka, L. A. Constantin, and J. Sun,  Phys. Rev. Lett. 103, 026403 (2009)", "J. P. Perdew, A. Ruzsinszky, G. I. Csonka, L. A. Constantin, and J. Sun,  Phys. Rev. Lett. 106, 179902 (2011)"],
        doi: &["10.1103/PhysRevLett.103.026403", "10.1103/PhysRevLett.106.179902"],
    },
    FunctionalInfo {
        id: 213,
        codename: "XC_MGGA_X_PKZB",
        name: "Perdew, Kurth, Zupan, and Blaha",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. P. Perdew, S. Kurth, A. Zupan, and P. Blaha,  Phys. Rev. Lett. 82, 2544 (1999)"],
        doi: &["10.1103/PhysRevLett.82.2544"],
    },
    FunctionalInfo {
        id: 214,
        codename: "XC_MGGA_X_BR89_1",
        name: "Becke-Roussel 89, gamma = 1.0",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Becke and M. R. Roussel,  Phys. Rev. A 39, 3761 (1989)"],
        doi: &["10.1103/PhysRevA.39.3761"],
    },
    FunctionalInfo {
        id: 215,
        codename: "XC_GGA_X_ECMV92",
        name: "Engel, Chevary, Macdonald and Vosko",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. Engel, J. A. Chevary, L. D. Macdonald, and S. H. Vosko,  Z. Phys. D: At, Mol. Clusters 23, 7–14 (1992)"],
        doi: &["10.1007/BF01436696"],
    },
    FunctionalInfo {
        id: 216,
        codename: "XC_GGA_C_PBE_VWN",
        name: "Perdew, Burke & Ernzerhof based on VWN correlation",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. Kraisler, G. Makov, and I. Kelson,  Phys. Rev. A 82, 042516 (2010)", "J. P. Perdew, K. Burke, and M. Ernzerhof,  Phys. Rev. Lett. 77, 3865 (1996)", "J. P. Perdew, K. Burke, and M. Ernzerhof,  Phys. Rev. Lett. 78, 1396 (1997)"],
        doi: &["10.1103/PhysRevA.82.042516", "10.1103/PhysRevLett.77.3865", "10.1103/PhysRevLett.78.1396"],
    },
    FunctionalInfo {
        id: 217,
        codename: "XC_GGA_C_P86_FT",
        name: "Perdew 86 with more accurate value for ftilde",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. P. Perdew,  Phys. Rev. B 33, 8822 (1986)", "J. P. Perdew,  Phys. Rev. B 34, 7406–7406 (1986)"],
        doi: &["10.1103/PhysRevB.33.8822", "10.1103/PhysRevB.34.7406"],
    },
    FunctionalInfo {
        id: 218,
        codename: "XC_GGA_K_RATIONAL_P",
        name: "RATIONAL$^{p}$ by Lehtomaki and Lopez-Acevedo (by default $p=3/2$, $C_{2}=0.7687$)",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Lehtomäki and O. Lopez-Acevedo,  Phys. Rev. B 100, 165111 (2019)"],
        doi: &["10.1103/PhysRevB.100.165111"],
    },
    FunctionalInfo {
        id: 219,
        codename: "XC_GGA_K_PG1",
        name: "PG1 (Pauli-Gaussian) functional by Constantin, Fabiano, and Della Sala",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. A. Constantin, E. Fabiano, and F. Della Sala,  J. Phys. Chem. Lett. 9, 4385–4390 (2018)"],
        doi: &["10.1021/acs.jpclett.8b01926"],
    },
    FunctionalInfo {
        id: 220,
        codename: "XC_MGGA_K_PGSL025",
        name: "PGSL025 (Pauli-Gaussian) functional by Constantin, Fabiano, and Della Sala",
        family: Family::Mgga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. A. Constantin, E. Fabiano, and F. Della Sala,  J. Phys. Chem. Lett. 9, 4385–4390 (2018)"],
        doi: &["10.1021/acs.jpclett.8b01926"],
    },
    FunctionalInfo {
        id: 221,
        codename: "XC_MGGA_X_MS0",
        name: "MS exchange of Sun, Xiao, and Ruzsinszky",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Sun, B. Xiao, and A. Ruzsinszky,  J. Chem. Phys. 137, 051101 (2012)"],
        doi: &["10.1063/1.4742312"],
    },
    FunctionalInfo {
        id: 222,
        codename: "XC_MGGA_X_MS1",
        name: "MS1 exchange of Sun, et al",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Sun, R. Haunschild, B. Xiao, I. W. Bulik, G. E. Scuseria, and J. P. Perdew,  J. Chem. Phys. 138, 044113 (2013)"],
        doi: &["10.1063/1.4789414"],
    },
    FunctionalInfo {
        id: 223,
        codename: "XC_MGGA_X_MS2",
        name: "MS2 exchange of Sun, et al",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Sun, R. Haunschild, B. Xiao, I. W. Bulik, G. E. Scuseria, and J. P. Perdew,  J. Chem. Phys. 138, 044113 (2013)"],
        doi: &["10.1063/1.4789414"],
    },
    FunctionalInfo {
        id: 224,
        codename: "XC_HYB_MGGA_X_MS2H",
        name: "MS2 hybrid exchange of Sun, et al",
        family: Family::HybMgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Sun, R. Haunschild, B. Xiao, I. W. Bulik, G. E. Scuseria, and J. P. Perdew,  J. Chem. Phys. 138, 044113 (2013)"],
        doi: &["10.1063/1.4789414"],
    },
    FunctionalInfo {
        id: 225,
        codename: "XC_MGGA_X_TH",
        name: "Tsuneda and Hirao",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. Tsuneda and K. Hirao,  Phys. Rev. B 62, 15527–15531 (2000)"],
        doi: &["10.1103/PhysRevB.62.15527"],
    },
    FunctionalInfo {
        id: 226,
        codename: "XC_MGGA_X_M11_L",
        name: "Minnesota M11-L exchange functional",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. Peverati and D. G. Truhlar,  J. Phys. Chem. Lett. 3, 117 (2012)"],
        doi: &["10.1021/jz201525m"],
    },
    FunctionalInfo {
        id: 227,
        codename: "XC_MGGA_X_MN12_L",
        name: "Minnesota MN12-L exchange functional",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. Peverati and D. G. Truhlar,  Phys. Chem. Chem. Phys. 14, 13171 (2012)"],
        doi: &["10.1039/C2CP42025B"],
    },
    FunctionalInfo {
        id: 228,
        codename: "XC_MGGA_X_MS2_REV",
        name: "MS2 exchange of Sun, et al with revised value for c",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Sun, R. Haunschild, B. Xiao, I. W. Bulik, G. E. Scuseria, and J. P. Perdew,  J. Chem. Phys. 138, 044113 (2013)", "J. W. Furness and J. Sun,  Phys. Rev. B 99, 041119 (2019)"],
        doi: &["10.1063/1.4789414", "10.1103/PhysRevB.99.041119"],
    },
    FunctionalInfo {
        id: 229,
        codename: "XC_MGGA_XC_CC06",
        name: "Cancio and Chou 2006",
        family: Family::Mgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. C. Cancio and M. Y. Chou,  Phys. Rev. B 74, 081202 (2006)"],
        doi: &["10.1103/PhysRevB.74.081202"],
    },
    FunctionalInfo {
        id: 230,
        codename: "XC_MGGA_X_GP86",
        name: "Ghosh-Parr 1986 meta-GGA exchange, later reinvestigated by Manby and Knowles",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. K. Ghosh and R. G. Parr,  Phys. Rev. A 34, 785–791 (1986)", "F. R. Manby and P. J. Knowles,  J. Chem. Phys. 112, 7002 (2000)"],
        doi: &["10.1103/PhysRevA.34.785", "10.1063/1.481298"],
    },
    FunctionalInfo {
        id: 231,
        codename: "XC_MGGA_C_TPSS",
        name: "Tao, Perdew, Staroverov & Scuseria",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Tao, J. P. Perdew, V. N. Staroverov, and G. E. Scuseria,  Phys. Rev. Lett. 91, 146401 (2003)", "J. P. Perdew, J. Tao, V. N. Staroverov, and G. E. Scuseria,  J. Chem. Phys. 120, 6898 (2004)"],
        doi: &["10.1103/PhysRevLett.91.146401", "10.1063/1.1665298"],
    },
    FunctionalInfo {
        id: 232,
        codename: "XC_MGGA_C_VSXC",
        name: "VSXC (correlation part)",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. Van Voorhis and G. E. Scuseria,  J. Chem. Phys. 109, 400–410 (1998)", "T. Van Voorhis and G. E. Scuseria,  J. Chem. Phys. 129, 219901 (2008)"],
        doi: &["10.1063/1.476577", "10.1063/1.3005348"],
    },
    FunctionalInfo {
        id: 233,
        codename: "XC_MGGA_C_M06_L",
        name: "Minnesota M06-L correlation functional",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Zhao and D. G. Truhlar,  J. Chem. Phys. 125, 194101 (2006)", "Y. Zhao and D. G. Truhlar,  Theor. Chem. Acc. 120, 215 (2008)"],
        doi: &["10.1063/1.2370993", "10.1007/s00214-007-0310-x"],
    },
    FunctionalInfo {
        id: 234,
        codename: "XC_MGGA_C_M06_HF",
        name: "Minnesota M06-HF correlation functional",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Zhao and D. G. Truhlar,  J. Phys. Chem. A 110, 13126 (2006)"],
        doi: &["10.1021/jp066479k"],
    },
    FunctionalInfo {
        id: 235,
        codename: "XC_MGGA_C_M06",
        name: "Minnesota M06 correlation functional",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Zhao and D. G. Truhlar,  Theor. Chem. Acc. 120, 215 (2008)"],
        doi: &["10.1007/s00214-007-0310-x"],
    },
    FunctionalInfo {
        id: 236,
        codename: "XC_MGGA_C_M06_2X",
        name: "Minnesota M06-2X correlation functional",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Zhao and D. G. Truhlar,  Theor. Chem. Acc. 120, 215 (2008)"],
        doi: &["10.1007/s00214-007-0310-x"],
    },
    FunctionalInfo {
        id: 237,
        codename: "XC_MGGA_C_M05",
        name: "Minnesota M05 correlation functional",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Zhao, N. E. Schultz, and D. G. Truhlar,  J. Chem. Phys. 123, 161103 (2005)"],
        doi: &["10.1063/1.2126975"],
    },
    FunctionalInfo {
        id: 238,
        codename: "XC_MGGA_C_M05_2X",
        name: "Minnesota M05-2X correlation functional",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Zhao, N. E. Schultz, and D. G. Truhlar,  J. Chem. Theory Comput. 2, 364 (2006)"],
        doi: &["10.1021/ct0502763"],
    },
    FunctionalInfo {
        id: 239,
        codename: "XC_MGGA_C_PKZB",
        name: "Perdew, Kurth, Zupan, and Blaha",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. P. Perdew, S. Kurth, A. Zupan, and P. Blaha,  Phys. Rev. Lett. 82, 2544 (1999)"],
        doi: &["10.1103/PhysRevLett.82.2544"],
    },
    FunctionalInfo {
        id: 240,
        codename: "XC_MGGA_C_BC95",
        name: "Becke correlation 95",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Becke,  J. Chem. Phys. 104, 1040 (1996)"],
        doi: &["10.1063/1.470829"],
    },
    FunctionalInfo {
        id: 241,
        codename: "XC_MGGA_C_REVTPSS",
        name: "revised TPSS correlation",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. P. Perdew, A. Ruzsinszky, G. I. Csonka, L. A. Constantin, and J. Sun,  Phys. Rev. Lett. 103, 026403 (2009)", "J. P. Perdew, A. Ruzsinszky, G. I. Csonka, L. A. Constantin, and J. Sun,  Phys. Rev. Lett. 106, 179902 (2011)"],
        doi: &["10.1103/PhysRevLett.103.026403", "10.1103/PhysRevLett.106.179902"],
    },
    FunctionalInfo {
        id: 242,
        codename: "XC_MGGA_XC_TPSSLYP1W",
        name: "TPSSLYP1W",
        family: Family::Mgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. E. Dahlke and D. G. Truhlar,  J. Phys. Chem. B 109, 15677 (2005)"],
        doi: &["10.1021/jp052436c"],
    },
    FunctionalInfo {
        id: 243,
        codename: "XC_MGGA_X_MK00B",
        name: "Exchange for accurate virtual orbital energies (v. B)",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["F. R. Manby and P. J. Knowles,  J. Chem. Phys. 112, 7002 (2000)"],
        doi: &["10.1063/1.481298"],
    },
    FunctionalInfo {
        id: 244,
        codename: "XC_MGGA_X_BLOC",
        name: "functional with balanced localization",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. A. Constantin, E. Fabiano, and F. Della Sala,  J. Chem. Theory Comput. 9, 2256 (2013)"],
        doi: &["10.1021/ct400148r"],
    },
    FunctionalInfo {
        id: 245,
        codename: "XC_MGGA_X_MODTPSS",
        name: "Modified Tao, Perdew, Staroverov & Scuseria",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. P. Perdew, A. Ruzsinszky, J. Tao, G. I. Csonka, and G. E. Scuseria,  Phys. Rev. A 76, 042506 (2007)"],
        doi: &["10.1103/PhysRevA.76.042506"],
    },
    FunctionalInfo {
        id: 246,
        codename: "XC_GGA_C_PBELOC",
        name: "Semilocal dynamical correlation",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. A. Constantin, E. Fabiano, and F. Della Sala,  Phys. Rev. B 86, 035130 (2012)"],
        doi: &["10.1103/PhysRevB.86.035130"],
    },
    FunctionalInfo {
        id: 247,
        codename: "XC_MGGA_C_TPSSLOC",
        name: "Semilocal dynamical correlation",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. A. Constantin, E. Fabiano, and F. Della Sala,  Phys. Rev. B 86, 035130 (2012)"],
        doi: &["10.1103/PhysRevB.86.035130"],
    },
    FunctionalInfo {
        id: 248,
        codename: "XC_HYB_MGGA_X_MN12_SX",
        name: "Minnesota MN12-SX hybrid exchange functional",
        family: Family::HybMgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. Peverati and D. G. Truhlar,  Phys. Chem. Chem. Phys. 14, 16187 (2012)"],
        doi: &["10.1039/C2CP42576A"],
    },
    FunctionalInfo {
        id: 249,
        codename: "XC_MGGA_X_MBEEF",
        name: "mBEEF exchange",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Wellendorff, K. T. Lundgaard, K. W. Jacobsen, and T. Bligaard,  J. Chem. Phys. 140, 144107 (2014)"],
        doi: &["10.1063/1.4870397"],
    },
    FunctionalInfo {
        id: 250,
        codename: "XC_MGGA_X_MBEEFVDW",
        name: "mBEEF-vdW exchange",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["K. T. Lundgaard, J. Wellendorff, J. Voss, K. W. Jacobsen, and T. Bligaard,  Phys. Rev. B 93, 235162 (2016)"],
        doi: &["10.1103/PhysRevB.93.235162"],
    },
    FunctionalInfo {
        id: 251,
        codename: "XC_MGGA_C_TM",
        name: "Tao and Mo 2016 correlation",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Tao and Y. Mo,  Phys. Rev. Lett. 117, 073001 (2016)"],
        doi: &["10.1103/PhysRevLett.117.073001"],
    },
    FunctionalInfo {
        id: 252,
        codename: "XC_GGA_C_P86VWN",
        name: "Perdew 86 based on VWN5 correlation",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. P. Perdew,  Phys. Rev. B 33, 8822 (1986)"],
        doi: &["10.1103/PhysRevB.33.8822"],
    },
    FunctionalInfo {
        id: 253,
        codename: "XC_GGA_C_P86VWN_FT",
        name: "Perdew 86 based on VWN5 correlation, with more accurate value for ftilde",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. P. Perdew,  Phys. Rev. B 33, 8822 (1986)"],
        doi: &["10.1103/PhysRevB.33.8822"],
    },
    FunctionalInfo {
        id: 254,
        codename: "XC_MGGA_XC_B97M_V",
        name: "B97M-V exchange-correlation functional",
        family: Family::Mgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["N. Mardirossian and M. Head-Gordon,  J. Chem. Phys. 142, 074111 (2015)"],
        doi: &["10.1063/1.4907719"],
    },
    FunctionalInfo {
        id: 255,
        codename: "XC_GGA_XC_VV10",
        name: "Vydrov and Van Voorhis",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["O. A. Vydrov and T. Van Voorhis,  J. Chem. Phys. 133, 244103 (2010)"],
        doi: &["10.1063/1.3521275"],
    },
    FunctionalInfo {
        id: 256,
        codename: "XC_MGGA_X_JK",
        name: "Jemmer-Knowles meta-GGA exchange",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &[],
        doi: &[],
    },
    FunctionalInfo {
        id: 257,
        codename: "XC_MGGA_X_MVS",
        name: "MVS exchange of Sun, Perdew, and Ruzsinszky",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Sun, J. P. Perdew, and A. Ruzsinszky,  Proc. Natl. Acad. Sci. U. S. A. 112, 685–689 (2015)"],
        doi: &["10.1073/pnas.1423145112"],
    },
    FunctionalInfo {
        id: 258,
        codename: "XC_GGA_C_PBEFE",
        name: "PBE for formation energies",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. Sarmiento-Pérez, S. Botti, and M. A. L. Marques,  J. Chem. Theory Comput. 11, 3844–3850 (2015)"],
        doi: &["10.1021/acs.jctc.5b00529"],
    },
    FunctionalInfo {
        id: 259,
        codename: "XC_LDA_XC_KSDT",
        name: "Karasiev, Sjostrom, Dufty & Trickey",
        family: Family::Lda,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["V. V. Karasiev, T. Sjostrom, J. Dufty, and S. B. Trickey,  Phys. Rev. Lett. 112, 076403 (2014)"],
        doi: &["10.1103/PhysRevLett.112.076403"],
    },
    FunctionalInfo {
        id: 260,
        codename: "XC_MGGA_X_MN15_L",
        name: "Minnesota MN15-L exchange functional",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["H. S. Yu, X. He, and D. G. Truhlar,  J. Chem. Theory Comput. 12, 1280–1293 (2016)"],
        doi: &["10.1021/acs.jctc.5b01082"],
    },
    FunctionalInfo {
        id: 261,
        codename: "XC_MGGA_C_MN15_L",
        name: "Minnesota MN15-L correlation functional",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["H. S. Yu, X. He, and D. G. Truhlar,  J. Chem. Theory Comput. 12, 1280–1293 (2016)"],
        doi: &["10.1021/acs.jctc.5b01082"],
    },
    FunctionalInfo {
        id: 262,
        codename: "XC_GGA_C_OP_PW91",
        name: "one-parameter progressive functional (PW91 version)",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. Tsuneda, T. Suzumura, and K. Hirao,  J. Chem. Phys. 110, 10664 (1999)", "T. Tsuneda, T. Suzumura, and K. Hirao,  J. Chem. Phys. 111, 5656–5667 (1999)"],
        doi: &["10.1063/1.479012", "10.1063/1.479954"],
    },
    FunctionalInfo {
        id: 263,
        codename: "XC_MGGA_X_SCAN",
        name: "SCAN exchange of Sun, Ruzsinszky, and Perdew",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Sun, A. Ruzsinszky, and J. P. Perdew,  Phys. Rev. Lett. 115, 036402 (2015)"],
        doi: &["10.1103/PhysRevLett.115.036402"],
    },
    FunctionalInfo {
        id: 264,
        codename: "XC_HYB_MGGA_X_SCAN0",
        name: "SCAN hybrid exchange (SCAN0)",
        family: Family::HybMgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["K. Hui and J.-D. Chai,  J. Chem. Phys. 144, 044114 (2016)"],
        doi: &["10.1063/1.4940734"],
    },
    FunctionalInfo {
        id: 265,
        codename: "XC_GGA_X_PBEFE",
        name: "PBE for formation energies",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. Sarmiento-Pérez, S. Botti, and M. A. L. Marques,  J. Chem. Theory Comput. 11, 3844–3850 (2015)"],
        doi: &["10.1021/acs.jctc.5b00529"],
    },
    FunctionalInfo {
        id: 266,
        codename: "XC_HYB_GGA_XC_B97_1P",
        name: "version of B97 by Cohen and Handy",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. J. Cohen and N. C. Handy,  Chem. Phys. Lett. 316, 160 (2000)"],
        doi: &["10.1016/S0009-2614(99)01273-7"],
    },
    FunctionalInfo {
        id: 267,
        codename: "XC_MGGA_C_SCAN",
        name: "SCAN correlation of Sun, Ruzsinszky, and Perdew",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Sun, A. Ruzsinszky, and J. P. Perdew,  Phys. Rev. Lett. 115, 036402 (2015)"],
        doi: &["10.1103/PhysRevLett.115.036402"],
    },
    FunctionalInfo {
        id: 268,
        codename: "XC_HYB_MGGA_X_MN15",
        name: "Minnesota MN15 hybrid exchange functional",
        family: Family::HybMgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["H. S. Yu, X. He, S. L. Li, and D. G. Truhlar,  Chem. Sci. 7, 5032–5051 (2016)"],
        doi: &["10.1039/C6SC00705H"],
    },
    FunctionalInfo {
        id: 269,
        codename: "XC_MGGA_C_MN15",
        name: "Minnesota MN15 correlation functional",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["H. S. Yu, X. He, S. L. Li, and D. G. Truhlar,  Chem. Sci. 7, 5032–5051 (2016)"],
        doi: &["10.1039/C6SC00705H"],
    },
    FunctionalInfo {
        id: 270,
        codename: "XC_GGA_X_CAP",
        name: "Correct Asymptotic Potential",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Carmona-Espíndola, J. L. Gázquez, A. Vela, and S. B. Trickey,  J. Chem. Phys. 142, 054105 (2015)"],
        doi: &["10.1063/1.4906606"],
    },
    FunctionalInfo {
        id: 271,
        codename: "XC_GGA_X_EB88",
        name: "Non-empirical (excogitated) B88 functional of Becke and Elliott",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Elliott and K. Burke,  Can. J. Chem. 87, 1485–1491 (2009)"],
        doi: &["10.1139/V09-095"],
    },
    FunctionalInfo {
        id: 272,
        codename: "XC_GGA_C_PBE_MOL",
        name: "Reparametrized PBE by del Campo, Gazquez, Trickey & Vela",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. M. del Campo, J. L. Gázquez, S. B. Trickey, and A. Vela,  J. Chem. Phys. 136, 104108 (2012)"],
        doi: &["10.1063/1.3691197"],
    },
    FunctionalInfo {
        id: 273,
        codename: "XC_HYB_GGA_XC_PBE_MOL0",
        name: "PBEmol0",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. M. del Campo, J. L. Gázquez, S. B. Trickey, and A. Vela,  J. Chem. Phys. 136, 104108 (2012)"],
        doi: &["10.1063/1.3691197"],
    },
    FunctionalInfo {
        id: 274,
        codename: "XC_HYB_GGA_XC_PBE_SOL0",
        name: "PBEsol0",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. M. del Campo, J. L. Gázquez, S. B. Trickey, and A. Vela,  J. Chem. Phys. 136, 104108 (2012)"],
        doi: &["10.1063/1.3691197"],
    },
    FunctionalInfo {
        id: 275,
        codename: "XC_HYB_GGA_XC_PBEB0",
        name: "PBEbeta0",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. M. del Campo, J. L. Gázquez, S. B. Trickey, and A. Vela,  J. Chem. Phys. 136, 104108 (2012)"],
        doi: &["10.1063/1.3691197"],
    },
    FunctionalInfo {
        id: 276,
        codename: "XC_HYB_GGA_XC_PBE_MOLB0",
        name: "PBEmolbeta0",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. M. del Campo, J. L. Gázquez, S. B. Trickey, and A. Vela,  J. Chem. Phys. 136, 104108 (2012)"],
        doi: &["10.1063/1.3691197"],
    },
    FunctionalInfo {
        id: 277,
        codename: "XC_GGA_K_ABSP3",
        name: "gamma-TFvW form by Acharya et al [$g = 1 - 1.513/N^{0.35}]$",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. K. Acharya, L. J. Bartolotti, S. B. Sears, and R. G. Parr,  Proc. Natl. Acad. Sci. U. S. A. 77, 6978 (1980)"],
        doi: &["10.1073/pnas.77.12.6978"],
    },
    FunctionalInfo {
        id: 278,
        codename: "XC_GGA_K_ABSP4",
        name: "gamma-TFvW form by Acharya et al [$g = l = 1/(1 + 1.332/N^{1/3})$]",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. K. Acharya, L. J. Bartolotti, S. B. Sears, and R. G. Parr,  Proc. Natl. Acad. Sci. U. S. A. 77, 6978 (1980)"],
        doi: &["10.1073/pnas.77.12.6978"],
    },
    FunctionalInfo {
        id: 279,
        codename: "XC_HYB_MGGA_X_BMK",
        name: "Boese-Martin for kinetics",
        family: Family::HybMgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Boese and J. M. L. Martin,  J. Chem. Phys. 121, 3405 (2004)"],
        doi: &["10.1063/1.1774975"],
    },
    FunctionalInfo {
        id: 280,
        codename: "XC_GGA_C_BMK",
        name: "Boese-Martin correlation for kinetics",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Boese and J. M. L. Martin,  J. Chem. Phys. 121, 3405 (2004)"],
        doi: &["10.1063/1.1774975"],
    },
    FunctionalInfo {
        id: 281,
        codename: "XC_GGA_C_TAU_HCTH",
        name: "correlation part of tau-hcth",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Boese and N. C. Handy,  J. Chem. Phys. 116, 9559 (2002)"],
        doi: &["10.1063/1.1476309"],
    },
    FunctionalInfo {
        id: 282,
        codename: "XC_HYB_MGGA_X_TAU_HCTH",
        name: "Hybrid version of tau-HCTH",
        family: Family::HybMgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Boese and N. C. Handy,  J. Chem. Phys. 116, 9559 (2002)"],
        doi: &["10.1063/1.1476309"],
    },
    FunctionalInfo {
        id: 283,
        codename: "XC_GGA_C_HYB_TAU_HCTH",
        name: "correlation part of hyb-tau-hcth",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Boese and N. C. Handy,  J. Chem. Phys. 116, 9559 (2002)"],
        doi: &["10.1063/1.1476309"],
    },
    FunctionalInfo {
        id: 284,
        codename: "XC_MGGA_X_B00",
        name: "Becke 2000",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Becke,  J. Chem. Phys. 112, 4020–4026 (2000)"],
        doi: &["10.1063/1.480951"],
    },
    FunctionalInfo {
        id: 285,
        codename: "XC_GGA_X_BEEFVDW",
        name: "BEEF-vdW exchange",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Wellendorff, K. T. Lundgaard, A. Møgelhøj, V. Petzold, D. D. Landis, J. K. Nørskov, T. Bligaard, and K. W. Jacobsen,  Phys. Rev. B 85, 235149 (2012)"],
        doi: &["10.1103/PhysRevB.85.235149"],
    },
    FunctionalInfo {
        id: 286,
        codename: "XC_GGA_XC_BEEFVDW",
        name: "BEEF-vdW exchange-correlation",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Wellendorff, K. T. Lundgaard, A. Møgelhøj, V. Petzold, D. D. Landis, J. K. Nørskov, T. Bligaard, and K. W. Jacobsen,  Phys. Rev. B 85, 235149 (2012)"],
        doi: &["10.1103/PhysRevB.85.235149"],
    },
    FunctionalInfo {
        id: 287,
        codename: "XC_LDA_C_CHACHIYO",
        name: "Chachiyo simple 2 parameter correlation",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. Chachiyo,  J. Chem. Phys. 145, 021101 (2016)"],
        doi: &["10.1063/1.4958669"],
    },
    FunctionalInfo {
        id: 288,
        codename: "XC_MGGA_XC_HLE17",
        name: "high local exchange 2017",
        family: Family::Mgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Verma and D. G. Truhlar,  J. Phys. Chem. C 121, 7144–7154 (2017)"],
        doi: &["10.1021/acs.jpcc.7b01066"],
    },
    FunctionalInfo {
        id: 289,
        codename: "XC_LDA_C_LP96",
        name: "Liu-Parr correlation",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Liu and R. G. Parr,  Phys. Rev. A 53, 2211–2219 (1996)", "S. Liu and R.G Parr,  J. Mol. Struct.: THEOCHEM 501–502, 29–34 (2000)"],
        doi: &["10.1103/PhysRevA.53.2211", "10.1016/S0166-1280(99)00410-8"],
    },
    FunctionalInfo {
        id: 290,
        codename: "XC_HYB_GGA_XC_PBE50",
        name: "PBE50",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. A. Bernard, Y. Shao, and A. I. Krylov,  J. Chem. Phys. 136, 204103 (2012)"],
        doi: &["10.1063/1.4714499"],
    },
    FunctionalInfo {
        id: 291,
        codename: "XC_GGA_X_PBETRANS",
        name: "Gradient-regulated connection-based correction for the PBE exchange",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["É. Brémond, I. Ciofini, and C. Adamo,  Mol. Phys. 114, 1059–1065 (2016)"],
        doi: &["10.1080/00268976.2015.1132788"],
    },
    FunctionalInfo {
        id: 292,
        codename: "XC_MGGA_C_SCAN_RVV10",
        name: "SCAN + rVV10 correlation",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["H. Peng, Z.-H. Yang, J. P. Perdew, and J. Sun,  Phys. Rev. X 6, 041005 (2016)"],
        doi: &["10.1103/PhysRevX.6.041005"],
    },
    FunctionalInfo {
        id: 293,
        codename: "XC_MGGA_X_REVM06_L",
        name: "Minnesota revM06-L exchange functional",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Wang, X. Jin, H. S. Yu, D. G. Truhlar, and X. He,  Proc. Natl. Acad. Sci. U. S. A. 114, 8487–8492 (2017)"],
        doi: &["10.1073/pnas.1705670114"],
    },
    FunctionalInfo {
        id: 294,
        codename: "XC_MGGA_C_REVM06_L",
        name: "Minnesota revM06-L correlation functional",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Wang, X. Jin, H. S. Yu, D. G. Truhlar, and X. He,  Proc. Natl. Acad. Sci. U. S. A. 114, 8487–8492 (2017)"],
        doi: &["10.1073/pnas.1705670114"],
    },
    FunctionalInfo {
        id: 295,
        codename: "XC_HYB_MGGA_X_M08_HX",
        name: "Minnesota M08-HX hybrid exchange functional",
        family: Family::HybMgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Zhao and D. G. Truhlar,  J. Chem. Theory Comput. 4, 1849 (2008)"],
        doi: &["10.1021/ct800246v"],
    },
    FunctionalInfo {
        id: 296,
        codename: "XC_HYB_MGGA_X_M08_SO",
        name: "Minnesota M08-SO hybrid exchange functional",
        family: Family::HybMgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Zhao and D. G. Truhlar,  J. Chem. Theory Comput. 4, 1849 (2008)"],
        doi: &["10.1021/ct800246v"],
    },
    FunctionalInfo {
        id: 297,
        codename: "XC_HYB_MGGA_X_M11",
        name: "Minnesota M11 hybrid exchange functional",
        family: Family::HybMgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. Peverati and D. G. Truhlar,  J. Phys. Chem. Lett. 2, 2810 (2011)"],
        doi: &["10.1021/jz201170d"],
    },
    FunctionalInfo {
        id: 298,
        codename: "XC_GGA_X_CHACHIYO",
        name: "Chachiyo exchange",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. Chachiyo and H. Chachiyo,  Molecules 25, 3485 (2020)"],
        doi: &["10.3390/molecules25153485"],
    },
    FunctionalInfo {
        id: 299,
        codename: "XC_MGGA_X_RTPSS",
        name: "TPSS for surface adsorption",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. J. Garza, A. T. Bell, and M. Head-Gordon,  J. Chem. Theory Comput. 14, 3083–3090 (2018)"],
        doi: &["10.1021/acs.jctc.8b00288"],
    },
    FunctionalInfo {
        id: 300,
        codename: "XC_MGGA_X_MS2B",
        name: "MS2beta exchange of Furness and Sun",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. W. Furness and J. Sun,  Phys. Rev. B 99, 041119 (2019)"],
        doi: &["10.1103/PhysRevB.99.041119"],
    },
    FunctionalInfo {
        id: 304,
        codename: "XC_HYB_MGGA_X_REVM11",
        name: "Revised Minnesota M11 hybrid exchange functional",
        family: Family::HybMgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Verma, Y. Wang, S. Ghosh, X. He, and D. G. Truhlar,  J. Phys. Chem. A 123, 2966–2990 (2019)"],
        doi: &["10.1021/acs.jpca.8b11499"],
    },
    FunctionalInfo {
        id: 305,
        codename: "XC_HYB_MGGA_X_REVM06",
        name: "Revised Minnesota M06 hybrid exchange functional",
        family: Family::HybMgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Wang, P. Verma, X. Jin, D. G. Truhlar, and X. He,  Proc. Natl. Acad. Sci. U. S. A. 115, 10257–10262 (2018)"],
        doi: &["10.1073/pnas.1810421115"],
    },
    FunctionalInfo {
        id: 306,
        codename: "XC_MGGA_C_REVM06",
        name: "Revised Minnesota M06 correlation functional",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Wang, P. Verma, X. Jin, D. G. Truhlar, and X. He,  Proc. Natl. Acad. Sci. U. S. A. 115, 10257–10262 (2018)"],
        doi: &["10.1073/pnas.1810421115"],
    },
    FunctionalInfo {
        id: 307,
        codename: "XC_LDA_C_CHACHIYO_MOD",
        name: "Chachiyo simple 2 parameter correlation with modified spin scaling",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. Chachiyo and H. Chachiyo,  Comput. Theor. Chem. 1172, 112669 (2020)", "T. Chachiyo,  J. Chem. Phys. 145, 021101 (2016)"],
        doi: &["10.1016/j.comptc.2019.112669", "10.1063/1.4958669"],
    },
    FunctionalInfo {
        id: 308,
        codename: "XC_LDA_C_KARASIEV_MOD",
        name: "Karasiev reparameterization of Chachiyo",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. Chachiyo and H. Chachiyo,  Comput. Theor. Chem. 1172, 112669 (2020)", "V. V. Karasiev,  J. Chem. Phys. 145, 157101 (2016)"],
        doi: &["10.1016/j.comptc.2019.112669", "10.1063/1.4964758"],
    },
    FunctionalInfo {
        id: 309,
        codename: "XC_GGA_C_CHACHIYO",
        name: "Chachiyo simple GGA correlation",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. Chachiyo and H. Chachiyo,  Comput. Theor. Chem. 1172, 112669 (2020)"],
        doi: &["10.1016/j.comptc.2019.112669"],
    },
    FunctionalInfo {
        id: 310,
        codename: "XC_HYB_MGGA_X_M06_SX",
        name: "Minnesota M06-SX short-range hybrid exchange functional",
        family: Family::HybMgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Wang, P. Verma, L. Zhang, Y. Li, Z. Liu, D. G. Truhlar, and X. He,  Proc. Natl. Acad. Sci. U. S. A. 117, 2294–2301 (2020)"],
        doi: &["10.1073/pnas.1913699117"],
    },
    FunctionalInfo {
        id: 311,
        codename: "XC_MGGA_C_M06_SX",
        name: "Minnesota M06-SX correlation functional",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Wang, P. Verma, L. Zhang, Y. Li, Z. Liu, D. G. Truhlar, and X. He,  Proc. Natl. Acad. Sci. U. S. A. 117, 2294–2301 (2020)"],
        doi: &["10.1073/pnas.1913699117"],
    },
    FunctionalInfo {
        id: 312,
        codename: "XC_GGA_X_REVSSB_D",
        name: "Revised Swart, Sola and Bickelhaupt dispersion",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. Swart, M. Solá, and F. M. Bickelhaupt,  J. Comput. Chem. 32, 1117–1127 (2011)"],
        doi: &["10.1002/jcc.21693"],
    },
    FunctionalInfo {
        id: 313,
        codename: "XC_GGA_C_CCDF",
        name: "ccDF: coupled-cluster motivated density functional",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. T. Margraf, C. Kunkel, and K. Reuter,  J. Chem. Phys. 150, 244116 (2019)"],
        doi: &["10.1063/1.5094788"],
    },
    FunctionalInfo {
        id: 314,
        codename: "XC_HYB_GGA_XC_HFLYP",
        name: "HF + LYP correlation",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["C. Lee, W. Yang, and R. G. Parr,  Phys. Rev. B 37, 785 (1988)", "B. Miehlich, A. Savin, H. Stoll, and H. Preuss,  Chem. Phys. Lett. 157, 200 (1989)"],
        doi: &["10.1103/PhysRevB.37.785", "10.1016/0009-2614(89)87234-3"],
    },
    FunctionalInfo {
        id: 315,
        codename: "XC_HYB_GGA_XC_B3P86_NWCHEM",
        name: "B3P86, NWChem version",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Defined through NWChem implementation."],
        doi: &[],
    },
    FunctionalInfo {
        id: 316,
        codename: "XC_GGA_X_PW91_MOD",
        name: "PW91, alternate version with more digits",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. P. Perdew. In P. Ziesche and H. Eschrig, editors, Proceedings of the 75. WE-Heraeus-Seminar and 21st Annual International Symposium on Electronic Structure of Solids, 11. Berlin, 1991. Akademie Verlag.", "J. P. Perdew, J. A. Chevary, S. H. Vosko, K. A. Jackson, M. R. Pederson, D. J. Singh, and C. Fiolhais,  Phys. Rev. B 46, 6671 (1992)", "J. P. Perdew, J. A. Chevary, S. H. Vosko, K. A. Jackson, M. R. Pederson, D. J. Singh, and C. Fiolhais,  Phys. Rev. B 48, 4978 (1993)"],
        doi: &["10.1103/PhysRevB.46.6671", "10.1103/PhysRevB.48.4978.2"],
    },
    FunctionalInfo {
        id: 317,
        codename: "XC_LDA_C_W20",
        name: "Xie, Wu, and Zhao interpolation ansatz without fitting parameters",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Q.-X. Xie, J. Wu, and Y. Zhao,  Phys. Rev. B 103, 045130 (2021)"],
        doi: &["10.1103/PhysRevB.103.045130"],
    },
    FunctionalInfo {
        id: 318,
        codename: "XC_LDA_XC_CORRKSDT",
        name: "Corrected KSDT by Karasiev, Dufty and Trickey",
        family: Family::Lda,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["V. V. Karasiev, J. W. Dufty, and S. B. Trickey,  Phys. Rev. Lett. 120, 076401 (2018)", "V. V. Karasiev, T. Sjostrom, J. Dufty, and S. B. Trickey,  Phys. Rev. Lett. 112, 076403 (2014)", "Karasiev has stated that the functional would need reparameterisation for spin-polarized functionals, so it should in principle be only used for spin-unpolarized calculations; see discussion in https://gitlab.com/libxc/libxc/-/merge_requests/465."],
        doi: &["10.1103/PhysRevLett.120.076401", "10.1103/PhysRevLett.112.076403"],
    },
    FunctionalInfo {
        id: 319,
        codename: "XC_MGGA_X_FT98",
        name: "Filatov and Thiel 1998 meta-GGA exchange",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. Filatov and W. Thiel,  Phys. Rev. A 57, 189–199 (1998)"],
        doi: &["10.1103/PhysRevA.57.189"],
    },
    FunctionalInfo {
        id: 320,
        codename: "XC_GGA_X_PBE_MOD",
        name: "Perdew, Burke & Ernzerhof with less precise value for beta",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. P. Perdew, K. Burke, and M. Ernzerhof,  Phys. Rev. Lett. 77, 3865 (1996)", "J. P. Perdew, K. Burke, and M. Ernzerhof,  Phys. Rev. Lett. 78, 1396 (1997)"],
        doi: &["10.1103/PhysRevLett.77.3865", "10.1103/PhysRevLett.78.1396"],
    },
    FunctionalInfo {
        id: 321,
        codename: "XC_GGA_X_PBE_GAUSSIAN",
        name: "Perdew, Burke & Ernzerhof with parameter values used in Gaussian",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. P. Perdew, K. Burke, and M. Ernzerhof,  Phys. Rev. Lett. 77, 3865 (1996)", "J. P. Perdew, K. Burke, and M. Ernzerhof,  Phys. Rev. Lett. 78, 1396 (1997)", "Defined through Gaussian implementation."],
        doi: &["10.1103/PhysRevLett.77.3865", "10.1103/PhysRevLett.78.1396"],
    },
    FunctionalInfo {
        id: 322,
        codename: "XC_GGA_C_PBE_GAUSSIAN",
        name: "Perdew, Burke & Ernzerhof with parameters from Gaussian",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. P. Perdew, K. Burke, and M. Ernzerhof,  Phys. Rev. Lett. 77, 3865 (1996)", "J. P. Perdew, K. Burke, and M. Ernzerhof,  Phys. Rev. Lett. 78, 1396 (1997)", "Defined through Gaussian implementation."],
        doi: &["10.1103/PhysRevLett.77.3865", "10.1103/PhysRevLett.78.1396"],
    },
    FunctionalInfo {
        id: 323,
        codename: "XC_MGGA_C_TPSS_GAUSSIAN",
        name: "Tao, Perdew, Staroverov & Scuseria with parameters from Gaussian",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Tao, J. P. Perdew, V. N. Staroverov, and G. E. Scuseria,  Phys. Rev. Lett. 91, 146401 (2003)", "J. P. Perdew, J. Tao, V. N. Staroverov, and G. E. Scuseria,  J. Chem. Phys. 120, 6898 (2004)", "Defined through Gaussian implementation."],
        doi: &["10.1103/PhysRevLett.91.146401", "10.1063/1.1665298"],
    },
    FunctionalInfo {
        id: 324,
        codename: "XC_GGA_X_NCAPR",
        name: "Nearly correct asymptotic potential revised",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Carmona-Espíndola, A. Flores, J. L. Gázquez, A. Vela, and S. B. Trickey,  J. Chem. Phys. 157, 114109 (2022)"],
        doi: &["10.1063/5.0096678"],
    },
    FunctionalInfo {
        id: 325,
        codename: "XC_HYB_GGA_XC_RELPBE0",
        name: "relPBE0 a.k.a. relPBE: PBE0 refitted for actinide compounds",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. Mitrofanov, N. Andreadi, V. Korolev, and S. Kalmykov,  J. Chem. Phys. 155, 161103 (2021)"],
        doi: &["10.1063/5.0067631"],
    },
    FunctionalInfo {
        id: 326,
        codename: "XC_MGGA_X_EEL",
        name: "Exact exchange-like exchange of Aschebrock et al",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. Aschebrock, T. Lebeda, M. Brütting, R. Richter, I. Schelter, and S. Kümmel,  J. Chem. Phys. 159, 234107 (2023)"],
        doi: &["10.1063/5.0173776"],
    },
    FunctionalInfo {
        id: 327,
        codename: "XC_GGA_XC_B97_3C",
        name: "Becke 97-3c by Grimme et. al.",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. G. Brandenburg, C. Bannwarth, A. Hansen, and S. Grimme,  J. Chem. Phys. 148, 064104 (2018)"],
        doi: &["10.1063/1.5012601"],
    },
    FunctionalInfo {
        id: 328,
        codename: "XC_LDA_C_EPC17",
        name: "epc17(-1): electron-proton correlation 2017",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Yang, K. R. Brorsen, T. Culpitt, M. V. Pak, and S. Hammes-Schiffer,  J. Chem. Phys. 147, 114113 (2017)", "This is an electron-proton correlation functional, implemented in Libxc using a trick: feeding in the total electronic density as 'spin-up' and the protonic density as 'spin-down', all the necessary derivatives required for implementing the nuclear-electronic orbital method are generated and are accessible using the standard techniques. This functional should not be used for electrons, only."],
        doi: &["10.1063/1.4996038"],
    },
    FunctionalInfo {
        id: 329,
        codename: "XC_LDA_C_EPC17_2",
        name: "epc17-2: electron-proton correlation 2017 for proton affinities",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["K. R. Brorsen, Y. Yang, and S. Hammes-Schiffer,  J. Phys. Chem. Lett. 8, 3488–3493 (2017)", "This is an electron-proton correlation functional, implemented in Libxc using a trick: feeding in the total electronic density as 'spin-up' and the protonic density as 'spin-down', all the necessary derivatives required for implementing the nuclear-electronic orbital method are generated and are accessible using the standard techniques. This functional should not be used for electrons, only."],
        doi: &["10.1021/acs.jpclett.7b01442"],
    },
    FunctionalInfo {
        id: 330,
        codename: "XC_LDA_C_EPC18_1",
        name: "epc18-1: electron-proton correlation 2018",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["K. R. Brorsen, P. E. Schneider, and S. Hammes-Schiffer,  J. Chem. Phys. 149, 044110 (2018)", "This is an electron-proton correlation functional, implemented in Libxc using a trick: feeding in the total electronic density as 'spin-up' and the protonic density as 'spin-down', all the necessary derivatives required for implementing the nuclear-electronic orbital method are generated and are accessible using the standard techniques. This functional should not be used for electrons, only."],
        doi: &["10.1063/1.5037945"],
    },
    FunctionalInfo {
        id: 331,
        codename: "XC_LDA_C_EPC18_2",
        name: "epc18-2: electron-proton correlation 2018 for proton affinities",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["K. R. Brorsen, P. E. Schneider, and S. Hammes-Schiffer,  J. Chem. Phys. 149, 044110 (2018)", "This is an electron-proton correlation functional, implemented in Libxc using a trick: feeding in the total electronic density as 'spin-up' and the protonic density as 'spin-down', all the necessary derivatives required for implementing the nuclear-electronic orbital method are generated and are accessible using the standard techniques. This functional should not be used for electrons, only."],
        doi: &["10.1063/1.5037945"],
    },
    FunctionalInfo {
        id: 332,
        codename: "XC_GGA_XC_DLB97",
        name: "dispersionless-optimized B97",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. U. Rehman and K. Szalewicz,  J. Chem. Theory Comput. 21, 1098–1118 (2025)"],
        doi: &["10.1021/acs.jctc.4c00941"],
    },
    FunctionalInfo {
        id: 333,
        codename: "XC_MGGA_X_MSCAN",
        name: "Modified SCAN (mSCAN) exchange of Desmarais, Erba, Vignale, and Pittalis",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. K. Desmarais, A. Erba, G. Vignale, and S. Pittalis,  Phys. Rev. Lett. 134, 106402 (2025)"],
        doi: &["10.1103/PhysRevLett.134.106402"],
    },
    FunctionalInfo {
        id: 334,
        codename: "XC_MGGA_C_MSCAN",
        name: "Modified SCAN (mSCAN) correlation of Desmarais, Erba, Vignale, and Pittalis",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. K. Desmarais, A. Erba, G. Vignale, and S. Pittalis,  Phys. Rev. Lett. 134, 106402 (2025)"],
        doi: &["10.1103/PhysRevLett.134.106402"],
    },
    FunctionalInfo {
        id: 335,
        codename: "XC_GGA_X_T_PBE1",
        name: "PBE reparametrization (version 1) for band gaps",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Borlido, J. Schmidt, A. W. Huran, F. Tran, M. A. L. Marques, and S. Botti,  npj Comput. Mater. 6, 96 (2020)"],
        doi: &["10.1038/s41524-020-00360-0"],
    },
    FunctionalInfo {
        id: 336,
        codename: "XC_GGA_X_T_PBE2",
        name: "PBE reparametrization (version 2) for band gaps",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Borlido, J. Schmidt, A. W. Huran, F. Tran, M. A. L. Marques, and S. Botti,  npj Comput. Mater. 6, 96 (2020)"],
        doi: &["10.1038/s41524-020-00360-0"],
    },
    FunctionalInfo {
        id: 337,
        codename: "XC_LDA_X_T_SLOC",
        name: "SLOC reparametrization for band gaps",
        family: Family::Lda,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Borlido, J. Schmidt, A. W. Huran, F. Tran, M. A. L. Marques, and S. Botti,  npj Comput. Mater. 6, 96 (2020)"],
        doi: &["10.1038/s41524-020-00360-0"],
    },
    FunctionalInfo {
        id: 338,
        codename: "XC_GGA_X_BKL1",
        name: "Exchange part of type-I band gap functional by Bhattacharjee, Koshi and Lee",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Bhattacharjee, N. A. Koshi, and S.-C. Lee,  Phys. Chem. Chem. Phys. 26, 26443–26452 (2024)"],
        doi: &["10.1039/D4CP03260H"],
    },
    FunctionalInfo {
        id: 339,
        codename: "XC_GGA_X_BKL2",
        name: "Exchange part of type-II band gap functional by Bhattacharjee, Koshi and Lee",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Bhattacharjee, N. A. Koshi, and S.-C. Lee,  Phys. Chem. Chem. Phys. 26, 26443–26452 (2024)"],
        doi: &["10.1039/D4CP03260H"],
    },
    FunctionalInfo {
        id: 340,
        codename: "XC_HYB_MGGA_X_CF22D",
        name: "Minnesota CF22D hybrid exchange functional",
        family: Family::HybMgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Liu, C. Zhang, Z. Liu, D. G. Truhlar, Y. Wang, and X. He,  Nat. Comput. Sci. 3, 48–58 (2022)"],
        doi: &["10.1038/s43588-022-00371-5"],
    },
    FunctionalInfo {
        id: 341,
        codename: "XC_MGGA_C_CF22D",
        name: "Minnesota CF22D correlation functional",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Liu, C. Zhang, Z. Liu, D. G. Truhlar, Y. Wang, and X. He,  Nat. Comput. Sci. 3, 48–58 (2022)"],
        doi: &["10.1038/s43588-022-00371-5"],
    },
    FunctionalInfo {
        id: 342,
        codename: "XC_MGGA_X_LAK",
        name: "Lebeda-Aschebrock-Kummel meta-GGA exchange",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. Lebeda, T. Aschebrock, and S. Kümmel,  Phys. Rev. Lett. 133, 136402 (2024)"],
        doi: &["10.1103/PhysRevLett.133.136402"],
    },
    FunctionalInfo {
        id: 343,
        codename: "XC_GGA_C_BKL1",
        name: "Correlation part of type-I band gap functional by Bhattacharjee, Koshi and Lee",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Bhattacharjee, N. A. Koshi, and S.-C. Lee,  Phys. Chem. Chem. Phys. 26, 26443–26452 (2024)"],
        doi: &["10.1039/D4CP03260H"],
    },
    FunctionalInfo {
        id: 344,
        codename: "XC_GGA_C_BKL2",
        name: "Correlation part of type-II band gap functional by Bhattacharjee, Koshi and Lee",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Bhattacharjee, N. A. Koshi, and S.-C. Lee,  Phys. Chem. Chem. Phys. 26, 26443–26452 (2024)"],
        doi: &["10.1039/D4CP03260H"],
    },
    FunctionalInfo {
        id: 345,
        codename: "XC_MGGA_C_LAK",
        name: "Lebeda-Aschebrock-Kummel meta-GGA correlation",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. Lebeda, T. Aschebrock, and S. Kümmel,  Phys. Rev. Lett. 133, 136402 (2024)"],
        doi: &["10.1103/PhysRevLett.133.136402"],
    },
    FunctionalInfo {
        id: 346,
        codename: "XC_GGA_X_DF3_OPT1",
        name: "Becke 88 reoptimized by Chakraborty et al for use with vdW functional",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["D. Chakraborty, K. Berland, and T. Thonhauser,  J. Chem. Theory Comput. 16, 5893-5911 (2020)"],
        doi: &["10.1021/acs.jctc.0c00471"],
    },
    FunctionalInfo {
        id: 347,
        codename: "XC_GGA_X_DF3_OPT2",
        name: "Becke 86 reoptimized by Chakraborty et al for use with vdW functional",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["D. Chakraborty, K. Berland, and T. Thonhauser,  J. Chem. Theory Comput. 16, 5893-5911 (2020)"],
        doi: &["10.1021/acs.jctc.0c00471"],
    },
    FunctionalInfo {
        id: 348,
        codename: "XC_MGGA_XC_T_HLE17",
        name: "HLE17 reparametrization for band gaps",
        family: Family::Mgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Borlido, J. Schmidt, A. W. Huran, F. Tran, M. A. L. Marques, and S. Botti,  npj Comput. Mater. 6, 96 (2020)"],
        doi: &["10.1038/s41524-020-00360-0"],
    },
    FunctionalInfo {
        id: 349,
        codename: "XC_LDA_C_BJ89",
        name: "Barbiellini & Jarlborg 89",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["B. Barbiellini and T. Jarlborg,  J. Phys.: Condens. Matter 1, 8865 (1989)"],
        doi: &["10.1088/0953-8984/1/45/012"],
    },
    FunctionalInfo {
        id: 350,
        codename: "XC_GGA_X_LLP",
        name: "Lee, Lee & Parr reparametrization of B88",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["H. Lee, C. Lee, and R. G. Parr,  Phys. Rev. A 44, 768 (1991)"],
        doi: &["10.1103/PhysRevA.44.768"],
    },
    FunctionalInfo {
        id: 351,
        codename: "XC_LDA_C_LP96_B",
        name: "Liu-Parr correlation with 4 parameters",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Liu and R. G. Parr,  Phys. Rev. A 53, 2211–2219 (1996)", "S. Liu and R.G Parr,  J. Mol. Struct.: THEOCHEM 501–502, 29–34 (2000)"],
        doi: &["10.1103/PhysRevA.53.2211", "10.1016/S0166-1280(99)00410-8"],
    },
    FunctionalInfo {
        id: 352,
        codename: "XC_LDA_K_LP96_B",
        name: "Liu-Parr kinetic with 4 parameters",
        family: Family::Lda,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Liu and R. G. Parr,  Phys. Rev. A 53, 2211–2219 (1996)", "S. Liu and R.G Parr,  J. Mol. Struct.: THEOCHEM 501–502, 29–34 (2000)"],
        doi: &["10.1103/PhysRevA.53.2211", "10.1016/S0166-1280(99)00410-8"],
    },
    FunctionalInfo {
        id: 353,
        codename: "XC_LDA_C_RPAF",
        name: "Random Phase Approximation based Functional (RPAF)",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. Benites, A. Rosado, and E. Manousakis,  Phys. Rev. B 110, 195151 (2024)"],
        doi: &["10.1103/PhysRevB.110.195151"],
    },
    FunctionalInfo {
        id: 385,
        codename: "XC_HYB_GGA_XC_CQTP25",
        name: "CAM-B3LYP retuned for core electron ionization energies",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. A. Mendes, N. J. King, A. Brown, R. J. Bartlett, and M. Klobukowski,  J. Chem. Phys. 163, 184107 (2025)"],
        doi: &["10.1063/5.0294785"],
    },
    FunctionalInfo {
        id: 387,
        codename: "XC_MGGA_C_CC",
        name: "Self-interaction corrected correlation functional by Schmidt et al",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. Schmidt, E. Kraisler, A. Makmal, L. Kronik, and S. Kümmel,  J. Chem. Phys. 140, 18A510 (2014)"],
        doi: &["10.1063/1.4865942"],
    },
    FunctionalInfo {
        id: 388,
        codename: "XC_MGGA_C_CCALDA",
        name: "Iso-orbital corrected LDA correlation by Lebeda et al",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. Lebeda, T. Aschebrock, and S. Kümmel,  Phys. Rev. Res. 4, 023061 (2022)"],
        doi: &["10.1103/PhysRevResearch.4.023061"],
    },
    FunctionalInfo {
        id: 389,
        codename: "XC_HYB_MGGA_XC_BR3P86",
        name: "BR3P86 hybrid meta-GGA from Neumann and Handy",
        family: Family::HybMgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. Neumann and N. C. Handy,  Chem. Phys. Lett. 246, 381–386 (1995)"],
        doi: &["10.1016/0009-2614(95)01143-2"],
    },
    FunctionalInfo {
        id: 390,
        codename: "XC_HYB_GGA_XC_CASE21",
        name: "CASE21: Constrained And Smoothed semi-Empirical 2021 functional",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Z. M. Sparrow, B. G. Ernst, T. K. Quady, and R. A. DiStasio,  J. Phys. Chem. Lett. 13, 6896–6904 (2022)"],
        doi: &["10.1021/acs.jpclett.2c00643"],
    },
    FunctionalInfo {
        id: 391,
        codename: "XC_MGGA_C_RREGTM",
        name: "Revised regTM correlation by Jana et al",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Jana, S. K. Behera, S. Śmiga, L. A. Constantin, and P. Samal,  J. Chem. Phys. 155, 024103 (2021)"],
        doi: &["10.1063/5.0051331"],
    },
    FunctionalInfo {
        id: 392,
        codename: "XC_HYB_GGA_XC_PBE_2X",
        name: "PBE-2X: PBE0 with 56% exact exchange",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["D. N. Tahchieva, D. Bakowies, R. Ramakrishnan, and O. A. von Lilienfeld,  J. Chem. Theory Comput. 14, 4806–4817 (2018)"],
        doi: &["10.1021/acs.jctc.8b00174"],
    },
    FunctionalInfo {
        id: 393,
        codename: "XC_HYB_GGA_XC_PBE38",
        name: "PBE38: PBE0 with 3/8 = 37.5% exact exchange",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Grimme, J. Antony, S. Ehrlich, and H. Krieg,  J. Chem. Phys. 132, 154104 (2010)"],
        doi: &["10.1063/1.3382344"],
    },
    FunctionalInfo {
        id: 394,
        codename: "XC_HYB_GGA_XC_B3LYP3",
        name: "B3LYP with VWN functional 3 instead of RPA",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. J. Stephens, F. J. Devlin, C. F. Chabalowski, and M. J. Frisch,  J. Phys. Chem. 98, 11623 (1994)"],
        doi: &["10.1021/j100096a001"],
    },
    FunctionalInfo {
        id: 395,
        codename: "XC_HYB_GGA_XC_CAM_O3LYP",
        name: "CAM-O3LYP",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. P. Bircher and U. Rothlisberger,  J. Chem. Theory Comput. 14, 3184–3195 (2018)"],
        doi: &["10.1021/acs.jctc.8b00069"],
    },
    FunctionalInfo {
        id: 396,
        codename: "XC_HYB_MGGA_XC_TPSS0",
        name: "TPSS0 with 25% exact exchange",
        family: Family::HybMgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Grimme,  J. Phys. Chem. A 109, 3067–3077 (2005)"],
        doi: &["10.1021/jp050036j"],
    },
    FunctionalInfo {
        id: 397,
        codename: "XC_MGGA_C_B94",
        name: "Becke 1994 meta-GGA correlation",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Becke,  Int. J. Quantum Chem. 52, 625–632 (1994)"],
        doi: &["10.1002/qua.560520855"],
    },
    FunctionalInfo {
        id: 398,
        codename: "XC_HYB_MGGA_XC_B94_HYB",
        name: "Becke 1994 hybrid meta-GGA",
        family: Family::HybMgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Becke,  Int. J. Quantum Chem. 52, 625–632 (1994)"],
        doi: &["10.1002/qua.560520855"],
    },
    FunctionalInfo {
        id: 399,
        codename: "XC_HYB_GGA_XC_WB97X_D3",
        name: "wB97X-D3 range-separated functional",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y.-S. Lin, G.-D. Li, S.-P. Mao, and J.-D. Chai,  J. Chem. Theory Comput. 9, 263–272 (2013)"],
        doi: &["10.1021/ct300715s"],
    },
    FunctionalInfo {
        id: 400,
        codename: "XC_HYB_GGA_XC_LC_BLYP",
        name: "LC version of BLYP",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Tawada, T. Tsuneda, S. Yanagisawa, T. Yanai, and K. Hirao,  J. Chem. Phys. 120, 8425–8433 (2004)"],
        doi: &["10.1063/1.1688752"],
    },
    FunctionalInfo {
        id: 401,
        codename: "XC_HYB_GGA_XC_B3PW91",
        name: "The original (ACM, B3PW91) hybrid of Becke",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Becke,  J. Chem. Phys. 98, 5648 (1993)"],
        doi: &["10.1063/1.464913"],
    },
    FunctionalInfo {
        id: 402,
        codename: "XC_HYB_GGA_XC_B3LYP",
        name: "B3LYP",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. J. Stephens, F. J. Devlin, C. F. Chabalowski, and M. J. Frisch,  J. Phys. Chem. 98, 11623 (1994)"],
        doi: &["10.1021/j100096a001"],
    },
    FunctionalInfo {
        id: 403,
        codename: "XC_HYB_GGA_XC_B3P86",
        name: "B3P86",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Defined through Gaussian implementation."],
        doi: &[],
    },
    FunctionalInfo {
        id: 404,
        codename: "XC_HYB_GGA_XC_O3LYP",
        name: "O3LYP",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["W.-M. Hoe, A. J. Cohen, and N. C. Handy,  Chem. Phys. Lett. 341, 319–328 (2001)", "A. J. Cohen and N. C. Handy,  Mol. Phys. 99, 607 (2001)"],
        doi: &["10.1016/S0009-2614(01)00581-4", "10.1080/00268970010023435"],
    },
    FunctionalInfo {
        id: 405,
        codename: "XC_HYB_GGA_XC_MPW1K",
        name: "mPW1K",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["B. J. Lynch, P. L. Fast, M. Harris, and D. G. Truhlar,  J. Phys. Chem. A 104, 4811 (2000)"],
        doi: &["10.1021/jp000497z"],
    },
    FunctionalInfo {
        id: 406,
        codename: "XC_HYB_GGA_XC_PBEH",
        name: "PBEH (PBE0)",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["C. Adamo and V. Barone,  J. Chem. Phys. 110, 6158 (1999)", "M. Ernzerhof and G. E. Scuseria,  J. Chem. Phys. 110, 5029 (1999)"],
        doi: &["10.1063/1.478522", "10.1063/1.478401"],
    },
    FunctionalInfo {
        id: 407,
        codename: "XC_HYB_GGA_XC_B97",
        name: "Becke 97",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Becke,  J. Chem. Phys. 107, 8554 (1997)"],
        doi: &["10.1063/1.475007"],
    },
    FunctionalInfo {
        id: 408,
        codename: "XC_HYB_GGA_XC_B97_1",
        name: "Becke 97-1",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["F. A. Hamprecht, A. J. Cohen, D. J. Tozer, and N. C. Handy,  J. Chem. Phys. 109, 6264 (1998)"],
        doi: &["10.1063/1.477267"],
    },
    FunctionalInfo {
        id: 409,
        codename: "XC_HYB_GGA_XC_APF",
        name: "APF hybrid functional",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. Austin, G. A. Petersson, M. J. Frisch, F. J. Dobek, G. Scalmani, and K. Throssell,  J. Chem. Theory Comput. 8, 4989–5007 (2012)"],
        doi: &["10.1021/ct300778e"],
    },
    FunctionalInfo {
        id: 410,
        codename: "XC_HYB_GGA_XC_B97_2",
        name: "Becke 97-2",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. J. Wilson, T. J. Bradley, and D. J. Tozer,  J. Chem. Phys. 115, 9233 (2001)"],
        doi: &["10.1063/1.1412605"],
    },
    FunctionalInfo {
        id: 411,
        codename: "XC_HYB_GGA_XC_X3LYP",
        name: "X3LYP",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["X. Xu and W. A. Goddard,  Proc. Natl. Acad. Sci. U. S. A. 101, 2673 (2004)"],
        doi: &["10.1073/pnas.0308730100"],
    },
    FunctionalInfo {
        id: 412,
        codename: "XC_HYB_GGA_XC_B1WC",
        name: "B1WC",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["D. I. Bilc, R. Orlando, R. Shaltaf, G.-M. Rignanese, J. Íñiguez, and Ph. Ghosez,  Phys. Rev. B 77, 165107 (2008)"],
        doi: &["10.1103/PhysRevB.77.165107"],
    },
    FunctionalInfo {
        id: 413,
        codename: "XC_HYB_GGA_XC_B97_K",
        name: "Boese-Martin for Kinetics",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Boese and J. M. L. Martin,  J. Chem. Phys. 121, 3405 (2004)"],
        doi: &["10.1063/1.1774975"],
    },
    FunctionalInfo {
        id: 414,
        codename: "XC_HYB_GGA_XC_B97_3",
        name: "Becke 97-3",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. W. Keal and D. J. Tozer,  J. Chem. Phys. 123, 121103 (2005)"],
        doi: &["10.1063/1.2061227"],
    },
    FunctionalInfo {
        id: 415,
        codename: "XC_HYB_GGA_XC_MPW3PW",
        name: "MPW3PW of Adamo & Barone",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["C. Adamo and V. Barone,  J. Chem. Phys. 108, 664 (1998)"],
        doi: &["10.1063/1.475428"],
    },
    FunctionalInfo {
        id: 416,
        codename: "XC_HYB_GGA_XC_B1LYP",
        name: "B1LYP",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["C. Adamo and V. Barone,  Chem. Phys. Lett. 274, 242 (1997)"],
        doi: &["10.1016/S0009-2614(97)00651-9"],
    },
    FunctionalInfo {
        id: 417,
        codename: "XC_HYB_GGA_XC_B1PW91",
        name: "B1PW91",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["C. Adamo and V. Barone,  Chem. Phys. Lett. 274, 242 (1997)"],
        doi: &["10.1016/S0009-2614(97)00651-9"],
    },
    FunctionalInfo {
        id: 418,
        codename: "XC_HYB_GGA_XC_MPW1PW",
        name: "mPW1PW",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["C. Adamo and V. Barone,  J. Chem. Phys. 108, 664 (1998)"],
        doi: &["10.1063/1.475428"],
    },
    FunctionalInfo {
        id: 419,
        codename: "XC_HYB_GGA_XC_MPW3LYP",
        name: "MPW3LYP",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Zhao and D. G. Truhlar,  J. Phys. Chem. A 108, 6908 (2004)"],
        doi: &["10.1021/jp048147q"],
    },
    FunctionalInfo {
        id: 420,
        codename: "XC_HYB_GGA_XC_SB98_1A",
        name: "SB98 (1a)",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["H. L. Schmider and A. D. Becke,  J. Chem. Phys. 108, 9624 (1998)"],
        doi: &["10.1063/1.476438"],
    },
    FunctionalInfo {
        id: 421,
        codename: "XC_HYB_GGA_XC_SB98_1B",
        name: "SB98 (1b)",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["H. L. Schmider and A. D. Becke,  J. Chem. Phys. 108, 9624 (1998)"],
        doi: &["10.1063/1.476438"],
    },
    FunctionalInfo {
        id: 422,
        codename: "XC_HYB_GGA_XC_SB98_1C",
        name: "SB98 (1c)",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["H. L. Schmider and A. D. Becke,  J. Chem. Phys. 108, 9624 (1998)"],
        doi: &["10.1063/1.476438"],
    },
    FunctionalInfo {
        id: 423,
        codename: "XC_HYB_GGA_XC_SB98_2A",
        name: "SB98 (2a)",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["H. L. Schmider and A. D. Becke,  J. Chem. Phys. 108, 9624 (1998)"],
        doi: &["10.1063/1.476438"],
    },
    FunctionalInfo {
        id: 424,
        codename: "XC_HYB_GGA_XC_SB98_2B",
        name: "SB98 (2b)",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["H. L. Schmider and A. D. Becke,  J. Chem. Phys. 108, 9624 (1998)"],
        doi: &["10.1063/1.476438"],
    },
    FunctionalInfo {
        id: 425,
        codename: "XC_HYB_GGA_XC_SB98_2C",
        name: "SB98 (2c)",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["H. L. Schmider and A. D. Becke,  J. Chem. Phys. 108, 9624 (1998)"],
        doi: &["10.1063/1.476438"],
    },
    FunctionalInfo {
        id: 426,
        codename: "XC_HYB_GGA_X_SOGGA11_X",
        name: "Hybrid based on SOGGA11 form",
        family: Family::HybGga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. Peverati and D. G. Truhlar,  J. Chem. Phys. 135, 191102 (2011)"],
        doi: &["10.1063/1.3663871"],
    },
    FunctionalInfo {
        id: 427,
        codename: "XC_HYB_GGA_XC_HSE03",
        name: "HSE03",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Heyd, G. E. Scuseria, and M. Ernzerhof,  J. Chem. Phys. 118, 8207 (2003)", "J. Heyd, G. E. Scuseria, and M. Ernzerhof,  J. Chem. Phys. 124, 219906 (2006)"],
        doi: &["10.1063/1.1564060", "10.1063/1.2204597"],
    },
    FunctionalInfo {
        id: 428,
        codename: "XC_HYB_GGA_XC_HSE06",
        name: "HSE06",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Heyd, G. E. Scuseria, and M. Ernzerhof,  J. Chem. Phys. 118, 8207 (2003)", "J. Heyd, G. E. Scuseria, and M. Ernzerhof,  J. Chem. Phys. 124, 219906 (2006)", "A. V. Krukau, O. A. Vydrov, A. F. Izmaylov, and G. E. Scuseria,  J. Chem. Phys. 125, 224106 (2006)"],
        doi: &["10.1063/1.1564060", "10.1063/1.2204597", "10.1063/1.2404663"],
    },
    FunctionalInfo {
        id: 429,
        codename: "XC_HYB_GGA_XC_HJS_PBE",
        name: "HJS hybrid screened exchange PBE version",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. M. Henderson, B. G. Janesko, and G. E. Scuseria,  J. Chem. Phys. 128, 194105 (2008)"],
        doi: &["10.1063/1.2921797"],
    },
    FunctionalInfo {
        id: 430,
        codename: "XC_HYB_GGA_XC_HJS_PBE_SOL",
        name: "HJS hybrid screened exchange PBE_SOL version",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. M. Henderson, B. G. Janesko, and G. E. Scuseria,  J. Chem. Phys. 128, 194105 (2008)"],
        doi: &["10.1063/1.2921797"],
    },
    FunctionalInfo {
        id: 431,
        codename: "XC_HYB_GGA_XC_HJS_B88",
        name: "HJS hybrid screened exchange B88 version",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. M. Henderson, B. G. Janesko, and G. E. Scuseria,  J. Chem. Phys. 128, 194105 (2008)"],
        doi: &["10.1063/1.2921797"],
    },
    FunctionalInfo {
        id: 432,
        codename: "XC_HYB_GGA_XC_HJS_B97X",
        name: "HJS hybrid screened exchange B97x version",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. M. Henderson, B. G. Janesko, and G. E. Scuseria,  J. Chem. Phys. 128, 194105 (2008)"],
        doi: &["10.1063/1.2921797"],
    },
    FunctionalInfo {
        id: 433,
        codename: "XC_HYB_GGA_XC_CAM_B3LYP",
        name: "CAM version of B3LYP",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. Yanai, D. P. Tew, and N. C. Handy,  Chem. Phys. Lett. 393, 51 (2004)"],
        doi: &["10.1016/j.cplett.2004.06.011"],
    },
    FunctionalInfo {
        id: 434,
        codename: "XC_HYB_GGA_XC_TUNED_CAM_B3LYP",
        name: "CAM version of B3LYP, tuned for excitations and properties",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["K. Okuno, Y. Shigeta, R. Kishi, H. Miyasaka, and M. Nakano,  J. Photochem. Photobiol, A 235, 29 (2012)"],
        doi: &["10.1016/j.jphotochem.2012.03.003"],
    },
    FunctionalInfo {
        id: 435,
        codename: "XC_HYB_GGA_XC_BHANDH",
        name: "BHandH: 50% LDA exchange and 50% HF exchange with 100% LYP correlation",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Becke,  J. Chem. Phys. 98, 1372 (1993)", "Defined through Gaussian implementation."],
        doi: &["10.1063/1.464304"],
    },
    FunctionalInfo {
        id: 436,
        codename: "XC_HYB_GGA_XC_BHANDHLYP",
        name: "BHandHLYP a.k.a. BHLYP: 50% B88 exchange and 50% HF exchange with 100% LYP correlation",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Becke,  J. Chem. Phys. 98, 1372 (1993)", "Defined through Gaussian implementation."],
        doi: &["10.1063/1.464304"],
    },
    FunctionalInfo {
        id: 437,
        codename: "XC_HYB_GGA_XC_MB3LYP_RC04",
        name: "B3LYP with RC04 LDA",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["V. Tognetti, P. Cortona, and C. Adamo,  Chem. Phys. Lett. 439, 381 (2007)"],
        doi: &["10.1016/j.cplett.2007.03.081"],
    },
    FunctionalInfo {
        id: 438,
        codename: "XC_HYB_MGGA_X_M05",
        name: "Minnesota M05 hybrid exchange functional",
        family: Family::HybMgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Zhao, N. E. Schultz, and D. G. Truhlar,  J. Chem. Phys. 123, 161103 (2005)"],
        doi: &["10.1063/1.2126975"],
    },
    FunctionalInfo {
        id: 439,
        codename: "XC_HYB_MGGA_X_M05_2X",
        name: "Minnesota M05-2X hybrid exchange functional",
        family: Family::HybMgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Zhao, N. E. Schultz, and D. G. Truhlar,  J. Chem. Theory Comput. 2, 364 (2006)"],
        doi: &["10.1021/ct0502763"],
    },
    FunctionalInfo {
        id: 440,
        codename: "XC_HYB_MGGA_XC_B88B95",
        name: "Mixture of B88 with BC95 (B1B95)",
        family: Family::HybMgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Becke,  J. Chem. Phys. 104, 1040 (1996)"],
        doi: &["10.1063/1.470829"],
    },
    FunctionalInfo {
        id: 441,
        codename: "XC_HYB_MGGA_XC_B86B95",
        name: "Mixture of B86 with BC95",
        family: Family::HybMgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Becke,  J. Chem. Phys. 104, 1040 (1996)"],
        doi: &["10.1063/1.470829"],
    },
    FunctionalInfo {
        id: 442,
        codename: "XC_HYB_MGGA_XC_PW86B95",
        name: "Mixture of PW86 with BC95",
        family: Family::HybMgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Becke,  J. Chem. Phys. 104, 1040 (1996)"],
        doi: &["10.1063/1.470829"],
    },
    FunctionalInfo {
        id: 443,
        codename: "XC_HYB_MGGA_XC_BB1K",
        name: "Mixture of B88 with BC95 from Zhao and Truhlar",
        family: Family::HybMgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Zhao, B. J. Lynch, and D. G. Truhlar,  J. Phys. Chem. A 108, 2715 (2004)"],
        doi: &["10.1021/jp049908s"],
    },
    FunctionalInfo {
        id: 444,
        codename: "XC_HYB_MGGA_X_M06_HF",
        name: "Minnesota M06-HF hybrid exchange functional",
        family: Family::HybMgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Zhao and D. G. Truhlar,  J. Phys. Chem. A 110, 13126 (2006)"],
        doi: &["10.1021/jp066479k"],
    },
    FunctionalInfo {
        id: 445,
        codename: "XC_HYB_MGGA_XC_MPW1B95",
        name: "Mixture of mPW91 with BC95 from Zhao and Truhlar",
        family: Family::HybMgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Zhao and D. G. Truhlar,  J. Phys. Chem. A 108, 6908 (2004)"],
        doi: &["10.1021/jp048147q"],
    },
    FunctionalInfo {
        id: 446,
        codename: "XC_HYB_MGGA_XC_MPWB1K",
        name: "Mixture of mPW91 with BC95 for kinetics",
        family: Family::HybMgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Zhao and D. G. Truhlar,  J. Phys. Chem. A 108, 6908 (2004)"],
        doi: &["10.1021/jp048147q"],
    },
    FunctionalInfo {
        id: 447,
        codename: "XC_HYB_MGGA_XC_X1B95",
        name: "Mixture of X with BC95",
        family: Family::HybMgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Zhao and D. G. Truhlar,  J. Phys. Chem. A 108, 6908 (2004)"],
        doi: &["10.1021/jp048147q"],
    },
    FunctionalInfo {
        id: 448,
        codename: "XC_HYB_MGGA_XC_XB1K",
        name: "Mixture of X with BC95 for kinetics",
        family: Family::HybMgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Zhao and D. G. Truhlar,  J. Phys. Chem. A 108, 6908 (2004)"],
        doi: &["10.1021/jp048147q"],
    },
    FunctionalInfo {
        id: 449,
        codename: "XC_HYB_MGGA_X_M06",
        name: "Minnesota M06 hybrid exchange functional",
        family: Family::HybMgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Zhao and D. G. Truhlar,  Theor. Chem. Acc. 120, 215 (2008)"],
        doi: &["10.1007/s00214-007-0310-x"],
    },
    FunctionalInfo {
        id: 450,
        codename: "XC_HYB_MGGA_X_M06_2X",
        name: "Minnesota M06-2X hybrid exchange functional",
        family: Family::HybMgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Zhao and D. G. Truhlar,  Theor. Chem. Acc. 120, 215 (2008)"],
        doi: &["10.1007/s00214-007-0310-x"],
    },
    FunctionalInfo {
        id: 451,
        codename: "XC_HYB_MGGA_XC_PW6B95",
        name: "Mixture of PW91 with BC95 from Zhao and Truhlar",
        family: Family::HybMgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Zhao and D. G. Truhlar,  J. Phys. Chem. A 109, 5656 (2005)"],
        doi: &["10.1021/jp050536c"],
    },
    FunctionalInfo {
        id: 452,
        codename: "XC_HYB_MGGA_XC_PWB6K",
        name: "Mixture of PW91 with BC95 from Zhao and Truhlar for kinetics",
        family: Family::HybMgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Zhao and D. G. Truhlar,  J. Phys. Chem. A 109, 5656 (2005)"],
        doi: &["10.1021/jp050536c"],
    },
    FunctionalInfo {
        id: 453,
        codename: "XC_HYB_GGA_XC_MPWLYP1M",
        name: "MPW with 1 par. for metals/LYP",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["N. E. Schultz, Y. Zhao, and D. G. Truhlar,  J. Phys. Chem. A 109, 11127 (2005)"],
        doi: &["10.1021/jp0539223"],
    },
    FunctionalInfo {
        id: 454,
        codename: "XC_HYB_GGA_XC_REVB3LYP",
        name: "Revised B3LYP a.k.a. OpB3LYP; B3LYP reoptimized in 6-311++G(2d,2p) basis set",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. Lu, H. Hu, H. Hou, and B. Wang,  Comput. Theor. Chem. 1015, 64 (2013)", "L. Lu,  Int. J. Quantum Chem. 115, 502–509 (2015)"],
        doi: &["10.1016/j.comptc.2013.04.009", "10.1002/qua.24876"],
    },
    FunctionalInfo {
        id: 455,
        codename: "XC_HYB_GGA_XC_CAMY_BLYP",
        name: "CAMY version of BLYP",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Akinaga and S. Ten-no,  Chem. Phys. Lett. 462, 348 (2008)"],
        doi: &["10.1016/j.cplett.2008.07.103"],
    },
    FunctionalInfo {
        id: 456,
        codename: "XC_HYB_GGA_XC_PBE0_13",
        name: "PBE0-1/3",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Cortona,  J. Chem. Phys. 136, 086101 (2012)"],
        doi: &["10.1063/1.3690462"],
    },
    FunctionalInfo {
        id: 457,
        codename: "XC_HYB_MGGA_XC_TPSSH",
        name: "TPSSh",
        family: Family::HybMgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["V. N. Staroverov, G. E. Scuseria, J. Tao, and J. P. Perdew,  J. Chem. Phys. 119, 12129 (2003)"],
        doi: &["10.1063/1.1626543"],
    },
    FunctionalInfo {
        id: 458,
        codename: "XC_HYB_MGGA_XC_REVTPSSH",
        name: "revTPSSh",
        family: Family::HybMgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["G. I. Csonka, J. P. Perdew, and A. Ruzsinszky,  J. Chem. Theory Comput. 6, 3688 (2010)"],
        doi: &["10.1021/ct100488v"],
    },
    FunctionalInfo {
        id: 459,
        codename: "XC_HYB_GGA_XC_B3LYPS",
        name: "B3LYP*",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. Reiher, O. Salomon, and B. A. Hess,  Theor. Chem. Acc. 107, 48–55 (2001)"],
        doi: &["10.1007/s00214-001-0300-3"],
    },
    FunctionalInfo {
        id: 460,
        codename: "XC_HYB_GGA_XC_QTP17",
        name: "Global hybrid for vertical ionization potentials",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Jin and R. J. Bartlett,  J. Chem. Phys. 149, 064111 (2018)"],
        doi: &["10.1063/1.5038434"],
    },
    FunctionalInfo {
        id: 461,
        codename: "XC_HYB_GGA_XC_B3LYP_MCM1",
        name: "B3LYP-MCM1",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. T. Caldeira and R. Custodio,  J. Mol. Model. 25, 62 (2019)"],
        doi: &["10.1007/s00894-019-3952-4"],
    },
    FunctionalInfo {
        id: 462,
        codename: "XC_HYB_GGA_XC_B3LYP_MCM2",
        name: "B3LYP-MCM2",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. T. Caldeira and R. Custodio,  J. Mol. Model. 25, 62 (2019)"],
        doi: &["10.1007/s00894-019-3952-4"],
    },
    FunctionalInfo {
        id: 463,
        codename: "XC_HYB_GGA_XC_WB97",
        name: "wB97 range-separated functional",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J.-D. Chai and M. Head-Gordon,  J. Chem. Phys. 128, 084106 (2008)"],
        doi: &["10.1063/1.2834918"],
    },
    FunctionalInfo {
        id: 464,
        codename: "XC_HYB_GGA_XC_WB97X",
        name: "wB97X range-separated functional",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J.-D. Chai and M. Head-Gordon,  J. Chem. Phys. 128, 084106 (2008)"],
        doi: &["10.1063/1.2834918"],
    },
    FunctionalInfo {
        id: 465,
        codename: "XC_HYB_GGA_XC_LRC_WPBEH",
        name: "Long-range corrected short-range hybrid PBE (LRC-wPBEh) by Rohrdanz, Martins and Herbert",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. A. Rohrdanz, K. M. Martins, and J. M. Herbert,  J. Chem. Phys. 130, 054112 (2009)"],
        doi: &["10.1063/1.3073302"],
    },
    FunctionalInfo {
        id: 466,
        codename: "XC_HYB_GGA_XC_WB97X_V",
        name: "wB97X-V range-separated functional",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["N. Mardirossian and M. Head-Gordon,  Phys. Chem. Chem. Phys. 16, 9904–9924 (2014)"],
        doi: &["10.1039/C3CP54374A"],
    },
    FunctionalInfo {
        id: 467,
        codename: "XC_HYB_GGA_XC_LCY_PBE",
        name: "LCY version of PBE",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. Seth and T. Ziegler,  J. Chem. Theory Comput. 8, 901–907 (2012)", "M. Seth, T. Ziegler, M. Steinmetz, and S. Grimme,  J. Chem. Theory Comput. 9, 2286–2299 (2013)"],
        doi: &["10.1021/ct300006h", "10.1021/ct301112m"],
    },
    FunctionalInfo {
        id: 468,
        codename: "XC_HYB_GGA_XC_LCY_BLYP",
        name: "LCY version of BLYP",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Akinaga and S. Ten-no,  Chem. Phys. Lett. 462, 348 (2008)", "M. Seth, T. Ziegler, M. Steinmetz, and S. Grimme,  J. Chem. Theory Comput. 9, 2286–2299 (2013)"],
        doi: &["10.1016/j.cplett.2008.07.103", "10.1021/ct301112m"],
    },
    FunctionalInfo {
        id: 469,
        codename: "XC_HYB_GGA_XC_LC_VV10",
        name: "Vydrov and Van Voorhis",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["O. A. Vydrov and T. Van Voorhis,  J. Chem. Phys. 133, 244103 (2010)"],
        doi: &["10.1063/1.3521275"],
    },
    FunctionalInfo {
        id: 470,
        codename: "XC_HYB_GGA_XC_CAMY_B3LYP",
        name: "CAMY version of B3LYP",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. Seth and T. Ziegler,  J. Chem. Theory Comput. 8, 901–907 (2012)"],
        doi: &["10.1021/ct300006h"],
    },
    FunctionalInfo {
        id: 471,
        codename: "XC_HYB_GGA_XC_WB97X_D",
        name: "wB97X-D range-separated functional",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J.-D. Chai and M. Head-Gordon,  Phys. Chem. Chem. Phys. 10, 6615–6620 (2008)"],
        doi: &["10.1039/B810189B"],
    },
    FunctionalInfo {
        id: 472,
        codename: "XC_HYB_GGA_XC_HPBEINT",
        name: "hPBEint",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. Fabiano, L. A. Constantin, and F. Della Sala,  Int. J. Quantum Chem. 113, 673–682 (2013)"],
        doi: &["10.1002/qua.24042"],
    },
    FunctionalInfo {
        id: 473,
        codename: "XC_HYB_GGA_XC_LRC_WPBE",
        name: "Long-range corrected PBE (LRC-wPBE) by Rohrdanz, Martins and Herbert",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. A. Rohrdanz, K. M. Martins, and J. M. Herbert,  J. Chem. Phys. 130, 054112 (2009)"],
        doi: &["10.1063/1.3073302"],
    },
    FunctionalInfo {
        id: 474,
        codename: "XC_HYB_MGGA_X_MVSH",
        name: "MVSh hybrid exchange functional",
        family: Family::HybMgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Sun, J. P. Perdew, and A. Ruzsinszky,  Proc. Natl. Acad. Sci. U. S. A. 112, 685–689 (2015)"],
        doi: &["10.1073/pnas.1423145112"],
    },
    FunctionalInfo {
        id: 475,
        codename: "XC_HYB_GGA_XC_B3LYP5",
        name: "B3LYP with VWN functional 5 instead of RPA",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. J. Stephens, F. J. Devlin, C. F. Chabalowski, and M. J. Frisch,  J. Phys. Chem. 98, 11623 (1994)"],
        doi: &["10.1021/j100096a001"],
    },
    FunctionalInfo {
        id: 476,
        codename: "XC_HYB_GGA_XC_EDF2",
        name: "EDF2",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["C. Y. Lin, M. W. George, and P. M. W. Gill,  Aust. J. Chem. 57, 365–370 (2004)"],
        doi: &["10.1071/CH03263"],
    },
    FunctionalInfo {
        id: 477,
        codename: "XC_HYB_GGA_XC_CAP0",
        name: "Correct Asymptotic Potential hybrid",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Carmona-Espíndola, J. L. Gázquez, A. Vela, and S. B. Trickey,  Theor. Chem. Acc. 135, 120 (2016)"],
        doi: &["10.1007/s00214-016-1864-2"],
    },
    FunctionalInfo {
        id: 478,
        codename: "XC_HYB_GGA_XC_LC_WPBE",
        name: "Long-range corrected PBE (LC-wPBE) by Vydrov and Scuseria",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["O. A. Vydrov and G. E. Scuseria,  J. Chem. Phys. 125, 234109 (2006)"],
        doi: &["10.1063/1.2409292"],
    },
    FunctionalInfo {
        id: 479,
        codename: "XC_HYB_GGA_XC_HSE12",
        name: "HSE12",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. E. Moussa, P. A. Schultz, and J. R. Chelikowsky,  J. Chem. Phys. 136, 204117 (2012)"],
        doi: &["10.1063/1.4722993"],
    },
    FunctionalInfo {
        id: 480,
        codename: "XC_HYB_GGA_XC_HSE12S",
        name: "HSE12 (short-range version)",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. E. Moussa, P. A. Schultz, and J. R. Chelikowsky,  J. Chem. Phys. 136, 204117 (2012)"],
        doi: &["10.1063/1.4722993"],
    },
    FunctionalInfo {
        id: 481,
        codename: "XC_HYB_GGA_XC_HSE_SOL",
        name: "HSEsol",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. Schimka, J. Harl, and G. Kresse,  J. Chem. Phys. 134, 024116 (2011)"],
        doi: &["10.1063/1.3524336"],
    },
    FunctionalInfo {
        id: 482,
        codename: "XC_HYB_GGA_XC_CAM_QTP_01",
        name: "CAM-B3LYP retuned using ionization potentials of water",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Jin and R. J. Bartlett,  J. Chem. Phys. 145, 034107 (2016)"],
        doi: &["10.1063/1.4955497"],
    },
    FunctionalInfo {
        id: 483,
        codename: "XC_HYB_GGA_XC_MPW1LYP",
        name: "mPW1LYP",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["C. Adamo and V. Barone,  J. Chem. Phys. 108, 664 (1998)"],
        doi: &["10.1063/1.475428"],
    },
    FunctionalInfo {
        id: 484,
        codename: "XC_HYB_GGA_XC_MPW1PBE",
        name: "mPW1PBE",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["C. Adamo and V. Barone,  J. Chem. Phys. 108, 664 (1998)"],
        doi: &["10.1063/1.475428"],
    },
    FunctionalInfo {
        id: 485,
        codename: "XC_HYB_GGA_XC_KMLYP",
        name: "Kang-Musgrave hybrid",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. K. Kang and C. B. Musgrave,  J. Chem. Phys. 115, 11040–11051 (2001)"],
        doi: &["10.1063/1.1415079"],
    },
    FunctionalInfo {
        id: 486,
        codename: "XC_HYB_GGA_XC_LC_WPBE_WHS",
        name: "Long-range corrected PBE (LC-wPBE) by Weintraub, Henderson and Scuseria",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. Weintraub, T. M. Henderson, and G. E. Scuseria,  J. Chem. Theory Comput. 5, 754–762 (2009)", "T. M. Henderson, B. G. Janesko, and G. E. Scuseria,  J. Chem. Phys. 128, 194105 (2008)"],
        doi: &["10.1021/ct800530u", "10.1063/1.2921797"],
    },
    FunctionalInfo {
        id: 487,
        codename: "XC_HYB_GGA_XC_LC_WPBEH_WHS",
        name: "Long-range corrected short-range hybrid PBE (LC-wPBE) by Weintraub, Henderson and Scuseria",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. Weintraub, T. M. Henderson, and G. E. Scuseria,  J. Chem. Theory Comput. 5, 754–762 (2009)", "T. M. Henderson, B. G. Janesko, and G. E. Scuseria,  J. Chem. Phys. 128, 194105 (2008)"],
        doi: &["10.1021/ct800530u", "10.1063/1.2921797"],
    },
    FunctionalInfo {
        id: 488,
        codename: "XC_HYB_GGA_XC_LC_WPBE08_WHS",
        name: "Long-range corrected PBE (LC-wPBE) by Weintraub, Henderson and Scuseria",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. Weintraub, T. M. Henderson, and G. E. Scuseria,  J. Chem. Theory Comput. 5, 754–762 (2009)", "T. M. Henderson, B. G. Janesko, and G. E. Scuseria,  J. Chem. Phys. 128, 194105 (2008)"],
        doi: &["10.1021/ct800530u", "10.1063/1.2921797"],
    },
    FunctionalInfo {
        id: 489,
        codename: "XC_HYB_GGA_XC_LC_WPBESOL_WHS",
        name: "Long-range corrected PBE (LC-wPBE) by Weintraub, Henderson and Scuseria",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. Weintraub, T. M. Henderson, and G. E. Scuseria,  J. Chem. Theory Comput. 5, 754–762 (2009)", "T. M. Henderson, B. G. Janesko, and G. E. Scuseria,  J. Chem. Phys. 128, 194105 (2008)"],
        doi: &["10.1021/ct800530u", "10.1063/1.2921797"],
    },
    FunctionalInfo {
        id: 490,
        codename: "XC_HYB_GGA_XC_CAM_QTP_00",
        name: "CAM-B3LYP retuned using ionization potentials of water",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Verma and R. J. Bartlett,  J. Chem. Phys. 140, 18A534 (2014)"],
        doi: &["10.1063/1.4871409"],
    },
    FunctionalInfo {
        id: 491,
        codename: "XC_HYB_GGA_XC_CAM_QTP_02",
        name: "CAM-B3LYP retuned using ionization potentials of water",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. L. A. Haiduke and R. J. Bartlett,  J. Chem. Phys. 148, 184106 (2018)"],
        doi: &["10.1063/1.5025723"],
    },
    FunctionalInfo {
        id: 492,
        codename: "XC_HYB_GGA_XC_LC_QTP",
        name: "CAM-B3LYP retuned using ionization potentials of water",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. L. A. Haiduke and R. J. Bartlett,  J. Chem. Phys. 148, 184106 (2018)"],
        doi: &["10.1063/1.5025723"],
    },
    FunctionalInfo {
        id: 493,
        codename: "XC_MGGA_X_RSCAN",
        name: "Regularized SCAN exchange by Bartok and Yates",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. P. Bartók and J. R. Yates,  J. Chem. Phys. 150, 161101 (2019)"],
        doi: &["10.1063/1.5094646"],
    },
    FunctionalInfo {
        id: 494,
        codename: "XC_MGGA_C_RSCAN",
        name: "Regularized SCAN correlation by Bartok and Yates",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. P. Bartók and J. R. Yates,  J. Chem. Phys. 150, 161101 (2019)"],
        doi: &["10.1063/1.5094646"],
    },
    FunctionalInfo {
        id: 495,
        codename: "XC_GGA_X_S12G",
        name: "Swart 2012 GGA exchange",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. Swart,  Chem. Phys. Lett. 580, 166–171 (2013)"],
        doi: &["10.1016/j.cplett.2013.06.045"],
    },
    FunctionalInfo {
        id: 496,
        codename: "XC_HYB_GGA_X_S12H",
        name: "Swart 2012 hybrid GGA exchange",
        family: Family::HybGga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. Swart,  Chem. Phys. Lett. 580, 166–171 (2013)"],
        doi: &["10.1016/j.cplett.2013.06.045"],
    },
    FunctionalInfo {
        id: 497,
        codename: "XC_MGGA_X_R2SCAN",
        name: "Re-regularized SCAN exchange by Furness et al",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, and J. Sun,  J. Phys. Chem. Lett. 11, 8208–8215 (2020)", "J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, and J. Sun,  J. Phys. Chem. Lett. 11, 9248–9248 (2020)"],
        doi: &["10.1021/acs.jpclett.0c02405", "10.1021/acs.jpclett.0c03077"],
    },
    FunctionalInfo {
        id: 498,
        codename: "XC_MGGA_C_R2SCAN",
        name: "Re-regularized SCAN correlation by Furness et al",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, and J. Sun,  J. Phys. Chem. Lett. 11, 8208–8215 (2020)", "J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, and J. Sun,  J. Phys. Chem. Lett. 11, 9248–9248 (2020)"],
        doi: &["10.1021/acs.jpclett.0c02405", "10.1021/acs.jpclett.0c03077"],
    },
    FunctionalInfo {
        id: 499,
        codename: "XC_HYB_GGA_XC_BLYP35",
        name: "BLYP35",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. Renz, K. Theilacker, C. Lambert, and M. Kaupp,  J. Am. Chem. Soc. 131, 16292–16302 (2009)", "M. Kaupp, M. Renz, M. Parthey, M. Stolte, F. Würthner, and C. Lambert,  Phys. Chem. Chem. Phys. 13, 16973–16986 (2011)"],
        doi: &["10.1021/ja9070859", "10.1039/C1CP21772K"],
    },
    FunctionalInfo {
        id: 500,
        codename: "XC_GGA_K_VW",
        name: "von Weiszaecker correction to Thomas-Fermi",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["C. F. von Weizsäcker,  Z. Phys. 96, 431 (1935)"],
        doi: &["10.1007/BF01337700"],
    },
    FunctionalInfo {
        id: 501,
        codename: "XC_GGA_K_GE2",
        name: "Second-order gradient expansion of the kinetic energy density",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. S. Kompaneets and E. S. Pavlovskii,  Zh. Eksp. Teor. Fiz. 31, 427 (1956)", "D. A. Kirznits,  Zh. Eksp. Teor. Fiz. 32, 115 (1957)"],
        doi: &[],
    },
    FunctionalInfo {
        id: 502,
        codename: "XC_GGA_K_GOLDEN",
        name: "TF-lambda-vW form by Golden (l = 13/45)",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Golden,  Phys. Rev. 105, 604 (1957)"],
        doi: &["10.1103/PhysRev.105.604"],
    },
    FunctionalInfo {
        id: 503,
        codename: "XC_GGA_K_YT65",
        name: "TF-lambda-vW form by Yonei and Tomishima (l = 1/5)",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["K. Yonei and Y. Tomishima,  J. Phys. Soc. Jpn. 20, 1051 (1965)"],
        doi: &["10.1143/JPSJ.20.1051"],
    },
    FunctionalInfo {
        id: 504,
        codename: "XC_GGA_K_BALTIN",
        name: "TF-lambda-vW form by Baltin (l = 5/9)",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. Baltin,  Z. Naturforsch. A 27, 1176–1186 (1972)"],
        doi: &["10.1515/zna-1972-8-903"],
    },
    FunctionalInfo {
        id: 505,
        codename: "XC_GGA_K_LIEB",
        name: "TF-lambda-vW form by Lieb (l = 0.185909191)",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. H. Lieb,  Rev. Mod. Phys. 53, 603 (1981)"],
        doi: &["10.1103/RevModPhys.53.603"],
    },
    FunctionalInfo {
        id: 506,
        codename: "XC_GGA_K_ABSP1",
        name: "gamma-TFvW form by Acharya et al [$g = 1 - 1.412/N^{1/3}$]",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. K. Acharya, L. J. Bartolotti, S. B. Sears, and R. G. Parr,  Proc. Natl. Acad. Sci. U. S. A. 77, 6978 (1980)"],
        doi: &["10.1073/pnas.77.12.6978"],
    },
    FunctionalInfo {
        id: 507,
        codename: "XC_GGA_K_ABSP2",
        name: "gamma-TFvW form by Acharya et al [$g = 1 - 1.332/N^{1/3}$]",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. K. Acharya, L. J. Bartolotti, S. B. Sears, and R. G. Parr,  Proc. Natl. Acad. Sci. U. S. A. 77, 6978 (1980)"],
        doi: &["10.1073/pnas.77.12.6978"],
    },
    FunctionalInfo {
        id: 508,
        codename: "XC_GGA_K_GR",
        name: "gamma-TFvW form by Gazquez and Robles",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. L. Gázquez and J. Robles,  J. Chem. Phys. 76, 1467 (1982)"],
        doi: &["10.1063/1.443107"],
    },
    FunctionalInfo {
        id: 509,
        codename: "XC_GGA_K_LUDENA",
        name: "gamma-TFvW form by Ludena",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. V. Ludeña. In F. B. Malik, editor, Cond. Matt. Theor, volume 1, 183. New York, 1986. Plenum."],
        doi: &[],
    },
    FunctionalInfo {
        id: 510,
        codename: "XC_GGA_K_GP85",
        name: "gamma-TFvW form by Ghosh and Parr",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. K. Ghosh and R. G. Parr,  J. Chem. Phys. 82, 3307 (1985)"],
        doi: &["10.1063/1.448229"],
    },
    FunctionalInfo {
        id: 511,
        codename: "XC_GGA_K_PEARSON",
        name: "Pearson 1992",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["D. J. Lacks and R. G. Gordon,  J. Chem. Phys. 100, 4446 (1994)", "E. W. Pearson and R. G. Gordon,  J. Chem. Phys. 82, 881 (1985)", "E. W. Pearson. Theory and application of the electron gas model. PhD thesis, Harvard University, 1983. URL: http://discovery.lib.harvard.edu/?itemid=|library/m/aleph|001176470."],
        doi: &["10.1063/1.466274", "10.1063/1.448516"],
    },
    FunctionalInfo {
        id: 512,
        codename: "XC_GGA_K_OL1",
        name: "Ou-Yang and Levy v.1",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["H. Ou-Yang and M. Levy,  Int. J. Quantum Chem. 40, 379 (1991)"],
        doi: &["10.1002/qua.560400309"],
    },
    FunctionalInfo {
        id: 513,
        codename: "XC_GGA_K_OL2",
        name: "Ou-Yang and Levy v.2",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["H. Ou-Yang and M. Levy,  Int. J. Quantum Chem. 40, 379 (1991)"],
        doi: &["10.1002/qua.560400309"],
    },
    FunctionalInfo {
        id: 514,
        codename: "XC_GGA_K_FR_B88",
        name: "Fuentealba & Reyes (B88 version)",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Fuentealba and O. Reyes,  Chem. Phys. Lett. 232, 31 (1995)"],
        doi: &["10.1016/0009-2614(94)01321-L"],
    },
    FunctionalInfo {
        id: 515,
        codename: "XC_GGA_K_FR_PW86",
        name: "Fuentealba & Reyes (PW86 version)",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Fuentealba and O. Reyes,  Chem. Phys. Lett. 232, 31 (1995)"],
        doi: &["10.1016/0009-2614(94)01321-L"],
    },
    FunctionalInfo {
        id: 516,
        codename: "XC_GGA_K_DK",
        name: "DePristo and Kress",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. E. DePristo and J. D. Kress,  Phys. Rev. A 35, 438 (1987)"],
        doi: &["10.1103/PhysRevA.35.438"],
    },
    FunctionalInfo {
        id: 517,
        codename: "XC_GGA_K_PERDEW",
        name: "Perdew",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. P. Perdew,  Phys. Lett. A 165, 79 (1992)"],
        doi: &["10.1016/0375-9601(92)91058-Y"],
    },
    FunctionalInfo {
        id: 518,
        codename: "XC_GGA_K_VSK",
        name: "Vitos, Skriver, and Kollar",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. Vitos, H. L. Skriver, and J. Kollár,  Phys. Rev. B 57, 12611 (1998)"],
        doi: &["10.1103/PhysRevB.57.12611"],
    },
    FunctionalInfo {
        id: 519,
        codename: "XC_GGA_K_VJKS",
        name: "Vitos, Johansson, Kollar, and Skriver",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. Vitos, B. Johansson, J. Kollár, and H. L. Skriver,  Phys. Rev. A 61, 052511 (2000)"],
        doi: &["10.1103/PhysRevA.61.052511"],
    },
    FunctionalInfo {
        id: 520,
        codename: "XC_GGA_K_ERNZERHOF",
        name: "Ernzerhof",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. Ernzerhof,  J. Mol. Struct.: THEOCHEM 501–502, 59 (2000)"],
        doi: &["10.1016/S0166-1280(99)00414-5"],
    },
    FunctionalInfo {
        id: 521,
        codename: "XC_GGA_K_LC94",
        name: "Lembarki & Chermette",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. Lembarki and H. Chermette,  Phys. Rev. A 50, 5328 (1994)"],
        doi: &["10.1103/PhysRevA.50.5328"],
    },
    FunctionalInfo {
        id: 522,
        codename: "XC_GGA_K_LLP",
        name: "Lee, Lee & Parr",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["H. Lee, C. Lee, and R. G. Parr,  Phys. Rev. A 44, 768 (1991)"],
        doi: &["10.1103/PhysRevA.44.768"],
    },
    FunctionalInfo {
        id: 523,
        codename: "XC_GGA_K_THAKKAR",
        name: "Thakkar 1992",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. J. Thakkar,  Phys. Rev. A 46, 6920 (1992)"],
        doi: &["10.1103/PhysRevA.46.6920"],
    },
    FunctionalInfo {
        id: 524,
        codename: "XC_GGA_X_WPBEH",
        name: "short-range part of the PBE (default w=0 gives PBEh)",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Heyd, G. E. Scuseria, and M. Ernzerhof,  J. Chem. Phys. 118, 8207 (2003)", "J. Heyd, G. E. Scuseria, and M. Ernzerhof,  J. Chem. Phys. 124, 219906 (2006)", "M. Ernzerhof and J. P. Perdew,  J. Chem. Phys. 109, 3313 (1998)", "J. Heyd and G. E. Scuseria,  J. Chem. Phys. 120, 7274 (2004)", "T. M. Henderson, A. F. Izmaylov, G. Scalmani, and G. E. Scuseria,  J. Chem. Phys. 131, 044108 (2009)"],
        doi: &["10.1063/1.1564060", "10.1063/1.2204597", "10.1063/1.476928", "10.1063/1.1668634", "10.1063/1.3185673"],
    },
    FunctionalInfo {
        id: 525,
        codename: "XC_GGA_X_HJS_PBE",
        name: "HJS screened exchange PBE version",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. M. Henderson, B. G. Janesko, and G. E. Scuseria,  J. Chem. Phys. 128, 194105 (2008)"],
        doi: &["10.1063/1.2921797"],
    },
    FunctionalInfo {
        id: 526,
        codename: "XC_GGA_X_HJS_PBE_SOL",
        name: "HJS screened exchange PBE_SOL version",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. M. Henderson, B. G. Janesko, and G. E. Scuseria,  J. Chem. Phys. 128, 194105 (2008)"],
        doi: &["10.1063/1.2921797"],
    },
    FunctionalInfo {
        id: 527,
        codename: "XC_GGA_X_HJS_B88",
        name: "HJS screened exchange B88 version",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. M. Henderson, B. G. Janesko, and G. E. Scuseria,  J. Chem. Phys. 128, 194105 (2008)"],
        doi: &["10.1063/1.2921797"],
    },
    FunctionalInfo {
        id: 528,
        codename: "XC_GGA_X_HJS_B97X",
        name: "HJS screened exchange B97x version",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. M. Henderson, B. G. Janesko, and G. E. Scuseria,  J. Chem. Phys. 128, 194105 (2008)"],
        doi: &["10.1063/1.2921797"],
    },
    FunctionalInfo {
        id: 529,
        codename: "XC_GGA_X_ITYH",
        name: "Short-range recipe for B88 functional - erf",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["H. Iikura, T. Tsuneda, T. Yanai, and K. Hirao,  J. Chem. Phys. 115, 3540 (2001)"],
        doi: &["10.1063/1.1383587"],
    },
    FunctionalInfo {
        id: 530,
        codename: "XC_GGA_X_SFAT",
        name: "Short-range recipe for B88 functional - Yukawa",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. Savin and H.-J. Flad,  Int. J. Quantum Chem. 56, 327 (1995)", "Y. Akinaga and S. Ten-no,  Chem. Phys. Lett. 462, 348 (2008)"],
        doi: &["10.1002/qua.560560417", "10.1016/j.cplett.2008.07.103"],
    },
    FunctionalInfo {
        id: 531,
        codename: "XC_HYB_MGGA_XC_WB97M_V",
        name: "wB97M-V exchange-correlation functional",
        family: Family::HybMgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["N. Mardirossian and M. Head-Gordon,  J. Chem. Phys. 144, 214110 (2016)"],
        doi: &["10.1063/1.4952647"],
    },
    FunctionalInfo {
        id: 532,
        codename: "XC_LDA_X_REL",
        name: "Slater exchange with relativistic corrections",
        family: Family::Lda,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. K. Rajagopal,  J. Phys. C: Solid State Phys. 11, L943 (1978)", "A. H. MacDonald and S. H. Vosko,  J. Phys. C: Solid State Phys. 12, 2977 (1979)", "E. Engel, S. Keller, A. F. Bonetti, H. Müller, and R. M. Dreizler,  Phys. Rev. A 52, 2750–2764 (1995)"],
        doi: &["10.1088/0022-3719/11/24/002", "10.1088/0022-3719/12/15/007", "10.1103/PhysRevA.52.2750"],
    },
    FunctionalInfo {
        id: 533,
        codename: "XC_GGA_X_SG4",
        name: "Semiclassical GGA at fourth order",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. A. Constantin, A. Terentjevs, F. Della Sala, P. Cortona, and E. Fabiano,  Phys. Rev. B 93, 045126 (2016)"],
        doi: &["10.1103/PhysRevB.93.045126"],
    },
    FunctionalInfo {
        id: 534,
        codename: "XC_GGA_C_SG4",
        name: "Semiclassical GGA at fourth order",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. A. Constantin, A. Terentjevs, F. Della Sala, P. Cortona, and E. Fabiano,  Phys. Rev. B 93, 045126 (2016)"],
        doi: &["10.1103/PhysRevB.93.045126"],
    },
    FunctionalInfo {
        id: 535,
        codename: "XC_GGA_X_GG99",
        name: "Gilbert and Gill 1999",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. T.B. Gilbert and P. M.W. Gill,  Chem. Phys. Lett. 312, 511–521 (1999)"],
        doi: &["10.1016/S0009-2614(99)00836-2"],
    },
    FunctionalInfo {
        id: 536,
        codename: "XC_LDA_XC_1D_EHWLRG_1",
        name: "LDA constructed from slab-like systems of 1 electron",
        family: Family::Lda,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. T. Entwistle, M. J. P. Hodgson, J. Wetherell, B. Longstaff, J. D. Ramsden, and R. W. Godby,  Phys. Rev. B 94, 205134 (2016)"],
        doi: &["10.1103/PhysRevB.94.205134"],
    },
    FunctionalInfo {
        id: 537,
        codename: "XC_LDA_XC_1D_EHWLRG_2",
        name: "LDA constructed from slab-like systems of 2 electrons",
        family: Family::Lda,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. T. Entwistle, M. J. P. Hodgson, J. Wetherell, B. Longstaff, J. D. Ramsden, and R. W. Godby,  Phys. Rev. B 94, 205134 (2016)"],
        doi: &["10.1103/PhysRevB.94.205134"],
    },
    FunctionalInfo {
        id: 538,
        codename: "XC_LDA_XC_1D_EHWLRG_3",
        name: "LDA constructed from slab-like systems of 3 electrons",
        family: Family::Lda,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. T. Entwistle, M. J. P. Hodgson, J. Wetherell, B. Longstaff, J. D. Ramsden, and R. W. Godby,  Phys. Rev. B 94, 205134 (2016)"],
        doi: &["10.1103/PhysRevB.94.205134"],
    },
    FunctionalInfo {
        id: 539,
        codename: "XC_GGA_X_PBEPOW",
        name: "PBE power",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["É. Brémond,  J. Chem. Phys. 145, 244102 (2016)"],
        doi: &["10.1063/1.4972815"],
    },
    FunctionalInfo {
        id: 540,
        codename: "XC_MGGA_X_TM",
        name: "Tao and Mo 2016 exchange",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Tao and Y. Mo,  Phys. Rev. Lett. 117, 073001 (2016)"],
        doi: &["10.1103/PhysRevLett.117.073001"],
    },
    FunctionalInfo {
        id: 541,
        codename: "XC_MGGA_X_VT84",
        name: "meta-GGA version of VT{8,4} GGA",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. M. del Campo, J. L. Gázquez, S. B. Trickey, and A. Vela,  Chem. Phys. Lett. 543, 179–183 (2012)"],
        doi: &["10.1016/j.cplett.2012.06.025"],
    },
    FunctionalInfo {
        id: 542,
        codename: "XC_MGGA_X_SA_TPSS",
        name: "TPSS with correct surface asymptotics",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. A. Constantin, E. Fabiano, J. M. Pitarke, and F. Della Sala,  Phys. Rev. B 93, 115127 (2016)"],
        doi: &["10.1103/PhysRevB.93.115127"],
    },
    FunctionalInfo {
        id: 543,
        codename: "XC_MGGA_K_PC07",
        name: "Perdew and Constantin 2007",
        family: Family::Mgga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. P. Perdew and L. A. Constantin,  Phys. Rev. B 75, 155109 (2007)"],
        doi: &["10.1103/PhysRevB.75.155109"],
    },
    FunctionalInfo {
        id: 544,
        codename: "XC_GGA_X_KGG99",
        name: "Gilbert and Gill 1999 (mixed)",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. T.B. Gilbert and P. M.W. Gill,  Chem. Phys. Lett. 312, 511–521 (1999)"],
        doi: &["10.1016/S0009-2614(99)00836-2"],
    },
    FunctionalInfo {
        id: 545,
        codename: "XC_GGA_XC_HLE16",
        name: "high local exchange 2016",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Verma and D. G. Truhlar,  J. Phys. Chem. Lett. 8, 380–387 (2017)"],
        doi: &["10.1021/acs.jpclett.6b02757"],
    },
    FunctionalInfo {
        id: 546,
        codename: "XC_LDA_X_ERF",
        name: "Short-range LDA exchange with error function kernel (erfc)",
        family: Family::Lda,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. M. W. Gill, R. D. Adamson, and J. A. Pople,  Mol. Phys. 88, 1005–1009 (1996)", "J. Toulouse, A. Savin, and H.-J. Flad,  Int. J. Quantum Chem. 100, 1047–1056 (2004)", "Y. Tawada, T. Tsuneda, S. Yanagisawa, T. Yanai, and K. Hirao,  J. Chem. Phys. 120, 8425–8433 (2004)"],
        doi: &["10.1080/00268979609484488", "10.1002/qua.20259", "10.1063/1.1688752"],
    },
    FunctionalInfo {
        id: 547,
        codename: "XC_LDA_XC_LP_A",
        name: "Lee-Parr reparametrization A",
        family: Family::Lda,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["C. Lee and R. G. Parr,  Phys. Rev. A 42, 193–200 (1990)"],
        doi: &["10.1103/PhysRevA.42.193"],
    },
    FunctionalInfo {
        id: 548,
        codename: "XC_LDA_XC_LP_B",
        name: "Lee-Parr reparametrization B",
        family: Family::Lda,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["C. Lee and R. G. Parr,  Phys. Rev. A 42, 193–200 (1990)"],
        doi: &["10.1103/PhysRevA.42.193"],
    },
    FunctionalInfo {
        id: 549,
        codename: "XC_LDA_X_RAE",
        name: "Rae self-energy corrected exchange",
        family: Family::Lda,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. I. M. Rae,  Chem. Phys. Lett. 18, 574–577 (1973)"],
        doi: &["10.1016/0009-2614(73)80469-5"],
    },
    FunctionalInfo {
        id: 550,
        codename: "XC_LDA_K_ZLP",
        name: "Wigner including kinetic energy contribution",
        family: Family::Lda,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Fuentealba and O. Reyes,  Chem. Phys. Lett. 232, 31 (1995)", "Q. Zhao, M. Levy, and R. G. Parr,  Phys. Rev. A 47, 918–922 (1993)"],
        doi: &["10.1016/0009-2614(94)01321-L", "10.1103/PhysRevA.47.918"],
    },
    FunctionalInfo {
        id: 551,
        codename: "XC_LDA_C_MCWEENY",
        name: "McWeeny 76",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. McWeeny. Present status of the correlation problem. In B. Pullman and R. Parr, editors, The New World of Quantum Chemistry, 3–31. Boston, 1976. Reidel. doi:10.1007/978-94-010-1523-3_1.", "G. Brual Jr. and S. M. Rothstein,  J. Chem. Phys. 69, 1177–1183 (1978)"],
        doi: &["10.1007/978-94-010-1523-3_1", "10.1063/1.436705"],
    },
    FunctionalInfo {
        id: 552,
        codename: "XC_LDA_C_BR78",
        name: "Brual & Rothstein 78",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["G. Brual Jr. and S. M. Rothstein,  J. Chem. Phys. 69, 1177–1183 (1978)"],
        doi: &["10.1063/1.436705"],
    },
    FunctionalInfo {
        id: 553,
        codename: "XC_GGA_C_SCAN_E0",
        name: "GGA component of SCAN",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Sun, A. Ruzsinszky, and J. P. Perdew,  Phys. Rev. Lett. 115, 036402 (2015)"],
        doi: &["10.1103/PhysRevLett.115.036402"],
    },
    FunctionalInfo {
        id: 554,
        codename: "XC_LDA_C_PK09",
        name: "Proynov and Kong 2009",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. Proynov and J. Kong,  Phys. Rev. A 79, 014103 (2009)", "E. Proynov and J. Kong,  Phys. Rev. A 95, 059904 (2017)"],
        doi: &["10.1103/PhysRevA.79.014103", "10.1103/PhysRevA.95.059904"],
    },
    FunctionalInfo {
        id: 555,
        codename: "XC_GGA_C_GAPC",
        name: "GapC",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. Fabiano, P. E. Trevisanutto, A. Terentjevs, and L. A. Constantin,  J. Chem. Theory Comput. 10, 2016–2026 (2014)"],
        doi: &["10.1021/ct500073b"],
    },
    FunctionalInfo {
        id: 556,
        codename: "XC_GGA_C_GAPLOC",
        name: "Gaploc",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. Fabiano, P. E. Trevisanutto, A. Terentjevs, and L. A. Constantin,  J. Chem. Theory Comput. 10, 2016–2026 (2014)"],
        doi: &["10.1021/ct500073b"],
    },
    FunctionalInfo {
        id: 557,
        codename: "XC_GGA_C_ZVPBEINT",
        name: "another spin-dependent correction to PBEint",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. A. Constantin, E. Fabiano, and F. Della Sala,  J. Chem. Phys. 137, 194105 (2012)"],
        doi: &["10.1063/1.4766324"],
    },
    FunctionalInfo {
        id: 558,
        codename: "XC_GGA_C_ZVPBESOL",
        name: "another spin-dependent correction to PBEsol",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. A. Constantin, E. Fabiano, and F. Della Sala,  J. Chem. Phys. 137, 194105 (2012)"],
        doi: &["10.1063/1.4766324"],
    },
    FunctionalInfo {
        id: 559,
        codename: "XC_GGA_C_TM_LYP",
        name: "Thakkar and McCarthy reparametrization, also known as reLYP",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. J. Thakkar and S. P. McCarthy,  J. Chem. Phys. 131, 134109 (2009)"],
        doi: &["10.1063/1.3243845"],
    },
    FunctionalInfo {
        id: 560,
        codename: "XC_GGA_C_TM_PBE",
        name: "Thakkar and McCarthy reparametrization",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. J. Thakkar and S. P. McCarthy,  J. Chem. Phys. 131, 134109 (2009)"],
        doi: &["10.1063/1.3243845"],
    },
    FunctionalInfo {
        id: 561,
        codename: "XC_GGA_C_W94",
        name: "Wilson 94 (Eq. 25)",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. C. Wilson,  Chem. Phys. 181, 337–353 (1994)"],
        doi: &["10.1016/0301-0104(93)E0444-Z"],
    },
    FunctionalInfo {
        id: 562,
        codename: "XC_MGGA_C_KCIS",
        name: "Krieger, Chen, Iafrate, and Savin",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Rey and A. Savin,  Int. J. Quantum Chem. 69, 581–590 (1998)", "J. B. Krieger, J. Chen, G. J. Iafrate, and A. Savin. Construction of An Accurate Self-interaction-corrected Correlation Energy Functional Based on An Electron Gas with A Gap, pages 463–477. Springer US, Boston, MA, 1999. URL: https://doi.org/10.1007/978-1-4615-4715-0_28, doi:10.1007/978-1-4615-4715-0_28.", "J. B. Krieger, J. Chen, and S. Kurth,  AIP Conf. Proc. 577, 48–69 (2001)", "S. Kurth, J. P. Perdew, and P. Blaha,  Int. J. Quantum Chem. 75, 889–909 (1999)", "J. Toulouse, A. Savin, and C. Adamo,  J. Chem. Phys. 117, 10465–10473 (2002)"],
        doi: &["10.1002/(SICI)1097-461X(1998)69:4<581::AID-QUA16>3.0.CO;2-2", "10.1007/978-1-4615-4715-0_28", "10.1063/1.1390178", "10.1002/(SICI)1097-461X(1999)75:4/5<889::AID-QUA54>3.0.CO;2-8", "10.1063/1.1521432"],
    },
    FunctionalInfo {
        id: 563,
        codename: "XC_HYB_MGGA_XC_B0KCIS",
        name: "Hybrid based on KCIS",
        family: Family::HybMgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Toulouse, A. Savin, and C. Adamo,  J. Chem. Phys. 117, 10465–10473 (2002)"],
        doi: &["10.1063/1.1521432"],
    },
    FunctionalInfo {
        id: 564,
        codename: "XC_MGGA_XC_LP90",
        name: "Lee & Parr, Eq. (60)",
        family: Family::Mgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["C. Lee and R. G. Parr,  Phys. Rev. A 42, 193–200 (1990)", "Q. Zhao, M. Levy, and R. G. Parr,  Phys. Rev. A 47, 918–922 (1993)"],
        doi: &["10.1103/PhysRevA.42.193", "10.1103/PhysRevA.47.918"],
    },
    FunctionalInfo {
        id: 565,
        codename: "XC_GGA_C_CS1",
        name: "A dynamical correlation functional",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["N. C. Handy and A. J. Cohen,  J. Chem. Phys. 116, 5411–5418 (2002)", "E. I. Proynov and A. J. Thakkar,  Int. J. Quantum Chem. 106, 436–446 (2006)"],
        doi: &["10.1063/1.1457432", "10.1002/qua.20758"],
    },
    FunctionalInfo {
        id: 566,
        codename: "XC_HYB_MGGA_XC_MPW1KCIS",
        name: "MPW1KCIS for barrier heights",
        family: Family::HybMgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Zhao, N. González-García, and D. G. Truhlar,  J. Phys. Chem. A 109, 2012–2018 (2005)"],
        doi: &["10.1021/jp045141s"],
    },
    FunctionalInfo {
        id: 567,
        codename: "XC_HYB_MGGA_XC_MPWKCIS1K",
        name: "MPWKCIS1K for barrier heights",
        family: Family::HybMgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Zhao, N. González-García, and D. G. Truhlar,  J. Phys. Chem. A 109, 2012–2018 (2005)"],
        doi: &["10.1021/jp045141s"],
    },
    FunctionalInfo {
        id: 568,
        codename: "XC_HYB_MGGA_XC_PBE1KCIS",
        name: "PBE1KCIS for binding energies",
        family: Family::HybMgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Zhao and D. G. Truhlar,  J. Chem. Theory Comput. 1, 415–432 (2005)"],
        doi: &["10.1021/ct049851d"],
    },
    FunctionalInfo {
        id: 569,
        codename: "XC_HYB_MGGA_XC_TPSS1KCIS",
        name: "TPSS1KCIS for thermochemistry and kinetics",
        family: Family::HybMgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Zhao, B. J. Lynch, and D. G. Truhlar,  Phys. Chem. Chem. Phys. 7, 43–52 (2005)"],
        doi: &["10.1039/B416937A"],
    },
    FunctionalInfo {
        id: 570,
        codename: "XC_GGA_X_B88M",
        name: "Becke 88 reoptimized to be used with tau1",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. Proynov, H. Chermette, and D. R. Salahub,  J. Chem. Phys. 113, 10013–10027 (2000)"],
        doi: &["10.1063/1.1321309"],
    },
    FunctionalInfo {
        id: 571,
        codename: "XC_MGGA_C_B88",
        name: "Meta-GGA correlation by Becke",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Becke,  J. Chem. Phys. 88, 1053–1062 (1988)"],
        doi: &["10.1063/1.454274"],
    },
    FunctionalInfo {
        id: 572,
        codename: "XC_HYB_GGA_XC_B5050LYP",
        name: "B5050LYP",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Shao, M. Head-Gordon, and A. I. Krylov,  J. Chem. Phys. 118, 4807–4818 (2003)"],
        doi: &["10.1063/1.1545679"],
    },
    FunctionalInfo {
        id: 573,
        codename: "XC_LDA_C_OW_LYP",
        name: "Wigner with corresponding LYP parameters",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. A. Stewart and P. M. W. Gill,  J. Chem. Soc, Faraday Trans. 91, 4337–4341 (1995)"],
        doi: &["10.1039/FT9959104337"],
    },
    FunctionalInfo {
        id: 574,
        codename: "XC_LDA_C_OW",
        name: "Optimized Wigner",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. A. Stewart and P. M. W. Gill,  J. Chem. Soc, Faraday Trans. 91, 4337–4341 (1995)"],
        doi: &["10.1039/FT9959104337"],
    },
    FunctionalInfo {
        id: 575,
        codename: "XC_MGGA_X_GX",
        name: "GX functional of Loos",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P.-F. Loos,  J. Chem. Phys. 146, 114108 (2017)"],
        doi: &["10.1063/1.4978409"],
    },
    FunctionalInfo {
        id: 576,
        codename: "XC_MGGA_X_PBE_GX",
        name: "PBE-GX functional of Loos",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P.-F. Loos,  J. Chem. Phys. 146, 114108 (2017)"],
        doi: &["10.1063/1.4978409"],
    },
    FunctionalInfo {
        id: 577,
        codename: "XC_LDA_XC_GDSMFB",
        name: "Groth, Dornheim, Sjostrom, Malone, Foulkes, Bonitz",
        family: Family::Lda,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Groth, T. Dornheim, T. Sjostrom, F. D. Malone, W. M. C. Foulkes, and M. Bonitz,  Phys. Rev. Lett. 119, 135001 (2017)"],
        doi: &["10.1103/PhysRevLett.119.135001"],
    },
    FunctionalInfo {
        id: 578,
        codename: "XC_LDA_C_GK72",
        name: "Gordon and Kim 1972",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. G. Gordon and Y. S. Kim,  J. Chem. Phys. 56, 3122–3133 (1972)"],
        doi: &["10.1063/1.1677649"],
    },
    FunctionalInfo {
        id: 579,
        codename: "XC_LDA_C_KARASIEV",
        name: "Karasiev reparameterization of Chachiyo",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["V. V. Karasiev,  J. Chem. Phys. 145, 157101 (2016)"],
        doi: &["10.1063/1.4964758"],
    },
    FunctionalInfo {
        id: 580,
        codename: "XC_LDA_K_LP96",
        name: "Liu-Parr kinetic",
        family: Family::Lda,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Liu and R. G. Parr,  Phys. Rev. A 53, 2211–2219 (1996)", "S. Liu and R.G Parr,  J. Mol. Struct.: THEOCHEM 501–502, 29–34 (2000)"],
        doi: &["10.1103/PhysRevA.53.2211", "10.1016/S0166-1280(99)00410-8"],
    },
    FunctionalInfo {
        id: 581,
        codename: "XC_MGGA_X_REVSCAN",
        name: "revised SCAN",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. D. Mezei, G. I. Csonka, and M. Kállay,  J. Chem. Theory Comput. 14, 2469–2479 (2018)"],
        doi: &["10.1021/acs.jctc.8b00072"],
    },
    FunctionalInfo {
        id: 582,
        codename: "XC_MGGA_C_REVSCAN",
        name: "revised SCAN",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. D. Mezei, G. I. Csonka, and M. Kállay,  J. Chem. Theory Comput. 14, 2469–2479 (2018)"],
        doi: &["10.1021/acs.jctc.8b00072"],
    },
    FunctionalInfo {
        id: 583,
        codename: "XC_HYB_MGGA_X_REVSCAN0",
        name: "revised SCAN hybrid exchange (SCAN0)",
        family: Family::HybMgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. D. Mezei, G. I. Csonka, and M. Kállay,  J. Chem. Theory Comput. 14, 2469–2479 (2018)"],
        doi: &["10.1021/acs.jctc.8b00072"],
    },
    FunctionalInfo {
        id: 584,
        codename: "XC_MGGA_C_SCAN_VV10",
        name: "SCAN + VV10 correlation",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. G. Brandenburg, J. E. Bates, J. Sun, and J. P. Perdew,  Phys. Rev. B 94, 115144 (2016)"],
        doi: &["10.1103/PhysRevB.94.115144"],
    },
    FunctionalInfo {
        id: 585,
        codename: "XC_MGGA_C_REVSCAN_VV10",
        name: "REVSCAN + VV10 correlation",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. D. Mezei, G. I. Csonka, and M. Kállay,  J. Chem. Theory Comput. 14, 2469–2479 (2018)"],
        doi: &["10.1021/acs.jctc.8b00072"],
    },
    FunctionalInfo {
        id: 586,
        codename: "XC_MGGA_X_BR89_EXPLICIT",
        name: "Becke-Roussel 89 with an explicit inversion of x(y), gamma = 0.8",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Becke and M. R. Roussel,  Phys. Rev. A 39, 3761 (1989)", "E. Proynov, Z. Gan, and J. Kong,  Chem. Phys. Lett. 455, 103–109 (2008)"],
        doi: &["10.1103/PhysRevA.39.3761", "10.1016/j.cplett.2008.02.039"],
    },
    FunctionalInfo {
        id: 587,
        codename: "XC_GGA_XC_KT3",
        name: "Keal and Tozer, version 3",
        family: Family::Gga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. W. Keal and D. J. Tozer,  J. Chem. Phys. 121, 5654–5660 (2004)"],
        doi: &["10.1063/1.1784777"],
    },
    FunctionalInfo {
        id: 588,
        codename: "XC_HYB_LDA_XC_BN05",
        name: "Baer and Neuhauser, gamma=1",
        family: Family::HybLda,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. Baer and D. Neuhauser,  Phys. Rev. Lett. 94, 043002 (2005)"],
        doi: &["10.1103/PhysRevLett.94.043002"],
    },
    FunctionalInfo {
        id: 589,
        codename: "XC_HYB_GGA_XC_LB07",
        name: "Livshits and Baer, empirical functional also used for IP tuning",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. Livshits and R. Baer,  Phys. Chem. Chem. Phys. 9, 2932–2941 (2007)"],
        doi: &["10.1039/B617919C"],
    },
    FunctionalInfo {
        id: 590,
        codename: "XC_LDA_C_PMGB06",
        name: "Long-range LDA correlation functional",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Paziani, S. Moroni, P. Gori-Giorgi, and G. B. Bachelet,  Phys. Rev. B 73, 155111 (2006)"],
        doi: &["10.1103/PhysRevB.73.155111"],
    },
    FunctionalInfo {
        id: 591,
        codename: "XC_GGA_K_GDS08",
        name: "Combined analytical theory with Monte Carlo sampling",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. M. Ghiringhelli and L. Delle Site,  Phys. Rev. B 77, 073104 (2008)"],
        doi: &["10.1103/PhysRevB.77.073104"],
    },
    FunctionalInfo {
        id: 592,
        codename: "XC_GGA_K_GHDS10",
        name: "As GDS08 but for an electron gas with spin",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. M. Ghiringhelli, I. P. Hamilton, and L. Delle Site,  J. Chem. Phys. 132, 014106 (2010)"],
        doi: &["10.1063/1.3280953"],
    },
    FunctionalInfo {
        id: 593,
        codename: "XC_GGA_K_GHDS10R",
        name: "Reparametrized GHDS10",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. B. Trickey, V. V. Karasiev, and A. Vela,  Phys. Rev. B 84, 075146 (2011)", "L. M. Ghiringhelli, I. P. Hamilton, and L. Delle Site,  J. Chem. Phys. 132, 014106 (2010)"],
        doi: &["10.1103/PhysRevB.84.075146", "10.1063/1.3280953"],
    },
    FunctionalInfo {
        id: 594,
        codename: "XC_GGA_K_TKVLN",
        name: "Trickey, Karasiev, and Vela",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. B. Trickey, V. V. Karasiev, and A. Vela,  Phys. Rev. B 84, 075146 (2011)", "L. M. Ghiringhelli, I. P. Hamilton, and L. Delle Site,  J. Chem. Phys. 132, 014106 (2010)"],
        doi: &["10.1103/PhysRevB.84.075146", "10.1063/1.3280953"],
    },
    FunctionalInfo {
        id: 595,
        codename: "XC_GGA_K_PBE3",
        name: "Three parameter PBE-like expansion",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["V. V. Karasiev, S. B. Trickey, and F. E. Harris,  J. Comput.-Aided Mater. Des. 13, 111–129 (2006)"],
        doi: &["10.1007/s10820-006-9019-8"],
    },
    FunctionalInfo {
        id: 596,
        codename: "XC_GGA_K_PBE4",
        name: "Four parameter PBE-like expansion",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["V. V. Karasiev, S. B. Trickey, and F. E. Harris,  J. Comput.-Aided Mater. Des. 13, 111–129 (2006)"],
        doi: &["10.1007/s10820-006-9019-8"],
    },
    FunctionalInfo {
        id: 597,
        codename: "XC_GGA_K_EXP4",
        name: "Intermediate form between PBE3 and PBE4",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["V. V. Karasiev, S. B. Trickey, and F. E. Harris,  J. Comput.-Aided Mater. Des. 13, 111–129 (2006)"],
        doi: &["10.1007/s10820-006-9019-8"],
    },
    FunctionalInfo {
        id: 598,
        codename: "XC_HYB_MGGA_XC_B98",
        name: "Becke 98",
        family: Family::HybMgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Becke,  J. Chem. Phys. 109, 2092–2098 (1998)"],
        doi: &["10.1063/1.476722"],
    },
    FunctionalInfo {
        id: 599,
        codename: "XC_LDA_XC_TIH",
        name: "Neural network LDA from Tozer et al",
        family: Family::Lda,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["D. J. Tozer, V. E. Ingamells, and N. C. Handy,  J. Chem. Phys. 105, 9200–9213 (1996)"],
        doi: &["10.1063/1.472753"],
    },
    FunctionalInfo {
        id: 600,
        codename: "XC_LDA_X_1D_EXPONENTIAL",
        name: "Exchange in 1D for an exponentially screened interaction",
        family: Family::Lda,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["N. Helbig, J. I. Fuks, M. Casula, M. J. Verstraete, M. A. L. Marques, I. V. Tokatly, and A. Rubio,  Phys. Rev. A 83, 032503 (2011)"],
        doi: &["10.1103/PhysRevA.83.032503"],
    },
    FunctionalInfo {
        id: 601,
        codename: "XC_GGA_X_SFAT_PBE",
        name: "Short-range recipe for PBE functional - Yukawa",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. Savin and H.-J. Flad,  Int. J. Quantum Chem. 56, 327 (1995)", "Y. Akinaga and S. Ten-no,  Chem. Phys. Lett. 462, 348 (2008)"],
        doi: &["10.1002/qua.560560417", "10.1016/j.cplett.2008.07.103"],
    },
    FunctionalInfo {
        id: 602,
        codename: "XC_MGGA_X_BR89_EXPLICIT_1",
        name: "Becke-Roussel 89 with an explicit inversion of x(y), gamma = 1.0",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. D. Becke and M. R. Roussel,  Phys. Rev. A 39, 3761 (1989)", "E. Proynov, Z. Gan, and J. Kong,  Chem. Phys. Lett. 455, 103–109 (2008)"],
        doi: &["10.1103/PhysRevA.39.3761", "10.1016/j.cplett.2008.02.039"],
    },
    FunctionalInfo {
        id: 603,
        codename: "XC_MGGA_X_REGTPSS",
        name: "Regularized TPSS",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. Ruzsinszky, J. Sun, B. Xiao, and G. I. Csonka,  J. Chem. Theory Comput. 8, 2078–2087 (2012)"],
        doi: &["10.1021/ct300269u"],
    },
    FunctionalInfo {
        id: 604,
        codename: "XC_GGA_X_FD_LB94",
        name: "Functional derivative recovered from the stray LB94 potential",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. P. Gaiduk and V. N. Staroverov,  Phys. Rev. A 83, 012509 (2011)"],
        doi: &["10.1103/PhysRevA.83.012509"],
    },
    FunctionalInfo {
        id: 605,
        codename: "XC_GGA_X_FD_REVLB94",
        name: "Revised FD_LB94",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. P. Gaiduk and V. N. Staroverov,  Phys. Rev. A 83, 012509 (2011)"],
        doi: &["10.1103/PhysRevA.83.012509"],
    },
    FunctionalInfo {
        id: 606,
        codename: "XC_GGA_C_ZVPBELOC",
        name: "PBEloc variation with enhanced compatibility with exact exchange",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. Fabiano, L. A. Constantin, P. Cortona, and F. Della Sala,  J. Chem. Theory Comput. 11, 122–131 (2015)"],
        doi: &["10.1021/ct500902p"],
    },
    FunctionalInfo {
        id: 607,
        codename: "XC_HYB_GGA_XC_APBE0",
        name: "Hybrid based on APBE",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. Fabiano, L. A. Constantin, P. Cortona, and F. Della Sala,  J. Chem. Theory Comput. 11, 122–131 (2015)"],
        doi: &["10.1021/ct500902p"],
    },
    FunctionalInfo {
        id: 608,
        codename: "XC_HYB_GGA_XC_HAPBE",
        name: "Hybrid based in APBE and zvPBEloc",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. Fabiano, L. A. Constantin, P. Cortona, and F. Della Sala,  J. Chem. Theory Comput. 11, 122–131 (2015)"],
        doi: &["10.1021/ct500902p"],
    },
    FunctionalInfo {
        id: 609,
        codename: "XC_MGGA_X_2D_JS17",
        name: "JS17 meta-GGA for 2D",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Jana and P. Samal,  J. Phys. Chem. A 121, 4804–4811 (2017)"],
        doi: &["10.1021/acs.jpca.7b03686"],
    },
    FunctionalInfo {
        id: 610,
        codename: "XC_HYB_GGA_XC_RCAM_B3LYP",
        name: "Similar to CAM-B3LYP, but trying to reduce the many-electron self-interaction",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. J. Cohen, P. Mori-Sánchez, and W. Yang,  J. Chem. Phys. 126, 191109 (2007)"],
        doi: &["10.1063/1.2741248"],
    },
    FunctionalInfo {
        id: 611,
        codename: "XC_HYB_GGA_XC_WC04",
        name: "hybrid fitted to carbon NMR shifts",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["K. W. Wiitala, T. R. Hoye, and C. J. Cramer,  J. Chem. Theory Comput. 2, 1085–1092 (2006)"],
        doi: &["10.1021/ct6001016"],
    },
    FunctionalInfo {
        id: 612,
        codename: "XC_HYB_GGA_XC_WP04",
        name: "hybrid fitted to proton NMR shifts",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["K. W. Wiitala, T. R. Hoye, and C. J. Cramer,  J. Chem. Theory Comput. 2, 1085–1092 (2006)"],
        doi: &["10.1021/ct6001016"],
    },
    FunctionalInfo {
        id: 613,
        codename: "XC_GGA_K_LKT",
        name: "Luo-Karasiev-Trickey GGA kinetic",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["K. Luo, V. V. Karasiev, and S. B. Trickey,  Phys. Rev. B 98, 041111 (2018)"],
        doi: &["10.1103/PhysRevB.98.041111"],
    },
    FunctionalInfo {
        id: 614,
        codename: "XC_HYB_GGA_XC_CAMH_B3LYP",
        name: "CAM version of B3LYP, tuned for TDDFT",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Shao, Y. Mei, D. Sundholm, and V. R. I. Kaila,  J. Chem. Theory Comput. 16, 587–600 (2020)"],
        doi: &["10.1021/acs.jctc.9b00823"],
    },
    FunctionalInfo {
        id: 615,
        codename: "XC_HYB_GGA_XC_WHPBE0",
        name: "Long-range corrected short-range hybrid PBE (whPBE0) by Shao et al",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Shao, Y. Mei, D. Sundholm, and V. R. I. Kaila,  J. Chem. Theory Comput. 16, 587–600 (2020)"],
        doi: &["10.1021/acs.jctc.9b00823"],
    },
    FunctionalInfo {
        id: 616,
        codename: "XC_GGA_K_PBE2",
        name: "Three parameter PBE-like expansion",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["V. V. Karasiev, S. B. Trickey, and F. E. Harris,  J. Comput.-Aided Mater. Des. 13, 111–129 (2006)"],
        doi: &["10.1007/s10820-006-9019-8"],
    },
    FunctionalInfo {
        id: 617,
        codename: "XC_MGGA_K_L04",
        name: "L0.4 by Laricchia et al",
        family: Family::Mgga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Laricchia, L. A. Constantin, E. Fabiano, and F. Della Sala,  J. Chem. Theory Comput. 10, 164–179 (2014)"],
        doi: &["10.1021/ct400836s"],
    },
    FunctionalInfo {
        id: 618,
        codename: "XC_MGGA_K_L06",
        name: "L0.6 by Laricchia et al",
        family: Family::Mgga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Laricchia, L. A. Constantin, E. Fabiano, and F. Della Sala,  J. Chem. Theory Comput. 10, 164–179 (2014)"],
        doi: &["10.1021/ct400836s"],
    },
    FunctionalInfo {
        id: 619,
        codename: "XC_GGA_K_VT84F",
        name: "VT84F by Karasiev et al",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["V. V. Karasiev, D. Chakraborty, O. A. Shukruto, and S. B. Trickey,  Phys. Rev. B 88, 161108 (2013)"],
        doi: &["10.1103/PhysRevB.88.161108"],
    },
    FunctionalInfo {
        id: 620,
        codename: "XC_GGA_K_LGAP",
        name: "LGAP by Constantin et al",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. A. Constantin, E. Fabiano, S. Śmiga, and F. Della Sala,  Phys. Rev. B 95, 115153 (2017)"],
        doi: &["10.1103/PhysRevB.95.115153"],
    },
    FunctionalInfo {
        id: 621,
        codename: "XC_MGGA_K_RDA",
        name: "Reduced derivative approximation by Karasiev et al",
        family: Family::Mgga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["V. V. Karasiev, R. S. Jones, S. B. Trickey, and F. E. Harris,  Phys. Rev. B 80, 245120 (2009)"],
        doi: &["10.1103/PhysRevB.80.245120"],
    },
    FunctionalInfo {
        id: 622,
        codename: "XC_GGA_X_ITYH_OPTX",
        name: "Short-range recipe for OPTX functional",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["N. C. Handy and A. J. Cohen,  Mol. Phys. 99, 403 (2001)", "H. Iikura, T. Tsuneda, T. Yanai, and K. Hirao,  J. Chem. Phys. 115, 3540 (2001)"],
        doi: &["10.1080/00268970010018431", "10.1063/1.1383587"],
    },
    FunctionalInfo {
        id: 623,
        codename: "XC_GGA_X_ITYH_PBE",
        name: "Short-range recipe for PBE functional",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. P. Perdew, K. Burke, and M. Ernzerhof,  Phys. Rev. Lett. 77, 3865 (1996)", "J. P. Perdew, K. Burke, and M. Ernzerhof,  Phys. Rev. Lett. 78, 1396 (1997)", "H. Iikura, T. Tsuneda, T. Yanai, and K. Hirao,  J. Chem. Phys. 115, 3540 (2001)"],
        doi: &["10.1103/PhysRevLett.77.3865", "10.1103/PhysRevLett.78.1396", "10.1063/1.1383587"],
    },
    FunctionalInfo {
        id: 624,
        codename: "XC_GGA_C_LYPR",
        name: "Short-range LYP by Ai, Fang, and Su",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["W. Ai, W.-H. Fang, and N. Q. Su,  J. Phys. Chem. Lett. 12, 1207–1213 (2021)"],
        doi: &["10.1021/acs.jpclett.0c03621"],
    },
    FunctionalInfo {
        id: 625,
        codename: "XC_HYB_GGA_XC_LC_BLYP_EA",
        name: "LC version of BLYP for electron affinities",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. N. Anderson, M. B. Oviedo, and B. M. Wong,  J. Chem. Theory Comput. 13, 1656–1666 (2017)", "Y. Tawada, T. Tsuneda, S. Yanagisawa, T. Yanai, and K. Hirao,  J. Chem. Phys. 120, 8425–8433 (2004)"],
        doi: &["10.1021/acs.jctc.6b01249", "10.1063/1.1688752"],
    },
    FunctionalInfo {
        id: 626,
        codename: "XC_MGGA_X_REGTM",
        name: "Regularized Tao and Mo exchange",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. Patra, S. Jana, and P. Samal,  J. Chem. Phys. 153, 184112 (2020)"],
        doi: &["10.1063/5.0025173"],
    },
    FunctionalInfo {
        id: 627,
        codename: "XC_MGGA_K_GEA2",
        name: "Second-order gradient expansion",
        family: Family::Mgga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. S. Kompaneets and E. S. Pavlovskii,  Zh. Eksp. Teor. Fiz. 31, 427 (1956)", "D. A. Kirznits,  Zh. Eksp. Teor. Fiz. 32, 115 (1957)"],
        doi: &[],
    },
    FunctionalInfo {
        id: 628,
        codename: "XC_MGGA_K_GEA4",
        name: "Fourth-order gradient expansion",
        family: Family::Mgga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["C. H. Hodges,  Can. J. Phys. 51, 1428–1437 (1973)"],
        doi: &["10.1139/p73-189"],
    },
    FunctionalInfo {
        id: 629,
        codename: "XC_MGGA_K_CSK1",
        name: "mGGA-rev functional by Cancio, Stewart, and Kuna (a=1)",
        family: Family::Mgga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. C. Cancio, D. Stewart, and A. Kuna,  J. Chem. Phys. 144, 084107 (2016)"],
        doi: &["10.1063/1.4942016"],
    },
    FunctionalInfo {
        id: 630,
        codename: "XC_MGGA_K_CSK4",
        name: "mGGA-rev functional by Cancio, Stewart, and Kuna (a=4)",
        family: Family::Mgga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. C. Cancio, D. Stewart, and A. Kuna,  J. Chem. Phys. 144, 084107 (2016)"],
        doi: &["10.1063/1.4942016"],
    },
    FunctionalInfo {
        id: 631,
        codename: "XC_MGGA_K_CSK_LOC1",
        name: "mGGAloc-rev functional by Cancio, Stewart, and Kuna (a=1)",
        family: Family::Mgga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. C. Cancio, D. Stewart, and A. Kuna,  J. Chem. Phys. 144, 084107 (2016)"],
        doi: &["10.1063/1.4942016"],
    },
    FunctionalInfo {
        id: 632,
        codename: "XC_MGGA_K_CSK_LOC4",
        name: "mGGAloc-rev functional by Cancio, Stewart, and Kuna (a=4)",
        family: Family::Mgga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. C. Cancio, D. Stewart, and A. Kuna,  J. Chem. Phys. 144, 084107 (2016)"],
        doi: &["10.1063/1.4942016"],
    },
    FunctionalInfo {
        id: 633,
        codename: "XC_GGA_K_LGAP_GE",
        name: "LGAP-GE by Constantin et al",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. A. Constantin, E. Fabiano, S. Śmiga, and F. Della Sala,  Phys. Rev. B 95, 115153 (2017)"],
        doi: &["10.1103/PhysRevB.95.115153"],
    },
    FunctionalInfo {
        id: 634,
        codename: "XC_MGGA_K_PC07_OPT",
        name: "Reoptimized PC07 by Mejia-Rodriguez and Trickey",
        family: Family::Mgga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["D. Mejía-Rodríguez and S. B. Trickey,  Phys. Rev. A 96, 052512 (2017)", "J. P. Perdew and L. A. Constantin,  Phys. Rev. B 75, 155109 (2007)"],
        doi: &["10.1103/PhysRevA.96.052512", "10.1103/PhysRevB.75.155109"],
    },
    FunctionalInfo {
        id: 635,
        codename: "XC_GGA_K_TFVW_OPT",
        name: "empirically optimized gamma-TFvW form",
        family: Family::Gga,
        kind: Kind::Kinetic,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. A. Espinosa Leal, A. Karpenko, M. A. Caro, and O. Lopez-Acevedo,  Phys. Chem. Chem. Phys. 17, 31463–31471 (2015)"],
        doi: &["10.1039/C5CP01211B"],
    },
    FunctionalInfo {
        id: 636,
        codename: "XC_HYB_GGA_XC_LC_BOP",
        name: "LC version of B88",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J.-W. Song, T. Hirosawa, T. Tsuneda, and K. Hirao,  J. Chem. Phys. 126, 154105 (2007)"],
        doi: &["10.1063/1.2721532"],
    },
    FunctionalInfo {
        id: 637,
        codename: "XC_HYB_GGA_XC_LC_PBEOP",
        name: "LC version of PBE",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Tawada, T. Tsuneda, S. Yanagisawa, T. Yanai, and K. Hirao,  J. Chem. Phys. 120, 8425–8433 (2004)"],
        doi: &["10.1063/1.1688752"],
    },
    FunctionalInfo {
        id: 638,
        codename: "XC_MGGA_C_KCISK",
        name: "Krieger, Chen, and Kurth",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Rey and A. Savin,  Int. J. Quantum Chem. 69, 581–590 (1998)", "J. B. Krieger, J. Chen, G. J. Iafrate, and A. Savin. Construction of An Accurate Self-interaction-corrected Correlation Energy Functional Based on An Electron Gas with A Gap, pages 463–477. Springer US, Boston, MA, 1999. URL: https://doi.org/10.1007/978-1-4615-4715-0_28, doi:10.1007/978-1-4615-4715-0_28.", "J. B. Krieger, J. Chen, and S. Kurth,  AIP Conf. Proc. 577, 48–69 (2001)", "S. Kurth, J. P. Perdew, and P. Blaha,  Int. J. Quantum Chem. 75, 889–909 (1999)", "J. Toulouse, A. Savin, and C. Adamo,  J. Chem. Phys. 117, 10465–10473 (2002)"],
        doi: &["10.1002/(SICI)1097-461X(1998)69:4<581::AID-QUA16>3.0.CO;2-2", "10.1007/978-1-4615-4715-0_28", "10.1063/1.1390178", "10.1002/(SICI)1097-461X(1999)75:4/5<889::AID-QUA54>3.0.CO;2-8", "10.1063/1.1521432"],
    },
    FunctionalInfo {
        id: 639,
        codename: "XC_HYB_GGA_XC_LC_BLYPR",
        name: "LC version of BLYP with correlation only in the short range",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["W. Ai, W.-H. Fang, and N. Q. Su,  J. Phys. Chem. Lett. 12, 1207–1213 (2021)"],
        doi: &["10.1021/acs.jpclett.0c03621"],
    },
    FunctionalInfo {
        id: 640,
        codename: "XC_HYB_GGA_XC_MCAM_B3LYP",
        name: "Modified CAM-B3LYP by Day, Nguyen and Pachter",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. N. Day, K. A. Nguyen, and R. Pachter,  J. Chem. Phys. 125, 094103 (2006)"],
        doi: &["10.1063/1.2338031"],
    },
    FunctionalInfo {
        id: 641,
        codename: "XC_LDA_X_YUKAWA",
        name: "Short-range LDA exchange with Yukawa attenuation",
        family: Family::Lda,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. Savin and H.-J. Flad,  Int. J. Quantum Chem. 56, 327 (1995)"],
        doi: &["10.1002/qua.560560417"],
    },
    FunctionalInfo {
        id: 642,
        codename: "XC_MGGA_C_R2SCAN01",
        name: "Re-regularized SCAN correlation with larger value for eta",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["N. A. W. Holzwarth, M. Torrent, J.-B. Charraud, and M. Côté,  Phys. Rev. B 105, 125144 (2022)", "J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, and J. Sun,  J. Phys. Chem. Lett. 11, 8208–8215 (2020)", "J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, and J. Sun,  J. Phys. Chem. Lett. 11, 9248–9248 (2020)"],
        doi: &["10.1103/PhysRevB.105.125144", "10.1021/acs.jpclett.0c02405", "10.1021/acs.jpclett.0c03077"],
    },
    FunctionalInfo {
        id: 643,
        codename: "XC_MGGA_C_RMGGAC",
        name: "Revised correlation energy for MGGAC exchange functional",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Jana, S. K. Behera, S. Śmiga, L. A. Constantin, and P. Samal,  New J. Phys. 23, 063007 (2021)"],
        doi: &["10.1088/1367-2630/abfd4d"],
    },
    FunctionalInfo {
        id: 644,
        codename: "XC_MGGA_X_MCML",
        name: "MCML exchange",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["K. Brown, Y. Maimaiti, K. Trepte, T. Bligaard, and J. Voss,  J. Comput. Chem. 42, 2004–2013 (2021)"],
        doi: &["10.1002/jcc.26732"],
    },
    FunctionalInfo {
        id: 645,
        codename: "XC_MGGA_X_R2SCAN01",
        name: "Re-regularized SCAN exchange by Furness et al with larger value for eta",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["N. A. W. Holzwarth, M. Torrent, J.-B. Charraud, and M. Côté,  Phys. Rev. B 105, 125144 (2022)", "J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, and J. Sun,  J. Phys. Chem. Lett. 11, 8208–8215 (2020)", "J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, and J. Sun,  J. Phys. Chem. Lett. 11, 9248–9248 (2020)"],
        doi: &["10.1103/PhysRevB.105.125144", "10.1021/acs.jpclett.0c02405", "10.1021/acs.jpclett.0c03077"],
    },
    FunctionalInfo {
        id: 646,
        codename: "XC_HYB_GGA_X_CAM_S12G",
        name: "Swart 2012 range-separated hybrid GGA exchange",
        family: Family::HybGga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. Swart,  Chem. Phys. Lett. 580, 166–171 (2013)"],
        doi: &["10.1016/j.cplett.2013.06.045"],
    },
    FunctionalInfo {
        id: 647,
        codename: "XC_HYB_GGA_X_CAM_S12H",
        name: "Swart 2012 range-separated hybrid GGA exchange",
        family: Family::HybGga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. Swart,  Chem. Phys. Lett. 580, 166–171 (2013)"],
        doi: &["10.1016/j.cplett.2013.06.045"],
    },
    FunctionalInfo {
        id: 648,
        codename: "XC_MGGA_X_RPPSCAN",
        name: "r++SCAN: rSCAN with uniform density limit and coordinate scaling behavior",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, and J. Sun,  J. Chem. Phys. 156, 034109 (2022)"],
        doi: &["10.1063/5.0073623"],
    },
    FunctionalInfo {
        id: 649,
        codename: "XC_MGGA_C_RPPSCAN",
        name: "r++SCAN: rSCAN with uniform density limit and coordinate scaling behavior",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, and J. Sun,  J. Chem. Phys. 156, 034109 (2022)"],
        doi: &["10.1063/5.0073623"],
    },
    FunctionalInfo {
        id: 650,
        codename: "XC_MGGA_X_R4SCAN",
        name: "r$^{4}$SCAN, a functional that satisfies the same exact constraints that SCAN does",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, and J. Sun,  J. Chem. Phys. 156, 034109 (2022)"],
        doi: &["10.1063/5.0073623"],
    },
    FunctionalInfo {
        id: 651,
        codename: "XC_MGGA_X_VCML",
        name: "Exchange part of VCML-rVV10 by Trepte and Voss",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["K. Trepte and J. Voss,  J. Comput. Chem. 43, 1104–1112 (2022)"],
        doi: &["10.1002/jcc.26872"],
    },
    FunctionalInfo {
        id: 652,
        codename: "XC_MGGA_XC_VCML_RVV10",
        name: "VCML-rVV10 by Trepte and Voss",
        family: Family::Mgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["K. Trepte and J. Voss,  J. Comput. Chem. 43, 1104–1112 (2022)"],
        doi: &["10.1002/jcc.26872"],
    },
    FunctionalInfo {
        id: 653,
        codename: "XC_HYB_LDA_X_ERF",
        name: "Long-range corrected functional based on short-range LDA exchange (erfc)",
        family: Family::HybLda,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. M. W. Gill, R. D. Adamson, and J. A. Pople,  Mol. Phys. 88, 1005–1009 (1996)", "J. Toulouse, A. Savin, and H.-J. Flad,  Int. J. Quantum Chem. 100, 1047–1056 (2004)", "Y. Tawada, T. Tsuneda, S. Yanagisawa, T. Yanai, and K. Hirao,  J. Chem. Phys. 120, 8425–8433 (2004)"],
        doi: &["10.1080/00268979609484488", "10.1002/qua.20259", "10.1063/1.1688752"],
    },
    FunctionalInfo {
        id: 654,
        codename: "XC_LDA_C_PW_ERF",
        name: "Short ranged correlation LDA (erfc)",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Paziani, S. Moroni, P. Gori-Giorgi, and G. B. Bachelet,  Phys. Rev. B 73, 155111 (2006)"],
        doi: &["10.1103/PhysRevB.73.155111"],
    },
    FunctionalInfo {
        id: 655,
        codename: "XC_GGA_X_PBE_ERF_GWS",
        name: "Short ranged PBE exchange (erfc)",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. Goll, H.-J. Werner, and H. Stoll,  Phys. Chem. Chem. Phys. 7, 3917–3923 (2005)", "E. Goll, H.-J. Werner, H. Stoll, T. Leininger, P. Gori-Giorgi, and A. Savin,  Chem. Phys. 329, 276–282 (2006)"],
        doi: &["10.1039/B509242F", "10.1016/j.chemphys.2006.05.020"],
    },
    FunctionalInfo {
        id: 656,
        codename: "XC_HYB_GGA_X_PBE_ERF_GWS",
        name: "Short-range PBE (GWS) exchange (erfc) + long-range exact exchange",
        family: Family::HybGga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. Goll, H.-J. Werner, and H. Stoll,  Phys. Chem. Chem. Phys. 7, 3917–3923 (2005)", "E. Goll, H.-J. Werner, H. Stoll, T. Leininger, P. Gori-Giorgi, and A. Savin,  Chem. Phys. 329, 276–282 (2006)"],
        doi: &["10.1039/B509242F", "10.1016/j.chemphys.2006.05.020"],
    },
    FunctionalInfo {
        id: 657,
        codename: "XC_GGA_C_PBE_ERF_GWS",
        name: "Short ranged PBE correlation (erfc)",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. Goll, H.-J. Werner, and H. Stoll,  Phys. Chem. Chem. Phys. 7, 3917–3923 (2005)", "E. Goll, H.-J. Werner, H. Stoll, T. Leininger, P. Gori-Giorgi, and A. Savin,  Chem. Phys. 329, 276–282 (2006)"],
        doi: &["10.1039/B509242F", "10.1016/j.chemphys.2006.05.020"],
    },
    FunctionalInfo {
        id: 658,
        codename: "XC_HYB_MGGA_XC_GAS22",
        name: "Google Accelerated Science 22",
        family: Family::HybMgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["H. Ma, A. Narayanaswamy, P. Riley, and L. Li,  Sci. Adv. 8, eabq0279 (2022)"],
        doi: &["10.1126/sciadv.abq0279"],
    },
    FunctionalInfo {
        id: 659,
        codename: "XC_HYB_MGGA_XC_R2SCANH",
        name: "r2SCANh: r2SCAN hybrid like TPSSh with 10% exact exchange",
        family: Family::HybMgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. Bursch, H. Neugebauer, S. Ehlert, and S. Grimme,  J. Chem. Phys. 156, 134105 (2022)"],
        doi: &["10.1063/5.0086040"],
    },
    FunctionalInfo {
        id: 660,
        codename: "XC_HYB_MGGA_XC_R2SCAN0",
        name: "r2SCAN0: r2SCAN hybrid like PBE0 with 25% exact exchange",
        family: Family::HybMgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. Bursch, H. Neugebauer, S. Ehlert, and S. Grimme,  J. Chem. Phys. 156, 134105 (2022)"],
        doi: &["10.1063/5.0086040"],
    },
    FunctionalInfo {
        id: 661,
        codename: "XC_HYB_MGGA_XC_R2SCAN50",
        name: "r2SCAN50: r2SCAN hybrid like PBE50 with 50% exact exchange",
        family: Family::HybMgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. Bursch, H. Neugebauer, S. Ehlert, and S. Grimme,  J. Chem. Phys. 156, 134105 (2022)"],
        doi: &["10.1063/5.0086040"],
    },
    FunctionalInfo {
        id: 662,
        codename: "XC_HYB_MGGA_X_WR2SCAN",
        name: "Range-separated re-regularized SCAN exchange by Wittmann et al",
        family: Family::HybMgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["L. Wittmann, H. Neugebauer, S. Grimme, and M. Bursch,  J. Chem. Phys. 159, 224103 (2023)"],
        doi: &["10.1063/5.0174988"],
    },
    FunctionalInfo {
        id: 681,
        codename: "XC_HYB_GGA_XC_CAM_PBEH",
        name: "CAM hybrid screened exchange PBE version",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["W. Chen, G. Miceli, G.-M. Rignanese, and A. Pasquarello,  Phys. Rev. Mater. 2, 073803 (2018)"],
        doi: &["10.1103/PhysRevMaterials.2.073803"],
    },
    FunctionalInfo {
        id: 682,
        codename: "XC_HYB_GGA_XC_CAMY_PBEH",
        name: "CAMY hybrid screened exchange PBE version",
        family: Family::HybGga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["W. Chen, G. Miceli, G.-M. Rignanese, and A. Pasquarello,  Phys. Rev. Mater. 2, 073803 (2018)"],
        doi: &["10.1103/PhysRevMaterials.2.073803"],
    },
    FunctionalInfo {
        id: 683,
        codename: "XC_LDA_C_UPW92",
        name: "Ruggeri, Rios, and Alavi unrestricted fit",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. Ruggeri, P. L. Ríos, and A. Alavi,  Phys. Rev. B 98, 161105 (2018)"],
        doi: &["10.1103/PhysRevB.98.161105"],
    },
    FunctionalInfo {
        id: 684,
        codename: "XC_LDA_C_RPW92",
        name: "Ruggeri, Rios, and Alavi restricted fit",
        family: Family::Lda,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["M. Ruggeri, P. L. Ríos, and A. Alavi,  Phys. Rev. B 98, 161105 (2018)"],
        doi: &["10.1103/PhysRevB.98.161105"],
    },
    FunctionalInfo {
        id: 685,
        codename: "XC_MGGA_X_TLDA",
        name: "LDA-type exchange with tau-dependent potential",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["F. G. Eich and M. Hellgren,  J. Chem. Phys. 141, 224107 (2014)"],
        doi: &["10.1063/1.4903273"],
    },
    FunctionalInfo {
        id: 686,
        codename: "XC_MGGA_X_EDMGGA",
        name: "Tao 2001",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Tao,  J. Chem. Phys. 115, 3519–3530 (2001)"],
        doi: &["10.1063/1.1388047"],
    },
    FunctionalInfo {
        id: 687,
        codename: "XC_MGGA_X_GDME_NV",
        name: "Generalized density-matrix with a=1/2",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. W. Negele and D. Vautherin,  Phys. Rev. C 5, 1472–1493 (1972)", "R. M. Koehl, G. K. Odom, and G. E. Scuseria,  Mol. Phys. 87, 835–843 (1996)"],
        doi: &["10.1103/PhysRevC.5.1472", "10.1080/00268979600100561"],
    },
    FunctionalInfo {
        id: 688,
        codename: "XC_MGGA_X_RLDA",
        name: "Reparametrized local-density approximation",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["X. Campi and A. Bouyssy,  Phys. Lett. B 73, 263–266 (1978)", "R. M. Koehl, G. K. Odom, and G. E. Scuseria,  Mol. Phys. 87, 835–843 (1996)"],
        doi: &["10.1016/0370-2693(78)90509-9", "10.1080/00268979600100561"],
    },
    FunctionalInfo {
        id: 689,
        codename: "XC_MGGA_X_GDME_0",
        name: "Generalized density-matrix with a=0",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. M. Koehl, G. K. Odom, and G. E. Scuseria,  Mol. Phys. 87, 835–843 (1996)"],
        doi: &["10.1080/00268979600100561"],
    },
    FunctionalInfo {
        id: 690,
        codename: "XC_MGGA_X_GDME_KOS",
        name: "Generalized density-matrix with a=0.00638",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. M. Koehl, G. K. Odom, and G. E. Scuseria,  Mol. Phys. 87, 835–843 (1996)"],
        doi: &["10.1080/00268979600100561"],
    },
    FunctionalInfo {
        id: 691,
        codename: "XC_MGGA_X_GDME_VT",
        name: "Varied-terms (VT) mGGA of Koehl, Odom, and Scuseria",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["R. M. Koehl, G. K. Odom, and G. E. Scuseria,  Mol. Phys. 87, 835–843 (1996)"],
        doi: &["10.1080/00268979600100561"],
    },
    FunctionalInfo {
        id: 692,
        codename: "XC_LDA_X_SLOC",
        name: "simple local model for Slater potential",
        family: Family::Lda,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["K. Finzel and A. I. Baranov,  Int. J. Quantum Chem. 117, 40–47 (2017)"],
        doi: &["10.1002/qua.25312"],
    },
    FunctionalInfo {
        id: 693,
        codename: "XC_MGGA_X_REVTM",
        name: "revised Tao and Mo 2016 exchange",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Jana, K. Sharma, and P. Samal,  J. Phys. Chem. A 123, 6356–6369 (2019)"],
        doi: &["10.1021/acs.jpca.9b02921"],
    },
    FunctionalInfo {
        id: 694,
        codename: "XC_MGGA_C_REVTM",
        name: "revised Tao and Mo 2016 exchange",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Jana, K. Sharma, and P. Samal,  J. Phys. Chem. A 123, 6356–6369 (2019)"],
        doi: &["10.1021/acs.jpca.9b02921"],
    },
    FunctionalInfo {
        id: 695,
        codename: "XC_HYB_MGGA_XC_EDMGGAH",
        name: "EDMGGA hybrid",
        family: Family::HybMgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Tao,  J. Chem. Phys. 116, 2335–2337 (2002)"],
        doi: &["10.1063/1.1447882"],
    },
    FunctionalInfo {
        id: 696,
        codename: "XC_MGGA_X_MBRXC_BG",
        name: "Modified Becke-Roussel for band gaps - cuspless hole",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["B. Patra, S. Jana, L. A. Constantin, and P. Samal,  Phys. Rev. B 100, 045147 (2019)"],
        doi: &["10.1103/PhysRevB.100.045147"],
    },
    FunctionalInfo {
        id: 697,
        codename: "XC_MGGA_X_MBRXH_BG",
        name: "Modified Becke-Roussel for band gaps - hydrogen hole",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["B. Patra, S. Jana, L. A. Constantin, and P. Samal,  Phys. Rev. B 100, 045147 (2019)"],
        doi: &["10.1103/PhysRevB.100.045147"],
    },
    FunctionalInfo {
        id: 698,
        codename: "XC_MGGA_X_HLTA",
        name: "Half-and-half meta-LDAized LDA exchange by Lehtola and Marques",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Lehtola and M. A. L. Marques,  J. Chem. Theory Comput. 17, 943–948 (2021)"],
        doi: &["10.1021/acs.jctc.0c01147"],
    },
    FunctionalInfo {
        id: 699,
        codename: "XC_MGGA_C_HLTAPW",
        name: "Half-and-half meta-LDAized PW correlation by Lehtola and Marques",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Lehtola and M. A. L. Marques,  J. Chem. Theory Comput. 17, 943–948 (2021)"],
        doi: &["10.1021/acs.jctc.0c01147"],
    },
    FunctionalInfo {
        id: 700,
        codename: "XC_MGGA_X_SCANL",
        name: "Deorbitalized SCAN (SCAN-L) exchange",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["D. Mejía-Rodríguez and S. B. Trickey,  Phys. Rev. A 96, 052512 (2017)", "D. Mejía-Rodríguez and S. B. Trickey,  Phys. Rev. B 98, 115161 (2018)", "J. Sun, A. Ruzsinszky, and J. P. Perdew,  Phys. Rev. Lett. 115, 036402 (2015)"],
        doi: &["10.1103/PhysRevA.96.052512", "10.1103/PhysRevB.98.115161", "10.1103/PhysRevLett.115.036402"],
    },
    FunctionalInfo {
        id: 701,
        codename: "XC_MGGA_X_REVSCANL",
        name: "Deorbitalized revised SCAN (revSCAN-L) exchange",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["D. Mejía-Rodríguez and S. B. Trickey,  Phys. Rev. A 96, 052512 (2017)", "D. Mejía-Rodríguez and S. B. Trickey,  Phys. Rev. B 98, 115161 (2018)", "P. D. Mezei, G. I. Csonka, and M. Kállay,  J. Chem. Theory Comput. 14, 2469–2479 (2018)"],
        doi: &["10.1103/PhysRevA.96.052512", "10.1103/PhysRevB.98.115161", "10.1021/acs.jctc.8b00072"],
    },
    FunctionalInfo {
        id: 702,
        codename: "XC_MGGA_C_SCANL",
        name: "Deorbitalized SCAN (SCAN-L) correlation",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["D. Mejía-Rodríguez and S. B. Trickey,  Phys. Rev. A 96, 052512 (2017)", "D. Mejía-Rodríguez and S. B. Trickey,  Phys. Rev. B 98, 115161 (2018)", "J. Sun, A. Ruzsinszky, and J. P. Perdew,  Phys. Rev. Lett. 115, 036402 (2015)"],
        doi: &["10.1103/PhysRevA.96.052512", "10.1103/PhysRevB.98.115161", "10.1103/PhysRevLett.115.036402"],
    },
    FunctionalInfo {
        id: 703,
        codename: "XC_MGGA_C_SCANL_RVV10",
        name: "SCAN-L + rVV10 correlation",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["D. Mejía-Rodríguez and S. B. Trickey,  Phys. Rev. A 96, 052512 (2017)", "D. Mejía-Rodríguez and S. B. Trickey,  Phys. Rev. B 98, 115161 (2018)", "H. Peng, Z.-H. Yang, J. P. Perdew, and J. Sun,  Phys. Rev. X 6, 041005 (2016)"],
        doi: &["10.1103/PhysRevA.96.052512", "10.1103/PhysRevB.98.115161", "10.1103/PhysRevX.6.041005"],
    },
    FunctionalInfo {
        id: 704,
        codename: "XC_MGGA_C_SCANL_VV10",
        name: "SCAN-L + VV10 correlation",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["D. Mejía-Rodríguez and S. B. Trickey,  Phys. Rev. A 96, 052512 (2017)", "D. Mejía-Rodríguez and S. B. Trickey,  Phys. Rev. B 98, 115161 (2018)", "J. G. Brandenburg, J. E. Bates, J. Sun, and J. P. Perdew,  Phys. Rev. B 94, 115144 (2016)"],
        doi: &["10.1103/PhysRevA.96.052512", "10.1103/PhysRevB.98.115161", "10.1103/PhysRevB.94.115144"],
    },
    FunctionalInfo {
        id: 705,
        codename: "XC_HYB_MGGA_X_JS18",
        name: "Jana and Samal 2018, screened range-separated TM exchange",
        family: Family::HybMgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Jana and P. Samal,  Phys. Chem. Chem. Phys. 20, 8999–9005 (2018)"],
        doi: &["10.1039/C8CP00333E"],
    },
    FunctionalInfo {
        id: 706,
        codename: "XC_HYB_MGGA_X_PJS18",
        name: "Patra, Jana and Samal 2018, screened range-separated TM exchange",
        family: Family::HybMgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["B. Patra, S. Jana, and P. Samal,  Phys. Chem. Chem. Phys. 20, 8991–8998 (2018)"],
        doi: &["10.1039/C8CP00717A"],
    },
    FunctionalInfo {
        id: 707,
        codename: "XC_MGGA_X_TASK",
        name: "TASK exchange of Aschebrock and Kuemmel",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. Aschebrock and S. Kümmel,  Phys. Rev. Res. 1, 033082 (2019)"],
        doi: &["10.1103/PhysRevResearch.1.033082"],
    },
    FunctionalInfo {
        id: 711,
        codename: "XC_MGGA_X_MGGAC",
        name: "MGGAC exchange of Patra et al",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["B. Patra, S. Jana, L. A. Constantin, and P. Samal,  Phys. Rev. B 100, 155140 (2019)"],
        doi: &["10.1103/PhysRevB.100.155140"],
    },
    FunctionalInfo {
        id: 712,
        codename: "XC_GGA_C_MGGAC",
        name: "beta fitted to LC20 to be used with MGGAC",
        family: Family::Gga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["B. Patra, S. Jana, L. A. Constantin, and P. Samal,  Phys. Rev. B 100, 155140 (2019)"],
        doi: &["10.1103/PhysRevB.100.155140"],
    },
    FunctionalInfo {
        id: 716,
        codename: "XC_MGGA_X_MBR",
        name: "modified Becke-Roussel by Patra et al",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["A. Patra, S. Jana, H. Myneni, and P. Samal,  Phys. Chem. Chem. Phys. 21, 19639–19650 (2019)"],
        doi: &["10.1039/C9CP03356D"],
    },
    FunctionalInfo {
        id: 718,
        codename: "XC_MGGA_X_R2SCANL",
        name: "Deorbitalized re-regularized SCAN (r2SCAN-L) exchange",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["D. Mejía-Rodríguez and S. B. Trickey,  Phys. Rev. B 102, 121109 (2020)", "J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, and J. Sun,  J. Phys. Chem. Lett. 11, 8208–8215 (2020)", "J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, and J. Sun,  J. Phys. Chem. Lett. 11, 9248–9248 (2020)"],
        doi: &["10.1103/PhysRevB.102.121109", "10.1021/acs.jpclett.0c02405", "10.1021/acs.jpclett.0c03077"],
    },
    FunctionalInfo {
        id: 719,
        codename: "XC_MGGA_C_R2SCANL",
        name: "Deorbitalized re-regularized SCAN (r2SCAN-L) correlation",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["D. Mejía-Rodríguez and S. B. Trickey,  Phys. Rev. B 102, 121109 (2020)", "J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, and J. Sun,  J. Phys. Chem. Lett. 11, 8208–8215 (2020)", "J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, and J. Sun,  J. Phys. Chem. Lett. 11, 9248–9248 (2020)"],
        doi: &["10.1103/PhysRevB.102.121109", "10.1021/acs.jpclett.0c02405", "10.1021/acs.jpclett.0c03077"],
    },
    FunctionalInfo {
        id: 720,
        codename: "XC_HYB_MGGA_XC_LC_TMLYP",
        name: "Long-range corrected TM-LYP by Jana et al",
        family: Family::HybMgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["S. Jana, B. Patra, H. Myneni, and P. Samal,  Chem. Phys. Lett. 713, 1–9 (2018)"],
        doi: &["10.1016/j.cplett.2018.10.007"],
    },
    FunctionalInfo {
        id: 724,
        codename: "XC_MGGA_X_MTASK",
        name: "modified TASK exchange",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["B. Neupane, H. Tang, N. K. Nepal, S. Adhikari, and A. Ruzsinszky,  Phys. Rev. Mater. 5, 063803 (2021)"],
        doi: &["10.1103/PhysRevMaterials.5.063803"],
    },
    FunctionalInfo {
        id: 734,
        codename: "XC_GGA_X_Q1D",
        name: "Functional for quasi-1D systems",
        family: Family::Gga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["V. Urso and L. A. Constantin,  Eur. Phys. J. B 94, 147 (2021)"],
        doi: &["10.1140/epjb/s10051-021-00159-y"],
    },
    FunctionalInfo {
        id: 735,
        codename: "XC_MGGA_X_KTBM_0",
        name: "KTBM learned exchange - 0",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Kovács, F. Tran, P. Blaha, and G. K. H. Madsen,  J. Chem. Phys. 157, 094110 (2022)"],
        doi: &["10.1063/5.0098787"],
    },
    FunctionalInfo {
        id: 736,
        codename: "XC_MGGA_X_KTBM_1",
        name: "KTBM learned exchange - 1",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Kovács, F. Tran, P. Blaha, and G. K. H. Madsen,  J. Chem. Phys. 157, 094110 (2022)"],
        doi: &["10.1063/5.0098787"],
    },
    FunctionalInfo {
        id: 737,
        codename: "XC_MGGA_X_KTBM_2",
        name: "KTBM learned exchange - 2",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Kovács, F. Tran, P. Blaha, and G. K. H. Madsen,  J. Chem. Phys. 157, 094110 (2022)"],
        doi: &["10.1063/5.0098787"],
    },
    FunctionalInfo {
        id: 738,
        codename: "XC_MGGA_X_KTBM_3",
        name: "KTBM learned exchange - 3",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Kovács, F. Tran, P. Blaha, and G. K. H. Madsen,  J. Chem. Phys. 157, 094110 (2022)"],
        doi: &["10.1063/5.0098787"],
    },
    FunctionalInfo {
        id: 739,
        codename: "XC_MGGA_X_KTBM_4",
        name: "KTBM learned exchange - 4",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Kovács, F. Tran, P. Blaha, and G. K. H. Madsen,  J. Chem. Phys. 157, 094110 (2022)"],
        doi: &["10.1063/5.0098787"],
    },
    FunctionalInfo {
        id: 740,
        codename: "XC_MGGA_X_KTBM_5",
        name: "KTBM learned exchange - 5",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Kovács, F. Tran, P. Blaha, and G. K. H. Madsen,  J. Chem. Phys. 157, 094110 (2022)"],
        doi: &["10.1063/5.0098787"],
    },
    FunctionalInfo {
        id: 741,
        codename: "XC_MGGA_X_KTBM_6",
        name: "KTBM learned exchange - 6",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Kovács, F. Tran, P. Blaha, and G. K. H. Madsen,  J. Chem. Phys. 157, 094110 (2022)"],
        doi: &["10.1063/5.0098787"],
    },
    FunctionalInfo {
        id: 742,
        codename: "XC_MGGA_X_KTBM_7",
        name: "KTBM learned exchange - 7",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Kovács, F. Tran, P. Blaha, and G. K. H. Madsen,  J. Chem. Phys. 157, 094110 (2022)"],
        doi: &["10.1063/5.0098787"],
    },
    FunctionalInfo {
        id: 743,
        codename: "XC_MGGA_X_KTBM_8",
        name: "KTBM learned exchange - 8",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Kovács, F. Tran, P. Blaha, and G. K. H. Madsen,  J. Chem. Phys. 157, 094110 (2022)"],
        doi: &["10.1063/5.0098787"],
    },
    FunctionalInfo {
        id: 744,
        codename: "XC_MGGA_X_KTBM_9",
        name: "KTBM learned exchange - 9",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Kovács, F. Tran, P. Blaha, and G. K. H. Madsen,  J. Chem. Phys. 157, 094110 (2022)"],
        doi: &["10.1063/5.0098787"],
    },
    FunctionalInfo {
        id: 745,
        codename: "XC_MGGA_X_KTBM_10",
        name: "KTBM learned exchange - 10",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Kovács, F. Tran, P. Blaha, and G. K. H. Madsen,  J. Chem. Phys. 157, 094110 (2022)"],
        doi: &["10.1063/5.0098787"],
    },
    FunctionalInfo {
        id: 746,
        codename: "XC_MGGA_X_KTBM_11",
        name: "KTBM learned exchange - 11",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Kovács, F. Tran, P. Blaha, and G. K. H. Madsen,  J. Chem. Phys. 157, 094110 (2022)"],
        doi: &["10.1063/5.0098787"],
    },
    FunctionalInfo {
        id: 747,
        codename: "XC_MGGA_X_KTBM_12",
        name: "KTBM learned exchange - 12",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Kovács, F. Tran, P. Blaha, and G. K. H. Madsen,  J. Chem. Phys. 157, 094110 (2022)"],
        doi: &["10.1063/5.0098787"],
    },
    FunctionalInfo {
        id: 748,
        codename: "XC_MGGA_X_KTBM_13",
        name: "KTBM learned exchange - 13",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Kovács, F. Tran, P. Blaha, and G. K. H. Madsen,  J. Chem. Phys. 157, 094110 (2022)"],
        doi: &["10.1063/5.0098787"],
    },
    FunctionalInfo {
        id: 749,
        codename: "XC_MGGA_X_KTBM_14",
        name: "KTBM learned exchange - 14",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Kovács, F. Tran, P. Blaha, and G. K. H. Madsen,  J. Chem. Phys. 157, 094110 (2022)"],
        doi: &["10.1063/5.0098787"],
    },
    FunctionalInfo {
        id: 750,
        codename: "XC_MGGA_X_KTBM_15",
        name: "KTBM learned exchange - 15",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Kovács, F. Tran, P. Blaha, and G. K. H. Madsen,  J. Chem. Phys. 157, 094110 (2022)"],
        doi: &["10.1063/5.0098787"],
    },
    FunctionalInfo {
        id: 751,
        codename: "XC_MGGA_X_KTBM_16",
        name: "KTBM learned exchange - 16",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Kovács, F. Tran, P. Blaha, and G. K. H. Madsen,  J. Chem. Phys. 157, 094110 (2022)"],
        doi: &["10.1063/5.0098787"],
    },
    FunctionalInfo {
        id: 752,
        codename: "XC_MGGA_X_KTBM_17",
        name: "KTBM learned exchange - 17",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Kovács, F. Tran, P. Blaha, and G. K. H. Madsen,  J. Chem. Phys. 157, 094110 (2022)"],
        doi: &["10.1063/5.0098787"],
    },
    FunctionalInfo {
        id: 753,
        codename: "XC_MGGA_X_KTBM_18",
        name: "KTBM learned exchange - 18",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Kovács, F. Tran, P. Blaha, and G. K. H. Madsen,  J. Chem. Phys. 157, 094110 (2022)"],
        doi: &["10.1063/5.0098787"],
    },
    FunctionalInfo {
        id: 754,
        codename: "XC_MGGA_X_KTBM_19",
        name: "KTBM learned exchange - 19",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Kovács, F. Tran, P. Blaha, and G. K. H. Madsen,  J. Chem. Phys. 157, 094110 (2022)"],
        doi: &["10.1063/5.0098787"],
    },
    FunctionalInfo {
        id: 755,
        codename: "XC_MGGA_X_KTBM_20",
        name: "KTBM learned exchange - 20",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Kovács, F. Tran, P. Blaha, and G. K. H. Madsen,  J. Chem. Phys. 157, 094110 (2022)"],
        doi: &["10.1063/5.0098787"],
    },
    FunctionalInfo {
        id: 756,
        codename: "XC_MGGA_X_KTBM_21",
        name: "KTBM learned exchange - 21",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Kovács, F. Tran, P. Blaha, and G. K. H. Madsen,  J. Chem. Phys. 157, 094110 (2022)"],
        doi: &["10.1063/5.0098787"],
    },
    FunctionalInfo {
        id: 757,
        codename: "XC_MGGA_X_KTBM_22",
        name: "KTBM learned exchange - 22",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Kovács, F. Tran, P. Blaha, and G. K. H. Madsen,  J. Chem. Phys. 157, 094110 (2022)"],
        doi: &["10.1063/5.0098787"],
    },
    FunctionalInfo {
        id: 758,
        codename: "XC_MGGA_X_KTBM_23",
        name: "KTBM learned exchange - 23",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Kovács, F. Tran, P. Blaha, and G. K. H. Madsen,  J. Chem. Phys. 157, 094110 (2022)"],
        doi: &["10.1063/5.0098787"],
    },
    FunctionalInfo {
        id: 759,
        codename: "XC_MGGA_X_KTBM_24",
        name: "KTBM learned exchange - 24",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Kovács, F. Tran, P. Blaha, and G. K. H. Madsen,  J. Chem. Phys. 157, 094110 (2022)"],
        doi: &["10.1063/5.0098787"],
    },
    FunctionalInfo {
        id: 760,
        codename: "XC_MGGA_X_KTBM_GAP",
        name: "KTBM learned exchange - GAP",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["P. Kovács, F. Tran, P. Blaha, and G. K. H. Madsen,  J. Chem. Phys. 157, 094110 (2022)"],
        doi: &["10.1063/5.0098787"],
    },
    FunctionalInfo {
        id: 761,
        codename: "XC_MGGA_X_MSPBEL",
        name: "MS-PBEl, a PBE-like meta-GGA exchange",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. W. F. Smeets, J. Voss, and G.-J. Kroes,  J. Phys. Chem. A 123, 5395–5406 (2019)"],
        doi: &["10.1021/acs.jpca.9b02914"],
    },
    FunctionalInfo {
        id: 762,
        codename: "XC_MGGA_X_RMSPBEL",
        name: "regularized MS-PBEl",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Cai, R. Michiels, F. De Luca, E. Neyts, X. Tu, A. Bogaerts, and N. Gerrits,  J. Phys. Chem. C 128, 8611–8620 (2024)"],
        doi: &["10.1021/acs.jpcc.4c01110"],
    },
    FunctionalInfo {
        id: 763,
        codename: "XC_MGGA_X_MSRPBEL",
        name: "MS-RPBEl, a RPBE-like meta-GGA exchange",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. W. F. Smeets, J. Voss, and G.-J. Kroes,  J. Phys. Chem. A 123, 5395–5406 (2019)"],
        doi: &["10.1021/acs.jpca.9b02914"],
    },
    FunctionalInfo {
        id: 764,
        codename: "XC_MGGA_X_RMSRPBEL",
        name: "regularized MS-RPBEl",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Cai, R. Michiels, F. De Luca, E. Neyts, X. Tu, A. Bogaerts, and N. Gerrits,  J. Phys. Chem. C 128, 8611–8620 (2024)"],
        doi: &["10.1021/acs.jpcc.4c01110"],
    },
    FunctionalInfo {
        id: 765,
        codename: "XC_MGGA_X_MSB86BL",
        name: "MS-B86bl, a B86b-like meta-GGA exchange",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["E. W. F. Smeets, J. Voss, and G.-J. Kroes,  J. Phys. Chem. A 123, 5395–5406 (2019)"],
        doi: &["10.1021/acs.jpca.9b02914"],
    },
    FunctionalInfo {
        id: 766,
        codename: "XC_MGGA_X_RMSB86BL",
        name: "regularized MS-B86bl",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["Y. Cai, R. Michiels, F. De Luca, E. Neyts, X. Tu, A. Bogaerts, and N. Gerrits,  J. Phys. Chem. C 128, 8611–8620 (2024)"],
        doi: &["10.1021/acs.jpcc.4c01110"],
    },
    FunctionalInfo {
        id: 767,
        codename: "XC_HYB_MGGA_X_PI_M06_2X_DL",
        name: "Dispersionless physically-informed Minnesota M06-2X hybrid exchange functional",
        family: Family::HybMgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. V. Losev, I. D. Ivanov, I. S. Gerasimov, N. V. Krivoshchapov, and M. G. Medvedev,  J. Phys. Chem. A 128, 10921–10928 (2024)"],
        doi: &["10.1021/acs.jpca.4c05085"],
    },
    FunctionalInfo {
        id: 768,
        codename: "XC_MGGA_C_PI_M06_2X_DL",
        name: "Dispersionless physically-informed Minnesota M06-2X correlation functional",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. V. Losev, I. D. Ivanov, I. S. Gerasimov, N. V. Krivoshchapov, and M. G. Medvedev,  J. Phys. Chem. A 128, 10921–10928 (2024)"],
        doi: &["10.1021/acs.jpca.4c05085"],
    },
    FunctionalInfo {
        id: 769,
        codename: "XC_HYB_MGGA_X_PI_M06_2X",
        name: "Physically-informed Minnesota M06-2X hybrid exchange functional",
        family: Family::HybMgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. V. Losev, I. D. Ivanov, I. S. Gerasimov, N. V. Krivoshchapov, and M. G. Medvedev,  J. Phys. Chem. A 128, 10921–10928 (2024)"],
        doi: &["10.1021/acs.jpca.4c05085"],
    },
    FunctionalInfo {
        id: 770,
        codename: "XC_MGGA_C_PI_M06_2X",
        name: "Physically-informed Minnesota M06-2X correlation functional",
        family: Family::Mgga,
        kind: Kind::Correlation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["T. V. Losev, I. D. Ivanov, I. S. Gerasimov, N. V. Krivoshchapov, and M. G. Medvedev,  J. Phys. Chem. A 128, 10921–10928 (2024)"],
        doi: &["10.1021/acs.jpca.4c05085"],
    },
    FunctionalInfo {
        id: 771,
        codename: "XC_HYB_MGGA_XC_COACH",
        name: "COACH exchange-correlation functional",
        family: Family::HybMgga,
        kind: Kind::ExchangeCorrelation,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["J. Liang and M. Head-Gordon. Reaching for the performance limit of hybrid density functional theory for molecular chemistry. 2026. URL: https://arxiv.org/abs/2603.23466, arXiv:2603.23466."],
        doi: &[],
    },
    FunctionalInfo {
        id: 772,
        codename: "XC_MGGA_X_SREGTM_V1",
        name: "Simplified regularized Tao-Mo exchange (v1)",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["H. Francisco, A. C. Cancio, and S. B. Trickey,  J. Chem. Phys. 159, 214102 (2023)"],
        doi: &["10.1063/5.0167868"],
    },
    FunctionalInfo {
        id: 773,
        codename: "XC_MGGA_X_SREGTM_V2",
        name: "Simplified regularized Tao-Mo exchange (v2)",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["H. Francisco, A. C. Cancio, and S. B. Trickey,  J. Chem. Phys. 159, 214102 (2023)"],
        doi: &["10.1063/5.0167868"],
    },
    FunctionalInfo {
        id: 774,
        codename: "XC_MGGA_X_SREGTM_V3",
        name: "Simplified regularized Tao-Mo exchange (v3)",
        family: Family::Mgga,
        kind: Kind::Exchange,
        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },
        references: &["H. Francisco, A. C. Cancio, and S. B. Trickey,  J. Chem. Phys. 159, 214102 (2023)"],
        doi: &["10.1063/5.0167868"],
    },
];

/// Fast O(log N) lookup by LibXC functional ID
pub fn lookup_info_by_id(id: i32) -> Option<&'static FunctionalInfo> {
    match ALL_FUNCTIONALS.binary_search_by_key(&id, |f| f.id) {
        Ok(idx) => Some(&ALL_FUNCTIONALS[idx]),
        Err(_) => None,
    }
}

/// Fast lookup by LibXC functional codename (e.g. "XC_GGA_X_PBE" or "gga_x_pbe")
pub fn lookup_info_by_name(name: &str) -> Option<&'static FunctionalInfo> {
    let target = if name.starts_with("XC_") || name.starts_with("xc_") {
        name.to_ascii_uppercase()
    } else {
        format!("XC_{}", name.to_ascii_uppercase())
    };

    ALL_FUNCTIONALS.iter().find(|f| f.codename == target)
}
