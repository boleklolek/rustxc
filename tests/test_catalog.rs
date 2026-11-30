use rustxc::prelude::*;

#[test]
fn test_catalog_completeness() {
    // Verify all 702 functionals are present
    assert_eq!(ALL_FUNCTIONALS.len(), 702);

    // Verify lookup by ID for various families
    let f1 = lookup_info_by_id(1).expect("XC_LDA_X should exist");
    assert_eq!(f1.id, 1);
    assert_eq!(f1.codename, "XC_LDA_X");
    assert_eq!(f1.family, Family::Lda);
    assert_eq!(f1.kind, Kind::Exchange);

    let f101 = lookup_info_by_id(101).expect("XC_GGA_X_PBE should exist");
    assert_eq!(f101.id, 101);
    assert_eq!(f101.codename, "XC_GGA_X_PBE");
    assert_eq!(f101.family, Family::Gga);

    let f402 = lookup_info_by_id(402).expect("XC_HYB_GGA_XC_B3LYP should exist");
    assert_eq!(f402.id, 402);
    assert_eq!(f402.codename, "XC_HYB_GGA_XC_B3LYP");
    assert_eq!(f402.family, Family::HybGga);

    let f497 = lookup_info_by_id(497).expect("XC_MGGA_X_R2SCAN should exist");
    assert_eq!(f497.id, 497);
    assert_eq!(f497.codename, "XC_MGGA_X_R2SCAN");
    assert_eq!(f497.family, Family::Mgga);

    // Test lookup by name (case-insensitive and with or without XC_ prefix)
    let pbe_by_name = lookup_info_by_name("gga_x_pbe").expect("gga_x_pbe should be found");
    assert_eq!(pbe_by_name.id, 101);

    let pbe_by_full_name = lookup_info_by_name("XC_GGA_X_PBE").expect("XC_GGA_X_PBE should be found");
    assert_eq!(pbe_by_full_name.id, 101);

    let scan_by_name = lookup_info_by_name("mgga_x_r2scan").expect("mgga_x_r2scan should be found");
    assert_eq!(scan_by_name.id, 497);
}

#[test]
fn test_all_ids_sorted_and_unique() {
    for i in 1..ALL_FUNCTIONALS.len() {
        assert!(
            ALL_FUNCTIONALS[i].id > ALL_FUNCTIONALS[i - 1].id,
            "IDs must be strictly ascending: {} vs {}",
            ALL_FUNCTIONALS[i].id,
            ALL_FUNCTIONALS[i - 1].id
        );
    }
}
