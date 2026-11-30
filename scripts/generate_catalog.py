#!/usr/bin/env python3
import json
import re
import os

def main():
    srcdir = '/tmp/libxc-src/src'
    docs_file = os.path.join(srcdir, 'libxc_docs.json')
    refs_file = os.path.join(srcdir, 'references.c')

    with open(docs_file) as f:
        all_infos = json.load(f)

    with open(refs_file) as f:
        refs_content = f.read()

    # Parse references: func_reference_type xc_ref_... = { "cit", "doi", ... }
    ref_map = {}
    for m in re.finditer(r'func_reference_type\s+(xc_ref_\w+)\s*=\s*\{\s*\"([^\"]*)\",\s*\"([^\"]*)\"', refs_content):
        name = m.group(1).replace('xc_ref_', '')
        cit = m.group(2).replace('\\', '\\\\').replace('"', '\\"')
        doi = m.group(3).replace('\\', '\\\\').replace('"', '\\"')
        ref_map[name] = (cit, doi)

    sorted_funcs = sorted(all_infos.values(), key=lambda item: item["number"])
    print(f"Total functionals to generate: {len(sorted_funcs)}")

    out_lines = []
    out_lines.append("//! Automatically generated complete catalog of all 702 functionals in LibXC 7.1.2\n")
    out_lines.append("use crate::types::{DerivativeFlags, Family, FunctionalInfo, Kind};\n\n")

    # Generate constants module
    out_lines.append("pub mod ids {")
    for f in sorted_funcs:
        codename_upper = "XC_" + f["codename"].upper()
        # Clean up description for doc comment
        desc = f["description"].replace('\n', ' ')
        num = f["number"]
        out_lines.append(f"    /// {desc}")
        out_lines.append(f"    pub const {codename_upper}: i32 = {num};")
    out_lines.append("}\n")

    # Generate ALL_FUNCTIONALS static array
    out_lines.append(f"pub static ALL_FUNCTIONALS: [FunctionalInfo; {len(sorted_funcs)}] = [")
    for f in sorted_funcs:
        num = f["number"]
        codename = "XC_" + f["codename"].upper()
        name = f["description"].replace('\\', '\\\\').replace('"', '\\"')

        # Family mapping
        fam_str = f["family"]
        if fam_str == "XC_FAMILY_LDA":
            family = "Family::Lda"
        elif fam_str == "XC_FAMILY_GGA":
            family = "Family::Gga"
        elif fam_str == "XC_FAMILY_HYB_GGA":
            family = "Family::HybGga"
        elif fam_str == "XC_FAMILY_MGGA":
            family = "Family::Mgga"
        elif fam_str == "XC_FAMILY_HYB_MGGA":
            family = "Family::HybMgga"
        else:
            family = "Family::Gga"

        # Kind mapping
        kind_str = f["kind"]
        if kind_str == "XC_EXCHANGE":
            kind = "Kind::Exchange"
        elif kind_str == "XC_CORRELATION":
            kind = "Kind::Correlation"
        elif kind_str == "XC_EXCHANGE_CORRELATION":
            kind = "Kind::ExchangeCorrelation"
        elif kind_str == "XC_KINETIC":
            kind = "Kind::Kinetic"
        else:
            kind = "Kind::Exchange"

        # References
        cit_list = []
        doi_list = []
        for r_entry in f.get("references", []):
            # References are comma separated in the array e.g. "Dirac1930_376, NULL, ..."
            for token in r_entry.split(","):
                token = token.strip()
                if token and token != "NULL" and token in ref_map:
                    cit, doi = ref_map[token]
                    cit_list.append(f'"{cit}"')
                    if doi:
                        doi_list.append(f'"{doi}"')

        cits_str = ", ".join(cit_list)
        dois_str = ", ".join(doi_list)

        out_lines.append("    FunctionalInfo {")
        out_lines.append(f"        id: {num},")
        out_lines.append(f'        codename: "{codename}",')
        out_lines.append(f'        name: "{name}",')
        out_lines.append(f"        family: {family},")
        out_lines.append(f"        kind: {kind},")
        out_lines.append("        flags: DerivativeFlags { exc: true, vxc: true, fxc: false, kxc: false, lxc: false },")
        out_lines.append(f"        references: &[{cits_str}],")
        out_lines.append(f"        doi: &[{dois_str}],")
        out_lines.append("    },")

    out_lines.append("];\n")

    # Generate lookup helper by ID (binary search over sorted array)
    out_lines.append("""/// Fast O(log N) lookup by LibXC functional ID
pub fn lookup_info_by_id(id: i32) -> Option<&'static FunctionalInfo> {
    match ALL_FUNCTIONALS.binary_search_by_key(&id, |f| f.id) {
        Ok(idx) => Some(&ALL_FUNCTIONALS[idx]),
        Err(_) => None,
    }
}

/// Fast lookup by LibXC functional codename (e.g. \"XC_GGA_X_PBE\" or \"gga_x_pbe\")
pub fn lookup_info_by_name(name: &str) -> Option<&'static FunctionalInfo> {
    let target = if name.starts_with("XC_") || name.starts_with("xc_") {
        name.to_ascii_uppercase()
    } else {
        format!("XC_{}", name.to_ascii_uppercase())
    };

    ALL_FUNCTIONALS.iter().find(|f| f.codename == target)
}
""")

    out_path = '/home/bolek/Proyectos/rustxc/src/catalog_generated.rs'
    with open(out_path, 'w') as f:
        f.write("\n".join(out_lines))
    print(f"Successfully generated {out_path} with {len(sorted_funcs)} functionals.")

if __name__ == '__main__':
    main()
