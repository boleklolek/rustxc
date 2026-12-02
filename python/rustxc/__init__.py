"""Drop-in pylibxc-compatible Python interface to rustxc (pure Rust LibXC 7.1.2)."""

from .functional import (
    XC_FAMILY_GGA,
    XC_FAMILY_HYB_GGA,
    XC_FAMILY_HYB_LDA,
    XC_FAMILY_HYB_MGGA,
    XC_FAMILY_LDA,
    XC_FAMILY_MGGA,
    XC_POLARIZED,
    XC_UNPOLARIZED,
    RustXCFunctional,
    available_functional_names,
    available_functional_numbers,
    functional_id,
    functional_name,
    load_library,
    version,
)

# Drop-in alias for pylibxc.LibXCFunctional
LibXCFunctional = RustXCFunctional

__all__ = [
    "RustXCFunctional",
    "LibXCFunctional",
    "XC_UNPOLARIZED",
    "XC_POLARIZED",
    "XC_FAMILY_LDA",
    "XC_FAMILY_GGA",
    "XC_FAMILY_MGGA",
    "XC_FAMILY_HYB_LDA",
    "XC_FAMILY_HYB_GGA",
    "XC_FAMILY_HYB_MGGA",
    "available_functional_numbers",
    "available_functional_names",
    "functional_id",
    "functional_name",
    "load_library",
    "version",
]
