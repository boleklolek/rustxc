<div align="center">

# rustxc

**A 100% Pure Rust drop-in implementation of LibXC 7.1.2 for Density Functional Theory**

[![CI](https://github.com/boleklolek/rustxc/actions/workflows/ci.yml/badge.svg)](https://github.com/boleklolek/rustxc/actions/workflows/ci.yml)
[![Crates.io](https://img.shields.io/crates/v/rustxc.svg)](https://crates.io/crates/rustxc)
[![docs.rs](https://docs.rs/rustxc/badge.svg)](https://docs.rs/rustxc)
[![LibXC Parity](https://img.shields.io/badge/LibXC%207.1.2-712%2F712%20(100%25)-brightgreen)](#libxc-712-coverage--parity)
[![Pure Rust](https://img.shields.io/badge/100%25-Pure%20Rust-orange)](#pure-rust-audit)
[![License](https://img.shields.io/badge/license-MPL--2.0%20OR%20Apache--2.0-blue)](LICENSE-MPL-2.0)

**English** | [Español](README.es.md) · [User Manual (EN)](docs/MANUAL_EN.md) | [Manual de Usuario (ES)](docs/MANUAL_ES.md)

</div>

---

`rustxc` is a high-performance, **100% Pure Rust** implementation of **LibXC 7.1.2** (**712 / 712 functionals — 100% coverage**) with **zero C or Fortran build dependencies**. It provides exact derivatives up to 4th order (`exc`, `vxc`, `fxc`, `kxc`, `lxc`), native Rayon multithreading, a drop-in **C ABI** (`librustxc.so` + [`include/xc.h`](include/xc.h)), a drop-in **`pylibxc`-compatible Python package** ([`python/rustxc/`](python/rustxc/)), and a **Fortran 2003 `iso_c_binding` module** ([`fortran/xc_f03_lib_m.f90`](fortran/xc_f03_lib_m.f90)).

## Highlights

- **100% LibXC 7.1.2 Functional Coverage**: All **712 functionals** (702 unique IDs + legacy aliases) across LDA, GGA, meta-GGA, global hybrids, range-separated (CAM / short-range) hybrids, VV10 non-local correlation (NLC), kinetic, 1D/2D/3D, Laplacian-dependent, and `VXC-only` potentials (`BJ06`, `TB09`, `RPP09`, `2D_PRHG07_PRP10`).
- **Faster than C LibXC**: **1.48× geometric mean speedup** over C LibXC 7.1.2 on 1 thread (up to **3.41×** on polarized `GGA_C_PBE` and **2.31×** on polarized `MGGA_C_SCAN`), plus linear multi-core scaling with Rayon.
- **Universal Derivatives (`exc`, `vxc`, `fxc`, `kxc`, `lxc`)**:
  - Single-pass vectorized forward-mode autodiff (`DualVec<N>`) for exact analytical 1st derivatives (`vxc`).
  - Analytical 2nd-order autodiff (`Dual2<N>`) for `PW92`, `VWN`, `PBE`, `B88`, `LYP`, `B3LYP`, and `PBEH` (`~1e-16` parity), plus universal 4th-order FD `fxc`, 3rd-order `kxc`, and 4th-order `lxc` across all 712 functionals.
- **Drop-In Multi-Language Ecosystem**: Native Rust API, LibXC-compatible C ABI (`cdylib` protected with `catch_unwind`), `pylibxc`-compatible Python wrapper, and Fortran 2003 `xc_f03_lib_m` module.
- **Runtime Tuning & Metadata**: Density/zeta/sigma/tau thresholds, `fhc_enforcement`, 494 functionals with `ext_params` metadata and runtime hot-rebuild, and full catalog discovery (`xc_number_of_functionals`, `xc_available_functional_numbers`, `xc_func_info_get_*`).

---

## LibXC 7.1.2 Coverage & Parity

Verified directly against system LibXC 7.1.2 (`/usr/lib/libxc.so.15` / `pylibxc`) in both **unpolarized** and **polarized** modes:

| Family | Functionals | Verified Parity vs LibXC 7.1.2 |
|---|---:|---|
| **LDA + HYB_LDA** | 84 / 84 (100%) | 168 / 168 PASS (`< 1e-10`) |
| **GGA + HYB_GGA** | 385 / 385 (100%) | 762 / 770 `< 1e-10` · 770 / 770 `< 2.1e-9` |
| **MGGA + HYB_MGGA** | 243 / 243 (100%) | 486 / 486 PASS (`< 1e-10`, 0 failures) |
| **Total** | **712 / 712 (100%)** | Unpolarized & Polarized · `exc`, `vxc`, `fxc`, `kxc`, `lxc` |

---

## Benchmark: `rustxc` vs Original C LibXC 7.1.2

Head-to-head **1-thread C ABI** (`xc_*_exc_vxc`) benchmark on **100,000 grid points** (warmed up, best of 5 runs), `cargo build --release` (`opt-level=3`, Thin LTO, `codegen-units=1`) vs `/usr/lib/libxc.so.15`:

| Functional | Spin | LibXC 7.1.2 (C) | `rustxc` (Pure Rust) | Speedup | Max Rel. Error |
|---|---|---:|---:|---:|---:|
| `LDA_X` (Slater) | unpol | 23.63 Mp/s | **66.38 Mp/s** | **2.81×** | `7.61e-16` |
| `LDA_X` (Slater) | pol | 11.99 Mp/s | 11.18 Mp/s | 0.93× | `8.57e-16` |
| `LDA_C_PW` (PW92) | unpol | 8.09 Mp/s | **15.11 Mp/s** | **1.87×** | `6.94e-17` |
| `LDA_C_PW` (PW92) | pol | 3.04 Mp/s | **5.91 Mp/s** | **1.94×** | `4.72e-16` |
| `GGA_X_PBE` | unpol | 13.97 Mp/s | **20.66 Mp/s** | **1.48×** | `1.17e-15` |
| `GGA_X_PBE` | pol | 5.72 Mp/s | **8.37 Mp/s** | **1.46×** | `1.20e-15` |
| `GGA_C_PBE` | unpol | 2.98 Mp/s | **5.68 Mp/s** | **1.91×** | `9.71e-17` |
| `GGA_C_PBE` | pol | 0.78 Mp/s | **2.67 Mp/s** | **3.41×** | `4.72e-16` |
| `HYB_GGA_XC_B3LYP` | unpol | 2.92 Mp/s | **3.80 Mp/s** | **1.30×** | `1.88e-15` |
| `HYB_GGA_XC_B3LYP` | pol | 0.58 Mp/s | **0.76 Mp/s** | **1.30×** | `1.73e-14` |
| `MGGA_X_SCAN` | unpol | 5.28 Mp/s | **5.35 Mp/s** | **1.01×** | `7.53e-13` |
| `MGGA_X_SCAN` | pol | 2.75 Mp/s | 2.63 Mp/s | 0.96× | `8.29e-13` |
| `MGGA_C_SCAN` | unpol | 2.05 Mp/s | **2.27 Mp/s** | **1.11×** | `3.29e-14` |
| `MGGA_C_SCAN` | pol | 0.51 Mp/s | **1.17 Mp/s** | **2.31×** | `1.57e-14` |
| `MGGA_X_R2SCAN` | unpol | 4.47 Mp/s | 3.99 Mp/s | 0.89× | `3.90e-13` |
| `MGGA_X_R2SCAN` | pol | 2.59 Mp/s | 1.91 Mp/s | 0.74× | `2.04e-13` |
| `MGGA_C_R2SCAN` | unpol | 1.18 Mp/s | **1.39 Mp/s** | **1.18×** | `2.27e-14` |
| `MGGA_C_R2SCAN` | pol | 0.31 Mp/s | **0.70 Mp/s** | **2.28×** | `2.04e-14` |
| `HYB_MGGA_XC_WB97M_V` | unpol | 0.69 Mp/s | **0.81 Mp/s** | **1.17×** | `1.67e-15` |
| `HYB_MGGA_XC_WB97M_V` | pol | 0.31 Mp/s | **0.67 Mp/s** | **2.21×** | `4.05e-15` |
| **Geometric Mean (1-Thread)** | — | **1.00×** | **1.48×** | **1.48×** | `6.9e-17`–`8.3e-13` |

> In native Rust, [`rustxc::parallel`](src/parallel.rs) adds multi-threaded Rayon evaluation (`par_eval_*` for `exc`, `vxc`, and `fxc`), scaling across CPU cores.

---

## Pure Rust Audit

| Check | Result |
|---|---|
| Source files in `src/` | **100% `.rs`** (0 C/C++/Fortran files) |
| Build script (`build.rs`) | **None** (no `cc`, `bindgen`, or external compiler calls) |
| Cargo dependencies | Only `libm` (pure Rust math); `rayon` and `serde` are optional |
| Dynamic links (`ldd librustxc.so`) | Standard OS runtime only (`libc`, `libm`, `libgcc_s`) — **zero `libxc.so` or `libgfortran`** |
| Release shared library size | **`8.5 MB`** (with `exc`+`vxc`+`fxc`+`kxc`+`lxc` + Rayon) vs **`15 MB`** for `/usr/lib/libxc.so.15` |

---

## Quick Start

### Rust

Add `rustxc` to your `Cargo.toml` (or run `cargo add rustxc`):

```toml
[dependencies]
rustxc = "0.1"
# Optional: disable Rayon for minimal single-threaded footprint
# rustxc = { version = "0.1", default-features = false }
```

```rust
use rustxc::prelude::*;

fn main() {
    let FunctionalInstance::Mgga(r2scan_x) =
        create_functional(ids::XC_MGGA_X_R2SCAN, Spin::Unpolarized).unwrap()
    else {
        unreachable!();
    };

    let rho = [0.1, 0.5, 1.0];
    let sigma = [0.02, 0.15, 0.8];
    let tau = [0.15, 0.6, 1.8];
    let np = rho.len();

    let mut zk = vec![0.0; np];
    let mut vrho = vec![0.0; np];
    let mut vsigma = vec![0.0; np];
    let mut vtau = vec![0.0; np];

    r2scan_x.eval_exc_vxc(
        np, &rho, &sigma, None, &tau,
        Some(&mut zk), Some(&mut vrho), Some(&mut vsigma), None, Some(&mut vtau),
    );
}
```

### Python (Drop-In `pylibxc` Replacement)

```bash
cargo build --release
pip install ./python
```

```python
import numpy as np
from rustxc import LibXCFunctional  # alias of RustXCFunctional

func = LibXCFunctional("HYB_GGA_XC_B3LYP", spin="polarized")
out = func.compute(
    {"rho": np.array([[0.35, 0.20]]), "sigma": np.array([[0.25, 0.05, 0.15]])},
    do_exc=True, do_vxc=True, do_fxc=True, do_kxc=True, do_lxc=True,
)
print("zk:", out["zk"], "v2rho2:", out["v2rho2"], "v3rho3:", out["v3rho3"])
```

### C / C++

```bash
cargo build --release
gcc main.c -Iinclude -Ltarget/release -lrustxc -Wl,-rpath,target/release -lm -o main
```

```c
#include "xc.h"
#include <stdio.h>

int main(void) {
    xc_func_type *p = xc_func_alloc();
    xc_func_init(p, 402, XC_UNPOLARIZED); // HYB_GGA_XC_B3LYP
    double rho = 0.5, sigma = 0.1, zk = 0.0, vrho = 0.0, vsigma = 0.0;
    xc_gga_exc_vxc(p, 1, &rho, &sigma, &zk, &vrho, &vsigma);
    printf("B3LYP zk = %.12f (EXX = %.2f)\n", zk, xc_hyb_exx_coef(p));
    xc_func_end(p);
    xc_func_free(p);
    return 0;
}
```

### Fortran 2003

```bash
cargo build --release
gfortran -c fortran/xc_f03_lib_m.f90
gfortran app.f90 xc_f03_lib_m.o -Ltarget/release -lrustxc -Wl,-rpath,target/release -o app
```

---

## Documentation

- **[Complete User & Developer Manual (English)](docs/MANUAL_EN.md)**
- **[Manual Completo de Usuario y Desarrollador (Español)](docs/MANUAL_ES.md)**
- **[README en Español](README.es.md)**

## Building & Testing

```bash
cargo clippy --lib -- -D warnings
cargo check --no-default-features
cargo check --all-features
cargo test --all-targets
cargo build --release          # Full optimization + Thin LTO (~8.5 MB cdylib)
cargo build --profile release-fast  # Fast optimized build for development
```

## License

Dual-licensed under **[MPL-2.0](LICENSE-MPL-2.0)** or **[Apache-2.0](LICENSE-APACHE)** at your option.
