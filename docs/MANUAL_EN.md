# `rustxc` User & Developer Manual

**English** | [Español](MANUAL_ES.md) · [Back to README](../README.md)

---

## Table of Contents

1. [Installation & Feature Flags](#1-installation--feature-flags)
2. [Mathematical Conventions & Memory Layouts](#2-mathematical-conventions--memory-layouts)
3. [Rust API Guide](#3-rust-api-guide)
   - [Instantiating Functionals](#31-instantiating-functionals)
   - [Evaluating `exc`, `vxc`, `fxc`, `kxc`, and `lxc`](#32-evaluating-exc-vxc-fxc-kxc-and-lxc)
   - [Multithreaded Evaluation with Rayon](#33-multithreaded-evaluation-with-rayon)
   - [Hybrids, Range-Separated (CAM), and NLC (VV10)](#34-hybrids-range-separated-cam-and-nlc-vv10)
4. [C / C++ ABI Guide (`include/xc.h`)](#4-c--c-abi-guide-includexch)
   - [Lifecycle & Hierarchy Dispatch](#41-lifecycle--hierarchy-dispatch)
   - [Thresholds & External Parameters (`ext_params`)](#42-thresholds--external-parameters-ext_params)
   - [Catalog Discovery & Metadata](#43-catalog-discovery--metadata)
5. [Python Guide (`pylibxc` Drop-In)](#5-python-guide-pylibxc-drop-in)
6. [Fortran 2003 Guide (`xc_f03_lib_m`)](#6-fortran-2003-guide-xc_f03_lib_m)
7. [Architecture & Autodiff Internals](#7-architecture--autodiff-internals)
8. [Testing, Benchmarking & Profiles](#8-testing-benchmarking--profiles)

---

## 1. Installation & Feature Flags

### As a Rust Dependency

```toml
[dependencies]
rustxc = { git = "https://github.com/boleklolek/rustxc.git" }
```

Available Cargo features:

| Feature | Default | Description |
|---|:---:|---|
| `parallel` | **Yes** | Enables `rustxc::parallel` (`rayon`-based multithreaded `par_eval_*` for `exc`, `vxc`, and `fxc`). |
| `serde` | No | Derives `serde::Serialize` on `FunctionalInfo`, `Family`, `Kind`, `Spin`, and `DerivativeFlags`. |

For a minimal single-threaded build with only `libm` as dependency:

```toml
rustxc = { git = "https://github.com/boleklolek/rustxc.git", default-features = false }
```

### Building the Shared Library (`librustxc.so` / `.dylib` / `.dll`)

```bash
# Production build (opt-level=3, Thin LTO, codegen-units=1) -> target/release/librustxc.so
cargo build --release

# Fast development optimized build (opt-level=3, no LTO) -> target/release-fast/librustxc.so
cargo build --profile release-fast
```

---

## 2. Mathematical Conventions & Memory Layouts

`rustxc` follows **LibXC 7.1.2 conventions identically** (atomic units, Hartree/Bohr):

- **Energy density per particle** `zk` ($\epsilon_{\text{xc}}$):
  $$E_{\text{xc}} = \int \rho(\mathbf{r}) \, \epsilon_{\text{xc}}(\mathbf{r}) \, d^3\mathbf{r} = \int e_{\text{xc}}(\mathbf{r}) \, d^3\mathbf{r}$$
- **Derivatives** (`vxc`, `fxc`, `kxc`, `lxc`) are derivatives of the **energy density per unit volume** $e_{\text{xc}} = \rho \, \epsilon_{\text{xc}}$:
  $$v_\rho = \frac{\partial e_{\text{xc}}}{\partial \rho}, \quad v_\sigma = \frac{\partial e_{\text{xc}}}{\partial \sigma}, \quad v_{\nabla^2\rho} = \frac{\partial e_{\text{xc}}}{\partial (\nabla^2\rho)}, \quad v_\tau = \frac{\partial e_{\text{xc}}}{\partial \tau}$$
- **Kinetic energy density** $\tau$ uses the standard LibXC convention (with the factor $\frac{1}{2}$):
  $$\tau_\sigma(\mathbf{r}) = \frac{1}{2} \sum_i |\nabla \psi_{i\sigma}(\mathbf{r})|^2$$
- **Reduced gradient invariant** $\sigma$:
  - Unpolarized: $\sigma = |\nabla \rho|^2$
  - Polarized: $\sigma_{\alpha\alpha} = \nabla\rho_\alpha \cdot \nabla\rho_\alpha$, $\sigma_{\alpha\beta} = \nabla\rho_\alpha \cdot \nabla\rho_\beta$, $\sigma_{\beta\beta} = \nabla\rho_\beta \cdot \nabla\rho_\beta$

### Interleaved Buffer Layouts (Per Grid Point)

All arrays are interleaved by grid point (`point 0` channels, then `point 1` channels, …).

| Quantity | Unpolarized (`Spin::Unpolarized`) | Polarized (`Spin::Polarized`) | Polarized Channel Order |
|---|---:|---:|---|
| `rho`, `vrho`, `lapl`, `vlapl`, `tau`, `vtau` | 1 | 2 | `a, b` |
| `sigma`, `vsigma` | 1 | 3 | `aa, ab, bb` |
| `zk` | 1 | 1 | `zk` |
| `v2rho2`, `v2lapl2`, `v2tau2` | 1 | 3 | `aa, ab, bb` |
| `v2rhosigma`, `v2sigmalapl`, `v2sigmatau` | 1 | 6 | `a_aa, a_ab, a_bb, b_aa, b_ab, b_bb` (or `aa_a, aa_b, ...`) |
| `v2rholapl`, `v2rhotau`, `v2lapltau` | 1 | 4 | `a_a, a_b, b_a, b_b` |
| `v2sigma2` | 1 | 6 | `aa_aa, aa_ab, aa_bb, ab_ab, ab_bb, bb_bb` |
| `v3rho3`, `v3lapl3`, `v3tau3` | 1 | 4 | `aaa, aab, abb, bbb` |
| `v3rho2sigma` | 1 | 9 | 3 (`aa,ab,bb`) × 3 (`aa,ab,bb`) |
| `v3rhosigma2` | 1 | 12 | 2 (`a,b`) × 6 (`sigma2`) |
| `v3sigma3` | 1 | 10 | Upper-triangular 3-tuples of `{aa, ab, bb}` |
| `v4rho4`, `v4lapl4`, `v4tau4` | 1 | 5 | `aaaa, aaab, aabb, abbb, bbbb` |
| `v4rho3sigma` | 1 | 12 | 4 (`rho3`) × 3 (`sigma`) |
| `v4rho2sigma2` | 1 | 18 | 3 (`rho2`) × 6 (`sigma2`) |
| `v4rhosigma3` | 1 | 20 | 2 (`rho`) × 10 (`sigma3`) |
| `v4sigma4` | 1 | 15 | Upper-triangular 4-tuples of `{aa, ab, bb}` |

---

## 3. Rust API Guide

### 3.1 Instantiating Functionals

Use `create_functional(id, spin)` or look up by codename with `lookup_info_by_name`:

```rust
use rustxc::prelude::*;

let info = lookup_info_by_name("HYB_GGA_XC_B3LYP").unwrap();
let inst = create_functional(info.id, Spin::Polarized).unwrap();

match inst {
    FunctionalInstance::Lda(f) => { /* LdaFunctional */ }
    FunctionalInstance::Gga(f) => { /* GgaFunctional */ }
    FunctionalInstance::Mgga(f) => { /* MggaFunctional */ }
}
```

You can also instantiate core functionals directly (e.g. `SlaterExchange::new(spin)`, `PbeExchange::new(spin)`, `PbeCorrelation::new(spin)`, `LypCorrelation::new(spin)`).

### 3.2 Evaluating `exc`, `vxc`, `fxc`, `kxc`, and `lxc`

Every trait (`LdaFunctional`, `GgaFunctional`, `MggaFunctional`) exposes:
- `eval_exc(...)`
- `eval_exc_vxc(...)`
- `eval_fxc(...)`
- `eval_kxc(...)`
- `eval_lxc(...)`

Example computing 1st, 2nd, 3rd, and 4th derivatives for `B3LYP` (polarized):

```rust
use rustxc::prelude::*;

let FunctionalInstance::Gga(b3lyp) =
    create_functional(ids::XC_HYB_GGA_XC_B3LYP, Spin::Polarized).unwrap()
else {
    unreachable!();
};

let rho = [0.35, 0.20];
let sigma = [0.25, 0.05, 0.15];
let mut zk = [0.0; 1];
let mut vrho = [0.0; 2];
let mut vsigma = [0.0; 3];
b3lyp.eval_exc_vxc(1, &rho, &sigma, Some(&mut zk), Some(&mut vrho), Some(&mut vsigma));

let (mut v2r2, mut v2rs, mut v2s2) = ([0.0; 3], [0.0; 6], [0.0; 6]);
b3lyp.eval_fxc(1, &rho, &sigma, Some(&mut v2r2), Some(&mut v2rs), Some(&mut v2s2));

let (mut v3r3, mut v3r2s, mut v3rs2, mut v3s3) = ([0.0; 4], [0.0; 9], [0.0; 12], [0.0; 10]);
b3lyp.eval_kxc(1, &rho, &sigma, Some(&mut v3r3), Some(&mut v3r2s), Some(&mut v3rs2), Some(&mut v3s3));

let (mut v4r4, mut v4r3s, mut v4r2s2, mut v4rs3, mut v4s4) =
    ([0.0; 5], [0.0; 12], [0.0; 18], [0.0; 20], [0.0; 15]);
b3lyp.eval_lxc(
    1, &rho, &sigma,
    Some(&mut v4r4), Some(&mut v4r3s), Some(&mut v4r2s2), Some(&mut v4rs3), Some(&mut v4s4),
);
```

For Meta-GGAs, `eval_fxc`, `eval_kxc`, and `eval_lxc` take `MggaFxcOut`, `MggaKxcOut`, and `MggaLxcOut` structs (all fields `Option<&mut [f64]>` with `Default`, so you only pass the tensors you need):

```rust
use rustxc::traits::MggaFxcOut;

let mut v2rho2 = vec![0.0; np];
let mut v2tau2 = vec![0.0; np];
scan.eval_fxc(
    np, &rho, &sigma, None, &tau,
    MggaFxcOut {
        v2rho2: Some(&mut v2rho2),
        v2tau2: Some(&mut v2tau2),
        ..Default::default()
    },
);
```

### 3.3 Multithreaded Evaluation with Rayon

When the default `parallel` feature is enabled, use [`rustxc::parallel`](../src/parallel.rs):

- `par_eval_lda_exc_vxc`, `par_eval_gga_exc_vxc`, `par_eval_mgga_exc_vxc`
- `par_eval_lda_fxc`, `par_eval_gga_fxc`, `par_eval_mgga_fxc`

```rust
use rustxc::parallel::par_eval_gga_exc_vxc;
use rustxc::prelude::*;

let FunctionalInstance::Gga(pbe) =
    create_functional(ids::XC_GGA_X_PBE, Spin::Unpolarized).unwrap()
else { unreachable!() };

par_eval_gga_exc_vxc(pbe.as_ref(), np, &rho, &sigma, Some(&mut zk), Some(&mut vrho), Some(&mut vsigma));
```

### 3.4 Hybrids, Range-Separated (CAM), and NLC (VV10)

Hybrid and non-local correlation coefficients are stored in [`src/hyb_nlc_generated.rs`](../src/hyb_nlc_generated.rs) and accessible via C ABI (`xc_hyb_exx_coef`, `xc_hyb_cam_coef`, `xc_nlc_coef`) or `lookup_hyb_nlc(id)`:

- **Global hybrids** (e.g., `B3LYP`, `PBE0`/`PBEH`): `exx_coef` = exact exchange fraction.
- **Range-separated hybrids** (e.g., `HSE06`, `CAM-B3LYP`, `wB97M-V`): `omega` ($\omega$), `alpha` ($\alpha$, long-range EXX), `beta` ($\beta$, short-range correction so short-range EXX = $\alpha + \beta$).
- **VV10 NLC** (e.g., `wB97M-V`, `B97M-V`, `VV10`): `nlc_b`, `nlc_c`.

---

## 4. C / C++ ABI Guide (`include/xc.h`)

Include [`include/xc.h`](../include/xc.h) and link against `librustxc.so` (or `librustxc.a`). Every FFI entry point is wrapped in `catch_unwind` so Rust panics can never unwind across C frames.

### 4.1 Lifecycle & Hierarchy Dispatch

```c
xc_func_type *p = xc_func_alloc();
if (xc_func_init(p, xc_functional_get_number("GGA_X_PBE"), XC_POLARIZED) != 0) {
    /* invalid functional id or spin */
}
/* Evaluate via xc_gga_exc, xc_gga_vxc, xc_gga_exc_vxc, xc_gga_fxc, xc_gga_kxc, xc_gga_lxc */
xc_func_end(p);
xc_func_free(p);
```

**Hierarchy dispatch** matches LibXC:
- Calling `xc_gga_*` on an LDA functional evaluates LDA and zeros sigma derivatives.
- Calling `xc_mgga_*` on an LDA or GGA functional evaluates the lower rung and zeros higher-rung derivatives.

### 4.2 Thresholds & External Parameters (`ext_params`)

```c
/* Density / spin / gradient / tau screening thresholds */
xc_func_set_dens_threshold(p, 1e-12);
xc_func_set_zeta_threshold(p, 1e-12);
xc_func_set_sigma_threshold(p, 1e-24);
xc_func_set_tau_threshold(p, 1e-20);
xc_func_set_fhc_enforcement(p, 1);

/* External parameters (494 functionals with full metadata) */
const xc_func_info_type *info = xc_func_get_info(p);
int n_pars = xc_func_info_get_n_ext_params(info);
const char *par0_name = xc_func_info_get_ext_params_name(info, 0);
double par0_def = xc_func_info_get_ext_params_default_value(info, 0);

/* Tune at runtime by name or array */
xc_func_set_ext_params_name(p, "_a0", 0.25);
double current = xc_func_get_ext_params_name(p, "_a0");
```

### 4.3 Catalog Discovery & Metadata

```c
int major, minor, micro;
xc_version(&major, &minor, &micro);       // 7, 1, 2
const char *ver = xc_version_string();    // "7.1.2"

int n = xc_number_of_functionals();       // 702 unique IDs
int *ids = malloc(n * sizeof(int));
xc_available_functional_numbers(ids);

char *name = xc_functional_get_name(402); // "hyb_gga_xc_b3lyp"
xc_free_name(name);

const xc_func_info_type *info = xc_func_get_info(p);
int id     = xc_func_info_get_number(info);
int kind   = xc_func_info_get_kind(info);
int family = xc_func_info_get_family(info);
int flags  = xc_func_info_get_flags(info); // bitmask: EXC(1)|VXC(2)|FXC(4)|KXC(8)|LXC(16)
```

---

## 5. Python Guide (`pylibxc` Drop-In)

Install directly from the repository after building `librustxc.so`:

```bash
cargo build --release
pip install ./python
```

The library auto-discovers `librustxc.{so,dylib,dll}` in `target/release/`, `target/release-fast/`, `target/debug/`, system library paths, or via the `RUSTXC_LIB` environment variable.

```python
import numpy as np
import rustxc
from rustxc import LibXCFunctional  # drop-in alias for pylibxc.LibXCFunctional

# Catalog discovery
print(rustxc.version())                         # "7.1.2"
print(rustxc.functional_id("HYB_GGA_XC_B3LYP")) # 402
print(rustxc.functional_name(402))              # "hyb_gga_xc_b3lyp"

# Compute exc, vxc, fxc, kxc, lxc
func = LibXCFunctional("MGGA_X_SCAN", spin="unpolarized")
out = func.compute(
    {
        "rho": np.array([0.2, 0.5, 1.1]),
        "sigma": np.array([0.05, 0.15, 0.4]),
        "tau": np.array([0.25, 0.6, 1.5]),
    },
    do_exc=True,
    do_vxc=True,
    do_fxc=True,
    do_kxc=True,
    do_lxc=False,
)
print(out["zk"].shape, out["vrho"].shape, out["v2rho2"].shape, out["v3rho3"].shape)

# Hybrid / CAM / NLC coefficients & runtime ext_params tuning
wb = LibXCFunctional("HYB_MGGA_XC_WB97M_V")
print("EXX:", wb.get_hyb_exx_coef(), "CAM:", wb.get_cam_coef(), "NLC:", wb.get_nlc_coef())

hse = LibXCFunctional("HYB_GGA_XC_HSE06")
hse.set_ext_params([0.30, 0.15])
```

---

## 6. Fortran 2003 Guide (`xc_f03_lib_m`)

[`fortran/xc_f03_lib_m.f90`](../fortran/xc_f03_lib_m.f90) implements the standard LibXC Fortran 2003 module via `iso_c_binding`:

```fortran
program demo_rustxc
  use, intrinsic :: iso_c_binding
  use xc_f03_lib_m
  implicit none

  type(xc_f03_func_t) :: xc_func
  real(c_double) :: rho(1), sigma(1), zk(1), vrho(1), vsigma(1)
  integer(c_int) :: err

  call xc_f03_func_init(xc_func, xc_f03_functional_get_number("HYB_GGA_XC_B3LYP"), XC_UNPOLARIZED, err)
  rho(1) = 0.5_c_double
  sigma(1) = 0.1_c_double
  call xc_f03_gga_exc_vxc(xc_func, 1_c_size_t, rho, sigma, zk, vrho, vsigma)
  print *, "B3LYP zk =", zk(1), "EXX =", xc_f03_hyb_exx_coef(xc_func)
  call xc_f03_func_end(xc_func)
end program demo_rustxc
```

Compile and link:

```bash
cargo build --release
gfortran -c fortran/xc_f03_lib_m.f90
gfortran demo_rustxc.f90 xc_f03_lib_m.o -Ltarget/release -lrustxc -Wl,-rpath,target/release -o demo_rustxc
```

---

## 7. Architecture & Autodiff Internals

```text
src/
├── autodiff/          # Dual (scalar), DualVec<N> (single-pass gradient), Dual2<N> (Hessian)
├── common.rs          # Shared DFT helpers (Fermi wavevector, spin interpolation, etc.)
├── lda/               # 84 LDA & HYB_LDA functionals
├── gga/               # 385 GGA & HYB_GGA functionals (100% DualVec)
├── mgga/              # 243 MGGA & HYB_MGGA functionals (100% DualVec)
├── mixed.rs           # Zero-heap-allocation L1-chunked linear combinations & hybrids
├── fxc.rs             # Universal 2nd derivatives (4th-order FD of exact vxc)
├── kxc.rs             # Universal 3rd derivatives (central FD of fxc)
├── lxc.rs             # Universal 4th derivatives (central FD of kxc)
├── parallel.rs        # Rayon multi-threaded evaluation (exc/vxc/fxc)
├── ffi/               # C ABI: mod.rs, eval.rs, fxc.rs, kxc.rs, lxc.rs, params.rs
├── registry.rs        # Factory dispatch for all 712 functionals
└── *_generated.rs     # Generated LibXC 7.1.2 metadata (catalog, mixed recipes, CAM/NLC, ext_params)
```

### Why `rustxc` Beats C LibXC in Throughput

1. **Single-Pass `DualVec<N>`**: Computing `exc` and all partial derivatives (`vrho`, `vsigma`, `vlapl`, `vtau`) simultaneously reuses every `pow`, `exp`, `log`, and `sqrt` across all derivative channels, eliminating redundant transcendental calls.
2. **Zero Heap Allocations in Hot Paths**: Stack-allocated L1-resident chunk buffers (`CHUNK = 256` in `mixed.rs`, `64` in `fxc`/`kxc`, `32` in `lxc`) keep working sets inside L1 cache.
3. **Thin LTO + `codegen-units = 1`**: Enables LLVM cross-module inlining and auto-vectorization across `libm` and functional kernels.

---

## 8. Testing, Benchmarking & Profiles

```bash
# Lint (0 warnings enforced)
cargo clippy --lib -- -D warnings

# Feature matrix verification
cargo check --no-default-features
cargo check --all-features

# Full test suite (unit + integration + FFI + all 712 functionals)
cargo test --all-targets

# Rust throughput benchmark (1-thread vs Rayon)
cargo bench --bench dft_bench
```
