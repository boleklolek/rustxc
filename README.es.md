<div align="center">

# rustxc

**Implementación 100 % Pure Rust compatible con LibXC 7.1.2 para Teoría del Funcional de la Densidad (DFT)**

[![CI](https://github.com/boleklolek/rustxc/actions/workflows/ci.yml/badge.svg)](https://github.com/boleklolek/rustxc/actions/workflows/ci.yml)
[![Crates.io](https://img.shields.io/crates/v/rustxc.svg)](https://crates.io/crates/rustxc)
[![docs.rs](https://docs.rs/rustxc/badge.svg)](https://docs.rs/rustxc)
[![Paridad LibXC](https://img.shields.io/badge/LibXC%207.1.2-712%2F712%20(100%25)-brightgreen)](#cobertura-y-paridad-con-libxc-712)
[![Pure Rust](https://img.shields.io/badge/100%25-Pure%20Rust-orange)](#auditoría-pure-rust)
[![Licencia](https://img.shields.io/badge/license-MPL--2.0%20OR%20Apache--2.0-blue)](LICENSE-MPL-2.0)

[English](README.md) | **Español** · [Manual de Usuario (ES)](docs/MANUAL_ES.md) | [User Manual (EN)](docs/MANUAL_EN.md)

</div>

---

`rustxc` es una implementación de alto rendimiento en **100 % Pure Rust** de **LibXC 7.1.2** (**712 / 712 funcionales — 100 % de cobertura**), con **cero dependencias de compilación en C o Fortran**. Ofrece derivadas hasta 4.º orden (`exc`, `vxc`, `fxc`, `kxc`, `lxc`), paralelización nativa con Rayon, **ABI C compatible** (`librustxc.so` + [`include/xc.h`](include/xc.h)), un **paquete Python reemplazo directo de `pylibxc`** ([`python/rustxc/`](python/rustxc/)) y un **módulo Fortran 2003 (`iso_c_binding`)** ([`fortran/xc_f03_lib_m.f90`](fortran/xc_f03_lib_m.f90)).

## Características principales

- **100 % de cobertura de LibXC 7.1.2**: Los **712 funcionales** (702 IDs únicos + alias heredados) cubriendo LDA, GGA, meta-GGA, híbridos globales, híbridos range-separated (CAM / short-range), correlación no local VV10 (NLC), cinéticos, 1D/2D/3D, dependientes del laplaciano y potenciales `VXC-only` (`BJ06`, `TB09`, `RPP09`, `2D_PRHG07_PRP10`).
- **Más rápido que LibXC en C**: **1.48× de aceleración media geométrica** en 1 hilo frente a LibXC C 7.1.2 (hasta **3.41×** en `GGA_C_PBE` polarizado y **2.31×** en `MGGA_C_SCAN` polarizado), más escalado multinúcleo con Rayon.
- **Derivadas universales (`exc`, `vxc`, `fxc`, `kxc`, `lxc`)**:
  - Autodiferenciación vectorizada de una sola pasada (`DualVec<N>`) para 1.ª derivadas analíticas exactas (`vxc`).
  - Autodiferenciación analítica de 2.º orden (`Dual2<N>`) en `PW92`, `VWN`, `PBE`, `B88`, `LYP`, `B3LYP` y `PBEH` (`~1e-16`), más `fxc` universal (FD de 4.º orden), `kxc` (3.er orden) y `lxc` (4.º orden) en los 712 funcionales.
- **Ecosistema multilenguaje drop-in**: API nativa en Rust, ABI C compatible con LibXC (`cdylib` protegida con `catch_unwind`), wrapper Python compatible con `pylibxc` y módulo Fortran 2003 `xc_f03_lib_m`.
- **Ajuste en tiempo de ejecución y metadatos**: Umbrales (`dens/zeta/sigma/tau`), `fhc_enforcement`, 494 funcionales con metadatos `ext_params` y reconstrucción dinámica (*hot-rebuild*), y descubrimiento completo del catálogo (`xc_number_of_functionals`, `xc_available_functional_numbers`, `xc_func_info_get_*`).

---

## Cobertura y paridad con LibXC 7.1.2

Verificada directamente contra LibXC 7.1.2 del sistema (`/usr/lib/libxc.so.15` / `pylibxc`) en modos **unpolarized** y **polarized**:

| Familia | Funcionales | Paridad verificada vs LibXC 7.1.2 |
|---|---:|---|
| **LDA + HYB_LDA** | 84 / 84 (100 %) | 168 / 168 PASS (`< 1e-10`) |
| **GGA + HYB_GGA** | 385 / 385 (100 %) | 762 / 770 `< 1e-10` · 770 / 770 `< 2.1e-9` |
| **MGGA + HYB_MGGA** | 243 / 243 (100 %) | 486 / 486 PASS (`< 1e-10`, 0 fallos) |
| **Total** | **712 / 712 (100 %)** | Unpolarized y Polarized · `exc`, `vxc`, `fxc`, `kxc`, `lxc` |

---

## Benchmark: `rustxc` vs LibXC 7.1.2 original (C)

Comparativa directa **1 hilo por ABI C** (`xc_*_exc_vxc`) sobre **100,000 puntos de malla** (con calentamiento, mejor de 5 corridas), `cargo build --release` (`opt-level=3`, Thin LTO, `codegen-units=1`) frente a `/usr/lib/libxc.so.15`:

| Funcional | Spin | LibXC 7.1.2 (C) | `rustxc` (Pure Rust) | Aceleración | Error rel. máx. |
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
| **Media geométrica (1 hilo)** | — | **1.00×** | **1.48×** | **1.48×** | `6.9e-17`–`8.3e-13` |

> En Rust nativo, [`rustxc::parallel`](src/parallel.rs) añade evaluación multihilo con Rayon (`par_eval_*` para `exc`, `vxc` y `fxc`), escalando con el número de núcleos.

---

## Auditoría Pure Rust

| Verificación | Resultado |
|---|---|
| Archivos en `src/` | **100 % `.rs`** (0 archivos C/C++/Fortran) |
| Script de build (`build.rs`) | **Ninguno** (sin `cc`, `bindgen` ni compiladores externos) |
| Dependencias de Cargo | Solo `libm` (matemáticas en Pure Rust); `rayon` y `serde` son opcionales |
| Enlace dinámico (`ldd librustxc.so`) | Solo runtime del SO (`libc`, `libm`, `libgcc_s`) — **sin `libxc.so` ni `libgfortran`** |
| Tamaño de librería compartida (release) | **`8.5 MB`** (con `exc`+`vxc`+`fxc`+`kxc`+`lxc` + Rayon) vs **`15 MB`** de `/usr/lib/libxc.so.15` |

---

## Inicio rápido

### Rust

Añade `rustxc` a tu `Cargo.toml` (o ejecuta `cargo add rustxc`):

```toml
[dependencies]
rustxc = "0.1"
# Opcional: sin Rayon para compilación mínima monohilo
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

### Python (reemplazo directo de `pylibxc`)

```bash
cargo build --release
pip install ./python
```

```python
import numpy as np
from rustxc import LibXCFunctional  # alias de RustXCFunctional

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

## Documentación

- **[Manual Completo de Usuario y Desarrollador (Español)](docs/MANUAL_ES.md)**
- **[Complete User & Developer Manual (English)](docs/MANUAL_EN.md)**
- **[English README](README.md)**

## Compilación y pruebas

```bash
cargo clippy --lib -- -D warnings
cargo check --no-default-features
cargo check --all-features
cargo test --all-targets
cargo build --release               # Optimización completa + Thin LTO (~8.5 MB)
cargo build --profile release-fast  # Compilación optimizada rápida para desarrollo
```

## Licencia

Licencia dual **[MPL-2.0](LICENSE-MPL-2.0)** o **[Apache-2.0](LICENSE-APACHE)**, a tu elección.
