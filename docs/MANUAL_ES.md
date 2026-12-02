# Manual de Usuario y Desarrollador de `rustxc`

[English](MANUAL_EN.md) | **Español** · [Volver al README](../README.es.md)

---

## Índice

1. [Instalación y *Feature Flags*](#1-instalación-y-feature-flags)
2. [Convenciones Matemáticas y Disposición en Memoria](#2-convenciones-matemáticas-y-disposición-en-memoria)
3. [Guía de la API en Rust](#3-guía-de-la-api-en-rust)
   - [Instanciar funcionales](#31-instanciar-funcionales)
   - [Evaluar `exc`, `vxc`, `fxc`, `kxc` y `lxc`](#32-evaluar-exc-vxc-fxc-kxc-y-lxc)
   - [Evaluación multihilo con Rayon](#33-evaluación-multihilo-con-rayon)
   - [Híbridos, Range-Separated (CAM) y NLC (VV10)](#34-híbridos-range-separated-cam-y-nlc-vv10)
4. [Guía de la ABI C / C++ (`include/xc.h`)](#4-guía-de-la-abi-c--c-includexch)
   - [Ciclo de vida y despacho jerárquico](#41-ciclo-de-vida-y-despacho-jerárquico)
   - [Umbrales y parámetros externos (`ext_params`)](#42-umbrales-y-parámetros-externos-ext_params)
   - [Descubrimiento del catálogo y metadatos](#43-descubrimiento-del-catálogo-y-metadatos)
5. [Guía de Python (reemplazo directo de `pylibxc`)](#5-guía-de-python-reemplazo-directo-de-pylibxc)
6. [Guía de Fortran 2003 (`xc_f03_lib_m`)](#6-guía-de-fortran-2003-xc_f03_lib_m)
7. [Arquitectura e Internos de Autodiferenciación](#7-arquitectura-e-internos-de-autodiferenciación)
8. [Pruebas, Benchmarks y Perfiles de Compilación](#8-pruebas-benchmarks-y-perfiles-de-compilación)

---

## 1. Instalación y *Feature Flags*

### Como dependencia en Rust

```toml
[dependencies]
rustxc = { git = "https://github.com/boleklolek/rustxc.git" }
```

*Features* disponibles en Cargo:

| Feature | Por defecto | Descripción |
|---|:---:|---|
| `parallel` | **Sí** | Habilita `rustxc::parallel` (`par_eval_*` con `rayon` para `exc`, `vxc` y `fxc`). |
| `serde` | No | Deriva `serde::Serialize` en `FunctionalInfo`, `Family`, `Kind`, `Spin` y `DerivativeFlags`. |

Para una compilación mínima monohilo usando únicamente `libm`:

```toml
rustxc = { git = "https://github.com/boleklolek/rustxc.git", default-features = false }
```

### Compilar la librería compartida (`librustxc.so` / `.dylib` / `.dll`)

```bash
# Compilación de producción (opt-level=3, Thin LTO, codegen-units=1) -> target/release/librustxc.so
cargo build --release

# Compilación optimizada rápida para desarrollo (sin LTO) -> target/release-fast/librustxc.so
cargo build --profile release-fast
```

---

## 2. Convenciones Matemáticas y Disposición en Memoria

`rustxc` sigue **exactamente las convenciones de LibXC 7.1.2** (unidades atómicas, Hartree/Bohr):

- **Densidad de energía por partícula** `zk` ($\epsilon_{\text{xc}}$):
  $$E_{\text{xc}} = \int \rho(\mathbf{r}) \, \epsilon_{\text{xc}}(\mathbf{r}) \, d^3\mathbf{r} = \int e_{\text{xc}}(\mathbf{r}) \, d^3\mathbf{r}$$
- **Derivadas** (`vxc`, `fxc`, `kxc`, `lxc`) son derivadas de la **densidad de energía por unidad de volumen** $e_{\text{xc}} = \rho \, \epsilon_{\text{xc}}$:
  $$v_\rho = \frac{\partial e_{\text{xc}}}{\partial \rho}, \quad v_\sigma = \frac{\partial e_{\text{xc}}}{\partial \sigma}, \quad v_{\nabla^2\rho} = \frac{\partial e_{\text{xc}}}{\partial (\nabla^2\rho)}, \quad v_\tau = \frac{\partial e_{\text{xc}}}{\partial \tau}$$
- **Densidad de energía cinética** $\tau$ usa la convención estándar de LibXC (con el factor $\frac{1}{2}$):
  $$\tau_\sigma(\mathbf{r}) = \frac{1}{2} \sum_i |\nabla \psi_{i\sigma}(\mathbf{r})|^2$$
- **Invariante del gradiente** $\sigma$:
  - No polarizado: $\sigma = |\nabla \rho|^2$
  - Polarizado: $\sigma_{\alpha\alpha} = \nabla\rho_\alpha \cdot \nabla\rho_\alpha$, $\sigma_{\alpha\beta} = \nabla\rho_\alpha \cdot \nabla\rho_\beta$, $\sigma_{\beta\beta} = \nabla\rho_\beta \cdot \nabla\rho_\beta$

### Disposición intercalada de buffers (por punto de malla)

Todos los arreglos están intercalados por punto de malla (canales del punto 0, luego canales del punto 1, …).

| Cantidad | No polarizado (`Spin::Unpolarized`) | Polarizado (`Spin::Polarized`) | Orden de canales polarizados |
|---|---:|---:|---|
| `rho`, `vrho`, `lapl`, `vlapl`, `tau`, `vtau` | 1 | 2 | `a, b` |
| `sigma`, `vsigma` | 1 | 3 | `aa, ab, bb` |
| `zk` | 1 | 1 | `zk` |
| `v2rho2`, `v2lapl2`, `v2tau2` | 1 | 3 | `aa, ab, bb` |
| `v2rhosigma`, `v2sigmalapl`, `v2sigmatau` | 1 | 6 | `a_aa, a_ab, a_bb, b_aa, b_ab, b_bb` (o `aa_a, aa_b, ...`) |
| `v2rholapl`, `v2rhotau`, `v2lapltau` | 1 | 4 | `a_a, a_b, b_a, b_b` |
| `v2sigma2` | 1 | 6 | `aa_aa, aa_ab, aa_bb, ab_ab, ab_bb, bb_bb` |
| `v3rho3`, `v3lapl3`, `v3tau3` | 1 | 4 | `aaa, aab, abb, bbb` |
| `v3rho2sigma` | 1 | 9 | 3 (`aa,ab,bb`) × 3 (`aa,ab,bb`) |
| `v3rhosigma2` | 1 | 12 | 2 (`a,b`) × 6 (`sigma2`) |
| `v3sigma3` | 1 | 10 | 3-tuplas triangulares superiores de `{aa, ab, bb}` |
| `v4rho4`, `v4lapl4`, `v4tau4` | 1 | 5 | `aaaa, aaab, aabb, abbb, bbbb` |
| `v4rho3sigma` | 1 | 12 | 4 (`rho3`) × 3 (`sigma`) |
| `v4rho2sigma2` | 1 | 18 | 3 (`rho2`) × 6 (`sigma2`) |
| `v4rhosigma3` | 1 | 20 | 2 (`rho`) × 10 (`sigma3`) |
| `v4sigma4` | 1 | 15 | 4-tuplas triangulares superiores de `{aa, ab, bb}` |

---

## 3. Guía de la API en Rust

### 3.1 Instanciar funcionales

Usa `create_functional(id, spin)` o busca por nombre con `lookup_info_by_name`:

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

También puedes instanciar funcionales base directamente (por ejemplo `SlaterExchange::new(spin)`, `PbeExchange::new(spin)`, `PbeCorrelation::new(spin)`, `LypCorrelation::new(spin)`).

### 3.2 Evaluar `exc`, `vxc`, `fxc`, `kxc` y `lxc`

Cada trait (`LdaFunctional`, `GgaFunctional`, `MggaFunctional`) expone:
- `eval_exc(...)`
- `eval_exc_vxc(...)`
- `eval_fxc(...)`
- `eval_kxc(...)`
- `eval_lxc(...)`

Ejemplo calculando 1.ª, 2.ª, 3.ª y 4.ª derivadas para `B3LYP` (polarizado):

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

En meta-GGAs, `eval_fxc`, `eval_kxc` y `eval_lxc` reciben structs `MggaFxcOut`, `MggaKxcOut` y `MggaLxcOut` con campos `Option<&mut [f64]>` y `Default`, de modo que solo pasas los tensores que necesitas:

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

### 3.3 Evaluación multihilo con Rayon

Con la feature `parallel` (activa por defecto), utiliza [`rustxc::parallel`](../src/parallel.rs):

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

### 3.4 Híbridos, Range-Separated (CAM) y NLC (VV10)

Los coeficientes de intercambio exacto y correlación no local están en [`src/hyb_nlc_generated.rs`](../src/hyb_nlc_generated.rs) y se consultan vía ABI C (`xc_hyb_exx_coef`, `xc_hyb_cam_coef`, `xc_nlc_coef`) o `lookup_hyb_nlc(id)`:

- **Híbridos globales** (`B3LYP`, `PBE0`/`PBEH`): `exx_coef` = fracción de intercambio exacto HF.
- **Híbridos range-separated** (`HSE06`, `CAM-B3LYP`, `wB97M-V`): `omega` ($\omega$), `alpha` ($\alpha$, EXX de largo alcance), `beta` ($\beta$, corrección de corto alcance tal que EXX corto = $\alpha + \beta$).
- **VV10 NLC** (`wB97M-V`, `B97M-V`, `VV10`): `nlc_b`, `nlc_c`.

---

## 4. Guía de la ABI C / C++ (`include/xc.h`)

Incluye [`include/xc.h`](../include/xc.h) y enlaza contra `librustxc.so` (o `librustxc.a`). Cada función FFI está protegida con `catch_unwind` para impedir que un *panic* de Rust cruce hacia C.

### 4.1 Ciclo de vida y despacho jerárquico

```c
xc_func_type *p = xc_func_alloc();
if (xc_func_init(p, xc_functional_get_number("GGA_X_PBE"), XC_POLARIZED) != 0) {
    /* ID o spin inválido */
}
/* Evaluar con xc_gga_exc, xc_gga_vxc, xc_gga_exc_vxc, xc_gga_fxc, xc_gga_kxc, xc_gga_lxc */
xc_func_end(p);
xc_func_free(p);
```

El **despacho jerárquico** coincide con LibXC:
- Llamar a `xc_gga_*` sobre un funcional LDA evalúa el LDA y pone en cero las derivadas respecto a $\sigma$.
- Llamar a `xc_mgga_*` sobre un funcional LDA o GGA evalúa el nivel correspondiente y pone en cero las derivadas de orden superior.

### 4.2 Umbrales y parámetros externos (`ext_params`)

```c
/* Umbrales de cribado para densidad, zeta, sigma y tau */
xc_func_set_dens_threshold(p, 1e-12);
xc_func_set_zeta_threshold(p, 1e-12);
xc_func_set_sigma_threshold(p, 1e-24);
xc_func_set_tau_threshold(p, 1e-20);
xc_func_set_fhc_enforcement(p, 1);

/* Parámetros externos (494 funcionales con metadatos completos) */
const xc_func_info_type *info = xc_func_get_info(p);
int n_pars = xc_func_info_get_n_ext_params(info);
const char *par0_name = xc_func_info_get_ext_params_name(info, 0);
double par0_def = xc_func_info_get_ext_params_default_value(info, 0);

/* Ajuste dinámico en tiempo de ejecución por nombre o arreglo */
xc_func_set_ext_params_name(p, "_a0", 0.25);
double current = xc_func_get_ext_params_name(p, "_a0");
```

### 4.3 Descubrimiento del catálogo y metadatos

```c
int major, minor, micro;
xc_version(&major, &minor, &micro);       // 7, 1, 2
const char *ver = xc_version_string();    // "7.1.2"

int n = xc_number_of_functionals();       // 702 IDs únicos
int *ids = malloc(n * sizeof(int));
xc_available_functional_numbers(ids);

char *name = xc_functional_get_name(402); // "hyb_gga_xc_b3lyp"
xc_free_name(name);

const xc_func_info_type *info = xc_func_get_info(p);
int id     = xc_func_info_get_number(info);
int kind   = xc_func_info_get_kind(info);
int family = xc_func_info_get_family(info);
int flags  = xc_func_info_get_flags(info); // máscara: EXC(1)|VXC(2)|FXC(4)|KXC(8)|LXC(16)
```

---

## 5. Guía de Python (reemplazo directo de `pylibxc`)

Instala el paquete tras compilar `librustxc.so`:

```bash
cargo build --release
pip install ./python
```

La librería localiza automáticamente `librustxc.{so,dylib,dll}` en `target/release/`, `target/release-fast/`, `target/debug/`, rutas del sistema o mediante la variable de entorno `RUSTXC_LIB`.

```python
import numpy as np
import rustxc
from rustxc import LibXCFunctional  # alias compatible con pylibxc.LibXCFunctional

# Descubrimiento del catálogo
print(rustxc.version())                         # "7.1.2"
print(rustxc.functional_id("HYB_GGA_XC_B3LYP")) # 402
print(rustxc.functional_name(402))              # "hyb_gga_xc_b3lyp"

# Evaluar exc, vxc, fxc, kxc, lxc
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

# Coeficientes híbridos / CAM / NLC y ajuste dinámico de ext_params
wb = LibXCFunctional("HYB_MGGA_XC_WB97M_V")
print("EXX:", wb.get_hyb_exx_coef(), "CAM:", wb.get_cam_coef(), "NLC:", wb.get_nlc_coef())

hse = LibXCFunctional("HYB_GGA_XC_HSE06")
hse.set_ext_params([0.30, 0.15])
```

---

## 6. Guía de Fortran 2003 (`xc_f03_lib_m`)

[`fortran/xc_f03_lib_m.f90`](../fortran/xc_f03_lib_m.f90) implementa el módulo estándar Fortran 2003 de LibXC mediante `iso_c_binding`:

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

Compilación y enlace:

```bash
cargo build --release
gfortran -c fortran/xc_f03_lib_m.f90
gfortran demo_rustxc.f90 xc_f03_lib_m.o -Ltarget/release -lrustxc -Wl,-rpath,target/release -o demo_rustxc
```

---

## 7. Arquitectura e Internos de Autodiferenciación

```text
src/
├── autodiff/          # Dual (escalar), DualVec<N> (gradiente en 1 pasada), Dual2<N> (Hessiano)
├── common.rs          # Utilidades DFT compartidas (kF, interpolación de spin, etc.)
├── lda/               # 84 funcionales LDA y HYB_LDA
├── gga/               # 385 funcionales GGA y HYB_GGA (100 % DualVec)
├── mgga/              # 243 funcionales MGGA y HYB_MGGA (100 % DualVec)
├── mixed.rs           # Combinaciones lineales e híbridos con chunking L1 sin heap
├── fxc.rs             # 2.ª derivadas universales (FD de 4.º orden sobre vxc exacto)
├── kxc.rs             # 3.ª derivadas universales (FD centradas sobre fxc)
├── lxc.rs             # 4.ª derivadas universales (FD centradas sobre kxc)
├── parallel.rs        # Evaluación multihilo con Rayon (exc/vxc/fxc)
├── ffi/               # ABI C: mod.rs, eval.rs, fxc.rs, kxc.rs, lxc.rs, params.rs
├── registry.rs        # Despacho de fábrica para los 712 funcionales
└── *_generated.rs     # Metadatos generados de LibXC 7.1.2 (catálogo, recetas, CAM/NLC, ext_params)
```

### Por qué `rustxc` supera en velocidad a LibXC en C

1. **`DualVec<N>` en una sola pasada**: Calcula `exc` y todas las derivadas parciales (`vrho`, `vsigma`, `vlapl`, `vtau`) reutilizando cada operación trascendental (`pow`, `exp`, `log`, `sqrt`) en todos los canales de derivada.
2. **Cero asignaciones en heap en rutas calientes**: Buffers residentes en caché L1 en stack (`CHUNK = 256` en `mixed.rs`, `64` en `fxc`/`kxc`, `32` en `lxc`).
3. **Thin LTO + `codegen-units = 1`**: Permite *inlining* entre módulos y autovectorización LLVM a través de `libm` y los kernels de cada funcional.

---

## 8. Pruebas, Benchmarks y Perfiles de Compilación

```bash
# Análisis estático (0 warnings)
cargo clippy --lib -- -D warnings

# Verificación de matriz de features
cargo check --no-default-features
cargo check --all-features

# Suite completa de pruebas (unitarias + integración + FFI + los 712 funcionales)
cargo test --all-targets

# Benchmark de rendimiento en Rust (1 hilo vs Rayon)
cargo bench --bench dft_bench
```
