# rustxc

**`rustxc`** es una implementación en **Pure Rust** de **LibXC 7.1.2** (**712 / 712 funcionales — 100% de cobertura**), sin dependencias externas de C ni Fortran, con derivadas analíticas exactas y compatibilidad C ABI (`cdylib`).

## Cobertura de LibXC 7.1.2 (100%)

| Familia | Funcionales | Paridad verificada vs LibXC 7.1.2 |
|---|---|---|
| **LDA + HYB_LDA** | **84 / 84 (100%)** | 168 / 168 PASS (`< 1e-10`) |
| **GGA + HYB_GGA** | **385 / 385 (100%)** | 762 / 770 `< 1e-10` (770 / 770 `< 2.1e-9`) |
| **MGGA + HYB_MGGA** | **243 / 243 (100%)** | 486 / 486 PASS (`< 1e-10`, 0 fallos) |
| **Total** | **712 / 712 (100%)** | Modos **unpolarized** y **polarized** |

Incluye funcionales 1D, 2D y 3D; intercambio, correlación, XC y cinéticos; híbridos globales y range-separated (CAM / short-range); meta-GGAs dependientes de $\tau$, laplaciano $\nabla^2\rho$, ambos y potenciales `VXC-only` (`BJ06`, `TB09`, `RPP09`, `2D_PRHG07_PRP10`).

## Características principales

- **100% Pure Rust**: solo `libm` como dependencia obligatoria (`rayon` y `serde` opcionales).
- **Autodiferenciación vectorizada (`DualVec<N>`)** en [src/autodiff.rs](src/autodiff.rs): calcula $\epsilon_{\text{xc}}$ y todas las derivadas analíticas ($v_\rho, v_\sigma, v_{\nabla^2\rho}, v_\tau$) en una sola pasada sin derivación simbólica manual.
- **Evaluación sin asignaciones en heap**: chunking residente en caché L1 (256 puntos en stack) en evaluadores compuestos ([src/mixed.rs](src/mixed.rs)), correlaciones GGA/MGGA y límites FFI.
- **Paralelización nativa con Rayon** ([src/parallel.rs](src/parallel.rs)): **~50 Mpoints/s** en `XC_GGA_X_PBE` (`cargo run --release --example basic`).
- **Interfaz C ABI compatible con LibXC** ([src/ffi.rs](src/ffi.rs)): `xc_func_alloc/init/end/free`, `xc_{lda,gga,mgga}_{exc,exc_vxc}`, `xc_functional_get_number`, `xc_family_from_id`, `xc_hyb_{exx,cam}_coef`, `xc_nlc_coef`, `xc_num_aux_funcs`, `xc_aux_func_{ids,weights}`, `xc_version`, protegidos con `catch_unwind`.

## Uso rápido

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
        np,
        &rho,
        &sigma,
        None,
        &tau,
        Some(&mut zk),
        Some(&mut vrho),
        Some(&mut vsigma),
        None,
        Some(&mut vtau),
    );
}
```

## Pruebas y ejemplo

```bash
cargo clippy --lib -- -D warnings
cargo test --all-targets
cargo run --release --example basic
```
