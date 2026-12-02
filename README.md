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
- **Autodiferenciación vectorizada (`DualVec<N>` y `Dual2<N>`)** en [src/autodiff/](src/autodiff/): calcula $\epsilon_{\text{xc}}$, todas las 1.ª derivadas analíticas ($v_\rho, v_\sigma, v_{\nabla^2\rho}, v_\tau$) y 2.ª derivadas analíticas (`fxc`) en una sola pasada.
- **Derivadas de 2.º (`fxc`), 3.er (`kxc`) y 4.º orden (`lxc`) universales** ([src/fxc.rs](src/fxc.rs), [src/kxc.rs](src/kxc.rs), [src/lxc.rs](src/lxc.rs)): todos los 712 funcionales soportan `eval_fxc`, `eval_kxc` y `eval_lxc` (con `Dual2<N>` analítico en `PW92`, `VWN`, `PBE`, `B88`, `LYP` y `B3LYP`/`PBEH`), incluyendo `par_eval_*_fxc` con Rayon.
- **Evaluación sin asignaciones en heap**: chunking residente en caché L1 en evaluadores compuestos ([src/mixed.rs](src/mixed.rs)), correlaciones GGA/MGGA y límites FFI.
- **Interfaz C ABI + Fortran 2003 compatible con LibXC 7.1.2** ([src/ffi/](src/ffi/), [include/xc.h](include/xc.h), [fortran/xc_f03_lib_m.f90](fortran/xc_f03_lib_m.f90)): `xc_func_alloc/init/end/free`, `xc_{lda,gga,mgga}_{exc,vxc,exc_vxc,fxc,kxc,lxc}`, umbrales (`dens/zeta/sigma/tau`, `fhc_enforcement`), `ext_params` (494 funcionales), descubrimiento del catálogo (`xc_number_of_functionals`, `xc_available_functional_numbers`, `xc_functional_get_name`, `xc_func_info_get_*`), `xc_hyb_{exx,cam}_coef`, `xc_nlc_coef`, protegidos con `catch_unwind`.
- **Wrapper Python compatible con `pylibxc`** ([python/rustxc/](python/rustxc/)): reemplazo directo (`RustXCFunctional` / alias `LibXCFunctional`) con soporte `do_exc`, `do_vxc`, `do_fxc`, `do_kxc` y `do_lxc`.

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

## Uso en Python (drop-in `pylibxc`)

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
    do_exc=True, do_vxc=True, do_fxc=True, do_kxc=True,
)
print(out["zk"], out["v2rho2"], out["v3rho3"])
```

## Pruebas y ejemplo

```bash
cargo clippy --lib -- -D warnings
cargo test --all-targets
cargo run --release --example basic
```
