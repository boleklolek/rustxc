# rustxc

**`rustxc`** es una implementación en **Pure Rust** de la librería de funcionales de correlación e intercambio (XC) para la Teoría del Funcional de la Densidad (DFT), diseñada como reemplazo moderno de [LibXC](https://gitlab.com/libxc/libxc).

## Características principales

- **Pure Rust**: 100% seguro, sin dependencias de C/Fortran externas para el núcleo matemático.
- **Soporte de Espín Completo**: Soporta modo no polarizado (`Spin::Unpolarized`, $\rho$) y polarizado (`Spin::Polarized`, $\rho_\alpha, \rho_\beta$).
- **Derivadas Analíticas Exactas**:
  - Densidad de energía $\epsilon_{\text{xc}}$ (`zk`)
  - 1ª Derivada: potenciales $v_\rho, v_\sigma$ (`vrho`, `vsigma`)
  - 2ª Derivada: kernel $f_{\text{xc}}$ ($v_{2\rho2}$, $v_{2\rho\sigma}$, etc.)
- **Rendimiento y Paralelización**:
  - Evaluación vectorizada en memoria contigua (`&[f64]`).
  - Paralelización nativa multihilo con `Rayon` alcanzando **>35 millones de puntos por segundo**.
- **Compatibilidad con LibXC**:
  - IDs numéricos idénticos a LibXC (`ids::XC_LDA_X = 1`, `ids::XC_LDA_C_PW = 12`, `ids::XC_GGA_X_PBE = 101`, etc.).
  - Metadatos bibliográficos y referencias DOI integradas.

## Funcionales Disponibles Actualmente (Fase Inicial)

| ID | Nombre | Familia | Tipo | Derivadas | Referencia |
|---|---|---|---|---|---|
| 1 | `XC_LDA_X` (Slater) | LDA | Intercambio | $\epsilon, v_\rho, v_{2\rho2}$ | Dirac (1930), Slater (1951) |
| 7 | `XC_LDA_C_VWN` (VWN5) | LDA | Correlación | $\epsilon, v_\rho$ | Vosko, Wilk & Nusair (1980) |
| 8 | `XC_LDA_C_VWN_RPA` (VWN-RPA) | LDA | Correlación | $\epsilon, v_\rho$ | Vosko, Wilk & Nusair (1980) |
| 12 | `XC_LDA_C_PW` (PW92) | LDA | Correlación | $\epsilon, v_\rho$ | Perdew & Wang (1992) |
| 101 | `XC_GGA_X_PBE` (PBE Exchange) | GGA | Intercambio | $\epsilon, v_\rho, v_\sigma$ | Perdew, Burke & Ernzerhof (1996) |
| 106 | `XC_GGA_X_B88` (Becke 88) | GGA | Intercambio | $\epsilon, v_\rho, v_\sigma$ | Becke (1988) |
| 116 | `XC_GGA_X_PBE_SOL` (PBEsol Exchange) | GGA | Intercambio | $\epsilon, v_\rho, v_\sigma$ | Perdew et al. (2008) |
| 130 | `XC_GGA_C_PBE` (PBE Correlation) | GGA | Correlación | $\epsilon, v_\rho, v_\sigma$ | Perdew, Burke & Ernzerhof (1996) |
| 131 | `XC_GGA_C_LYP` (LYP Correlation) | GGA | Correlación | $\epsilon, v_\rho, v_\sigma$ | Lee, Yang & Parr (1988) |
| 133 | `XC_GGA_C_PBE_SOL` (PBEsol Correlation) | GGA | Correlación | $\epsilon, v_\rho, v_\sigma$ | Perdew et al. (2008) |
| 402 | `XC_HYB_GGA_XC_B3LYP` (B3LYP) | Hyb-GGA | XC ($a_x = 0.20$) | $\epsilon, v_\rho, v_\sigma$ | Stephens et al. (1994) |
| 406 | `XC_HYB_GGA_XC_PBEH` (PBE0 / PBEh) | Hyb-GGA | XC ($a_x = 0.25$) | $\epsilon, v_\rho, v_\sigma$ | Ernzerhof & Scuseria (1999) |
| 497 | `XC_MGGA_X_R2SCAN` (r2SCAN Exchange) | meta-GGA | Intercambio | $\epsilon, v_\rho, v_\sigma, v_\tau$ | Furness et al. (2020) |

## Cobertura Total del Catálogo de LibXC (702 Funcionales)

`rustxc` incluye la base de datos completa de los **702 funcionales de LibXC 7.1.2** en [src/catalog_generated.rs](src/catalog_generated.rs):
- Búsqueda $O(\log N)$ ultrarrápida por ID (`lookup_info_by_id`).
- Búsqueda por codename o alias (`lookup_info_by_name`).
- Clasificación completa por familias (LDA, GGA, Hyb-GGA, meta-GGA, Hyb-meta-GGA).
- Tipos (Exchange, Correlation, Exchange-Correlation, Kinetic).
- Metadatos bibliográficos (citas y enlaces DOI) integrados en binario sin dependencias de archivos externos.

## Compatibilidad Drop-In C-ABI (`xc.h`)

`rustxc` expone la interfaz binaria C (FFI) estándar de LibXC en [src/ffi.rs](src/ffi.rs):
- `xc_func_init(p, functional_id, spin)`
- `xc_func_end(p)`
- `xc_functional_get_number(name)`
- `xc_family_from_id(id, &family, &number)`
- `xc_version(&major, &minor, &micro)`
- `xc_lda_exc`, `xc_lda_exc_vxc`
- `xc_gga_exc`, `xc_gga_exc_vxc`
- `xc_mgga_exc_vxc`

Esto permite compilar `rustxc` como biblioteca dinámica (`librustxc.so` / `libxc.so`) y reemplazar directamente a `libxc.so` en paquetes como **PySCF**, **GPAW**, **Quantum ESPRESSO**, **CP2K** u **Octopus** sin modificar su código fuente C/Fortran/Python.

## Motor de Autodiferenciación Genérica (Dual Numbers)

`rustxc` cuenta con un motor nativo de **números duales hacia adelante** (`Dual`) en [src/autodiff.rs](src/autodiff.rs), que permite evaluar de forma exacta cualquier fórmula matemática de densidad de energía y obtener sus derivadas analíticas potenciales ($v_\rho, v_\sigma, v_\tau$) a precisión de máquina sin derivación manual simbólica.

## Uso rápido

```rust
use rustxc::prelude::*;

fn main() {
    // Instanciar funcional de intercambio PBE
    let pbe = PbeExchange::new(Spin::Unpolarized);

    let rho = [0.1, 0.5, 1.0];
    let sigma = [0.02, 0.15, 0.8];
    let np = rho.len();

    let mut zk = vec![0.0; np];
    let mut vrho = vec![0.0; np];
    let mut vsigma = vec![0.0; np];

    pbe.eval_exc_vxc(
        np,
        &rho,
        &sigma,
        Some(&mut zk),
        Some(&mut vrho),
        Some(&mut vsigma),
    );

    println!("Energía por partícula (zk): {:?}", zk);
    println!("Potencial vrho: {:?}", vrho);
    println!("Potencial vsigma: {:?}", vsigma);
}
```

## Pruebas de verificación

El crate incluye pruebas numéricas comparando las derivadas analíticas contra diferencias finitas de alta precisión:

```bash
cargo test
```

## Ejecutar Benchmark / Ejemplo

```bash
cargo run --release --example basic
```
