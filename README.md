# ZeroCubeCore (`zero-cube-core`)

[![CI (Core)](https://github.com/zero-manifold/zero-cube-core/actions/workflows/ci.yml/badge.svg)](https://github.com/zero-manifold/zero-cube-core/actions/workflows/ci.yml)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)

Núcleo geométrico paramétrico 3D y servidor IPC *headless* escrito en **Rust puro** (`unsafe_code = "forbid"`), diseñado para alimentar clientes desacoplados como [`zero-cube-cad`](https://github.com/zero-manifold/zero-cube-cad).

> **Estado actual:** Fase temprana de desarrollo (`0.1.x`). Cuenta con las bases matemáticas, arena B-Rep indexada, grafo de dependencias, protocolo de mensajes y servidor Sidecar IPC operativo.

---

## Lo que funciona hoy

- **`zc-math`:** tipos matemáticos y geométricos base en `f64` sin dependencias de UI.
- **`zc-topo`:** arena topológica B-Rep basada en índices `u32` (`ids.rs`), primitivas exactas (`make_box`, `make_cylinder`, `make_cone`, `make_sphere`), superficies analíticas (`FaceSurface`), `CancelToken` (`kernel.rs`) y base de *Topological Naming* (`tnp.rs`).
- **`zc-eval`:** grafo de dependencias paramétrico (`depsgraph.rs`) y teselador *watertight* con normales analíticas y aristas de contorno para caras planas, cilíndricas, cónicas y esféricas.
- **`zc-sketch`:** parámetros libres `f64`, árbol simbólico `Expr`, derivación automática exacta para matriz Jacobiana, entidades 2D (`Point2D`, `Line2D`, `Circle2D`, `Arc2D`), restricciones geométricas/dimensionales (`Coincident`, `Horizontal`, `Vertical`, `Parallel`, `Perpendicular`, `Distance`, `Angle`, `Radius`, `EqualLength`, `Tangent`) y solver Levenberg-Marquardt con detección `OverConstrained`.
- **`zc-algos`:** detector de perfiles cerrados (contorno CCW + islas CW) y operaciones B-Rep `Extrude`, `Revolve`, `Sweep` y `Loft` con herencia TNP.
- **`zc-protocol`:** contrato serializable (`serde` / `serde_json`) compartido con `zero-cube-cad` para peticiones (`Ping`, `CreateBox`, `CreateCylinder`, `CreateSphere`, `CreateCone`), respuestas y mallas teseladas.
- **`zc-server`:** binario IPC (`stdin/stdout` JSON) listo para ejecutarse como proceso *sidecar* independiente.

---

## Estructura del workspace

```text
zero-cube-core/
├── Cargo.toml            # Workspace Rust (edition 2021, lints estrictos)
├── docs/BUILDING.md      # Guía de compilación, IPC y pruebas
└── crates/
    ├── zc-math/          # Álgebra y utilidades geométricas base
    ├── zc-topo/          # Arena B-Rep u32, Kernel/CancelToken y TNP
    ├── zc-eval/          # Grafo de dependencias paramétrico (DAG)
    ├── zc-sketch/        # Bocetos 2D, árbol Expr, Jacobiano exacto y DOF
    ├── zc-algos/         # Perfiles cerrados, Extrude y Revolve con TNP
    ├── zc-protocol/      # Contrato de mensajes IPC
    └── zc-server/        # Servidor Sidecar IPC (stdin/stdout JSON)
```

---

## Primeros pasos y descargas

- **Builds diarios (*Pre-release*):** disponibles en la pestaña [**Releases**](https://github.com/zero-manifold/zero-cube-core/releases).
- **Compilar y probar en local:** consulta [**docs/BUILDING.md**](docs/BUILDING.md).
- **Cómo contribuir (humanos y agentes):** consulta [**CONTRIBUTING.md**](CONTRIBUTING.md) y [**AGENTS.md**](AGENTS.md).

---

## Licencia

Distribuido bajo **GNU General Public License v3.0** ([`LICENSE`](LICENSE)).
