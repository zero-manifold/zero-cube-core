# Guía de contribución (`zero-cube-core`)

¡Gracias por contribuir a `zero-cube-core`! Este repositorio implementa el núcleo geométrico paramétrico *headless* y el servidor IPC (`zc-server`) en Rust puro.

---

## 1. Flujo de ramas y Pull Requests

- **Rama activa del ciclo:** abre tus ramas y apunta tus Pull Requests a la rama `release/0.X.x` activa (actualmente **`release/0.1.x`**, en transición a **`release/0.2.x`**), **no** directamente a `main`.
- **Formato del título del PR (*Conventional Commits*):**
  - `feat(scope): ...` — nueva funcionalidad o primitiva (*minor* en `0.X.x`).
  - `fix(scope): ...` — corrección de bug (*patch*).
  - `docs: ...` / `ci: ...` / `chore: ...` — documentación, CI o mantenimiento.
  - Añade la etiqueta **`breaking`** en el PR si cambias el contrato IPC (`zc-protocol`) o APIs públicas de forma incompatible (esto evita el auto-merge y exige revisión explícita).
- **Revisión:** los PRs de colaboradores externos pasan por CI, revisión automática y aprobación manual de un mantenedor antes del merge.

---

## 2. Reglas de código y licencia

- **Licencia (`GPL-3.0-only`):** todo código aportado debe ser propio o compatible con GPLv3. Está prohibido copiar código propietario o de licencias incompatibles.
- **Licencia y autoría:** toda contribución debe ser original, seguir la nomenclatura del proyecto y ser compatible con `GPL-3.0`.
- **Lints estrictos del workspace:**
  - `unsafe_code = "forbid"`
  - `unwrap_used = "deny"`, `expect_used = "deny"`, `panic = "deny"`
- **Arquitectura *headless*:** cero dependencias de ventana, UI o GPU en `zero-cube-core`. Todo cliente externo se comunica mediante `zc-protocol`.

---

## 3. Verificación antes de subir

Ejecuta los mismos checks que corre el CI:

```bash
cargo fmt --all -- --check
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace
```

Para detalles de compilación del servidor IPC, consulta [docs/BUILDING.md](docs/BUILDING.md).
