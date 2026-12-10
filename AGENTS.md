# AGENTS.md — `zero-cube-core`

Instrucciones operativas para agentes de código que trabajen en este repositorio.

## Arquitectura y límites

- **Rol:** núcleo geométrico paramétrico 3D *headless* y servidor IPC (`stdin/stdout` JSON).
- **Crates:**
  - `zc-math`: tipos matemáticos y geométricos en `f64` (tolerancia base `1e-9`).
  - `zc-topo`: arena B-Rep indexada por `u32`, `Kernel` sin estado global (`CancelToken`), superficies analíticas y TNP.
  - `zc-eval`: grafo de dependencias (`Depsgraph`) y teselador *watertight*.
  - `zc-protocol`: contrato compartido con `zero-cube-cad`.
  - `zc-server`: binario IPC.
- **Prohibido:** añadir dependencias de UI/ventana/GPU o estado global mutable.

## Reglas estrictas de Rust

- `unsafe_code = "forbid"` en todo el workspace.
- `unwrap_used = "deny"`, `expect_used = "deny"`, `panic = "deny"` (incluyendo tests: usar `Result`, `match`, `if let Ok(...)` o `assert!`).
- Si modificas `zc-protocol`, documenta el cambio como `breaking` si rompe compatibilidad con clientes existentes.

## Flujo Git, PRs y estilo

- **Rama base:** parte de `release/0.1.x` (rama de ciclo activa) y apunta el PR a `release/0.1.x`.
- **Título de PR / commits:** usar *Conventional Commits* (`feat(...)`, `fix(...)`, `docs:`, `ci:`, `chore:`) para que `release-drafter` y el versionado clasifiquen el cambio.
- **Neutralidad:** prohibido citar marcas comerciales o software externo de terceros en commits, PRs, comentarios de código o docs públicos.
- **Documentación:** actualiza `README.md` si agregas comandos o capacidades visibles.

## Verificación obligatoria

```bash
cargo fmt --all -- --check
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace
```
