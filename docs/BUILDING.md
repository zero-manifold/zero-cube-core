# Guía de compilación y pruebas (`zero-cube-core`)

## Requisitos previos

- **Toolchain de Rust (stable)** con `rustfmt` y `clippy`:

```bash
rustup component add rustfmt clippy
```

---

## Compilación

Compilar todo el workspace:

```bash
cargo build --workspace
```

Compilar únicamente el binario servidor IPC en modo release (`zc-server`):

```bash
cargo build --release -p zc-server
```

El binario generado quedará en:
- Linux / macOS: `target/release/zc-server`
- Windows: `target/release/zc-server.exe`

---

## Prueba rápida del servidor IPC (`zc-server`)

`zc-server` escucha peticiones JSON línea por línea en `stdin` y responde por `stdout`:

```bash
cargo run -p zc-server
```

Para integrarlo con `zero-cube-cad`, copia o apunta el binario compilado según se indica en la guía de `zero-cube-cad`.

---

## Verificación de calidad y tests

Comandos ejecutados por el CI en cada PR:

```bash
cargo fmt --all -- --check
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace
```

> Nota: El workspace prohíbe `unsafe` (`unsafe_code = "forbid"`) y deniega `unwrap_used`, `expect_used` y `panic` vía lints de Clippy.
