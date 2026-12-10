## Resumen

Describe brevemente qué cambia este PR y por qué.

## Tipo de cambio

Marca la opción que aplique (el título del PR debe seguir *Conventional Commits*: `feat:`, `fix:`, `docs:`, `ci:`, `chore:`):

- [ ] `fix`: corrección de bug (retrocompatible)
- [ ] `feat`: nueva funcionalidad o primitiva (retrocompatible)
- [ ] `docs` / `ci` / `chore`: documentación, CI o mantenimiento
- [ ] `breaking`: cambio incompatible en `zc-protocol` o API pública (añadir label `breaking`)

## Checklist

- [ ] El PR apunta a la rama de ciclo activa (`release/0.1.x`)
- [ ] `cargo fmt --all -- --check` pasa sin errores
- [ ] `cargo clippy --workspace --all-targets -- -D warnings` pasa sin warnings
- [ ] `cargo test --workspace` pasa al 100%
- [ ] Sin código `unsafe`, `unwrap()`, `expect()` ni `panic!()`
- [ ] Sin menciones a marcas comerciales externas en código, commits ni docs
- [ ] `README.md` actualizado (si hay funciones visibles nuevas)
