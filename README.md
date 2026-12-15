# ZeroCube Core

**Núcleo geométrico B-Rep y servidor de modelado CAD paramétrico en Rust.**

[Releases](https://github.com/zero-manifold/zero-cube-core/releases) • [Compilación](docs/BUILDING.md) • [Contribuir](CONTRIBUTING.md) • [Guía para Agentes](AGENTS.md) • [Issues](https://github.com/zero-manifold/zero-cube-core/issues)

---

## Qué es ZeroCube Core

ZeroCube Core es el motor de geometría y cómputo que impulsa al ecosistema ZeroCube. Está diseñado desde cero en Rust puro para ofrecer precisión matemática en doble precisión (`f64`), estabilidad topológica y automatización nativa mediante protocolos abiertos.

* **Precisión de ingeniería:** Geometría B-Rep exacta en `f64` con soporte para primitivas, sólidos, operaciones booleanas, filetes, chaflanes, vaciados y teselación *watertight*.
* **Diseño paramétrico y croquis 2D:** Resolvedor de restricciones geométricas y dimensionales con grafo de dependencias incremental y nombrado topológico persistente (TNP).
* **Listo para automatización e IA:** Servidor IPC de baja latencia y soporte nativo para el protocolo MCP (*Model Context Protocol*), permitiendo que asistentes y scripts construyan, validen y exporten piezas programáticamente.
* **Intercambio estándar:** Importación y exportación en formatos STEP, STL y 3MF, además de verificación de manufacturabilidad (DFM).
* **Seguro y desacoplado:** Sin estado global mutable, sin código `unsafe` y completamente independiente de la interfaz gráfica.

---

## Inicio rápido

Si deseas probar el servidor o ejecutar la suite de verificación localmente:

```bash
git clone https://github.com/zero-manifold/zero-cube-core.git
cd zero-cube-core
cargo test --workspace
```

Para iniciar el servidor del núcleo:

```bash
cargo run --release -p zc-server
```

> ¿Buscas compilar para desarrollo o revisar los requisitos del sistema? Consulta la [guía de compilación](docs/BUILDING.md) y los detalles de arquitectura en [READMEFULL.md](READMEFULL.md).

---

## Descargas y versiones

* **Versiones estables y de desarrollo:** Los binarios precompilados (incluyendo compilaciones *nightly*) se publican en la página de [Releases](https://github.com/zero-manifold/zero-cube-core/releases).

---

## Contribuir y reportar problemas

Las contribuciones son bienvenidas. Antes de enviar un Pull Request, revisa [CONTRIBUTING.md](CONTRIBUTING.md) y las reglas del repositorio en [AGENTS.md](AGENTS.md).

Si encuentras un error o quieres proponer una mejora, abre un ticket en [GitHub Issues](https://github.com/zero-manifold/zero-cube-core/issues) incluyendo tu sistema operativo, la versión o commit y los pasos para reproducirlo.

---

## Licencia

- **Código fuente:** `GPL-3.0-only` — consulta [LICENSE](LICENSE).
- **Marca, logo e iconos propios:** consulta [BRAND_AND_ARTWORK_LICENSE.md](BRAND_AND_ARTWORK_LICENSE.md).
