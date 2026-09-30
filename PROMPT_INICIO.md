Restaura el contexto de omori.

Vamos a implementar el corazón del motor, que hoy está como `todo!()` en `crates/omori-core/src/etas.rs`. Antes de escribir, lee `CLAUDE.md` (scope V1 congelado) y ese archivo, y corre `cargo test` para partir de verde.

Plan:

1. `log_likelihood` del ETAS temporal (Ogata 1988): Σ log λ(tᵢ) − ∫ λ(t) dt sobre [t_start, t_end], con el término de compensación (la integral) resuelto analíticamente por evento.
2. `fit` (MLE) reusando `forge` — activa el path-dep en el Cargo del workspace y usa L-BFGS o DE. No reimplementes un optimizador.
3. Congela un catálogo de prueba real (CSN Chile o USGS ComCat, una región-ventana) en `data/`, y valida los parámetros ajustados contra pyETAS/SEDA con un harness en `validation/`, como en los otros motores de la familia.
4. Estilo de la familia: core sin I/O, tests deterministas. Al terminar, actualiza la bitácora del `CLAUDE.md` y guarda el contexto.

Recuerda: omori es prioridad #1 de la sub-familia sísmica y reusa `pointproc` como núcleo de proceso puntual; el `fit` va sobre `forge`. Nombre provisional — no toca aún la publicación en crates.io.
