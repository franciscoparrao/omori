# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

# omori — Sismicidad y réplicas (catálogos + ETAS)

> **Estado:** V1 completo con paridad externa (2026-07-12). ETAS (MLE + simulación + **pronóstico de tasa**) idéntico a **SAPP::etasap (Ogata)**; Reasenberg idéntico evento a evento a **cluster2000x (Fortran USGS)**; b-value (Tinti-Mulargia), Shi-Bolt, Weichert, Mc (MAXC, MBS) y G-K Type 1 idénticos a **SeismoStats (ETH)**. 33 tests en verde. GFT solo tiene validación sintética (SeismoStats no lo trae).
> Sub-familia sísmica (4 motores): `omori`, `tremor`, `asperity`, `fragility`. Prioridad de construcción: **#1 de 4** (por sinergia — ver al final).
> Familia de motores Rust del autor: SurtGIS, Smelt, Forge, Nowcast, Hydroflux, Anvil, Cantus, Strandline, Criterium.
> Nombre provisional — verificar disponibilidad en crates.io antes de publicar.

## Qué es

Motor de estadística de catálogos sísmicos y pronóstico de réplicas. El 'zmap/pyETAS en Rust' de la familia. Los sismos son un proceso puntual espacio-temporal marcado; ETAS (Ogata 1988) es un proceso autoexcitante — por eso reusa `pointproc` directamente.

Chile tiene el catálogo sísmico más rico del mundo (CSN). Analizarlo (b-value, completitud, réplicas, ETAS) hoy se hace con zmap (MATLAB) o scripts Python lentos y frágiles. Un motor compilado que reuse pointproc lo hace rápido, reproducible y single-binary.

## Comandos

```sh
cargo test                                  # suite completa (rápida, determinista)
cargo test -p omori-core gr::               # tests de un módulo
cargo test b_value_recovers_synthetic       # un test por nombre
cargo run --release -p omori-cli -- catalogo.csv          # CLI (binario se llama `omori`)
cargo run --release -p omori-cli -- catalogo.csv --etas    # + ajuste ETAS (usar release: el MLE es O(n²) por evaluación)
python3 validation/compare_etas.py          # paridad ETAS vs referencia numpy/scipy
python3 validation/fetch_catalog.py         # re-congela data/iquique2014.csv (¡solo con revalidación!)
```

No hay lint/format configurado más allá de los defaults (`cargo fmt`, `cargo clippy`).

## Arquitectura

Workspace de dos crates (patrón `core` sin I/O + `cli`, común a toda la familia):

- **`crates/omori-core`** — algoritmos puros, deterministas, sobre estructuras en memoria. **Sin I/O**; única dependencia: `forge-core` (path-dep a `../forge/forge-core`, publicado como `metalforge`, se importa como `forge_core`) para el optimizador del MLE y el RNG sembrable de la simulación.
  - `catalog` — `Event` (time/lon/lat/depth/mag, todo `f64`; tiempo en escala consistente, p. ej. días decimales) y `Catalog`. Todo lo demás opera sobre estos tipos.
  - `gr` — Gutenberg-Richter: b-value (Aki-Utsu MLE; Tinti & Mulargia 1987 exacto para binados — el de SeismoStats; Weichert 1980 para periodos de completitud variables), error (Shi & Bolt con ln 10 exacto / Fisher), a-value, tasa anual. **Convención de corte:** `mc` es el centro del bin mínimo; el corte efectivo `mc − dm/2` se aplica DENTRO de las funciones (robusto al redondeo flotante de magnitudes binadas) — no restar el medio bin en el llamador.
  - `completeness` — Mc por MAXC (+corrección), GFT (Wiemer & Wyss 2000) y MBS (Cao & Gao 2002).
  - `omori` — ley modificada de Omori-Utsu: tasa, conteo esperado (integral analítica, caso especial p=1) y ajuste MLE por secuencia (Ogata 1983, vía forge).
  - `decluster` — Gardner-Knopoff en tres variantes: v0 (greedy temporal), encadenada (réplica de réplica propaga) y **Type 1** (prioridad por magnitud con ventana de premonitores, semántica hmtk/SeismoStats — validada exacta); Reasenberg 1985 (port fiel de `cluster2000x.f` USGS: τ dinámico acotado [τmin, τmax], zona de interacción `rfact·r(Mᵢ)+r(M_mayor)` con tope 30 km, distancia hipocentral con `delaz` geocéntrico, fusión de clusters; decisiones documentadas en el módulo: `rmain=0` para no clusterizados, sin ajuste de errores de localización). `ReasenbergOutput` expone membresía por cluster (útil para extraer secuencias para el Omori MLE) y `background()`.
  - `etas` — ETAS temporal (Ogata 1988) completo: `conditional_intensity`, `log_likelihood` (compensador analítico, reusa `omori::expected_count`; devuelve `−∞` en parámetros inadmisibles para que forge los rechace), `simulate`/`simulate_from` (thinning de Ogata 1981, condicionable a historia observada, determinista por semilla, tope anti-supercrítico), `fit`/`fit_seeded` (MLE con L-SHADE; `mu`,`k`,`c` en log10) y **pronóstico de tasa**: `expected_count_window` (analítico, 1ª generación — cota inferior), `branching_ratio` (Helmstetter-Sornette; `+∞` si p≤1 o β≤α) y `forecast` (Monte Carlo con cascadas completas, streams por `mix_seed`, cuantiles + P(≥1)). Es el insumo para `nowcast`. OJO: en ventanas dominadas por réplicas el n ajustado puede salir ≥1 (sesgo conocido); el CLI lo etiqueta.
- **`crates/omori-cli`** — binario `omori`: parsea CSV (con o sin encabezado, `#` comenta) y reporta Mc, b-value ± error, a-value y declustering; `--etas` agrega el ajuste MLE sobre M ≥ Mc.
- **`data/iquique2014.csv`** — catálogo de prueba CONGELADO (Iquique 2014, USGS ComCat, M≥4, 718 eventos; tiempo en días desde 2014-01-01). No re-congelar sin re-correr la validación.
- **`validation/`** — harnesses de paridad (todos corren sobre el catálogo congelado):
  - `compare_etas.py` — verosimilitud y MLE vs implementación independiente numpy/scipy.
  - `compare_etas_sapp.py` + `etas_sapp.R` — MLE vs `SAPP::etasap` (R, código de Ogata; instalar SAPP de CRAN). Paridad lograda: 5 parámetros y logL idénticos.
  - `compare_reasenberg.py` — partición de clusters evento a evento vs `cluster2000x` compilado (`reference/cluster2000x_gfortran.f`, parche mínimo `.eq.`→`.eqv.`; compilar con `gfortran -std=legacy -w`). Paridad exacta lograda. Ambos lados consumen el mismo catálogo cuantizado (minuto / 0.01 arcmin), generado por el harness; el volcador Rust es `omori-core/examples/reasenberg_dump.rs`.
  - `compare_gr_mc.py` y `compare_weichert.py` — b (Tinti-Mulargia), Shi-Bolt, MAXC, MBS, G-K Type 1 (partición idéntica) y Weichert vs **SeismoStats** (venv en `validation/.venv`: `pip install seismostats`). Paridad exacta lograda. OJO: SeismoStats exige tiempos datetime — con floats su ventana temporal degenera en silencio (verificado en 1.0.1; los harnesses ya lo manejan). Volcador Rust: `omori-core/examples/parity_dump.rs`.

Los tests viven en cada módulo (`#[cfg(test)]`) y usan catálogos sintéticos deterministas (sin RNG) — p. ej. `gr` genera magnitudes por cuantiles de la exponencial truncada y verifica que el estimador recupere el b conocido. Mantener ese estilo: nada de aleatoriedad no sembrada.

## Scope V1 (CONGELADO — resistir scope creep, como strandline)

1. I/O de catálogo (CSV / QuakeML): lat, lon, prof, magnitud, tiempo.
2. Gutenberg-Richter: b-value (MLE Aki-Utsu + Weichert), a-value, incertidumbre.
3. Magnitud de completitud Mc (MAXC, GFT, MBS).
4. Declustering (Gardner-Knopoff, Reasenberg) → catálogo de fondo vs réplicas.
5. Ley de Omori-Utsu (decaimiento temporal de réplicas).
6. ETAS (Ogata 1988): estimación ML de parámetros + simulación + pronóstico de tasa.
7. Tasas de sismicidad grilladas y mapas (vía surtgis).

**Fuera de V1:** Localización/inversión de forma de onda, tomografía, mecanismos focales (eso es sismología instrumental, no manejo de sismicidad).

## Reuso del ecosistema (no reinventar)

- `pointproc` — NÚCLEO: proceso puntual espacio-temporal marcado; ETAS es un self-exciting point process.
- `forge` — optimizador (L-BFGS / DE) para el MLE de ETAS.
- `surtgis` — grillado y mapas de tasa.
- `smelt` — opcional, features para clasificación de secuencias.

Reuso vía path-dep (patrón de `nowcast`); ver el bloque comentado en `Cargo.toml`.

## Sinergia

Alimenta `nowcast` — **integración realizada** (2026-07-12): el crate `nowcast-omori` (en el workspace de nowcast) expone la tasa ETAS causal por paso como `SeismicityForcing`/`seismicity_trigger`, fusionable con lluvia I-D vía `MultiNowcast` (caso de uso: debilitamiento post-sísmico de laderas). Reuso directo de pointproc = la sinergia más fuerte de los cuatro. Independiente de los otros tres motores sísmicos — es la base de la que parten (recurrencia G-R la consume `asperity`).

## Validación numérica (objetivo)

Paridad contra: **zmap / pyETAS / SEDA / etas.py (R/Python), sobre catálogo CSN Chile (o USGS ComCat).** El harness irá en `validation/` con el catálogo congelado en `data/`, como en los otros motores de la familia.

## Software paper (objetivo)

Venue candidato: **Seismological Research Letters / Seismica / Computers & Geosciences**

## Próximos pasos

1. GFT: única rutina sin paridad externa (SeismoStats trae estimate_mc_ks, no GFT; zmap es MATLAB). Opciones: implementar mc_ks, o paridad GFT vs zmap con valores publicados.
3. Pronóstico de tasa ETAS (integra con `nowcast`); grillado de tasas vía `surtgis`; integrar `pointproc`.
4. Bindings PyO3 (`omori-py`); QuakeML en el CLI.

## Prioridad #1 — por qué

Máxima sinergia (reusa `pointproc` directo) + menor carga de datos (solo un catálogo CSV) + alimenta `nowcast` + es el clásico 'motor de métodos + software paper' que mejor encaja con la familia. El más tractable como primer motor sísmico.

## Convenciones

- Stack: `core` (sin I/O) + `cli` + PyO3 + (WASM si aplica), determinista, validado vs estándar de oro. Reuso de motores hermanos vía path-dep (patrón de `nowcast`).
- Código y docs en español (comentarios `//!`/`///` incluidos); referencias bibliográficas en cada función (autor + año).
- El desarrollo vive en este repo; este CLAUDE.md es el documento de diseño que lo guía.
- No cruzar contexto persistente con otros proyectos.

## Bitácora

- 2026-07-12 (7): **Trigger sísmico entregado a nowcast**: crate `nowcast-omori` (vive en el workspace de nowcast, patrón `nowcast-insar`) con `SeismicityForcing` (serie causal de tasa ETAS por paso, cursor sobre catálogo ordenado) + `seismicity_trigger`. 4 tests + doctest en verde; workspace nowcast completo en verde. La sinergia que justificó la prioridad #1 está cerrada.
- 2026-07-12 (6): **Pronóstico de tasa ETAS** (cierra el scope V1): `expected_count_window` (analítico 1ª gen, validado vs integral numérica), `branching_ratio` (valor conocido testeado), `simulate_from` (continuación condicionada a historia; `simulate` ahora delega) y `forecast` MC (cuantiles, P(≥1), determinista por `mix_seed`). CLI: n + pronósticos a 7/30 días con etiqueta de régimen supercrítico. Iquique: n=1.016 (supercrítico leve, sesgo típico de ventana de réplicas); 30 días → media 26.3 [q05 3, q95 73], P(≥1)=100%. 33 tests.
- 2026-07-12 (5): **Paridad SeismoStats (ETH, sucesor de zmap).** Nuevo `gr::b_value_tinti_mulargia` (MLE exacto binado — el estimador de SeismoStats; Utsu es su aproximación de 1er orden), Shi-Bolt corregido a ln 10 exacto, `decluster::gardner_knopoff_type1` (prioridad por magnitud + premonitores, haversine 6371.227). Harnesses `compare_gr_mc.py` (MAXC, MBS, b, Shi-Bolt idénticos; G-K Type 1 partición idéntica evento a evento) y `compare_weichert.py` (b/err/tasa idénticos). Hallazgo: bug de SeismoStats 1.0.1 con tiempos float (ventana temporal degenera en silencio) — los harnesses pasan datetimes. 29 tests.
- 2026-07-12 (4): **Paridad externa lograda.** (a) Reasenberg: `cluster2000x.f` compilado con gfortran (parche mínimo `.eqv.`); harness con catálogo cuantizado idéntico para ambos lados (HYPO71-2000 vs CSV) → partición IDÉNTICA evento a evento (12 clusters, 170 independientes). (b) ETAS: `SAPP::etasap` (R, código de Ogata, verosimilitud exacta, partida genérica independiente) → los 5 parámetros y logL idénticos en todos los dígitos impresos. Requisitos solo-validación: gfortran, R + SAPP.

- 2026-07-11: Scaffold creado. Alcance V1 congelado. Prioridad #1 asignada por sinergia con el ecosistema.
- 2026-07-11: Esqueleto Cargo (core+cli, std-only). G-R, Mc (MAXC), Omori-Utsu, Gardner-Knopoff v0 e intensidad ETAS implementados y testeados (9 tests). `etas::{log_likelihood,fit}` quedan `todo!()`.
- 2026-07-12: ETAS temporal completo — `log_likelihood` exacta (compensador analítico validado vs integración numérica), `simulate` (thinning, RNG de forge) y `fit` MLE (L-SHADE de forge, log-espacio). Path-dep de forge activado (`metalforge` v0.1.6). Catálogo Iquique 2014 (ComCat, 718 ev) congelado en `data/`; harness `validation/compare_etas.py`: paridad logL exacta (|Δ|<1e-4) y MLE idéntico a scipy L-BFGS-B (<0.002% en los 5 parámetros). CLI `--etas`. 13 tests.
- 2026-07-12 (3): Reasenberg (1985) portado fiel desde `cluster2000x.f` (descargado de USGS, congelado en `validation/reference/`): defaults del Fortran (τ0=τmin=2d, τmax=10d, p=0.99, xk=0.5, rfact=10), τ dinámico por evento (fijo durante su barrido, como el Fortran), `rtest` con radios de grieta (Kanamori-Anderson, 30 bar), `delaz` geocéntrico, fusión hacia el cluster más antiguo. Tests: crecimiento del look-ahead vía puente, fusión de clusters enlazados, independientes, sanidad de delaz. Iquique: fondo 170 / 12 clusters (menos agresivo que G-K, como reporta la literatura). CLI lo imprime con xmeff=Mc. 26 tests.
- 2026-07-12 (2): Estimadores V1 — Weichert 1980 (bisección + varianza de Fisher + tasa eq. 16), Mc por GFT y MBS, Omori-Utsu MLE por secuencia (forge), Gardner-Knopoff encadenado. **Fix importante:** el corte `mc − dm/2` se movió adentro de las funciones de `gr` (antes `completeness` restaba el medio bin dos veces, sesgando b, y el filtro `m >= mc` en centros de bin era frágil en float). Con el fix, GFT converge en Iquique (Mc=4.30, R=4.5%, 95%); MAXC/GFT/MBS coinciden. Paridad ETAS re-verificada. 22 tests.
- 2026-07-20: **nota de consumo (desde asperity)**: `gr::a_value` devuelve la `a` de CONTEO (`log10 N(≥mc) + b·mc`), NO anualizada — `N` es el total de eventos sobre el lapso del catálogo. Un consumidor que quiera TASA anual (p. ej. `asperity::GutenbergRichter::from_catalog` para PSHA) debe restar `log10(duración_en_años)`. omori no lo hace porque `Event::time` es de unidad definida por el llamador (días típicamente), así que no conoce el lapso en años. Detectado al activar la cadena omori→asperity end-to-end con el catálogo real del norte de Chile.
