# omori

Estadística de catálogos sísmicos y modelado de réplicas (ETAS) en Rust.
Prioridad #1 de la sub-familia sísmica del ecosistema (ver `CLAUDE.md`).

## Estado

Núcleo V1 operativo. Implementado y testeado:

- Gutenberg-Richter: b-value (Aki-Utsu MLE; Weichert 1980 con periodos de
  completitud variables) + error (Shi-Bolt / Fisher), a-value, tasa anual.
- Magnitud de completitud Mc: MAXC, GFT (Wiemer & Wyss 2000) y MBS (Cao & Gao 2002).
- Ley modificada de Omori-Utsu: tasa, conteo esperado y ajuste MLE por secuencia.
- Declustering: Gardner-Knopoff (greedy y con encadenamiento) y Reasenberg
  1985 (port de cluster2000x.f, USGS).
- ETAS temporal (Ogata 1988) completo: intensidad condicional,
  log-verosimilitud exacta (compensador analítico), simulación por thinning
  (determinista por semilla, condicionable a historia), ajuste MLE reusando
  `forge` (L-SHADE) y pronóstico de tasa (analítico de 1ª generación +
  Monte Carlo con cascadas, cuantiles y P(≥1); razón de ramificación).

Validado sobre el catálogo congelado de Iquique 2014 (`data/iquique2014.csv`,
USGS ComCat, M≥4):

- ETAS: MLE idéntico a `SAPP::etasap` (código de Ogata) y a una referencia
  numpy/scipy independiente (`validation/compare_etas_sapp.py`, `compare_etas.py`).
- Reasenberg: partición de clusters idéntica evento a evento contra el
  `cluster2000x` original (Fortran USGS) compilado (`validation/compare_reasenberg.py`).
- b-value (Tinti-Mulargia), Shi-Bolt, Weichert, Mc (MAXC, MBS) y
  Gardner-Knopoff Type 1: idénticos a SeismoStats/ETH
  (`validation/compare_gr_mc.py`, `compare_weichert.py`).

## Uso

```sh
cargo run --release -p omori-cli -- catalogo.csv          # Mc, b-value, declustering
cargo run --release -p omori-cli -- catalogo.csv --etas   # + ajuste ETAS (MLE)
cargo test                                                # suite (determinista)
python3 validation/compare_etas.py                        # paridad vs numpy/scipy
```

Formato del CSV: columnas `time,lon,lat,depth,mag` (tiempo en días decimales;
`#` comenta; encabezado opcional).

## Licencia

El código se distribuye bajo MIT o Apache-2.0, a elección de quien lo use (`LICENSE-MIT`, `LICENSE-APACHE`).

### Datos de terceros

- `data/iquique2014.csv`: catálogo USGS ComCat (dominio público, U.S. Geological Survey).
- `validation/reference/cluster2000x*.f`: código Fortran cluster2000x del USGS (dominio público).

## Citación

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25545538.svg)](https://doi.org/10.5281/zenodo.25545538)

Parra, F. (2026). omori: earthquake catalogue statistics and aftershock (ETAS) modelling in Rust (v0.1.0). Zenodo. https://doi.org/10.5281/zenodo.25545538

GitHub muestra la cita en formato APA y BibTeX desde `CITATION.cff` («Cite this repository»).
