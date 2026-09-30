#!/usr/bin/env python3
"""Paridad del estimador de Weichert (1980): omori vs SeismoStats.

Construye un catálogo sintético G-R (b=1, a=5) con periodos de completitud
escalonados por magnitud, y compara `gr::b_value_weichert` (bines
{mag, duración, conteo}) contra `estimate_b_weichert` de SeismoStats
(fechas + tabla de completitud): b, error estándar y tasa anual en el corte.

Uso: validation/.venv/bin/python validation/compare_weichert.py
"""

import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent

B_TRUE, A_TRUE, DM = 1.0, 5.0, 0.5
MAGS = np.arange(4.0, 7.01, DM)                       # centros de bin
DURATIONS = np.array([10, 20, 40, 80, 150, 200, 300])  # años de completitud
LAST_YEAR = 2020

TOL_B = 0.01       # 1%: convenciones de duración (años enteros vs fraccional)
TOL_RATE = 0.05


def bin_counts():
    lo = 10.0 ** (A_TRUE - B_TRUE * (MAGS - DM / 2))
    hi = 10.0 ** (A_TRUE - B_TRUE * (MAGS + DM / 2))
    return np.round((lo - hi) * DURATIONS).astype(int)


def run_rust(counts):
    with tempfile.NamedTemporaryFile("w", suffix=".csv", delete=False) as f:
        for m, d, n in zip(MAGS, DURATIONS, counts):
            f.write(f"{m},{d},{n}\n")
        tmp = f.name
    out = subprocess.run(
        ["cargo", "run", "--release", "-q", "-p", "omori-core",
         "--example", "parity_dump", "--", "--weichert", tmp],
        cwd=ROOT, capture_output=True, text=True, check=True,
    ).stdout
    Path(tmp).unlink()
    return {k: float(v) for k, v in (line.split() for line in out.splitlines())}


def run_seismostats(counts):
    from seismostats.analysis import estimate_b_weichert
    mags, dates = [], []
    for m, d, n in zip(MAGS, DURATIONS, counts):
        start = LAST_YEAR - d
        for i in range(n):
            mags.append(m)
            # fechas uniformes dentro del periodo de completitud del bin
            year = start + (i + 0.5) / n * d
            dates.append(pd.Timestamp(f"{int(year)}-01-01")
                         + pd.Timedelta(days=(year % 1) * 365.25))
    completeness = np.array(
        [[m - DM / 2, LAST_YEAR - d] for m, d in zip(MAGS, DURATIONS)]
    )
    b, std_b, rate, std_rate, a = estimate_b_weichert(
        magnitudes=np.array(mags),
        times=np.array(dates, dtype="datetime64[s]"),
        completeness_table=completeness,
        mag_max=MAGS[-1] + DM / 2,
        last_year=LAST_YEAR,
        delta_m=DM,
    )
    return {"w_b": b, "w_b_std": std_b, "w_rate": rate}


def main():
    counts = bin_counts()
    print("conteos por bin:", dict(zip(MAGS, counts)))
    rust = run_rust(counts)
    sst = run_seismostats(counts)
    failures = []
    for k, tol in (("w_b", TOL_B), ("w_b_std", 0.10), ("w_rate", TOL_RATE)):
        rel = abs(rust[k] - sst[k]) / max(abs(sst[k]), 1e-12)
        ok = rel <= tol
        print(f"{k:<8} omori={rust[k]:<12.6f} seismostats={sst[k]:<12.6f} rel={rel:.3%}{'' if ok else '  <-- FALLA'}")
        if not ok:
            failures.append(k)
    if failures:
        print("\nFALLA:", ", ".join(failures))
        sys.exit(1)
    print(f"\nOK: Weichert de omori == SeismoStats (b verdadero = {B_TRUE}).")


if __name__ == "__main__":
    main()
