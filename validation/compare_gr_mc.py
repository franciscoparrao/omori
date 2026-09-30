#!/usr/bin/env python3
"""Paridad G-R / Mc / Gardner-Knopoff: omori vs SeismoStats (ETH, linaje zmap).

Compara sobre el catálogo congelado:
- Mc por MAXC (+0.2) y por estabilidad del b-value (MBS) — igualdad exacta.
- b-value binado (Tinti & Mulargia 1987, el estimador de SeismoStats) y su
  incertidumbre de Shi & Bolt — igualdad numérica.
- Declustering Gardner-Knopoff Type 1 (prioridad por magnitud) — bandera de
  fondo idéntica evento a evento.

NOTA: SeismoStats requiere tiempos datetime; con floats su test temporal
degenera en silencio (los interpreta como segundos desde epoch y la ventana
queda inerte — verificado con 1.0.1). El harness pasa datetimes reales, y al
lado Rust le pasa los mismos tiempos truncados a segundo (la resolución del
astype de SeismoStats), para que ambos vean el mismo catálogo.

Uso: validation/.venv/bin/python validation/compare_gr_mc.py
(venv con `pip install seismostats`)
"""

import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
CATALOG = ROOT / "data" / "iquique2014.csv"
T0 = pd.Timestamp("2014-01-01T00:00:00")


def load():
    rows = []
    skip = True
    for line in CATALOG.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        if skip:
            skip = False
            continue
        rows.append(list(map(float, line.split(","))))
    rows.sort(key=lambda r: r[0])
    # Tiempo truncado a segundo entero (resolución datetime64[s]).
    for r in rows:
        r[0] = int(r[0] * 86400.0)
    return rows


def run_rust(rows):
    with tempfile.NamedTemporaryFile("w", suffix=".csv", delete=False) as f:
        for r in rows:
            f.write(f"{r[0] / 86400.0:.12f},{r[1]},{r[2]},{r[3]},{r[4]}\n")
        tmp = f.name
    out = subprocess.run(
        ["cargo", "run", "--release", "-q", "-p", "omori-core",
         "--example", "parity_dump", "--", tmp],
        cwd=ROOT, capture_output=True, text=True, check=True,
    ).stdout
    Path(tmp).unlink()
    vals = {}
    for line in out.splitlines():
        k, v = line.split()
        vals[k] = v
    return vals


def run_seismostats(rows):
    from seismostats.analysis import (ClassicBValueEstimator,
                                      GardnerKnopoffType1, GardnerKnopoffWindow,
                                      estimate_mc_b_stability, estimate_mc_maxc,
                                      shi_bolt_confidence)
    df = pd.DataFrame(rows, columns=["time", "longitude", "latitude", "depth", "magnitude"])
    df["time"] = T0 + pd.to_timedelta(df["time"], unit="s")
    mags = df["magnitude"].values

    mc_maxc, _ = estimate_mc_maxc(mags, fmd_bin=0.1, correction_factor=0.2)
    mc_mbs, _ = estimate_mc_b_stability(mags, delta_m=0.1)
    b = ClassicBValueEstimator().calculate(mags, mc=mc_maxc, delta_m=0.1)
    se = shi_bolt_confidence(mags[mags >= mc_maxc - 0.05], b)
    gk = GardnerKnopoffType1(GardnerKnopoffWindow(), fs_time_prop=1.0)
    flags = np.asarray(gk(df), dtype=bool)
    return {
        "mc_maxc": mc_maxc, "mc_mbs": mc_mbs, "b_tinti": b, "b_std_error": se,
        "gk1_background": int(flags.sum()),
        "gk1_flags": "".join("1" if x else "0" for x in flags),
    }


def main():
    rows = load()
    print(f"{len(rows)} eventos (tiempos truncados a segundo)")
    rust = run_rust(rows)
    sst = run_seismostats(rows)

    failures = []

    def num(name, tol):
        a, b = float(rust[name]), float(sst[name])
        rel = abs(a - b) / max(abs(b), 1e-12)
        ok = rel <= tol
        print(f"{name:<14} omori={a:<14.8g} seismostats={b:<14.8g} rel={rel:.2e}{'' if ok else '  <-- FALLA'}")
        if not ok:
            failures.append(name)

    num("mc_maxc", 1e-9)
    num("mc_mbs", 1e-9)
    num("b_tinti", 1e-6)
    num("b_std_error", 1e-6)  # orden de suma numpy + b de entrada: ~1e-8
    num("gk1_background", 0)
    same = rust["gk1_flags"] == sst["gk1_flags"]
    print(f"{'gk1_flags':<14} {'IDENTICAS' if same else 'DIFIEREN'} evento a evento")
    if not same:
        d = [i for i, (a, b) in enumerate(zip(rust["gk1_flags"], sst["gk1_flags"])) if a != b]
        print(f"   difieren en {len(d)} eventos: {d[:20]}")
        failures.append("gk1_flags")

    if failures:
        print("\nFALLA:", ", ".join(failures))
        sys.exit(1)
    print("\nOK: omori == SeismoStats en Mc (MAXC, MBS), b-value (Tinti-Mulargia),")
    print("    Shi-Bolt y Gardner-Knopoff Type 1 (particion identica).")


if __name__ == "__main__":
    main()
