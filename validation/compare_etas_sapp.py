#!/usr/bin/env python3
"""Paridad del MLE de ETAS: omori vs SAPP::etasap (R, código de Ogata).

Corre `omori --etas` y `etas_sapp.R` sobre el catálogo congelado (mismo corte
M >= Mc − dm/2, misma ventana, mismo m0 = Mc) y compara los cinco parámetros y
la log-verosimilitud. SAPP parte de un punto inicial genérico e independiente:
la coincidencia de óptimos es evidencia fuerte de paridad de fórmula y de MLE.

Uso: python3 validation/compare_etas_sapp.py
"""

import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CATALOG = ROOT / "data" / "iquique2014.csv"

TOL_PARAM_REL = 0.01  # 1% por parámetro
TOL_LL = 0.05


def run_omori():
    out = subprocess.run(
        ["cargo", "run", "--release", "-q", "-p", "omori-cli", "--",
         str(CATALOG), "--etas"],
        cwd=ROOT, capture_output=True, text=True, check=True,
    ).stdout

    def grab(name):
        m = re.search(rf"{name}\s*:\s*(-?[\d.]+)", out)
        if not m:
            sys.exit(f"no pude parsear '{name}':\n{out}")
        return float(m.group(1))

    return {
        "mc": grab("Mc \\(MAXC\\+0\\.2\\)"),
        "mu": grab("mu"), "k": grab("k"), "c": grab("c"),
        "alpha": grab("alpha"), "p": grab("p"), "logL": grab("logL"),
    }


def run_sapp(m0):
    out = subprocess.run(
        ["Rscript", str(ROOT / "validation" / "etas_sapp.R"), str(CATALOG), str(m0)],
        cwd=ROOT, capture_output=True, text=True, check=True,
    ).stdout
    vals = {}
    for line in out.splitlines():
        parts = line.split()
        if len(parts) == 2:
            vals[parts[0]] = float(parts[1])
    return vals


def main():
    cli = run_omori()
    sapp = run_sapp(cli["mc"])
    print(f"{'param':<8}{'omori':>14}{'SAPP (Ogata)':>14}")
    failures = []
    for k in ("mu", "k", "c", "alpha", "p"):
        a, b = cli[k], sapp[k]
        rel = abs(a - b) / max(abs(b), 1e-12)
        flag = "" if rel <= TOL_PARAM_REL else "  <-- FUERA DE TOLERANCIA"
        print(f"{k:<8}{a:>14.6f}{b:>14.6f}  rel={rel:.4%}{flag}")
        if rel > TOL_PARAM_REL:
            failures.append(f"{k}: rel={rel:.4%}")
    # ngmle de SAPP viene con signo invertido respecto a nuestra logL.
    d_ll = abs(cli["logL"] - abs(sapp["negll"]))
    print(f"{'logL':<8}{cli['logL']:>14.4f}{abs(sapp['negll']):>14.4f}  |d|={d_ll:.4f}")
    if d_ll > TOL_LL:
        failures.append(f"logL: |d|={d_ll:.4f}")
    if failures:
        print("\nFALLA:", "; ".join(failures))
        sys.exit(1)
    print("\nOK: MLE de omori == SAPP::etasap dentro de tolerancia.")


if __name__ == "__main__":
    main()
