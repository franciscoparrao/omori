#!/usr/bin/env python3
"""Harness de validación del ETAS temporal de omori.

Referencia independiente en numpy/scipy sobre el catálogo congelado
(data/iquique2014.csv):

1. **Paridad de verosimilitud**: recalcula la log-verosimilitud de Ogata (1988)
   en numpy con los parámetros que reporta `omori --etas` y exige que coincida
   con el logL reportado (misma fórmula, implementación independiente).
2. **Paridad del MLE**: maximiza la misma verosimilitud con scipy
   (L-BFGS-B multi-start, mu/k/c en log10 como omori) y exige que ambos
   óptimos coincidan en logL y parámetros.

Paridad contra pyETAS/SEDA (paquetes externos) queda pendiente; esta referencia
valida fórmula y optimización con herramientas estándar.

Uso: python3 validation/compare_etas.py   (desde la raíz del repo o donde sea)
"""

import re
import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parent.parent
CATALOG = ROOT / "data" / "iquique2014.csv"

TOL_LL_PARITY = 0.05   # logL omori vs numpy con los mismos parámetros
TOL_LL_MLE = 0.5       # logL del óptimo omori vs óptimo scipy
TOL_PARAM_REL = 0.10   # diferencia relativa por parámetro entre ambos MLE


def load_catalog(path):
    rows = []
    header_skipped = False
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        if not header_skipped:
            header_skipped = True
            continue
        t, lon, lat, depth, mag = map(float, line.split(","))
        rows.append((t, mag))
    a = np.array(rows)
    return a[:, 0], a[:, 1]


def log_likelihood(theta, t, m, t0, t1, m0):
    """Log-verosimilitud del ETAS temporal (Ogata 1988), compensador analítico.

    Misma convención que omori-core: los eventos previos a t0 aportan como
    historia; el compensador integra cada evento con time < t1 sobre la parte
    de su cola que cae en [t0, t1].
    """
    mu, k, c, alpha, p = theta
    if mu < 0 or k < 0 or c <= 0:
        return -np.inf
    in_win = (t >= t0) & (t <= t1)
    ti = t[in_win]
    # lambda(t_i): suma sobre eventos estrictamente anteriores
    dt = ti[:, None] - t[None, :]
    dt_pos = np.where(dt > 0, dt, np.inf)  # inf anula la rama dt <= 0
    contrib = k * np.exp(alpha * (m[None, :] - m0)) / (dt_pos + c) ** p
    lam = mu + contrib.sum(axis=1)
    if np.any(lam <= 0) or not np.all(np.isfinite(lam)):
        return -np.inf
    term_sum = np.log(lam).sum()

    past = t < t1
    s1 = np.maximum(t0 - t[past], 0.0)
    s2 = t1 - t[past]
    if abs(p - 1.0) < 1e-9:
        h = np.log(s2 + c) - np.log(s1 + c)
    else:
        e = 1.0 - p
        h = ((s2 + c) ** e - (s1 + c) ** e) / e
    compensator = mu * (t1 - t0) + (k * np.exp(alpha * (m[past] - m0)) * h).sum()
    return term_sum - compensator


def run_omori_cli():
    out = subprocess.run(
        ["cargo", "run", "--release", "-p", "omori-cli", "--", str(CATALOG), "--etas"],
        cwd=ROOT, capture_output=True, text=True, check=True,
    ).stdout

    def grab(name):
        mm = re.search(rf"{name}\s*:\s*(-?[\d.]+)", out)
        if not mm:
            sys.exit(f"no pude parsear '{name}' en la salida del CLI:\n{out}")
        return float(mm.group(1))

    return {
        "mc": grab("Mc \\(MAXC\\+0\\.2\\)"),
        "mu": grab("mu"), "k": grab("k"), "c": grab("c"),
        "alpha": grab("alpha"), "p": grab("p"), "logL": grab("logL"),
    }


def scipy_mle(t, m, t0, t1, m0, rate):
    """L-BFGS-B multi-start en el mismo espacio log10(mu,k,c) que omori."""
    def neg_ll(x):
        theta = (10 ** x[0], 10 ** x[1], 10 ** x[2], x[3], x[4])
        return -log_likelihood(theta, t, m, t0, t1, m0)

    bounds = [
        (np.log10(rate * 1e-3), np.log10(rate * 2.0)),
        (-4.0, 1.0),
        (-4.0, 0.5),
        (0.0, 3.0),
        (0.6, 2.2),
    ]
    starts = [
        [np.log10(rate * 0.5), -1.5, -1.5, 1.0, 1.1],
        [np.log10(rate * 0.1), -1.0, -2.0, 1.5, 1.3],
        [np.log10(rate * 0.9), -2.0, -1.0, 0.5, 1.0],
        [np.log10(rate * 0.3), -0.5, -2.5, 2.0, 1.5],
    ]
    best = None
    for x0 in starts:
        r = minimize(neg_ll, x0, method="L-BFGS-B", bounds=bounds)
        if best is None or r.fun < best.fun:
            best = r
    x = best.x
    return {
        "mu": 10 ** x[0], "k": 10 ** x[1], "c": 10 ** x[2],
        "alpha": x[3], "p": x[4], "logL": -best.fun,
    }


def main():
    t, m = load_catalog(CATALOG)
    cli = run_omori_cli()
    m0 = cli["mc"]
    keep = m >= m0 - 0.05  # borde inferior del bin (dm=0.1), como el CLI
    t_w, m_w = t[keep], m[keep]
    t0, t1 = t_w.min(), t_w.max()
    rate = len(t_w) / (t1 - t0)

    failures = []

    # 1. Paridad de la verosimilitud con los parámetros de omori.
    theta = (cli["mu"], cli["k"], cli["c"], cli["alpha"], cli["p"])
    ll_py = log_likelihood(theta, t_w, m_w, t0, t1, m0)
    d_ll = abs(ll_py - cli["logL"])
    print(f"[1] logL con parametros de omori: omori={cli['logL']:.4f}  numpy={ll_py:.4f}  |d|={d_ll:.4f}")
    if d_ll > TOL_LL_PARITY:
        failures.append(f"paridad de logL: |d|={d_ll:.4f} > {TOL_LL_PARITY}")

    # 2. Paridad del MLE contra scipy.
    ref = scipy_mle(t_w, m_w, t0, t1, m0, rate)
    print(f"[2] MLE  {'':>8}  omori        scipy")
    for kname in ("mu", "k", "c", "alpha", "p"):
        a, b = cli[kname], ref[kname]
        rel = abs(a - b) / max(abs(b), 1e-12)
        flag = "" if rel <= TOL_PARAM_REL else "  <-- FUERA DE TOLERANCIA"
        print(f"    {kname:<6} {a:>12.6f} {b:>12.6f}  rel={rel:.3%}{flag}")
        if rel > TOL_PARAM_REL:
            failures.append(f"parametro {kname}: rel={rel:.3%} > {TOL_PARAM_REL:.0%}")
    d_mle = abs(cli["logL"] - ref["logL"])
    print(f"    logL   {cli['logL']:>12.4f} {ref['logL']:>12.4f}  |d|={d_mle:.4f}")
    if d_mle > TOL_LL_MLE:
        failures.append(f"logL del MLE: |d|={d_mle:.4f} > {TOL_LL_MLE}")

    if failures:
        print("\nFALLA:")
        for f in failures:
            print(f"  - {f}")
        sys.exit(1)
    print("\nOK: omori == referencia numpy/scipy dentro de tolerancia.")


if __name__ == "__main__":
    main()
