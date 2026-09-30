#!/usr/bin/env python3
"""Paridad del declustering de Reasenberg: omori vs cluster2000x (Fortran USGS).

Ambas implementaciones ven EXACTAMENTE el mismo catálogo cuantizado (el Fortran
lee minutos y minutos de arco con 2 decimales): el harness genera desde
data/iquique2014.csv un archivo HYPO71-2000 para cluster2000x y un CSV con los
mismos valores cuantizados para omori, corre ambos con los defaults del Fortran
(rfact=10, xmeff=1.5, ierradj=1) y compara la partición en clusters evento a
evento.

Requiere el binario compilado: gfortran -std=legacy -w -o cluster2000x
cluster2000x_gfortran.f (en validation/reference/).

Uso: python3 validation/compare_reasenberg.py
"""

import subprocess
import sys
import tempfile
from datetime import datetime, timedelta, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CATALOG = ROOT / "data" / "iquique2014.csv"
FORTRAN = ROOT / "validation" / "reference" / "cluster2000x"
T0 = datetime(2014, 1, 1, tzinfo=timezone.utc)


def load_and_quantize():
    """Eventos cuantizados como los ve el Fortran: tiempo al minuto,
    lat/lon en grados + minutos de arco con 2 decimales, prof/mag con 2."""
    rows = []
    header_skipped = False
    for line in CATALOG.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        if not header_skipped:
            header_skipped = True
            continue
        days, lon, lat, depth, mag = map(float, line.split(","))
        minutes = round(days * 1440.0)
        latd, latm = divmod(round(abs(lat) * 60 * 100), 60 * 100)
        lond, lonm = divmod(round(abs(lon) * 60 * 100), 60 * 100)
        rows.append({
            "minutes": minutes,
            "latd": int(latd), "latm": latm / 100.0,  # minutos de arco, 2 dec
            "lond": int(lond), "lonm": lonm / 100.0,
            "depth": round(depth, 2),
            "mag": round(mag, 2),
        })
    rows.sort(key=lambda r: r["minutes"])
    return rows


def write_hypo71_2000(rows, path):
    """Formato de lectura 2010 de cluster2000x:
    (4i2,1x,2i2,6x,i3,a1,f5.2,i4,a1,f5.2,f7.2,2x,f5.2,17x,2f5.1,1x,a1)."""
    with path.open("w") as f:
        for r in rows:
            t = T0 + timedelta(minutes=r["minutes"])
            line = (
                f"{t.year // 100:02d}{t.year % 100:02d}{t.month:02d}{t.day:02d}"
                f" {t.hour:02d}{t.minute:02d}"
                f"{'':6}"
                f"{r['latd']:3d}S{r['latm']:5.2f}"
                f"{r['lond']:4d}W{r['lonm']:5.2f}"
                f"{r['depth']:7.2f}"
                f"{'':2}"
                f"{r['mag']:5.2f}"
            )
            f.write(line + "\n")


def write_omori_csv(rows, path):
    """El mismo catálogo cuantizado en el formato de omori (S/W negativos)."""
    with path.open("w") as f:
        for r in rows:
            lat = -(r["latd"] + r["latm"] / 60.0)
            lon = -(r["lond"] + r["lonm"] / 60.0)
            days = r["minutes"] / 1440.0
            f.write(f"{days:.10f},{lon:.10f},{lat:.10f},{r['depth']},{r['mag']}\n")


def run_fortran(hypo_path, workdir):
    answers = f"{hypo_path}\n4\n0 99\n0\n10\n1\n"
    subprocess.run(
        [str(FORTRAN)], input=answers, cwd=workdir,
        capture_output=True, text=True, check=True,
    )
    # cluster.ano: catálogo completo anotado; LIST(I) en t84 (formato 614).
    ids = []
    for line in (workdir / "cluster.ano").read_text().splitlines():
        ids.append(int(line[83:93]))
    return ids


def run_omori(csv_path):
    out = subprocess.run(
        ["cargo", "run", "--release", "-q", "-p", "omori-core",
         "--example", "reasenberg_dump", "--", str(csv_path)],
        cwd=ROOT, capture_output=True, text=True, check=True,
    ).stdout
    ids = {}
    for line in out.splitlines():
        i, c = line.split(",")
        ids[int(i)] = int(c)
    return [ids[i] for i in range(len(ids))]


def partition(ids):
    """Partición como conjunto de frozensets de índices (clusters) y el
    conjunto de independientes (id 0)."""
    clusters = {}
    independents = set()
    for i, c in enumerate(ids):
        if c == 0:
            independents.add(i)
        else:
            clusters.setdefault(c, set()).add(i)
    return {frozenset(v) for v in clusters.values()}, independents


def main():
    if not FORTRAN.exists():
        sys.exit(f"falta el binario {FORTRAN} (compilar cluster2000x_gfortran.f)")
    rows = load_and_quantize()
    print(f"{len(rows)} eventos cuantizados (minuto / 0.01 arcmin)")
    with tempfile.TemporaryDirectory() as td:
        wd = Path(td)
        hypo = wd / "iquique.h71"
        write_hypo71_2000(rows, hypo)
        csv = wd / "iquique_quant.csv"
        write_omori_csv(rows, csv)
        f_ids = run_fortran(hypo, wd)
        r_ids = run_omori(csv)

    if len(f_ids) != len(rows) or len(r_ids) != len(rows):
        sys.exit(f"conteos: fortran={len(f_ids)} omori={len(r_ids)} esperado={len(rows)}")

    fc, fi = partition(f_ids)
    rc, ri = partition(r_ids)
    print(f"cluster2000x: {len(fc)} clusters, {len(fi)} independientes")
    print(f"omori       : {len(rc)} clusters, {len(ri)} independientes")

    if fc == rc and fi == ri:
        print("\nOK: particion IDENTICA evento a evento (paridad exacta).")
        return
    diff = [(i, a, b) for i, (a, b) in enumerate(zip(f_ids, r_ids)) if (a == 0) != (b == 0)]
    print(f"\nFALLA: particiones distintas; {len(diff)} eventos difieren en estado clusterizado:")
    for i, a, b in diff[:20]:
        r = rows[i]
        print(f"  evento {i}: fortran={a} omori={b}  (min={r['minutes']}, M{r['mag']})")
    only_f = fc - rc
    only_r = rc - fc
    print(f"  clusters solo en fortran: {len(only_f)}; solo en omori: {len(only_r)}")
    sys.exit(1)


if __name__ == "__main__":
    main()
