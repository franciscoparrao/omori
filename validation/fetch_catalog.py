#!/usr/bin/env python3
"""Descarga y congela el catálogo de prueba de omori (USGS ComCat).

Región-ventana: secuencia de Iquique 2014 (norte de Chile), M >= 4.0,
lat [-21.5, -18.5], lon [-72.5, -69.0], 2014-01-01 a 2015-01-01.
Salida: data/iquique2014.csv con columnas time,lon,lat,depth,mag y el tiempo
en días decimales desde 2014-01-01T00:00:00Z (el formato que consume omori).

El CSV congelado en data/ es el de referencia para la validación; volver a
ejecutar esto puede cambiarlo si USGS revisa el catálogo — no re-congelar sin
re-correr la validación completa.
"""

import csv
import io
import sys
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

URL = (
    "https://earthquake.usgs.gov/fdsnws/event/1/query?format=csv"
    "&starttime=2014-01-01&endtime=2015-01-01"
    "&minlatitude=-21.5&maxlatitude=-18.5"
    "&minlongitude=-72.5&maxlongitude=-69.0"
    "&minmagnitude=4.0&orderby=time-asc"
)
T0 = datetime(2014, 1, 1, tzinfo=timezone.utc)
OUT = Path(__file__).resolve().parent.parent / "data" / "iquique2014.csv"


def main() -> None:
    raw = urllib.request.urlopen(URL, timeout=120).read().decode()
    rows = list(csv.DictReader(io.StringIO(raw)))
    OUT.parent.mkdir(exist_ok=True)
    with OUT.open("w") as f:
        f.write("# Catalogo de prueba omori: Iquique 2014 (USGS ComCat), M>=4.0\n")
        f.write("# lat [-21.5,-18.5], lon [-72.5,-69.0], 2014-01-01 a 2015-01-01\n")
        f.write(f"# Congelado el {datetime.now(timezone.utc).date()} desde:\n")
        f.write(f"# {URL}\n")
        f.write("# time = dias decimales desde 2014-01-01T00:00:00Z\n")
        f.write("time,lon,lat,depth,mag\n")
        for r in rows:
            t = datetime.fromisoformat(r["time"].replace("Z", "+00:00"))
            days = (t - T0).total_seconds() / 86400.0
            f.write(
                f"{days:.6f},{r['longitude']},{r['latitude']},"
                f"{r['depth']},{r['mag']}\n"
            )
    print(f"{len(rows)} eventos -> {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
