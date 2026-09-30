//! Vuelca la membresía de clusters de Reasenberg (una línea `indice,cluster`
//! por evento, 0 = independiente) para el harness de paridad contra
//! cluster2000x (`validation/compare_reasenberg.py`). Usa los defaults del
//! Fortran (xmeff = 1.5, rfact = 10, ierradj = 1).
//!
//! Uso: `cargo run --release -p omori-core --example reasenberg_dump -- <csv>`
//! con columnas `time,lon,lat,depth,mag` sin encabezado (tiempo en días).

use omori_core::decluster::{reasenberg, ReasenbergParams};
use omori_core::{Catalog, Event};

fn main() {
    let path = std::env::args().nth(1).expect("uso: reasenberg_dump <catalogo.csv>");
    let text = std::fs::read_to_string(&path).expect("no pude leer el csv");
    let mut events = Vec::new();
    for line in text.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let c: Vec<f64> =
            line.split(',').map(|s| s.trim().parse().expect("columna ilegible")).collect();
        events.push(Event::new(c[0], c[1], c[2], c[3], c[4]));
    }
    let out = reasenberg(&Catalog::new(events), &ReasenbergParams::default());
    for (i, c) in out.cluster_of.iter().enumerate() {
        println!("{},{}", i, c.map_or(0, |k| k + 1));
    }
}
