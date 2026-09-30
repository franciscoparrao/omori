//! Vuelca los estadísticos G-R/Mc/G-K de omori en líneas `clave valor` para el
//! harness de paridad contra SeismoStats (`validation/compare_gr_mc.py`).
//!
//! Uso: `cargo run --release -p omori-core --example parity_dump -- <csv>`
//! con columnas `time,lon,lat,depth,mag` (encabezado y `#` se ignoran).

use omori_core::decluster::gardner_knopoff_type1;
use omori_core::{completeness, gr};
use omori_core::{Catalog, Event};

fn main() {
    let path = std::env::args().nth(1).expect("uso: parity_dump <catalogo.csv> | --weichert <bines.csv>");
    if path == "--weichert" {
        // Modo Weichert: CSV `mag,duration,count` (centros de bin, años, conteo).
        let bins_path = std::env::args().nth(2).expect("falta <bines.csv>");
        let text = std::fs::read_to_string(&bins_path).expect("no pude leer bines");
        let bins: Vec<gr::WeichertBin> = text
            .lines()
            .map(|l| l.trim())
            .filter(|l| !l.is_empty() && !l.starts_with('#'))
            .map(|l| {
                let c: Vec<f64> = l.split(',').map(|s| s.trim().parse().unwrap()).collect();
                gr::WeichertBin { mag: c[0], duration: c[1], count: c[2] as usize }
            })
            .collect();
        let fit = gr::b_value_weichert(&bins).expect("weichert");
        println!("w_b {:.8}", fit.b);
        println!("w_b_std {:.8}", fit.b_std_error);
        println!("w_rate {:.8}", fit.rate);
        return;
    }
    let text = std::fs::read_to_string(&path).expect("no pude leer el csv");
    let mut events = Vec::new();
    for line in text.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let c: Option<Vec<f64>> =
            line.split(',').map(|s| s.trim().parse::<f64>().ok()).collect();
        if let Some(c) = c {
            if c.len() >= 5 {
                events.push(Event::new(c[0], c[1], c[2], c[3], c[4]));
            }
        }
    }
    let cat = Catalog::new(events);
    let dm = 0.1;

    let mc_maxc = completeness::mc_maxc(&cat, dm, 0.2).expect("maxc");
    println!("mc_maxc {mc_maxc:.6}");
    if let Some(mc_mbs) = completeness::mc_mbs(&cat, dm, 25) {
        println!("mc_mbs {mc_mbs:.6}");
    }
    let b = gr::b_value_aki_utsu(&cat, mc_maxc, dm).expect("b");
    println!("b_utsu {b:.8}");
    let b_tm = gr::b_value_tinti_mulargia(&cat, mc_maxc, dm).expect("b_tm");
    println!("b_tinti {b_tm:.8}");
    let se = gr::b_value_std_error(&cat, mc_maxc, dm, b_tm).expect("se");
    println!("b_std_error {se:.8}");

    // Gardner-Knopoff Type 1 (prioridad por magnitud, como SeismoStats):
    // bandera de fondo por evento, en orden temporal.
    let bg = gardner_knopoff_type1(&cat, 1.0);
    println!("gk1_background {}", bg.len());
    let mut sorted = cat.events.clone();
    sorted.sort_by(|a, b| a.time.partial_cmp(&b.time).unwrap());
    let mut k = 0usize;
    let flags: String = sorted
        .iter()
        .map(|e| {
            if k < bg.events.len() && bg.events[k] == *e {
                k += 1;
                '1'
            } else {
                '0'
            }
        })
        .collect();
    println!("gk1_flags {flags}");
}
