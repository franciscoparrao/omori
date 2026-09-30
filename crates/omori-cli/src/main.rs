//! CLI de omori.
//!
//! Uso: `omori <catalogo.csv> [--etas]` — CSV con columnas
//! `time,lon,lat,depth,mag` (con o sin encabezado; tiempo en días decimales).
//! Reporta Mc, b-value, a-value y declustering; con `--etas`, ajusta además el
//! ETAS temporal (MLE sobre los eventos con M >= Mc).

use omori_core::{completeness, decluster, etas, gr};
use omori_core::{Catalog, Event};
use std::env;
use std::fs;
use std::process::ExitCode;

fn parse_csv(text: &str) -> Catalog {
    let mut events = Vec::new();
    let mut first_content = true;
    for (i, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let is_first = first_content;
        first_content = false;
        let cols: Vec<&str> = line.split(',').map(|s| s.trim()).collect();
        if cols.len() < 5 {
            continue;
        }
        let parsed: Option<Vec<f64>> = cols.iter().take(5).map(|c| c.parse::<f64>().ok()).collect();
        match parsed {
            Some(v) => events.push(Event::new(v[0], v[1], v[2], v[3], v[4])),
            None => {
                // La primera línea con contenido puede ser el encabezado.
                if !is_first {
                    eprintln!("aviso: fila {} ilegible, se omite", i + 1);
                }
            }
        }
    }
    Catalog::new(events)
}

fn main() -> ExitCode {
    let args: Vec<String> = env::args().collect();
    let want_etas = args.iter().any(|a| a == "--etas");
    let positional: Vec<&String> = args.iter().skip(1).filter(|a| !a.starts_with("--")).collect();
    if positional.is_empty() {
        eprintln!("Uso: omori <catalogo.csv> [--etas]   (columnas: time,lon,lat,depth,mag)");
        return ExitCode::from(2);
    }
    let text = match fs::read_to_string(positional[0]) {
        Ok(t) => t,
        Err(e) => {
            eprintln!("Error leyendo {}: {}", positional[0], e);
            return ExitCode::from(1);
        }
    };
    let cat = parse_csv(&text);
    if cat.is_empty() {
        eprintln!("Catálogo vacío o ilegible.");
        return ExitCode::from(1);
    }

    let dm = 0.1;
    let mc = completeness::mc_maxc(&cat, dm, 0.2).unwrap_or(0.0);
    let b_gr = gr::b_value_aki_utsu(&cat, mc, dm);
    let bg = decluster::gardner_knopoff(&cat);
    let bg_chained = decluster::gardner_knopoff_chained(&cat);

    println!("omori — resumen del catálogo");
    println!("  eventos totales : {}", cat.len());
    println!("  Mc (MAXC+0.2)   : {mc:.2}");
    match completeness::mc_gft(&cat, dm, 25) {
        Some(g) => println!(
            "  Mc (GFT)        : {:.2} (R={:.1}%, confianza {:.0}%)",
            g.mc,
            g.residual,
            g.confidence * 100.0
        ),
        None => println!("  Mc (GFT)        : (sin ajuste al 90%)"),
    }
    match completeness::mc_mbs(&cat, dm, 25) {
        Some(m) => println!("  Mc (MBS)        : {m:.2}"),
        None => println!("  Mc (MBS)        : (sin corte estable)"),
    }
    match b_gr {
        Some(b) => {
            let se = gr::b_value_std_error(&cat, mc, dm, b);
            println!(
                "  b-value         : {:.3}{}",
                b,
                se.map(|s| format!(" ± {s:.3}")).unwrap_or_default()
            );
            println!("  a-value         : {:.3}", gr::a_value(&cat, b, mc, dm));
        }
        None => println!("  b-value         : (insuficientes eventos >= Mc)"),
    }
    println!("  eventos de fondo: {} (Gardner-Knopoff v0)", bg.len());
    println!("  fondo encadenado: {} (Gardner-Knopoff con encadenamiento)", bg_chained.len());
    println!("  replicas        : {}", cat.len() - bg.len());
    let rparams = decluster::ReasenbergParams { xmeff: mc, ..Default::default() };
    let rout = decluster::reasenberg(&cat, &rparams);
    println!(
        "  fondo Reasenberg: {} ({} clusters, xmeff=Mc)",
        rout.background().len(),
        rout.clusters.len()
    );

    if want_etas {
        // Corte en el borde inferior del bin (robusto en float); m0 = Mc.
        let sub = cat.above(mc - dm / 2.0);
        let t0 = sub.events.iter().map(|e| e.time).fold(f64::INFINITY, f64::min);
        let t1 = sub.events.iter().map(|e| e.time).fold(f64::NEG_INFINITY, f64::max);
        println!("ETAS temporal (MLE, M >= Mc, ventana [{t0:.2}, {t1:.2}] dias)");
        match etas::fit(&sub, t0, t1, mc) {
            Some(f) => {
                let p = f.params;
                println!("  mu    : {:.6} ev/dia", p.mu);
                println!("  k     : {:.6}", p.k);
                println!("  c     : {:.6} dias", p.c);
                println!("  alpha : {:.6}", p.alpha);
                println!("  p     : {:.6}", p.p);
                println!("  logL  : {:.4}", f.log_likelihood);
                if let Some(b) = b_gr {
                    let n = etas::branching_ratio(&p, b);
                    let tag = if n >= 1.0 {
                        " — SUPERCRITICO: sesgo tipico de ventanas de replicas; \
                         interpretar pronosticos largos con cautela"
                    } else {
                        ""
                    };
                    println!("  n     : {n:.3} (razon de ramificacion){tag}");
                    for horizon in [7.0, 30.0] {
                        let gen1 = etas::expected_count_window(&p, &sub, t1, t1 + horizon, mc);
                        match etas::forecast(&p, &sub, mc, b, t1, t1 + horizon, 1000, 42) {
                            Some(fc) => println!(
                                "  pronostico {horizon:>2.0} dias: {:.1} eventos M>={mc:.1} \
                                 [q05 {}, q95 {}] (1a gen {gen1:.1}; P>=1: {:.0}%)",
                                fc.mean,
                                fc.q05,
                                fc.q95,
                                fc.p_at_least_one * 100.0
                            ),
                            None => println!("  pronostico {horizon:.0} dias: (no disponible)"),
                        }
                    }
                }
            }
            None => println!("  (sin eventos suficientes o ajuste no finito)"),
        }
    }
    ExitCode::SUCCESS
}
