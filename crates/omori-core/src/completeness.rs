//! Magnitud de completitud (Mc): MAXC, GFT y MBS.

use crate::catalog::Catalog;
use crate::gr;

/// Histograma de magnitudes: (magnitud mínima, conteos por bin de ancho `dm`).
fn histogram(cat: &Catalog, dm: f64) -> Option<(f64, Vec<usize>)> {
    if cat.is_empty() {
        return None;
    }
    let mags = cat.magnitudes();
    let min = mags.iter().cloned().fold(f64::INFINITY, f64::min);
    let max = mags.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    if !min.is_finite() || !max.is_finite() {
        return None;
    }
    let nbins = (((max - min) / dm).round() as usize) + 1;
    let mut counts = vec![0usize; nbins.max(1)];
    for m in &mags {
        let idx = (((m - min) / dm).round() as usize).min(counts.len() - 1);
        counts[idx] += 1;
    }
    Some((min, counts))
}

/// Mc por máxima curvatura (MAXC): magnitud del bin más frecuente de la FMD
/// no acumulada. `dm`: ancho de bin. `correction`: +0.2 típico (Woessner-Wiemer).
pub fn mc_maxc(cat: &Catalog, dm: f64, correction: f64) -> Option<f64> {
    let (min, counts) = histogram(cat, dm)?;
    let (argmax, _) = counts.iter().enumerate().max_by_key(|(_, &c)| c)?;
    Some(min + argmax as f64 * dm + correction)
}

/// Resultado del GFT: Mc elegida, b asociado, residual R (%) y nivel de
/// confianza alcanzado (0.95 o 0.90).
#[derive(Debug, Clone, Copy)]
pub struct GftFit {
    pub mc: f64,
    pub b: f64,
    pub residual: f64,
    pub confidence: f64,
}

/// Mc por bondad de ajuste (GFT, Wiemer & Wyss 2000): para cada Mc de prueba
/// ajusta G-R por MLE y mide el residual
/// `R = 100·Σ|N_obs(≥m) − N_pred(≥m)| / Σ N_obs(≥m)` sobre los bines `m >= Mc`.
/// Devuelve la primera Mc con R <= 5 (confianza 95%); si no existe, la primera
/// con R <= 10 (90%); si tampoco, `None` (usar MAXC como respaldo).
/// `min_events`: mínimo de eventos sobre la Mc de prueba (típico 25-50).
pub fn mc_gft(cat: &Catalog, dm: f64, min_events: usize) -> Option<GftFit> {
    let (min, counts) = histogram(cat, dm)?;
    let n = counts.len();
    // Acumulado desde arriba: cum[i] = # eventos con m >= bin i.
    let mut cum = vec![0usize; n];
    let mut acc = 0usize;
    for i in (0..n).rev() {
        acc += counts[i];
        cum[i] = acc;
    }
    let mut best_90: Option<GftFit> = None;
    for i in 0..n {
        if cum[i] < min_events.max(2) {
            break;
        }
        let mc = min + i as f64 * dm;
        let Some(b) = gr::b_value_aki_utsu(cat, mc, dm) else { continue };
        // N_pred(>= m_j) = N(>= mc)·10^{−b (m_j − mc)}
        let (mut num, mut den) = (0.0, 0.0);
        for j in i..n {
            let mj = min + j as f64 * dm;
            let pred = cum[i] as f64 * 10f64.powf(-b * (mj - mc));
            num += (cum[j] as f64 - pred).abs();
            den += cum[j] as f64;
        }
        let r = 100.0 * num / den;
        if r <= 5.0 {
            return Some(GftFit { mc, b, residual: r, confidence: 0.95 });
        }
        if r <= 10.0 && best_90.is_none() {
            best_90 = Some(GftFit { mc, b, residual: r, confidence: 0.90 });
        }
    }
    best_90
}

/// Mc por estabilidad del b-value (MBS, Cao & Gao 2002; criterio de
/// Woessner & Wiemer 2005): b(Mc) en función del corte; Mc es el primer corte
/// donde el promedio de b sobre la ventana [Mc, Mc+0.5] difiere de b(Mc) en
/// menos que su incertidumbre (Shi & Bolt). `min_events`: mínimo de eventos
/// sobre el corte para estimar b (típico 25-50).
pub fn mc_mbs(cat: &Catalog, dm: f64, min_events: usize) -> Option<f64> {
    let (min, counts) = histogram(cat, dm)?;
    let n = counts.len();
    let mut cum = vec![0usize; n];
    let mut acc = 0usize;
    for i in (0..n).rev() {
        acc += counts[i];
        cum[i] = acc;
    }
    // b y su error por corte, mientras haya eventos suficientes.
    let mut bs: Vec<Option<(f64, f64)>> = Vec::with_capacity(n);
    for i in 0..n {
        if cum[i] < min_events.max(2) {
            bs.push(None);
            continue;
        }
        let mc = min + i as f64 * dm;
        let bi = gr::b_value_aki_utsu(cat, mc, dm);
        let ei = bi.and_then(|b| gr::b_value_std_error(cat, mc, dm, b));
        bs.push(bi.zip(ei));
    }
    let window = ((0.5 / dm).round() as usize).max(1);
    for i in 0..n {
        let Some((b_i, err_i)) = bs[i] else { continue };
        // Promedio de b sobre [Mc, Mc+0.5]; requiere la ventana completa.
        let hi = i + window;
        if hi >= n {
            break;
        }
        let vals: Vec<f64> = (i..=hi).filter_map(|j| bs.get(j).copied().flatten()).map(|(b, _)| b).collect();
        if vals.len() < window + 1 {
            continue;
        }
        let b_avg = vals.iter().sum::<f64>() / vals.len() as f64;
        if (b_avg - b_i).abs() <= err_i {
            return Some(min + i as f64 * dm);
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::catalog::{Catalog, Event};

    #[test]
    fn maxc_finds_mode() {
        let mut ev = Vec::new();
        for _ in 0..100 { ev.push(Event::new(0.0, 0.0, 0.0, 10.0, 2.5)); }
        for _ in 0..50 { ev.push(Event::new(0.0, 0.0, 0.0, 10.0, 3.0)); }
        for _ in 0..20 { ev.push(Event::new(0.0, 0.0, 0.0, 10.0, 2.0)); }
        let cat = Catalog::new(ev);
        let mc = mc_maxc(&cat, 0.1, 0.0).unwrap();
        assert!((mc - 2.5).abs() < 1e-6, "mc={mc}");
    }

    /// G-R con b=1 completo sobre m=3.0 y detección decayente 10^{3(m−3)}
    /// por debajo (catálogo determinista, eventos en centros de bin).
    fn synthetic_incomplete(dm: f64) -> Catalog {
        let mut ev = Vec::new();
        let mut t = 0.0;
        for i in 0..=30 {
            let m = 2.0 + i as f64 * dm;
            let gr_count = 1e5 * 10f64.powf(-m);
            let detection = if m < 3.0 { 10f64.powf(3.0 * (m - 3.0)) } else { 1.0 };
            let n = (gr_count * detection).round() as usize;
            for _ in 0..n {
                ev.push(Event::new(t, 0.0, 0.0, 10.0, m));
                t += 0.01;
            }
        }
        Catalog::new(ev)
    }

    #[test]
    fn gft_finds_completeness_break() {
        let cat = synthetic_incomplete(0.1);
        let fit = mc_gft(&cat, 0.1, 25).expect("gft");
        assert!((2.8..=3.2).contains(&fit.mc), "mc={}", fit.mc);
        assert!((fit.b - 1.0).abs() < 0.15, "b={}", fit.b);
        assert!(fit.residual <= 10.0);
    }

    #[test]
    fn mbs_finds_completeness_break() {
        let cat = synthetic_incomplete(0.1);
        let mc = mc_mbs(&cat, 0.1, 25).expect("mbs");
        assert!((2.8..=3.2).contains(&mc), "mc={mc}");
    }

    #[test]
    fn gft_and_mbs_handle_empty() {
        let cat = Catalog::default();
        assert!(mc_gft(&cat, 0.1, 25).is_none());
        assert!(mc_mbs(&cat, 0.1, 25).is_none());
    }
}
