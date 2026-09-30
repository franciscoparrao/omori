//! Distribución frecuencia-magnitud de Gutenberg-Richter: log10 N = a - b·M.

use crate::catalog::Catalog;

/// b-value por máxima verosimilitud (Aki 1965 / Utsu).
///
/// `mc`: magnitud de completitud (centro del bin mínimo). `dm`: ancho de bin
/// (0.1 típico para catálogos binados; `dm = 0.0` con magnitudes continuas).
/// El corte efectivo es `mc − dm/2` (borde inferior del bin) — robusto frente
/// al redondeo flotante de magnitudes binadas — y la corrección de Utsu usa el
/// mismo borde: `b = log10(e) / (m̄ − (mc − dm/2))`.
/// Devuelve `None` sin eventos sobre el corte o si la media colapsa el denominador.
pub fn b_value_aki_utsu(cat: &Catalog, mc: f64, dm: f64) -> Option<f64> {
    let cut = mc - dm / 2.0;
    let mags: Vec<f64> = cat.events.iter().map(|e| e.mag).filter(|&m| m >= cut).collect();
    if mags.is_empty() {
        return None;
    }
    let n = mags.len() as f64;
    let mean = mags.iter().sum::<f64>() / n;
    let denom = mean - cut;
    if denom <= 0.0 {
        return None;
    }
    Some(std::f64::consts::LOG10_E / denom)
}

/// a-value dado `b` y `mc`, para los N eventos con m >= mc − dm/2 (mismo corte
/// que [`b_value_aki_utsu`]).
pub fn a_value(cat: &Catalog, b: f64, mc: f64, dm: f64) -> f64 {
    let cut = mc - dm / 2.0;
    let n = cat.events.iter().filter(|e| e.mag >= cut).count() as f64;
    n.log10() + b * mc
}

/// b-value por máxima verosimilitud exacta para magnitudes binadas
/// (Tinti & Mulargia 1987, BSSA 77): `β = ln(1 + δm/(m̄ − mc)) / δm`, con las
/// magnitudes en centros de bin y `mc` el centro del bin mínimo (corte efectivo
/// `mc − δm/2`, como [`b_value_aki_utsu`]). Es el estimador que usa SeismoStats;
/// la corrección de Utsu es su aproximación de primer orden. Requiere `δm > 0`.
pub fn b_value_tinti_mulargia(cat: &Catalog, mc: f64, dm: f64) -> Option<f64> {
    if !(dm > 0.0) {
        return None;
    }
    let cut = mc - dm / 2.0;
    let mags: Vec<f64> = cat.events.iter().map(|e| e.mag).filter(|&m| m >= cut).collect();
    if mags.is_empty() {
        return None;
    }
    let mean = mags.iter().sum::<f64>() / mags.len() as f64;
    let x = mean - mc;
    if x <= 0.0 {
        return None;
    }
    Some((1.0 + dm / x).ln() / (dm * std::f64::consts::LN_10))
}

/// Bin de magnitud con su periodo de completitud (Weichert 1980): centro del
/// bin, años de observación completa y conteo observado en ese periodo.
#[derive(Debug, Clone, Copy)]
pub struct WeichertBin {
    pub mag: f64,
    pub duration: f64,
    pub count: usize,
}

/// Resultado del MLE de Weichert (1980).
#[derive(Debug, Clone, Copy)]
pub struct WeichertFit {
    pub b: f64,
    /// Error estándar de `b` (información de Fisher: var(β) = 1/(N·var_w(m))).
    pub b_std_error: f64,
    /// β = b·ln 10.
    pub beta: f64,
    /// Tasa anual estimada de eventos con magnitud en los bines dados
    /// (m >= primer bin; eq. 16 de Weichert 1980).
    pub rate: f64,
}

/// b-value por máxima verosimilitud con periodos de completitud variables por
/// bin (Weichert 1980, BSSA 70): resuelve por bisección
/// `Σ tᵢmᵢe^{−βmᵢ} / Σ tᵢe^{−βmᵢ} = Σ nᵢmᵢ / N`.
/// Para duraciones iguales colapsa al MLE binado clásico (Utsu).
/// Devuelve `None` con menos de dos bines, sin eventos, o si la ecuación no
/// tiene raíz en β ∈ (0, 10³].
pub fn b_value_weichert(bins: &[WeichertBin]) -> Option<WeichertFit> {
    let n_total: usize = bins.iter().map(|b| b.count).sum();
    if bins.len() < 2 || n_total == 0 {
        return None;
    }
    if bins.iter().any(|b| !(b.duration > 0.0) || !b.mag.is_finite()) {
        return None;
    }
    let nf = n_total as f64;
    let m_bar = bins.iter().map(|b| b.mag * b.count as f64).sum::<f64>() / nf;
    // Media ponderada por tᵢe^{−βmᵢ} y suma de pesos.
    let wstats = |beta: f64| {
        let (mut sw, mut swm) = (0.0, 0.0);
        for b in bins {
            let w = b.duration * (-beta * b.mag).exp();
            sw += w;
            swm += w * b.mag;
        }
        (swm / sw, sw)
    };
    let f = |beta: f64| wstats(beta).0 - m_bar;
    // f es estrictamente decreciente en β; bracket expansivo + bisección.
    let mut lo = 1e-9;
    if f(lo) <= 0.0 {
        return None;
    }
    let mut hi = 1.0;
    while f(hi) > 0.0 {
        hi *= 2.0;
        if hi > 1e3 {
            return None;
        }
    }
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if f(mid) > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let beta = 0.5 * (lo + hi);
    let (w_mean, _) = wstats(beta);
    let (mut sw, mut swv, mut se) = (0.0, 0.0, 0.0);
    for b in bins {
        let e = (-beta * b.mag).exp();
        let w = b.duration * e;
        sw += w; // Σ tᵢe^{−βmᵢ}
        swv += w * (b.mag - w_mean).powi(2);
        se += e; // Σ e^{−βmᵢ}
    }
    let w_var = swv / sw;
    if w_var <= 0.0 {
        return None;
    }
    let beta_se = 1.0 / (nf * w_var).sqrt();
    Some(WeichertFit {
        b: beta * std::f64::consts::LOG10_E,
        b_std_error: beta_se * std::f64::consts::LOG10_E,
        beta,
        rate: nf * se / sw,
    })
}

/// Error estándar del b-value (Shi & Bolt 1982), con el mismo corte
/// `mc − dm/2` que [`b_value_aki_utsu`]. Usa ln 10 exacto (el paper imprime
/// el redondeo 2.30).
pub fn b_value_std_error(cat: &Catalog, mc: f64, dm: f64, b: f64) -> Option<f64> {
    let cut = mc - dm / 2.0;
    let mags: Vec<f64> = cat.events.iter().map(|e| e.mag).filter(|&m| m >= cut).collect();
    let n = mags.len();
    if n < 2 {
        return None;
    }
    let nf = n as f64;
    let mean = mags.iter().sum::<f64>() / nf;
    let var = mags.iter().map(|m| (m - mean).powi(2)).sum::<f64>() / (nf * (nf - 1.0));
    Some(std::f64::consts::LN_10 * b * b * var.sqrt())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::catalog::{Catalog, Event};

    /// Catálogo sintético determinista consistente con un b dado
    /// (cuantiles uniformes de la exponencial truncada; magnitudes continuas).
    fn synthetic_gr(b: f64, mc: f64, n: usize) -> Catalog {
        let beta = b * std::f64::consts::LN_10;
        let mut ev = Vec::with_capacity(n);
        for i in 0..n {
            let u = (i as f64 + 0.5) / n as f64;
            let m = mc - (1.0 - u).ln() / beta;
            ev.push(Event::new(i as f64, 0.0, 0.0, 10.0, m));
        }
        Catalog::new(ev)
    }

    #[test]
    fn b_value_recovers_synthetic() {
        let cat = synthetic_gr(1.0, 2.0, 20_000);
        let b = b_value_aki_utsu(&cat, 2.0, 0.0).unwrap();
        assert!((b - 1.0).abs() < 0.03, "b={b}");
    }

    /// Con δm→0 Tinti-Mulargia converge a Aki continuo; con δm=0.1 sobre bines
    /// exactos recupera el b verdadero mejor que la corrección de Utsu.
    #[test]
    fn tinti_mulargia_recovers_binned_b() {
        // Conteos G-R exactos en centros de bin (b=1, mc=3.0).
        let mut ev = Vec::new();
        for i in 0..=30 {
            let m = 3.0 + i as f64 * 0.1;
            let n = (1e6 * 10f64.powf(-m) * (1.0 - 10f64.powf(-0.1))).round() as usize;
            for _ in 0..n {
                ev.push(Event::new(0.0, 0.0, 0.0, 10.0, m));
            }
        }
        let cat = Catalog::new(ev);
        let b = b_value_tinti_mulargia(&cat, 3.0, 0.1).unwrap();
        assert!((b - 1.0).abs() < 0.01, "b={b}");
    }

    #[test]
    fn a_value_is_positive() {
        let cat = synthetic_gr(1.0, 2.0, 1_000);
        assert!(a_value(&cat, 1.0, 2.0, 0.0) > 0.0);
    }

    /// Bines de Weichert consistentes con G-R (b, a) y duraciones dadas.
    fn weichert_bins(b: f64, a: f64, dm: f64, mags: &[f64], durations: &[f64]) -> Vec<WeichertBin> {
        mags.iter()
            .zip(durations)
            .map(|(&m, &t)| {
                let rate = 10f64.powf(a - b * (m - dm / 2.0)) - 10f64.powf(a - b * (m + dm / 2.0));
                WeichertBin { mag: m, duration: t, count: (rate * t).round() as usize }
            })
            .collect()
    }

    #[test]
    fn weichert_recovers_b_and_rate() {
        let mags = [4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0];
        let durs = [10.0, 20.0, 40.0, 80.0, 150.0, 200.0, 300.0];
        let bins = weichert_bins(1.0, 5.0, 0.5, &mags, &durs);
        let fit = b_value_weichert(&bins).unwrap();
        assert!((fit.b - 1.0).abs() < 0.03, "b={}", fit.b);
        assert!(fit.b_std_error > 0.0 && fit.b_std_error < 0.2);
        // Tasa anual m >= 3.75: 10^(5 − 1·3.75) = 17.78/año.
        let expected = 10f64.powf(5.0 - 3.75);
        assert!((fit.rate - expected).abs() / expected < 0.1, "rate={}", fit.rate);
    }

    /// Con duraciones iguales Weichert colapsa al MLE binado clásico.
    #[test]
    fn weichert_equal_durations_matches_aki_utsu() {
        let mags: Vec<f64> = (0..30).map(|i| 3.0 + i as f64 * 0.1).collect();
        let durs = vec![50.0; 30];
        let bins = weichert_bins(1.0, 5.0, 0.1, &mags, &durs);
        let fit = b_value_weichert(&bins).unwrap();
        // Catálogo equivalente para Aki-Utsu: eventos en los centros de bin.
        let mut ev = Vec::new();
        for b in &bins {
            for _ in 0..b.count {
                ev.push(Event::new(0.0, 0.0, 0.0, 10.0, b.mag));
            }
        }
        let b_utsu = b_value_aki_utsu(&Catalog::new(ev), 3.0, 0.1).unwrap();
        assert!((fit.b - b_utsu).abs() < 0.02, "weichert={} utsu={b_utsu}", fit.b);
    }

    #[test]
    fn weichert_rejects_degenerate_input() {
        assert!(b_value_weichert(&[]).is_none());
        let one = [WeichertBin { mag: 4.0, duration: 10.0, count: 5 }];
        assert!(b_value_weichert(&one).is_none());
        let empty = [
            WeichertBin { mag: 4.0, duration: 10.0, count: 0 },
            WeichertBin { mag: 5.0, duration: 10.0, count: 0 },
        ];
        assert!(b_value_weichert(&empty).is_none());
    }

    #[test]
    fn std_error_shrinks_with_n() {
        let small = synthetic_gr(1.0, 2.0, 100);
        let big = synthetic_gr(1.0, 2.0, 10_000);
        let es = b_value_std_error(&small, 2.0, 0.0, 1.0).unwrap();
        let eb = b_value_std_error(&big, 2.0, 0.0, 1.0).unwrap();
        assert!(eb < es);
    }
}
