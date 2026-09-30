//! Ley modificada de Omori-Utsu para el decaimiento temporal de réplicas:
//! tasa, conteo esperado y ajuste MLE (Ogata 1983) de una secuencia.

use forge_core::{func, LShade, Maximize, Optimizer, Termination};

/// Parámetros de la ley modificada de Omori-Utsu: n(t) = K / (t + c)^p.
#[derive(Debug, Clone, Copy)]
pub struct OmoriParams {
    pub k: f64,
    pub c: f64,
    pub p: f64,
}

impl OmoriParams {
    /// Tasa de réplicas en el tiempo `t` desde el mainshock.
    pub fn rate(&self, t: f64) -> f64 {
        self.k / (t + self.c).powf(self.p)
    }
}

/// Número esperado de réplicas entre `t1` y `t2` (integral de la ley de Omori).
pub fn expected_count(params: &OmoriParams, t1: f64, t2: f64) -> f64 {
    if (params.p - 1.0).abs() < 1e-9 {
        params.k * ((t2 + params.c).ln() - (t1 + params.c).ln())
    } else {
        let e = 1.0 - params.p;
        params.k / e * ((t2 + params.c).powf(e) - (t1 + params.c).powf(e))
    }
}

/// Log-verosimilitud de la ley de Omori-Utsu para una secuencia de réplicas
/// (Ogata 1983): tiempos `times` desde el mainshock, observados en
/// `[t_start, t_end]`; `LL = Σ [ln K − p·ln(tᵢ+c)] − K·∫(t+c)^{−p} dt`.
/// Devuelve `-∞` en parámetros inadmisibles (para que forge los rechace).
pub fn log_likelihood(params: &OmoriParams, times: &[f64], t_start: f64, t_end: f64) -> f64 {
    if !(params.k > 0.0 && params.c > 0.0 && params.p.is_finite()) || !(t_end > t_start) {
        return f64::NEG_INFINITY;
    }
    let ln_k = params.k.ln();
    let mut sum = 0.0;
    for &t in times {
        if t >= t_start && t <= t_end {
            sum += ln_k - params.p * (t + params.c).ln();
        }
    }
    let unit = OmoriParams { k: 1.0, ..*params };
    sum - params.k * expected_count(&unit, t_start, t_end)
}

/// Resultado del ajuste MLE de Omori-Utsu.
#[derive(Debug, Clone, Copy)]
pub struct OmoriFit {
    pub params: OmoriParams,
    pub log_likelihood: f64,
}

/// Ajuste MLE de la ley de Omori-Utsu con semilla y presupuesto explícitos.
/// Maximiza [`log_likelihood`] con L-SHADE (`forge`), con `K` y `c` en log10.
/// Determinista para una semilla dada. `None` con menos de 3 eventos en la
/// ventana (3 parámetros) o si el óptimo no es finito.
pub fn fit_seeded(
    times: &[f64],
    t_start: f64,
    t_end: f64,
    budget: usize,
    seed: u64,
) -> Option<OmoriFit> {
    if !(t_end > t_start) {
        return None;
    }
    let n = times.iter().filter(|&&t| t >= t_start && t <= t_end).count();
    if n < 3 {
        return None;
    }
    let decode = |x: &[f64]| OmoriParams {
        k: 10f64.powf(x[0]),
        c: 10f64.powf(x[1]),
        p: x[2],
    };
    let bounds = vec![
        (-4.0, 6.0), // log10 K
        (-4.0, 1.0), // log10 c
        (0.6, 2.5),  // p
    ];
    let problem = Maximize(func(bounds, |x: &[f64]| {
        log_likelihood(&decode(x), times, t_start, t_end)
    }));
    let report =
        LShade::default().with_seed(seed).optimize(&problem, &Termination::budget(budget));
    let ll = report.best_value_maximized();
    if !ll.is_finite() {
        return None;
    }
    Some(OmoriFit { params: decode(report.best()), log_likelihood: ll })
}

/// Ajuste MLE con los defaults de la casa (presupuesto 20 000, semilla 42).
pub fn fit(times: &[f64], t_start: f64, t_end: f64) -> Option<OmoriFit> {
    fit_seeded(times, t_start, t_end, 20_000, 42)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rate_decays() {
        let p = OmoriParams { k: 100.0, c: 0.1, p: 1.2 };
        assert!(p.rate(0.0) > p.rate(10.0));
    }

    #[test]
    fn expected_count_is_finite_positive() {
        let p = OmoriParams { k: 100.0, c: 0.1, p: 1.2 };
        let n = expected_count(&p, 0.0, 10.0);
        assert!(n.is_finite() && n > 0.0, "n={n}");
    }

    /// Secuencia determinista por cuantiles inversos de la intensidad
    /// normalizada: F(t) = H(t)/H(T) con H la integral de Omori.
    fn quantile_sequence(params: &OmoriParams, t_end: f64) -> Vec<f64> {
        let unit = OmoriParams { k: 1.0, ..*params };
        let h_total = expected_count(&unit, 0.0, t_end);
        let n = (params.k * h_total).round() as usize;
        let e = 1.0 - params.p;
        (0..n)
            .map(|i| {
                let u = (i as f64 + 0.5) / n as f64;
                (params.c.powf(e) + u * e * h_total).powf(1.0 / e) - params.c
            })
            .collect()
    }

    #[test]
    fn fit_recovers_omori_parameters() {
        let truth = OmoriParams { k: 100.0, c: 0.1, p: 1.2 };
        let times = quantile_sequence(&truth, 30.0);
        assert!(times.len() > 400, "n={}", times.len());
        let fit = fit_seeded(&times, 0.0, 30.0, 4_000, 42).expect("fit");
        let ll_truth = log_likelihood(&truth, &times, 0.0, 30.0);
        assert!(
            fit.log_likelihood >= ll_truth - 0.5,
            "ll_fit={} ll_truth={ll_truth}",
            fit.log_likelihood
        );
        assert!((fit.params.p - truth.p).abs() < 0.1, "p={}", fit.params.p);
        assert!(
            (fit.params.k - truth.k).abs() / truth.k < 0.2,
            "k={}",
            fit.params.k
        );
    }

    #[test]
    fn fit_rejects_tiny_sequences() {
        assert!(fit(&[1.0, 2.0], 0.0, 10.0).is_none());
        assert!(fit(&[1.0, 2.0, 3.0], 10.0, 0.0).is_none());
    }
}
