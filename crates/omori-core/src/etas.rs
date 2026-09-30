//! Modelo epidémico de réplicas (ETAS temporal, Ogata 1988).
//!
//! Intensidad condicional, log-verosimilitud exacta (compensador analítico),
//! simulación por thinning (Ogata 1981) y ajuste MLE reusando `forge`
//! (L-SHADE, determinista por semilla). El tiempo va en la misma escala del
//! catálogo (p. ej. días decimales).

use crate::catalog::{Catalog, Event};
use crate::omori::{expected_count, OmoriParams};
use forge_core::{func, LShade, Maximize, Optimizer, Rng, Termination};

/// Parámetros del ETAS temporal: intensidad de fondo `mu`, productividad `k`,
/// `c` y `p` de Omori, y `alpha` (dependencia de la productividad con la magnitud).
#[derive(Debug, Clone, Copy)]
pub struct EtasParams {
    pub mu: f64,
    pub k: f64,
    pub c: f64,
    pub alpha: f64,
    pub p: f64,
}

impl Default for EtasParams {
    fn default() -> Self {
        Self { mu: 0.1, k: 0.1, c: 0.01, alpha: 1.0, p: 1.1 }
    }
}

impl EtasParams {
    /// Parámetros admisibles: finitos, `mu, k >= 0`, `c > 0`.
    fn valid(&self) -> bool {
        self.mu.is_finite()
            && self.k.is_finite()
            && self.c.is_finite()
            && self.alpha.is_finite()
            && self.p.is_finite()
            && self.mu >= 0.0
            && self.k >= 0.0
            && self.c > 0.0
    }
}

/// Suma de contribuciones disparadas por los eventos con `time < t`
/// (o `time <= t` si `inclusive`, para la cota superior del thinning).
fn triggered_sum(params: &EtasParams, events: &[Event], t: f64, m0: f64, inclusive: bool) -> f64 {
    let mut s = 0.0;
    for e in events {
        let dt = t - e.time;
        if dt > 0.0 || (inclusive && dt == 0.0) {
            s += params.k * (params.alpha * (e.mag - m0)).exp() / (dt + params.c).powf(params.p);
        }
    }
    s
}

/// Intensidad condicional λ(t) del ETAS temporal, dado el catálogo (aportan los
/// eventos con `time < t`) y una magnitud de referencia `m0`.
pub fn conditional_intensity(params: &EtasParams, cat: &Catalog, t: f64, m0: f64) -> f64 {
    params.mu + triggered_sum(params, &cat.events, t, m0, false)
}

/// Log-verosimilitud exacta del ETAS temporal sobre `[t_start, t_end]`
/// (Ogata 1988): `Σ log λ(tᵢ) − ∫ λ(t) dt`, con la suma sobre los eventos de la
/// ventana y el compensador resuelto analíticamente por evento (los anteriores a
/// `t_start` aportan como historia). Devuelve `-∞` si los parámetros son
/// inadmisibles o la ventana es degenerada, de modo que un optimizador de
/// `forge` lo trate como infactible.
pub fn log_likelihood(params: &EtasParams, cat: &Catalog, t_start: f64, t_end: f64, m0: f64) -> f64 {
    if !params.valid() || !(t_end > t_start) {
        return f64::NEG_INFINITY;
    }
    let mut sum = 0.0;
    for e in &cat.events {
        if e.time >= t_start && e.time <= t_end {
            let lam = conditional_intensity(params, cat, e.time, m0);
            if !(lam > 0.0) || !lam.is_finite() {
                return f64::NEG_INFINITY;
            }
            sum += lam.ln();
        }
    }
    sum - intensity_integral(params, cat, t_start, t_end, m0)
}

/// Integral de la intensidad condicional `∫ λ(t) dt` sobre `[t_start, t_end]`
/// dada la historia (el compensador de la verosimilitud): μ·T + Σⱼ
/// k·e^{α(mⱼ−m0)} ∫ (u+c)^{−p} du, con la integral resuelta por la ley de
/// Omori con K = 1. Los eventos con `time < t_end` aportan su cola.
fn intensity_integral(params: &EtasParams, cat: &Catalog, t_start: f64, t_end: f64, m0: f64) -> f64 {
    let unit = OmoriParams { k: 1.0, c: params.c, p: params.p };
    let mut total = params.mu * (t_end - t_start);
    for e in &cat.events {
        if e.time < t_end {
            let s1 = (t_start - e.time).max(0.0);
            let s2 = t_end - e.time;
            total += params.k * (params.alpha * (e.mag - m0)).exp() * expected_count(&unit, s1, s2);
        }
    }
    total
}

/// Número esperado de eventos con M >= m0 en la ventana futura `[t1, t2]`,
/// contando solo el fondo y la primera generación disparada por la historia
/// observada (sin réplicas de réplicas futuras): es la integral analítica de
/// λ(t) dada la historia, una **cota inferior** del esperado completo. Para el
/// esperado con cascadas usar [`forecast`].
pub fn expected_count_window(params: &EtasParams, history: &Catalog, t1: f64, t2: f64, m0: f64) -> f64 {
    if !params.valid() || !(t2 > t1) {
        return f64::NAN;
    }
    intensity_integral(params, history, t1, t2, m0)
}

/// Razón de ramificación n: número esperado de hijos directos por evento,
/// promediado sobre la G-R con `β = b·ln10` (Helmstetter & Sornette 2002):
/// `n = k · β/(β−α) · c^{1−p}/(p−1)`. Con `p <= 1` o `β <= α` la esperanza
/// diverge (devuelve `+∞`); `n >= 1` es régimen supercrítico.
pub fn branching_ratio(params: &EtasParams, b_value: f64) -> f64 {
    let beta = b_value * std::f64::consts::LN_10;
    if params.p <= 1.0 || beta <= params.alpha {
        return f64::INFINITY;
    }
    params.k * beta / (beta - params.alpha) * params.c.powf(1.0 - params.p) / (params.p - 1.0)
}

/// Tope de seguridad de la simulación (catálogos supercríticos explotan).
const SIM_MAX_EVENTS: usize = 100_000;

/// Simula la continuación de un catálogo ETAS sobre `[t_start, t_end)` por
/// thinning (Ogata 1981), condicionada a una `history` observada (sus eventos
/// disparan réplicas pero no se re-simulan; deben tener `time < t_start`).
/// Entre eventos λ(t) decae, así que λ(t⁺) acota por arriba y el candidato
/// exponencial se acepta con probabilidad λ(t)/λ̄. Magnitudes Gutenberg-Richter
/// con `b_value` sobre `m0` (lon/lat/prof en 0: modelo temporal). Devuelve solo
/// los eventos nuevos. Determinista para una semilla dada (RNG de `forge`).
/// Si el régimen es supercrítico trunca en `SIM_MAX_EVENTS`.
pub fn simulate_from(
    params: &EtasParams,
    history: &Catalog,
    m0: f64,
    b_value: f64,
    t_start: f64,
    t_end: f64,
    seed: u64,
) -> Catalog {
    let beta = b_value * std::f64::consts::LN_10;
    let mut rng = Rng::new(seed);
    let n_hist = history.len();
    let mut events: Vec<Event> = history.events.clone();
    let mut t = t_start;
    while events.len() - n_hist < SIM_MAX_EVENTS {
        let lam_bar = params.mu + triggered_sum(params, &events, t, m0, true);
        if !(lam_bar > 0.0) || !lam_bar.is_finite() {
            break;
        }
        t += -(1.0 - rng.uniform()).ln() / lam_bar;
        if t >= t_end {
            break;
        }
        let lam = params.mu + triggered_sum(params, &events, t, m0, false);
        if rng.uniform() * lam_bar <= lam {
            let mag = m0 - (1.0 - rng.uniform()).ln() / beta;
            events.push(Event::new(t, 0.0, 0.0, 0.0, mag));
        }
    }
    Catalog::new(events.split_off(n_hist))
}

/// Simula un catálogo ETAS en `[0, t_end)` desde historia vacía
/// (ver [`simulate_from`]).
pub fn simulate(params: &EtasParams, m0: f64, b_value: f64, t_end: f64, seed: u64) -> Catalog {
    simulate_from(params, &Catalog::default(), m0, b_value, 0.0, t_end, seed)
}

/// Pronóstico Monte Carlo del número de eventos con M >= m0 en `[t1, t2)`.
#[derive(Debug, Clone, Copy)]
pub struct Forecast {
    /// Media del número de eventos sobre las simulaciones.
    pub mean: f64,
    /// Mediana y cuantiles 5% / 95% del número de eventos.
    pub median: usize,
    pub q05: usize,
    pub q95: usize,
    /// Probabilidad de al menos un evento en la ventana.
    pub p_at_least_one: f64,
    pub n_sims: usize,
}

/// Pronóstico de tasa ETAS por Monte Carlo: simula `n_sims` continuaciones del
/// catálogo sobre `[t1, t2)` condicionadas a la `history` observada — con
/// cascadas completas (réplicas de réplicas futuras) — y resume la
/// distribución del conteo. Determinista para una semilla dada (streams
/// independientes por simulación vía `Rng::split`). Devuelve `None` con
/// parámetros inadmisibles, ventana degenerada o `n_sims = 0`.
pub fn forecast(
    params: &EtasParams,
    history: &Catalog,
    m0: f64,
    b_value: f64,
    t1: f64,
    t2: f64,
    n_sims: usize,
    seed: u64,
) -> Option<Forecast> {
    if !params.valid() || !(t2 > t1) || n_sims == 0 {
        return None;
    }
    let mut counts: Vec<usize> = (0..n_sims)
        .map(|i| {
            let s = forge_core::rng::mix_seed(seed, i as u64);
            simulate_from(params, history, m0, b_value, t1, t2, s).len()
        })
        .collect();
    counts.sort_unstable();
    let n = n_sims as f64;
    let q = |f: f64| counts[((f * (n_sims - 1) as f64).round() as usize).min(n_sims - 1)];
    Some(Forecast {
        mean: counts.iter().sum::<usize>() as f64 / n,
        median: q(0.5),
        q05: q(0.05),
        q95: q(0.95),
        p_at_least_one: counts.iter().filter(|&&c| c > 0).count() as f64 / n,
        n_sims,
    })
}

/// Resultado del ajuste MLE del ETAS.
#[derive(Debug, Clone, Copy)]
pub struct EtasFit {
    pub params: EtasParams,
    pub log_likelihood: f64,
}

/// Decodifica el vector de decisión (mu, k, c en log10; alpha, p lineales).
fn decode(x: &[f64]) -> EtasParams {
    EtasParams {
        mu: 10f64.powf(x[0]),
        k: 10f64.powf(x[1]),
        c: 10f64.powf(x[2]),
        alpha: x[3],
        p: x[4],
    }
}

/// Ajuste MLE del ETAS temporal sobre `[t_start, t_end]` con semilla y
/// presupuesto de evaluaciones explícitos. Maximiza [`log_likelihood`] con
/// L-SHADE (`forge`), optimizando `mu`, `k`, `c` en log10 (mejor condicionado)
/// y `alpha`, `p` lineales. Determinista para una semilla dada. Devuelve `None`
/// si no hay eventos en la ventana o el óptimo no es finito.
pub fn fit_seeded(
    cat: &Catalog,
    t_start: f64,
    t_end: f64,
    m0: f64,
    budget: usize,
    seed: u64,
) -> Option<EtasFit> {
    if !(t_end > t_start) {
        return None;
    }
    let n = cat.events.iter().filter(|e| e.time >= t_start && e.time <= t_end).count();
    if n == 0 {
        return None;
    }
    // Cotas: mu no puede superar la tasa media total; k, c en décadas amplias.
    let rate = n as f64 / (t_end - t_start);
    let bounds = vec![
        ((rate * 1e-3).log10(), (rate * 2.0).log10()), // log10 mu
        (-4.0, 1.0),                                   // log10 k
        (-4.0, 0.5),                                   // log10 c
        (0.0, 3.0),                                    // alpha
        (0.6, 2.2),                                    // p
    ];
    let problem = Maximize(func(bounds, |x: &[f64]| {
        log_likelihood(&decode(x), cat, t_start, t_end, m0)
    }));
    let report =
        LShade::default().with_seed(seed).optimize(&problem, &Termination::budget(budget));
    let ll = report.best_value_maximized();
    if !ll.is_finite() {
        return None;
    }
    Some(EtasFit { params: decode(report.best()), log_likelihood: ll })
}

/// Ajuste MLE con los defaults de la casa (presupuesto 20 000, semilla 42).
pub fn fit(cat: &Catalog, t_start: f64, t_end: f64, m0: f64) -> Option<EtasFit> {
    fit_seeded(cat, t_start, t_end, m0, 20_000, 42)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::catalog::{Catalog, Event};

    fn toy_catalog() -> Catalog {
        Catalog::new(vec![
            Event::new(-2.0, 0.0, 0.0, 10.0, 4.5), // historia pre-ventana
            Event::new(0.5, 0.0, 0.0, 10.0, 4.0),
            Event::new(1.0, 0.0, 0.0, 10.0, 5.0),
            Event::new(1.3, 0.0, 0.0, 10.0, 4.0),
            Event::new(4.0, 0.0, 0.0, 10.0, 4.2),
        ])
    }

    #[test]
    fn intensity_exceeds_background_after_event() {
        let cat = Catalog::new(vec![Event::new(0.0, 0.0, 0.0, 10.0, 5.0)]);
        let p = EtasParams::default();
        let lam = conditional_intensity(&p, &cat, 1.0, 3.0);
        assert!(lam > p.mu, "lam={lam}");
    }

    /// El compensador analítico debe coincidir con la integral numérica de λ.
    #[test]
    fn log_likelihood_matches_numerical_integration() {
        let cat = toy_catalog();
        let p = EtasParams { mu: 0.2, k: 0.05, c: 0.05, alpha: 1.0, p: 1.2 };
        let (t0, t1, m0) = (0.0, 10.0, 3.5);

        // Integral por trapecios sobre grilla fina (λ tiene saltos en los
        // eventos; el error del trapecio es O(h) ahí, tolerancia acorde).
        let n = 200_000usize;
        let h = (t1 - t0) / n as f64;
        let mut integral = 0.0;
        for i in 0..=n {
            let w = if i == 0 || i == n { 0.5 } else { 1.0 };
            integral += w * conditional_intensity(&p, &cat, t0 + i as f64 * h, m0);
        }
        integral *= h;

        let mut sum = 0.0;
        for e in &cat.events {
            if e.time >= t0 && e.time <= t1 {
                sum += conditional_intensity(&p, &cat, e.time, m0).ln();
            }
        }
        let ll_numeric = sum - integral;
        let ll = log_likelihood(&p, &cat, t0, t1, m0);
        assert!(
            (ll - ll_numeric).abs() < 1e-3,
            "analitica={ll} numerica={ll_numeric}"
        );
    }

    #[test]
    fn log_likelihood_rejects_invalid_params() {
        let cat = toy_catalog();
        let bad = EtasParams { c: -1.0, ..EtasParams::default() };
        assert_eq!(log_likelihood(&bad, &cat, 0.0, 10.0, 3.5), f64::NEG_INFINITY);
        let p = EtasParams::default();
        assert_eq!(log_likelihood(&p, &cat, 10.0, 0.0, 3.5), f64::NEG_INFINITY);
    }

    /// Parámetros subcríticos de referencia para simular (razón de ramificación
    /// ≈ 0.5: k·c^{1−p}/(p−1) · β/(β−α) con β = b·ln10).
    fn sim_params() -> EtasParams {
        EtasParams { mu: 0.3, k: 0.03, c: 0.05, alpha: 1.0, p: 1.2 }
    }

    #[test]
    fn simulate_is_deterministic_and_well_formed() {
        let p = sim_params();
        let a = simulate(&p, 3.0, 1.0, 150.0, 7);
        let b = simulate(&p, 3.0, 1.0, 150.0, 7);
        assert_eq!(a.events, b.events, "misma semilla => mismo catalogo");
        assert!(!a.is_empty());
        // Fondo esperado mu*T = 45; con réplicas debe superarlo holgadamente.
        assert!(a.len() > 45, "n={}", a.len());
        for e in &a.events {
            assert!(e.time >= 0.0 && e.time < 150.0 && e.mag >= 3.0);
        }
        let c = simulate(&p, 3.0, 1.0, 150.0, 8);
        assert_ne!(a.events, c.events, "semillas distintas => catalogos distintos");
    }

    /// El esperado analítico de primera generación coincide con la integral
    /// numérica de λ(t) sobre la ventana futura, dada la historia.
    #[test]
    fn expected_count_window_matches_numerical_integral() {
        let cat = toy_catalog();
        let p = EtasParams { mu: 0.2, k: 0.05, c: 0.05, alpha: 1.0, p: 1.2 };
        let (t1, t2, m0) = (5.0, 15.0, 3.5);
        let n = 200_000usize;
        let h = (t2 - t1) / n as f64;
        let mut integral = 0.0;
        for i in 0..=n {
            let w = if i == 0 || i == n { 0.5 } else { 1.0 };
            integral += w * conditional_intensity(&p, &cat, t1 + i as f64 * h, m0);
        }
        integral *= h;
        let analytic = expected_count_window(&p, &cat, t1, t2, m0);
        assert!((analytic - integral).abs() < 1e-4, "analitico={analytic} numerico={integral}");
    }

    #[test]
    fn branching_ratio_known_value() {
        // k·β/(β−α)·c^{1−p}/(p−1) con β=ln10: 0.03·1.7677·9.1028 = 0.4827.
        let n = branching_ratio(&sim_params(), 1.0);
        assert!((n - 0.4827).abs() < 1e-3, "n={n}");
        let sup = EtasParams { p: 1.0, ..sim_params() };
        assert!(branching_ratio(&sup, 1.0).is_infinite());
    }

    #[test]
    fn simulate_from_conditions_on_history() {
        let p = sim_params();
        // Historia: mainshock grande justo antes de la ventana.
        let hist = Catalog::new(vec![Event::new(99.0, 0.0, 0.0, 0.0, 7.0)]);
        let a = simulate_from(&p, &hist, 3.0, 1.0, 100.0, 130.0, 11);
        let b = simulate_from(&p, &hist, 3.0, 1.0, 100.0, 130.0, 11);
        assert_eq!(a.events, b.events, "misma semilla => misma continuacion");
        for e in &a.events {
            assert!(e.time >= 100.0 && e.time < 130.0);
        }
        // El M7 debe disparar bastante más que el fondo puro (mu*30 = 9).
        let quiet = simulate_from(&p, &Catalog::default(), 3.0, 1.0, 100.0, 130.0, 11);
        assert!(a.len() > quiet.len(), "con M7 {} vs fondo {}", a.len(), quiet.len());
    }

    #[test]
    fn forecast_is_deterministic_and_consistent() {
        let p = sim_params();
        let hist = Catalog::new(vec![Event::new(99.0, 0.0, 0.0, 0.0, 7.0)]);
        let (t1, t2, m0) = (100.0, 130.0, 3.0);
        let f = forecast(&p, &hist, m0, 1.0, t1, t2, 200, 42).expect("forecast");
        let f2 = forecast(&p, &hist, m0, 1.0, t1, t2, 200, 42).expect("forecast");
        assert_eq!(f.mean, f2.mean, "determinista");
        assert!(f.q05 <= f.median && f.median <= f.q95);
        assert!(f.p_at_least_one > 0.0 && f.p_at_least_one <= 1.0);
        // Con cascadas, la media MC debe superar la primera generación
        // analítica (y no explotar: régimen subcrítico, factor < 1/(1−n) ≈ 2).
        let gen1 = expected_count_window(&p, &hist, t1, t2, m0);
        assert!(f.mean > gen1, "mc={} gen1={gen1}", f.mean);
        assert!(f.mean < 2.5 * gen1, "mc={} gen1={gen1}", f.mean);
        // Sin argumentos válidos, None.
        assert!(forecast(&p, &hist, m0, 1.0, t2, t1, 200, 42).is_none());
        assert!(forecast(&p, &hist, m0, 1.0, t1, t2, 0, 42).is_none());
    }

    /// El MLE debe alcanzar al menos la verosimilitud de los parámetros
    /// verdaderos sobre un catálogo simulado con ellos.
    #[test]
    fn fit_reaches_true_likelihood() {
        let truth = sim_params();
        let (m0, t1) = (3.0, 150.0);
        let cat = simulate(&truth, m0, 1.0, t1, 7);
        let ll_truth = log_likelihood(&truth, &cat, 0.0, t1, m0);
        let fit = fit_seeded(&cat, 0.0, t1, m0, 3_000, 42).expect("fit");
        assert!(
            fit.log_likelihood >= ll_truth - 0.5,
            "ll_fit={} ll_truth={ll_truth}",
            fit.log_likelihood
        );
        assert!(fit.params.valid());
    }
}
