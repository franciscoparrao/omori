//! Declustering espacio-temporal: Gardner & Knopoff (1974) y Reasenberg (1985).
//!
//! Reasenberg es un port fiel de `cluster2000x.f` (USGS), con dos decisiones
//! documentadas donde el Fortran es ambiguo o inaplicable:
//! - `rmain = 0` para eventos aún no clusterizados (el Fortran lee `cmag1(0)`,
//!   fuera de rango).
//! - Sin ajuste por errores de localización (`ierradj = 1`, el default del
//!   programa; nuestro `Event` no trae errores hipocentrales).

use crate::catalog::{Catalog, Event};

/// Ventana de distancia (km) en función de la magnitud (Gardner-Knopoff).
pub fn gk_distance_window(mag: f64) -> f64 {
    10f64.powf(0.1238 * mag + 0.983)
}

/// Ventana temporal (días) en función de la magnitud (Gardner-Knopoff).
pub fn gk_time_window(mag: f64) -> f64 {
    if mag >= 6.5 {
        10f64.powf(0.032 * mag + 2.7389)
    } else {
        10f64.powf(0.5409 * mag - 0.547)
    }
}

/// Distancia epicentral aproximada (km), proyección equirectangular.
fn epicentral_km(a: &Event, b: &Event) -> f64 {
    const R: f64 = 6371.0;
    let lat_m = (a.lat + b.lat) * 0.5 * std::f64::consts::PI / 180.0;
    let dx = (b.lon - a.lon) * std::f64::consts::PI / 180.0 * lat_m.cos();
    let dy = (b.lat - a.lat) * std::f64::consts::PI / 180.0;
    R * (dx * dx + dy * dy).sqrt()
}

/// Núcleo del declustering de Gardner-Knopoff. Con `chained = false` solo las
/// ventanas de eventos independientes capturan réplicas (greedy, v0); con
/// `chained = true` las ventanas de las réplicas también propagan (réplica de
/// réplica, como el encadenamiento de zmap/cluster).
fn gardner_knopoff_core(cat: &Catalog, chained: bool) -> Catalog {
    let mut events = cat.events.clone();
    events.sort_by(|a, b| a.time.partial_cmp(&b.time).unwrap_or(std::cmp::Ordering::Equal));
    let n = events.len();
    let mut is_aftershock = vec![false; n];
    for i in 0..n {
        if is_aftershock[i] && !chained {
            continue;
        }
        let dt = gk_time_window(events[i].mag);
        let dd = gk_distance_window(events[i].mag);
        for j in (i + 1)..n {
            if is_aftershock[j] {
                continue;
            }
            if events[j].time - events[i].time > dt {
                break;
            }
            if events[j].mag <= events[i].mag && epicentral_km(&events[i], &events[j]) <= dd {
                is_aftershock[j] = true;
            }
        }
    }
    Catalog::new(
        events
            .iter()
            .zip(is_aftershock)
            .filter(|(_, a)| !*a)
            .map(|(e, _)| *e)
            .collect(),
    )
}

/// Declustering v0 (greedy sobre la ventana de Gardner-Knopoff): marca como
/// réplica todo evento posterior de menor o igual magnitud dentro de la ventana
/// espacio-temporal de un evento independiente. Devuelve el catálogo de fondo.
pub fn gardner_knopoff(cat: &Catalog) -> Catalog {
    gardner_knopoff_core(cat, false)
}

/// Declustering de Gardner-Knopoff con encadenamiento: la ventana de una
/// réplica también captura eventos (réplica de réplica), como en las
/// implementaciones tipo zmap/cluster. Más agresivo que [`gardner_knopoff`].
/// La paridad numérica exacta contra zmap sigue pendiente de validación.
pub fn gardner_knopoff_chained(cat: &Catalog) -> Catalog {
    gardner_knopoff_core(cat, true)
}

/// Distancia epicentral haversine (km), esfera de radio 6371.227 km
/// (la convención de hmtk/SeismoStats para Gardner-Knopoff Type 1).
fn haversine_km(a: &Event, b: &Event) -> f64 {
    const R: f64 = 6371.227;
    let rad = std::f64::consts::PI / 180.0;
    let (la, lb) = (a.lat * rad, b.lat * rad);
    let dlat = lb - la;
    let dlon = (b.lon - a.lon) * rad;
    let h = (dlat / 2.0).sin().powi(2) + la.cos() * lb.cos() * (dlon / 2.0).sin().powi(2);
    2.0 * R * h.sqrt().atan2((1.0 - h).sqrt())
}

/// Gardner-Knopoff "Type 1" (prioridad por magnitud, como hmtk/SeismoStats):
/// procesa los eventos de mayor a menor magnitud (empates: el más temprano
/// primero) y cada evento aún no reclamado toma como cluster a todos los no
/// reclamados dentro de su ventana — réplicas hasta `+T` y premonitores hasta
/// `−fs_time_prop·T` — con distancia epicentral haversine desde el mainshock
/// (sin encadenamiento). Devuelve el catálogo de fondo (los mainshocks).
pub fn gardner_knopoff_type1(cat: &Catalog, fs_time_prop: f64) -> Catalog {
    let mut events = cat.events.clone();
    events.sort_by(|a, b| a.time.partial_cmp(&b.time).unwrap_or(std::cmp::Ordering::Equal));
    let n = events.len();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&x, &y| {
        events[y]
            .mag
            .partial_cmp(&events[x].mag)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then(events[x].time.partial_cmp(&events[y].time).unwrap_or(std::cmp::Ordering::Equal))
    });
    let mut claimed = vec![false; n];
    let mut mainshock = vec![true; n];
    for &i in &order {
        if claimed[i] {
            continue;
        }
        let dd = gk_distance_window(events[i].mag);
        let dt = gk_time_window(events[i].mag);
        for j in 0..n {
            if claimed[j] {
                continue;
            }
            let d = events[j].time - events[i].time;
            if d < -dt * fs_time_prop || d > dt {
                continue;
            }
            if haversine_km(&events[i], &events[j]) > dd {
                continue;
            }
            claimed[j] = true;
            mainshock[j] = false;
        }
        mainshock[i] = true;
    }
    Catalog::new(
        events.iter().zip(&mainshock).filter(|(_, m)| **m).map(|(e, _)| *e).collect(),
    )
}

/// Parámetros del algoritmo de Reasenberg (1985), con los defaults de
/// `cluster2000x.f` (el Fortran los expresa en minutos; aquí en días).
/// `xmeff` debe reflejar la completitud del catálogo (usar Mc).
#[derive(Debug, Clone, Copy)]
pub struct ReasenbergParams {
    /// Radios de grieta que definen la zona de interacción (rfact).
    pub rfact: f64,
    /// Magnitud de corte efectiva; dentro de un cluster se eleva a
    /// `xmeff + xk·M_mayor` (xmeff).
    pub xmeff: f64,
    /// Fracción de la magnitud mayor que eleva el corte efectivo (xk).
    pub xk: f64,
    /// Look-ahead en días para eventos no clusterizados (tau0).
    pub tau0: f64,
    /// Cota inferior del look-ahead dentro de un cluster, días (taumin).
    pub tau_min: f64,
    /// Cota superior del look-ahead dentro de un cluster, días (taumax).
    pub tau_max: f64,
    /// Confianza de observar el próximo evento del cluster (p1).
    pub p: f64,
}

impl Default for ReasenbergParams {
    // data tau0,taumin,taumax,p1,xk /2880., 2880., 14400., 0.99, .5/ (minutos)
    // data xmeff,rfact /1.5, 10.0/
    fn default() -> Self {
        Self {
            rfact: 10.0,
            xmeff: 1.5,
            xk: 0.5,
            tau0: 2.0,
            tau_min: 2.0,
            tau_max: 10.0,
            p: 0.99,
        }
    }
}

/// Radio (km) de una grieta circular para magnitud `m` con caída de esfuerzo
/// de 30 bar (Kanamori & Anderson 1975): `log a = 0.4·M − 1.45 − log(Δσ)/3`.
fn crack_radius_km(m: f64) -> f64 {
    0.011 * 10f64.powf(0.4 * m)
}

/// Distancia epicentral (km) como `delaz` de cluster2000x: esfera con latitud
/// geocéntrica (achatamiento 0.993231) y radio dependiente de la latitud media.
fn delaz_km(a: &Event, b: &Event) -> f64 {
    if a.lat == b.lat && a.lon == b.lon {
        return 0.0;
    }
    const RAD: f64 = 1.745329e-2;
    const PI2: f64 = 1.570796;
    const FLAT: f64 = 0.993231;
    let acol = PI2 - (FLAT * (a.lat * RAD).tan()).atan();
    let bcol = PI2 - (FLAT * (b.lat * RAD).tan()).atan();
    let diflon = (b.lon - a.lon) * RAD;
    let cosdel =
        (acol.sin() * bcol.sin()).mul_add(diflon.cos(), acol.cos() * bcol.cos()).clamp(-1.0, 1.0);
    let colat = PI2 - (a.lat + b.lat) * RAD / 2.0;
    let radius = 6371.227 * (1.0 + 3.37853e-3 * (1.0 / 3.0 - colat.cos().powi(2)));
    cosdel.acos() * radius
}

/// Estado interno de un cluster de Reasenberg.
struct RCluster {
    members: Vec<usize>,
    /// Magnitud y tiempo del evento mayor (cmag1/ctim1).
    mag1: f64,
    t1: f64,
    alive: bool,
}

/// Salida del declustering de Reasenberg: eventos ordenados por tiempo,
/// cluster de cada evento (`None` = independiente) y miembros por cluster.
#[derive(Debug)]
pub struct ReasenbergOutput {
    pub events: Vec<Event>,
    pub cluster_of: Vec<Option<usize>>,
    pub clusters: Vec<Vec<usize>>,
}

impl ReasenbergOutput {
    /// Catálogo de fondo: independientes + el evento mayor de cada cluster,
    /// en orden temporal.
    pub fn background(&self) -> Catalog {
        let mut keep = vec![false; self.events.len()];
        for (i, c) in self.cluster_of.iter().enumerate() {
            keep[i] = c.is_none();
        }
        for members in &self.clusters {
            let &imax = members
                .iter()
                .reduce(|a, b| if self.events[*b].mag > self.events[*a].mag { b } else { a })
                .expect("cluster no vacío");
            keep[imax] = true;
        }
        Catalog::new(
            self.events.iter().zip(&keep).filter(|(_, k)| **k).map(|(e, _)| *e).collect(),
        )
    }
}

/// Declustering de Reasenberg (1985, JGR 90), port de `cluster2000x.f`:
/// asocia eventos en clusters por zonas de interacción espacio-temporales.
/// El look-ahead τ crece con el tiempo transcurrido desde el evento mayor del
/// cluster (τ = −ln(1−p)·t / 10^{(ΔM−1)·2/3}, ΔM = (1−xk)·M_mayor − xmeff,
/// acotado a [tau_min, tau_max]); la zona espacial es
/// `rfact·r(Mᵢ) + r(M_mayor del cluster)` (radios de grieta, tope 30 km) sobre
/// la distancia hipocentral. Clusters que comparten un par asociado se fusionan.
pub fn reasenberg(cat: &Catalog, params: &ReasenbergParams) -> ReasenbergOutput {
    let mut events = cat.events.clone();
    events.sort_by(|a, b| a.time.partial_cmp(&b.time).unwrap_or(std::cmp::Ordering::Equal));
    let n = events.len();
    let mut cluster_of: Vec<Option<usize>> = vec![None; n];
    let mut clusters: Vec<RCluster> = Vec::new();
    let ln1p = -(1.0 - params.p).ln();

    // Agrega el evento `l` al cluster `k`, actualizando el evento mayor
    // (estrictamente mayor, como el Fortran).
    let add = |clusters: &mut Vec<RCluster>, cluster_of: &mut Vec<Option<usize>>, l: usize, k: usize, ev: &[Event]| {
        clusters[k].members.push(l);
        cluster_of[l] = Some(k);
        if ev[l].mag > clusters[k].mag1 {
            clusters[k].mag1 = ev[l].mag;
            clusters[k].t1 = ev[l].time;
        }
    };

    for i in 0..n {
        // Look-ahead τ del evento i (fijo durante su barrido, como el Fortran).
        let tau = match cluster_of[i] {
            Some(k) => {
                let t = events[i].time - clusters[k].t1;
                if t <= 0.0 {
                    params.tau0
                } else {
                    let deltam = (1.0 - params.xk) * clusters[k].mag1 - params.xmeff;
                    let denom = 10f64.powf((deltam - 1.0) * 2.0 / 3.0);
                    (ln1p * t / denom).clamp(params.tau_min, params.tau_max)
                }
            }
            None => params.tau0,
        };
        for j in (i + 1)..n {
            if cluster_of[j].is_some() && cluster_of[j] == cluster_of[i] {
                continue;
            }
            if events[j].time - events[i].time > tau {
                break;
            }
            // Test espacial: distancia hipocentral vs zona de interacción.
            let dz = events[i].depth - events[j].depth;
            let re = delaz_km(&events[i], &events[j]);
            let r = (re * re + dz * dz).sqrt();
            let r1 = params.rfact * crack_radius_km(events[i].mag);
            let rmain = cluster_of[i].map_or(0.0, |k| crack_radius_km(clusters[k].mag1));
            let rtest = (r1 + rmain).min(30.0);
            if r > rtest {
                continue;
            }
            match (cluster_of[i], cluster_of[j]) {
                (Some(ki), Some(kj)) => {
                    // Fusión en el cluster creado primero (menor índice).
                    let (k, l) = if ki < kj { (ki, kj) } else { (kj, ki) };
                    let moved = std::mem::take(&mut clusters[l].members);
                    for &m in &moved {
                        cluster_of[m] = Some(k);
                    }
                    clusters[k].members.extend(moved);
                    if clusters[l].mag1 > clusters[k].mag1 {
                        clusters[k].mag1 = clusters[l].mag1;
                        clusters[k].t1 = clusters[l].t1;
                    }
                    clusters[l].alive = false;
                }
                (Some(k), None) => add(&mut clusters, &mut cluster_of, j, k, &events),
                // τ no se recalcula al clusterizarse i a mitad de barrido
                // (fiel al Fortran, que fija τ por evento).
                (None, Some(k)) => add(&mut clusters, &mut cluster_of, i, k, &events),
                (None, None) => {
                    clusters.push(RCluster {
                        members: vec![i],
                        mag1: events[i].mag,
                        t1: events[i].time,
                        alive: true,
                    });
                    let k = clusters.len() - 1;
                    cluster_of[i] = Some(k);
                    add(&mut clusters, &mut cluster_of, j, k, &events);
                }
            }
        }
    }

    // Compacta los clusters vivos y renumera.
    let mut live: Vec<Vec<usize>> = Vec::new();
    let mut remap = vec![usize::MAX; clusters.len()];
    for (k, c) in clusters.iter_mut().enumerate() {
        if c.alive {
            remap[k] = live.len();
            live.push(std::mem::take(&mut c.members));
        }
    }
    for c in cluster_of.iter_mut() {
        if let Some(k) = *c {
            *c = Some(remap[k]);
        }
    }
    ReasenbergOutput { events, cluster_of, clusters: live }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn windows_are_monotonic() {
        assert!(gk_distance_window(7.0) > gk_distance_window(5.0));
        assert!(gk_time_window(7.0) > gk_time_window(5.0));
    }

    #[test]
    fn removes_nearby_aftershocks() {
        let mut ev = vec![Event::new(0.0, -71.0, -33.0, 10.0, 6.0)];
        for i in 1..=5 {
            ev.push(Event::new(i as f64 * 0.1, -71.0, -33.0, 10.0, 4.0));
        }
        ev.push(Event::new(1.0, -60.0, -20.0, 10.0, 5.0)); // lejano => independiente
        let bg = gardner_knopoff(&Catalog::new(ev));
        assert_eq!(bg.len(), 2, "bg={}", bg.len());
    }

    /// Cadena M6 → M5 → M4: el M4 cae fuera de la ventana espacial del M6
    /// (80 km > 53 km) pero dentro de la del M5 (35 km < 40 km). Solo el
    /// encadenado lo captura.
    #[test]
    fn chained_propagates_through_aftershocks() {
        let km = 1.0 / 111.19; // grados de latitud por km (equirectangular)
        let ev = vec![
            Event::new(0.0, 0.0, 0.0, 10.0, 6.0),
            Event::new(1.0, 0.0, 45.0 * km, 10.0, 5.0),
            Event::new(50.0, 0.0, 80.0 * km, 10.0, 4.0),
        ];
        let cat = Catalog::new(ev);
        assert_eq!(gardner_knopoff(&cat).len(), 2, "v0: M4 sobrevive");
        assert_eq!(gardner_knopoff_chained(&cat).len(), 1, "encadenado: M4 cae");
    }

    /// Grados de latitud por km cerca del ecuador según delaz.
    const KM: f64 = 1.0 / 111.3;

    /// Type 1: el evento mayor reclama su ventana primero (aunque sea
    /// posterior), y los premonitores caen dentro de −fs_time_prop·T.
    #[test]
    fn type1_magnitude_priority_and_foreshocks() {
        // M4 premonitor en t=90; M6 mainshock en t=100; M4 réplica en t=150.
        // La ventana del M6 (T≈499 d) captura a ambos hacia atrás y adelante.
        let ev = vec![
            Event::new(90.0, 0.0, 0.0, 10.0, 4.0),
            Event::new(100.0, 0.0, 0.0, 10.0, 6.0),
            Event::new(150.0, 0.0, 0.0, 10.0, 4.0),
        ];
        let bg = gardner_knopoff_type1(&Catalog::new(ev.clone()), 1.0);
        assert_eq!(bg.len(), 1);
        assert_eq!(bg.events[0].mag, 6.0, "el mainshock M6 sobrevive");
        // Sin ventana de premonitores, el M4 de t=90 sobrevive.
        let bg0 = gardner_knopoff_type1(&Catalog::new(ev), 0.0);
        assert_eq!(bg0.len(), 2);
    }

    #[test]
    fn type1_haversine_matches_reference() {
        // Ejemplo del docstring de SeismoStats: 1 grado de latitud.
        let a = Event::new(0.0, 8.0, 47.0, 0.0, 5.0);
        let b = Event::new(0.0, 8.0, 48.0, 0.0, 5.0);
        assert!((haversine_km(&a, &b) - 111.19888854).abs() < 1e-6);
    }

    /// El look-ahead crece dentro del cluster: un evento a 2.5 días del
    /// mainshock queda fuera de tau0 = 2 días, pero un puente al día 1 extiende
    /// la ventana (τ(t=1) ≈ 2.14 días con xmeff=1.5, M=6) y lo captura.
    #[test]
    fn reasenberg_look_ahead_grows_within_cluster() {
        let p = ReasenbergParams::default();
        let main = Event::new(0.0, 0.0, 0.0, 10.0, 6.0);
        let bridge = Event::new(1.0, 0.0, 0.0, 10.0, 4.0);
        let late = Event::new(2.5, 0.0, 0.0, 10.0, 4.0);

        let with_bridge = reasenberg(&Catalog::new(vec![main, bridge, late]), &p);
        assert_eq!(with_bridge.clusters.len(), 1);
        assert_eq!(with_bridge.background().len(), 1, "solo el mainshock queda");

        let without = reasenberg(&Catalog::new(vec![main, late]), &p);
        assert!(without.clusters.is_empty());
        assert_eq!(without.background().len(), 2, "sin puente, el tardio es independiente");
    }

    /// Dos clusters que comparten un par asociado se fusionan en uno
    /// (A: M5 en x=0; B: M5 en x=22 km; C se une a A y luego B2→C fusiona).
    #[test]
    fn reasenberg_merges_linked_clusters() {
        let p = ReasenbergParams::default();
        let ev = vec![
            Event::new(0.0, 0.0, 0.0, 10.0, 5.0),        // A (mainshock cluster A)
            Event::new(0.1, 0.0, 22.0 * KM, 10.0, 5.0),  // B (mainshock cluster B)
            Event::new(0.2, 0.0, 0.0, 10.0, 4.0),        // A2 → A (r=0)
            Event::new(0.3, 0.0, 13.0 * KM, 10.0, 4.0),  // B2 → B (9 <= 11; 13 > 12.1 de A)
            Event::new(0.4, 0.0, 8.5 * KM, 10.0, 4.0),   // C → A (8.5 <= 12.1); B2→C (4.5 <= 5.48) fusiona
        ];
        let out = reasenberg(&Catalog::new(ev), &p);
        assert_eq!(out.clusters.len(), 1, "clusters={:?}", out.clusters);
        assert_eq!(out.clusters[0].len(), 5);
        let bg = out.background();
        assert_eq!(bg.len(), 1);
        assert_eq!(bg.events[0].time, 0.0, "el mayor del cluster fusionado es A");
    }

    /// Eventos lejanos en espacio o tiempo no se asocian.
    #[test]
    fn reasenberg_keeps_independents() {
        let p = ReasenbergParams::default();
        let ev = vec![
            Event::new(0.0, 0.0, 0.0, 10.0, 5.0),
            Event::new(0.5, 0.0, 200.0 * KM, 10.0, 4.0), // lejos en espacio
            Event::new(30.0, 0.0, 0.0, 10.0, 4.0),       // lejos en tiempo
        ];
        let out = reasenberg(&Catalog::new(ev), &p);
        assert!(out.clusters.is_empty());
        assert_eq!(out.background().len(), 3);
    }

    /// La distancia delaz reproduce el orden de magnitud esperado
    /// (~111 km por grado de latitud) y es simétrica.
    #[test]
    fn delaz_is_sane() {
        let a = Event::new(0.0, -70.0, -20.0, 0.0, 5.0);
        let b = Event::new(0.0, -70.0, -21.0, 0.0, 5.0);
        let d = delaz_km(&a, &b);
        assert!((d - 111.0).abs() < 1.0, "d={d}");
        assert_eq!(delaz_km(&a, &b), delaz_km(&b, &a));
        assert_eq!(delaz_km(&a, &a), 0.0);
    }
}
