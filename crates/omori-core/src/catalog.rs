//! Estructuras de datos del catálogo (core, sin I/O).

/// Un evento sísmico. El tiempo va en una escala consistente (p. ej. días decimales).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Event {
    pub time: f64,
    pub lon: f64,
    pub lat: f64,
    pub depth: f64,
    pub mag: f64,
}

impl Event {
    pub fn new(time: f64, lon: f64, lat: f64, depth: f64, mag: f64) -> Self {
        Self { time, lon, lat, depth, mag }
    }
}

/// Catálogo sísmico: colección de eventos.
#[derive(Debug, Clone, Default)]
pub struct Catalog {
    pub events: Vec<Event>,
}

impl Catalog {
    pub fn new(events: Vec<Event>) -> Self {
        Self { events }
    }
    pub fn len(&self) -> usize {
        self.events.len()
    }
    pub fn is_empty(&self) -> bool {
        self.events.is_empty()
    }
    /// Subconjunto con magnitud >= mc.
    pub fn above(&self, mc: f64) -> Catalog {
        Catalog::new(self.events.iter().copied().filter(|e| e.mag >= mc).collect())
    }
    /// Vector de magnitudes.
    pub fn magnitudes(&self) -> Vec<f64> {
        self.events.iter().map(|e| e.mag).collect()
    }
}
