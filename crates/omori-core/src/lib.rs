//! # omori-core
//!
//! Estadística de catálogos sísmicos y modelado de réplicas (ETAS).
//! `core` sin I/O: solo algoritmos deterministas sobre estructuras en memoria.
//!
//! Módulos:
//! - [`catalog`]: estructuras `Event` / `Catalog`.
//! - [`gr`]: distribución frecuencia-magnitud de Gutenberg-Richter.
//! - [`completeness`]: magnitud de completitud (Mc).
//! - [`omori`]: ley modificada de Omori-Utsu.
//! - [`decluster`]: separación fondo/réplicas (Gardner-Knopoff).
//! - [`etas`]: modelo epidémico de réplicas (Ogata 1988).

pub mod catalog;
pub mod completeness;
pub mod decluster;
pub mod etas;
pub mod gr;
pub mod omori;

pub use catalog::{Catalog, Event};
