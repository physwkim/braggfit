//! Rietveld and Le Bail refinement of X-ray and neutron powder diffraction patterns.
//!
//! [`project`] holds a refinement with its commands and history, [`engine`] calculates.

pub mod cli;
pub mod crystal;
pub mod engine;
#[cfg(feature = "gui")]
pub mod gui;
pub mod index;
pub mod io;
pub mod magnetic;
pub mod mcp;
pub mod pcr;
pub mod project;
pub mod search;
pub mod threads;
