//! What is known of a cell before it is looked for.

use serde::{Deserialize, Serialize};

use crate::index::form::System;
use crate::index::merit::Cell;
use crate::index::{IndexError, refuse};

/// Å³ g/cm³ of one g/mol.
const MOLAR: f64 = 1.660_539_07;

/// Only cells within these are told.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Limits {
    /// The smallest volume in Å³.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub volume: Option<f64>,
    /// The longest a, b and c in Å, of the setting that is told.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub longest: Option<[f64; 3]>,
    /// The least and the greatest β of a monoclinic cell, in degrees.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub beta: Option<[f64; 2]>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub content: Option<Content>,
}

/// The cell holds a whole number of these.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Content {
    /// Of a formula unit or molecule with its solvent, in g/mol.
    pub weight: f64,
    /// In g/cm³.
    pub density: f64,
    /// By how much the density may be off, in g/cm³; a tenth of it if left out.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub within: Option<f64>,
}

impl Content {
    /// Whether some volume from `from` to `to` has the density.
    fn between(&self, [from, to]: [f64; 2]) -> bool {
        let within = self.within.unwrap_or(0.1 * self.density);
        let one = MOLAR * self.weight;
        let most = (to * (self.density + within) / one + 1.0e-9).floor();
        most >= 1.0 && most * one >= from * (self.density - within) * (1.0 - 1.0e-9)
    }
}

impl Limits {
    pub(crate) fn check(&self, largest: Option<f64>) -> Result<(), IndexError> {
        let above = |v: f64| v > 0.0 && v.is_finite();
        if self.volume.is_some_and(|v| !above(v)) {
            return refuse("the smallest volume is a number above zero");
        }
        if let (Some(least), Some(most)) = (self.volume, largest)
            && least >= most
        {
            return refuse("the smallest volume is below the largest");
        }
        if self.longest.is_some_and(|all| !all.into_iter().all(above)) {
            return refuse("the longest edges are three numbers above zero");
        }
        if let Some([from, to]) = self.beta
            && !(from >= 90.0 && from <= to && to < 180.0)
        {
            return refuse("β is limited from 90° or more to less than 180°");
        }
        if let Some(own) = self.content {
            if !above(own.weight) || !above(own.density) {
                return refuse("a molecular weight and a density are numbers above zero");
            }
            if own.within.is_some_and(|w| !(w >= 0.0 && w < own.density)) {
                return refuse("the density is off by less than itself");
            }
        }
        Ok(())
    }

    /// No vector of the reciprocal lattice is shorter than one over the longest edge.
    pub(crate) fn least_q(&self) -> f64 {
        self.longest
            .map_or(0.0, |all| all.into_iter().fold(0.0, f64::max).powi(-2))
    }

    /// Whether a volume from `from` to `to` is in question.
    pub(crate) fn volumes(&self, [from, to]: [f64; 2]) -> bool {
        self.volume.is_none_or(|least| to >= least)
            && self.content.is_none_or(|own| own.between([from, to]))
    }

    pub(crate) fn depend_on_setting(&self) -> bool {
        self.longest.is_some() || self.beta.is_some()
    }

    pub(crate) fn admit(&self, cell: &Cell) -> bool {
        let [a, b, c, _, beta, _] = cell.cell;
        self.volumes([cell.volume; 2])
            && self
                .longest
                .is_none_or(|most| a <= most[0] && b <= most[1] && c <= most[2])
            && (self.beta)
                .filter(|_| cell.system == System::Monoclinic)
                .is_none_or(|[from, to]| (from..=to).contains(&beta))
    }
}
