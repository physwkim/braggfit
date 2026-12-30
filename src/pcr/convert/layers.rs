//! A phase that is a single layer: `LAYER_A`, `LAYER_B` and `LAYER_C`.

use super::links::{Links, Unit};
use super::{Log, Setting};
use crate::pcr::model::{Param, Phase};

pub struct Layer {
    axis: usize,
    /// Spacings of the layers to the cell.
    count: u32,
    /// Steps between the points of a rod to the FWHM of each; none where all points are kept.
    broadening: Option<u32>,
    line: usize,
}

pub fn is_layer(command: &str) -> bool {
    axis(command).is_some()
}

fn axis(command: &str) -> Option<usize> {
    let word = command.split_whitespace().next()?.to_uppercase();
    ["LAYER_A", "LAYER_B", "LAYER_C"]
        .iter()
        .position(|own| *own == word)
}

/// The layer that `phase` is, if the engine can have it so.
pub fn layer(setting: &Setting, phase: &Phase, log: &mut Log) -> Option<Layer> {
    let mut own = phase.commands.iter().rev().filter(|c| is_layer(&c.item));
    let command = own.next()?;
    for other in own {
        let reason = format!("{:?}: the program takes the last of them", other.item);
        log.note(other.line, "command", reason);
    }
    let (line, given) = (command.line, command.item.as_str());
    let mut refuse = |why: &str| {
        let reason = format!(
            "{given:?}, {why}; a pattern of the three-dimensional crystal cannot be compared \
             with FullProf's"
        );
        log.drop(line, "command", reason);
        None
    };
    let axis = axis(given)?;
    let count = given.split_whitespace().nth(1).and_then(|n| n.parse().ok());
    let Some(count) = count.filter(|n| *n > 0) else {
        return refuse("without the number of spacings in the cell");
    };
    if !matches!(phase.control.item.jbt, 0 | 1 | -1 | 10 | -10) || phase.superspace.is_some() {
        return refuse("with bodies, a superspace or intensities of its own");
    }
    let is_on = |k: &Param| k.item.value.get() == 0.0 && k.item.code.get() == 0.0;
    if !phase.waves.iter().all(|k| is_on(&k[axis])) {
        return refuse("with a wave from layer to layer, which layers at random do not have");
    }
    let is_half = |k: &Param| (2.0 * k.item.value.get()).fract() == 0.0;
    let mut waves = phase.waves.iter().flatten();
    let pattern = setting.pattern;
    if let Some(k) = waves.find(|k| !is_half(k)).filter(|_| !pattern.is_list) {
        let reason = "the satellites of 0 0 l are points of rods; the program leaves out those \
                      between the orders of the spacing";
        log.note(k.line, "propagation vector", reason);
    }
    let broadening = if pattern.is_list {
        let reason = format!(
            "{given:?}: in a list the program only takes the coordinates in Å and leaves no \
             reflection out"
        );
        log.note(line, "command", reason);
        None
    } else if pattern.flight.is_some() {
        Some(1)
    } else {
        Some(2)
    };
    Some(Layer {
        axis,
        count,
        broadening,
        line,
    })
}

impl Layer {
    pub fn toml(&self) -> String {
        let axis = ["a", "b", "c"][self.axis];
        let count = self.count;
        self.broadening.map_or_else(String::new, |broadening| {
            format!(
                "turbostratic = {{ stacking = \"{axis}\", layers = {count}, broadening = \
                 {broadening} }}\n"
            )
        })
    }

    /// Coordinates across the layer are lengths in Å.
    pub fn units(&self, edges: &[f64; 6]) -> [Unit; 3] {
        std::array::from_fn(|i| match i == self.axis {
            true => Unit::scale(1.0 / edges[i]),
            false => Unit::scale(1.0),
        })
    }

    pub fn check(&self, edges: &[Param], links: &Links, log: &mut Log) {
        if links.can_move(edges[self.axis]) {
            let reason = "the layer grows with the refined edge across it, where the program \
                          keeps its coordinates in Å";
            log.note(self.line, "command", reason);
        }
        if self.broadening.is_none() {
            return;
        }
        let is_square = |i: usize| edges[3 + i].item.value.get() == 90.0;
        if (0..3).any(|i| i != self.axis && !is_square(i)) {
            let reason = "a rod is widened by the steps between its points; the program takes \
                          them as if the edge across the layer were square to the others";
            log.note(self.line, "command", reason);
        }
    }
}
