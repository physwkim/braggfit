//! A phase that is a single layer: `LAYER_A`, `LAYER_B` and `LAYER_C`.

use phasesmith_crystallography::{SpaceGroup, SymmetryOperation};

use super::links::{Links, Unit};
use super::{Log, Setting, is_magnetic};
use crate::model::{Param, Phase};

pub struct Layer {
    axis: usize,
    /// Spacings of the layers to the cell.
    count: u32,
    /// Steps between the points of a rod to the FWHM of each.
    broadening: u32,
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
pub fn layer(setting: &Setting, phase: &Phase, group: &SpaceGroup, log: &mut Log) -> Option<Layer> {
    let mut own = phase.commands.iter().filter(|c| is_layer(&c.item));
    let command = own.next()?;
    let mut refuse = |line, given: &str, why: &str| {
        let reason = format!(
            "{given:?}, {why}; a pattern of the three-dimensional crystal cannot be compared \
             with FullProf's"
        );
        log.drop(line, "command", reason);
        None
    };
    if let Some(second) = own.next() {
        return refuse(second.line, &second.item, "a second axis of layers");
    }
    let (line, given) = (command.line, command.item.as_str());
    let axis = axis(given)?;
    let count = given.split_whitespace().nth(1).and_then(|n| n.parse().ok());
    let Some(count) = count.filter(|n| *n > 0) else {
        return refuse(line, given, "without the number of spacings in the cell");
    };
    let pattern = setting.pattern;
    if pattern.energy.is_some() || pattern.list.is_some() {
        return refuse(line, given, "over energies or with a list of reflections");
    }
    if is_magnetic(phase) || phase.control.item.jbt != 0 {
        return refuse(
            line,
            given,
            "with moments, bodies or intensities of its own",
        );
    }
    let moves = |operation: &SymmetryOperation| {
        operation.translation()[axis].as_f64().rem_euclid(1.0) != 0.0
    };
    if group.operations().iter().any(moves) {
        let why = "with symmetry that moves the layer along its normal";
        return refuse(line, given, why);
    }
    Some(Layer {
        axis,
        count,
        broadening: if pattern.flight.is_some() { 1 } else { 2 },
        line,
    })
}

impl Layer {
    pub fn toml(&self) -> String {
        format!(
            "turbostratic = {{ stacking = \"{}\", layers = {}, broadening = {} }}\n",
            ["a", "b", "c"][self.axis],
            self.count,
            self.broadening
        )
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
        let is_square = |i: usize| edges[3 + i].item.value.get() == 90.0;
        if (0..3).any(|i| i != self.axis && !is_square(i)) {
            let reason = "a rod is widened by the steps between its points; the program takes \
                          them as if the edge across the layer were square to the others";
            log.note(self.line, "command", reason);
        }
    }
}
