//! Input of STRUPLO (R. X. Fischer, J. Appl. Cryst. 18 (1985) 258) by the description that
//! A. Le Bail gives of it for STRUVIR (cristal.org/vrml/struvir/tutorial/instructions.html). It
//! defines no occupancies and no moments, and polyhedra but no bonds.

use std::fmt::Write as _;

use super::Scene;

/// Most columns of a line.
const COLUMNS: usize = 80;
/// Å
const RADIUS: f64 = 0.3;
/// Pens of PostScript, but black for the outlines and yellow, which is hard to see.
const PENS: [u8; 6] = [5, 3, 4, 8, 6, 2];

/// Entries after an instruction, on as many lines as they need.
fn listed(text: &mut String, head: &str, entries: &[String]) {
    let mut line = head.to_owned();
    for entry in entries {
        if line.len() + 1 + entry.len() > COLUMNS {
            *text += &line;
            text.push('\n');
            head.clone_into(&mut line);
        }
        line.push(' ');
        line += entry;
    }
    *text += &line;
    text.push('\n');
}

impl Scene<'_> {
    pub(super) fn struplo(&self) -> String {
        let title: String = self.phase.name.to_uppercase().chars().take(40).collect();
        let mut text = format!("TITL {title}\nCELL");
        for number in self.cell() {
            let _ = write!(text, " {number:.5}");
        }
        text += "\nSPGR P 1\nFORM 4\nVIEW 0 1 0\nXYZR -0.01 1.01 -0.01 1.01 -0.01 1.01\n";
        let reach = self.bonds.iter().map(|own| own.longest).fold(0.0, f64::max);
        if self.centres.is_empty() {
            text += "PARA 1 0 1 1 0 0 1 0.1\n";
        } else {
            // Every length up to the longest: half of it with the same tolerance.
            let half = 0.5 * reach;
            let _ = writeln!(text, "TETR 109.47 20 {half:.4} {half:.4}");
            let _ = writeln!(text, "OCTA 90 20 {half:.4} {half:.4}");
            let _ = writeln!(text, "PARA 1 0 1 1 1 1 1 {reach:.4}");
        }
        let elements: Vec<String> = (self.elements().iter())
            .map(|own| own.to_uppercase())
            .collect();
        listed(&mut text, &format!("CIRC {RADIUS}"), &elements);
        let pens = elements.iter().zip(PENS.iter().cycle());
        let pens: Vec<String> = pens.map(|(own, pen)| format!("{own} {pen}")).collect();
        listed(&mut text, "COLO", &pens);
        text += "END\n";
        let mut counts = vec![0; elements.len()];
        for own in self.drawn() {
            let element = own.atom.element.to_uppercase();
            let place = elements.iter().position(|one| *one == element);
            let count = &mut counts[place.expect("an element of the scene")];
            // Two columns for the number, which is a label alone.
            *count = *count % 99 + 1;
            let [x, y, z] = own.position;
            let _ = writeln!(text, "{element:<2}{count:>2} {x:.6} {y:.6} {z:.6}");
        }
        text
    }
}
