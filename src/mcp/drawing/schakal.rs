//! Data sets of SCHAKAL by its author's tutorial (E. Keller, SCHAKAL 99,
//! ekkristufr.neocities.org/tutorial.pdf). It defines no occupancies and no moments.

use std::fmt::Write as _;

use super::{Bond, Scene};

impl Scene<'_> {
    pub(super) fn schakal(&self) -> String {
        // An underscore and an ampersand of a title change the height of its letters.
        let title = self.phase.name.replace(['_', '&'], " ");
        let mut text = format!("TITL {title}\nCELL");
        for number in self.cell() {
            let _ = write!(text, " {number:.6}");
        }
        text.push('\n');
        for (number, own) in self.drawn().iter().enumerate() {
            let [x, y, z] = own.position;
            let element = &own.atom.element;
            let _ = writeln!(text, "ATOM {element}{} {x:.6} {y:.6} {z:.6}", number + 1);
        }
        text += "SPGR P 1\n";
        for Bond { from, to, longest } in &self.bonds {
            let _ = writeln!(text, "DIST {from} {to} {longest:.5}");
        }
        text + "END\n"
    }
}
