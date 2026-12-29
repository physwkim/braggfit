//! The list of the steps in which a refinement is built up.

use braggfit_engine::State;
use braggfit_project::groups::Group;

use crate::table::Row;

/// Those with a number, in the order of the numbers.
pub const NUMBERED: [Group; 7] = [
    Group::Data,
    Group::Phases,
    Group::Scale,
    Group::Zero,
    Group::Cell,
    Group::Widths,
    Group::Atoms,
];

/// The word in the list, and the one above the parameters.
pub const fn words(step: Group) -> (&'static str, &'static str) {
    match step {
        Group::Data => ("1 Data", "Data"),
        Group::Phases => ("2 Phases", "Phases of the model"),
        Group::Scale => ("3 Scale, bkg", "Scale and background"),
        Group::Zero => ("4 Zero", "Zero and shifts"),
        Group::Cell => ("5 Cell", "Cell"),
        Group::Widths => ("6 Widths", "Widths and shape"),
        Group::Atoms => ("7 Atoms", "Atoms"),
        Group::More => ("More", "More parameters"),
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Check {
    Fixed,
    Some,
    All,
}

/// What a click on the check of a step does, with the positions of the rows.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Turn {
    Refine(Vec<usize>),
    Fix(Vec<usize>),
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Step {
    /// Positions of the rows.
    pub rows: Vec<usize>,
    pub refined: usize,
    pub tied: usize,
    /// Positions of the fixed rows that the check does not free.
    pub left: Vec<usize>,
    /// None if there is nothing that a click could free or fix.
    pub check: Option<(Check, Turn)>,
}

impl Step {
    pub fn of(all: &[Row], group: Group) -> Self {
        let found = all.iter().enumerate().filter(|(_, row)| row.group == group);
        let rows: Vec<usize> = found.map(|(index, _)| index).collect();
        let those = |wanted: &dyn Fn(&Row) -> bool| -> Vec<usize> {
            let found = rows.iter().copied().filter(|index| wanted(&all[*index]));
            found.collect()
        };
        let free = those(&|row| matches!(row.state, State::Free { .. }));
        let tied = those(&|row| matches!(row.state, State::Tied(_))).len();
        let waiting = those(&|row| row.usual && row.state == State::Fixed);
        let left = those(&|row| !row.usual && row.state == State::Fixed);
        let refined = free.len();
        let check = match refined {
            0 => Check::Fixed,
            _ if refined + tied == rows.len() => Check::All,
            _ => Check::Some,
        };
        let turn = match (waiting.is_empty(), refined) {
            (false, _) => Some(Turn::Refine(waiting)),
            (true, 0) => None,
            (true, _) => Some(Turn::Fix(free)),
        };
        Self {
            rows,
            refined,
            tied,
            left,
            check: turn.map(|turn| (check, turn)),
        }
    }

    pub fn count(&self) -> String {
        let tied = match self.tied {
            0 => String::new(),
            tied => format!(", {tied} tied"),
        };
        format!("{} of {} refined{tied}", self.refined, self.rows.len())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const FREE: State = State::Free {
        min: None,
        max: None,
    };

    fn row(name: &str, group: Group, usual: bool, state: State) -> Row {
        Row {
            name: name.into(),
            group,
            usual,
            value: 1.0,
            state,
            esd: None,
            at_bound: false,
            held_by: Vec::new(),
            correlated: Vec::new(),
            by_ai: false,
        }
    }

    fn atoms(states: [State; 3]) -> Step {
        let [x, uiso, occ] = states;
        let rows = [
            row("g/a", Group::Cell, true, FREE),
            row("g/A/x", Group::Atoms, true, x),
            row("g/A/uiso", Group::Atoms, true, uiso),
            row("g/A/occ", Group::Atoms, false, occ),
        ];
        Step::of(&rows, Group::Atoms)
    }

    #[test]
    fn a_click_frees_what_is_usual_and_fixes_once_all_of_it_is_free() {
        use State::Fixed;
        let tied = || State::Tied(braggfit_engine::Formula::parse("{g/a}").unwrap());
        for (states, check, turn) in [
            (
                [Fixed, Fixed, Fixed],
                Check::Fixed,
                Turn::Refine(vec![1, 2]),
            ),
            ([FREE, Fixed, Fixed], Check::Some, Turn::Refine(vec![2])),
            ([FREE, FREE, Fixed], Check::Some, Turn::Fix(vec![1, 2])),
            ([FREE, FREE, FREE], Check::All, Turn::Fix(vec![1, 2, 3])),
            ([FREE, tied(), tied()], Check::All, Turn::Fix(vec![1])),
            ([tied(), Fixed, Fixed], Check::Fixed, Turn::Refine(vec![2])),
        ] {
            assert_eq!(
                atoms(states.clone()).check,
                Some((check, turn)),
                "{states:?}"
            );
        }
    }

    #[test]
    fn what_a_click_leaves_fixed_is_told() {
        use State::Fixed;
        assert_eq!(atoms([Fixed, Fixed, Fixed]).left, [3]);
        assert_eq!(atoms([FREE, FREE, Fixed]).left, [3]);
        assert!(atoms([Fixed, FREE, FREE]).left.is_empty());
    }

    #[test]
    fn a_step_without_anything_to_free_or_fix_has_no_check() {
        let tied = || State::Tied(braggfit_engine::Formula::parse("{g/a}").unwrap());
        assert_eq!(atoms([tied(), tied(), State::Fixed]).check, None);
        assert_eq!(Step::of(&[], Group::Zero).check, None);
    }
}
