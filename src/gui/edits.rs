//! Text that is being typed and text that was not accepted. Neither is a value of the project.

use std::collections::BTreeMap;

use crate::gui::session::SnapshotId;

/// What was typed into one field.
#[derive(Clone, Debug, PartialEq)]
pub struct Edit {
    pub key: String,
    pub text: String,
    /// The snapshot that was shown when the typing began.
    pub base: SnapshotId,
    /// Whether anything was typed.
    pub changed: bool,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Refused {
    pub text: String,
    pub reason: String,
}

#[derive(Debug, Default)]
pub struct Edits {
    current: Option<Edit>,
    /// What the field before `current` held; its own turn to be drawn may come later.
    left: Option<Edit>,
    refused: BTreeMap<String, Refused>,
    sent: BTreeMap<String, String>,
}

impl Edits {
    pub fn begin(&mut self, key: &str, text: String, base: SnapshotId) {
        self.left = self.current.take().filter(|edit| edit.changed);
        self.current = Some(Edit {
            key: key.to_owned(),
            text,
            base,
            changed: false,
        });
    }

    pub fn current(&self, key: &str) -> Option<&Edit> {
        self.current.as_ref().filter(|edit| edit.key == key)
    }

    pub fn typed(&mut self, text: String) {
        if let Some(edit) = &mut self.current {
            edit.text = text;
            edit.changed = true;
        }
    }

    /// The text of a field that is left, if anything was typed.
    pub fn finish(&mut self, key: &str) -> Option<Edit> {
        let own = |edit: &mut Edit| edit.key == key;
        let done = self.current.take_if(own).or_else(|| self.left.take_if(own));
        done.filter(|edit| edit.changed)
    }

    /// Ends the typing in a field that is not drawn any more.
    pub fn leave(&mut self) {
        self.left = self.current.take().filter(|edit| edit.changed);
    }

    pub fn typing(&self) -> Option<&str> {
        self.current.as_ref().map(|edit| edit.key.as_str())
    }

    /// At the end of a frame. What was typed in a field that is out of sight is kept for it.
    pub fn settle(&mut self) {
        if let Some(left) = self.left.take() {
            self.refuse(left, "not entered yet: press Enter in this field".into());
        }
    }

    /// Ends the typing and forgets what was refused before.
    pub fn cancel(&mut self, key: &str) {
        self.current.take_if(|edit| edit.key == key);
        self.refused.remove(key);
    }

    /// The project has not answered yet.
    pub fn sent(&mut self, edit: &Edit) {
        self.refused.remove(&edit.key);
        self.sent.insert(edit.key.clone(), edit.text.clone());
    }

    pub fn refuse(&mut self, edit: Edit, reason: String) {
        self.sent.remove(&edit.key);
        let refused = Refused {
            text: edit.text,
            reason,
        };
        self.refused.insert(edit.key, refused);
    }

    pub fn accept(&mut self, key: &str) {
        self.sent.remove(key);
        self.refused.remove(key);
    }

    pub fn refused(&self, key: &str) -> Option<&Refused> {
        self.refused.get(key)
    }

    /// What a field shows in place of the value of the project.
    pub fn text(&self, key: &str) -> Option<&str> {
        let refused = || self.refused.get(key).map(|refused| refused.text.as_str());
        let sent = || self.sent.get(key).map(String::as_str);
        let current = self.current(key).map(|edit| edit.text.as_str());
        current.or_else(refused).or_else(sent)
    }

    /// Of another project, nothing stays.
    pub fn clear(&mut self) {
        *self = Self::default();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn first() -> SnapshotId {
        let project = crate::gui::session::empty().unwrap();
        SnapshotId::of(&project.snapshot())
    }

    #[test]
    fn a_refused_text_stays_until_it_is_accepted_or_dropped() {
        let mut edits = Edits::default();
        let base = first();
        edits.begin("a", "1".into(), base);
        edits.typed("x".into());
        let edit = edits.finish("a").unwrap();
        assert_eq!((edit.text.as_str(), edit.base), ("x", base));
        edits.sent(&edit);
        assert_eq!(edits.text("a"), Some("x"));
        edits.refuse(edit, "no".into());
        assert_eq!(edits.refused("a").unwrap().text, "x");
        edits.begin("a", "x".into(), first());
        edits.cancel("a");
        assert_eq!(edits.text("a"), None);
    }

    #[test]
    fn a_field_can_be_left_for_one_that_is_drawn_before_it() {
        let mut edits = Edits::default();
        edits.begin("b", "1".into(), first());
        edits.typed("3".into());
        edits.begin("a", "2".into(), first());
        assert_eq!(edits.finish("b").unwrap().text, "3");
        edits.settle();
        assert!(edits.current("a").is_some());
        assert_eq!(edits.refused("b"), None);
    }

    #[test]
    fn a_text_out_of_sight_is_not_lost() {
        let mut edits = Edits::default();
        edits.begin("a", "1".into(), first());
        edits.typed("3".into());
        edits.begin("b", "2".into(), first());
        edits.settle();
        assert_eq!(edits.refused("a").unwrap().text, "3");
    }

    #[test]
    fn a_field_that_was_only_looked_at_changes_nothing() {
        let mut edits = Edits::default();
        edits.begin("a", "1".into(), first());
        assert_eq!(edits.finish("a"), None);
        assert_eq!(edits.text("a"), None);
    }
}
