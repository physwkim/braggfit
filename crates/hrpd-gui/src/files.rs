//! Asking the person for files.

use std::path::{Path, PathBuf};

use rfd::AsyncFileDialog;

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Question {
    pub title: &'static str,
    /// Name of a kind of files and their extensions.
    pub kinds: Vec<(&'static str, &'static [&'static str])>,
    pub folder: PathBuf,
    /// Name that is offered for a new file.
    pub new: Option<String>,
    pub many: bool,
}

/// Waits for the answer, which is empty when the person thought better of it.
pub type Pending = Box<dyn FnOnce() -> Vec<PathBuf> + Send>;

/// Called on the thread of the window; what it returns, on another one.
pub type Chooser = Box<dyn Fn(Question) -> Pending>;

pub fn dialog() -> Chooser {
    Box::new(|question| {
        let mut dialog = AsyncFileDialog::new()
            .set_title(question.title)
            .set_directory(absolute(&question.folder));
        for (name, extensions) in &question.kinds {
            dialog = dialog.add_filter(*name, extensions);
        }
        if let Some(name) = question.new {
            let chosen = dialog.set_file_name(name).save_file();
            Box::new(move || paths(pollster::block_on(chosen)))
        } else if question.many {
            let chosen = dialog.pick_files();
            Box::new(move || paths(pollster::block_on(chosen).into_iter().flatten()))
        } else {
            let chosen = dialog.pick_file();
            Box::new(move || paths(pollster::block_on(chosen)))
        }
    })
}

fn absolute(folder: &Path) -> PathBuf {
    std::path::absolute(folder).unwrap_or_else(|_| folder.to_owned())
}

fn paths(chosen: impl IntoIterator<Item = rfd::FileHandle>) -> Vec<PathBuf> {
    let chosen = chosen.into_iter();
    chosen.map(|file| file.path().to_owned()).collect()
}

/// Where a project goes without asking: the file it came from, unless that is an input file.
pub fn project_file(opened: Option<&Path>) -> Option<PathBuf> {
    let json = |path: &&Path| path.extension().is_some_and(|kind| kind == "json");
    opened.filter(json).map(Path::to_owned)
}

/// Offered for something made from `opened`.
pub fn new_name(opened: Option<&Path>, rest: &str) -> String {
    let stem = opened.and_then(Path::file_stem);
    let stem = stem.map_or("project".into(), |stem| stem.to_string_lossy());
    format!("{stem}{rest}")
}

/// A project is recognised by its extension. Nobody was asked about a file with the longer name.
pub fn as_json(chosen: PathBuf) -> Result<PathBuf, String> {
    if chosen.extension().is_some_and(|kind| kind == "json") {
        return Ok(chosen);
    }
    let mut name = chosen.into_os_string();
    name.push(".json");
    let path = PathBuf::from(name);
    match path.exists() {
        true => Err(format!("{} is there already", path.display())),
        false => Ok(path),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_input_file_is_not_written_over() {
        assert_eq!(project_file(Some(Path::new("a/lab6.toml"))), None);
        let project = Path::new("a/lab6.json");
        assert_eq!(project_file(Some(project)), Some(project.into()));
        assert_eq!(
            new_name(Some(Path::new("a/lab6.toml")), ".json"),
            "lab6.json"
        );
        assert_eq!(as_json("a/b.c".into()), Ok("a/b.c.json".into()));
    }
}
