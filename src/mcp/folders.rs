use std::collections::BTreeSet;
use std::fs::OpenOptions;
use std::path::{Path, PathBuf};
use std::sync::{Mutex, PoisonError};

/// The only places a server writes to.
#[derive(Debug)]
pub struct Folders {
    project: PathBuf,
    export: Option<PathBuf>,
    /// The files this server made, which alone it may write again: any other may be input data.
    /// The lock is held while a file is checked and written.
    own: Mutex<BTreeSet<PathBuf>>,
}

/// `path` with links and `..` resolved. Windows gives it as `\\?\C:\a`, which other programs, LaTeX
/// among them, do not take.
pub(crate) fn real(path: &Path) -> Result<PathBuf, String> {
    let told = |error| format!("{}: {error}", path.display());
    let real = path.canonicalize().map_err(told)?;
    let plain = real.to_str().and_then(|own| own.strip_prefix(r"\\?\"));
    let plain = plain.map(PathBuf::from);
    let same = plain.filter(|own| own.canonicalize().is_ok_and(|own| own == real));
    Ok(same.unwrap_or(real))
}

impl Folders {
    /// Both must exist.
    pub fn new(project: &Path, export: Option<&Path>) -> Result<Self, String> {
        let folder = |path: &Path| {
            let path = real(path)?;
            match path.is_dir() {
                true => Ok(path),
                false => Err(format!("{} is not a folder", path.display())),
            }
        };
        Ok(Self {
            project: folder(project)?,
            export: export.map(folder).transpose()?,
            own: Mutex::default(),
        })
    }

    #[must_use]
    pub fn project(&self) -> &Path {
        &self.project
    }

    /// Where a relative path to write starts from.
    #[must_use]
    pub fn output(&self) -> &Path {
        self.export.as_deref().unwrap_or(&self.project)
    }

    /// A path to read. A relative one is looked for in both folders, since data are in the one and
    /// what the server wrote is in the other.
    pub fn input(&self, path: &Path) -> Result<PathBuf, String> {
        if path.is_absolute() {
            return Ok(path.to_owned());
        }
        let Some(export) = &self.export else {
            return Ok(self.project.join(path));
        };
        let [here, there] = [&self.project, export].map(|folder| folder.join(path));
        let shown = path.display();
        match [&here, &there].map(|place| place.canonicalize().ok()) {
            [Some(a), Some(b)] if a != b => Err(format!(
                "{shown} is in both folders: give the whole path, {} or {}",
                here.display(),
                there.display()
            )),
            [Some(_), _] => Ok(here),
            [None, Some(_)] => Ok(there),
            [None, None] => Err(format!(
                "{shown} is neither in the project folder {} nor in the export folder {}",
                self.project.display(),
                export.display()
            )),
        }
    }

    /// [`Self::input`] of many files; the error names every one that has none.
    pub fn inputs(&self, paths: &[PathBuf]) -> Result<Vec<PathBuf>, String> {
        let (found, lost): (Vec<_>, Vec<_>) = (paths.iter())
            .map(|path| self.input(path))
            .partition(Result::is_ok);
        let lost: Vec<String> = lost.into_iter().filter_map(Result::err).collect();
        match lost.is_empty() {
            true => Ok(found.into_iter().filter_map(Result::ok).collect()),
            false => Err(lost.join("; ")),
        }
    }

    fn inside(&self, path: &Path) -> bool {
        path.starts_with(&self.project) || (self.export.iter()).any(|f| path.starts_with(f))
    }

    /// Where `path` leads once links and `..` are resolved, if that is inside the folders.
    fn resolve(&self, path: &Path) -> Result<PathBuf, String> {
        let asked = self.output().join(path);
        let refuse = |reason: &str| Err(format!("{}: {reason}", path.display()));
        let (Some(parent), Some(name)) = (asked.parent(), asked.file_name()) else {
            return refuse("not a file name");
        };
        let mut target = real(parent)?.join(name);
        // Also true of a link that leads nowhere, which `exists` denies.
        if target.symlink_metadata().is_ok() {
            target = real(&target)?;
            if target.is_dir() {
                return refuse("is a folder");
            }
        }
        if !self.inside(&target) {
            return refuse("is outside the project folder and the export folder");
        }
        Ok(target)
    }

    /// Lets `write` fill the file at `path`. An existing file is refused unless it is one of ours.
    pub fn write<T>(
        &self,
        path: &Path,
        write: impl FnOnce(&Path) -> Result<T, String>,
    ) -> Result<(PathBuf, T), String> {
        let (mut paths, value) = self.write_all(&[path], |paths| write(&paths[0]))?;
        Ok((paths.remove(0), value))
    }

    /// [`Self::write`] for files that are made together, all or none.
    pub fn write_all<T>(
        &self,
        paths: &[&Path],
        write: impl FnOnce(&[PathBuf]) -> Result<T, String>,
    ) -> Result<(Vec<PathBuf>, T), String> {
        let mut own = self.own.lock().unwrap_or_else(PoisonError::into_inner);
        let mut new = Vec::new();
        let mut targets = Vec::new();
        let mut claim = || {
            for path in paths {
                let target = self.resolve(path)?;
                if !(own.contains(&target) && target.exists()) {
                    create(&target)?;
                    new.push(target.clone());
                }
                targets.push(target);
            }
            Ok(())
        };
        match claim().and_then(|()| write(&targets)) {
            Ok(value) => {
                own.extend(targets.iter().cloned());
                Ok((targets, value))
            }
            Err(reason) => {
                for target in &new {
                    let _ = std::fs::remove_file(target);
                }
                Err(reason)
            }
        }
    }

    pub fn write_text(&self, path: &Path, text: &str) -> Result<PathBuf, String> {
        let write = |target: &Path| {
            std::fs::write(target, text).map_err(|error| format!("{}: {error}", target.display()))
        };
        self.write(path, write).map(|(path, ())| path)
    }

    /// Makes a folder of a new name, `name` or `name-2` and so on, in the project folder.
    pub fn make(&self, name: &str) -> Result<PathBuf, String> {
        for number in 1..=1000 {
            let path = self.project.join(match number {
                1 => name.to_owned(),
                _ => format!("{name}-{number}"),
            });
            match std::fs::create_dir(&path) {
                Ok(()) => return Ok(path),
                Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => {}
                Err(error) => return Err(format!("{}: {error}", path.display())),
            }
        }
        Err(format!("{name}: there are 1000 folders of this name"))
    }
}

fn create(target: &Path) -> Result<(), String> {
    let mut options = OpenOptions::new();
    let made = options.write(true).create_new(true).open(target);
    made.map(drop).map_err(|error| match error.kind() {
        std::io::ErrorKind::AlreadyExists => format!(
            "{}: exists and was not written by this server, so it is left alone; choose another \
             name",
            target.display()
        ),
        _ => format!("{}: {error}", target.display()),
    })
}

#[cfg(test)]
mod tests {
    #[cfg(unix)]
    use std::os::unix::fs::symlink;

    use super::*;

    /// A new folder with `project`, `export` and `outside` in it.
    fn place(name: &str) -> PathBuf {
        let root =
            std::env::temp_dir().join(format!("braggfit-folders-{}-{name}", std::process::id()));
        for folder in ["project", "export", "outside"] {
            std::fs::create_dir_all(root.join(folder)).unwrap();
        }
        root
    }

    fn folders(root: &Path) -> Folders {
        Folders::new(&root.join("project"), Some(&root.join("export"))).unwrap()
    }

    #[test]
    fn files_go_into_both_folders_and_nowhere_else() {
        let root = place("where");
        let folders = folders(&root);
        for inside in [
            Path::new("a.txt"),
            Path::new("../project/b.txt"),
            &root.join("project/c.txt"),
        ] {
            assert!(folders.write_text(inside, "x").is_ok(), "{inside:?}");
        }
        assert!(root.join("export/a.txt").exists());
        assert!(root.join("project/b.txt").exists());

        std::fs::write(root.join("outside/old"), "old").unwrap();
        let refused = |outside: &Path| {
            assert!(folders.write_text(outside, "x").is_err(), "{outside:?}");
        };
        for outside in [
            Path::new("../outside/x"),
            Path::new("../x"),
            &root.join("outside/x"),
            &root.join("project/../outside/x"),
            &root.join("export-2"),
            Path::new(".."),
            Path::new(""),
        ] {
            refused(outside);
        }
        #[cfg(unix)]
        {
            symlink(root.join("outside"), root.join("project/link")).unwrap();
            symlink(root.join("outside/new"), root.join("project/dangling")).unwrap();
            symlink(root.join("outside/old"), root.join("project/file")).unwrap();
            for link in ["link/x", "dangling", "file"] {
                refused(&root.join("project").join(link));
            }
        }
        let left: Vec<_> = std::fs::read_dir(root.join("outside")).unwrap().collect();
        assert_eq!(left.len(), 1);
        assert_eq!(std::fs::read(root.join("outside/old")).unwrap(), b"old");
        std::fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn a_name_to_read_is_looked_for_in_both_folders() {
        let root = place("read");
        let folders = folders(&root);
        let write = |name: &str| std::fs::write(root.join(name), "x").unwrap();
        let read = |name: &str| folders.input(Path::new(name));
        write("project/a");
        write("export/b");
        assert_eq!(read("a").unwrap(), folders.project.join("a"));
        assert_eq!(read("b").unwrap(), folders.output().join("b"));
        let whole = root.join("outside/c");
        assert_eq!(folders.input(&whole).unwrap(), whole);

        write("export/a");
        let both = read("a").unwrap_err().replace('\\', "/");
        assert!(both.contains("project/a") && both.contains("export/a"));
        assert!(!both.contains('?'), "{both}");
        std::fs::remove_file(root.join("export/a")).unwrap();
        #[cfg(unix)]
        symlink(root.join("project/a"), root.join("export/a")).unwrap();
        read("a").unwrap();
        for lost in [
            read("c").unwrap_err(),
            folders.inputs(&["a".into(), "c".into()]).unwrap_err(),
        ] {
            let lost = lost.replace('\\', "/");
            assert!(lost.starts_with("c is neither"), "{lost}");
            assert!(lost.contains("/project") && lost.contains("/export"));
        }
        let alone = Folders::new(&root.join("project"), None).unwrap();
        assert_eq!(
            alone.input(Path::new("c")).unwrap(),
            alone.project.join("c")
        );
        std::fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn only_files_of_the_server_are_written_again() {
        let root = place("again");
        let folders = folders(&root);
        std::fs::write(root.join("project/data.xye"), "data").unwrap();
        let data = root.join("project/data.xye");
        assert!(folders.write_text(&data, "x").is_err());
        assert_eq!(std::fs::read(&data).unwrap(), b"data");

        let own = Path::new("own.txt");
        folders.write_text(own, "1").unwrap();
        folders.write_text(own, "2").unwrap();
        assert_eq!(std::fs::read(root.join("export/own.txt")).unwrap(), b"2");

        let failed = folders.write(Path::new("no.txt"), |_| Err::<(), _>("no".into()));
        assert!(failed.is_err() && !root.join("export/no.txt").exists());
        std::fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn a_new_folder_never_takes_the_place_of_one() {
        let root = place("make");
        let folders = folders(&root);
        let (a, b) = (folders.make("x").unwrap(), folders.make("x").unwrap());
        assert_ne!(a, b);
        std::fs::remove_dir_all(root).unwrap();
    }
}
