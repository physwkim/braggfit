//! Runs the examples of README.md and of every page in docs/reference as they stand there: input
//! blocks, pieces of input, commands and calls of an AI client. One that is new or changed has to be
//! entered here, else the test fails.

#![cfg(unix)]

#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

#[path = "readme/commands.rs"]
mod commands;
#[path = "readme/inputs.rs"]
mod inputs;
#[path = "readme/tools.rs"]
mod tools;

#[path = "mcp/client.rs"]
mod client;

const BRAGGFIT: &str = env!("CARGO_BIN_EXE_braggfit");

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

struct Readme {
    /// Language and text of each fenced block.
    blocks: Vec<(String, String)>,
    /// What stands between backticks in the prose, each once.
    spans: BTreeSet<String>,
    /// The spans of each sentence that tells what an AI client has.
    of_clients: Vec<Vec<String>>,
}

/// README.md first, then the pages of the reference by name.
fn readme() -> Readme {
    let pages = std::fs::read_dir(root().join("docs/reference")).unwrap();
    let mut pages: Vec<PathBuf> = pages.map(|page| page.unwrap().path()).collect();
    pages.retain(|page| page.extension().is_some_and(|ending| ending == "md"));
    pages.sort();
    assert!(!pages.is_empty());
    let mut all = Readme {
        blocks: Vec::new(),
        spans: BTreeSet::new(),
        of_clients: Vec::new(),
    };
    for path in std::iter::once(root().join("README.md")).chain(pages) {
        read_page(&path, &mut all);
    }
    all
}

fn read_page(path: &Path, all: &mut Readme) {
    let text = std::fs::read_to_string(path).unwrap();
    let (mut paragraphs, mut open) = (vec![String::new()], false);
    for line in text.lines() {
        if let Some(language) = line.trim_start().strip_prefix("```") {
            open = !open;
            if open {
                all.blocks.push((language.to_owned(), String::new()));
            }
        } else if open {
            let (_, block) = all.blocks.last_mut().unwrap();
            *block += line;
            block.push('\n');
        } else if line.trim().is_empty() {
            paragraphs.push(String::new());
        } else {
            let prose = paragraphs.last_mut().unwrap();
            *prose += line;
            prose.push(' ');
        }
    }
    let name = path.display();
    assert!(!open, "{name} ends within a block");
    let spans_of = |text: &str| -> Vec<String> {
        (text.split('`').skip(1).step_by(2))
            .map(|span| span.split_whitespace().collect::<Vec<_>>().join(" "))
            .collect()
    };
    for prose in &paragraphs {
        let ticks = prose.matches('`').count();
        assert!(
            ticks % 2 == 0,
            "{name}: a backtick is not closed in {prose}"
        );
        all.spans.extend(spans_of(prose));
        let sentences = prose.split(". ");
        let of_clients = sentences
            .filter(|text| text.contains("MCP") || text.contains("AI client"))
            .map(spans_of);
        all.of_clients.extend(of_clients);
    }
}

/// The entries of a table of this test and the examples of the pages have to be the same ones.
fn same_examples<'a>(
    shown: impl IntoIterator<Item = &'a str>,
    entered: impl IntoIterator<Item = &'a str>,
) {
    let [shown, entered]: [BTreeSet<&str>; 2] =
        [shown.into_iter().collect(), entered.into_iter().collect()];
    let new: Vec<_> = shown.difference(&entered).collect();
    let gone: Vec<_> = entered.difference(&shown).collect();
    assert!(
        new.is_empty() && gone.is_empty(),
        "on a page and not entered in this test: {new:#?}\nentered and on no page: {gone:#?}"
    );
}

/// A new folder with structures and lists that the examples name. All of them are made up.
fn folder(name: &str) -> PathBuf {
    let folder = scratch::folder().join("readme").join(name);
    let _ = std::fs::remove_dir_all(&folder);
    std::fs::create_dir_all(&folder).unwrap();
    folder
}

fn cif(cell: [f64; 6], group: &str, atoms: &str) -> String {
    let [a, b, c, alpha, beta, gamma] = cell;
    format!(
        "data_made_up\n_cell_length_a {a}\n_cell_length_b {b}\n_cell_length_c {c}\n\
         _cell_angle_alpha {alpha}\n_cell_angle_beta {beta}\n_cell_angle_gamma {gamma}\n\
         _symmetry_space_group_name_H-M '{group}'\nloop_\n_atom_site_label\n\
         _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
         _atom_site_occupancy\n_atom_site_U_iso_or_equiv\n{atoms}"
    )
}

fn shell(folder: &Path, line: &str) -> Output {
    let programs = Path::new(BRAGGFIT).parent().unwrap().display();
    let path = std::env::var("PATH").unwrap();
    Command::new("sh")
        .args(["-c", line])
        .env("PATH", format!("{programs}:{path}"))
        .env("braggfit", BRAGGFIT)
        .current_dir(folder)
        .output()
        .unwrap()
}

/// What went wrong, in one text. A search whose best solution only one run found has done its work.
fn failure(done: &Output) -> Option<String> {
    let [out, error] = [&done.stdout, &done.stderr].map(|b| String::from_utf8_lossy(b));
    let done_well = done.status.success() || out.contains("NOT REPEATED");
    (!done_well).then(|| format!("{}\n{out}{error}", done.status))
}
