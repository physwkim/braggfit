//! The archive of a refinement as a report to read and to print, in HTML or LaTeX.

use std::collections::BTreeMap;
use std::ffi::OsStr;
use std::fmt::Write as _;
use std::path::Path;

use base64::Engine as _;
use braggfit_project::Project;

use crate::archive::{self, Items, Made, blocks};
use crate::plot::{self, Plot, picture};

/// What the person adds to the refinement.
#[derive(Clone, Copy, Debug, Default)]
pub struct Further<'a> {
    /// A CIF, as for [`archive::archive`].
    pub items: Option<&'a Path>,
    /// Of the structure, for a report.
    pub picture: Option<&'a Path>,
}

/// The text of the archive for a file of this name: .html and .tex are a report, any other a CIF.
pub fn file(
    project: &Project,
    revision: Option<u64>,
    further: Further,
    path: &Path,
) -> Result<String, String> {
    let unread = |path: &Path, e| format!("{}: {e}", path.display());
    let items = (further.items)
        .map(|path| braggfit_io::text(path).map_err(|e| unread(path, e)))
        .transpose()?;
    let ending = path.extension().and_then(OsStr::to_str).unwrap_or_default();
    let kind = match ending.to_ascii_lowercase().as_str() {
        "html" | "htm" => Kind::Html,
        "tex" => Kind::Latex,
        _ if further.picture.is_some() => {
            return Err("a picture goes into a report, a file in .html or .tex".into());
        }
        _ => return archive::archive(project, revision, items.as_deref()),
    };
    let mut parts = Vec::new();
    if let Some(own) = further.picture {
        let bytes = std::fs::read(own).map_err(|e| unread(own, e))?;
        parts.push(Part::Figure(kind.figure(own, bytes, path)?));
    }
    let made = archive::made(project, revision, items.as_deref())?;
    let mut title = Vec::new();
    let mut authors = Vec::new();
    for own in &made {
        let mut found = blocks(&own.text)?;
        let (_, items) = found.pop().ok_or("a block without a name")?;
        for items in &items {
            if items.names[0].eq_ignore_ascii_case("_publ_section_title") && title.is_empty() {
                title = rich(items.values[0].1);
            }
            if items.names[0].starts_with("_publ_author_") {
                let own = items.values.chunks(items.names.len()).map(|line| {
                    let line: Vec<&str> = line.iter().map(|word| word.1).collect();
                    rich(&line.join(", "))
                });
                authors.extend(own);
            }
        }
        parts.push(Part::Heading(plain(&own.names[0])));
        block(&mut parts, own, &items);
        if let Some(pattern) = &own.pattern {
            let asked = Plot {
                pattern: Some(pattern.clone()),
                revision,
                ..Plot::default()
            };
            let format = match kind {
                Kind::Html => plot::Format::Svg,
                Kind::Latex => plot::Format::Tikz,
            };
            match picture(project, &asked, format) {
                Ok(drawn) => parts.push(match kind {
                    Kind::Html => Part::Figure(embedded("image/svg+xml", &drawn.file)),
                    Kind::Latex => Part::Drawn(String::from_utf8_lossy(&drawn.file).into_owned()),
                }),
                Err(why) => parts.push(Part::Text(plain(&format!("No picture of the fit: {why}")))),
            }
        }
    }
    if title.is_empty() {
        title = plain(&format!("Refinement of {}", made[0].names[0]));
    }
    Ok(match kind {
        Kind::Html => html(&title, &authors, &parts),
        Kind::Latex => latex(&title, &authors, &parts),
    })
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Kind {
    Html,
    Latex,
}

impl Kind {
    /// What a report at `report` has in the place of this picture.
    fn figure(self, own: &Path, bytes: Vec<u8>, report: &Path) -> Result<String, String> {
        let name = own.display();
        let is_svg = || String::from_utf8_lossy(&bytes).contains("<svg");
        let mime = match &bytes[..] {
            [0x89, b'P', b'N', b'G', ..] => "image/png",
            [0xff, 0xd8, 0xff, ..] => "image/jpeg",
            [b'%', b'P', b'D', b'F', ..] => "application/pdf",
            _ if is_svg() => "image/svg+xml",
            _ => return Err(format!("{name} is no picture in PNG, JPEG, SVG or PDF")),
        };
        match (self, mime) {
            (Self::Html, "application/pdf") => {
                Err(format!("{name}: HTML takes PNG, JPEG and SVG, not PDF"))
            }
            (Self::Html, _) => Ok(embedded(mime, &bytes)),
            (Self::Latex, "image/svg+xml") => {
                Err(format!("{name}: LaTeX takes PNG, JPEG and PDF, not SVG"))
            }
            (Self::Latex, _) => {
                let whole = |path: &Path| path.canonicalize().map_err(|e| format!("{name}: {e}"));
                let picture = whole(own)?;
                let folder = report.parent().filter(|folder| *folder != Path::new(""));
                let folder = whole(folder.unwrap_or(Path::new(".")))?;
                let picture = picture.strip_prefix(&folder).unwrap_or(&picture);
                let text = picture.display().to_string().replace('\\', "/");
                if text.contains(['%', '#', '{', '}', '~', '^', '$', '&', '"']) {
                    return Err(format!("LaTeX cannot take a picture of the name {text}"));
                }
                Ok(text)
            }
        }
    }
}

/// As a picture of its own, for the names inside one drawing must not meet those of the next.
fn embedded(mime: &str, bytes: &[u8]) -> String {
    let bytes = base64::engine::general_purpose::STANDARD.encode(bytes);
    format!("data:{mime};base64,{bytes}")
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Style {
    Plain,
    Italic,
    Low,
    High,
    /// With a bar above, as a rotoinversion.
    Barred,
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct Span {
    text: String,
    style: Style,
}

type Rich = Vec<Span>;

enum Part {
    Heading(Rich),
    Text(Rich),
    Pairs(&'static str, Vec<(Rich, Rich)>),
    Table {
        title: &'static str,
        heads: Vec<Rich>,
        lines: Vec<Vec<Rich>>,
    },
    Figure(String),
    /// In the language of the report.
    Drawn(String),
}

fn plain(text: &str) -> Rich {
    push(Vec::new(), text, Style::Plain)
}

fn push(mut to: Rich, text: &str, style: Style) -> Rich {
    match to.last_mut() {
        Some(last) if last.style == style => last.text += text,
        _ => to.push(Span {
            text: text.to_owned(),
            style,
        }),
    }
    to
}

/// Letters after a backslash, from a to z; j and v stand for none.
const GREEK: &str = "αβχδεφγηιjκλμνοπθρστυvωξψζ";

/// Before a letter, and as Unicode puts it after one.
const ACCENTS: [(char, char); 11] = [
    ('\'', '\u{301}'),
    ('`', '\u{300}'),
    ('^', '\u{302}'),
    ('"', '\u{308}'),
    ('~', '\u{303}'),
    (',', '\u{327}'),
    ('=', '\u{304}'),
    ('.', '\u{307}'),
    ('<', '\u{30c}'),
    ('>', '\u{30b}'),
    (';', '\u{328}'),
];

/// Text with the codes that the common semantic features of CIF give for Greek letters, accents,
/// `~low~` and `^high^`; in the labels of this file `*italic*` as well.
fn rich(text: &str) -> Rich {
    let text = text.split_whitespace().collect::<Vec<_>>().join(" ");
    marked(&text, &[('~', Style::Low), ('^', Style::High)])
}

fn label(text: &str) -> Rich {
    let marks = [('~', Style::Low), ('^', Style::High), ('*', Style::Italic)];
    marked(text, &marks)
}

fn marked(text: &str, marks: &[(char, Style)]) -> Rich {
    let mut found = Rich::new();
    let mut rest = text;
    while let Some(first) = rest.chars().next() {
        rest = &rest[first.len_utf8()..];
        if first == '\\'
            && let Some((written, length)) = coded(rest)
        {
            found = push(found, &written, Style::Plain);
            rest = &rest[length..];
            continue;
        }
        let mark = marks.iter().find(|(mark, _)| *mark == first);
        let inside = mark.and_then(|(mark, style)| {
            let end = rest.find(*mark).filter(|end| *end > 0)?;
            Some((&rest[..end], *style)).filter(|(own, _)| !own.contains(' '))
        });
        if let Some((own, style)) = inside {
            for span in marked(own, &[]) {
                found = push(found, &span.text, style);
            }
            rest = &rest[own.len() + 1..];
            continue;
        }
        found = push(found, first.encode_utf8(&mut [0; 4]), Style::Plain);
    }
    found
}

/// What a code after a backslash stands for, and how long the code is.
fn coded(rest: &str) -> Option<(String, usize)> {
    for (code, meant) in [("%A", "Å"), ("%a", "å"), ("&s", "ß"), ("\\times", "×")] {
        if rest.starts_with(code) {
            return Some((meant.to_owned(), code.len()));
        }
    }
    for (code, meant) in [
        ("/o", "ø"),
        ("/O", "Ø"),
        ("/l", "ł"),
        ("/L", "Ł"),
        ("?i", "ı"),
    ] {
        if rest.starts_with(code) {
            return Some((meant.to_owned(), code.len()));
        }
    }
    let mut letters = rest.chars();
    let first = letters.next()?;
    if first == '%' {
        return Some(("°".to_owned(), 1));
    }
    if let Some((_, mark)) = ACCENTS.iter().find(|(own, _)| *own == first) {
        let letter = letters.next().filter(char::is_ascii_alphabetic)?;
        return Some((format!("{letter}{mark}"), 2));
    }
    let place = (first.to_ascii_lowercase() as usize).checked_sub('a' as usize)?;
    let greek = GREEK.chars().nth(place).filter(|own| !own.is_ascii())?;
    let greek = match first.is_ascii_uppercase() {
        true => greek.to_uppercase().to_string(),
        false => greek.to_string(),
    };
    Some((greek, 1))
}

/// A Hermann-Mauguin symbol with its parts apart, as `P 21/c`.
fn group(symbol: &str) -> Rich {
    if !symbol.contains(' ') {
        return plain(symbol);
    }
    let mut found = Rich::new();
    for own in symbol.split(' ') {
        let mut before = None;
        for letter in own.chars() {
            let axis = letter.to_digit(10);
            let (style, text) = match before {
                Some('-') if axis.is_some() => (Style::Barred, letter),
                Some(turn)
                    if turn.is_ascii_digit() && axis < turn.to_digit(10) && axis.is_some() =>
                {
                    (Style::Low, letter)
                }
                _ if letter.is_ascii_alphabetic() => (Style::Italic, letter),
                _ => (Style::Plain, letter),
            };
            if text != '-' {
                // Two barred axes in a row have a bar each.
                found = push(found, text.encode_utf8(&mut [0; 4]), style);
            }
            before = Some(letter);
        }
    }
    found
}

fn formula(sum: &str) -> Rich {
    (sum.chars().filter(|own| *own != ' ')).fold(Rich::new(), |found, own| {
        let is_count = own.is_ascii_digit() || own == '.';
        let style = if is_count { Style::Low } else { Style::Plain };
        push(found, own.encode_utf8(&mut [0; 4]), style)
    })
}

fn numbers(text: &str) -> Rich {
    plain(&text.replace('-', "−"))
}

const CRYSTAL: [(&str, &str); 23] = [
    ("_pd_phase_name", "Phase"),
    ("_chemical_name_systematic", "Name"),
    ("_chemical_name_common", "Common name"),
    ("_chemical_name_mineral", "Mineral"),
    ("_chemical_formula_moiety", "Moiety formula"),
    ("_chemical_formula_sum", "Formula"),
    ("_chemical_formula_weight", "Formula weight"),
    ("_space_group_crystal_system", "Crystal system"),
    ("_space_group_name_h-m_alt", "Space group"),
    ("_space_group_it_number", "Number of the space group"),
    ("_cell_length_a", "*a* (Å)"),
    ("_cell_length_b", "*b* (Å)"),
    ("_cell_length_c", "*c* (Å)"),
    ("_cell_angle_alpha", "α (°)"),
    ("_cell_angle_beta", "β (°)"),
    ("_cell_angle_gamma", "γ (°)"),
    ("_cell_volume", "*V* (Å^3^)"),
    ("_cell_formula_units_z", "*Z*"),
    ("_exptl_crystal_density_diffrn", "Density (Mg m^−3^)"),
    ("_exptl_crystal_colour", "Colour"),
    ("_exptl_crystal_description", "Form"),
    (
        "_cell_measurement_temperature",
        "Temperature of the cell (K)",
    ),
    ("_exptl_absorpt_coefficient_mu", "Absorption (mm^−1^)"),
];

const MEASUREMENT: [(&str, &str); 9] = [
    ("_diffrn_ambient_temperature", "Temperature (K)"),
    ("_diffrn_ambient_pressure", "Pressure (kPa)"),
    ("_diffrn_source", "Source"),
    ("_diffrn_measurement_device_type", "Instrument"),
    ("_diffrn_radiation_probe", "Radiation"),
    ("_diffrn_radiation_type", "Kind of radiation"),
    ("_diffrn_radiation_wavelength", "Wavelength (Å)"),
    ("_pd_proc_number_of_points", "Points"),
    ("_pd_proc_info_excluded_regions", "Regions left out"),
];

const REFINEMENT: [(&str, &str); 10] = [
    ("_refine_special_details", "Refinement"),
    ("_refine_ls_number_parameters", "Parameters"),
    ("_refine_ls_number_restraints", "Restraints"),
    ("_pd_proc_ls_prof_r_factor", "*R*~p~"),
    ("_pd_proc_ls_prof_wr_factor", "*R*~wp~"),
    ("_pd_proc_ls_prof_wr_expected", "*R*~exp~"),
    ("_refine_ls_goodness_of_fit_all", "Goodness of fit"),
    (INTENSITIES, "*R*~Bragg~"),
    (STRUCTURE, "*R*~F~"),
    ("_computing_structure_refinement", "Program"),
];

const INTENSITIES: &str = "_refine_ls_r_i_factor";
const STRUCTURE: &str = "_refine_ls_r_factor_all";

const COLUMNS: [(&str, &str); 28] = [
    ("_atom_site_label", "Atom"),
    ("_atom_site_type_symbol", "Element"),
    ("_atom_site_fract_x", "*x*"),
    ("_atom_site_fract_y", "*y*"),
    ("_atom_site_fract_z", "*z*"),
    ("_atom_site_occupancy", "Occupancy"),
    ("_atom_site_u_iso_or_equiv", "*U*~iso~ or *U*~eq~ (Å^2^)"),
    ("_atom_site_aniso_label", "Atom"),
    ("_atom_site_aniso_u_11", "*U*^11^ (Å^2^)"),
    ("_atom_site_aniso_u_22", "*U*^22^"),
    ("_atom_site_aniso_u_33", "*U*^33^"),
    ("_atom_site_aniso_u_12", "*U*^12^"),
    ("_atom_site_aniso_u_13", "*U*^13^"),
    ("_atom_site_aniso_u_23", "*U*^23^"),
    ("_geom_bond_atom_site_label_1", "Atom"),
    ("_geom_bond_atom_site_label_2", "Bound to"),
    ("_geom_bond_distance", "Distance (Å)"),
    ("_geom_angle_atom_site_label_1", "Atom"),
    ("_geom_angle_atom_site_label_2", "In the middle"),
    ("_geom_angle_atom_site_label_3", "Atom"),
    ("_geom_angle", "Angle (°)"),
    ("_pd_phase_id", "Phase"),
    ("_pd_phase_mass_%", "Mass (%)"),
    ("_diffrn_radiation_wavelength", "Wavelength (Å)"),
    ("_diffrn_radiation_wavelength_wt", "Weight"),
    (INTENSITIES, "*R*~Bragg~"),
    (STRUCTURE, "*R*~F~"),
    ("_diffrn_radiation_wavelength_id", "Line"),
];

/// Of use to a program alone, or shown in another place.
const LEFT_OUT: [&str; 12] = [
    "_pd_block_id",
    "_audit_creation_method",
    "_refine_ls_matrix_type",
    "_publ_section_title",
    "_atom_site_adp_type",
    "_geom_bond_publ_flag",
    "_geom_angle_publ_flag",
    "_geom_bond_site_symmetry_2",
    "_geom_angle_site_symmetry_1",
    "_geom_angle_site_symmetry_3",
    "_pd_phase_block_id",
    "_symmetry_space_group_name_h-m",
];

/// The label of every atom that an operation moved goes with the operation that moved it.
const MOVED: [(&str, &str); 3] = [
    ("_geom_bond_atom_site_label_2", "_geom_bond_site_symmetry_2"),
    (
        "_geom_angle_atom_site_label_1",
        "_geom_angle_site_symmetry_1",
    ),
    (
        "_geom_angle_atom_site_label_3",
        "_geom_angle_site_symmetry_3",
    ),
];

fn title_of(loop_: &str) -> &'static str {
    let titles = [
        ("_atom_site_aniso", "Anisotropic displacements"),
        ("_atom_site_", "Atoms"),
        ("_geom_bond", "Distances"),
        ("_geom_angle", "Angles"),
        ("_pd_phase", "Phases"),
        ("_diffrn_radiation", "Wavelengths"),
    ];
    let own = titles.iter().find(|(start, _)| loop_.starts_with(start));
    own.map_or("Further list", |(_, title)| title)
}

fn block(parts: &mut Vec<Part>, made: &Made, all: &[Items]) {
    let low = |name: &str| name.to_ascii_lowercase().replace('.', "_");
    let single: Vec<(String, &str)> = (all.iter().filter(|items| !items.is_loop))
        .map(|items| (low(items.names[0]), items.values[0].1))
        .collect();
    let mut told = Vec::new();
    for (title, labels) in [
        ("Crystal", &CRYSTAL[..]),
        ("Measurement", &MEASUREMENT),
        ("Refinement", &REFINEMENT),
    ] {
        let mut pairs = Vec::new();
        for (name, words) in labels {
            if let Some((_, value)) = single.iter().find(|(own, _)| own == name) {
                told.push(*name);
                pairs.push((label(words), of_item(name, value)));
            }
        }
        if !pairs.is_empty() {
            parts.push(Part::Pairs(title, pairs));
        }
    }
    let further = single.iter().filter(|(name, _)| {
        !told.contains(&name.as_str())
            && !LEFT_OUT.contains(&name.as_str())
            && !name.starts_with("_publ_author_")
    });
    let further: Vec<(Rich, Rich)> = further
        .map(|(name, value)| (plain(name), rich(value)))
        .collect();
    if !further.is_empty() {
        parts.push(Part::Pairs("Further items", further));
    }

    let mut operations = Vec::new();
    let mut codes: Vec<&str> = Vec::new();
    let mut counts = Vec::new();
    // Of a pattern of several phases: for every phase its items.
    let mut agreement: BTreeMap<&str, Vec<(String, &str)>> = BTreeMap::new();
    let mut remarks = Vec::new();
    for remark in &made.remarks {
        let item = remark.split_once(": _").and_then(|(phase, item)| {
            let (name, value) = item.split_once(' ')?;
            Some((phase, format!("_{}", low(name)), value))
        });
        match item {
            Some((phase, name, value)) => agreement.entry(phase).or_default().push((name, value)),
            None => remarks.push(remark),
        }
    }
    for items in all.iter().filter(|items| items.is_loop) {
        let names: Vec<String> = items.names.iter().map(|name| low(name)).collect();
        let first = names[0].as_str();
        let count = items.values.len() / names.len();
        if first.ends_with("_operation_xyz") {
            operations = items.values.iter().map(|word| word.1).collect();
            continue;
        }
        if first.starts_with("_pd_data") {
            counts.push(format!("{count} points"));
            continue;
        }
        if first.starts_with("_refln_") || first.starts_with("_pd_refln_") {
            counts.push(format!("{count} reflections"));
            continue;
        }
        let of_programs = ["_pd_peak_", "_pd_block_", "_publ_author_"];
        if of_programs.iter().any(|start| first.starts_with(start)) {
            continue;
        }
        let shown: Vec<usize> = (0..names.len())
            .filter(|i| !LEFT_OUT.contains(&names[*i].as_str()))
            .collect();
        let head = |name: &str| {
            let own = COLUMNS.iter().find(|(own, _)| *own == name);
            own.map_or_else(|| plain(name), |(_, words)| label(words))
        };
        let mut heads: Vec<Rich> = shown.iter().map(|i| head(&names[*i])).collect();
        let with_agreement = first == "_pd_phase_id" && !agreement.is_empty();
        if with_agreement {
            heads.extend([head(INTENSITIES), head(STRUCTURE)]);
        }
        let mut lines = Vec::new();
        for line in items.values.chunks(names.len()) {
            let mut cells = Vec::new();
            for i in &shown {
                let (in_quotes, value) = line[*i];
                let is_name =
                    in_quotes || names[*i].contains("_label") || names[*i].contains("_id");
                let mut cell = match is_name {
                    true => plain(value),
                    false => numbers(value),
                };
                let moved = MOVED.iter().find(|(label, _)| *label == names[*i]);
                let code = moved.and_then(|(_, by)| names.iter().position(|name| name == by));
                if let Some(code) = code.map(|i| line[i].1).filter(|code| *code != ".") {
                    let place = codes.iter().position(|own| *own == code);
                    let place = place.unwrap_or_else(|| {
                        codes.push(code);
                        codes.len() - 1
                    });
                    cell = push(cell, &roman(place + 1), Style::High);
                }
                cells.push(cell);
            }
            if with_agreement {
                let own = agreement.get(line[0].1);
                for name in [INTENSITIES, STRUCTURE] {
                    let own = own.and_then(|own| own.iter().find(|(own, _)| own == name));
                    cells.push(plain(own.map_or("", |(_, value)| value)));
                }
            }
            lines.push(cells);
        }
        parts.push(Part::Table {
            title: title_of(first),
            heads,
            lines,
        });
    }
    if !codes.is_empty() {
        let mut text = plain("Symmetry codes: ");
        for (i, code) in codes.iter().enumerate() {
            let own = moved_by(&operations, code).unwrap_or_else(|| (*code).to_owned());
            let end = if i + 1 == codes.len() { "." } else { "; " };
            text = push(
                text,
                &format!("({}) {own}{end}", roman(i + 1)),
                Style::Plain,
            );
        }
        parts.push(Part::Text(text));
    }
    let has_name = single
        .iter()
        .any(|(name, _)| name == "_space_group_name_h-m_alt");
    if !has_name && !operations.is_empty() {
        let own: Vec<String> = operations.iter().map(|own| spaced(own)).collect();
        parts.push(Part::Text(plain(&format!(
            "Operations of the group: {}.",
            own.join("; ")
        ))));
    }
    if !counts.is_empty() {
        let text = format!(
            "The CIF of this refinement lists the {}.",
            counts.join(" and ")
        );
        parts.push(Part::Text(plain(&text)));
    }
    for remark in remarks {
        parts.push(Part::Text(plain(&format!("{remark}."))));
    }
}

fn of_item(name: &str, value: &str) -> Rich {
    match name {
        "_space_group_name_h-m_alt" => group(value),
        "_chemical_formula_sum" => formula(value),
        "_pd_phase_name" => plain(value),
        _ => rich(value),
    }
}

fn roman(mut number: usize) -> String {
    let mut text = String::new();
    for (value, letters) in [
        (100, "c"),
        (90, "xc"),
        (50, "l"),
        (40, "xl"),
        (10, "x"),
        (9, "ix"),
        (5, "v"),
        (4, "iv"),
        (1, "i"),
    ] {
        while number >= value {
            text += letters;
            number -= value;
        }
    }
    text
}

fn spaced(operation: &str) -> String {
    operation.replace('-', "−").replace(',', ", ")
}

/// The operation that a code n_klm stands for, its translation of k−5, l−5, m−5 cells included.
fn moved_by(operations: &[&str], code: &str) -> Option<String> {
    let (number, cells) = code.split_once('_')?;
    let number = number.parse::<usize>().ok()?.checked_sub(1)?;
    let own = operations.get(number)?;
    let mut parts = Vec::new();
    for (own, cell) in own.split(',').zip(cells.chars()) {
        let cell = cell.to_digit(10)? as i32 - 5;
        let end = own
            .rfind(['+', '-'])
            .filter(|at| own[at + 1..].starts_with(|first: char| first.is_ascii_digit()));
        let (turned, [over, under]) = match end {
            Some(at) => {
                let (over, under) = own[at..].split_once('/').unwrap_or((&own[at..], "1"));
                (&own[..at], [over.parse().ok()?, under.parse::<i32>().ok()?])
            }
            None => (own, [0, 1]),
        };
        let over = over + cell * under;
        parts.push(match (over, under) {
            (0, _) => turned.to_owned(),
            (over, 1) => format!("{turned}{over:+}"),
            (over, under) => format!("{turned}{over:+}/{under}"),
        });
    }
    (parts.len() == 3).then(|| spaced(&parts.join(",")))
}

fn html(title: &Rich, authors: &[Rich], parts: &[Part]) -> String {
    let text = |rich: &Rich| -> String {
        let escaped = |text: &str| {
            let text = text.replace('&', "&amp;").replace('<', "&lt;");
            text.replace('>', "&gt;").replace('"', "&quot;")
        };
        let spans = rich.iter().map(|span| {
            let own = escaped(&span.text);
            match span.style {
                Style::Plain => own,
                Style::Italic => format!("<i>{own}</i>"),
                Style::Low => format!("<sub>{own}</sub>"),
                Style::High => format!("<sup>{own}</sup>"),
                Style::Barred => format!("<span class=\"bar\">{own}</span>"),
            }
        });
        spans.collect()
    };
    let bare: String = title.iter().map(|span| span.text.as_str()).collect();
    let mut out = format!(
        "<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\">\n\
         <meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n\
         <title>{}</title>\n<style>\n{LOOK}</style>\n</head>\n<body>\n<h1>{}</h1>\n",
        text(&plain(&bare)),
        text(title)
    );
    for author in authors {
        let _ = writeln!(out, "<p class=\"author\">{}</p>", text(author));
    }
    for part in parts {
        let _ = match part {
            Part::Heading(own) => writeln!(out, "<h2>{}</h2>", text(own)),
            Part::Text(own) => writeln!(out, "<p>{}</p>", text(own)),
            Part::Drawn(own) => writeln!(out, "{own}"),
            Part::Figure(own) => writeln!(out, "<p><img src=\"{own}\" alt=\"\"></p>"),
            Part::Pairs(title, pairs) => {
                let lines = pairs.iter().map(|(name, value)| {
                    format!("<tr><th>{}</th><td>{}</td></tr>\n", text(name), text(value))
                });
                let lines: String = lines.collect();
                writeln!(
                    out,
                    "<h3>{title}</h3>\n<table class=\"pairs\">\n{lines}</table>"
                )
            }
            Part::Table {
                title,
                heads,
                lines,
            } => {
                let heads: String = (heads.iter())
                    .map(|head| format!("<th>{}</th>", text(head)))
                    .collect();
                let lines = lines.iter().map(|line| {
                    let cells = line.iter().map(|cell| format!("<td>{}</td>", text(cell)));
                    format!("<tr>{}</tr>\n", cells.collect::<String>())
                });
                let lines: String = lines.collect();
                writeln!(
                    out,
                    "<h3>{title}</h3>\n<table>\n<thead><tr>{heads}</tr></thead>\n\
                     <tbody>\n{lines}</tbody>\n</table>"
                )
            }
        };
    }
    out + "</body>\n</html>\n"
}

const LOOK: &str = "\
body { max-width: 60rem; margin: 2rem auto; padding: 0 1rem; color: #1a1a1a; background: #fff;
  font: 16px/1.5 system-ui, sans-serif; }
h1 { font-size: 1.7rem; }
h2 { font-size: 1.3rem; margin-top: 2.5rem; border-bottom: 1px solid #999; }
h3 { font-size: 1.05rem; margin: 1.5rem 0 0.4rem; break-after: avoid; }
.author { margin: 0; }
table { border-collapse: collapse; font-size: 0.9rem; font-variant-numeric: tabular-nums; }
th, td { text-align: left; vertical-align: top; padding: 0.15rem 1.2rem 0.15rem 0; }
thead th { border-bottom: 1px solid #999; }
.pairs th { font-weight: normal; color: #555; min-width: 12rem; }
sub, sup { line-height: 0; }
.bar { text-decoration: overline; }
img { max-width: 100%; height: auto; }
tr { break-inside: avoid; }
";

fn latex(title: &Rich, authors: &[Rich], parts: &[Part]) -> String {
    let text = |rich: &Rich| -> String {
        let spans = rich.iter().map(|span| {
            let own = in_latex(&span.text);
            match span.style {
                Style::Plain => own,
                Style::Italic => format!("\\textit{{{own}}}"),
                Style::Low => format!("\\textsubscript{{{own}}}"),
                Style::High => format!("\\textsuperscript{{{own}}}"),
                Style::Barred => format!("\\ensuremath{{\\bar{{{own}}}}}"),
            }
        });
        spans.collect()
    };
    let authors: Vec<String> = authors.iter().map(text).collect();
    let mut out = format!(
        "\\documentclass[a4paper]{{article}}\n\\usepackage[T1]{{fontenc}}\n\
         \\usepackage[utf8]{{inputenc}}\n\
         \\IfFileExists{{lmodern.sty}}{{\\usepackage{{lmodern}}}}{{}}\n\\usepackage[margin=2cm]{{geometry}}\n\
         \\usepackage{{longtable}}\n\\usepackage{{graphicx}}\n\\usepackage{{tikz}}\n\
         \\title{{{}}}\n\\author{{{}}}\n\\date{{}}\n\\begin{{document}}\n\\maketitle\n",
        text(title),
        authors.join(" \\\\ ")
    );
    for part in parts {
        let _ = match part {
            Part::Heading(own) => writeln!(out, "\\section*{{{}}}", text(own)),
            Part::Text(own) => writeln!(out, "\n{}\n", text(own)),
            Part::Drawn(own) => writeln!(
                out,
                "\\begin{{center}}\n\\resizebox{{\\linewidth}}{{!}}{{%\n{own}}}\n\\end{{center}}"
            ),
            Part::Figure(own) => writeln!(
                out,
                "\\begin{{center}}\n\\includegraphics[width=0.7\\linewidth]{{{own}}}\n\
                 \\end{{center}}"
            ),
            Part::Pairs(title, pairs) => {
                let lines = pairs.iter().map(|(name, value)| {
                    format!("\\raggedright {} & {{}}{} \\\\\n", text(name), text(value))
                });
                let lines: String = lines.collect();
                writeln!(
                    out,
                    "\\subsection*{{{title}}}\n\
                     \\begin{{longtable}}[l]{{@{{}}p{{0.35\\linewidth}}p{{0.6\\linewidth}}@{{}}}}\n\
                     {lines}\\end{{longtable}}"
                )
            }
            Part::Table {
                title,
                heads,
                lines,
            } => {
                let columns = "l".repeat(heads.len());
                let joined =
                    |cells: &[Rich]| cells.iter().map(text).collect::<Vec<_>>().join(" & {}");
                let lines = lines
                    .iter()
                    .map(|line| format!("{{}}{} \\\\\n", joined(line)));
                let lines: String = lines.collect();
                writeln!(
                    out,
                    "\\subsection*{{{title}}}\n\\begin{{longtable}}[l]{{@{{}}{columns}@{{}}}}\n\
                     {} \\\\ \\hline\n\\endhead\n{lines}\\end{{longtable}}",
                    joined(heads)
                )
            }
        };
    }
    out + "\\end{document}\n"
}

pub(crate) fn in_latex(text: &str) -> String {
    let mut out = String::new();
    let mut letters = text.chars().peekable();
    while let Some(letter) = letters.next() {
        let accent = letters.peek().and_then(|next| {
            let own = ACCENTS.iter().find(|(_, mark)| mark == next)?.0;
            // LaTeX has letters for these.
            Some(match own {
                ',' => 'c',
                '<' => 'v',
                '>' => 'H',
                ';' => 'k',
                own => own,
            })
        });
        if let Some(accent) = accent {
            letters.next();
            let _ = write!(out, "\\{accent}{{{letter}}}");
            continue;
        }
        let _ = match letter {
            '\\' => write!(out, "\\textbackslash{{}}"),
            '~' => write!(out, "\\textasciitilde{{}}"),
            '^' => write!(out, "\\textasciicircum{{}}"),
            '{' | '}' | '$' | '&' | '#' | '%' | '_' => write!(out, "\\{letter}"),
            'ο' => write!(out, "o"),
            '−' => write!(out, "\\ensuremath{{-}}"),
            '°' => write!(out, "\\ensuremath{{^\\circ}}"),
            '×' => write!(out, "\\ensuremath{{\\times}}"),
            'µ' => write!(out, "\\ensuremath{{\\mu}}"),
            'Å' => write!(out, "\\AA{{}}"),
            _ => match greek_name(letter) {
                Some(name) => write!(out, "\\ensuremath{{{name}}}"),
                None => write!(out, "{letter}"),
            },
        };
    }
    out
}

/// Capitals that look like Latin ones have no name in LaTeX.
fn greek_name(letter: char) -> Option<String> {
    let names = "alpha beta chi delta epsilon phi gamma eta iota j kappa lambda mu nu o pi theta \
                 rho sigma tau upsilon v omega xi psi zeta";
    let small = letter.to_lowercase().next()?;
    let place = GREEK
        .chars()
        .position(|own| own == small && !own.is_ascii())?;
    let name = names.split(' ').nth(place)?;
    if letter == small {
        return Some(format!("\\{name}"));
    }
    let latin = [
        ('Α', "A"),
        ('Β', "B"),
        ('Χ', "X"),
        ('Ε', "E"),
        ('Η', "H"),
        ('Ι', "I"),
        ('Κ', "K"),
        ('Μ', "M"),
        ('Ν', "N"),
        ('Ο', "O"),
        ('Ρ', "P"),
        ('Τ', "T"),
        ('Ζ', "Z"),
    ];
    if let Some((_, latin)) = latin.iter().find(|(own, _)| *own == letter) {
        return Some(format!("\\mathrm{{{latin}}}"));
    }
    let (first, rest) = name.split_at(1);
    Some(format!("\\{}{rest}", first.to_uppercase()))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn told(rich: &Rich) -> Vec<(&str, Style)> {
        rich.iter()
            .map(|own| (own.text.as_str(), own.style))
            .collect()
    }

    #[test]
    fn the_codes_of_a_cif_become_letters() {
        assert_eq!(
            told(&rich("Cu K\\a~1~, 1.5 \\%A")),
            [
                ("Cu Kα", Style::Plain),
                ("1", Style::Low),
                (", 1.5 Å", Style::Plain)
            ]
        );
        assert_eq!(rich("M\\\"uller \\D \\q")[0].text, "Mu\u{308}ller Δ θ");
        assert_eq!(rich("a ~ b and c ~ d")[0].text, "a ~ b and c ~ d");
        assert_eq!(
            in_latex("Mu\u{308}ller Δθ 5% a_b"),
            "M\\\"{u}ller \\ensuremath{\\Delta}\\ensuremath{\\theta} 5\\% a\\_b"
        );
    }

    #[test]
    fn a_group_and_a_formula_are_set_as_in_print() {
        assert_eq!(
            told(&group("P 21/c")),
            [
                ("P", Style::Italic),
                ("2", Style::Plain),
                ("1", Style::Low),
                ("/", Style::Plain),
                ("c", Style::Italic)
            ]
        );
        assert_eq!(
            told(&group("R -3 2/m")),
            [
                ("R", Style::Italic),
                ("3", Style::Barred),
                ("2/", Style::Plain),
                ("m", Style::Italic)
            ]
        );
        assert_eq!(
            told(&formula("O5 Ho2")),
            [
                ("O", Style::Plain),
                ("5", Style::Low),
                ("Ho", Style::Plain),
                ("2", Style::Low)
            ]
        );
    }

    #[test]
    fn a_symmetry_code_has_its_cells_in_the_operation() {
        let all = ["x,y,z", "x+1/2,-y,-z+1/2", "-x+2/3,y-1/3,z"];
        let code = |code| moved_by(&all, code);
        assert_eq!(code("1_546").as_deref(), Some("x, y−1, z+1"));
        assert_eq!(code("2_455").as_deref(), Some("x−1/2, −y, −z+1/2"));
        assert_eq!(code("2_654").as_deref(), Some("x+3/2, −y, −z−1/2"));
        assert_eq!(code("3_565").as_deref(), Some("−x+2/3, y+2/3, z"));
        assert_eq!(code("4_555"), None);
        assert_eq!([1, 4, 9, 48].map(roman), ["i", "iv", "ix", "xlviii"]);
    }
}
