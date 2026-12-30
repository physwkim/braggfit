//! What the corrections of a pattern are called in the window, and what they do.

use serde_json::Value;

use crate::gui::forms::kind;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Named {
    pub title: &'static str,
    pub hint: &'static str,
}

/// A heading, then the name in a project file, the title and the hint of each.
type Group = (
    &'static str,
    &'static [(&'static str, &'static str, &'static str)],
);

/// By the headings of the menu, in its order.
const GROUPS: [Group; 8] = [
    (
        "Specimen and beam",
        &[
            (
                "capillary",
                "Absorption in a capillary",
                "By μR, the absorption coefficient times the radius. FullProf applies it to a plate \
                 with a rough surface too",
            ),
            (
                "line_absorption",
                "Capillary: μR of another line",
                "A μR of its own for the second or a later emission line. It needs the absorption in \
                 a capillary",
            ),
            (
                "plate",
                "Plate in reflection",
                "Loss of intensity where a plate is not opaque, and with a radius of the goniometer \
                 the shift and width that the depth gives the lines",
            ),
            (
                "fixed_incidence",
                "Plate under a fixed beam",
                "An opaque plate in reflection with the beam at a fixed angle to its surface",
            ),
            (
                "transmission",
                "Plate that the beam passes",
                "By μt, the absorption coefficient times the thickness",
            ),
            (
                "line_thickness",
                "Plate that the beam passes: μt of another line",
                "A μt of its own for the second or a later emission line. It needs the plate that \
                 the beam passes",
            ),
            (
                "film",
                "Layers of single phases",
                "A stack of layers on a support, each of one phase, from the surface down",
            ),
            (
                "variable_slit",
                "Slit that keeps the illuminated length",
                "The intensity grows as sin θ, as the slit opens",
            ),
            (
                "overflow",
                "Beam wider than the plate",
                "Below an angle the beam passes beside the plate, and the intensity falls as sin θ",
            ),
            (
                "roughness",
                "Rough surface, Suortti",
                "Loss of intensity at low angles, also of a plate under a fixed beam",
            ),
            (
                "pitschke",
                "Rough surface, Pitschke",
                "Loss of intensity at low angles, for equal angles in and out",
            ),
        ],
    ),
    (
        "Intensities",
        &[
            (
                "lorentz",
                "Lorentz factor",
                "Another than that of a powder: none for data corrected before, or 1/sin 2θ for \
                 planes that all stand in the plane of the detector",
            ),
            (
                "intensity_curve",
                "Curve over the pattern",
                "A factor of all intensities along the axis, by points, a polynomial or a \
                 Maxwellian",
            ),
            (
                "hkl_factors",
                "Factors of single reflections",
                "Given numbers that multiply the intensities of listed reflections and their \
                 equivalents, as from a texture measured on its own",
            ),
            (
                "overall_displacement",
                "Overall B of a phase",
                "On top of the displacements of the atoms. It cannot be told from the uiso of all \
                 atoms refined together",
            ),
            (
                "extinction",
                "Extinction",
                "Loss of the strongest reflections in crystals that are large or perfect",
            ),
            (
                "becker_coppens",
                "Extinction, Becker-Coppens",
                "From the size of the crystallites and the spread of their directions in a crystal \
                 near to a sphere",
            ),
        ],
    ),
    (
        "Preferred orientation",
        &[
            (
                "march",
                "March-Dollase",
                "Crystallites as platelets or needles lie along one direction. r = 1 is none",
            ),
            (
                "texture_mixture",
                "Several directions",
                "Shares of the crystallites along different directions",
            ),
            (
                "harmonics",
                "Spherical harmonics",
                "Any texture about an axis, with more parameters the higher the order",
            ),
            (
                "oriented",
                "Only the planes of one direction",
                "A phase whose crystallites all lie flat, as a film: other reflections are left out",
            ),
        ],
    ),
    (
        "Strain and size",
        &[
            (
                "strain",
                "Strain, Stephens",
                "Widths that depend on the direction, with the coefficients S that the symmetry \
                 leaves free",
            ),
            (
                "harmonic_strain",
                "Strain, spherical harmonics",
                "The mean Δd/d and how it changes with the direction",
            ),
            (
                "directed_strain",
                "Strain along given directions",
                "Shares of Δd/d that follow the angle to a direction or a rule of the indices",
            ),
            (
                "correlated_strain",
                "Strain, correlated cells",
                "Spread of the cell edges and angles with their correlations",
            ),
            (
                "size",
                "Size of the crystallites",
                "Widths from the size by direction, with a part for platelets, needles or \
                 reflections of a rule, also of the one equivalent FullProf lists",
            ),
            (
                "turbostratic",
                "Layers turned at random",
                "Layers that lie on each other without order, as in clays and carbons",
            ),
        ],
    ),
    (
        "Places of the lines",
        &[
            (
                "phase_shift",
                "Shift of one phase",
                "The lines of one phase move by a constant and by cos θ and sin 2θ",
            ),
            (
                "phase_zero",
                "Shift of one phase",
                "The lines of one phase move by a constant",
            ),
            (
                "offset",
                "Specimen off the axis",
                "Shifts from a specimen that is not at the centre of the goniometer",
            ),
            (
                "hkl_shifts",
                "Shifts by direction or rule",
                "For stacking faults and stress: by the angle to a direction, by a rule of the \
                 indices or by a form of them, also of the one equivalent FullProf lists",
            ),
            (
                "single",
                "Single reflections on their own",
                "Listed reflections get a shift and widths of their own",
            ),
        ],
    ),
    (
        "Wavelengths",
        &[
            (
                "wavelength",
                "Refine the wavelength",
                "Only with the cell held: the two cannot be told apart in one pattern",
            ),
            (
                "line_wavelength",
                "Wavelength of another line",
                "The second or a later emission line, such as λ/2 or Kα2, by itself",
            ),
            (
                "line_ratio",
                "Intensity of another line",
                "Over that of the first, in place of the weight that was given",
            ),
            (
                "line_widths",
                "Widths of another line",
                "What the second or a later emission line has beyond U, V and W",
            ),
            (
                "phase_line_widths",
                "Widths of another line in one phase",
                "The same for the lines of one phase alone",
            ),
        ],
    ),
    (
        "Magnetism and modes",
        &[
            (
                "magnetic_lines",
                "Widths and shift of magnetic lines",
                "As from magnetic domains smaller than the crystallites",
            ),
            (
                "satellite_size",
                "Range of the order in satellites",
                "A modulation or magnetic order that keeps its phase over a shorter distance than \
                 the crystallites",
            ),
            (
                "magnetic_domains",
                "Magnetic domains",
                "Domains with their shares, for a list of intensities or of flipping ratios",
            ),
            (
                "mode_amplitudes",
                "Amplitudes of modes",
                "Unknowns of your own, to which positions, occupancies, displacements or moments \
                 are tied",
            ),
        ],
    ),
    (
        "Reflections and steps of the fit",
        &[
            (
                "smallest_spacing",
                "Leave out small d of a phase",
                "Reflections with a spacing below d are not calculated",
            ),
            (
                "smallest_magnetic_spacing",
                "Leave out small d of the moments",
                "Only what the moments scatter there; the nuclei scatter as before",
            ),
            (
                "smallest_satellite_spacing",
                "Leave out small d of the satellites",
                "Of a modulated phase, whose main reflections stay",
            ),
            (
                "least_measured",
                "Leave out reflections measured in part",
                "Those beside an excluded region or an end of the data do not count in the R values \
                 and lists of the phases. The fit stays the same",
            ),
            (
                "held_background",
                "Hold the background at first",
                "It joins the fit after a number of iterations, or when the others have converged",
            ),
        ],
    ),
];

/// What the absorption in a capillary is called beside the roughness of a plate.
pub const MU_R_OF_A_PLATE: Named = Named {
    title: "μR of the plate",
    hint: "Multiplies the intensities by the absorption of a capillary, as FullProf does with muR",
};

/// None for what comes with its data, such as times of flight, and for parts of a background.
pub fn named(spec: &Value) -> Option<Named> {
    let kind = kind(spec);
    let mut all = GROUPS.iter().flat_map(|(_, members)| *members);
    let &(_, title, hint) = all.find(|(name, ..)| *name == kind)?;
    Some(Named { title, hint })
}

/// The heading of the menu under which a correction stands.
pub fn group(spec: &Value) -> Option<&'static str> {
    let kind = kind(spec);
    let holds = |members: &[(&str, &str, &str)]| members.iter().any(|(name, ..)| *name == kind);
    let group = GROUPS.iter().find(|(_, members)| holds(members));
    group.map(|(heading, _)| *heading)
}

/// `examples` under their headings, in the order of the menu.
pub fn grouped(examples: &[Value]) -> Vec<(Option<&'static str>, Vec<&Value>)> {
    let headings = GROUPS.iter().map(|(heading, _)| Some(*heading));
    let all = headings.chain([None]).map(|heading| {
        let mut own: Vec<&Value> = examples
            .iter()
            .filter(|one| group(one) == heading)
            .collect();
        let place = |spec: &Value| {
            let mut kinds = GROUPS.iter().flat_map(|(_, members)| *members);
            kinds.position(|(name, ..)| *name == kind(spec))
        };
        own.sort_by_key(|spec| place(spec));
        (heading, own)
    });
    all.filter(|(_, own)| !own.is_empty()).collect()
}

/// The lists of a correction that take more entries, and what one entry is.
const LISTS: [(&str, &str); 9] = [
    ("/plate/lines", "line"),
    ("/film/layers", "layer"),
    ("/magnetic_domains/domains", "domain"),
    ("/texture_mixture/parts", "direction"),
    ("/hkl_factors/factors", "reflection"),
    ("/correlated_strain/components", "component"),
    ("/directed_strain/parts", "part"),
    ("/size/extra", "part"),
    ("/hkl_shifts/shifts", "shift"),
];

/// The place of the list in a correction of this kind, and what one of its entries is.
pub fn list(kind: &str) -> Option<(&'static str, &'static str)> {
    let of = |place: &str| place[1..].split('/').next() == Some(kind);
    LISTS.into_iter().find(|(place, _)| of(place))
}

pub fn is_list(pointer: &str) -> bool {
    LISTS.iter().any(|(place, _)| *place == pointer)
}

/// Which entry of such a list a field belongs to, and where in the entry it is: nowhere for an
/// entry that is a mere name.
pub fn entry(pointer: &str) -> Option<(usize, &str)> {
    let mut within = LISTS
        .iter()
        .filter_map(|(place, _)| pointer.strip_prefix(place));
    let index = within.next()?.strip_prefix('/')?;
    let (index, place) = index.split_once('/').unwrap_or((index, ""));
    Some((index.parse().ok()?, place))
}

/// What an entry does, where a list takes several kinds.
pub fn entry_kind(entry: &Value) -> Option<&'static str> {
    let own = entry.get("law").unwrap_or(entry);
    if own == "satellites" {
        return Some("all satellites");
    }
    if own.is_string() {
        return Some("law of hkl");
    }
    if own.as_object()?.len() != 1 {
        return None;
    }
    Some(match kind(own) {
        "platelet" => "platelets",
        "needle" => "needles",
        "rule" => "rule of hkl",
        "listed" => "rule of hkl as FullProf lists it",
        "cosine" => "cos φ to a direction",
        "sine" => "sin φ to a direction",
        "stretch" => "stretch along a direction",
        "form" => "polynomial in hkl",
        "listed_form" => "squares of hkl as FullProf lists it",
        _ => return None,
    })
}

/// The words for a field of a correction or a shape with its unit, and what it is. Empty where the name
/// in a project file says it.
pub fn field(kind: &str, pointer: &str) -> Option<Named> {
    let last = pointer.rsplit('/').next()?;
    let (title, hint) = match (kind, last) {
        _ if pointer.contains("/wall/") => match last {
            "thickness" => (
                "holder, thickness",
                "Of one wall, by the outer radius R of the specimen",
            ),
            "mu_r" => (
                "holder, μR",
                "Absorption coefficient of the wall times the R of the specimen",
            ),
            "per_angstrom" => (
                "holder, per Å",
                "What its μR gains with each Å of wavelength",
            ),
            _ => return None,
        },
        ("size" | "hkl_shifts", "coefficients") => (
            "n1 n2 n3",
            "The rule holds where n1 h + n2 k + n3 l = n4 n + n5 for a whole n",
        ),
        ("size" | "hkl_shifts", "modulus") => ("n4", "Of n1 h + n2 k + n3 l = n4 n + n5"),
        ("size" | "hkl_shifts", "remainder") => ("n5", "Of n1 h + n2 k + n3 l = n4 n + n5"),
        ("size", "signs") => (
            "signs",
            "Of h, k and l as FullProf lists the reflection, 1, 0 or -1 each; empty for any",
        ),
        ("size", "platelet") => ("direction uvw", "Lattice vector normal to the plates"),
        ("size", "needle") => ("direction uvw", "Lattice vector along the needles"),
        ("hkl_shifts", "cosine" | "sine") | ("directed_strain", "cosine" | "stretch") => {
            ("direction uvw", "Lattice vector from which φ counts")
        }
        ("hkl_shifts", "form") => ("degree", "2 or 4"),
        ("intensities", "field") => (
            "field along a, b, c",
            "Direction of the magnetic field at the crystal, for flipping ratios",
        ),
        ("intensities", "polarization") => (
            "polarization",
            "Of the beam with the flipper off, 1 at most",
        ),
        ("intensities", "flipper") => (
            "flipper",
            "The polarization with the flipper on, as a part of that with it off",
        ),
        ("intensities", "twin_fields") => (
            "field in twins",
            "The field along a, b, c of twin 2, 3, … with a semicolon between them",
        ),
        ("intensities", "angle") => (
            "angle to the field (°)",
            "Between the field and the scattering vector, 90 if it is empty",
        ),
        ("hkl_shifts", "listed_form") => ("six factors", "Of h², k², l², kl, hl and hk"),
        (_, "inner") => (
            "inner radius",
            "By the outer one; 0 for a specimen without a hollow",
        ),
        (_, "smallest") => (
            "at least",
            "The transmission where it would be less; empty without",
        ),
        (_, "mu_r") => ("μR", "Absorption coefficient times the radius"),
        (_, "mu_t") => ("μt", "Absorption coefficient times the thickness"),
        (_, "mu_per_cm") => ("μ (1/cm)", "Absorption coefficient of the packed powder"),
        ("plate", "thickness_mm") => ("thickness (mm)", "Empty for a plate that is opaque"),
        ("plate", "radius_mm") => (
            "goniometer (mm)",
            "Its radius, with which the depth shifts and widens the lines; empty without",
        ),
        ("offset", "radius_mm") => ("goniometer (mm)", "Its radius"),
        ("transmission", "incidence") => (
            "incidence (°)",
            "Of the beam to the surface; empty where the plate turns by θ",
        ),
        (_, "incidence") => ("incidence (°)", "Of the beam to the surface"),
        ("overflow", "two_theta") => ("below 2θ (°)", "Where the beam begins to miss the plate"),
        ("time_of_flight" | "energy_dispersive", "two_theta") => {
            ("detector angle (deg)", "2θ of the detector")
        }
        (_, "dif_c") => (
            "DIFC (µs/Å)",
            "Time of flight by spacing, from which pattern/difC starts",
        ),
        (_, "relative_bins") => (
            "bins, Δt/t",
            "Where the bins grow with the time and the data are means over them; empty without",
        ),
        ("time_of_flight", "table") => (
            "time, intensity",
            "Pairs with a semicolon between them, or two columns pasted",
        ),
        ("energy_dispersive", "spectrum") => (
            "keV, photons",
            "Pairs of energy and photons per keV with a semicolon between them, or two columns pasted",
        ),
        (_, "size_mm") => ("size (mm)", "Radius of a cylinder or thickness of a plate"),
        ("energy_dispersive", "coefficients") => (
            "keV, μ (1/mm)",
            "Pairs with a semicolon between them, or two columns pasted; an edge is the same energy twice",
        ),
        (_, "per_angstrom") => ("and per Å", "What it gains with each Å of wavelength"),
        ("roughness", "p") => ("p", "1 is a smooth surface"),
        ("roughness", "q") => ("q", "0 is a smooth surface"),
        ("pitschke", "c") => ("c", "0 is a smooth surface"),
        ("pitschke", "tau") => ("τ", "0 is a smooth surface"),
        ("lorentz", "factor") => (
            "factor",
            "corrected: the data have none; in plane: 1/sin 2θ",
        ),
        ("intensity_curve", "points") => (
            "place, factor",
            "Pairs with a semicolon between them, or two columns pasted",
        ),
        (_, "direction") => ("direction hkl", "Normal of the planes that gather"),
        ("march", "r") => (
            "r",
            "Below 1 the normals gather at the axis: platelets on a plate. Above 1 they lie across \
             it",
        ),
        (_, "axis") => (
            "texture about",
            "scattering vector: a plate in reflection; spindle: a turning capillary; beam: a cell \
             pressed along the beam",
        ),
        (_, "order") => ("highest order", "Even; more parameters the higher it is"),
        ("strain" | "harmonic_strain", "strain") => ("starts at Δd/d", "In all directions"),
        (_, "mixing") => (
            "Lorentzian share",
            "Of the width: 0 is Gaussian, 1 Lorentzian",
        ),
        ("size", "diameter") => ("starts at (Å)", "The same in all directions"),
        ("phase_shift", "cos_2theta") => ("also by cos 2θ", "true or false"),
        ("overall_displacement", "b") => ("starts at B (Å²)", ""),
        ("smallest_spacing" | "smallest_magnetic_spacing" | "smallest_satellite_spacing", "d") => {
            ("least d (Å)", "")
        }
        ("held_background", "iterations") => ("iterations", "With the background held"),
        ("least_measured", "share") => (
            "least share",
            "Of the profile that lies on measured points, from 0 to 1",
        ),
        ("extinction", "start") => ("starts at", "0 is none"),
        ("becker_coppens", "solution") => (
            "solution",
            "1974: the published fit, for comparison. 2026: exact for the same theory",
        ),
        ("becker_coppens", "distribution") => ("mosaic spread", "Of the secondary extinction"),
        ("becker_coppens", "part") => (
            "extinction",
            "primary: in crystallites, by the radius. type 1: by the mosaic spread. type 2: by the \
             radius, between crystallites. both: primary with secondary of either cause",
        ),
        ("becker_coppens", "radius") => ("radius (µm)", "Of the crystallites; not for type 1"),
        ("becker_coppens", "mosaic") => (
            "g (1/rad)",
            "The narrower the mosaic spread the larger; for type 1 and both",
        ),
        ("becker_coppens", "path") => (
            "path (mm)",
            "Mean way of the beam through the crystal, 3/2 of the radius of a sphere; not for \
             primary",
        ),
        ("turbostratic", "stacking") => ("stacked along", ""),
        ("turbostratic", "layers") => (
            "spacings in the cell",
            "The cell is that many layer spacings long and holds one layer",
        ),
        ("turbostratic", "broadening") => (
            "broadening (steps)",
            "Gaussian width in steps between the reflections of a rod; 0 without",
        ),
        ("mode_amplitudes", "names") => (
            "names",
            "With spaces between them; Q1 becomes <phase>/amplitude_Q1",
        ),
        ("single", "reflections") => (
            "h k l",
            "Several with a semicolon between them, or two columns pasted",
        ),
        ("single", "of_axis") => (
            "in µs or keV",
            "true for shifts and widths in the unit of the axis, false for degrees 2θ",
        ),
        ("single", "pulse") => ("rise and fall too", "true or false, over times of flight"),
        ("single", "sides") => (
            "FWHM and η too",
            "0 without, 1 for a pseudo-Voigt shape with η, 2 for the halves of a split one",
        ),
        (_, "only_listed") => (
            "only these",
            "true leaves the other reflections out of the pattern",
        ),
        _ => return None,
    };
    Some(Named { title, hint })
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeSet;

    use crate::mcp::view;

    use super::*;

    #[test]
    fn every_correction_that_is_offered_has_a_title_and_an_explanation() {
        let with_data = [
            "time_of_flight",
            "energy_dispersive",
            "pair_distribution",
            "intensities",
        ];
        for example in view::corrections() {
            if with_data.contains(&kind(&example)) {
                continue;
            }
            let named = named(&example).unwrap_or_else(|| panic!("{example}"));
            assert!(!named.hint.is_empty(), "{example}");
        }
    }

    #[test]
    fn the_entries_of_a_list_can_be_told_apart() {
        for example in view::corrections() {
            let Some((place, _)) = list(kind(&example)) else {
                continue;
            };
            let entries = example.pointer(place).and_then(Value::as_array).unwrap();
            for entry in entries {
                let is_law = entry.get("law").is_some();
                let is_of_kinds = is_law || entry.as_object().is_none_or(|own| own.len() == 1);
                assert_eq!(entry_kind(entry).is_some(), is_of_kinds, "{entry}");
            }
        }
    }

    #[test]
    fn a_menu_holds_every_example_once() {
        let examples = view::corrections();
        let shown = grouped(&examples);
        let count: usize = shown.iter().map(|(_, own)| own.len()).sum();
        assert_eq!(count, examples.len());
        let headings: BTreeSet<_> = shown.iter().map(|(heading, _)| heading).collect();
        assert_eq!(headings.len(), shown.len());
    }
}
