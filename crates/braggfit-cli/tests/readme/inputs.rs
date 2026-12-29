//! Blocks of TOML and pieces of it in the prose. Each is put into the least input that it can
//! stand in, which `braggfit params` and `braggfit calc` have to take.

use toml::{Table, Value};

use super::*;

/// What stands on a page, or of a block a part of it that no other block has; what replaces
/// signs there that are no values; and the input around it. `@` is its place in that, `@line`
/// takes the lines of a block one after the other and `@table` its tables. What the input leaves
/// out comes from [`complete`].
type Entry = (
    &'static str,
    &'static [(&'static str, &'static str)],
    &'static str,
);

const DATA: &str = "[data]\n@";
const INSTRUMENT: &str = "[instrument]\n@";
const PHASE: &str = "[[phase]]\n@";
const PLATE: &str = "[specimen.plate]\nmu_per_cm = 50.0\n[[phase]]\n@";
const TWO_LINES: &str = "[[instrument.line]]\nwavelength = 1.2\nweight = 1\n\
                         [[instrument.line]]\nwavelength = 1.21\nweight = 0.5\n@";
const BACKGROUND: &str = "[background]\n@";
const NO_POLYNOMIAL: &str = "[model]\nbackground_terms = 0\n[background]\n@";
const EXTRACTION: &str = "[[phase]]\nlebail = true\nextraction = { @ }";
const SIZE: &str = "[[phase]]\nsize = { diameter = 500, mixing = 1.0, extra = [@] }";
const DIRECTED: &str =
    "[[phase]]\ndirected_strain = { parts = [{ law = @, start = 1e-3 }], mixing = 0 }";
const FLIGHT: &str = "[data]\nfile = \"bank.dat\"\nsampling = { bin_width = 5.0 }\n[instrument]\n\
                      radiation = \"neutron\"\n[instrument.time_of_flight]\ntwo_theta = 152.9\n\
                      dif_c = 20752.1\npulse = \"back_to_back\"\nabsorption = @";
const HOLLOW: &str = "[data]\nfile = \"bank.dat\"\nsampling = { bin_width = 5.0 }\n[instrument]\n\
                      radiation = \"neutron\"\n[instrument.time_of_flight]\ntwo_theta = 152.9\n\
                      dif_c = 20752.1\npulse = \"back_to_back\"\n\
                      [instrument.time_of_flight.absorption.annulus]\nmu_r = 0.1\n\
                      per_angstrom = 0.1\ninner = 0.5\n@";
/// Words in the templates for what several of them have.
const SHORT: [(&str, &str); 7] = [
    (
        "MOMENT",
        "[instrument]\nradiation = \"neutron\"\n[[phase]]\nname = \"A\"\ncif = \"A.cif\"\n@\n\
                [phase.magnetic]\nwaves = [[0, 0, 0.5]]\n[[phase.magnetic.moments.atoms]]\n\
                name = \"Mn\"\nsite = \"Mn1\"\nmoments = [{ real = [0, 0, 3] }]\n\
                form_factor = { table = \"magnetic_form_factors.json\", ion = \"Mn3+\" }",
    ),
    (
        "ORBITAL",
        "ATOM\nmoments = [{ real = [0, 0, 3] }]\nform_factor = { orbitals =",
    ),
    (
        "FACTOR",
        "ATOM\nmoments = [{ real = [0, 0, 3] }]\n\
                form_factor = { table = \"magnetic_form_factors.json\", ion = \"Mn3+\" }",
    ),
    ("ATOM", ATOM),
    (
        "GOES_ROUND_ALONE",
        "[instrument]\nradiation = \"neutron\"\n[[phase]]\nname = \"A\"\ncif = \"A.cif\"\n\
                [phase.magnetic]\nwaves = [[0, 0, 0.31]]\n[[phase.magnetic.moments.atoms]]\n\
                name = \"Mn\"\nsite = \"Mn1\"\n\
                form_factor = { table = \"magnetic_form_factors.json\", ion = \"Mn3+\" }",
    ),
    (
        "GOES_ROUND",
        "[instrument]\nradiation = \"neutron\"\n[[phase]]\nname = \"A\"\ncif = \"A.cif\"\n\
                [phase.magnetic]\nwaves = [[0, 0, 0.31]]\n[[phase.magnetic.moments.atoms]]\n\
                name = \"Mn\"\nsite = \"Mn1\"\n\
                moments = [{ real = [3, 0, 0], imaginary = [0, 2, 0] }]\n\
                form_factor = { table = \"magnetic_form_factors.json\", ion = \"Mn3+\" }",
    ),
    (
        "FAULTS",
        "[[phase]]\nname = \"C\"\ncif = \"C.cif\"\nsymmetry = [\"x,y,z\"]\nfaults = { layers = \
                [{ name = \"A\", atoms = [\"C1\"] }], transitions = [{ from = \"A\", to = \"A\", \
                shift = [0.333, 0.667, 1] }], count =",
    ),
];
/// An atom Mn1 of the phase A, before its moments.
const ATOM: &str = "[instrument]\nradiation = \"neutron\"\n[[phase]]\nname = \"A\"\ncif = \"A.cif\"\n\
                    [phase.magnetic]\nwaves = [[0, 0, 0]]\n[[phase.magnetic.moments.atoms]]\n\
                    name = \"Mn\"\nsite = \"Mn1\"\n";

const BLOCKS: &[Entry] = &[
    (
        "\"LaB6/*/uiso\"",
        &[],
        "[instrument]\naxial = [0.02, 0.02]\n[[phase]]\nname = \"LaB6\"\ncif = \"LaB6.cif\"\n\
         [[phase]]\nname = \"CaF2\"\ncif = \"CaF2.cif\"\n@",
    ),
    (
        "[specimen.fixed_incidence]",
        &[],
        "@table\n[[phase]]\nname = \"ZnO\"\ncif = \"ZnO.cif\"\n[[phase]]\nname = \"Si\"\ncif = \"Si.cif\"",
    ),
    ("texture = {", &[], PLATE),
    ("file = \"banks.gss\"", &[], "@"),
    (
        "directed_strain = {",
        &[],
        "[specimen.plate]\nmu_per_cm = 50.0\n[[phase]]\n@line",
    ),
    (
        "\"-x,y+1/2,-z,-1\"",
        &[],
        "[instrument]\nradiation = \"neutron\"\n[[phase]]\nname = \"A\"\ncif = \"Mn1.cif\"\n@",
    ),
    (
        "\"-x,y+1/2,-z,-1\"",
        &[("# nuclear", "nuclear")],
        "[instrument]\nradiation = \"neutron\"\n[[phase]]\nname = \"A\"\ncif = \"Mn1.cif\"\n@",
    ),
    (
        "orbitals = {",
        &[],
        "ATOM\n@\nmoments = [{ real = [0, 0, 3] }]",
    ),
    (
        "free = [\"A/Mn/m*\"]",
        &[],
        "ATOM\nform_factor = { table = \"magnetic_form_factors.json\", ion = \"Mn3+\" }\n\
         moments = [{ real = [0, 0, 3] }]\n@",
    ),
    (
        "cif = \"a.mcif\"",
        &[],
        "[instrument]\nradiation = \"neutron\"\n@",
    ),
    (
        "wave = [0, 0, 0.31]",
        &[],
        "[instrument]\nradiation = \"neutron\"\n[[phase]]\nname = \"g\"\ncif = \"Pb1.cif\"\nsymmetry = [\"-x,1/2+y,1/2-z\"]\n@",
    ),
    (
        "further_waves = ",
        &[],
        "[instrument]\nradiation = \"neutron\"\n[[phase]]\nname = \"g\"\ncif = \"Pb1.cif\"\nlebail = true\nsymmetry = [\"-x,1/2+y,1/2-z\"]\n@",
    ),
    ("[data.intensities]", &[], "@"),
    (
        "[data.intensities]",
        &[("twins", "# twins"), ("# kind", "kind")],
        "[instrument]\npolarization = 0.5\n@",
    ),
    ("[data.intensities]", &[("# phase", "phase")], "@"),
    ("[data.intensities]", &[("# half", "half")], "@"),
    ("[data.intensities]", &[("# min_over", "min_over")], "@"),
    (
        "[data.intensities]",
        &[
            ("twins", "# twins"),
            ("# flipping", "flipping"),
            ("weighting", "# weighting"),
        ],
        "FACTOR\n@",
    ),
    (
        "[data.intensities]",
        &[
            ("twins", "# twins"),
            ("crystal.hkl", "partial.int"),
            ("\"hklf4\"", "\"fullprof\""),
            ("# partial", "partial"),
        ],
        "@",
    ),
    (
        "[data.intensities]",
        &[
            ("crystal.hkl", "white.int"),
            ("\"hklf4\"", "\"white\""),
            ("# transmission", "transmission"),
        ],
        "@",
    ),
    (
        "faults = {",
        &[],
        "[[phase]]\nname = \"C\"\ncif = \"C.cif\"\n@",
    ),
    ("[[body]]", &[], "@"),
    (
        "[[restraint]]",
        &[],
        "[[phase]]\nname = \"A\"\ncif = \"shared.cif\"\n@",
    ),
    (
        "[[pattern]]",
        &[],
        "[[phase]]\nname = \"PbSO4\"\ncif = \"PbSO4.cif\"\n@",
    ),
    (
        "[instrument.shape.instrument]",
        &[
            ("[instrument", "# [instrument"),
            ("name = \"thompson", "# name = \"thompson"),
            ("left ", "# left "),
            ("right ", "# right "),
        ],
        INSTRUMENT,
    ),
    (
        "[instrument.shape.instrument]",
        &[("shape = {", "# shape = {")],
        "@",
    ),
    ("[instrument.time_of_flight]", &[], "@"),
    ("[instrument.energy_dispersive]", &[], "@"),
    (
        "[data.pair_distribution]",
        &[],
        "[[phase]]\nname = \"NaCl\"\ncif = \"NaCl.cif\"\n@",
    ),
    ("file = \"unknown.xy\"", &[], "@"),
    (
        "[[search.beside]]",
        &[],
        "[[phase]]\nname = \"PbSO4\"\ncif = \"PbSO4.cif\"\n[[pattern]]\nname = \"neutrons\"\n[pattern.data]\nfile = \"data.xye\"\nsampling = \"point\"\n[pattern.instrument]\nwavelength = 1.54\nradiation = \"neutron\"\n[[pattern]]\nname = \"x-rays\"\n[pattern.data]\nfile = \"data.xye\"\n\
         sampling = \"point\"\n[pattern.instrument]\nwavelength = 1.54\npolarization = 0.5\n@",
    ),
    (
        "[search.moments]",
        &[],
        "[instrument]\nradiation = \"neutron\"\n[[phase]]\nname = \"A\"\ncif = \"A.cif\"\n\
         [phase.magnetic]\nwaves = [[0, 0, 0.25]]\n[[phase.magnetic.moments.atoms]]\n\
         name = \"Mn\"\nsite = \"Mn1\"\nmoments = [{ real = [1, 0, 1], imaginary = [1, 0, 1] }]\n\
         form_factor = { table = \"magnetic_form_factors.json\", ion = \"Mn3+\" }\n@",
    ),
    (
        "[search.waves]",
        &[],
        "[instrument]\nradiation = \"neutron\"\n[[phase]]\nname = \"A\"\ncif = \"A.cif\"\n\
         [phase.modulated]\nwave = [0, 0, 0.31]\noperations = [\"x1,x2,x3,x4\"]\n\
         period = { incommensurate = { order = 1 } }\n[[phase.modulated.atoms]]\nsite = \"Mn1\"\n\
         position = [{ cosine = [0, 0, 0], sine = [0, 0, 0] }]\n@",
    ),
    (
        "moments = { atoms = true }",
        &[],
        "[instrument]\nradiation = \"neutron\"\n[[phase]]\nname = \"A\"\ncif = \"A.cif\"\n\
         [phase.magnetic]\nwaves = [[0, 0, 0.25]]\n[[phase.magnetic.moments.atoms]]\n\
         name = \"Mn\"\nsite = \"Mn1\"\nmoments = [{ real = [1, 0, 1], imaginary = [1, 0, 1] }]\n\
         form_factor = { table = \"magnetic_form_factors.json\", ion = \"Mn3+\" }\n@",
    ),
    (
        "[[search.contacts]]",
        &[(r#""C1", "C2", "C3", "C4""#, r#""Pb", "O1", "S", "O2""#)],
        "[[phase]]\nname = \"A\"\ncif = \"alone.cif\"\n[[body]]\nname = \"so4\"\n\
         atoms = [\"S\", \"O1\", \"O2\", \"O3\"]\ncentre = \"S\"\n\
         z_matrix = [{}, { distance = 1.5 }, { distance = 1.5, angle = 109, to = [0] }, \
         { distance = 1.5, angle = 109, torsion = 120, to = [0, 1, 2] }]\n\
         angles = [10, 20, 30]\n@",
    ),
];

const PIECES: &[Entry] = &[
    (
        "\"PbSO4/O1/x\" = { tie = \"0.32 + 0.7 * {PbSO4/amplitude_Q1}\" }",
        &[],
        "[[phase]]\nname = \"PbSO4\"\ncif = \"PbSO4.cif\"\namplitudes = [\"Q1\"]\n[parameters]\n@",
    ),
    ("least = 0", &[], "[background]\n@"),
    ("held = 3", &[], "[background]\n@"),
    (
        "magnetic_domains = [{ rotation = [[1, 0, 0], [0, -1, 0], [0, 0, -1]] }, { rotation = [[1, 0, 0], [0, 1, 0], [0, 0, 1]], conjugate = true }]",
        &[],
        "[data]\nfile = \"columns.hkl\"\n[data.intensities]\nformat = \"columns\"\nMOMENT",
    ),
    (
        "angle = 60",
        &[],
        "[data]\nfile = \"columns.hkl\"\n[data.intensities]\nformat = \"columns\"\nkind = \"powder\"\n\
         flipping = { field = [0, 0, 1], @ }\n[instrument]\nradiation = \"neutron\"\n[[phase]]\n\
         name = \"A\"\ncif = \"A.cif\"\n[phase.magnetic]\nwaves = [[0, 0, 0]]\n\
         [[phase.magnetic.moments.atoms]]\nname = \"Mn\"\nsite = \"Mn1\"\n\
         moments = [{ real = [0, 0, 3] }]\n\
         form_factor = { table = \"magnetic_form_factors.json\", ion = \"Mn3+\" }",
    ),
    (
        "twin_fields = [[0, 1, 0]]",
        &[],
        "[data]\nfile = \"domains.hkl\"\n[data.intensities]\nformat = \"columns\"\n\
         flipping = { field = [0, 0, 1], @ }\n[instrument]\nradiation = \"neutron\"\n[[phase]]\n\
         name = \"A\"\ncif = \"A.cif\"\n[phase.magnetic]\nwaves = [[0, 0, 0]]\n\
         [[phase.magnetic.moments.atoms]]\nname = \"Mn\"\nsite = \"Mn1\"\n\
         moments = [{ real = [0, 0, 3] }]\n\
         form_factor = { table = \"magnetic_form_factors.json\", ion = \"Mn3+\" }",
    ),
    (
        "turns_atoms = true",
        &[],
        "[data]\nfile = \"columns.hkl\"\n[data.intensities]\nformat = \"columns\"\n[instrument]\n\
         radiation = \"neutron\"\n[[phase]]\nname = \"A\"\ncif = \"A.cif\"\n\
         magnetic_domains = [{ rotation = [[1, 0, 0], [0, 1, 0], [0, 0, 1]], @ }]\n\
         [phase.magnetic]\nwaves = [[0, 0, 0.5]]\n[[phase.magnetic.moments.atoms]]\n\
         name = \"Mn\"\nsite = \"Mn1\"\nmoments = [{ real = [0, 0, 3] }]\n\
         form_factor = { table = \"magnetic_form_factors.json\", ion = \"Mn3+\" }",
    ),
    (
        "domains = […]",
        &[("…", "[[[1, 0], [0, 0], [0, 0]]]")],
        "[data]\nfile = \"columns.hkl\"\n[data.intensities]\nformat = \"columns\"\n[instrument]\n\
         radiation = \"neutron\"\n[[phase]]\nname = \"A\"\ncif = \"A.cif\"\n\
         magnetic_domains = [{ amplitudes = 1 }]\n\
         [phase.magnetic]\nwaves = [[0, 0, 0]]\n[[phase.magnetic.moments.modes]]\nname = \"Mn\"\n\
         site = \"Mn1\"\nimages = [\"x,y,z\"]\n\
         form_factor = { table = \"magnetic_form_factors.json\", ion = \"Mn3+\" }\n\
         modes = [{ amplitudes = [[[0, 0], [0, 0], [1, 0]]], real = 1, @ }]",
    ),
    (
        "{ amplitudes = 1 }",
        &[],
        "[data]\nfile = \"columns.hkl\"\n[data.intensities]\nformat = \"columns\"\n[instrument]\n\
         radiation = \"neutron\"\n[[phase]]\nname = \"A\"\ncif = \"A.cif\"\n\
         magnetic_domains = [@]\n\
         [phase.magnetic]\nwaves = [[0, 0, 0]]\n[[phase.magnetic.moments.modes]]\nname = \"Mn\"\n\
         site = \"Mn1\"\nimages = [\"x,y,z\"]\n\
         form_factor = { table = \"magnetic_form_factors.json\", ion = \"Mn3+\" }\n\
         modes = [{ amplitudes = [[[0, 0], [0, 0], [1, 0]]], real = 1, domains = [[[[1, 0], [0, 0], [0, 0]]]] }]",
    ),
    ("{ bin_width = 0.010 }", &[], "[data]\nsampling = @"),
    ("frame = 3", &[], ""),
    ("excluded = [[20.0, 21.5], [35.2, 35.6]]", &[], DATA),
    (
        "satellites = [[1, 0], [0, 1]]",
        &[],
        "[instrument]\nradiation = \"neutron\"\n[[phase]]\nname = \"g\"\ncif = \"Pb1.cif\"\nlebail = true\nsymmetry = [\"-x,1/2+y,1/2-z\"]\n\
         [phase.modulated]\nwave = [0, 0, 0.31]\nfurther_waves = [[0.23, 0, 0]]\n\
         operations = [\"-x1,1/2+x2,1/2-x3,-x4,-x5,1\"]\n\
         period = { incommensurate = { order = 2 } }\n@",
    ),
    (
        "along = [1, 1]",
        &[],
        "[instrument]\nradiation = \"neutron\"\n[[phase]]\nname = \"g\"\ncif = \"Pb1.cif\"\nsymmetry = [\"-x,1/2+y,1/2-z\"]\n\
         [phase.modulated]\nwave = [0, 0, 0.31]\nfurther_waves = [[0.23, 0, 0]]\n\
         operations = [\"-x1,1/2+x2,1/2-x3,-x4,-x5,1\"]\n\
         period = { incommensurate = { order = 2 } }\n\
         [[phase.modulated.atoms]]\nsite = \"Pb1\"\n\
         [phase.modulated.atoms.crenel]\ncentre = 0.3\nwidth = 0.7\n@",
    ),
    ("smallest_d = 1.5", &[], DATA),
    ("least_measured = 0.95", &[], DATA),
    (
        "smallest_d = { name = 2.14 }",
        &[],
        "[data]\n@\n[[phase]]\nname = \"name\"\ncif = \"PbSO4.cif\"",
    ),
    (
        "\"g/O2/uiso\" = { min = -0.02 }",
        &[],
        "[[phase]]\nname = \"g\"\ncif = \"PbSO4.cif\"\n[parameters]\n@",
    ),
    ("anomalous = \"table\"", &[], PHASE),
    (
        "anomalous = { Pb1 = [-4.0, 8.5] }",
        &[],
        "[[phase]]\ncif = \"Pb1.cif\"\n@",
    ),
    ("mu_r = 0.7", &[], "[specimen.capillary]\n@"),
    ("offset = true", &[], "[specimen.capillary]\nmu_r = 0.7\n@"),
    (
        "offset = true",
        &[],
        "[specimen.transmission]\nmu_t = 0.7\n@",
    ),
    (
        "offset = true",
        &[],
        "[specimen.fixed_incidence]\nincidence = 5\n@",
    ),
    ("refine_wavelength = true", &[], INSTRUMENT),
    ("own_wavelength = true", &[], TWO_LINES),
    ("own_widths = true", &[], TWO_LINES),
    ("own_widths = true", &[], PHASE),
    ("own_ratio = true", &[], TWO_LINES),
    ("mu_per_cm = 50.0", &[], "[specimen.plate]\n@"),
    (
        "thickness_mm = 0.2",
        &[],
        "[specimen.plate]\nmu_per_cm = 50.0\n@",
    ),
    (
        "roughness = [0.4, 0.1]",
        &[],
        "[specimen.plate]\nmu_per_cm = 50.0\n@",
    ),
    (
        "roughness = { c = 0.8, tau = 0.02 }",
        &[],
        "[specimen.plate]\nmu_per_cm = 50.0\n@",
    ),
    ("variable_slit = true", &[], INSTRUMENT),
    ("overflow_below = 20", &[], INSTRUMENT),
    ("lorentz = \"corrected\"", &[], INSTRUMENT),
    ("lorentz = \"in_plane\"", &[], INSTRUMENT),
    (
        "{ monochromator = 26.6, mosaic = 1.0 }",
        &[],
        "[instrument]\npolarization = @",
    ),
    ("texture_order = 6", &[], PLATE),
    (
        "{ order = 6, axis = \"scattering_vector\" }",
        &[],
        "[[phase]]\ntexture_order = @",
    ),
    (
        "intensity_curve = { points = [[10, 1], [90, 0.9]] }",
        &[],
        INSTRUMENT,
    ),
    (
        "polynomial = [c₁, c₂, …]",
        &[("c₁, c₂, …", "1, 0.1")],
        "[instrument]\nintensity_curve = { @ }",
    ),
    (
        "maxwellian = [c₁, c₂, c₃, …]",
        &[("c₁, c₂, c₃, …", "1, 0.1, 0.1")],
        "[instrument]\nintensity_curve = { @ }",
    ),
    (
        "mu_per_cm = 80.0",
        &[],
        "[specimen.plate]\nmu_per_cm = 50.0\nthickness_mm = 0.2\n[[instrument.line]]\nwavelength = 1.2\nweight = 1\n[[instrument.line]]\nwavelength = 1.21\nweight = 0.5\n@",
    ),
    (
        "mu_r = 0.4",
        &[],
        "[specimen.capillary]\nmu_r = 0.3\n[[instrument.line]]\nwavelength = 1.2\nweight = 1\n[[instrument.line]]\nwavelength = 1.21\nweight = 0.5\n@",
    ),
    (
        "shape = { name = \"pearson_vii\", m = [2.0, 0, 0] }",
        &[],
        INSTRUMENT,
    ),
    (
        "shape = { name = \"pearson_vii\", m = [2.0, 0, 0] }",
        &[],
        PHASE,
    ),
    (
        "shapes.<phase> = { … }",
        &[("<phase>", "PbSO4"), ("…", "name = \"gaussian\"")],
        "[[pattern]]\nname = \"n\"\n@\n[pattern.data]\nfile = \"neutrons.xye\"\nsampling = \"point\"\n[pattern.instrument]\nwavelength = 1.9\nradiation = \"neutron\"",
    ),
    (
        "broadening.<phase> = { harmonic_strain = { start = 1e-3, order = 4, mixing = 0 } }",
        &[("<phase>", "PbSO4")],
        "[[pattern]]\nname = \"n\"\n@\n[pattern.data]\nfile = \"neutrons.xye\"\nsampling = \"point\"\n[pattern.instrument]\nwavelength = 1.9\nradiation = \"neutron\"",
    ),
    (
        "form_factors.<phase> = { … }",
        &[
            ("<phase>", "PbSO4"),
            ("…", "S = { table = [[0, 16], [2, 1]] }"),
        ],
        "[[pattern]]\nname = \"n\"\n@\n[pattern.data]\nfile = \"neutrons.xye\"\nsampling = \"point\"\n[pattern.instrument]\nwavelength = 1.5\nradiation = \"xray\"\npolarization = 0.5",
    ),
    (
        "lengths.<phase> = { … }",
        &[("<phase>", "PbSO4"), ("…", "Pb = 9.5")],
        "[[pattern]]\nname = \"n\"\n@\n[pattern.data]\nfile = \"neutrons.xye\"\nsampling = \"point\"\n[pattern.instrument]\nwavelength = 1.9\nradiation = \"neutron\"",
    ),
    (
        "eta = [0.5, 0]",
        &[],
        "[instrument]\nshape = { name = \"pseudo_voigt\", @ }",
    ),
    (
        "m = [2, 0, 0]",
        &[],
        "[instrument]\nshape = { name = \"pearson_vii\", @ }",
    ),
    (
        "eta_right = [0.5, 0]",
        &[],
        "[instrument]\nshape = { name = \"split_pseudo_voigt\", @ }",
    ),
    (
        "wider = [0, 0, 0]",
        &[],
        "[instrument]\nshape = { name = \"split_pseudo_voigt\", @ }",
    ),
    (
        "angles = [30, 90], table = [[-3, 0, 0], …, [0, 1, 0.98], …, [3, 0, 0]]",
        &[(" …,", "")],
        "[instrument]\nshape = { name = \"numerical\", @ }",
    ),
    (
        "asymmetry = [-0.05, 0, 0, 0]",
        &[],
        "[instrument]\nshape = { name = \"pseudo_voigt\", @ }",
    ),
    (
        "axial = true",
        &[],
        "[instrument]\naxial = [0.02, 0.02]\n[[phase]]\nshape = { name = \"pseudo_voigt\", @ }",
    ),
    (
        "axial = [0.02, 0.01]",
        &[],
        "[[phase]]\nshape = { name = \"pseudo_voigt\", @ }",
    ),
    ("march = { direction = [0, 0, 1], r = 0.8 }", &[], PLATE),
    (
        "axis = \"scattering_vector\"",
        &[],
        "[[phase]]\nmarch = { direction = [0, 0, 1], r = 0.8, @ }",
    ),
    (
        "axis = \"beam\"",
        &[],
        "[[phase]]\nmarch = { direction = [0, 0, 1], r = 0.8, @ }",
    ),
    (
        "density = \"exponential\"",
        &[],
        "[specimen.plate]\nmu_per_cm = 50.0\n[[phase]]\n\
         texture = { @, parts = [{ direction = [0, 0, 1], coefficient = -0.8, share = 0.6 }] }",
    ),
    (
        "reflection_factors = { name = \"known.hkl\" }",
        &[],
        "[data]\n@\n[[phase]]\nname = \"name\"\ncif = \"PbSO4.cif\"",
    ),
    (
        "{ name = [[0, 0, 1, 0.8]] }",
        &[],
        "[data]\nreflection_factors = @\n[[phase]]\nname = \"name\"\ncif = \"LaB6.cif\"",
    ),
    (
        "{ name = { list = \"known.hkl\", only_listed = true } }",
        &[],
        "[data]\nreflection_factors = @\n[[phase]]\nname = \"name\"\ncif = \"PbSO4.cif\"",
    ),
    (
        "turbostratic = { stacking = \"c\", layers = 15 }",
        &[],
        "[[phase]]\ncif = \"layers.cif\"\n@",
    ),
    (
        "broadening = 2",
        &[],
        "[[phase]]\ncif = \"layers.cif\"\nturbostratic = { stacking = \"c\", layers = 15, @ }",
    ),
    (
        "diameters = { NaCl = { mean = 50, degree = 4 } }",
        &[],
        "[[phase]]\nname = \"NaCl\"\ncif = \"NaCl.cif\"\n[data.pair_distribution]\n@",
    ),
    (
        "thicknesses = { clay = 20 }",
        &[],
        "[[phase]]\nname = \"clay\"\ncif = \"NaCl.cif\"\n[data.pair_distribution]\n@",
    ),
    (
        "molecules = { urea = \"all\" }",
        &[],
        "[[phase]]\nname = \"urea\"\ncif = \"NaCl.cif\"\n[data.pair_distribution]\n@",
    ),
    (
        "{ urea = [[\"C1\", \"O1\", \"N1 -x,-y,z\"]] }",
        &[("C1", "Na"), ("O1", "Cl"), ("N1", "Na")],
        "[[phase]]\nname = \"urea\"\ncif = \"NaCl.cif\"\n[data.pair_distribution]\nmolecules = @",
    ),
    (
        "exponential = true",
        &[],
        "[data.pair_distribution]\nwithin = 3\n@",
    ),
    (
        "shape = { harmonics = 4 }",
        &[],
        "[[phase]]\nsize = { diameter = 500, mixing = 1.0, @ }",
    ),
    ("{ platelet = [0, 0, 1] }", &[], SIZE),
    ("{ needle = [0, 0, 1] }", &[], SIZE),
    (
        "{ rule = { coefficients = [1, -1, 0], modulus = 3, remainder = 1 } }",
        &[],
        SIZE,
    ),
    (
        "{ listed = { coefficients = [0, 0, 1], modulus = 2, remainder = 1 } }",
        &[],
        SIZE,
    ),
    (
        "signs = [1, 0, -1]",
        &[],
        "[[phase]]\nsize = { diameter = 500, mixing = 1.0, extra = [{ listed = { coefficients = [0, 0, 1], modulus = 2, remainder = 1, @ } }] }",
    ),
    ("form = 2", &[], "[[phase]]\nshifts = [{ @ }]"),
    (
        "{ listed = { coefficients = [0, 1, 0], modulus = 3, remainder = 1 } }",
        &[],
        "[[phase]]\nshifts = [@]",
    ),
    (
        "{ listed_form = [1, 1, 1, 0, 0, 0] }",
        &[],
        "[[phase]]\nshifts = [@]",
    ),
    ("{ stretch = [1, 1, 0] }", &[], DIRECTED),
    ("{ cosine = [0, 0, 1] }", &[], DIRECTED),
    ("single = [[1, 0, 1], [2, 0, -1]]", &[], PHASE),
    (
        "solution = \"1974\"",
        &[],
        "[[phase]]\nbecker_coppens = { @, part = \"both\", radius = 2, mosaic = 500, path = 1.5 }",
    ),
    (
        "solution = \"2026\"",
        &[],
        "[[phase]]\nbecker_coppens = { @, part = \"primary\", radius = 2 }",
    ),
    (
        "model = \"empirical\"",
        &[],
        "[[phase]]\nextinction = { @, start = 0.01 }",
    ),
    (
        "model = \"sabine\"",
        &[],
        "[[phase]]\nextinction = { @, start = 0.01 }",
    ),
    (
        "model = \"anisotropic\"",
        &[],
        "[data]\nfile = \"crystal.hkl\"\n[data.intensities]\nformat = \"hklf4\"\n\
         [[phase]]\nextinction = { @, start = 0.01 }",
    ),
    (
        "resolution = { file = \"instrument.irf\", res = 1 }",
        &[],
        INSTRUMENT,
    ),
    (
        "res = 5",
        &[],
        "[data]\nfile = \"bank.dat\"\nsampling = { bin_width = 5.0 }\n[instrument]\nradiation = \"neutron\"\n\
         resolution = { file = \"flight.irf\", @ }\n[instrument.time_of_flight]\ntwo_theta = 152.9\n\
         dif_c = 20752.1\npulse = \"back_to_back\"",
    ),
    (
        "calibration = true",
        &[],
        "[data]\nfile = \"bank.dat\"\nsampling = { bin_width = 5.0 }\n[instrument]\nradiation = \"neutron\"\n\
         resolution = { file = \"flight.irf\", res = 5, @ }\n[instrument.time_of_flight]\ntwo_theta = 152.9\n\
         dif_c = 20752.1\npulse = \"back_to_back\"",
    ),
    (
        "res = 6",
        &[],
        "[data]\nfile = \"bank.dat\"\nsampling = { bin_width = 5.0 }\n[instrument]\nradiation = \"neutron\"\n\
         resolution = { file = \"crossed.irf\", @ }\n[instrument.time_of_flight]\ntwo_theta = 152.9\n\
         dif_c = 20752.1\npulse = \"crossover\"",
    ),
    (
        "wavelengths = [λ1, λ2]",
        &[("λ1, λ2", "1.2, 1.21")],
        "[[instrument.line]]\nwavelength = 1.2\nweight = 1\n[[instrument.line]]\nwavelength = 1.21\nweight = 0.5\n\
         [instrument]\nresolution = { file = \"instrument.irf\", res = 1, @ }",
    ),
    (
        "points = [[2θ, height], …]",
        &[("[2θ, height], …", "[10, 5], [60, 4]")],
        BACKGROUND,
    ),
    (
        "interpolation = \"linear\"",
        &[],
        "[background]\npoints = [[10, 5], [60, 4]]\n@",
    ),
    ("distances = [1.6]", &[], BACKGROUND),
    ("filter = 400", &[], BACKGROUND),
    ("find_points = 15", &[], NO_POLYNOMIAL),
    (
        "find_points = { points = 30, threshold = 0.05 }",
        &[],
        NO_POLYNOMIAL,
    ),
    (
        "peaks = [{ position = 40, area = 500, fwhm = 8, eta = 0.5 }]",
        &[],
        BACKGROUND,
    ),
    ("inverse = { at = 10, terms = 3 }", &[], BACKGROUND),
    (
        "own_line_widths = [2]",
        &[],
        "[[instrument.line]]\nwavelength = 1.2\nweight = 1\n[[instrument.line]]\nwavelength = 1.21\nweight = 0.5\n[[phase]]\n@",
    ),
    ("anisotropic = [\"*\"]", &[], PHASE),
    (
        "symmetry = [\"C\", \"-x,-y,-z\", \"x,-y,z+1/2\"]",
        &[],
        "[[phase]]\ncif = \"Mn1.cif\"\n@",
    ),
    (
        "intensities = { path = \"h.int\", amount = \"area\" }",
        &[],
        PHASE,
    ),
    (
        "intensities = { path = \"powder.int\", amount = \"strength\" }",
        &[("powder.int", "h.int")],
        PHASE,
    ),
    (
        "intensities.<phase> = { … }",
        &[
            ("<phase>", "PbSO4"),
            ("…", "path = \"h.int\", amount = \"area\""),
        ],
        "[[pattern]]\nname = \"n\"\n@\n[pattern.data]\nfile = \"neutrons.xye\"\nsampling = \"point\"\n[pattern.instrument]\nwavelength = 1.9\nradiation = \"neutron\"",
    ),
    ("lebail = true", &[], PHASE),
    (
        "moments = { atoms = [] }",
        &[],
        "[[phase]]\nlebail = true\n[phase.magnetic]\nwaves = [[0, 0, 0.5]]\n@",
    ),
    (
        "extraction = { region = [20, 60], only = \"satellites\", held = \"known.hkl\", overlap = { within = 0.3, spread = 1.4 } }",
        &[],
        "[[phase]]\nlebail = true\n@\n[phase.magnetic]\nwaves = [[0, 0, 0.5]]\nmoments = { atoms = [] }",
    ),
    ("listed = \"take.hkl\"", &[], EXTRACTION),
    ("listed = [[1, 0, 0]]", &[], EXTRACTION),
    ("start = \"start.hkl\"", &[], EXTRACTION),
    ("start = [[3, 3, 3, 1.0], [5, 1, 1, 3.0]]", &[], EXTRACTION),
    ("overlap = { within = 0.1, weight = 1.0 }", &[], EXTRACTION),
    (
        "form_factor = { table = [[0, 1], [0.05, 0.99], …], ion = \"Mn3+\" }",
        &[("…", "[2, 0.01]")],
        "ATOM\nmoments = [{ real = [0, 0, 3] }]\n@",
    ),
    (
        "multipoles = { table = \"…\", ion = \"Mn3+\", orders = [2, 4] }",
        &[("…", "magnetic_form_factors.json")],
        "FACTOR\n@",
    ),
    (
        "{ isotropic = { table = \"…\", ion = \"Mn3+\", orders = [2] } }",
        &[("…", "magnetic_form_factors.json")],
        "FACTOR\nmultipoles = [@]",
    ),
    (
        "{ slater = { order = 3, power = 4, zeta = 8 } }",
        &[],
        "FACTOR\nmultipoles = [@]",
    ),
    (
        "form_factor = { slater = { power = 4, zeta = 8 } }",
        &[],
        "ATOM\nmoments = [{ real = [0, 0, 3] }]\n@",
    ),
    (
        "{ table = \"…\", ion = \"…\" }",
        &[(
            "\"…\", ion = \"…\"",
            "\"magnetic_form_factors.json\", ion = \"Mn3+\"",
        )],
        "ORBITAL { degree = 2, radial = @, coefficients = [{ m = 0, real = 1 }], axes = [[0, 0, 1], [1, 0, 0]] } }",
    ),
    (
        "{ hydrogen = { shell, zeta } }",
        &[("shell, zeta", "shell = 3, zeta = 8")],
        "ORBITAL { degree = 2, radial = @, coefficients = [{ m = 0, real = 1 }], axes = [[0, 0, 1], [1, 0, 0]] } }",
    ),
    (
        "{ slater = { power, zeta } }",
        &[("power, zeta", "power = 4, zeta = 8")],
        "ORBITAL { degree = 2, radial = @, coefficients = [{ m = 0, real = 1 }], axes = [[0, 0, 1], [1, 0, 0]] } }",
    ),
    (
        "axes = [\"O1\", \"O2\"]",
        &[("O1", "Mn1 x,y,z+1"), ("O2", "Mn1")],
        "ORBITAL { degree = 2, radial = { hydrogen = { shell = 3, zeta = 8 } }, \
         coefficients = [{ m = 0, real = 1 }], @ } }",
    ),
    (
        "axes = [\"O1 x,y,z+1\", \"O2\"]",
        &[("O1", "Mn1"), ("O2", "Mn1")],
        "ORBITAL { degree = 2, radial = { hydrogen = { shell = 3, zeta = 8 } }, \
         coefficients = [{ m = 0, real = 1 }], @ } }",
    ),
    (
        "s = { radial = …, real = 0.2 }",
        &[("…", "{ hydrogen = { shell = 4, zeta = 5 } }")],
        "ORBITAL { degree = 2, radial = { hydrogen = { shell = 3, zeta = 8 } }, \
         coefficients = [{ m = 0, real = 1 }], axes = [[0, 0, 1], [1, 0, 0]], @ } }",
    ),
    (
        "real = { size = 3.8, theta = 90, phi = 30 }",
        &[],
        "ATOM\nmoments = [{ @ }]\nform_factor = { table = \"magnetic_form_factors.json\", ion = \"Mn3+\" }",
    ),
    ("spherical = true", &[], "FACTOR\n@"),
    ("form = \"spherical\"", &[], "FACTOR\n@"),
    ("form = \"helix\"", &[], "GOES_ROUND\n@"),
    (
        "moments = [{ size = 3, isize = 2, theta = 60, phi = 30, chi = 0 }]",
        &[],
        "GOES_ROUND_ALONE\n@",
    ),
    (
        "modes = [{ amplitudes = […], real = 1 }]",
        &[("…", "[[0, 0], [0, 0], [1, 0]]")],
        "[instrument]\nradiation = \"neutron\"\n[[phase]]\nname = \"A\"\ncif = \"A.cif\"\n\
         [phase.magnetic]\nwaves = [[0, 0, 0]]\n[[phase.magnetic.moments.modes]]\nname = \"Mn\"\n\
         site = \"Mn1\"\nimages = [\"x,y,z\"]\n\
         form_factor = { table = \"magnetic_form_factors.json\", ion = \"Mn3+\" }\n@",
    ),
    ("magnetic_widths = true", &[], "MOMENT"),
    ("satellite_widths = true", &[], "MOMENT"),
    (
        "nuclear = false",
        &[],
        "[instrument]\nradiation = \"neutron\"\n[[phase]]\nname = \"A\"\ncif = \"A.cif\"\n\
         [phase.magnetic]\n@\nwaves = [[0, 0, 0]]\n[[phase.magnetic.moments.atoms]]\n\
         name = \"Mn\"\nsite = \"Mn1\"\nmoments = [{ real = [0, 0, 3] }]\n\
         form_factor = { table = \"magnetic_form_factors.json\", ion = \"Mn3+\" }",
    ),
    (
        "weighting = \"unit\"",
        &[],
        "[data]\nfile = \"counts.xy\"\n@",
    ),
    (
        "format = \"fullprof\"",
        &[],
        "[data]\nfile = \"fullprof.int\"\n[data.intensities]\n@",
    ),
    (
        "format = \"columns\"",
        &[],
        "[data]\nfile = \"columns.hkl\"\n[data.intensities]\n@",
    ),
    (
        "O1 = { gaussians = { terms = [[a, b], …], constant = c } }",
        &[
            ("[a, b], …", "[5, 10], [2, 3]"),
            ("constant = c", "constant = 1"),
        ],
        "[[phase]]\nform_factors = { @ }",
    ),
    (
        "O1 = { table = [[s, f₀], …] }",
        &[("[s, f₀], …", "[0, 8], [0.5, 3], [2, 0.5]")],
        "[[phase]]\nform_factors = { @ }",
    ),
    (
        "radiation = \"electron\"",
        &[],
        "[data]\nfile = \"crystal.hkl\"\n[data.intensities]\nformat = \"hklf4\"\n[instrument]\nwavelength = 0.0251\n@",
    ),
    (
        "shells = { C1 = { radius = 3.55, order = 10 } }",
        &[],
        "[[phase]]\ncif = \"C.cif\"\n@",
    ),
    (
        "C1 = { ball = { radius = 3.5 } }",
        &[],
        "[[phase]]\ncif = \"C.cif\"\nshells = { @ }",
    ),
    (
        "{ ellipsoid = { radii = [3, 4, 5], z = [0, 0, 1], x = [1, 0, 0] } }",
        &[],
        "[[phase]]\ncif = \"C.cif\"\nshells = { C1 = @ }",
    ),
    (
        "{ cylinder = { radii = [3, 4], length = 10, z = …, x = … } }",
        &[("z = …, x = …", "z = [0, 0, 1], x = [1, 0, 0]")],
        "[[phase]]\ncif = \"C.cif\"\nshells = { C1 = @ }",
    ),
    (
        "{ thinning_ball = { radius = 3.5 } }",
        &[],
        "[[phase]]\ncif = \"C.cif\"\nshells = { C1 = @ }",
    ),
    ("{ mean = n }", &[("n }", "40 }")], "FAULTS @ }"),
    ("{ exactly = n }", &[("n }", "20 }")], "FAULTS @ }"),
    (
        "{ layers = [\"A\", \"B\", \"A\"] }",
        &[("\"B\"", "\"A\"")],
        "FAULTS @ }",
    ),
    ("width = [120, 80]", &[], "FAULTS \"infinite\", @ }"),
    (
        "texture = { axis = \"spindle\", march = 0.8 }",
        &[],
        "FAULTS \"infinite\", @ }",
    ),
    (
        "average = { cycle = [1, 1, 1], group = \"R -3 m\" }",
        &[],
        "FAULTS \"infinite\", @ }",
    ),
    (
        "average = { cell = [2.5, 2.5, 6.1, 90, 90, 120], group = \"R -3 m\" }",
        &[],
        "FAULTS \"infinite\", @ }",
    ),
    ("{ transitions = [1, 1, 2] }", &[("2]", "1]")], "FAULTS @ }"),
    (
        "z_matrix = [{}, { distance = 1.5 }, { distance = 1.5, angle = 109, to = [0] }, { distance = 1.5, angle = 109, torsion = 120, to = [0, 1, 2] }]",
        &[],
        "[[body]]\nname = \"so4\"\natoms = [\"S\", \"O1\", \"O2\", \"O3\"]\ncentre = \"S\"\n@",
    ),
    (
        "uiso = { O1 = 0.005 }",
        &[],
        "[[phase]]\ncif = \"alone.cif\"\n[[body]]\nname = \"so4\"\natoms = [\"S\", \"O1\"]\ncentre = \"S\"\ncartesian = [[0, 0, 0], [0, 0, 1.5]]\ntls = { t = [0.01, 0.01, 0.01, 0, 0, 0], @ }",
    ),
    (
        "angles = [θ, φ, χ]",
        &[("θ, φ, χ", "10, 20, 30")],
        "[[phase]]\ncif = \"alone.cif\"\n[[body]]\nname = \"so4\"\natoms = [\"S\", \"O1\"]\ncentre = \"S\"\ncartesian = [[0, 0, 0], [0, 0, 1.5]]\n@",
    ),
    (
        "phase = \"A\"",
        &[],
        "[[phase]]\nname = \"A\"\ncif = \"PbSO4.cif\"\n[[phase]]\nname = \"B\"\ncif = \"PbSO4.cif\"\n\
         [[restraint]]\ndistance = [\"S\", \"O3\"]\ntarget = 1.473\nsigma = 0.01\n@",
    ),
    ("particle_um = 28.0", &[], PHASE),
    (
        "min_over_sigma = { PbSO4 = 3, NiO = 0 }",
        &[("PbSO4", "g"), (", NiO = 0", "")],
        "[data]\nfile = \"columns.hkl\"\n[data.intensities]\nformat = \"columns\"\n@\n\
         [[phase]]\nname = \"g\"",
    ),
    (
        "weights = { NiO = 4 }",
        &[("NiO", "g")],
        "[data]\nfile = \"columns.hkl\"\n[data.intensities]\nformat = \"columns\"\n@\n\
         [[phase]]\nname = \"g\"",
    ),
    (
        "\"g/scale3\" = { tie = \"2 * {g/scale2}\" }",
        &[],
        "[data]\nfile = \"columns.hkl\"\n[data.intensities]\nformat = \"columns\"\ndomain_scales = true\n\
         twins = [[[0, 1, 0], [1, 0, 0], [0, 0, -1]], [[-1, 0, 0], [0, -1, 0], [0, 0, 1]]]\n\
         [[phase]]\nname = \"g\"\n[parameters]\n@",
    ),
    ("restraints_by_chi2 = true", &[], "[model]\n@"),
    (
        "real_part = \"Fe1\"",
        &[("Fe1", "Mn")],
        "FACTOR\n[[restraint]]\n@\ntarget = 3.0\nsigma = 0.1",
    ),
    (
        "wave = 2",
        &[("2", "1")],
        "FACTOR\n[[restraint]]\nreal_part = \"Mn\"\n@\ntarget = 3.0\nsigma = 0.1",
    ),
    (
        "moment = \"Fe1\"",
        &[("Fe1", "Mn")],
        "FACTOR\n[[restraint]]\n@\ntarget = 3.0\nsigma = 0.1",
    ),
    (
        "\"A/Si2/x\" = { tie = \"2 * {A/Si1/x} - {A/O1/z}\" }",
        &[("Si2", "O2"), ("Si1", "S")],
        "[[phase]]\nname = \"A\"\ncif = \"PbSO4.cif\"\n[parameters]\n@",
    ),
    (
        "{ tie = \"0.999 * {PbSO4/a}\" }",
        &[],
        "[[phase]]\nname = \"PbSO4\"\ncif = \"PbSO4.cif\"\n[[pattern]]\nname = \"n\"\n[pattern.data]\nfile = \"neutrons.xye\"\nsampling = \"point\"\n[pattern.instrument]\nwavelength = 1.9\nradiation = \"neutron\"\n[[pattern]]\nname = \"x\"\n[pattern.data]\nfile = \"data.xye\"\n\
         sampling = \"point\"\n[pattern.instrument]\nwavelength = 1.54\npolarization = 0.5\n[parameters]\n\"n/PbSO4/a\" = @",
    ),
    (
        "patterns = [\"n\"]",
        &[],
        "[[phase]]\nname = \"PbSO4\"\ncif = \"PbSO4.cif\"\n@\n[[pattern]]\nname = \"n\"\n[pattern.data]\nfile = \"neutrons.xye\"\nsampling = \"point\"\n[pattern.instrument]\nwavelength = 1.9\nradiation = \"neutron\"",
    ),
    (
        "lengths = { Li1 = -2.22 }",
        &[],
        "[instrument]\nradiation = \"neutron\"\n[[phase]]\ncif = \"Li.cif\"\n@",
    ),
    (
        "Gd1 = [6.5, -13.82]",
        &[],
        "[instrument]\nradiation = \"neutron\"\n[[phase]]\ncif = \"Li1.cif\"\nlengths = { @ }",
    ),
    (
        "{ cylinder = { mu_r, per_angstrom } }",
        &[("mu_r, per_angstrom", "mu_r = 0.1, per_angstrom = 0.16")],
        FLIGHT,
    ),
    (
        "{ exponential = { coefficient } }",
        &[("coefficient", "coefficient = 0.1")],
        FLIGHT,
    ),
    (
        "{ exponential_linear = { coefficient } }",
        &[("coefficient", "coefficient = 0.1")],
        FLIGHT,
    ),
    (
        "{ plate_backwards = { mu_t, per_angstrom } }",
        &[("mu_t, per_angstrom", "mu_t = 0.1, per_angstrom = 0.1")],
        FLIGHT,
    ),
    (
        "{ annulus = { mu_r, per_angstrom, inner } }",
        &[(
            "mu_r, per_angstrom, inner",
            "mu_r = 0.1, per_angstrom = 0.1, inner = 0.5",
        )],
        FLIGHT,
    ),
    (
        "smallest = 0.01",
        &[(
            "smallest = 0.01",
            "{ cylinder = { mu_r = 0.1, smallest = 0.01 } }",
        )],
        FLIGHT,
    ),
    (
        "wall = { thickness, mu_r, per_angstrom }",
        &[(
            "thickness, mu_r, per_angstrom",
            "thickness = 0.02, mu_r = 0.0, per_angstrom = 0.01",
        )],
        HOLLOW,
    ),
    ("profile = true", &[], "[search]\n@"),
    ("equal = true", &[], "[search]\noverlap = { @ }"),
    ("cost = \"squares\"", &[], "[search]\n@"),
    ("start = \"present\"", &[], "[search]\noptions = { @ }"),
    ("fixed_steps = true", &[], "[search]\noptions = { @ }"),
    ("trials = 5000", &[], "[search]\noptions = { @ }"),
    (
        "steps = { \"A/Pb/x\" = 0.02 }",
        &[("A/", "PbSO4/")],
        "[search]\noptions = { @ }",
    ),
    (
        "sums = [{ sum = { \"A/O1/x\" = 1, \"A/O2/x\" = -2 }, value = 0.11, sigma = 0.001 }]",
        &[("A/", "PbSO4/")],
        "[search]\noptions = { @ }",
    ),
    (
        "shares = true",
        &[],
        "[data]\nfile = \"columns.hkl\"\n[data.intensities]\nformat = \"columns\"\n[instrument]\n\
         radiation = \"neutron\"\n[[phase]]\nname = \"A\"\ncif = \"A.cif\"\n\
         magnetic_domains = [{ rotation = [[1, 0, 0], [0, -1, 0], [0, 0, -1]] }]\n\
         [phase.magnetic]\nwaves = [[0, 0, 0]]\n[[phase.magnetic.moments.atoms]]\n\
         name = \"Mn\"\nsite = \"Mn1\"\nmoments = [{ real = [1, 0, 3] }]\n\
         form_factor = { table = \"magnetic_form_factors.json\", ion = \"Mn3+\" }\n\
         [search]\n[search.moments]\n@",
    ),
    (
        "atoms = true",
        &[],
        "[instrument]\nradiation = \"neutron\"\n[[phase]]\nname = \"A\"\ncif = \"A.cif\"\n\
         [phase.magnetic]\nwaves = [[0, 0, 0.25]]\n[[phase.magnetic.moments.atoms]]\n\
         name = \"Mn\"\nsite = \"Mn1\"\nmoments = [{ real = [1, 0, 1], imaginary = [1, 0, 1] }]\n\
         form_factor = { table = \"magnetic_form_factors.json\", ion = \"Mn3+\" }\n\
         [search]\nlimits = { \"A/Mn/mz\" = [0, 5] }\n[search.moments]\n@",
    ),
    (
        "weights = { valences = 0.5 }",
        &[],
        "[search]\noptions = { @ }",
    ),
];

fn atoms(rows: &[&str]) -> String {
    rows.iter().map(|row| format!("{row}\n")).collect()
}

/// Structures, tables and data, all made up, under the names that the examples have.
pub fn fill(folder: &Path) {
    let write = |name: &str, text: &str| std::fs::write(folder.join(name), text).unwrap();
    write(
        "found.sum",
        "20 60.1 71.84 1.00 P ONE/log 1Jan20 02:40:54 Cub__1 4.157 4.157 4.157 90 90 90\n",
    );
    let write_cif =
        |name: &str, cell, group: &str, rows: &[&str]| write(name, &cif(cell, group, &atoms(rows)));
    let sulfate = [
        "Pb Pb2+ 0.19 0.25 0.17 1 0.01",
        "S S6+ 0.06 0.25 0.68 1 0.01",
        "O1 O2- 0.91 0.25 0.60 1 0.01",
        "O2 O2- 0.19 0.25 0.54 1 0.01",
        "O3 O2- 0.08 0.03 0.81 1 0.01",
    ];
    let right = |a, b, c| [a, b, c, 90.0, 90.0, 90.0];
    let hexagonal = |a, c| [a, a, c, 90.0, 90.0, 120.0];
    write_cif("PbSO4.cif", right(8.5, 5.4, 7.0), "P n m a", &sulfate);
    let shared = ["M1 Ca 0 0 0 0.5 0.01", "N1 Sr 0 0 0 0.5 0.01"];
    let both = [&sulfate[..], &shared].concat();
    write_cif("shared.cif", right(8.5, 5.4, 7.0), "P n m a", &both);
    write_cif("alone.cif", right(8.5, 5.4, 7.0), "P 1", &sulfate);
    write_cif(
        "LaB6.cif",
        right(4.157, 4.157, 4.157),
        "P m -3 m",
        &["La La 0 0 0 1 0.005", "B B 0.2 0.5 0.5 1 0.004"],
    );
    write_cif(
        "CaF2.cif",
        right(5.46, 5.46, 5.46),
        "F m -3 m",
        &["Ca Ca 0 0 0 1 0.005", "F F 0.25 0.25 0.25 1 0.005"],
    );
    write_cif(
        "ZnO.cif",
        hexagonal(3.25, 5.2),
        "P 63 m c",
        &[
            "Zn Zn 0.3333 0.6667 0 1 0.005",
            "O O 0.3333 0.6667 0.38 1 0.005",
        ],
    );
    write_cif(
        "Si.cif",
        right(5.43, 5.43, 5.43),
        "F d -3 m",
        &["Si Si 0 0 0 1 0.005"],
    );
    write_cif(
        "NaCl.cif",
        right(5.64, 5.64, 5.64),
        "F m -3 m",
        &["Na Na 0 0 0 1 0.02", "Cl Cl 0.5 0.5 0.5 1 0.02"],
    );
    write_cif("C.cif", hexagonal(2.5, 3.4), "P 1", &["C1 C 0 0 0 1 0.01"]);
    write_cif(
        "layers.cif",
        hexagonal(5.0, 150.0),
        "P 1",
        &["Si1 Si 0 0 0 1 0.01"],
    );
    write_cif(
        "A.cif",
        right(4.0, 5.0, 6.0),
        "P 1",
        &["Mn1 Mn 0 0 0 1 0.01"],
    );
    write_cif(
        "Mn1.cif",
        right(4.0, 5.0, 6.0),
        "P 1 21 1",
        &["Mn1 Mn 0.1 0.2 0.3 1 0.01"],
    );
    write_cif(
        "Pb1.cif",
        right(4.0, 5.0, 6.0),
        "P 21 21 21",
        &["Pb1 Pb 0.1 0.2 0.3 1 0.01"],
    );
    write_cif(
        "Li.cif",
        right(4.0, 4.0, 4.0),
        "P m -3 m",
        &["Li1 Li 0 0 0 1 0.01"],
    );
    write_cif(
        "Li1.cif",
        right(4.0, 4.0, 4.0),
        "P m -3 m",
        &["Li1 Li 0 0 0 1 0.01", "Gd1 Gd 0.5 0.5 0.5 1 0.01"],
    );
    write("bvparm.cif", commands::VALENCES);
    let moments = "loop_\n_space_group_symop_magn_operation.id\n\
        _space_group_symop_magn_operation.xyz\n1 x,y,z,+1\n2 -x,-y,-z,+1\n\
        loop_\n_atom_site_moment.label\n_atom_site_moment.crystalaxis_x\n\
        _atom_site_moment.crystalaxis_y\n_atom_site_moment.crystalaxis_z\nMn1 0 0 3\n";
    let magnetic = cif(
        right(4.0, 5.0, 6.0),
        "P -1",
        &atoms(&["Mn1 Mn 0 0 0 1 0.01"]),
    );
    write("a.mcif", &(magnetic + "\n" + moments));
    let factors = r#"{ "Mn3+": {
        "j0": [0.4, 15.0, 0.3, 10.0, 0.3, 5.0, 0.0],
        "j2": [2.0, 15.0, 2.0, 8.0, 1.0, 3.0, 0.01],
        "j4": [-0.3, 11.0, 0.4, 6.0, 0.2, 2.0, 0.0]
    } }"#;
    write("magnetic_form_factors.json", factors);
    let beside = folder.join("../data/magnetic-form-factors");
    std::fs::create_dir_all(&beside).unwrap();
    std::fs::write(beside.join("magnetic_form_factors.json"), factors).unwrap();
    let points = |first: f64, last: f64, step: f64, y: f64, esd: f64| -> String {
        let count = ((last - first) / step).round() as usize;
        (0..=count)
            .map(|n| {
                (
                    first + n as f64 * step,
                    y * (1.0 + 0.1 * (n as f64 * 0.3).sin()),
                )
            })
            .map(|(x, y)| format!("{x:.4} {y:.4} {esd}\n"))
            .collect()
    };
    for name in ["data.xye", "neutrons.xye"] {
        write(name, &points(10.0, 90.0, 0.05, 100.0, 10.0));
    }
    let counts: String = (0..1600)
        .map(|n| format!("{} 100\n", 10.0 + 0.05 * f64::from(n)))
        .collect();
    write("counts.xy", &counts);
    let times = (0..2770).map(|n| 16000.0 * 1.00064_f64.powi(n));
    let bank: String = times.map(|time| format!("{time:.3} 10 1\n")).collect();
    write("bank.dat", &bank);
    let angles = points(10.0, 90.0, 0.05, 100.0, 10.0);
    write(
        "banks.gss",
        &format!("made up\nBANK 1\n{angles}BANK 2\n{angles}"),
    );
    write("vanadium.dat", &points(15000.0, 95000.0, 1000.0, 10.0, 1.0));
    write("energies.dat", &points(12.0, 60.0, 0.02, 100.0, 10.0));
    write("beam.dat", &points(5.0, 70.0, 1.0, 100.0, 10.0));
    write("nacl.gr", &points(1.0, 21.0, 0.02, 0.1, 0.1));
    let indices = (0..4).flat_map(|h| (0..4).flat_map(move |k| (0..4).map(move |l| [h, k, l])));
    let list = |line: &dyn Fn([i32; 3], f64) -> String| -> String {
        (indices.clone().skip(1))
            .map(|hkl| line(hkl, f64::from(10 + 7 * (hkl[0] + hkl[1]) + hkl[2])))
            .collect()
    };
    let columns = list(&|[h, k, l], y| format!("{h:4}{k:4}{l:4}{y:8.2}{:8.2}\n", 1.0));
    write("crystal.hkl", &columns);
    write("columns.hkl", &columns);
    let domains = |domain: u8| {
        columns
            .lines()
            .map(move |line| format!("{line} {domain}\n"))
    };
    write(
        "domains.hkl",
        &domains(1).chain(domains(2)).collect::<String>(),
    );
    write(
        "list.int",
        &format!("made up\n(3i4,2f8.2)\n1.54 0 0\n{columns}"),
    );
    write(
        "fullprof.int",
        &format!("made up\n(3i4,2f8.2)\n1.54 0 0\n{columns}"),
    );
    let partial =
        list(&|[h, k, l], y| format!("{h:4}{k:4}{l:4}{y:8.2}{:8.2}   1    0.50   -0.20\n", 1.0));
    write(
        "partial.int",
        &format!("made up\n(3i4,2f8.2,i4,2f8.2)\n1.54 0 0\n{partial}"),
    );
    let white = list(&|[h, k, l], y| {
        format!(
            "{h:4}{k:4}{l:4}{y:8.2}{:8.2}   1{:8.4}{:8.2}{:8.4}\n",
            1.0, 1.2, 40.0, 0.9
        )
    });
    write(
        "white.int",
        &format!("made up\n(3i4,2f8.2,i4,f8.4,f8.2,f8.4)\n0\n{white}"),
    );
    write(
        "known.hkl",
        &list(&|[h, k, l], _| format!("{h} {k} {l} 0.9\n")),
    );
    write("h.int", "1 0 1 4 50\n0 1 1 4 30\n2 0 0 2 80\n");
    write("take.hkl", "1 0 1\n0 1 1\n");
    write("start.hkl", "1 0 1 2\n0 1 1 3\n");
    let standard = "[instrument]\nwavelength = 0.8265\npolarization = 0.95\n[model]\nbackground_terms = 1\n\
                    [[phase]]\nname = \"LaB6\"\ncif = \"LaB6.cif\"\n[parameters]\n\
                    \"pattern/background/0\" = 0.1\n";
    write("standard.toml", standard);
    let made = "$braggfit simulate standard.toml --out made.xye --counts 10000 --from 8 --to 50 --step 0.01 \
                && cut -d ' ' -f 1,2 made.xye > unknown.xy";
    assert_eq!(failure(&shell(folder, made)), None);
    let resolution = root().join("crates/braggfit-cli/tests/data/tiny.irf");
    std::fs::copy(resolution, folder.join("instrument.irf")).unwrap();
    let widths = "made up\nTWOTH 153\nSIGMA 0 400 0\nGAMMA 0 0 0\nALFBE 0 0.05 1 0\n";
    write("flight.irf", widths);
    write("crossed.irf", &format!("{widths}ALFBT 5 60 1 5\n"));
}

/// Puts what `input` leaves out into it.
fn complete(input: &mut Table) {
    let own = |table: &Table, key: &str| table.get(key).is_some();
    let phases = input
        .entry("phase")
        .or_insert_with(|| Value::Array(vec![Value::Table(Table::new())]));
    for phase in phases.as_array_mut().unwrap() {
        let phase = phase.as_table_mut().unwrap();
        phase.entry("name").or_insert("PbSO4".into());
        phase.entry("cif").or_insert("PbSO4.cif".into());
    }
    if own(input, "pattern") {
        return;
    }
    let mut table = |key: &str| -> Table {
        let found = input.remove(key).unwrap_or_else(|| Table::new().into());
        found.try_into().unwrap()
    };
    let (mut data, mut instrument) = (table("data"), table("instrument"));
    data.entry("file").or_insert("data.xye".into());
    let is_curve = !own(&data, "intensities") && !own(&data, "pair_distribution");
    if is_curve {
        data.entry("sampling").or_insert("point".into());
    }
    let is_angle = !own(&instrument, "time_of_flight") && !own(&instrument, "energy_dispersive");
    if is_angle && !own(&data, "pair_distribution") {
        if !own(&instrument, "line") {
            instrument.entry("wavelength").or_insert(1.54.into());
        }
        if is_curve {
            instrument.entry("radius_mm").or_insert(200.0.into());
        }
        if is_curve && !own(&instrument, "radiation") {
            instrument.insert("polarization".into(), 0.5.into());
        }
    }
    input.insert("data".into(), data.into());
    input.insert("instrument".into(), instrument.into());
}

/// The parts of a block that stand one at a time at the place `mark` of a template.
fn parts<'a>(template: &str, text: &'a str) -> (&'static str, Vec<&'a str>) {
    if template.contains("@line") {
        return ("@line", text.lines().collect());
    }
    if template.contains("@table") {
        let starts = text.match_indices("[specimen.").map(|(at, _)| at);
        let starts: Vec<usize> = starts.chain([text.len()]).collect();
        let tables = starts.windows(2).map(|ends| &text[ends[0]..ends[1]]);
        return ("@table", tables.collect());
    }
    ("@", vec![text])
}

fn run(folder: &Path, (example, replaced, template): &Entry, text: &str) -> Vec<String> {
    let mut template = (*template).to_owned();
    for (word, long) in SHORT {
        template = template.replace(word, long);
    }
    let mut text = text.to_owned();
    for (sign, value) in *replaced {
        assert!(text.contains(sign), "{example}: no {sign}");
        text = text.replace(sign, value);
    }
    let (mark, parts) = parts(&template, &text);
    let mut failures = Vec::new();
    for part in parts {
        let input = template.replace(mark, part);
        let mut table: Table = match input.parse() {
            Ok(table) => table,
            Err(error) => {
                failures.push(format!("{input}\n{error}"));
                continue;
            }
        };
        let command = match &table {
            _ if table.contains_key("search") => "search input.toml",
            _ if input.contains("unknown.xy") => "peaks input.toml",
            _ => "calc input.toml --out calc.xy",
        };
        if !input.contains("unknown.xy") {
            complete(&mut table);
        }
        std::fs::write(folder.join("input.toml"), table.to_string()).unwrap();
        let done = shell(folder, &format!("$braggfit {command}"));
        if let Some(why) = failure(&done) {
            failures.push(format!("{input}\n{why}"));
        }
    }
    failures
}

#[test]
fn blocks_of_input_run() {
    let readme = readme();
    let folder = folder("blocks");
    let folder = folder.join("run");
    std::fs::create_dir_all(&folder).unwrap();
    fill(&folder);
    let mut failures = Vec::new();
    let mut blocks: Vec<&str> = (readme.blocks.iter())
        .filter(|(language, _)| language == "toml")
        .map(|(_, text)| text.as_str())
        .collect();
    for entry in BLOCKS {
        let shown = readme.blocks.iter().map(|(_, text)| text);
        let shown: Vec<&String> = shown.filter(|text| text.contains(entry.0)).collect();
        let [text] = shown[..] else {
            panic!("{} blocks of the pages have {}", shown.len(), entry.0);
        };
        blocks.retain(|block| block != text);
        failures.extend(run(&folder, entry, text));
    }
    assert!(blocks.is_empty(), "not entered in this test: {blocks:#?}");
    assert!(failures.is_empty(), "{}", failures.join("\n====\n"));
}

#[test]
fn pieces_of_input_run() {
    let readme = readme();
    let folder = folder("pieces").join("run");
    std::fs::create_dir_all(&folder).unwrap();
    fill(&folder);
    let is_input = |span: &&str| {
        let key = span
            .trim_start_matches('{')
            .trim_start()
            .split(' ')
            .next()
            .unwrap();
        let key = key.trim_matches('"');
        let rest = span.split_once(" = ").map(|(_, value)| value);
        let is_key = |c: char| c.is_alphanumeric() || "_/.<>*".contains(c);
        rest.is_some() && !key.is_empty() && key.chars().all(is_key)
    };
    let shown = readme.spans.iter().map(String::as_str).filter(is_input);
    same_examples(shown, PIECES.iter().map(|entry| entry.0));
    let failures = PIECES.iter().filter(|entry| !entry.2.is_empty());
    let failures: Vec<String> = failures
        .flat_map(|entry| run(&folder, entry, entry.0))
        .collect();
    assert!(failures.is_empty(), "{}", failures.join("\n====\n"));
}
