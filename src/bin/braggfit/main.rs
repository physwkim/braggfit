mod absences;
mod axes;
mod calculate;
mod change;
mod combine;
mod crystal;
mod fragment;
mod groups;
mod index;
mod lattice;
mod layers;
mod peaks;
mod planes;
mod search;
mod survey;
mod waves;
mod zone;

use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::sync::Arc;
use std::time::Duration;

use braggfit::engine::{
    Anomalous, Coordination, EnergyDispersive, Experiment, Fitted, Found, Fraction, IntensityList,
    MapKind, Member, Outcome, Pair, PairDistribution, Phase, RFactors, Setup, Soft, State, Status,
    Synthesis, Texture, TimeOfFlight, Valences,
};
use braggfit::mcp::contrast::contrast;
use braggfit::mcp::correlation::{self, Correlations};
use braggfit::mcp::density::{AskedSection, density, given, map_of};
use braggfit::mcp::drawing::{Arrows, Look, drawing};
use braggfit::mcp::magnetic::{self, Quantity};
use braggfit::mcp::paper::{self, Further};
use braggfit::mcp::reflections::{Pow, file_text, reflections, text};
use braggfit::mcp::simulate::{simulated, simulated_crystal};
use braggfit::mcp::view::{REACH, of_fit, parse_list, pattern_name};
use braggfit::mcp::{Folders, Http, Server};
use braggfit::mcp::{landscape, polyhedra, restraints, valence};
use braggfit::project::bragg::fitted;
use braggfit::project::control_file::ControlFile;
use braggfit::project::given::Given;
use braggfit::project::moments::{problems_of, without_form_factors};
use braggfit::project::notes::sorted;
use braggfit::project::pairs;
use braggfit::project::resolution::file_of_pattern;
use braggfit::project::{
    Command as Request, CrystalSimulation, End, FieldAt, FileEnd, FileList, FilesOf, Frames,
    JobStatus, Method, Polarized, Project, RWP_FACTOR, Reply, Sequence, Simulation, Start, Steps,
    UNEXPLAINED, XAxis, is_project,
};
use clap::{Args, Parser, Subcommand, ValueEnum};

use braggfit::cli::input::{self, Error, Input};
use braggfit::cli::{ModeAlone, eprintln, folder, map_kind, open, open_structure, print, println};

/// That of the system gives the many large columns of an evaluation back to the kernel each time.
#[global_allocator]
static ALLOCATOR: mimalloc::MiMalloc = mimalloc::MiMalloc;

#[derive(Parser)]
#[command(
    name = "braggfit",
    version,
    about = "Powder diffraction Rietveld and Le Bail refinement"
)]
struct Cli {
    #[command(subcommand)]
    command: Action,
}

fn arrows(text: &str) -> Result<Arrows, String> {
    match text {
        "moments" => Ok(Arrows::Moments),
        "displacements" => Ok(Arrows::Displacements),
        _ => Err("moments or displacements".into()),
    }
}

fn direction(text: &str) -> Result<[f64; 3], String> {
    let read = text.split(',').map(|part| part.trim().parse());
    let read = read.collect::<Result<Vec<f64>, _>>().ok();
    let read = read.and_then(|read| read.try_into().ok());
    read.ok_or_else(|| "a direction is three numbers such as 1,-1,0".into())
}

fn indices(text: &str) -> Result<[i32; 3], String> {
    let read = text.split(',').map(|part| part.trim().parse());
    let read = read.collect::<Result<Vec<i32>, _>>().ok();
    let read = read.and_then(|read| read.try_into().ok());
    read.ok_or_else(|| "a plane is three whole numbers such as 1,-1,0".into())
}

/// By rows.
#[derive(Clone, Copy, Debug)]
struct Matrix([[f64; 3]; 3]);

fn matrix(text: &str) -> Result<Matrix, String> {
    let read = text.split(',').map(|part| part.trim().parse());
    let read = read.collect::<Result<Vec<f64>, _>>().ok();
    match read.as_deref() {
        Some(&[a, b, c, d, e, f, g, h, i]) => Ok(Matrix([[a, b, c], [d, e, f], [g, h, i]])),
        _ => Err("a matrix is nine numbers with commas between them".into()),
    }
}

#[derive(Subcommand)]
enum Action {
    /// List parameter names, values and states.
    Params { input: PathBuf },
    /// Export the calculated pattern at the input values without refining, as Igor Text if the file
    /// ends in .itx, with tabs and titles if in .tsv.
    Calc {
        input: PathBuf,
        #[arg(long)]
        out: PathBuf,
        /// Also export the observed data and weights.
        #[arg(long)]
        data: Option<PathBuf>,
    },
    /// Write data as a counter would give them for the model: the calculated pattern with the noise
    /// of counting (Poisson).
    Simulate {
        /// Its [data] may be left out with --from, --to and --step
        input: PathBuf,
        #[arg(long)]
        out: PathBuf,
        /// The same seed gives the same data
        #[arg(long, default_value_t = 1)]
        seed: u64,
        /// Expected at the highest point [default: the calculated intensities are the counts]
        #[arg(long)]
        counts: Option<f64>,
        /// In the unit of the axis, as are --to and --step [default: the points of the data]
        #[arg(long, requires_all = ["to", "step"])]
        from: Option<f64>,
        #[arg(long, requires = "from")]
        to: Option<f64>,
        #[arg(long, requires = "from")]
        step: Option<f64>,
    },
    /// List the irreducible representations of a propagation vector with the basis vectors on an
    /// atom and its equivalents
    Representations {
        /// Its [data] may be left out
        input: PathBuf,
        /// Label in the CIF
        #[arg(long)]
        atom: String,
        /// In reciprocal lattice units, such as 0,0,0.5
        #[arg(long = "wave", value_parser = direction, allow_hyphen_values = true)]
        wave: [f64; 3],
        /// Not needed when there is only one
        #[arg(long)]
        phase: Option<String>,
        /// Of shifts of the atoms, polar vectors, in place of moments
        #[arg(long)]
        displacements: bool,
        /// Irreducible representations of your own in place of those worked out, as JSON or in
        /// an input file of BasIreps
        #[arg(long, value_name = "FILE")]
        irreps: Option<PathBuf>,
        /// The atom and its equivalents in the order and the cells wanted, such as
        /// "0 0 1/2; 1/4 3/4 3/4"; those left out come after them
        #[arg(long, value_name = "POSITIONS", allow_hyphen_values = true)]
        sublattices: Option<String>,
    },
    /// Write every reflection that a single crystal of a phase has between two angles, satellites
    /// included, as a list that [data.intensities] reads: h, k, l, F² and σ, or flipping ratios.
    SimulateCrystal {
        /// Its [data] may be left out
        input: PathBuf,
        #[arg(long)]
        out: PathBuf,
        /// 2θ in degrees
        #[arg(long, allow_negative_numbers = true)]
        from: f64,
        #[arg(long, allow_negative_numbers = true)]
        to: f64,
        /// Not needed when there is only one
        #[arg(long)]
        pattern: Option<String>,
        /// Not needed when there is only one
        #[arg(long)]
        phase: Option<String>,
        /// Å [default: that of the pattern]
        #[arg(long)]
        wavelength: Option<f64>,
        /// Of the strongest reflection, for the noise of counting [default: no noise and no σ]
        #[arg(long)]
        counts: Option<f64>,
        /// The same seed gives the same noise
        #[arg(long, default_value_t = 1)]
        seed: u64,
        /// Flipping ratios in a field with these components along a, b, c, such as 0,0,1
        #[arg(long, value_parser = direction, allow_hyphen_values = true)]
        field: Option<[f64; 3]>,
        /// Flipping ratios in a field along the vertical, the third axis of the diffractometer: the
        /// nine numbers of UB by rows, which turns h, k, l into Å⁻¹ without 2π
        #[arg(long, value_parser = matrix, allow_hyphen_values = true, conflicts_with = "field")]
        orientation: Option<Matrix>,
        /// Of the beam, for flipping ratios
        #[arg(long, default_value_t = 1.0)]
        polarization: f64,
        /// Polarization with the flipper on over that with it off, for flipping ratios
        #[arg(long, default_value_t = 1.0)]
        flipper: f64,
    },
    /// Write what resonant scattering changes in a pattern near an absorption edge, against another
    /// X-ray pattern of the same phases.
    AnomalousDifference {
        input: PathBuf,
        /// The one near the edge
        #[arg(long)]
        pattern: String,
        /// The one away from it
        #[arg(long)]
        reference: String,
        /// Write a file instead
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// Write the structure of a phase as CIF, with esds when a saved project ends in a fit.
    Cif {
        input: PathBuf,
        /// Needed only when the phase is not the same in every pattern
        #[arg(long)]
        pattern: Option<String>,
        /// Not needed when there is only one
        #[arg(long)]
        phase: Option<String>,
        /// Write a file instead; magnetic CIF, with the moments and their symmetry, if it ends in
        /// .mcif, for CaRIne in .ace, for PowderCell in .cel, for STRUCTURE TIDY in .stin
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// Write the whole refinement as one CIF for an archive or a journal: phases with bonds and
    /// angles, data and curves point by point, reflections and agreement; or as a report.
    Archive {
        input: PathBuf,
        /// A CIF with what a refinement does not know, such as the authors, the temperature and the
        /// instrument; a block named like a pattern or a phase goes to the block of that
        #[arg(long)]
        with: Option<PathBuf>,
        /// Of the structure, for a report: PNG or JPEG, for .html also SVG, for .tex also PDF
        #[arg(long)]
        picture: Option<PathBuf>,
        /// Write a file instead; in .html or .tex a report without the points and reflections
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// Write the powder refinement as a control file of FullProf, with its data and the other files
    /// it reads beside it. What such a file cannot say is listed.
    Pcr {
        input: PathBuf,
        /// The control file; the others get its name with another ending
        #[arg(long)]
        out: PathBuf,
        /// Also where the calculated curve of the written file differs from ours
        #[arg(long)]
        anyway: bool,
    },
    /// Write a phase with its moments for a program that draws it: VESTA, FullProf Studio, SCHAKAL,
    /// STRUPLO, or one that reads magnetic CIF.
    Draw {
        input: PathBuf,
        /// Ends in .vesta, .fst, .mcif, .sch for SCHAKAL or .dat for STRUPLO
        #[arg(long)]
        out: PathBuf,
        /// Not needed when there is only one
        #[arg(long)]
        phase: Option<String>,
        /// Along a, b and c [default: those after which the waves repeat]
        #[arg(long, num_args = 3, value_names = ["A", "B", "C"])]
        cells: Option<Vec<usize>>,
        /// `moments`, or `displacements` of a modulated phase [default: the moments]
        #[arg(long, value_parser = arrows)]
        arrows: Option<Arrows>,
        /// Å for 1 μB, or for a displacement of 1 Å [default: the longest arrow is 2 Å]
        #[arg(long)]
        length: Option<f64>,
        /// Draw bonds up to this length (Å), up to 5
        #[arg(long)]
        reach: Option<f64>,
        /// Draw polyhedra around it: label or element
        #[arg(long, requires = "reach")]
        centre: Option<String>,
        /// Labels or elements that the bonds go to, with commas between [default: every neighbour]
        #[arg(long, requires = "reach", default_value = "")]
        corners: String,
        /// For .vesta: name of a .grd file in the folder of the drawing that VESTA opens with it
        #[arg(long, value_name = "NAME")]
        map: Option<String>,
        /// For .fst: draw the ellipses that moments go round from cell to cell, of atoms with one wave
        #[arg(long)]
        envelopes: bool,
        /// Draw the moments of this magnetic domain, counted from 1 [default: the first]
        #[arg(long, value_name = "NUMBER")]
        domain: Option<usize>,
        #[command(flatten)]
        mode: ModeAlone,
    },
    /// List distances and angles in a project, an input or a CIF, with esds by the fit that a saved
    /// project ends in, or else by those in the CIF.
    Geometry {
        input: PathBuf,
        /// Å, up to 5
        #[arg(long, default_value_t = 2.5)]
        reach: f64,
    },
    /// Write the distances and angles as restraints to their present values, for the input file.
    Restraints {
        input: PathBuf,
        /// Å, up to 5
        #[arg(long, default_value_t = REACH)]
        reach: f64,
        /// σ of the distances (Å), 0 for none of them
        #[arg(long, default_value_t = restraints::DISTANCES)]
        distances: f64,
        /// σ of the angles (degrees), 0 for none of them
        #[arg(long, default_value_t = restraints::ANGLES)]
        angles: f64,
    },
    /// List coordination polyhedra with volume and distortion, of the same files and with the
    /// same esds as for geometry.
    Polyhedra {
        input: PathBuf,
        /// Not needed when there is only one
        #[arg(long)]
        phase: Option<String>,
        /// Label or element of the atoms in the middle; every atom if left out
        #[arg(long)]
        centre: Option<String>,
        /// Labels or elements of the corners, with commas; every neighbour if left out
        #[arg(long, default_value = "", hide_default_value = true)]
        corners: String,
        /// Longest distance to a corner (Å), up to 5
        #[arg(long, default_value_t = REACH)]
        reach: f64,
        /// Write them as input of the program SHAPE too, a file in .dat
        #[arg(long, value_name = "FILE")]
        shape: Option<PathBuf>,
        /// Count the distances of each pair of elements in intervals of this many Å
        #[arg(long)]
        step: Option<f64>,
    },
    /// List bond valence sums, of the same files and with the same esds as for geometry.
    Valences {
        input: PathBuf,
        /// Not needed when there is only one
        #[arg(long)]
        phase: Option<String>,
        /// Of elements or atoms that the CIF has none for, or other ones: "La=3, B1=-1"; 0 leaves
        /// an atom out
        #[arg(
            long,
            default_value = "",
            hide_default_value = true,
            allow_hyphen_values = true
        )]
        charges: String,
        /// "La3+ O2- 2.172 0.37": cation, anion, r0 and b (Å); b is 0.37 if left out. Goes before
        /// the table and may be given again
        #[arg(long)]
        pair: Vec<Pair>,
        /// CIF with the bond valence parameters of the IUCr, or lines with ions, "Li+ 0.1 0.59 4":
        /// softness (1/eV), radius (Å) and number of bonds, and with pairs
        #[arg(long)]
        table: Option<PathBuf>,
        /// Longest bond (Å), up to 6
        #[arg(long, default_value_t = Valences::default().reach)]
        reach: f64,
    },
    /// Find the charges of the atoms from common ones and neutrality, and the ion that may move.
    Charges {
        input: PathBuf,
        /// Not needed when there is only one
        #[arg(long)]
        phase: Option<String>,
        /// Those that are known, as for valences; the CIF's are kept too
        #[arg(
            long,
            default_value = "",
            hide_default_value = true,
            allow_hyphen_values = true
        )]
        charges: String,
        /// As for valences; with parameters the least instability index chooses between neutral ones
        #[arg(long)]
        pair: Vec<Pair>,
        /// As for valences
        #[arg(long)]
        table: Option<PathBuf>,
    },
    /// Map what an ion meets in the crystal by bond valences, and how far it has to rise to go through.
    ValenceMap {
        input: PathBuf,
        /// The ion, such as Li+; atoms of its element and sign are left out
        #[arg(long)]
        ion: String,
        /// Not needed when there is only one
        #[arg(long)]
        phase: Option<String>,
        /// As for valences
        #[arg(
            long,
            default_value = "",
            hide_default_value = true,
            allow_hyphen_values = true
        )]
        charges: String,
        /// As for valences
        #[arg(long)]
        pair: Vec<String>,
        /// As for valences
        #[arg(long)]
        table: Option<PathBuf>,
        /// For energies: "O2- 2.07 0.5", counterion, distance of the lowest energy (Å) and its depth
        /// (eV), calculated from the valences if left out; may be given again
        #[arg(long)]
        well: Vec<String>,
        /// For energies: take what --well and --radii lack from the ions of the table
        #[arg(long)]
        energy: bool,
        /// For energies: radii (Å) of the ion and of those with a charge of its sign, "Li=0.76, La=1.03"
        #[arg(long, default_value = "", hide_default_value = true)]
        radii: String,
        /// For energies: like charges repel over this times the sum of their radii
        #[arg(long)]
        screening: Option<f64>,
        /// Longest distance that counts (Å), up to 12 [default: 4.5, for energies 10]
        #[arg(long)]
        reach: Option<f64>,
        /// Largest distance of grid points (Å)
        #[arg(long, default_value_t = landscape::STEP)]
        step: f64,
        /// Count the share of the cell up to here above the minimum [default: 0.2, for energies 0.5]
        #[arg(long)]
        above: Option<f64>,
        /// Write a file instead: the map as .ccp4, .map or .mrc, or as .grd for VESTA, the minima as .txt
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// Compare the structures of many CIFs by bond valences: charges, instability, ways of an ion.
    Survey(Box<survey::Survey>),
    /// List the strong correlations of the fit that a saved project ends in.
    Correlations {
        input: PathBuf,
        #[arg(long, default_value_t = correlation::STRONG)]
        above: f64,
        /// The whole matrix instead
        #[arg(long)]
        matrix: bool,
    },
    /// Calculate a Fourier map and list its peaks.
    Density {
        input: PathBuf,
        /// Not needed when there is only one
        #[arg(long)]
        pattern: Option<String>,
        /// Not needed when there is only one
        #[arg(long)]
        phase: Option<String>,
        /// difference (Fo − Fc), observed (Fo), calculated (Fc), double (2Fo − Fc), patterson (Fo²) or
        /// patterson_calculated (Fc²)
        #[arg(long, default_value = "difference", value_parser = map_kind)]
        map: MapKind,
        /// Of the coefficients in this file in place of those of a pattern, or the map in it when it
        /// ends in .pgrid, .ggrid, .grd, .ccp4, .map or .mrc
        #[arg(long, conflicts_with_all = ["pattern", "moment"])]
        from: Option<PathBuf>,
        /// What its columns are: h, k, l, A, B, Fo, Fc, phase, sigma, and - for one that is not used
        /// [default: h k l A B, which are summed as they are]
        #[arg(long, requires = "from")]
        columns: Option<String>,
        /// F(000) of these coefficients [default: 0]
        #[arg(long, requires = "from", allow_hyphen_values = true)]
        f000: Option<f64>,
        /// What F(000) and all of them, or the values of the map, are times [default: 1]
        #[arg(long, requires = "from", allow_hyphen_values = true)]
        scale: Option<f64>,
        /// Of the magnetic moment (μB/Å³) in place of the electrons or nuclei
        #[arg(long)]
        moment: bool,
        /// The direction u,v,w along which the moment is shown [default: that of the largest one]
        #[arg(long, requires = "moment", value_parser = direction, allow_hyphen_values = true)]
        along: Option<[f64; 3]>,
        /// Leave out reflections of a smaller d (Å)
        #[arg(long)]
        d_min: Option<f64>,
        /// Leave out reflections of a larger d (Å)
        #[arg(long)]
        d_max: Option<f64>,
        /// Leave out reflections whose |F| is less than this many of its esds
        #[arg(long)]
        sigmas: Option<f64>,
        /// Largest distance of grid points (Å) [default: a quarter of the smallest d]
        #[arg(long)]
        step: Option<f64>,
        #[arg(long, default_value_t = Synthesis::default().peaks)]
        peaks: usize,
        /// The plane h,k,l of the map, seen against hkl, in place of the peaks
        #[arg(long, value_parser = indices, allow_hyphen_values = true)]
        plane: Option<[i32; 3]>,
        /// hx + ky + lz of the points of the plane: 1 is one d(hkl) from the origin [default: 0]
        #[arg(long, requires = "plane", allow_hyphen_values = true)]
        height: Option<f64>,
        /// Between contour lines, in rms of the map [default: chosen for the map]
        #[arg(long, requires = "plane")]
        contour: Option<f64>,
        /// Write a file instead: the map as .ccp4, .map or .mrc, or as .grd for VESTA, the peaks as .txt,
        /// the structure factors as .mem and settings as .prf for Dysnomia, the coefficients as
        /// .fou and the input as .inp for GFourier; a plane as .png,
        /// .bmp, .svg, .eps or .ps with contour lines, its values as .txt
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// List the reflections with d, position, width, F² observed and calculated, size and strain;
    /// of a list of intensities the means over the equivalents.
    Reflections {
        input: PathBuf,
        /// Not needed when there is only one
        #[arg(long)]
        pattern: Option<String>,
        #[arg(long)]
        phase: Option<String>,
        /// Write a file instead, a CIF if its name ends in .cif, the magnetic structure factors
        /// if in .mstf, |F|² and the crystal for SHELXS if in .hkl and .ins, or for SIR97 if in
        /// .hkl and .sir; of a pattern for XLENS if in .cdr and .pow; in .int the means of a
        /// list of intensities as such a list, or the sums over reflections that overlap in a Le
        /// Bail fit
        #[arg(long)]
        out: Option<PathBuf>,
        /// Write the .pow not by the manual of XLENS but as FullProf does: the sum of a group in
        /// the place of its root, the groups numbered from 1, no widths
        #[arg(long, requires = "out")]
        fullprof_pow: bool,
    },
    /// The widths that a pattern has now as a resolution file of FullProf, without those of the
    /// phases: the law of Res = 1, of times of flight a list by d-spacing for Res = 5.
    Resolution {
        input: PathBuf,
        /// Not needed when there is only one
        #[arg(long)]
        pattern: Option<String>,
        /// Write a file (.irf) instead
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// The pairs of atoms whose peaks make a G(r): distance, atoms, number, area and width.
    Pairs {
        input: PathBuf,
        /// Not needed when there is only one
        #[arg(long)]
        pattern: Option<String>,
        /// All phases when left out
        #[arg(long)]
        phase: Option<String>,
        /// Å, at most 50; the end of the data, but not beyond 20, when left out
        #[arg(long)]
        reach: Option<f64>,
        /// Write a file instead
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// Rietveld refinement.
    Rietveld(Refine),
    /// Le Bail extraction.
    Lebail(Refine),
    /// Refine one model against file after file. The stages of the input come first.
    Sequence(Files),
    /// Find the positions of the atoms from the intensities of a Le Bail fit, or a list of them.
    Search(search::Args),
    /// Find the peaks of a pattern and fit each by itself, without a model of the sample.
    Peaks(peaks::Args),
    /// Look for the cell of an unknown phase from the peaks of a pattern, in all crystal systems.
    Index(index::Args),
    /// Look for the propagation vector of the peaks that no phase explains: magnetic or other
    /// satellites.
    Propagation(waves::Args),
    /// The Z-matrix of atoms of a phase that are given by label, and a rigid body of them.
    Fragment(fragment::Args),
    /// Corners, faces and special points and lines of the Brillouin zone of a phase, and where
    /// its propagation vectors lie in it.
    Zone(zone::Args),
    /// Write the sum, the mean or the difference of patterns as new data.
    Combine(combine::Args),
    /// Make one pattern into other data.
    #[command(subcommand)]
    Pattern(change::Asked),
    /// List the reduced cell and the conventional cells of a lattice that is given by any of its
    /// cells.
    Cell(lattice::Args),
    /// Put a phase with its atoms, moments and constraints on other axes of the same lattice.
    Axes(axes::Args),
    /// Write a phase in a subgroup of its symmetry, with the atoms that are no longer equivalent one
    /// by one.
    Lower(axes::Lower),
    /// Write a phase as layers along c that follow each other without a fault, to add stacking
    /// faults to.
    StackLayers(axes::Stack),
    /// Give the atoms of a magnetic phase random moments to start a refinement from.
    RandomMoments(axes::RandomMoments),
    /// Write a phase as a supercell without symmetry whose atoms are moved at random, for the
    /// pattern of such a disorder.
    RandomDisplacements(axes::RandomDisplacements),
    /// List space groups or magnetic space groups by a part of the symbol, number, system or type.
    Groups(groups::Find),
    /// List the space groups that forbid no reflection seen by a Le Bail or Pawley fit, of a project
    /// or an .hkl file of FullProf.
    Absences(absences::Absences),
    /// Print the operations of a magnetic space group, and the moment that it allows at a point.
    MagneticGroup(groups::Magnetic),
    /// List the subgroups of a magnetic space group, or of superspace, that keep the cell, and the
    /// domains and sites in one of them.
    MagneticSubgroups(groups::Subgroups),
    /// Print the waves that a superspace group allows for an atom, and those of its equivalent
    /// atoms.
    ModulatedSite(groups::ModulatedSite),
    /// List the superspace groups that a group of the average crystal makes with waves.
    SuperspaceGroups(groups::WithWaves),
    /// Merge the measured intensities of a single crystal, and tell its Laue class and the space
    /// groups that its absences allow.
    Reduce(crystal::Reduction),
    /// Draw a plane of the reciprocal lattice with the reflections that the group forbids,
    /// intensities and settings of a diffractometer.
    ReciprocalPlane(Box<planes::Plane>),
    /// Look for the laws by which a crystal may twin, from its cell and space group.
    Twins(crystal::Twins),
    /// Twin laws from the orientations of the domains, by their UB matrices or cells
    TwinDomains(crystal::Domains),
    /// The layers of a phase with faults: an order drawn at random, the intensity along a rod, a
    /// plane of reciprocal space as a picture.
    #[command(subcommand)]
    Layers(layers::Layers),
    /// Small calculations with a cell, a formula or a structure.
    #[command(subcommand)]
    Calculator(calculate::Calculator),
    /// Serve a project to an AI client by the Model Context Protocol, over stdio or HTTP.
    Mcp(Serve),
}

#[derive(Args)]
struct Serve {
    /// Project to start with. Without it the client opens one.
    input: Option<PathBuf>,
    /// Project folder, where relative paths start and files may be written: by default that of
    /// the input, or the current one.
    #[arg(long)]
    folder: Option<PathBuf>,
    /// Another folder where files may be written.
    #[arg(long)]
    export: Option<PathBuf>,
    /// Serve at this port of 127.0.0.1 instead of stdio; 0 takes a free one. The access token is
    /// that of the environment variable BRAGGFIT_MCP_TOKEN, or a random one, which is shown.
    #[arg(long, value_name = "PORT")]
    http: Option<u16>,
    /// Web page that may use the HTTP server, such as http://localhost:6274.
    #[arg(long, requires = "http")]
    origin: Vec<String>,
}

#[derive(Args)]
struct Refine {
    input: PathBuf,
    /// TOML file with only [[stage]], in place of those of the input. A saved project has none.
    #[arg(long)]
    stages: Option<PathBuf>,
    /// Export the calculated pattern of the last stage, as Igor Text if the file ends in .itx, with
    /// tabs and titles if in .tsv.
    #[arg(long)]
    calc: Option<PathBuf>,
    /// Export the calculated pattern at the start and after every iteration while the refinement
    /// runs: "fit.xy" gives fit-0.xy, fit-1.xy and so on, over all stages.
    #[arg(long)]
    cycles: Option<PathBuf>,
    /// Export the observed data and weights used.
    #[arg(long)]
    data: Option<PathBuf>,
    /// Save the project and its history, as an input for every command: .json, or .h5, in which any
    /// HDF5 reader finds the results too.
    #[arg(long)]
    save: Option<PathBuf>,
}

#[derive(Args)]
struct Files {
    input: PathBuf,
    #[arg(required_unless_present = "list")]
    files: Vec<PathBuf>,
    /// Text file that names the data files instead, one in each line, with its temperature if it
    /// has one: "run_1.xye T=5K", or "run_1.xye 5". With several --pattern a line names a file of
    /// each. The files are looked for beside the list.
    #[arg(long, value_name = "FILE", conflicts_with_all = ["files", "x_values"])]
    list: Option<PathBuf>,
    /// Of each NXazint1d file with more than one frame: all (the default), 3, "2 to 9" or
    /// "1 to 500 by 10".
    #[arg(long)]
    frames: Option<Frames>,
    /// Name of the pattern whose data the files replace, if there are several. Given more than
    /// once, the files are all those of the first pattern, then as many of the second and so on:
    /// "b1_*.xye b2_*.xye --pattern b1 --pattern b2" refines the first of each together, then the
    /// second of each.
    #[arg(long)]
    pattern: Vec<String>,
    #[arg(long, value_enum, default_value_t = Begin::Last)]
    start: Begin,
    /// Le Bail extraction instead of Rietveld refinement.
    #[arg(long)]
    lebail: bool,
    /// An accepted file gets a warning if its Rwp is above the lowest before it times this.
    #[arg(long, default_value_t = RWP_FACTOR)]
    rwp_factor: f64,
    /// CSV file with a line for each file, and NAME-sequence.h5 with the same beside it.
    #[arg(long)]
    table: Option<PathBuf>,
    /// Export the calculated pattern at the start and after every iteration of each file:
    /// "fit.xy" gives fit-1-0.xy, fit-1-1.xy and so on for the first one, and fit-0-0.xy and so on
    /// for the stages of the input.
    #[arg(long)]
    cycles: Option<PathBuf>,
    /// What the files do not say, one value for each in their order: "300 290 280", or "$(cat
    /// temperatures.txt)". It is a column of the table.
    #[arg(
        long,
        value_name = "VALUES",
        requires = "x_name",
        allow_hyphen_values = true
    )]
    x_values: Option<String>,
    /// What the slopes in the summary are by: "file number", or one of the values that the files
    /// have, with its unit, such as "temperature (K)"; those of --x-values if left out.
    #[arg(long, value_name = "QUANTITY")]
    against: Option<String>,
    /// Name of these values, such as temperature.
    #[arg(long, value_name = "NAME", requires = "x_values")]
    x_name: Option<String>,
    #[arg(long, value_name = "UNIT", requires = "x_values")]
    x_unit: Option<String>,
}

#[derive(Clone, Copy, ValueEnum)]
enum Begin {
    /// The result of the last accepted file.
    Last,
    /// The values of the input, after its stages.
    Initial,
}

/// Writes the calculated patterns of a refinement as it goes, numbered from `*number`.
fn write_cycles(
    job: &braggfit::project::Job,
    path: &Path,
    number: &mut usize,
) -> Result<(), Error> {
    let mut seen = 0;
    loop {
        // Asked before the steps, so that the last ones are not missed.
        let running = job.running();
        for reached in job.cycles(seen) {
            let patterns = reached.calculated()?;
            let members = reached.values.experiment.patterns.iter().zip(&patterns);
            let curves = members.map(|(member, p)| (member, &*p.calculated, &*p.background));
            let path = beside(path, &number.to_string());
            write_calculated(&path, &reached.values.experiment, curves)?;
            *number += 1;
            seen += 1;
        }
        if !running {
            return Ok(());
        }
        std::thread::sleep(Duration::from_millis(100));
    }
}

fn write_cycles_of(project: &Project, id: u64, file: usize, path: &Path) -> Result<(), Error> {
    for (number, reached) in project.job_by_id(id)?.cycles_of(file)?.iter().enumerate() {
        let patterns = reached.calculated()?;
        let members = reached.values.experiment.patterns.iter().zip(&patterns);
        let curves = members.map(|(member, p)| (member, &*p.calculated, &*p.background));
        let path = beside(path, &format!("{file}-{number}"));
        write_calculated(&path, &reached.values.experiment, curves)?;
    }
    Ok(())
}

/// Carries out a request that starts a job and waits for its end.
fn work(
    project: &Project,
    request: Request,
    mut each: impl FnMut(usize, &JobStatus),
) -> Result<JobStatus, Error> {
    let Reply::Started(job) = project.execute(request)? else {
        unreachable!("this request starts a job");
    };
    let mut seen = 0;
    loop {
        let status = job.wait_beyond(seen);
        for index in seen..status.files.len() {
            each(index, &status);
        }
        seen = status.files.len();
        if status.end.is_some() {
            return Ok(status);
        }
    }
}

fn write(path: &Path, header: &[&str], columns: &[&[f64]]) -> Result<(), Error> {
    std::fs::write(path, braggfit::io::table_for(path, header, columns))
        .map_err(|error| format!("{}: {error}", path.display()))?;
    Ok(())
}

/// Where one pattern goes: of several, `out.csv` becomes `out-<pattern>.csv`.
fn place(path: &Path, experiment: &Experiment, name: &str) -> PathBuf {
    if experiment.patterns.len() == 1 {
        return path.to_owned();
    }
    beside(path, name)
}

/// `out.csv` becomes `out-<name>.csv`.
fn beside(path: &Path, name: &str) -> PathBuf {
    let stem = path.file_stem().unwrap_or_default().to_string_lossy();
    let end = (path.extension()).map_or_else(String::new, |e| format!(".{}", e.to_string_lossy()));
    path.with_file_name(format!("{stem}-{name}{end}"))
}

/// Name of the first column of a pattern.
fn axis(setup: &Setup) -> &'static str {
    if TimeOfFlight::of(setup).is_some() {
        "time_us"
    } else if EnergyDispersive::of(setup).is_some() {
        "energy_kev"
    } else if IntensityList::of(setup).is_some() {
        "number"
    } else if PairDistribution::of(setup).is_some() {
        "r_angstrom"
    } else {
        "two_theta"
    }
}

fn write_data(path: &Path, experiment: &Experiment) -> Result<(), Error> {
    for member in &experiment.patterns {
        let setup = &member.setup;
        let none = braggfit::engine::EngineError::NoWeighting;
        let (Some(sigma), Some(used)) = (setup.errors(), setup.sigma()) else {
            return Err(none.into());
        };
        let weight: Vec<f64> = used.iter().map(|s| 1.0 / (s * s)).collect();
        write(
            &place(path, experiment, &member.name),
            &[axis(setup), "observed", "sigma", "weight"],
            &[
                &setup.data.two_theta,
                &setup.data.intensity,
                &sigma,
                &weight,
            ],
        )?;
    }
    Ok(())
}

/// The patterns that a fit had, with what it made of them.
fn of_patterns<'a>(
    experiment: &'a Experiment,
    outcome: &'a Outcome,
) -> impl Iterator<Item = (&'a Member, &'a Fitted)> {
    fitted(experiment, outcome).filter_map(|(member, own)| Some((member, own?)))
}

/// Calculated pattern and background of every pattern.
fn write_calculated<'a>(
    path: &Path,
    experiment: &Experiment,
    curves: impl Iterator<Item = (&'a Member, &'a [f64], &'a [f64])>,
) -> Result<(), Error> {
    for (member, calculated, background) in curves {
        let data = &member.setup.data;
        let difference: Vec<f64> = (data.intensity.iter().zip(calculated))
            .map(|(o, c)| o - c)
            .collect();
        write(
            &place(path, experiment, &member.name),
            &[
                axis(&member.setup),
                "observed",
                "calculated",
                "background",
                "difference",
            ],
            &[
                &data.two_theta,
                &data.intensity,
                calculated,
                background,
                &difference,
            ],
        )?;
    }
    Ok(())
}

fn parameters(project: &Project) {
    for (name, param) in &project.snapshot().params {
        let state = match &param.state {
            State::Fixed => "fixed".to_owned(),
            State::Free { min, max } => format!("free {min:?} {max:?}"),
            State::Tied(formula) => format!("= {formula}"),
        };
        println!("{name:<28} {:>16.8}  {state}", param.value);
    }
}

fn structure(phases: &[Phase]) {
    for phase in phases {
        let cell = phase.cell().map(|v| format!("{v:.6}")).join(" ");
        println!("phase {}: cell {cell}", phase.name);
        for site in phase.sites() {
            println!(
                "  {:<6} {:<3} x {:.6} y {:.6} z {:.6} occ {:.4} uiso {}",
                site.label,
                site.element,
                site.xyz[0],
                site.xyz[1],
                site.xyz[2],
                site.occupancy,
                site.u_iso
                    .map_or_else(|| "-".to_owned(), |u| format!("{u:.5}")),
            );
            if let Some(u) = site.u_aniso {
                let [u11, u22, u33, u23, u13, u12] = u.map(|u| format!("{u:.5}"));
                println!("         u11 {u11} u22 {u22} u33 {u33} u12 {u12} u13 {u13} u23 {u23}");
            }
        }
    }
}

/// Once for the patterns that agree on them.
fn structures(outcome: &Outcome) {
    let shown = |phase: &Phase| {
        (
            phase.name.clone(),
            format!("{:?}{:?}", phase.cell(), phase.sites()),
        )
    };
    let first: Vec<_> = outcome.patterns[0].phases.iter().map(shown).collect();
    structure(&outcome.patterns[0].phases);
    for pattern in &outcome.patterns[1..] {
        let own: Vec<Phase> = (pattern.phases.iter())
            .filter(|phase| !first.contains(&shown(phase)))
            .cloned()
            .collect();
        if !own.is_empty() {
            println!("pattern {}:", pattern.name);
            structure(&own);
        }
    }
}

/// What was read of a CIF otherwise than it is written, with the name of its phase.
fn of_cifs(experiment: &Experiment) -> Vec<String> {
    let mut found = Vec::new();
    for phase in (experiment.patterns.iter()).flat_map(|pattern| &pattern.setup.phases) {
        for note in braggfit::pcr::cif_notes(phase) {
            if !found.contains(&note) {
                found.push(note);
            }
        }
    }
    found
}

/// Those of the CIFs come from [`note_files`].
fn of_engine(warnings: &[String], experiment: &Experiment) {
    let told = of_cifs(experiment);
    let (warnings, notes) = sorted(warnings, experiment);
    let warnings = warnings.iter().filter(|own| !told.contains(own));
    for note in notes {
        println!("note: {note}");
    }
    for warning in warnings {
        println!("warning: {warning}");
    }
}

fn report(method: Method, project: &Project, outcome: &Outcome) {
    match &outcome.status {
        Status::Converged => println!("status: converged"),
        Status::NotConverged(reason) => println!("status: NOT CONVERGED ({reason})"),
        Status::Cancelled => println!("status: CANCELLED"),
    }
    println!("iterations: {}", outcome.iterations);
    for value in outcome.values.iter().filter(|v| v.at_bound) {
        let held_by = value.held_by.join("; ");
        println!("at bound: {} = {:.8}: {held_by}", value.name, value.value);
    }
    for (a, b) in &outcome.unresolved {
        println!("unresolved correlation: {a} / {b}");
    }
    of_engine(&outcome.warnings, &project.snapshot().experiment);
    if method == Method::Rietveld {
        for problem in problems_of(outcome) {
            println!("warning: {problem}");
        }
    }
    let (judged, _) = of_fit(&project.snapshot().experiment, method, outcome);
    for text in &judged.carriers {
        println!("warning: {text}");
    }
    factors(&outcome.factors);
    if let Some(deviance) = outcome.deviance {
        println!("deviance of the counts: {deviance:.3}");
    }
    if outcome.patterns.len() > 1 {
        for pattern in &outcome.patterns {
            print!("pattern {}: ", pattern.name);
            factors(&pattern.factors);
        }
    }
    let snapshot = project.snapshot();
    for (member, fitted) in of_patterns(&snapshot.experiment, outcome) {
        let list = IntensityList::of(&member.setup);
        if list.as_ref().is_some_and(|list| list.flipping.is_some()) {
            println!(
                "list {}: R(ratio) {:.3}%  wR(ratio) {:.3}%",
                fitted.name,
                100.0 * fitted.factors.rp,
                100.0 * fitted.factors.rwp
            );
        } else if list.is_some() {
            println!(
                "list {}: R(F²) {:.3}%  wR(F²) {:.3}%  R(F) {:.3}%",
                fitted.name,
                100.0 * fitted.factors.rp,
                100.0 * fitted.factors.rwp,
                100.0 * IntensityList::r_of_f(&member.setup.data.intensity, &fitted.calculated)
            );
        }
    }
    println!("{}", judged.counts());
    for pattern in &judged.patterns {
        for line in pattern.more() {
            println!("{}: {line}", pattern.name);
        }
    }
    for net in &judged.net_moments {
        println!("net moment of {}: {}", net.phase, net.text());
    }
    for value in &outcome.values {
        let esd = value
            .esd
            .map_or_else(|| "-".to_owned(), |e| format!("{e:.3e}"));
        println!("{:<28} {:>16.8}  esd {esd}", value.name, value.value);
    }
    for own in &outcome.restraints {
        println!(
            "restraint {}: {:.5}  target {} ± {}  chi2 {:.2}",
            own.restraint.quantity,
            own.value,
            own.restraint.target,
            own.restraint.sigma,
            own.chi2()
        );
    }
    for pattern in &outcome.patterns {
        let empty = pattern.fractions.is_empty() && pattern.textures.is_empty();
        if outcome.patterns.len() > 1 && !empty {
            println!("pattern {}:", pattern.name);
        }
        fractions(&pattern.fractions);
        for Texture {
            phase,
            distribution,
        } in &pattern.textures
        {
            println!(
                "texture {phase:<24} index {:>7.3}  lowest density {:.3}",
                distribution.index, distribution.lowest
            );
        }
    }
}

fn factors(f: &RFactors) {
    println!(
        "Rp {:.3}%  Rwp {:.3}%  Rexp {:.3}%  chi2 {:.3}  unexplained {:.1}%  ({} points, {} free)",
        100.0 * f.rp,
        100.0 * f.rwp,
        100.0 * f.rexp,
        f.chi2,
        100.0 * f.unexplained,
        f.points,
        f.free
    );
}

fn fractions(fractions: &[Fraction]) {
    for fraction in fractions {
        let esd = (fraction.esd).map_or_else(|| "-".to_owned(), |e| format!("{:.3}", 100.0 * e));
        let factor = (fraction.microabsorption)
            .map_or_else(String::new, |f| format!("  Brindley factor {f:.3}"));
        println!(
            "weight fraction {:<16} {:>7.3}%  esd {esd}{factor}",
            fraction.phase,
            100.0 * fraction.value
        );
    }
}

fn note_left_out(project: &Project) {
    for note in project.snapshot().notes() {
        println!("note: {note}");
    }
}

fn note_files(input: Option<&Input>, path: &Path, project: &Project) {
    note_left_out(project);
    let snapshot = project.snapshot();
    let experiment = &snapshot.experiment;
    let told = of_cifs(experiment);
    let notes = (input.iter()).flat_map(|input| input.notes(folder(path), project));
    for note in notes.filter(|note| !told.contains(note)) {
        println!("note: {note}");
    }
    for note in told {
        println!("warning: {note}");
    }
}

fn note_missing_factors(project: &Project) {
    let snapshot = project.snapshot();
    for note in without_form_factors(&snapshot.experiment) {
        println!("warning: {note}");
    }
    let mut noted = Vec::new();
    for setup in snapshot.experiment.patterns.iter().map(|m| &m.setup) {
        if !setup.radiation.is_x_ray() {
            continue;
        }
        for phase in &setup.phases {
            if phase.anomalous == Anomalous::default() && !noted.contains(&&phase.name) {
                println!(
                    "note: {} is calculated without f′ and f″; anomalous = \"table\" in its [[phase]] adds them",
                    phase.name
                );
                noted.push(&phase.name);
            }
        }
    }
}

fn note_no_phase(project: &Project, consequence: &str) {
    let snapshot = project.snapshot();
    let mut setups = snapshot.experiment.patterns.iter().map(|m| &m.setup);
    if setups.all(|setup| setup.phases.is_empty()) {
        println!("note: there is no phase; {consequence}");
    }
}

/// Every stage in turn; whether they ended in a solution. `last` gets the outcome of the
/// last one tried.
fn stages(
    input: Option<&Input>,
    project: &Project,
    method: Method,
    cycles: Option<&Path>,
    last: impl Fn(&Outcome) -> Result<(), Error>,
) -> Result<bool, Error> {
    let staged = input.map_or(&[][..], |input| &input.stages);
    if let Some(input) = input {
        input.check_stages(project)?;
    }
    let stages = staged.len().max(1);
    let mut number = 0;
    for stage in 0..stages {
        if let (Some(input), Some(free)) = (input, staged.get(stage)) {
            input.free_stage(project, free)?;
        }
        let status = {
            let Reply::Started(job) = project.execute(Request::Refine { method })? else {
                unreachable!("this request starts a job");
            };
            if let Some(path) = cycles {
                write_cycles(&job, path, &mut number)?;
            }
            job.wait()
        };
        let (outcome, committed) = match status.end {
            Some(End::Refined { outcome, committed }) => (outcome, committed),
            Some(End::Failed(reason)) => return Err(reason.into()),
            _ => unreachable!("a refinement that ended"),
        };
        println!("== stage {} of {stages}", stage + 1);
        report(method, project, &outcome);
        if committed.is_some() && stage + 1 < stages {
            continue;
        }
        last(&outcome)?;
        if committed.is_none() {
            println!("the project keeps the values from before this stage");
            return Ok(false);
        }
        if outcome.factors.unexplained > UNEXPLAINED {
            println!(
                "NOT A SOLUTION: {:.0}% of the peak misfit is left; check the starting cell, zero, peak widths and structure",
                100.0 * outcome.factors.unexplained
            );
            return Ok(false);
        }
    }
    Ok(true)
}

fn refine(method: Method, args: &Refine) -> Result<ExitCode, Error> {
    let (mut input, project) = open(&args.input)?;
    if let Some(path) = &args.stages {
        input = Some(Input::staged(input, path)?);
    }
    note_files(input.as_ref(), &args.input, &project);
    note_no_phase(&project, "only the background is fitted");
    if method == Method::Rietveld {
        note_missing_factors(&project);
    }
    let cycles = args.cycles.as_deref();
    let solved = stages(input.as_ref(), &project, method, cycles, |outcome| {
        structures(outcome);
        if let Some(path) = &args.data {
            write_data(path, &project.snapshot().experiment)?;
        }
        if let Some(path) = &args.calc {
            let snapshot = project.snapshot();
            let experiment = &*snapshot.experiment;
            let curves = of_patterns(experiment, outcome);
            let curves = curves.map(|(member, own)| (member, &*own.calculated, &*own.background));
            write_calculated(path, experiment, curves)?;
        }
        Ok(())
    })?;
    if let Some(path) = args.save.clone() {
        project.execute(Request::Save { path })?;
    }
    Ok(if solved {
        ExitCode::SUCCESS
    } else {
        ExitCode::from(2)
    })
}

/// The files of the first pattern and of the others, and what is given for each.
type Chosen = (Vec<PathBuf>, Vec<FilesOf>, Option<XAxis>);

fn files_of_sequence(args: &Files) -> Result<Chosen, Error> {
    if let Some(list) = &args.list {
        let list = FileList::read(list)?;
        let (files, others) = list.of_patterns(&args.pattern)?;
        return Ok((files, others, list.x_axis));
    }
    let x_axis = match (&args.x_name, &args.x_values) {
        (Some(name), Some(values)) => Some(XAxis {
            name: name.clone(),
            unit: args.x_unit.clone(),
            values: parse_list(values).map_err(|reason| format!("--x-values: {reason}"))?,
        }),
        _ => None,
    };
    let count = args.pattern.len().max(1);
    let each = args.files.len() / count;
    if each * count != args.files.len() {
        let files = args.files.len();
        return Err(format!("{files} files are not as many for each of {count} patterns").into());
    }
    let others = args.pattern.iter().zip(args.files.chunks(each)).skip(1);
    let others = others.map(|(pattern, files)| FilesOf {
        pattern: pattern.clone(),
        files: files.to_vec(),
    });
    Ok((args.files[..each].to_vec(), others.collect(), x_axis))
}

fn sequence(args: &Files) -> Result<ExitCode, Error> {
    let (files, others, x_axis) = files_of_sequence(args)?;
    let (input, project) = open(&args.input)?;
    note_files(input.as_ref(), &args.input, &project);
    note_no_phase(&project, "only the background is fitted");
    let method = if args.lebail {
        Method::LeBail
    } else {
        note_missing_factors(&project);
        Method::Rietveld
    };
    let staged = input.as_ref().filter(|input| !input.stages.is_empty());
    let before = args.cycles.as_ref().map(|path| beside(path, "0"));
    if staged.is_some() && !stages(staged, &project, method, before.as_deref(), |_| Ok(()))? {
        return Ok(ExitCode::from(2));
    }
    let request = Request::Sequence(Sequence {
        method,
        pattern: args.pattern.first().cloned(),
        files,
        others,
        frames: args.frames,
        start: match args.start {
            Begin::Last => Start::Last,
            Begin::Initial => Start::Initial,
        },
        rwp_factor: args.rwp_factor,
        x_axis,
        table: args.table.clone(),
        cycles: args.cycles.is_some(),
    });
    let mut unwritten = None;
    let status = work(&project, request, |index, status| {
        let result = &status.files[index];
        for note in &result.notes {
            println!("note: {}: {note}", result.item);
        }
        let others = result.others.iter().map(|item| format!(", {item}"));
        let others: String = others.collect();
        let item = &result.item;
        print!("{} of {}  {item}{others}: ", index + 1, status.file_count);
        match &result.end {
            FileEnd::Accepted(fit) => {
                print!("accepted  ");
                factors(&fit.report.factors);
            }
            FileEnd::Rejected(fit) => {
                match &fit.report.status {
                    Status::NotConverged(reason) => print!("NOT CONVERGED ({reason})  "),
                    _ => print!("NOT A SOLUTION  "),
                }
                factors(&fit.report.factors);
            }
            FileEnd::Failed(reason) => println!("FAILED ({reason})"),
        }
        if !result.values.is_empty() {
            let values = result.values.iter();
            let values = values.map(|(quantity, value)| format!("{quantity} {value}"));
            println!("  from the file: {}", values.collect::<Vec<_>>().join(", "));
        }
        for warning in result.warnings() {
            println!("  warning: {warning}");
        }
        if let (Some(path), None, false) = (
            &args.cycles,
            &unwritten,
            matches!(result.end, FileEnd::Failed(_)),
        ) {
            unwritten = write_cycles_of(&project, status.id, index + 1, path).err();
        }
    })?;
    if let Some(error) = unwritten {
        return Err(error);
    }
    match status.end {
        Some(End::Failed(reason)) => return Err(reason.into()),
        Some(End::Sequence {
            table: Some(reason),
            ..
        }) => {
            return Err(format!("the table is incomplete: {reason}").into());
        }
        _ => {}
    }
    let tally = status.tally();
    let summary = status.summary(args.against.as_deref())?;
    if tally.accepted > 1 {
        for own in &summary.quantities {
            println!("{}: {}", own.name, own.text(&summary.against));
        }
    }
    println!("{}", tally.verdict(status.file_count));
    Ok(if tally.accepted == status.file_count {
        ExitCode::SUCCESS
    } else {
        ExitCode::from(2)
    })
}

fn serve(args: &Serve) -> Result<ExitCode, Error> {
    let own = args.input.as_deref().and_then(Path::parent);
    let own = own.filter(|folder| !folder.as_os_str().is_empty());
    let folder = (args.folder.as_deref()).or(own).unwrap_or(Path::new("."));
    let folders = Folders::new(folder, args.export.as_deref())?;
    let opened = (args.input.as_deref())
        .map(|path| braggfit::cli::read(braggfit::mcp::Source::File(path)))
        .transpose()?;
    let project = opened.map(|opened| opened.project);
    let server = Server::new(project, folders, Arc::new(braggfit::cli::read));
    let Some(port) = args.http else {
        server.stdio()?;
        return Ok(ExitCode::SUCCESS);
    };
    let given = std::env::var("BRAGGFIT_MCP_TOKEN").ok();
    let random = given.is_none();
    let token = given.map_or_else(braggfit::mcp::new_token, Ok)?;
    let http = Http::start(server, port, token, &args.origin)?;
    eprintln!("MCP server at http://127.0.0.1:{}/", http.port());
    if random {
        eprintln!("token: {}", http.token());
    }
    http.wait();
    Ok(ExitCode::SUCCESS)
}

fn run(action: &Action) -> Result<ExitCode, Error> {
    match action {
        Action::Params { input } => {
            let (read, project) = open(input)?;
            note_files(read.as_ref(), input, &project);
            note_missing_factors(&project);
            parameters(&project);
        }
        Action::Calc { input, out, data } => {
            let (read, project) = open(input)?;
            note_files(read.as_ref(), input, &project);
            note_missing_factors(&project);
            let request = Request::Calculate { revision: None };
            let Reply::Calculated {
                snapshot,
                patterns: calculated,
            } = project.execute(request)?
            else {
                unreachable!("the reply to this request");
            };
            let warnings = calculated.iter().flat_map(|c| &c.warnings);
            let warnings: Vec<String> = warnings.cloned().collect();
            of_engine(&warnings, &snapshot.experiment);
            let members = snapshot.experiment.patterns.iter().zip(&calculated);
            let curves = members.map(|(member, c)| (member, &*c.calculated, &*c.background));
            write_calculated(out, &snapshot.experiment, curves)?;
            if let Some(path) = data {
                write_data(path, &snapshot.experiment)?;
            }
        }
        Action::Simulate {
            input,
            out,
            seed,
            counts,
            from,
            to,
            step,
        } => {
            let steps = match (*from, *to, *step) {
                (Some(from), Some(to), Some(step)) => Some(Steps { from, to, step }),
                _ => None,
            };
            let project = match steps {
                Some(_) if !is_project(input) => {
                    let read = Input::read(input)?.without_data();
                    read.project(folder(input))?
                }
                _ => open(input)?.1,
            };
            note_left_out(&project);
            note_missing_factors(&project);
            let simulation = Simulation {
                seed: *seed,
                counts: *counts,
                steps,
            };
            let experiment = Arc::clone(&project.snapshot().experiment);
            for member in &experiment.patterns {
                let found = simulated(&project, None, Some(&member.name), simulation)?;
                std::fs::write(place(out, &experiment, &member.name), found.text())?;
            }
        }
        Action::Representations {
            input,
            atom,
            wave,
            phase,
            displacements,
            irreps,
            sublattices,
        } => {
            let project = match is_project(input) {
                true => open(input)?.1,
                false => Input::read(input)?.without_data().project(folder(input))?,
            };
            let phase = magnetic::phase(&project.snapshot(), phase.as_deref())?;
            let position = magnetic::site(&phase, atom)?.xyz;
            let quantity = match displacements {
                true => Quantity::Displacement,
                false => Quantity::Moment,
            };
            let own = braggfit::cli::own(irreps.as_deref(), sublattices.as_deref())?;
            let found = magnetic::choices(&phase, position, *wave, quantity, &own)?;
            print!("{}", magnetic::listed(&found));
        }
        Action::SimulateCrystal {
            input,
            out,
            from,
            to,
            pattern,
            phase,
            wavelength,
            counts,
            seed,
            field,
            orientation,
            polarization,
            flipper,
        } => {
            let project = match is_project(input) {
                true => open(input)?.1,
                false => Input::read(input)?.without_data().project(folder(input))?,
            };
            note_missing_factors(&project);
            let field = match orientation {
                Some(Matrix(rows)) => Some(FieldAt::Orientation(*rows)),
                None => field.map(FieldAt::Along),
            };
            let asked = CrystalSimulation {
                phase: phase.clone(),
                from: *from,
                to: *to,
                wavelength: *wavelength,
                counts: *counts,
                seed: *seed,
                polarized: field.map(|field| Polarized {
                    field,
                    polarization: *polarization,
                    flipper: *flipper,
                }),
            };
            let found = simulated_crystal(&project, None, pattern.as_deref(), asked)?;
            std::fs::write(out, found.text()?)?;
            println!("{} reflections", found.list.observations.len());
        }
        Action::AnomalousDifference {
            input,
            pattern,
            reference,
            out,
        } => {
            let project = open(input)?.1;
            note_missing_factors(&project);
            let text = contrast(&project, None, pattern, reference)?.text();
            match out {
                Some(path) => std::fs::write(path, text)?,
                None => print!("{text}"),
            }
        }
        Action::Correlations {
            input,
            above,
            matrix,
        } => {
            let found = Correlations::of(&open(input)?.1.snapshot())?;
            match matrix {
                true => print!("{}", found.text()),
                false => print!("{}", found.pairs_text(*above)),
            }
        }
        Action::Density {
            input,
            pattern,
            phase,
            map,
            from,
            columns,
            f000,
            scale,
            moment,
            along,
            d_min,
            d_max,
            sigmas,
            step,
            peaks,
            plane,
            height,
            contour,
            out,
        } => {
            let synthesis = Synthesis {
                of: map_of(*moment, *along)?,
                kind: *map,
                d_min: *d_min,
                d_max: *d_max,
                sigmas: *sigmas,
                step: *step,
                peaks: *peaks,
            };
            let project = open(input)?.1;
            let (pattern, phase) = (pattern.as_deref(), phase.as_deref());
            let found = match from {
                None => density(&project, None, pattern, phase, synthesis)?,
                Some(path) => {
                    let from = Given {
                        path: path.clone(),
                        columns: columns.clone(),
                        whole: f000.unwrap_or(0.0),
                        scale: scale.unwrap_or(1.0),
                    };
                    given(&project, None, None, phase, &from, synthesis)?
                }
            };
            let cut = plane.map(|hkl| {
                found.section(AskedSection {
                    hkl,
                    height: height.unwrap_or_default(),
                    contour: *contour,
                })
            });
            match (cut.transpose()?, out) {
                (Some(cut), Some(path)) => std::fs::write(path, cut.file(path)?)?,
                (Some(cut), None) => print!("{}", cut.text()),
                (None, Some(path)) => std::fs::write(path, found.file(path)?)?,
                (None, None) => print!("{}", found.text()),
            }
        }
        Action::Reflections {
            input,
            pattern,
            phase,
            out,
            fullprof_pow,
        } => {
            let project = open(input)?.1;
            let layout = match fullprof_pow {
                true => Pow::FullProf,
                false => Pow::Manual,
            };
            let found = reflections(&project, None, pattern.as_deref(), phase.as_deref())?;
            match out {
                Some(path) => {
                    std::fs::write(path, file_text(&project, None, &found, path, layout)?)?
                }
                None => print!("{}", text(&found)),
            }
        }
        Action::Resolution {
            input,
            pattern,
            out,
        } => {
            let snapshot = open(input)?.1.snapshot();
            let pattern = pattern_name(&snapshot, pattern.as_deref())?;
            let file = file_of_pattern(&snapshot, &pattern)?;
            match out {
                Some(path) => std::fs::write(path, file)?,
                None => print!("{file}"),
            }
        }
        Action::Pairs {
            input,
            pattern,
            phase,
            reach,
            out,
        } => {
            let snapshot = open(input)?.1.snapshot();
            let pattern = pattern_name(&snapshot, pattern.as_deref())?;
            let found = pairs::listed(&snapshot, &pattern, phase.as_deref(), *reach)?;
            match out {
                Some(path) => std::fs::write(path, pairs::text(&found))?,
                None => print!("{}", pairs::text(&found)),
            }
        }
        Action::Cif {
            input,
            pattern,
            phase,
            out,
        } => {
            let snapshot = open(input)?.1.snapshot();
            let (pattern, phase) = (pattern.as_deref(), phase.as_deref());
            let path = out.as_deref().unwrap_or(Path::new(""));
            let file = braggfit::mcp::view::structure_file(&snapshot, pattern, phase, path)?;
            match out {
                Some(path) => std::fs::write(path, file)?,
                None => std::io::stdout().write_all(&file)?,
            }
        }
        Action::Archive {
            input,
            with,
            picture,
            out,
        } => {
            let project = open(input)?.1;
            let further = Further {
                items: with.as_deref(),
                picture: picture.as_deref(),
            };
            let path = out.as_deref().unwrap_or(Path::new(""));
            let text = paper::file(&project, None, further, path)?;
            match out {
                Some(path) => std::fs::write(path, text)?,
                None => std::io::stdout().write_all(text.as_bytes())?,
            }
        }
        Action::Pcr { input, out, anyway } => {
            let snapshot = open(input)?.1.snapshot();
            let made = ControlFile::new(&snapshot, out)?;
            let read = |path: &Path| Ok(open(path).map_err(|e| e.to_string())?.1);
            let lost = made.lost(&snapshot, &read);
            if !anyway && let Some(refusal) = lost.refusal() {
                return Err(format!("{refusal}\n--anyway writes it all the same").into());
            }
            made.write(false)?;
            if !lost.told().is_empty() {
                eprintln!("{}", lost.told());
            }
        }
        Action::Draw {
            input,
            out,
            phase,
            cells,
            arrows,
            length,
            reach,
            centre,
            corners,
            map,
            envelopes,
            domain,
            mode,
        } => {
            let look = Look {
                mode: mode.read()?,
                envelopes: *envelopes,
                domain: *domain,
                map: map.clone(),
                cells: cells.as_deref().and_then(|cells| cells.try_into().ok()),
                arrows: *arrows,
                length: *length,
                bonds: reach.map(|reach| Coordination {
                    centre: centre.clone(),
                    corners: polyhedra::names(corners),
                    reach,
                }),
            };
            let made = drawing(&open_structure(input)?, None, phase.as_deref(), &look, out)?;
            std::fs::write(out, made.text)?;
            println!("{}", made.about);
        }
        Action::Geometry { input, reach } => {
            let request = Request::Geometry {
                revision: None,
                reach: *reach,
            };
            let project = open_structure(input)?;
            note_no_phase(&project, "distances and angles are of its atoms");
            let Reply::Geometry { found, .. } = project.execute(request)? else {
                unreachable!("the reply to this request");
            };
            for Found {
                quantity,
                value,
                esd,
            } in found
            {
                let esd = esd.map_or_else(|| "-".to_owned(), |e| format!("{e:.4}"));
                println!("{value:>10.4}  esd {esd:<8} {quantity}");
            }
        }
        Action::Restraints {
            input,
            reach,
            distances,
            angles,
        } => {
            let soft = Soft {
                reach: *reach,
                distances: Some(*distances).filter(|sigma| *sigma != 0.0),
                angles: Some(*angles).filter(|sigma| *sigma != 0.0),
            };
            for restraint in restraints::made(&open_structure(input)?, None, soft)? {
                print!("{}", input::restraint(&restraint));
            }
        }
        Action::Polyhedra {
            input,
            phase,
            centre,
            corners,
            reach,
            shape,
            step,
        } => {
            let asked = Coordination {
                centre: centre.clone(),
                corners: polyhedra::names(corners),
                reach: *reach,
            };
            let project = open_structure(input)?;
            print!(
                "{}",
                polyhedra::polyhedra(&project, None, phase.as_deref(), asked.clone(), *step)?
                    .text()
            );
            if let Some(path) = shape {
                let made = polyhedra::shape(&project, None, phase.as_deref(), asked)?;
                std::fs::write(path, made.text)?;
                println!("# {} in {}", made.about, path.display());
            }
        }
        Action::Valences {
            input,
            phase,
            charges,
            pair,
            table,
            reach,
        } => {
            let mut pairs = pair.clone();
            if let Some(table) = table {
                pairs.extend(valence::read(table)?.pairs);
            }
            let asked = Valences {
                charges: valence::charges(charges)?,
                pairs,
                reach: *reach,
            };
            let project = open_structure(input)?;
            let found = valence::valences(&project, None, phase.as_deref(), asked)?;
            print!("{}", found.text());
        }
        Action::Charges {
            input,
            phase,
            charges,
            pair,
            table,
        } => {
            let mut pairs = pair.clone();
            if let Some(table) = table {
                pairs.extend(valence::read(table)?.pairs);
            }
            let asked = Valences {
                charges: valence::charges(charges)?,
                pairs,
                ..Valences::default()
            };
            let project = open_structure(input)?;
            let found = valence::find_charges(&project, None, phase.as_deref(), asked)?;
            print!("{}", found.text());
        }
        Action::ValenceMap {
            input,
            ion,
            phase,
            charges,
            pair,
            table,
            well,
            energy,
            radii,
            screening,
            reach,
            step,
            above,
            out,
        } => {
            let asked = landscape::Asked {
                revision: None,
                phase: phase.clone(),
                ion: ion.clone(),
                charges: valence::charges(charges)?,
                pairs: pair.clone(),
                table: table.clone(),
                wells: well.clone(),
                energy: *energy,
                radii: landscape::radii(radii)?,
                screening: *screening,
                reach: *reach,
                step: Some(*step),
                above: *above,
            };
            let found = landscape::landscape(&open_structure(input)?, &asked)?;
            match out {
                Some(path) => std::fs::write(path, found.file(path)?)?,
                None => print!("{}", found.text()),
            }
        }
        Action::Survey(args) => return survey::run(args),
        Action::Rietveld(args) => return refine(Method::Rietveld, args),
        Action::Lebail(args) => return refine(Method::LeBail, args),
        Action::Sequence(args) => return sequence(args),
        Action::Search(args) => return search::run(args),
        Action::Peaks(args) => peaks::run(args)?,
        Action::Index(args) => return index::run(args),
        Action::Propagation(args) => return waves::run(args),
        Action::Fragment(args) => fragment::run(args)?,
        Action::Zone(args) => zone::run(args)?,
        Action::Combine(args) => combine::run(args)?,
        Action::Pattern(asked) => change::run(asked)?,
        Action::Cell(args) => lattice::run(args)?,
        Action::Axes(args) => axes::run(args)?,
        Action::Lower(args) => axes::lower(args)?,
        Action::StackLayers(args) => axes::stack(args)?,
        Action::RandomMoments(args) => axes::random_moments(args)?,
        Action::RandomDisplacements(args) => axes::random_displacements(args)?,
        Action::Groups(args) => groups::find(args)?,
        Action::Absences(args) => absences::run(args)?,
        Action::MagneticGroup(args) => groups::magnetic(args)?,
        Action::MagneticSubgroups(args) => groups::lower(args)?,
        Action::ModulatedSite(args) => groups::modulated_site(args)?,
        Action::SuperspaceGroups(args) => groups::with_waves(args)?,
        Action::Reduce(args) => crystal::reduction(args)?,
        Action::ReciprocalPlane(args) => planes::plane(args)?,
        Action::Twins(args) => crystal::twins(args)?,
        Action::TwinDomains(args) => crystal::domains(args)?,
        Action::Layers(asked) => layers::run(asked)?,
        Action::Calculator(asked) => calculate::calculator(asked)?,
        Action::Mcp(args) => return serve(args),
    }
    Ok(ExitCode::SUCCESS)
}

fn main() -> ExitCode {
    run(&Cli::parse().command).unwrap_or_else(|error| {
        eprintln!("error: {error}");
        ExitCode::FAILURE
    })
}
