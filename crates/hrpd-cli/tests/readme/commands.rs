//! The commands of the `sh` blocks and of the prose. They run in one folder, which has the
//! projects and lists that they name.

use super::*;

#[path = "../../../hrpd-io/tests/support/nxazint.rs"]
mod nxazint;
use nxazint::Azint;

/// Input files by name, without the ending: phases, wavelength and what else they have.
const MODELS: [(&str, &str); 10] = [
    ("edge", "[[phase]]\nname = \"LaB6\"\ncif = \"LaB6.cif\"\n"),
    ("far", "[[phase]]\nname = \"LaB6\"\ncif = \"LaB6.cif\"\n"),
    (
        "pbso4",
        "[[phase]]\nname = \"PbSO4\"\ncif = \"PbSO4.cif\"\n",
    ),
    ("li2o", "[[phase]]\nname = \"Li2O\"\ncif = \"Li2O.cif\"\n"),
    ("model", MAGNETIC),
    (
        "cold",
        "[[phase]]\nname = \"A\"\ncif = \"A.cif\"\n[parameters]\n\"A/scale\" = 1\n",
    ),
    (
        "wave",
        "[[phase]]\nname = \"g\"\ncif = \"A.cif\"\n[phase.modulated]\nwave = [0, 0, 0.31]\n\
         period = { incommensurate = { order = 1 } }\noperations = [\"x1,x2,x3,x4,1\"]\n\
         [[phase.modulated.atoms]]\nsite = \"Mn1\"\n\
         position = [{ cosine = [0.02, 0, 0], sine = [0, 0, 0] }]\n",
    ),
    (
        "modes",
        "[[phase]]\nname = \"PbSO4\"\ncif = \"PbSO4.cif\"\namplitudes = [\"Q1\"]\n[parameters]\n\
         \"PbSO4/O1/x\" = { tie = \"0.32 + 0.7 * {PbSO4/amplitude_Q1}\" }\n",
    ),
    ("solve", SEARCH),
    ("faulted", FAULTED),
];
const MAGNETIC: &str = "[[phase]]\nname = \"A\"\ncif = \"A.cif\"\n[phase.magnetic]\nwaves = [[0, 0, 0.5]]\n\
                        [[phase.magnetic.moments.atoms]]\nname = \"Mn\"\nsite = \"Mn1\"\n\
                        form_factor = { slater = { power = 4, zeta = 8 } }\n\
                        moments = [{ real = [4, 0, 0] }]\n";
const FAULTED: &str = "[[phase]]\nname = \"L\"\ncif = \"LaB6.cif\"\nsymmetry = [\"x,y,z\"]\n\
                       faults = { layers = [{ name = \"A\", atoms = [\"La\", \"B\"] }], transitions = [\
                       { from = \"A\", to = \"A\", shift = [0, 0, 1] }, \
                       { from = \"A\", to = \"A\", shift = [0.5, 0, 1], probability = 0.1 }] }\n";
const SEARCH: &str = "[[phase]]\nname = \"A\"\ncif = \"A.cif\"\n[search]\nintensities = \"list.int\"\n\
                      options = { runs = 2, seed = 1, cycles = 20 }\n";

const SULFATE: &str = "data_a\n_cell_length_a 10\n_cell_length_b 10\n_cell_length_c 10\n\
                       _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n\
                       _space_group_name_Hall 'P 1'\nloop_\n_atom_site_label\n\
                       _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n\
                       _atom_site_fract_z\nPb1 Pb 0 0 0\nS1 S 0.5 0.5 0.5\n\
                       O1 O 0.585 0.585 0.585\nO2 O 0.415 0.415 0.585\n\
                       O3 O 0.415 0.585 0.415\nO4 O 0.585 0.415 0.415\n";

const MOLECULE: &str = "peroxide\n\n\n  4  3  0  0  0  0            999 V2000\n    \
                        0.0000    0.0000    0.0000 O   0  0\n    \
                        1.4600    0.0000    0.0000 O   0  0\n   \
                        -0.1700    0.9500    0.0000 H   0  0\n    \
                        1.6300   -0.3500    0.8800 H   0  0\n  \
                        1  2  1  0\n  1  3  1  0\n  2  4  1  0\nM  END\n$$$$\n";

/// Commands in the prose, and what stands in place of signs that are no values.
const COMMANDS: &[(&str, &[(&str, &str)])] = &[
    (
        "hrpd simulate examples/lab6-4b-truth.toml --from 5 --to 70 --step 0.003 --counts 50000 --out examples/lab6.xye",
        // Another command reads the file at the same time.
        &[("examples/lab6.xye", "again.xye")],
    ),
    ("hrpd rietveld examples/lab6-4b-sim.toml", &[]),
    ("hrpd zone cold.toml", &[]),
    ("hrpd help rietveld", &[]),
    ("hrpd pcr pbso4.toml --out pbso4.pcr", &[]),
    ("hrpd sequence lab6.h5 --list run.txt", &[]),
    (
        "hrpd layers draw faulted.toml --layers 60 --seed 2 --hold \"11-20: A\"",
        &[],
    ),
    (
        "hrpd layers rod faulted.toml 1 0 --from 0 --to 3 --out rod.txt",
        &[],
    ),
    (
        "hrpd layers image faulted.toml --plane h0l --to 3 --out plane.png",
        &[],
    ),
    (
        "hrpd layers structure faulted.toml --layers 60 --seed 2 --out stack.cif",
        &[],
    ),
    (
        "hrpd anomalous-difference joint.h5 --pattern edge --reference far --out difference.txt",
        &[],
    ),
    (
        "hrpd calculator matter CeO2 --units 4 --cell \"5.411 5.411 5.411 90 90 90\" --wavelength 1.5406",
        &[],
    ),
    ("hrpd calculator molecule molecule.sdf", &[]),
    (
        "hrpd calculator molecule molecule.sdf --body own --cell \"6 7 8 90 105 90\" --group \"P 21/c\" --cif own.cif",
        &[],
    ),
    ("hrpd calculator symmetry \"P n m a\"", &[]),
    (
        "hrpd calculator positions --cif sulfate.cif --along 0.9 O1 O2",
        &[],
    ),
    (
        "hrpd calculator displacements --cell \"5 6 7 90 100 90\" \"0.01 0.012 0.02 0 0.003 0\"",
        &[],
    ),
    ("hrpd calculator matrices \"P I\" \"b a -c\"", &[]),
    (
        "hrpd calculator orientation \"0 -0.2 0; 0.2 0 0; 0 0 0.1\"",
        &[],
    ),
    ("hrpd calculator star \"P m -3 m\" \"0 0 1/2\"", &[]),
    ("hrpd calculator ions Fe3+ Dy3+", &[]),
    ("hrpd calculator radii radii.txt \"Fe3+ 6 HS\" O2-", &[]),
    (
        "hrpd calculator faces --cell \"5 5 8 90 90 90\" --group \"P 4/m m m\" \"1 0 0 0.05\" \"0 0 1 0.02\"",
        &[],
    ),
    ("hrpd calculator file crystal.p4p", &[]),
    ("hrpd index lines.txt --as d", &[]),
    (
        "hrpd absences fit.hrpd --to 40",
        &[("fit.hrpd", "profile.hkl --system tetragonal")],
    ),
    (
        "hrpd axes project.json phase \"1 0 1; 0 1 0; -1 0 0\" --save new.json",
        &[("project.json phase", "pbso4.h5 PbSO4")],
    ),
    (
        "hrpd lower project.json phase \"-x,-y,-z; -x+1/2,-y,z+1/2\" --save new.json",
        &[("project.json phase", "pbso4.h5 PbSO4")],
    ),
    (
        "hrpd stack-layers project.json phase Mn --save new.json",
        &[("project.json phase Mn", "pbso4.h5 PbSO4 Pb")],
    ),
    (
        "hrpd random-displacements model.toml phase --box 0.2 --supercell 4,4,4 --seed 1 --save disorder.json",
        &[("model.toml phase", "pbso4.h5 PbSO4"), ("4,4,4", "2,1,1")],
    ),
    (
        "hrpd random-moments fit.h5 phase --size 4 --save start.json",
        &[("fit.h5 phase", "domains.toml A")],
    ),
    (
        "hrpd axes new.json phase standard --save usual.json",
        &[("phase", "PbSO4")],
    ),
    (
        "hrpd cell \"a b c α β γ\"",
        &[("a b c α β γ", "4 5 6 90 100 90")],
    ),
    ("hrpd cif lab6.h5 --out lab6.cif", &[]),
    (
        "hrpd archive lab6.h5 --out lab6-archive.cif --with items.cif",
        &[],
    ),
    (
        "hrpd archive lab6.h5 --out lab6-report.html --with items.cif --picture lab6.svg",
        &[],
    ),
    (
        "hrpd combine difference sample.xye can.xye --factors 1,0.8 --out less.xye",
        &[],
    ),
    ("hrpd correlations lab6.h5 --above 0.5", &[]),
    ("hrpd density lab6.h5", &[]),
    (
        "hrpd draw lab6.h5 --out lab6.vesta --reach 3.1 --centre La --corners B",
        &[],
    ),
    ("hrpd geometry lab6.h5 --reach 2.5", &[]),
    ("hrpd geometry pbso4.cif", &[("pbso4.cif", "sulfate.cif")]),
    ("hrpd magnetic-group \"Pn'ma'\" --point \"0.5 0 0\"", &[]),
    (
        "hrpd magnetic-group \"-x+1/2,-y,z+1/2,-1; -x,y+1/2,-z,1; -x,-y,-z,-1\"",
        &[],
    ),
    (
        "hrpd magnetic-group \"-P 4n' 1'u : -a/4-b/4,a/4-b/4,c;-1/8,-1/8,0\"",
        &[],
    ),
    (
        "hrpd magnetic-group \"P_c4/mcc\" --in project.hrpd --phase name --wave 0,0,0.5",
        &[("project.hrpd --phase name", "lab6.h5 --phase LaB6")],
    ),
    (
        "hrpd magnetic-subgroups --in project.hrpd --phase name --no-grey",
        &[("project.hrpd --phase name", "lab6.h5 --phase LaB6")],
    ),
    ("hrpd magnetic-subgroups \"Pnma1'\" --all", &[]),
    (
        "hrpd modulated-site \"-x1,x2,-x3,-x4,1; x1,x2,x3,x4+1/2,-1\" --point \"0 0.2 0\"",
        &[],
    ),
    (
        "hrpd modulated-site --in project.hrpd --phase name",
        &[("project.hrpd --phase name", "wave.toml --phase g")],
    ),
    ("hrpd superspace-groups \"P n m a\"", &[]),
    ("hrpd superspace-groups 62.442 --pick 4", &[]),
    (
        "hrpd superspace-groups --in project.hrpd --phase name",
        &[("project.hrpd --phase name", "wave.toml --phase g")],
    ),
    (
        "hrpd polyhedra pbso4.h5 --centre S --corners O --reach 2.2",
        &[],
    ),
    (
        "hrpd pattern derivative sample.xye --points 7 --out slope.xye",
        &[],
    ),
    (
        "hrpd pattern convert sample.xye --from angle:1.5406 --to Q --out q.xye",
        &[],
    ),
    (
        "hrpd pattern efficiency flat.xye --smooth polynomial:101 --out efficiency.xye",
        &[],
    ),
    (
        "hrpd pattern correct sample.xye --efficiency efficiency.xye --out corrected.xye",
        &[],
    ),
    (
        "hrpd pattern adjust sample.xye --shift 0.02 --background 15 --step 0.02 --out even.xye",
        &[],
    ),
    (
        "hrpd pattern adjust many.dat --as columns:1,3 --factor 2 --out third.xye",
        &[],
    ),
    (
        "hrpd pattern integrate sample.xye --from 20 --to 24 --ends 5",
        &[],
    ),
    ("hrpd peaks data.toml --table found.dic", &[]),
    ("hrpd peaks data.toml --williamson-hall sample.whp", &[]),
    (
        "hrpd peaks data.toml --widths widths.irf --refine U,V,W --hold X=0,Y=0",
        &[],
    ),
    (
        "hrpd fragment pbso4.h5 S --whole --without-bonds Pb-O --body so4 --save with-so4.h5",
        &[],
    ),
    (
        "hrpd twin-domains --ub \"0.2 0 0; 0 0.2 0; 0 0 0.1\" --ub \"0 -0.2 0; 0.2 0 0; 0 0 0.1\"",
        &[],
    ),
    (
        "hrpd reduce crystal.hkl --format hklf4 --cell \"5 6 7 90 90 90\" --out merged.txt",
        &[],
    ),
    ("hrpd pairs nacl.json --reach 5 --out pairs.txt", &[]),
    ("hrpd reflections lab6.h5 --out lab6.cif", &[]),
    ("hrpd resolution lab6.h5 --out lab6.irf", &[]),
    (
        "hrpd representations model.toml --atom Mn1 --wave 0,0,0.5",
        &[],
    ),
    (
        "hrpd restraints lab6.h5 --reach 2.1 --distances 0.02 --angles 2",
        &[],
    ),
    (
        "hrpd rietveld solved.h5 --stages FILE",
        &[("FILE", "stages.toml")],
    ),
    (
        "hrpd rietveld … --cycles fit.xy",
        &[("…", "pbso4.toml --stages scale.toml")],
    ),
    (
        "hrpd rietveld … --save fit.h5",
        &[("…", "pbso4.toml --stages scale.toml")],
    ),
    (
        "hrpd sequence … --table run.csv",
        &[("…", "lab6.h5 run/*.xye")],
    ),
    (
        "hrpd sequence … --cycles fit.xy",
        &[("…", "lab6.h5 run/*.xye")],
    ),
    (
        "hrpd simulate model.toml --out made.xye --seed 1 --counts 10000",
        &[],
    ),
    (
        "hrpd simulate-crystal model.toml --out made.hkl --from 5 --to 60",
        &[],
    ),
    (
        "hrpd reciprocal-plane 0 0 1 --cell \"5.411 5.411 5.411 90 90 90\" --group \"F m -3 m\" --d-min 0.8 --out plane.svg",
        &[],
    ),
    (
        "hrpd twins --cell \"3.84 3.89 11.7 90 90 90\" --group \"P m m m\"",
        &[],
    ),
    ("hrpd charges pbso4.h5", &[]),
    ("hrpd survey PbSO4.cif Li2O.cif --table bvparm.cif", &[]),
    (
        "hrpd valence-map li2o.h5 --ion Li+ --charges Li=1,O=-2 --pair \"Li+ O2- 1.17 0.52\"",
        &[],
    ),
    (
        "hrpd valences pbso4.h5 --charges Pb=2,S=6,O=-2 --table bvparm.cif",
        &[],
    ),
    (
        "hrpd-pcr convert one.cfl --out FOLDER",
        &[("FOLDER", "converted")],
    ),
];

/// The first serves until its client goes, the second opens a window, and the others are run by the
/// tests of hrpd-gui.
const NOT_RUN: [&str; 5] = [
    "hrpd mcp [input] --folder DIR [--export DIR]",
    "hrpd-gui [input]",
    "hrpd-gui picture model.toml model.png",
    "hrpd-gui picture lab6.h5 lab6.png --plane 1,1,0 --cells 2 2 1 --without-bonds La-B \
     --surface difference --level 0.4",
    "hrpd-gui picture --help",
];
/// Crates and the names of the programs, no commands.
const NAMES: [&str; 3] = ["hrpd", "hrpd-gui", "hrpd-project"];
/// Opens a window.
const WINDOW: &str = "target/release/hrpd-gui lab6.h5";

pub const VALENCES: &str = "data_made\nloop_\n_valence_param_atom_1\n_valence_param_atom_1_valence\n\
                        _valence_param_atom_2\n_valence_param_atom_2_valence\n_valence_param_Ro\n\
                        _valence_param_B\n_valence_param_ref_id\nPb 2 O -2 2.0 0.4 made\nS 6 O -2 1.6 0.4 made\n";
const CFL: &str = "Title made up\nCell 5 6 7 90 95 90\nSpgr P 21/c\nAtom Zn Zn 0.1 0.2 0.3 0.5 1.0\n\
                   HKL-OBS a.hkl\nWAVE 1.5\nRADIATION Neutrons\nVary xyz 0 1 0 1\nOPTIMIZE Fobs-Fcal 1.0\n";

const SCALE: &str = "[[stage]]\nfree = [\"*/scale\", \"*/background/0\"]\n";

const LEVELS: &str =
    "hrpd valence-map li2o.h5 --ion Li+ --charges Li=1,O=-2 --pair \"Li+ O2- 1.17 0.52\" @";
const SECTION: &str = "hrpd density lab6.h5 --plane 1,-1,0 @";

/// Options with their values in the prose, and a command that takes them at the place of `@`.
const OPTIONS: &[(&str, &str)] = &[
    (
        "--background 15",
        "hrpd pattern adjust sample.xye @ --out flat-background.xye",
    ),
    (
        "--as fullprof:3",
        "hrpd pattern adjust scans.dat @ --factor 2 --out scans.xye",
    ),
    (
        "--level 1",
        "hrpd reciprocal-plane 0 0 1 --cell \"5 6 7 90 90 90\" --d-min 1 @",
    ),
    (
        "--in pbso4.toml --shown calculated",
        "hrpd reciprocal-plane 0 1 0 @",
    ),
    (
        "--file crystal.hkl --format hklf4",
        "hrpd reciprocal-plane --cell \"5 6 7 90 90 90\" @",
    ),
    (
        "--angles settings.txt --wavelength 1.5406",
        "hrpd reciprocal-plane 0 0 1 --cell \"5 6 7 90 90 90\" --d-min 1 @",
    ),
    (
        "--distance 150",
        "hrpd reciprocal-plane 0 0 1 --cell \"5 6 7 90 90 90\" --angles places.txt --wavelength 1 @",
    ),
    (
        "--ub \"0.2 0 0; 0 0.2 0; 0 0 0.1\"",
        "hrpd reciprocal-plane 0 0 1 --d-min 1 @",
    ),
    ("--waves \"0 0 0.31\"", "hrpd superspace-groups 62 @"),
    ("--count 2", "hrpd superspace-groups 62 @"),
    (
        "--harmonics \"1; 2\"",
        "hrpd modulated-site \"-x1,x2,-x3,-x4\" --point \"0 0.2 0\" @",
    ),
    (
        "--amplitudes \"D 1 0.01 0 0 0 0 0\"",
        "hrpd modulated-site \"-x1,x2,-x3,-x4\" --point \"0 0.2 0\" @",
    ),
    (
        "--axes \"2 0 0; 0 1 0; 0 0 1\"",
        "hrpd magnetic-subgroups \"Pnma1'\" @",
    ),
    ("--kind 4", "hrpd magnetic-subgroups \"P-11'\" @"),
    (
        "--pick 3 --point \"0.5 0 0\"",
        "hrpd magnetic-subgroups \"Pnma1'\" @",
    ),
    (
        "--against \"sample/temperature (K)\"",
        "hrpd sequence frames.toml frames.h5 --table frames.csv @",
    ),
    (
        "--along u,v,w",
        "hrpd density model.h5 --moment --along 1,0,0",
    ),
    (
        "--amplitudes Q1",
        "hrpd draw modes.toml --out modes.vesta @",
    ),
    (
        "--wave 0,0,0.5 --representation 2",
        "hrpd draw pbso4.toml --out one.vesta @",
    ),
    (
        "--atoms Pb --vectors 1,3",
        "hrpd draw pbso4.toml --out one.vesta --wave 0,0,0.5 --representation 1 @",
    ),
    (
        "--arrows displacements",
        "hrpd draw wave.h5 --out wave.vesta @",
    ),
    (
        "--axes \"a,-c,b;1/2,0,0\"",
        "hrpd calculator symmetry \"P n m a\" @",
    ),
    (
        "--atoms S1,O1,O2,O3,O4",
        "hrpd calculator molecule sulfate.cif @",
    ),
    ("--domain 2", "hrpd draw domains.toml --out model.vesta @"),
    ("--cells 1 1 4", "hrpd draw model.h5 --out model.vesta @"),
    (
        "--cells 3 3 2",
        "hrpd layers structure faulted.toml --cycle 1,2 --out stack.vesta @",
    ),
    (
        "--cycle 1,2",
        "hrpd layers structure faulted.toml --out stack.cif @",
    ),
    (
        "--counts 10000",
        "hrpd simulate-crystal model.toml --out made.hkl --from 5 --to 60 @",
    ),
    (
        "--field 0,0,1",
        "hrpd simulate-crystal ferro.toml --out made.hkl --from 5 --to 60 @ --polarization 0.9 --flipper 0.95",
    ),
    (
        "--frames \"1 to 500 by 10\"",
        "hrpd sequence frames.toml frames.h5 @",
    ),
    (
        "--frames \"2 to 9\"",
        "hrpd sequence frames.toml frames.h5 @",
    ),
    ("--frame c", "hrpd calculator positions --cif sulfate.cif @"),
    ("--frames 3", "hrpd sequence frames.toml frames.h5 @"),
    ("--http PORT", ""),
    ("--lebail fit.json", "hrpd index data.toml @"),
    ("--wavelength 1.5406", "hrpd index angles.txt --as 2theta @"),
    ("--error 0.01", "hrpd index lines.txt --as d @"),
    ("--lines 40 --impurities 30", "hrpd index data.toml @"),
    ("--d-max 4", "hrpd density lab6.h5 @"),
    ("--from own.txt", "hrpd density lab6.h5 @"),
    ("--from entropy.pgrid", "hrpd density lab6.h5 @"),
    (
        "--columns \"h k l Fo Fc phase - sigma\"",
        "hrpd density lab6.h5 --from amplitudes.txt @",
    ),
    ("--f000 118", "hrpd density lab6.h5 --from own.txt @"),
    ("--scale 0.5", "hrpd density lab6.h5 --from own.txt @"),
    (
        "--shape sulfur.dat",
        "hrpd polyhedra pbso4.h5 --centre S --corners O --reach 2.2 @",
    ),
    (
        "--shown observed",
        "hrpd reciprocal-plane 0 0 1 --in lab6.h5 --d-min 1 @",
    ),
    ("--sigmas 3", "hrpd density lab6.h5 @"),
    ("--longest 12 --beta 90,125", "hrpd index data.toml @"),
    ("--methods zones", "hrpd index data.toml @"),
    (
        "--zone \"4.157 2.94 90\"",
        "hrpd index data.toml --methods zones @",
    ),
    (
        "--span \"11.41 16.16\"",
        "hrpd index data.toml --methods zones @",
    ),
    ("--try-file found.sum", "hrpd index data.toml @"),
    (
        "--try \"4.16 4.16 4.16 90 90 90\"",
        "hrpd index data.toml @",
    ),
    ("--map difference", "hrpd density lab6.h5 @ --out lab6.mem"),
    (
        "--map lab6.grd",
        "hrpd density lab6.h5 --out lab6.grd && hrpd draw lab6.h5 --out lab6.vesta @",
    ),
    ("--map observed --out lab6.mem", "hrpd density lab6.h5 @"),
    (
        "--monitor-to 1000",
        "hrpd combine sum sample.xye can.xye --monitors 1000,1200 @ --out sum.xye",
    ),
    (
        "--monitors 1000,1200",
        "hrpd combine sum sample.xye can.xye @ --out sum.xye",
    ),
    ("--orders 2", "hrpd propagation cold.toml @"),
    ("--points 90", "hrpd propagation cold.toml @"),
    ("--vector \"0.5 0 0.5\"", "hrpd zone cold.toml @"),
    ("--supercell 4", "hrpd propagation cold.toml @"),
    ("--supercell 2,2,6", "hrpd propagation cold.toml @"),
    (
        "--cell-within 0.02",
        "hrpd propagation cold.toml --supercell 2 @",
    ),
    (
        "--cell-within 0.02,0.1",
        "hrpd propagation cold.toml --supercell 2 @",
    ),
    (
        "--origin \"0 0 0.25\"",
        "hrpd axes pbso4.h5 PbSO4 \"1 0 0; 0 1 0; 0 0 1\" --save moved.h5 @",
    ),
    ("--out a.ace", "hrpd cif model.h5 @"),
    ("--out a.mcif", "hrpd cif model.h5 @"),
    ("--out calc.itx", "hrpd calc lab6.h5 @"),
    ("--out calc.tsv", "hrpd calc lab6.h5 @"),
    ("--out lab6.cdr", "hrpd reflections lab6.h5 @"),
    ("--out lab6.edma", "hrpd reflections lab6.h5 @"),
    ("--out lab6.fou", "hrpd density lab6.h5 @"),
    ("--out lab6.hkl", "hrpd reflections lab6.h5 @"),
    ("--out lab6.inflip", "hrpd reflections lab6.h5 @"),
    ("--out lab6.inp", "hrpd density lab6.h5 @"),
    ("--out lab6.ins", "hrpd reflections lab6.h5 @"),
    (
        "--out lab6.int",
        "hrpd lebail examples/lab6-lebail.toml --save lebail.h5 && hrpd reflections lebail.h5 @",
    ),
    ("--out lab6.mstf", "hrpd reflections model.h5 @"),
    ("--out lab6.pow", "hrpd reflections lab6.h5 @"),
    ("--out lab6.prf", "hrpd density lab6.h5 @"),
    ("--out lab6.sir", "hrpd reflections lab6.h5 @"),
    ("--out map.ccp4", LEVELS),
    ("--out map.ccp4", "hrpd density lab6.h5 @"),
    ("--out map.grd", LEVELS),
    ("--out map.grd", "hrpd density lab6.h5 @"),
    ("--out map.txt", LEVELS),
    ("--out merged.int", "hrpd reflections list.toml @"),
    ("--out peaks.txt", "hrpd density lab6.h5 @"),
    ("--charges Fe=3", "hrpd charges pbso4.h5 --charges S=6"),
    (
        "--ion Li+",
        "hrpd survey Li2O.cif --pair \"Li+ O2- 1.17 0.52\" --map @",
    ),
    ("--out survey.csv", "hrpd survey Li2O.cif PbSO4.cif @"),
    ("--out plane.png", SECTION),
    ("--out plane.txt", SECTION),
    (
        "--pair \"Pb2+ O2- 2.112 0.37\"",
        "hrpd valences pbso4.h5 --charges Pb=2,S=6,O=-2 --pair \"S6+ O2- 1.624 0.37\" @",
    ),
    ("--plane 1,-1,0 --height 0.5", "hrpd density lab6.h5 @"),
    (
        "--pattern edge --pattern far",
        "hrpd sequence joint.h5 edge.xye edge.xye far.xye far.xye @",
    ),
    (
        "--point \"0.02 1/4 0.99\"",
        "hrpd calculator symmetry \"P n m a\" @",
    ),
    (
        "--group \"x,-y,z,-1; x+1/2,y+1/2,z,1; x,y,z+1/2,-1\"",
        REDUCE_BY,
    ),
    (
        "--group \"Pn'ma'\"",
        "hrpd reduce crystal.hkl --format hklf4 --cell \"5 6 7 90 90 90\" @ --out merged.txt",
    ),
    (
        "--group 62.448",
        "hrpd reduce crystal.hkl --format hklf4 --cell \"5 6 7 90 90 90\" @ --out merged.txt",
    ),
    (
        "--group \"Pnma(0,0,g)ss0\"",
        "hrpd reduce crystal.hkl --format hklf4 --cell \"5 6 7 90 90 90\" --wave \"0 0 0.31\" @ --out merged.txt",
    ),
    (
        "--group \"-x1,x2,x3,x4+1/2; -x1,-x2,-x3,-x4\"",
        "hrpd reduce crystal.hkl --format hklf4 --cell \"5 6 7 90 90 90\" --wave \"0 0 0.31\" @ \
         --out merged.txt",
    ),
    (
        "--indices 4",
        "hrpd reduce satellites.txt --format columns --wave \"0 0 0.31\" --group mmm @ \
         --out merged.txt",
    ),
    (
        "--order \"2\"",
        "hrpd reduce crystal.hkl --format hklf4 --cell \"5 6 7 90 90 90\" --wave \"0 0 0.31\" \
         --group \"-x1,x2,x3,x4+1/2\" @ --out merged.txt",
    ),
    (
        "--order \"1 -1\"",
        "hrpd reduce crystal.hkl --format hklf4 --cell \"5 6 7 90 90 90\" --wave \"0 0 0.31\" \
         --wave \"0 0.23 0\" --group \"-x1,x2,x3,x4,x5\" @ --out merged.txt",
    ),
    ("--reject 5", REDUCE),
    (
        "--powder powder.int",
        "hrpd reduce crystal.hkl --format hklf4 --cell \"5 6 7 90 90 90\" --group mmm @",
    ),
    (
        "--overlap 0.5",
        "hrpd reduce crystal.hkl --format hklf4 --cell \"5 6 7 90 90 90\" --group mmm \
         --twin \"-1 0 0; 0 1 0; 0 0 1\" @ --out merged.txt",
    ),
    (
        "--domain-group \"R -3 m\"",
        "hrpd reduce crystal.hkl --format hklf4 --cell \"5 5 7 90 90 120\" --group -1 \
         --twin \"-1 0 0; 0 -1 0; 0 0 1\" @ --out merged.txt",
    ),
    (
        "--settings FILE",
        "hrpd search solve.h5 --settings settings.toml",
    ),
    (
        "--irreps own.json",
        "hrpd representations own.toml --atom Mn1 --wave 0,0,0.5 @",
    ),
    (
        "--sublattices \"0.9 0.8 0.7; 0.1 0.2 0.3\"",
        "hrpd representations own.toml --atom Mn1 --wave 0,0,0.5 @",
    ),
    ("--smooth fourier:6", "hrpd peaks data.toml @"),
    ("--smooth polynomial:7", "hrpd peaks data.toml @"),
    (
        "--step 0.05",
        "hrpd polyhedra pbso4.h5 --centre S --corners O --reach 2.2 @",
    ),
    ("--weight 203.8 --density 4.71", "hrpd index data.toml @"),
    ("--within 3=0.02", "hrpd peaks data.toml @"),
    ("--start initial", "hrpd sequence lab6.h5 run/*.xye @"),
    (
        "--subgroup 3",
        "hrpd calculator symmetry \"P n m a\" --subgroups 4 @",
    ),
    ("--subgroups 4", "hrpd calculator symmetry \"P n m a\" @"),
    (
        "--take N",
        "hrpd search solve.toml --save taken.h5 --take 1",
    ),
    ("--wave \"0 0 0.31\"", REDUCE),
    (
        "--well \"O2- 2.07\"",
        "hrpd valence-map li2o.h5 --ion Li+ --charges Li=1,O=-2 --pair \"Li+ O2- 1.17 0.52\" @ \
         --radii Li=0.76 --screening 0.7",
    ),
    (
        "--x-name temperature --x-unit K --x-values \"300 290 280\"",
        "hrpd sequence lab6.h5 run/*.xye @",
    ),
];
const REDUCE_BY: &str =
    "hrpd reduce crystal.hkl --format hklf4 --cell \"5 6 7 90 90 90\" @ --out merged.txt";
const REDUCE: &str = "hrpd reduce crystal.hkl --format hklf4 --cell \"5 6 7 90 90 90\" --group mmm @ --out merged.txt";

fn wing(name: &str, wavelength: f64) -> String {
    format!(
        "[[pattern]]\nname = \"{name}\"\n[pattern.data]\nfile = \"{name}.xye\"\nsampling = \"point\"\n\
         [pattern.instrument]\nwavelength = {wavelength}\npolarization = 0.5\n"
    )
}

fn input(name: &str, wavelength: f64, radiation: &str, rest: &str) -> String {
    format!(
        "[data]\nfile = \"{name}.xye\"\nsampling = \"point\"\n[instrument]\nwavelength = {wavelength}\n\
         {radiation}\n[model]\nbackground_terms = 1\n{rest}"
    )
}

/// The folder of the commands: the examples of the repository, and data simulated from models.
fn prepared(name: &str, readme: &Readme) -> PathBuf {
    let folder = folder(name);
    let write = |name: &str, text: &str| std::fs::write(folder.join(name), text).unwrap();
    let run = |line: &str| {
        let why = failure(&shell(&folder, line));
        assert!(why.is_none(), "{line}: {}", why.unwrap());
    };
    // The first lines of a cubic cell of 4.157 Å.
    write(
        "lines.txt",
        "4.157\n2.9394\n2.4\n2.0785\n1.8591\n1.6971\n1.4697\n1.3857\n",
    );
    write(
        "angles.txt",
        "21.357\n30.385\n37.442\n43.507\n48.958\n53.989\n63.219\n67.548\n",
    );
    write(
        "satellites.txt",
        "1 2 3 1 10 1\n-1 2 3 1 11 1\n1 2 3 0 20 1\n",
    );
    for name in ["examples", "run", "data/nist660c"] {
        std::fs::create_dir_all(folder.join(name)).unwrap();
    }
    for file in std::fs::read_dir(root().join("examples")).unwrap() {
        let file = file.unwrap();
        std::fs::copy(file.path(), folder.join("examples").join(file.file_name())).unwrap();
    }
    inputs::fill(&folder);
    write("own.json", tools::IRREPS);
    let scans = [
        format!("a title\n\n\n{:31.3}{:54.3}\n  10\n", 10.0, 0.1),
        format!("{:2}{:8}", 1, 40).repeat(10),
    ];
    write("scans.dat", &(scans.concat() + "\n"));
    write("many.dat", "x a b\n10 1 2\n11 1 3\n12 1 4\n");
    write("own.txt", "1 0 0 12.5 0\n1 1 0 30 0\n");
    write("settings.txt", "8.9 90 0\n8.9 0 0\n");
    write("places.txt", "3 -2 8.9 90 0\n0 5 8.9 0 0\n");
    std::fs::write(folder.join("entropy.pgrid"), cubic_map()).unwrap();
    write(
        "amplitudes.txt",
        "1 0 0 12.5 12 180 7 0.1\n1 1 0 30 31 0 7 0.2\n",
    );
    write(
        "own.cif",
        &cif(
            [4.0, 5.0, 6.0, 90.0, 90.0, 90.0],
            "P -1",
            "Mn1 Mn 0.1 0.2 0.3 1 0.01\n",
        ),
    );
    write(
        "own.toml",
        "[instrument]\nwavelength = 1.5\nradiation = \"neutron\"\n\
         [[phase]]\nname = \"A\"\ncif = \"own.cif\"\n",
    );
    write(
        "Li2O.cif",
        &cif(
            [4.6, 4.6, 4.6, 90.0, 90.0, 90.0],
            "F m -3 m",
            "Li Li 0.25 0.25 0.25 1 0.02\nO O 0 0 0 1 0.01\n",
        ),
    );
    for (name, phases) in MODELS {
        let (wavelength, radiation) = match name {
            "edge" => (0.99, "polarization = 0.5"),
            "far" => (0.7, "polarization = 0.5"),
            "model" | "cold" => (2.4, "radiation = \"neutron\""),
            _ => (1.54, "polarization = 0.5"),
        };
        write(
            &format!("{name}.toml"),
            &input(name, wavelength, radiation, phases),
        );
    }
    write(
        "joint.toml",
        &format!(
            "[[phase]]\nname = \"LaB6\"\ncif = \"LaB6.cif\"\n{}{}",
            wing("edge", 0.99),
            wing("far", 0.7)
        ),
    );
    write(
        "ferro.toml",
        &input(
            "model",
            2.4,
            "radiation = \"neutron\"",
            &MAGNETIC.replace("[0, 0, 0.5]", "[0, 0, 0]"),
        ),
    );
    write(
        "list.toml",
        "[data]\nfile = \"crystal.hkl\"\n[data.intensities]\nformat = \"hklf4\"\n\
         [instrument]\nwavelength = 1.54\npolarization = 0.5\n[[phase]]\nname = \"A\"\ncif = \"A.cif\"\n",
    );
    let domains = "magnetic_domains = [{ rotation = [[-1, 0, 0], [0, -1, 0], [0, 0, 1]] }]";
    write(
        "domains.toml",
        &format!(
            "[data]\nfile = \"crystal.hkl\"\n[data.intensities]\nformat = \"hklf4\"\n\
             [instrument]\nwavelength = 1.54\nradiation = \"neutron\"\n{}",
            MAGNETIC.replace("[phase.magnetic]", &format!("{domains}\n[phase.magnetic]"))
        ),
    );
    write("settings.toml", SEARCH.split_once("[search]\n").unwrap().1);
    write("one.cfl", CFL);
    write("molecule.sdf", MOLECULE);
    write("sulfate.cif", SULFATE);
    write("crystal.p4p", "CELL 10 10 10 90 90 90 1000\n");
    write("lab6.svg", "<svg xmlns=\"http://www.w3.org/2000/svg\"/>");
    write("items.cif", "data_items\n_diffrn_ambient_temperature 295\n");
    write("radii.txt", "Fe3+ VI HS 0.65 0.79\nO2- VI 1.5 1.4\n");
    let (_, data) = readme
        .blocks
        .iter()
        .find(|(_, text)| text.contains("unknown.xy"))
        .unwrap();
    write("data.toml", data);

    // Data to take the points from; `simulate` then puts its counts in their place.
    let points = |first: f64, count: i32| -> String {
        let at = |n| first + 0.02 * f64::from(n);
        (0..count)
            .map(|n| format!("{:.2} 100 10\n", at(n)))
            .collect()
    };
    for name in ["pbso4", "li2o", "model", "wave", "edge", "far"] {
        write(&format!("{name}.xye"), &points(10.0, 4500));
        run(&format!(
            "hrpd simulate {name}.toml --out made.xye --counts 10000 && mv made.xye {name}.xye"
        ));
    }
    write(
        "scale.toml",
        "[[stage]]\nfree = [\"*/scale\", \"*/background/0\"]\n",
    );
    write("stages.toml", "[[stage]]\nfree = [\"PbSO4/scale\"]\n");
    write(
        "a.hkl",
        "0 0 2 10 0.1\n1 0 1 20 0.1\n1 1 0 30 0.1\n0 1 1 15 0.1\n",
    );
    write(
        "profile.hkl",
        "h k l\n1 0 1 8 20 0.1 15 0.1\n1 1 0 4 30 0.1 20 0.1\n0 0 2 2 10 0.1 25 0.1\n",
    );
    // The model has the nuclear reflections of the cold one, and satellites besides.
    run("cp model.xye cold.xye && cp A.cif Mn1.cif");
    run(
        "cp pbso4.xye sample.xye && cp pbso4.xye can.xye && cp pbso4.xye modes.xye && cp pbso4.xye solve.xye && cp pbso4.xye faulted.xye",
    );
    write("data/nist660c/100a.xye", &points(20.0, 5000));
    run(
        "hrpd simulate examples/lab6.toml --out made.xye --counts 10000 && mv made.xye data/nist660c/100a.xye",
    );
    run(
        "cp data/nist660c/100a.xye run/a.xye && cp run/a.xye run/b.xye && cp run/a.xye run/c.xye && echo 'run/a.xye 5' > run.txt",
    );
    run(
        "hrpd simulate examples/lab6-4b-truth.toml --from 5 --to 70 --step 0.003 --counts 50000 --out examples/lab6.xye",
    );
    frames(&folder);
    folder
}

/// Nine frames of one pattern, whose temperatures the file has.
fn frames(folder: &Path) {
    let data = hrpd_io::Pattern::read(&folder.join("pbso4.xye")).unwrap();
    let errors = data.sigma.clone().unwrap();
    let flat = data.two_theta.iter().map(|x| format!("{x} 1000 32\n"));
    std::fs::write(folder.join("flat.xye"), flat.collect::<String>()).unwrap();
    let file = Azint {
        wavelength: Some(1.54),
        errors: Some(vec![errors; 9]),
        temperature: Some((0..9).map(|n| 300.0 - 10.0 * f64::from(n)).collect()),
        ..Azint::new(data.two_theta, vec![data.intensity; 9])
    };
    file.write(&folder.join("frames.h5"));
    let input = std::fs::read_to_string(folder.join("pbso4.toml")).unwrap();
    let input = input.replace("pbso4.xye\"", "frames.h5\"\nframe = 1") + SCALE;
    std::fs::write(folder.join("frames.toml"), input).unwrap();
}

/// Runs all of them, two at a time, and gives those that fail.
fn failures(folder: &Path, lines: &[String]) -> Vec<String> {
    let next = std::sync::atomic::AtomicUsize::new(0);
    let work = || {
        let mut failed = Vec::new();
        while let Some(line) = lines.get(next.fetch_add(1, std::sync::atomic::Ordering::Relaxed)) {
            failed.extend(failure(&shell(folder, line)).map(|why| format!("{line}\n{why}")));
        }
        failed
    };
    std::thread::scope(|scope| {
        let other = scope.spawn(work);
        let mut failed = work();
        failed.extend(other.join().unwrap());
        failed
    })
}

fn told(failed: &[String]) {
    assert!(failed.is_empty(), "{}", failed.join("\n\n"));
}

#[test]
fn the_blocks_of_commands_run_line_by_line() {
    let readme = readme();
    let blocks = readme
        .blocks
        .iter()
        .filter(|(language, _)| language == "sh");
    let mut failed = Vec::new();
    for (at, (_, block)) in blocks.enumerate() {
        let folder = prepared(&format!("block{at}"), &readme);
        for line in block.lines().filter(|line| !line.starts_with("cargo ")) {
            let line = line.split(" #").next().unwrap().trim();
            let script = line.split(' ').find(|word| word.starts_with("scripts/"));
            if let Some(script) = script {
                assert!(root().join(script).is_file(), "{line}");
            } else if let Some((name, path)) =
                line.split_once('=').filter(|(name, _)| *name == "hrpd")
            {
                assert_eq!((name, path), ("hrpd", "target/release/hrpd"));
            } else if line != WINDOW {
                failed.extend(failure(&shell(&folder, line)).map(|why| format!("{line}\n{why}")));
            }
        }
    }
    told(&failed);
}

#[test]
fn commands_of_the_prose_run() {
    let readme = readme();
    let folder = prepared("commands", &readme);
    projects(&folder);
    let help = String::from_utf8(shell(&folder, "hrpd --help").stdout).unwrap();
    let known = |name: &str| {
        help.lines()
            .any(|line| line.split_whitespace().next() == Some(name))
    };
    let shown = readme.spans.iter().map(String::as_str);
    let shown = shown.filter(|span| span.starts_with("hrpd"));
    let shown = shown.filter(|span| !NAMES.contains(span));
    // `hrpd NAME` alone tells of a command and is no example.
    let (names, examples): (Vec<_>, Vec<_>) = shown.partition(|span| {
        span.strip_prefix("hrpd ")
            .is_some_and(|rest| !rest.contains(' '))
    });
    for name in names {
        assert!(known(&name[5..]), "{name}");
    }
    let entered = COMMANDS.iter().map(|(command, _)| *command);
    same_examples(examples, entered.chain(NOT_RUN));
    let lines: Vec<String> = (COMMANDS.iter())
        .map(|(command, values)| {
            let command = (*command).to_owned();
            values
                .iter()
                .fold(command, |line, (sign, value)| line.replace(sign, value))
        })
        .collect();
    told(&failures(&folder, &lines));
}

#[test]
fn options_of_the_prose_run() {
    let readme = readme();
    let folder = prepared("options", &readme);
    projects(&folder);
    let shown = readme.spans.iter().map(String::as_str);
    let (examples, names): (Vec<_>, Vec<_>) = shown
        .filter(|span| span.starts_with("--"))
        .partition(|span| span.contains(' '));
    same_examples(examples, OPTIONS.iter().map(|(option, _)| *option));
    let lines: Vec<String> = (OPTIONS.iter())
        .filter(|(_, command)| !command.is_empty())
        .map(|(option, command)| command.replace('@', option))
        .collect();
    told(&failures(&folder, &lines));

    let mut help = String::new();
    let top = String::from_utf8(shell(&folder, "hrpd --help").stdout).unwrap();
    let commands = top.lines().skip_while(|line| *line != "Commands:").skip(1);
    let first = |line: &str| {
        let word = line.split_whitespace().next();
        word.unwrap_or_default().to_owned()
    };
    let parts = |group: &str| -> Vec<String> {
        let own = shell(&folder, &format!("hrpd {group} --help"));
        let own = String::from_utf8(own.stdout).unwrap();
        let lines = own.lines().skip_while(|line| *line != "Commands:").skip(1);
        let names = lines.map(first).filter(|name| !name.is_empty());
        let names = names.take_while(|name| name != "help");
        names.map(|name| format!("{group} {name}")).collect()
    };
    let asked = (commands.map(first).take_while(|name| name != "help")).chain(
        ["calculator", "layers", "pattern"]
            .into_iter()
            .flat_map(parts),
    );
    for command in asked {
        help +=
            &String::from_utf8(shell(&folder, &format!("hrpd {command} --help")).stdout).unwrap();
    }
    help += &String::from_utf8(shell(&folder, "hrpd-pcr convert --help").stdout).unwrap();
    let known: BTreeSet<&str> =
        (help.split(|c: char| !c.is_ascii_alphanumeric() && c != '-')).collect();
    let unknown: Vec<_> = names
        .iter()
        .filter(|name| !known.contains(**name))
        .collect();
    assert!(unknown.is_empty(), "no command has {unknown:?}");
}

/// Of VESTA's format, cos 2πx + cos 2πy + cos 2πz in the cell of LaB6.
fn cubic_map() -> Vec<u8> {
    const N: i32 = 8;
    let mut file: Vec<u8> = [3i32, 0, 0, 0]
        .iter()
        .flat_map(|v| v.to_le_bytes())
        .collect();
    file.extend([0; 80]);
    let head = [1, 0, 1, 3, N, N, N, N * N * N];
    file.extend(head.iter().flat_map(|v| v.to_le_bytes()));
    let cell = [4.1568f32, 4.1568, 4.1568, 90.0, 90.0, 90.0];
    file.extend(cell.iter().flat_map(|v| v.to_le_bytes()));
    let wave = |i: i32| (std::f32::consts::TAU * i as f32 / N as f32).cos();
    for i in 0..N * N * N {
        let value = wave(i % N) + wave(i / N % N) + wave(i / (N * N));
        file.extend(value.to_le_bytes());
    }
    file
}

/// The saved projects of the prose, after a fit each.
fn projects(folder: &Path) {
    let mut lines = vec!["hrpd rietveld examples/lab6.toml --save lab6.h5".to_owned()];
    for name in ["pbso4", "li2o", "model", "joint", "wave"] {
        lines.push(format!(
            "hrpd rietveld {name}.toml --stages scale.toml --save {name}.h5"
        ));
    }
    let distances = "[data]\nfile = \"nacl.gr\"\n[data.pair_distribution]\nqmax = 25\n[instrument]\nradiation = \"neutron\"\n\
                     [[phase]]\nname = \"NaCl\"\ncif = \"NaCl.cif\"\n[[stage]]\nfree = [\"*/scale\"]\n";
    std::fs::write(folder.join("nacl.toml"), distances).unwrap();
    let calc = "hrpd calc nacl.toml --out made.txt".to_owned();
    told(&failures(folder, &[calc]));
    let made = std::fs::read_to_string(folder.join("made.txt")).unwrap();
    let curve = made.lines().skip(1).map(|line| {
        let own: Vec<&str> = line.split_whitespace().collect();
        format!("{} {} 0.01\n", own[0], own[2])
    });
    std::fs::write(folder.join("nacl.gr"), curve.collect::<String>()).unwrap();
    lines.push("hrpd rietveld nacl.toml --save nacl.json".to_owned());
    told(&failures(folder, &lines));
    told(&failures(
        folder,
        &["hrpd lebail pbso4.toml --save solve.h5".to_owned()],
    ));
    std::fs::copy(folder.join("pbso4.h5"), folder.join("solved.h5")).unwrap();
}
