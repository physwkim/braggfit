//! `braggfit calculator`

use std::path::PathBuf;

use braggfit::cli::input::Error;
use braggfit::cli::print;
use braggfit::crystal::{
    AskBody, AskDisplacements, AskFaces, AskFile, AskIons, AskMatrices, AskMolecule,
    AskOrientation, AskPositions, AskRadii, AskStar, AskSymmetry, Calculate, Displacement, Frame,
    Matrix, Matter, Named, Radiation, Unit, Vector, calculate, input,
};

#[derive(Clone, clap::Subcommand)]
pub enum Calculator {
    /// d, Q, sin θ/λ, 2θ, multiplicity and absence of reflections
    Planes {
        /// "a b c α β γ" in Å and degrees
        #[arg(long, value_parser = input::cell)]
        cell: [f64; 6],
        /// A space group, for the multiplicities and absences
        #[arg(long, allow_hyphen_values = true)]
        group: Option<String>,
        /// Å, for 2θ
        #[arg(long)]
        wavelength: Option<f64>,
        /// All that are not absent down to this d, Å, instead of a list
        #[arg(long, conflicts_with = "hkl")]
        d_min: Option<f64>,
        /// "1 1 0", one or more
        #[arg(value_parser = input::vector, allow_hyphen_values = true)]
        hkl: Vec<Vector>,
    },
    /// One of d, 2θ, Q and sin θ/λ to the others
    Convert {
        value: f64,
        /// What the value is: "2theta", "d", "q" (4π sin θ/λ) or "s" (sin θ/λ)
        #[arg(long, default_value = "2theta", value_parser = Unit::from_word)]
        unit: Unit,
        /// Å, for 2θ
        #[arg(long)]
        wavelength: Option<f64>,
        /// Å, of the 2θ that is printed [default: --wavelength]
        #[arg(long)]
        to_wavelength: Option<f64>,
    },
    /// Angles between planes "(1 1 0)" and directions "[0 0 1]"
    Angles {
        /// "a b c α β γ" in Å and degrees
        #[arg(long, value_parser = input::cell)]
        cell: [f64; 6],
        #[arg(required = true, num_args = 2..)]
        of: Vec<String>,
    },
    /// Cell, indices and coordinates with other axes
    Transform {
        /// "a b c α β γ" in Å and degrees
        #[arg(long, value_parser = input::cell)]
        cell: [f64; 6],
        /// The new axes in the old ones, "0 1/2 1/2; 1/2 0 1/2; 1/2 1/2 0"; `braggfit reduce
        /// --transform` takes the same
        #[arg(long, value_parser = input::matrix, allow_hyphen_values = true)]
        axes: Matrix,
        /// The new origin in the old coordinates
        #[arg(long, value_parser = input::vector, allow_hyphen_values = true)]
        origin: Option<Vector>,
        /// h k l; once for each
        #[arg(long, value_parser = input::vector, allow_hyphen_values = true)]
        hkl: Vec<Vector>,
        /// u v w; once for each
        #[arg(long = "direction", value_parser = input::vector, allow_hyphen_values = true)]
        directions: Vec<Vector>,
        /// x y z; once for each
        #[arg(long = "point", value_parser = input::vector, allow_hyphen_values = true)]
        points: Vec<Vector>,
    },
    /// The distance of two points, the angle at the second of three, the torsion of four
    Points {
        /// "a b c α β γ" in Å and degrees
        #[arg(long, value_parser = input::cell)]
        cell: [f64; 6],
        /// A space group, for the shortest distance of two points and their equivalents
        #[arg(long, allow_hyphen_values = true)]
        group: Option<String>,
        /// "x y z"
        #[arg(value_parser = input::vector, allow_hyphen_values = true, num_args = 2..=4)]
        points: Vec<Vector>,
    },
    /// Positions in the cell and in Å in axes at right angles, and their centroid
    Positions {
        /// "a b c α β γ" in Å and degrees, instead of a CIF
        #[arg(long, value_parser = input::cell, required_unless_present = "cif")]
        cell: Option<[f64; 6]>,
        /// Atoms of this structure may be named
        #[arg(long, conflicts_with = "cell")]
        cif: Option<PathBuf>,
        /// "x y z" or the label of an atom of the CIF [default: all its atoms]
        #[arg(allow_hyphen_values = true)]
        of: Vec<String>,
        /// "a" for X along a and Z along c*, "c" for X along a* and Z along c
        #[arg(long, default_value = "a", value_parser = Frame::from_word)]
        frame: Frame,
        /// The numbers are Å in the axes at right angles
        #[arg(long)]
        cartesian: bool,
        /// Å from the first towards the second of two, for the hydrogen of a donor and its acceptor
        #[arg(long)]
        along: Option<f64>,
    },
    /// Displacement parameters as U, B and β, with the axes of their ellipsoids
    Displacements {
        /// What the values are: u, b (8π² U) or beta
        #[arg(long, default_value = "u", value_parser = Displacement::from_word)]
        kind: Displacement,
        /// "a b c α β γ" in Å and degrees; six values need it
        #[arg(long, value_parser = input::cell)]
        cell: Option<[f64; 6]>,
        /// The six are in the order 11 22 33 23 13 12
        #[arg(long)]
        shelx: bool,
        /// Each one number, or "11 22 33 12 13 23"
        #[arg(required = true, allow_hyphen_values = true)]
        values: Vec<String>,
    },
    /// The product of matrices, with its determinant, inverse and eigenvectors
    Matrices {
        /// Each "0 1 0; 1 0 0; 0 0 -1", or I, -I, axes as "b a -c", or two lattices of P A B C I F
        /// R_obv R_rev as "P F"; the first stands on the left
        #[arg(required = true, allow_hyphen_values = true)]
        matrices: Vec<String>,
    },
    /// The cell and its axes from the orientation matrix UB of a diffractometer
    Orientation {
        /// "11 12 13; 21 22 23; 31 32 33", with a*, b* and c* as its columns
        #[arg(value_parser = input::matrix, allow_hyphen_values = true)]
        ub: Matrix,
        /// a*, b* and c* are the rows
        #[arg(long)]
        transposed: bool,
        /// What lengths in it are multiplied by: the wavelength in Å, or 6.28319 for 2π
        #[arg(long)]
        multiplied_by: Option<f64>,
    },
    /// The star and the little group of a propagation vector
    Star {
        /// Space group: a symbol, a number, or operations as "-x,-y,-z; x+1/2,y,-z"
        group: String,
        /// "0 0 1/2" in a*, b* and c*
        #[arg(value_parser = input::vector, allow_hyphen_values = true)]
        k: Vector,
        /// "a b c α β γ" in Å and degrees, for the lengths
        #[arg(long, value_parser = input::cell)]
        cell: Option<[f64; 6]>,
        /// Å, for 2θ
        #[arg(long)]
        wavelength: Option<f64>,
    },
    /// Electrons of atoms and ions, their ground state and its magnetic moments
    Ions {
        /// Fe3+, Fe+3, O2- or Fe, one or more
        #[arg(required = true)]
        ions: Vec<String>,
    },
    /// Radii of ions, and the sums for two of them, from a table of your own
    Radii {
        /// Lines as "Fe3+ VI HS 0.65 0.79": ion, coordination, spin state if any, radius in Å, and a
        /// second one if known
        file: PathBuf,
        /// Fe3+, "Fe3+ 6 HS", or Fe for all its charges
        #[arg(required = true)]
        ions: Vec<String>,
    },
    /// Volume, areas and widths of a crystal from its faces
    Faces {
        /// "h k l distance", the distance in mm from a point inside
        #[arg(allow_hyphen_values = true)]
        faces: Vec<String>,
        /// More faces: a text with one in a line, or a CIF that lists them
        #[arg(long)]
        file: Option<PathBuf>,
        /// "a b c α β γ" in Å and degrees; left out, that of the CIF
        #[arg(long, value_parser = input::cell)]
        cell: Option<[f64; 6]>,
        /// Every face stands for its form in this space group
        #[arg(long)]
        group: Option<String>,
    },
    /// Cell, wavelength, group and orientation from a .p4p, .m50 or .x file
    File { file: PathBuf },
    /// Density, F(000), absorption and scattering length density
    Matter {
        /// La0.7Sr0.3MnO3, Ca(OH)2; an isotope as [11B]2O3, or D
        formula: String,
        /// Formula units in the cell
        #[arg(long)]
        units: Option<f64>,
        /// "a b c α β γ" in Å and degrees
        #[arg(long, value_parser = input::cell)]
        cell: Option<[f64; 6]>,
        /// Å³, of the cell
        #[arg(long)]
        volume: Option<f64>,
        /// g/cm³, instead of the cell
        #[arg(long)]
        density: Option<f64>,
        /// Å, for the absorption
        #[arg(long)]
        wavelength: Option<f64>,
        /// What part of the sample is solid [default: 1]
        #[arg(long)]
        packing: Option<f64>,
        /// mm, that the beam goes through
        #[arg(long)]
        thickness: Option<f64>,
        /// mm, of a cylinder
        #[arg(long)]
        radius: Option<f64>,
        /// Barn for a formula unit and neutrons of 1.798 Å; the built-in tables have none
        #[arg(long)]
        neutron_absorption: Option<f64>,
    },
    /// Operations, Wyckoff positions, sites and maximal subgroups of a space group
    Symmetry {
        /// A number, a Hermann-Mauguin or Hall symbol, or operations "-x,y+1/2,-z; -x,-y,-z" from
        /// which all others come
        #[arg(allow_hyphen_values = true)]
        group: String,
        /// Other axes and origin, in the old ones: "a,-c,b;1/2,0,0"
        #[arg(long, allow_hyphen_values = true)]
        axes: Option<String>,
        /// "x y z", for its site, orbit and what the site leaves free
        #[arg(long, value_parser = input::vector, allow_hyphen_values = true)]
        point: Option<Vector>,
        /// Lists the maximal subgroups up to this index, 27 at most
        #[arg(long)]
        subgroups: Option<usize>,
        /// The number of a subgroup in that list, for its cosets and what becomes of the point
        #[arg(long, requires = "subgroups")]
        subgroup: Option<usize>,
    },
    /// A molecule of an .xyz, .mol, .sdf, .pdb or .cif file, or a fragment of a library of `FRAG`
    /// blocks (.txt, .res, .ins), as a Z-matrix, with the torsions about its bonds
    Molecule {
        file: PathBuf,
        /// Its number, its name or its formula, where the file has more than one; without it they
        /// are listed
        #[arg(long)]
        which: Option<String>,
        /// Label of the first atom [default: the one with most bonds, nearest to the centre]
        #[arg(long)]
        first: Option<String>,
        /// Leaves the hydrogen atoms out
        #[arg(long)]
        without_hydrogens: bool,
        /// Å that a bond may be longer than the sum of the covalent radii [default: 0.45]
        #[arg(long)]
        reach: Option<f64>,
        /// Of a CIF: the labels of the only atoms to take, "S1,O1,O2"
        #[arg(long, value_delimiter = ',')]
        atoms: Vec<String>,
        /// Prints it as a rigid body of this name too, as an input has it
        #[arg(long, value_name = "NAME")]
        body: Option<String>,
        /// The phase of the body, where the input has more than one
        #[arg(long, requires = "body")]
        phase: Option<String>,
        /// "a b c alpha beta gamma" of the crystal that the body goes into; without it a molecule
        /// of a CIF stays where it is
        #[arg(long, value_parser = input::cell, requires = "body")]
        cell: Option<[f64; 6]>,
        /// Space group of that crystal [default: P 1]
        #[arg(long, requires = "cell")]
        group: Option<String>,
        /// Writes a CIF of that crystal with the atoms of the body
        #[arg(long, value_name = "FILE", requires = "cell")]
        cif: Option<PathBuf>,
    },
    /// Structure factors of a CIF
    Factors {
        cif: PathBuf,
        /// "xray" or "neutron"
        #[arg(long, default_value = "xray", value_parser = Radiation::from_word)]
        radiation: Radiation,
        /// Å, for 2θ, and for the f′ and f″ of X-rays, which are zero without it
        #[arg(long)]
        wavelength: Option<f64>,
        /// All that are not absent down to this d, Å, instead of a list
        #[arg(long, conflicts_with = "hkl", required_unless_present = "hkl")]
        d_min: Option<f64>,
        /// "1 1 0", one or more
        #[arg(value_parser = input::vector, allow_hyphen_values = true)]
        hkl: Vec<Vector>,
    },
}

pub fn calculator(asked: &Calculator) -> Result<(), Error> {
    let mut structure = None;
    let asked = match asked.clone() {
        Calculator::Symmetry {
            group,
            axes,
            point,
            subgroups,
            subgroup,
        } => Calculate::Symmetry(AskSymmetry {
            group,
            axes,
            point,
            subgroups,
            subgroup,
        }),
        Calculator::Planes {
            cell,
            group,
            wavelength,
            d_min,
            hkl,
        } => Calculate::Planes {
            cell,
            group,
            wavelength,
            hkl,
            d_min,
        },
        Calculator::Convert {
            value,
            unit,
            wavelength,
            to_wavelength,
        } => Calculate::Convert {
            value,
            unit,
            wavelength,
            to_wavelength,
        },
        Calculator::Angles { cell, of } => Calculate::Angles { cell, of },
        Calculator::Transform {
            cell,
            axes,
            origin,
            hkl,
            directions,
            points,
        } => Calculate::Transform {
            cell,
            axes,
            origin: origin.unwrap_or_default(),
            hkl,
            directions,
            points,
        },
        Calculator::Points {
            cell,
            group,
            points,
        } => Calculate::Points {
            cell,
            group,
            points,
        },
        Calculator::Positions {
            cell,
            cif,
            of,
            frame,
            cartesian,
            along,
        } => Calculate::Positions(AskPositions {
            cell,
            cif,
            phase: None,
            of,
            frame,
            cartesian,
            along,
        }),
        Calculator::Displacements {
            kind,
            cell,
            shelx,
            values,
        } => {
            let values = values.iter().map(|own| input::list(own));
            Calculate::Displacements(AskDisplacements {
                kind,
                values: values.collect::<Result<_, _>>()?,
                shelx,
                cell,
            })
        }
        Calculator::Matrices { matrices } => Calculate::Matrices(AskMatrices { matrices }),
        Calculator::Orientation {
            ub,
            transposed,
            multiplied_by,
        } => Calculate::Orientation(AskOrientation {
            ub,
            transposed,
            multiplied_by,
        }),
        Calculator::Star {
            group,
            k,
            cell,
            wavelength,
        } => Calculate::Star(AskStar {
            group,
            k,
            cell,
            wavelength,
        }),
        Calculator::Ions { ions } => Calculate::Ions(AskIons { ions }),
        Calculator::Radii { file, ions } => Calculate::Radii(AskRadii { file, ions }),
        Calculator::Faces {
            faces,
            file,
            cell,
            group,
        } => Calculate::Faces(AskFaces {
            cell,
            group,
            faces,
            file,
        }),
        Calculator::File { file } => Calculate::File(AskFile { file }),
        Calculator::Matter {
            formula,
            units,
            cell,
            volume,
            density,
            wavelength,
            packing,
            thickness,
            radius,
            neutron_absorption,
        } => Calculate::Matter(Matter {
            formula,
            units,
            cell,
            volume,
            density,
            wavelength,
            packing,
            thickness,
            radius,
            neutron_absorption,
        }),
        Calculator::Molecule {
            file,
            which,
            first,
            without_hydrogens,
            reach,
            atoms,
            body,
            phase,
            cell,
            group,
            cif,
        } => {
            structure = cif;
            Calculate::Molecule(AskMolecule {
                file,
                which,
                atoms,
                first,
                without_hydrogens,
                reach,
                body: body.map(|name| AskBody {
                    name,
                    phase,
                    cell,
                    group,
                }),
            })
        }
        Calculator::Factors {
            cif,
            radiation,
            wavelength,
            d_min,
            hkl,
        } => Calculate::Factors {
            cif: Some(cif),
            phase: None,
            radiation,
            wavelength,
            hkl,
            d_min,
        },
    };
    let found = calculate(&asked, |_| Err("there is no project".into()))?;
    if let (Some(path), Some(text)) = (structure, found.cif()) {
        std::fs::write(&path, text).map_err(|error| format!("{}: {error}", path.display()))?;
    }
    print!("{}", found.text());
    Ok(())
}
