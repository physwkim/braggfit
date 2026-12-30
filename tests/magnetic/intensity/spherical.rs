use crate::intensity::support::{V, axes, dot, factor, of};
use braggfit::magnetic::{
    Atom, Displacement, Helix, Model, Moment, Parameter, Part, Reflection, Spherical,
    SphericalAxes, Structure,
};

const TRICLINIC: [f64; 6] = [5.1, 6.3, 7.4, 81.0, 97.0, 108.0];
const ORTHORHOMBIC: [f64; 6] = [5.0, 6.0, 7.0, 90.0, 90.0, 90.0];

fn at(size: f64, theta: f64, phi: f64) -> Spherical {
    Spherical { size, theta, phi }
}

fn close(a: V, b: V, tolerance: f64) {
    let largest = (0..3).map(|i| (a[i] - b[i]).abs()).fold(0.0, f64::max);
    assert!(largest <= tolerance, "{a:?} {b:?}");
}

/// The moment of components along a, b, c in Cartesian axes, x along a and y in the plane of a, b.
fn cartesian(cell: [f64; 6], components: V) -> V {
    let axes = axes(cell);
    std::array::from_fn(|i| (0..3).map(|j| components[j] * axes[j][i] / cell[j]).sum())
}

fn structure(cell: [f64; 6], components: V) -> Structure {
    Structure::new(Model {
        cell,
        operations: Vec::new(),
        waves: vec![[0.0, 0.0, 0.5]],
        atoms: vec![
            Atom {
                position: [0.1, 0.2, 0.3],
                occupancy: 1.0,
                displacement: Displacement::Isotropic(0.005),
                form_factor: factor(20.0),
                moments: vec![Moment {
                    real: components,
                    imaginary: [0.0; 3],
                }],
            },
            Atom {
                position: [0.6, 0.5, 0.9],
                occupancy: 1.0,
                displacement: Displacement::Isotropic(0.005),
                form_factor: factor(20.0),
                moments: vec![Moment {
                    real: [1.1, 0.3, -0.4],
                    imaginary: [0.0; 3],
                }],
            },
        ],
    })
    .unwrap()
}

/// By the components of the first atom.
fn by_components(structure: &Structure, reflection: &Reflection) -> V {
    let by = structure.evaluate(reflection).intensity_by;
    std::array::from_fn(|axis| {
        let part = Part::Real { wave: 0, axis };
        let sought = Parameter::Atom { atom: 0, part };
        let place = structure.parameters().iter().position(|p| *p == sought);
        by[place.unwrap()]
    })
}

#[test]
fn components_have_the_size_and_the_angles() {
    for cell in [TRICLINIC, ORTHORHOMBIC, [4.0, 4.0, 6.0, 90.0, 90.0, 120.0]] {
        let axes = SphericalAxes::new(cell).unwrap();
        for moment in [
            at(2.5, 35.0, 130.0),
            at(0.4, 118.0, -72.0),
            at(3.0, 90.0, 0.0),
        ] {
            let components = axes.components(moment);
            let (theta, phi) = (moment.theta.to_radians(), moment.phi.to_radians());
            let direction = [
                theta.sin() * phi.cos(),
                theta.sin() * phi.sin(),
                theta.cos(),
            ];
            let expected = direction.map(|x| x * moment.size);
            close(cartesian(cell, components), expected, 1.0e-12);
            let back = axes.spherical(components);
            close(
                [back.size, back.theta, back.phi],
                [moment.size, moment.theta, moment.phi],
                1.0e-10,
            );
        }
    }
}

#[test]
fn a_negative_size_is_the_opposite_direction() {
    let axes = SphericalAxes::new(TRICLINIC).unwrap();
    let components = axes.components(at(-1.5, 40.0, 25.0));
    close(components, axes.components(at(1.5, 140.0, -155.0)), 1.0e-12);
}

#[test]
fn slopes_are_those_of_finite_differences() {
    const H: f64 = 1.0e-4;
    let change = |up: V, down: V| std::array::from_fn(|i| (up[i] - down[i]) / (2.0 * H));
    for moment in [at(2.5, 35.0, 130.0), at(-0.4, 118.0, -72.0)] {
        let axes = SphericalAxes::new(TRICLINIC).unwrap();
        let slopes = axes.slopes(moment);
        let by = |set: fn(&mut Spherical) -> &mut f64| {
            let moved = |h: f64| {
                let mut other = moment;
                *set(&mut other) += h;
                axes.components(other)
            };
            change(moved(H), moved(-H))
        };
        close(slopes.size, by(|m| &mut m.size), 1.0e-9);
        close(slopes.theta.unwrap(), by(|m| &mut m.theta), 1.0e-9);
        close(slopes.phi.unwrap(), by(|m| &mut m.phi), 1.0e-9);
        for angle in 0..3 {
            let moved = |h: f64| {
                let mut cell = TRICLINIC;
                cell[3 + angle] += h;
                SphericalAxes::new(cell).unwrap().components(moment)
            };
            close(slopes.cell[angle], change(moved(H), moved(-H)), 1.0e-9);
        }
    }
}

const HELICES: [Helix; 3] = [
    Helix {
        sizes: [2.5, 1.4],
        theta: 35.0,
        phi: 130.0,
        chi: 70.0,
    },
    Helix {
        sizes: [1.1, 3.0],
        theta: 118.0,
        phi: -72.0,
        chi: -155.0,
    },
    Helix {
        sizes: [2.0, 2.0],
        theta: 0.0,
        phi: 0.0,
        chi: 40.0,
    },
];

#[test]
fn a_helix_turns_from_the_real_to_the_imaginary_part_about_its_axis() {
    for cell in [TRICLINIC, ORTHORHOMBIC, [4.0, 4.0, 6.0, 90.0, 90.0, 120.0]] {
        let axes = SphericalAxes::new(cell).unwrap();
        for helix in HELICES {
            let parts = axes.helix_components(helix);
            let [u, v] = parts.map(|part| cartesian(cell, part));
            for (part, size) in [u, v].iter().zip(helix.sizes) {
                assert!((dot(*part, *part).sqrt() - size).abs() < 1.0e-12);
            }
            assert!(dot(u, v).abs() < 1.0e-12);
            let normal = cartesian(cell, axes.components(at(1.0, helix.theta, helix.phi)));
            let round = std::array::from_fn(|i| {
                let (j, k) = ((i + 1) % 3, (i + 2) % 3);
                (u[j] * v[k] - u[k] * v[j]) / (helix.sizes[0] * helix.sizes[1])
            });
            close(round, normal, 1.0e-12);
            let back = axes.helix(parts, None).unwrap();
            let is_up = helix.theta < 90.0;
            let expected = match is_up {
                true => [helix.theta, helix.phi],
                false => [180.0 - helix.theta, helix.phi + 180.0],
            };
            close(
                [back.theta, back.phi, 0.0],
                [expected[0], expected[1], 0.0],
                1.0e-9,
            );
            let sense = if is_up { 1.0 } else { -1.0 };
            assert!((back.sizes[1] - sense * helix.sizes[1]).abs() < 1.0e-12);
            // Seen from the other side of its plane.
            let other = [180.0 - helix.theta, helix.phi + 180.0];
            let other = axes.helix(parts, Some(other)).unwrap();
            assert!((other.sizes[1] + helix.sizes[1]).abs() < 1.0e-12);
            let same = axes.helix_components(other);
            close(same[0], parts[0], 1.0e-12);
            close(same[1], parts[1], 1.0e-12);
        }
        assert!(
            axes.helix([[1.0, 0.0, 0.0], [1.0, 1.0, 0.0]], None)
                .is_none()
        );
    }
}

#[test]
fn slopes_of_a_helix_are_those_of_finite_differences() {
    const H: f64 = 1.0e-4;
    let axes = SphericalAxes::new(TRICLINIC).unwrap();
    for helix in HELICES {
        let slopes = axes.helix_slopes(helix);
        let by = |set: fn(&mut Helix) -> &mut f64| {
            [H, -H].map(|h| {
                let mut other = helix;
                *set(&mut other) += h;
                axes.helix_components(other)
            })
        };
        let theta = by(|own| &mut own.theta);
        let phi = by(|own| &mut own.phi);
        let chi = by(|own| &mut own.chi);
        for part in 0..2 {
            let own = slopes[part];
            let size = helix.sizes[part];
            for (slope, [up, down]) in [(own.theta, theta), (own.phi, phi), (own.chi, chi)] {
                let numeric = std::array::from_fn(|i| (up[part][i] - down[part][i]) / (2.0 * H));
                close(slope.map(|x| size * x), numeric, 1.0e-9);
            }
            for angle in 0..3 {
                let [up, down] = [H, -H].map(|h| {
                    let mut cell = TRICLINIC;
                    cell[3 + angle] += h;
                    SphericalAxes::new(cell).unwrap().helix_components(helix)[part]
                });
                let numeric = std::array::from_fn(|i| (up[i] - down[i]) / (2.0 * H));
                close(own.cell[angle].map(|x| size * x), numeric, 1.0e-9);
            }
        }
    }
}

#[test]
fn slopes_of_an_intensity() {
    const H: f64 = 1.0e-3;
    let moment = at(2.0, 50.0, 20.0);
    let intensity = |moment: Spherical, reflection: &Reflection| {
        let axes = SphericalAxes::new(TRICLINIC).unwrap();
        let structure = structure(TRICLINIC, axes.components(moment));
        structure.evaluate(reflection).intensity
    };
    let axes = SphericalAxes::new(TRICLINIC).unwrap();
    let structure = structure(TRICLINIC, axes.components(moment));
    let slopes = axes.slopes(moment);
    let reflections = structure.reflections(2.0).unwrap();
    assert!(reflections.len() > 20);
    for reflection in &reflections {
        let by = by_components(&structure, reflection);
        let scale = intensity(moment, reflection).max(1.0e-6);
        let check = |slope: V, up: Spherical, down: Spherical| {
            let found = (intensity(up, reflection) - intensity(down, reflection)) / (2.0 * H);
            assert!((dot(by, slope) - found).abs() < 1.0e-6 * scale.max(found.abs()));
        };
        let Spherical { size, theta, phi } = moment;
        check(
            slopes.size,
            at(size + H, theta, phi),
            at(size - H, theta, phi),
        );
        check(
            slopes.theta.unwrap(),
            at(size, theta + H, phi),
            at(size, theta - H, phi),
        );
        check(
            slopes.phi.unwrap(),
            at(size, theta, phi + H),
            at(size, theta, phi - H),
        );
    }
}

/// Of a symmetric matrix.
fn inverse(m: [V; 3]) -> [V; 3] {
    let minor = |i: usize, j: usize| {
        let at = |a: usize, b: usize| m[(i + a) % 3][(j + b) % 3];
        at(1, 1) * at(2, 2) - at(1, 2) * at(2, 1)
    };
    let determinant: f64 = (0..3).map(|j| m[0][j] * minor(0, j)).sum();
    std::array::from_fn(|i| std::array::from_fn(|j| minor(j, i) / determinant))
}

fn normal(rows: &[V]) -> [V; 3] {
    std::array::from_fn(|i| std::array::from_fn(|j| rows.iter().map(|r| r[i] * r[j]).sum()))
}

#[test]
fn esds_are_those_of_the_components() {
    let moment = at(2.0, 50.0, 20.0);
    let axes = SphericalAxes::new(ORTHORHOMBIC).unwrap();
    let structure = structure(ORTHORHOMBIC, axes.components(moment));
    let slopes = axes.slopes(moment);
    let turned = [slopes.size, slopes.theta.unwrap(), slopes.phi.unwrap()];
    let reflections = structure.reflections(1.5).unwrap();
    let straight: Vec<V> = (reflections.iter())
        .map(|r| by_components(&structure, r))
        .collect();
    let rows: Vec<V> = straight
        .iter()
        .map(|by| turned.map(|slope| dot(*by, slope)))
        .collect();
    let (straight, spherical) = (inverse(normal(&straight)), inverse(normal(&rows)));
    // Of the size: along the moment, which has unit length in these axes.
    let along = slopes.size;
    let expected = dot(along, of(&straight, along));
    assert!((spherical[0][0] / expected - 1.0).abs() < 1.0e-8);
    // Of phi: across the moment and z.
    let phi = moment.phi.to_radians();
    let per_degree = (2.0 * moment.theta.to_radians().sin()).to_radians();
    let across = [-phi.sin(), phi.cos(), 0.0].map(|x| x / per_degree);
    let expected = dot(across, of(&straight, across));
    assert!((spherical[2][2] / expected - 1.0).abs() < 1.0e-8);
}

#[test]
fn angles_without_a_meaning_have_no_slope() {
    let axes = SphericalAxes::new(TRICLINIC).unwrap();
    let nothing = axes.slopes(at(0.0, 50.0, 20.0));
    assert_eq!((nothing.theta, nothing.phi), (None, None));
    // The size still has one, so that a moment can start from nothing.
    close(nothing.size, axes.components(at(1.0, 50.0, 20.0)), 1.0e-12);
    for theta in [0.0, 180.0, 360.0] {
        let pole = axes.slopes(at(2.0, theta, 20.0));
        assert_eq!(pole.phi, None);
        assert!(pole.theta.is_some());
    }
    assert!(axes.slopes(at(2.0, 0.01, 20.0)).phi.is_some());

    let none = axes.spherical([0.0; 3]);
    assert_eq!(none, Spherical::default());
    let down = axes.spherical(axes.components(at(2.0, 180.0, 77.0)));
    close(
        [down.size, down.theta, down.phi],
        [2.0, 180.0, 0.0],
        1.0e-10,
    );
}

#[test]
fn a_cell_that_cannot_be_has_no_axes() {
    assert!(SphericalAxes::new([5.0, 5.0, 5.0, 60.0, 60.0, 130.0]).is_err());
}
