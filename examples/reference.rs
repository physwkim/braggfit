//! Largest relative difference between the terms and the tables that
//! scripts/validate-reference.sh names; exits with 1 if any exceeds 0.1 %.

use std::collections::BTreeMap;
use std::path::Path;

use braggfit::engine::{Capillary, Line, March, Phase, Plate, Ray, RayKind, Term, TextureAxis};

const LIMIT: f64 = 1.0e-3;

type Error = Box<dyn std::error::Error>;

struct Table {
    names: Vec<String>,
    rows: Vec<Vec<String>>,
}

impl Table {
    fn read(path: &Path) -> Result<Self, Error> {
        let text = std::fs::read_to_string(path)?;
        let mut rows = (text.lines()).map(|line| line.split(',').map(str::to_owned).collect());
        Ok(Self {
            names: rows.next().ok_or("empty table")?,
            rows: rows.collect(),
        })
    }

    fn text<'a>(&self, row: &'a [String], name: &str) -> Result<&'a str, Error> {
        let at = (self.names.iter().position(|n| n == name)).ok_or(format!("no column {name}"))?;
        Ok(row.get(at).ok_or("a short row")?)
    }

    fn number(&self, row: &[String], name: &str) -> Result<f64, Error> {
        Ok(self.text(row, name)?.parse()?)
    }
}

#[derive(Default)]
struct Worst(BTreeMap<&'static str, (f64, String, usize)>);

impl Worst {
    fn compare(&mut self, what: &'static str, ours: f64, table: f64, at: &str) {
        // The shift vanishes at 2θ = 180°.
        let error = (ours - table).abs() / table.abs().max(1.0e-9);
        let worst = self.0.entry(what).or_insert((0.0, String::new(), 0));
        worst.2 += 1;
        if error.is_nan() || error > worst.0 {
            (worst.0, worst.1) = (error, format!("{at}: {ours:.6e}, table {table:.6e}"));
        }
    }
}

fn ray(two_theta: f64) -> Ray {
    Ray {
        phase: 0,
        hkl: [1.0, 0.0, 0.0],
        kind: RayKind::default(),
        cell: [5.0, 5.0, 5.0, 90.0, 90.0, 90.0],
        line: Line::sharp(1.54),
        source: 0,
        two_theta,
    }
}

fn hkl(digits: &str) -> Result<[i32; 3], Error> {
    let digits: Vec<i32> = (digits.chars())
        .map(|c| c.to_digit(10).map(|d| d as i32).ok_or("not an index"))
        .collect::<Result<_, _>>()?;
    Ok(digits.try_into().map_err(|_| "not three indices")?)
}

fn main() -> Result<(), Error> {
    let arguments: Vec<String> = std::env::args().skip(1).collect();
    let [tables, cifs] = arguments.as_slice() else {
        return Err(
            "usage: reference <directory of the tables> <directory of the CIF files>".into(),
        );
    };
    let (tables, cifs) = (Path::new(tables), Path::new(cifs));
    let mut worst = Worst::default();

    let table = Table::read(&tables.join("cylinder.csv"))?;
    for row in &table.rows {
        let (mu_r, angle) = (
            table.number(row, "muR")?,
            table.number(row, "two_theta_deg")?,
        );
        let ours = Capillary::new(mu_r).intensity(&ray(angle), &[mu_r]);
        let ours = ours.ok_or("no factor")?.value;
        let at = format!("muR {mu_r}, {angle}°");
        worst.compare("capillary transmission", ours, table.number(row, "A")?, &at);
    }

    let table = Table::read(&tables.join("plate.csv"))?;
    for row in &table.rows {
        let (mu_t, angle) = (
            table.number(row, "mu_t")?,
            table.number(row, "two_theta_deg")?,
        );
        // 100 cm⁻¹ and mu_t / 10 mm.
        let values = [100.0, mu_t / 10.0];
        let plate = Plate::new(values[0], Some(values[1]), None)?;
        let ours = (plate.intensity(&ray(angle), &values)).ok_or("no factor")?;
        let at = format!("mu t {mu_t}, {angle}°");
        let theirs = table.number(row, "intensity_factor")?;
        worst.compare("plate intensity", ours.value, theirs, &at);
    }

    let table = Table::read(&tables.join("plate_transparency.csv"))?;
    for row in &table.rows {
        let radius = table.number(row, "radius_mm")?;
        let mu = table.number(row, "mu_per_cm")?;
        let thickness = table.number(row, "thickness_mm")?;
        let angle = table.number(row, "two_theta_deg")?;
        let thickness = thickness.is_finite().then_some(thickness);
        let plate = Plate::new(mu, thickness, Some(radius))?;
        let values: Vec<f64> = [Some(mu), thickness].into_iter().flatten().collect();
        let depth = plate.depth(&ray(angle), &values).ok_or("no depth")?;
        // Mean and variance of exp(-u) cut off at u = t. The layers have both to rounding, which
        // the_layers_have_the_moments_of_the_depth tests.
        let t = depth.lengths.value;
        let rest = t / t.exp_m1();
        let (mean, variance) = if rest == 0.0 || !rest.is_finite() {
            (1.0, 1.0)
        } else {
            (1.0 - rest, 1.0 - rest * rest * t.exp())
        };
        let shift = depth.shift.value;
        let at = format!("R {radius} mm, mu {mu}/cm, t {thickness:?} mm, {angle}°");
        let theirs = table.number(row, "centroid_shift_deg")?;
        worst.compare("transparency shift", shift * mean, theirs, &at);
        let theirs = table.number(row, "variance_deg2")?;
        worst.compare(
            "transparency variance",
            shift * shift * variance,
            theirs,
            &at,
        );
    }

    let table = Table::read(&tables.join("march.csv"))?;
    for row in &table.rows {
        let group = table.text(row, "space_group")?;
        let phase = Phase::from_cif("p", &cifs.join(format!("{group}.cif")))?;
        let direction = hkl(table.text(row, "texture_dir")?)?;
        let r = table.number(row, "march_r")?;
        let mut ray = ray(30.0);
        ray.cell = phase.cell();
        ray.hkl = hkl(table.text(row, "hkl")?)?.map(f64::from);
        for (what, column, axis) in [
            (
                "March on a plate",
                "P_reflection",
                TextureAxis::ScatteringVector,
            ),
            ("March in a capillary", "P_capillary", TextureAxis::Spindle),
        ] {
            let march = March::new(0, &phase, direction, axis, r)?;
            let ours = march.intensity(&ray, &[r]).ok_or("no factor")?.value;
            let at = format!("{group} {:?}, r {r}", ray.hkl);
            worst.compare(what, ours, table.number(row, column)?, &at);
        }
    }

    let mut failed = false;
    for (what, (error, at, count)) in &worst.0 {
        let bad = error.is_nan() || *error > LIMIT;
        failed |= bad;
        let verdict = if bad { "FAIL" } else { "pass" };
        println!("{verdict}  {what:<24} {count:>4} values, largest {error:.1e} at {at}");
    }
    if failed {
        std::process::exit(1);
    }
    Ok(())
}
