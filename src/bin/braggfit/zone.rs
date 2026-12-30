//! `braggfit zone`.

use std::path::PathBuf;

use braggfit::cli::input::Error;
use braggfit::cli::{open, println};
use braggfit::crystal::input::numbers;
use braggfit::mcp::zone::{stands, summary};
use braggfit::project::waves::written;
use braggfit::project::zone::{Special, Zone};

#[derive(clap::Args)]
pub struct Args {
    /// With the phase whose cell and group the zone is of.
    input: PathBuf,
    /// Name of the phase, if there are several.
    #[arg(long)]
    phase: Option<String>,
    /// A vector in a*, b* and c* to be found in the zone beside those of the phase, as "0.5 0 0.5".
    /// May be repeated.
    #[arg(long, allow_hyphen_values = true, value_parser = numbers::<3>)]
    vector: Vec<[f64; 3]>,
}

fn named(own: &Special) -> String {
    format!(
        "{:<3} {:<18}",
        own.letter.as_deref().unwrap_or("-"),
        own.form
    )
}

pub fn run(args: &Args) -> Result<(), Error> {
    let project = open(&args.input)?.1;
    let zone = Zone::of(&project.snapshot(), args.phase.as_deref(), &args.vector)?;
    println!("Brillouin zone of {}: {}", zone.phase, summary(&zone));
    println!("== points in a*, b*, c*");
    for own in &zone.shape.points {
        let at = own.at.first().map(written).unwrap_or_default();
        println!("{} {at}", named(own));
    }
    println!("== lines");
    for own in &zone.shape.lines {
        let at: Vec<String> = own.at.iter().map(written).collect();
        println!(
            "{} {} at {}",
            named(own),
            zone.ends(own).join(" – "),
            at.join(" – ")
        );
    }
    if !zone.marks.is_empty() {
        println!("== vectors");
    }
    for own in &zone.marks {
        println!(
            "{} is {}, at {}",
            written(&own.k),
            stands(own),
            written(&own.at)
        );
    }
    Ok(())
}
