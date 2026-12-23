//! `hrpd peaks`.

use std::path::PathBuf;

use hrpd_cli::input::Error;
use hrpd_cli::{open, println};
use hrpd_project::Command as Request;
use hrpd_project::peaks::{PeakEdit, Search, spacings};

#[derive(clap::Args)]
pub struct Args {
    input: PathBuf,
    /// Name of the pattern, if there are several.
    #[arg(long)]
    pattern: Option<String>,
    /// How many standard deviations a peak stands out by. Fewer brings weaker peaks, and false ones
    /// with them.
    #[arg(long, default_value_t = Search::default().significance)]
    significance: f64,
    /// Full width at half maximum, in the unit of the axis. Without it that of the strongest peaks
    /// is taken.
    #[arg(long)]
    width: Option<f64>,
    /// Look only above this place. The peaks below it that a saved project has stay in its list.
    #[arg(long)]
    from: Option<f64>,
    /// Look only below this place.
    #[arg(long)]
    to: Option<f64>,
    /// Take the list of a saved project as it is, without a search.
    #[arg(long, conflicts_with_all = ["significance", "width", "from", "to"])]
    keep: bool,
    /// Numbers of peaks that the cell need not explain, as those of an impurity: "3,7". The
    /// numbers are those of the list before --remove and --add.
    #[arg(long, value_delimiter = ',')]
    unused: Vec<usize>,
    /// Numbers of peaks to take out: "3,7".
    #[arg(long, value_delimiter = ',')]
    remove: Vec<usize>,
    /// Places to fit another peak at: "20.1,35.45".
    #[arg(long, value_delimiter = ',')]
    add: Vec<f64>,
    /// Write the list here, with a line for each peak.
    #[arg(long)]
    table: Option<PathBuf>,
    /// Save the project with the list (.h5 or .json).
    #[arg(long)]
    save: Option<PathBuf>,
}

pub fn run(args: &Args) -> Result<(), Error> {
    let project = open(&args.input)?.1;
    let pattern = hrpd_mcp::view::pattern_name(&project.snapshot(), args.pattern.as_deref())?;
    if !args.keep {
        project.execute(Request::FindPeaks {
            pattern: pattern.clone(),
            search: Search {
                significance: args.significance,
                width: args.width,
                from: args.from,
                to: args.to,
            },
        })?;
    }
    let edits = [
        (!args.unused.is_empty()).then(|| PeakEdit::Use {
            peaks: args.unused.clone(),
            used: false,
        }),
        (!args.remove.is_empty()).then(|| PeakEdit::Remove {
            peaks: args.remove.clone(),
        }),
        (!args.add.is_empty()).then(|| PeakEdit::Add {
            places: args.add.clone(),
        }),
    ];
    for edit in edits.into_iter().flatten() {
        let pattern = pattern.clone();
        project.execute(Request::EditPeaks { pattern, edit })?;
    }
    let snapshot = project.snapshot();
    let peaks = snapshot.peaks(&pattern);
    let spacings = spacings(&snapshot, &pattern);
    let used = peaks.iter().filter(|own| own.used).count();
    println!("{pattern}: {} peaks, {used} used", peaks.len());
    println!("   n        place     esd         d      fwhm       height         area");
    for (index, (own, d)) in peaks.iter().zip(spacings).enumerate() {
        let peak = &own.peak;
        println!(
            "{:>4} {:>12.5} {:>7.5} {:>9} {:>9.5} {:>12.1} {:>12.4}{}{}",
            index + 1,
            peak.at,
            peak.at_esd,
            d.map_or("-".into(), |d| format!("{d:.5}")),
            peak.fwhm,
            peak.height,
            peak.area,
            if own.used { "" } else { "  not used" },
            if own.by_hand { "  by hand" } else { "" },
        );
    }
    if let Some(path) = &args.table {
        let text = hrpd_mcp::peaks::text(&snapshot, Some(&pattern))?;
        let failed = |error| format!("{}: {error}", path.display());
        std::fs::write(path, text).map_err(failed)?;
    }
    if let Some(path) = args.save.clone() {
        project.execute(Request::Save { path })?;
    }
    Ok(())
}
