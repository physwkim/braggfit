//! `braggfit peaks`.

use std::path::PathBuf;

use braggfit::cli::input::Error;
use braggfit::cli::{open, println};
use braggfit::mcp::resolution::FitResolution;
use braggfit::project::numbers::with_esd;
use braggfit::project::peaks::{Filter, PeakEdit, Search, Smoothing, found, spacings};
use braggfit::project::resolution::Resolution;
use braggfit::project::williamson_hall::{Kind, WilliamsonHall};
use braggfit::project::{Caller, Command as Request};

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
    /// Look for the peaks in smoothed counts, and fit them to the measured ones: "polynomial:7" for
    /// a parabola through 7 points, "fourier:6" to leave no period shorter than 6 points.
    #[arg(long, value_parser = smoothing)]
    smooth: Option<Smoothing>,
    /// Take the list of a saved project as it is, without a search.
    #[arg(long, conflicts_with_all = ["significance", "width", "from", "to", "smooth"])]
    keep: bool,
    /// Numbers of peaks that the cell need not explain, as those of an impurity: "3,7". The
    /// numbers are those of the list before --remove and --add.
    #[arg(long, value_delimiter = ',')]
    unused: Vec<usize>,
    /// How far a cell may place the reflection of a peak from it, by its number: "3=0.02".
    #[arg(long, value_delimiter = ',', value_parser = within)]
    within: Vec<(usize, f64)>,
    /// Numbers of peaks to take out: "3,7".
    #[arg(long, value_delimiter = ',')]
    remove: Vec<usize>,
    /// Places to fit another peak at: "20.1,35.45".
    #[arg(long, value_delimiter = ',')]
    add: Vec<f64>,
    /// Processors to use; 0 for all.
    #[arg(long, default_value_t = 0)]
    threads: usize,
    /// Write the list here, with a line for each peak. The ending .dic, .tre, .ito, .mcm or .cdt makes
    /// it the input of DICVOL, TREOR, ITO, McMaille or CRYSFIRE, with the peaks that are used.
    #[arg(long)]
    table: Option<PathBuf>,
    /// Size and strain from the breadths of the peaks that are used, with the points in this file of
    /// WinPLOTR: 1/d and 1000 β* (.whp), or β* d² and (β* d)² (.ass).
    #[arg(long, value_name = "FILE")]
    williamson_hall: Option<PathBuf>,
    /// Take off the widths that the pattern has, with its resolution file: they have to be those of
    /// the instrument.
    #[arg(long, requires = "williamson_hall")]
    without_instrument: bool,
    /// The widths of the instrument from the peaks that are used, those of a standard, fitted
    /// together with one law, in this file: a resolution file of FullProf (.irf) or, of angles, values of an
    /// instrument (.json).
    #[arg(long, value_name = "FILE")]
    widths: Option<PathBuf>,
    /// The constants of the law that are fitted, "U,V,W": of U, V, W, X, Y and axial, or of times
    /// of flight the names of the pattern's parameters. The others stay as the pattern has them.
    #[arg(long, value_delimiter = ',', requires = "widths")]
    refine: Vec<String>,
    /// The value at which a constant of the law stays: "V=0".
    #[arg(long, value_delimiter = ',', value_parser = held, requires = "widths", allow_hyphen_values = true)]
    hold: Vec<(String, f64)>,
    /// Of times of flight, what every peak gets a value of its own of: "sigma,gamma,alpha,beta,kappa".
    #[arg(long, value_delimiter = ',', requires = "widths")]
    each: Vec<String>,
    /// The error of the measured places for this fit, in steps to the next point.
    #[arg(long, default_value_t = 0.0, requires = "widths")]
    place_error: f64,
    /// Give the widths to the pattern too, in place of its own.
    #[arg(long, requires_all = ["widths", "save"])]
    to_pattern: bool,
    /// Save the project with the list (.h5 or .json).
    #[arg(long)]
    save: Option<PathBuf>,
}

fn within(text: &str) -> Result<(usize, f64), String> {
    let both = text.split_once('=');
    let both = both.and_then(|(n, own)| Some((n.trim().parse().ok()?, own.trim().parse().ok()?)));
    both.ok_or_else(|| format!("{text}: the number of a peak, = and its error, as 3=0.02"))
}

fn held(text: &str) -> Result<(String, f64), String> {
    let both = text.split_once('=');
    let both = both.and_then(|(name, own)| Some((name.trim().into(), own.trim().parse().ok()?)));
    both.ok_or_else(|| format!("{text}: the name of a constant, = and its value, as V=0"))
}

pub fn smoothing(text: &str) -> Result<Smoothing, String> {
    let wrong = || format!("{text}: polynomial or fourier, a colon and a number of points");
    let (name, points) = text.split_once(':').ok_or_else(wrong)?;
    let by = Filter::ALL.into_iter().find(|by| by.name() == name);
    let smoothing = Smoothing {
        by: by.ok_or_else(wrong)?,
        points: points.parse().map_err(|_| wrong())?,
    };
    smoothing.check().map_err(|error| error.to_string())?;
    Ok(smoothing)
}

fn print_specimen(found: &WilliamsonHall) {
    for kind in Kind::ALL {
        let own = found.specimen(kind);
        let shown = |value: Option<[f64; 2]>| {
            value.map_or("none above 0".into(), |[value, esd]| {
                with_esd(value, Some(esd))
            })
        };
        println!(
            "{}: size {} Å, strain {}",
            match kind {
                Kind::WilliamsonHall => "Williamson-Hall",
                Kind::Average => "average of size and strain",
            },
            shown(own.size),
            shown(own.strain)
        );
    }
    for note in &found.notes {
        println!("{note}");
    }
}

fn print_widths(found: &Resolution) {
    println!("widths of the instrument");
    for (name, value, esd) in found.fit.constants() {
        let esd = (esd > 0.0 && esd.is_finite()).then_some(esd);
        println!("{name:>14} {}", with_esd(value, esd));
    }
    println!("           at      fwhm  by itself");
    for (peak, [_, own, _]) in found.fit.peaks().iter().zip(&found.own) {
        println!("{:>13.5} {:>9.5}  {own:>9.5}", peak.at, peak.fwhm);
    }
    let shapes = found.fit.shapes();
    if (shapes.iter()).any(|own| own.esds.iter().any(|esd| *esd != 0.0)) {
        let names = found.fit.part_names();
        let heads = names.iter().map(|name| format!(" {name:>16}"));
        println!("{:>13}{}", "d", heads.collect::<String>());
        for shape in shapes {
            let own = shape.parts.iter().zip(shape.esds).take(names.len());
            let own = own.map(|(value, esd)| {
                let esd = (esd > 0.0 && esd.is_finite()).then_some(esd);
                format!(" {:>16}", with_esd(*value, esd))
            });
            println!("{:>13.5}{}", shape.spacing, own.collect::<String>());
        }
    }
    let (rwp, chi2, points) = found.fit.quality();
    println!("Rwp {:.2} %, chi2 {chi2:.3}, {points} points", 100.0 * rwp);
    for note in &found.notes {
        println!("{note}");
    }
}

pub fn run(args: &Args) -> Result<(), Error> {
    let project = open(&args.input)?.1;
    let pattern = braggfit::mcp::view::pattern_name(&project.snapshot(), args.pattern.as_deref())?;
    let caller = Caller {
        threads: args.threads,
        ..Caller::default()
    };
    if !args.keep {
        let find = Request::FindPeaks {
            pattern: pattern.clone(),
            search: Search {
                significance: args.significance,
                width: args.width,
                from: args.from,
                to: args.to,
                smoothing: args.smooth,
            },
        };
        project.execute_as(caller, find)?;
        let snapshot = project.snapshot();
        println!("{pattern}: {}", found(snapshot.peaks(&pattern)));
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
    let within = args.within.iter().map(|(peak, own)| PeakEdit::Within {
        peaks: vec![*peak],
        within: Some(*own),
    });
    for edit in within.chain(edits.into_iter().flatten()) {
        let pattern = pattern.clone();
        project.execute_as(caller, Request::EditPeaks { pattern, edit })?;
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
            "{:>4} {:>12.5} {:>7.5} {:>9} {:>9.5} {:>12.1} {:>12.4}{}{}{}",
            index + 1,
            peak.at,
            peak.at_esd,
            d.map_or("-".into(), |d| format!("{d:.5}")),
            peak.fwhm,
            peak.height,
            peak.area,
            if own.used { "" } else { "  not used" },
            if own.by_hand { "  by hand" } else { "" },
            (own.within).map_or(String::new(), |own| format!("  within {own}")),
        );
    }
    if let Some(path) = &args.table {
        let text = braggfit::mcp::peaks::file(&snapshot, Some(&pattern), path)?;
        let failed = |error| format!("{}: {error}", path.display());
        std::fs::write(path, text).map_err(failed)?;
    }
    if let Some(path) = &args.williamson_hall {
        let found = WilliamsonHall::of(&snapshot, &pattern, args.without_instrument)?;
        let text = found.file(path)?;
        let failed = |error| format!("{}: {error}", path.display());
        std::fs::write(path, text).map_err(failed)?;
        print_specimen(&found);
    }
    if let Some(path) = &args.widths {
        let asked = FitResolution {
            pattern: Some(pattern),
            refine: (!args.refine.is_empty()).then(|| args.refine.clone()),
            hold: (args.hold.iter())
                .map(|(name, value)| (name.clone(), (*value).into()))
                .collect(),
            place_error: args.place_error,
            each: args.each.clone(),
            ..FitResolution::default()
        };
        let found = asked.asked(&snapshot)?.run(&snapshot)?;
        print_widths(&found);
        let text = found.file(path)?;
        let failed = |error| format!("{}: {error}", path.display());
        std::fs::write(path, text).map_err(failed)?;
        if args.to_pattern {
            for command in found.commands(&snapshot)? {
                project.execute(command)?;
            }
        }
    }
    if let Some(path) = args.save.clone() {
        project.execute(Request::Save { path })?;
    }
    Ok(())
}
