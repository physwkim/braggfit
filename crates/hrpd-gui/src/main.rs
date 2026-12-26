use std::path::PathBuf;
use std::process::ExitCode;
use std::sync::Arc;

use clap::{Parser, Subcommand};
use hrpd_gui::draw::Picture;
use hrpd_gui::window::App;
use hrpd_gui::{files, settings};

/// Powder diffraction Rietveld and Le Bail refinement in a window.
#[derive(Parser)]
#[command(name = "hrpd-gui", version, args_conflicts_with_subcommands = true)]
struct Cli {
    #[command(subcommand)]
    action: Option<Action>,
    /// Project, input file, CIF or control file of FullProf (.pcr) to open.
    input: Option<PathBuf>,
    /// Folder where files are looked for, `input` too, until a project is opened.
    #[arg(long, default_value = ".")]
    folder: PathBuf,
}

#[derive(Subcommand)]
enum Action {
    /// Draw the structure of a phase into a file, as the view "Structure" of the window shows it.
    Picture(Box<Picture>),
}

fn main() -> ExitCode {
    let cli = Cli::parse();
    if let Some(Action::Picture(picture)) = cli.action {
        return match picture.draw() {
            Ok(said) => {
                println!("{said}");
                ExitCode::SUCCESS
            }
            Err(error) => {
                eprintln!("error: {error}");
                ExitCode::FAILURE
            }
        };
    }
    let options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default()
            .with_title("hrpd")
            .with_app_id("hrpd-gui")
            .with_inner_size([1280.0, 800.0])
            .with_min_inner_size([960.0, 600.0]),
        ..Default::default()
    };
    let run = eframe::run_native(
        "hrpd",
        options,
        Box::new(move |cc| {
            let reader = Arc::new(hrpd_cli::read);
            let app = App::new(
                cc,
                cli.input,
                cli.folder,
                reader,
                files::dialog(),
                settings::folder(),
            )?;
            Ok(Box::new(app))
        }),
    );
    match run {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("hrpd-gui: {error}");
            ExitCode::FAILURE
        }
    }
}
