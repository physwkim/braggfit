//! The structure drawn into a file by the command, without a window.

use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::Arc;

use braggfit::engine::Phase;
use braggfit::gui::draw::Picture;
use clap::Parser;
use image::RgbaImage;
use serde_json::json;

use crate::common::{Client, folder, save};
use crate::screen::card;
use crate::structure::{PEROVSKITE, measured, opened};

#[derive(Parser)]
struct Line {
    #[command(flatten)]
    picture: Picture,
}

fn saved(name: &str) -> PathBuf {
    let phase = Phase::from_cif_text("p", Arc::from(PEROVSKITE)).unwrap();
    let path = folder(name).join("p.json");
    save(&measured(phase), &path);
    path
}

fn draw(input: &Path, out: &Path, options: &str) -> Result<String, String> {
    let line = [Path::new("picture"), input, out].map(|own| own.display().to_string());
    let line = line
        .into_iter()
        .chain(options.split_whitespace().map(str::to_owned));
    let line = Line::try_parse_from(line).map_err(|error| error.to_string())?;
    line.picture.drawn_by(card())
}

fn seen(path: &Path) -> RgbaImage {
    image::open(path).unwrap().to_rgba8()
}

/// The share of the pixels that differ by more than two devices round apart.
fn apart(one: &RgbaImage, two: &RgbaImage) -> f64 {
    assert_eq!(one.dimensions(), two.dimensions());
    let other = one.pixels().zip(two.pixels());
    let other = other.filter(|(a, b)| a.0.iter().zip(b.0).any(|(a, b)| a.abs_diff(b) > 2));
    other.count() as f64 / one.pixels().len() as f64
}

#[test]
fn the_command_draws_the_picture_that_a_client_gets_from_the_window() {
    let mut screen = opened("draw-same");
    let input = saved("draw-same-files");
    let own = input.parent().unwrap();
    screen.tool("AI client");
    screen.click("Let an AI client in");
    screen.until("server", |s| s.session().place().server.is_some());
    let client = Client::new(screen.session().place().server.as_ref().unwrap());
    let mut pictures = Vec::new();
    for (name, options, asked) in [
        ("usual", "", json!({})),
        (
            "turned",
            "--direction 1,1,0 --cells 2 1 1 --polyhedra Ti --without-bonds Ba-O --width 600",
            json!({
                "direction": [1, 1, 0], "cells": [2, 1, 1], "polyhedra": ["Ti"],
                "without_bonds": [["Ba", "O"]], "width": 600,
            }),
        ),
        (
            "surface",
            "--along c --range -0.5:0.5,0:1,0:1 --surface observed --level 5 --ellipsoids",
            json!({
                "along": "c", "range": [[-0.5, 0.5], [0, 1], [0, 1]], "ellipsoids": true,
                "surface": { "density": { "kind": "observed" }, "level": 5 },
            }),
        ),
    ] {
        let path = own.join(format!("{name}.png"));
        let said = draw(&input, &path, options).unwrap();
        assert!(said.starts_with("p: a from "), "{said}");
        assert_eq!(said.contains("surface at 5"), name == "surface", "{said}");
        let write = json!({ "kind": "picture", "path": format!("{name}.png"), "structure": asked });
        let told = client.call("export", write).unwrap();
        let theirs = seen(Path::new(told["path"].as_str().unwrap()));
        let ours = seen(&path);
        assert_eq!(apart(&ours, &theirs), 0.0, "{name}");
        let bitmap = own.join(format!("{name}.bmp"));
        draw(&input, &bitmap, options).unwrap();
        assert_eq!(std::fs::read(&bitmap).unwrap()[..2], *b"BM", "{name}");
        pictures.push(ours);
    }
    let sizes = pictures.iter().map(RgbaImage::dimensions);
    assert_eq!(
        sizes.collect::<Vec<_>>(),
        [(900, 700), (600, 700), (900, 700)]
    );
    assert!(apart(&pictures[0], &pictures[2]) > 0.05);
}

#[test]
fn a_cif_is_drawn_without_data() {
    let cif = folder("draw-cif").join("perovskite.cif");
    std::fs::write(&cif, PEROVSKITE).unwrap();
    let out = cif.with_extension("png");
    let said = draw(&cif, &out, "--polyhedra Ti").unwrap();
    assert!(said.contains("a from "), "{said}");
    assert_eq!(seen(&out).dimensions(), (900, 700));
}

#[test]
fn a_picture_is_refused_in_words() {
    let input = saved("draw-refused");
    let folder = input.parent().unwrap();
    for (out, options, why) in [
        ("a.jpg", "", ".png, .bmp"),
        ("a.svg", "", "written as .png or .bmp"),
        ("a.png", "--along a --plane 1,1,0", "cannot be used with"),
        ("a.png", "--along d", "an axis is a, b, c"),
        ("a.png", "--direction 0,0,0", "0"),
        ("a.png", "--direction 1,1", "three numbers"),
        ("a.png", "--range 0:1,0:1", "a range is written as"),
        (
            "a.png",
            "--range 0:1,0:1,0:1 --cells 1 1 1",
            "cannot be used with",
        ),
        ("a.png", "--without-bonds Ba", "a pair of elements"),
        ("a.png", "--width 20", "200 to 2000 pixels"),
        ("a.png", "--level 2", "`--surface`"),
        ("a.png", "--phase q", "q"),
        ("a.png", "--polyhedra Zr", "Zr"),
        ("a.png", "--amplitudes Q1", "no amplitudes of modes"),
    ] {
        let refused = draw(&input, &folder.join(out), options).unwrap_err();
        assert!(refused.contains(why), "{options}: {refused}");
        assert!(!folder.join(out).exists(), "{options}");
    }
}

#[test]
fn the_program_draws_without_a_window() {
    let input = saved("draw-program");
    let run = |out: &Path| {
        let mut own = Command::new(env!("CARGO_BIN_EXE_braggfit-gui"));
        own.args(["picture".as_ref(), input.as_os_str(), out.as_os_str()]);
        own.env_remove("DISPLAY").env_remove("WAYLAND_DISPLAY");
        own.output().unwrap()
    };
    let out = input.with_file_name("own.png");
    let done = run(&out);
    let error = String::from_utf8_lossy(&done.stderr);
    assert!(done.status.success(), "{error}");
    assert!(done.stdout.starts_with(b"p: a from "));
    assert_eq!(seen(&out).dimensions(), (900, 700));
    let refused = run(&input.with_file_name("own.svg"));
    assert!(!refused.status.success());
    assert!(refused.stderr.starts_with(b"error: "));
}
