use egui::{CollapsingHeader, ScrollArea, Ui};
use hrpd_engine::{Amount, Member, Radiation, Restraint, Weighting};
use hrpd_mcp::view;
use hrpd_project::Command;
use serde_json::{Value, json};

use super::atoms::{Atoms, form_factors};
use super::desk::{Desk, colored, fact, heading, name};
use super::{Purpose, Request};
use crate::cells;
use crate::model::{self, Background};

pub struct Model {
    /// Range that new data are cut to.
    pub range: String,
    pub phase_name: String,
    pub resolution: Resolution,
    atoms: Atoms,
}

pub struct Resolution {
    pub res: String,
    pub bank: String,
}

impl Default for Model {
    fn default() -> Self {
        Self {
            range: String::new(),
            phase_name: "phase2".into(),
            resolution: Resolution {
                res: "1".into(),
                bank: "0".into(),
            },
            atoms: Atoms::default(),
        }
    }
}

impl Model {
    /// Files that are asked for go to `requests`.
    pub fn show(
        &mut self,
        ui: &mut Ui,
        desk: &mut Desk<'_>,
        pattern: usize,
        requests: &mut Vec<Request>,
    ) {
        let snapshot = std::sync::Arc::clone(&desk.view.snapshot);
        let Some(member) = snapshot.experiment.patterns.get(pattern) else {
            ui.label("There is no model yet: open a project or import a PCR file.");
            return;
        };
        ScrollArea::vertical().auto_shrink(false).show(ui, |ui| {
            let part = |title: &str| CollapsingHeader::new(title).default_open(true);
            part("Data and radiation").show(ui, |ui| self.data(ui, desk, member, requests));
            part("Peak shape").show(ui, |ui| {
                self.shape(ui, desk, member, None);
                self.resolution(ui, member, requests);
            });
            part("Background").show(ui, |ui| self.background(ui, desk, member, requests));
            part("Corrections").show(ui, |ui| self.corrections(ui, desk, member));
            part("Phases").show(ui, |ui| self.phases(ui, desk, member, requests));
            part("Restraints").show(ui, |ui| {
                restraints(ui, desk, &snapshot.experiment.restraints)
            });
            part("Rigid bodies").show(ui, |ui| self.atoms.bodies(ui, desk, requests));
            part("Distances and angles").show(ui, |ui| self.atoms.geometry(ui, desk, requests));
        });
    }

    fn data(
        &mut self,
        ui: &mut Ui,
        desk: &mut Desk<'_>,
        member: &Member,
        requests: &mut Vec<Request>,
    ) {
        let setup = &member.setup;
        let pattern = || member.name.clone();
        let angles = &setup.data.two_theta;
        if let (Some(first), Some(last)) = (angles.first(), angles.last()) {
            let text = format!("{} points, 2θ {first} to {last}°", angles.len());
            fact(ui, desk.colors, "data in use", &text);
        }
        ui.horizontal(|ui| {
            super::desk::caption(ui, desk.colors, "");
            if ui.button("Load data…").clicked() {
                match model::range(&self.range) {
                    Ok([min, max]) => requests.push(Request::Files(Purpose::Data {
                        pattern: pattern(),
                        min,
                        max,
                    })),
                    Err(reason) => requests.push(Request::Refuse(reason)),
                }
            }
            let edit = egui::TextEdit::singleline(&mut self.range);
            let edit = edit.hint_text("all, or 10 to 120").desired_width(110.0);
            let response = ui.add(edit);
            name(ui.ctx(), response.id, "range of new data");
        });
        excluded(ui, desk, member);
        let lines: Vec<String> = setup
            .lines
            .iter()
            .map(|l| l.wavelength.to_string())
            .collect();
        fact(ui, desk.colors, "wavelengths (Å)", &lines.join(", "));

        let key = |what: &str| format!("{}: {what}", member.name);
        let kinds = ["X-rays".to_owned(), "neutrons".to_owned()];
        let (now, polarization) = match setup.radiation {
            Radiation::XRay { polarization } => (0, Some(polarization)),
            Radiation::Neutron => (1, None),
        };
        let radiation = |radiation| {
            Ok(vec![Command::SetRadiation {
                pattern: pattern(),
                radiation,
            }])
        };
        desk.choice(
            ui,
            &key("radiation"),
            "radiation",
            &kinds[now],
            &kinds,
            |i| {
                radiation(match i {
                    0 => Radiation::XRay {
                        polarization: polarization.unwrap_or(0.5),
                    },
                    _ => Radiation::Neutron,
                })
            },
        );
        if let Some(polarization) = polarization {
            let shown = cells::number(polarization);
            desk.line(ui, &key("polarization"), "polarization", &shown, |text| {
                radiation(Radiation::XRay {
                    polarization: cells::parse_value(text)?,
                })
            });
        }
        let choices = [Weighting::Sqrt, Weighting::Unit, Weighting::Likelihood];
        let words = choices.map(|w| model::weighting(w).to_owned());
        let now = match (setup.weighting, setup.data.sigma.is_some()) {
            (Some(weighting), _) => model::weighting(weighting),
            (None, true) => "σ in the data",
            (None, false) => "default",
        };
        desk.choice(ui, &key("weighting"), "weighting", now, &words, |index| {
            Ok(vec![Command::SetWeighting {
                pattern: pattern(),
                weighting: choices[index],
            }])
        });
        if desk.view.snapshot.experiment.patterns.len() > 1 {
            let shown = cells::number(member.weight);
            desk.line(ui, &key("weight"), "weight", &shown, |text| {
                Ok(vec![Command::SetWeight {
                    pattern: pattern(),
                    weight: cells::parse_value(text)?,
                }])
            });
        }
        let shown = setup.max_iterations.to_string();
        desk.line(ui, &key("iterations"), "most iterations", &shown, |text| {
            Ok(vec![Command::SetMaxIterations {
                pattern: pattern(),
                max_iterations: cells::parse_whole(text)?,
            }])
        });
    }

    fn shape(&mut self, ui: &mut Ui, desk: &mut Desk<'_>, member: &Member, phase: Option<usize>) {
        let phase = phase.map(|index| &member.setup.phases[index]);
        let own = match phase {
            Some(phase) => &phase.shape,
            None => &member.setup.shape,
        };
        let shape = json!(own);
        let key = match phase {
            Some(phase) => format!("{}/{}: shape", member.name, phase.name),
            None => format!("{}: shape", member.name),
        };
        let set = |shape| model::set_shape(member, phase.map(|p| p.name.as_str()), shape);
        let examples = view::shapes();
        let absent = match phase {
            Some(_) => "that of the pattern",
            None => "default",
        };
        let words = examples
            .iter()
            .map(|e| model::shape_name(e).replace('_', " "));
        let words: Vec<String> = std::iter::once(absent.to_owned()).chain(words).collect();
        let now = match own {
            Some(_) => model::shape_name(&shape).replace('_', " "),
            None => absent.to_owned(),
        };
        desk.choice(ui, &key, "shape", &now, &words, |index| {
            set(match index {
                0 => Value::Null,
                _ => examples[index - 1].clone(),
            })
        });
        if own.is_some() {
            desk.form(ui, &key, &shape, &[], set);
            desk.json(ui, &key, &shape, set);
        }
    }

    fn resolution(&mut self, ui: &mut Ui, member: &Member, requests: &mut Vec<Request>) {
        ui.horizontal(|ui| {
            if ui.button("Load resolution file…").clicked() {
                let Resolution { res, bank } = &self.resolution;
                let res = res.trim().parse::<i32>();
                let res = res.map_err(|_| "the kind (Res) of the file is a whole number".into());
                let read = res.and_then(|res| Ok((res, cells::parse_whole(bank)?)));
                requests.push(match read {
                    Ok((res, bank)) => Request::Files(Purpose::Resolution {
                        pattern: member.name.clone(),
                        res,
                        bank,
                    }),
                    Err(reason) => Request::Refuse(reason),
                });
            }
            for (label, text) in [
                ("Res", &mut self.resolution.res),
                ("bank", &mut self.resolution.bank),
            ] {
                ui.label(label);
                let response = ui.add(egui::TextEdit::singleline(text).desired_width(30.0));
                name(
                    ui.ctx(),
                    response.id,
                    &format!("{label} of the resolution file"),
                );
            }
        });
    }

    fn background(
        &mut self,
        ui: &mut Ui,
        desk: &mut Desk<'_>,
        member: &Member,
        requests: &mut Vec<Request>,
    ) {
        let now = model::background(member);
        let key = format!("{}: background", member.name);
        let set = |change: Background| model::set_background(member, change);
        let shown = now.terms.to_string();
        desk.line(
            ui,
            &format!("{key} terms"),
            "polynomial terms",
            &shown,
            |text| {
                set(Background {
                    terms: cells::parse_whole(text)?,
                    ..now.clone()
                })
            },
        );
        let shown = now.filter.map(|filter| filter.to_string());
        let shown = shown.unwrap_or_default();
        desk.line(
            ui,
            &format!("{key} filter"),
            "Fourier filter",
            &shown,
            |text| {
                let filter = match text.trim() {
                    "" => None,
                    text => Some(cells::parse_whole(text)?),
                };
                set(Background {
                    filter,
                    ..now.clone()
                })
            },
        );
        let parts = |parts| {
            set(Background {
                parts,
                ..now.clone()
            })
        };
        list(ui, desk, &key, &now.parts, &[], parts);
        ui.horizontal(|ui| {
            add(
                ui,
                desk,
                "Add part",
                &now.parts,
                &view::background_parts(),
                parts,
            );
            if ui.button("Load measured background…").clicked() {
                requests.push(Request::Files(Purpose::Background {
                    pattern: member.name.clone(),
                }));
            }
        });
    }

    fn corrections(&mut self, ui: &mut Ui, desk: &mut Desk<'_>, member: &Member) {
        let now = model::corrections(member);
        let phases = member.setup.phases.iter().map(|phase| phase.name.clone());
        let phases: Vec<String> = phases.collect();
        let key = format!("{}: correction", member.name);
        let set = |terms| model::set_corrections(member, terms);
        if now.is_empty() {
            ui.label(colored("none", desk.colors.muted));
        }
        list(ui, desk, &key, &now, &phases, set);
        add(ui, desk, "Add correction", &now, &view::corrections(), set);
    }

    fn phases(
        &mut self,
        ui: &mut Ui,
        desk: &mut Desk<'_>,
        member: &Member,
        requests: &mut Vec<Request>,
    ) {
        for (index, phase) in member.setup.phases.iter().enumerate() {
            heading(ui, &phase.name);
            let [a, b, c, alpha, beta, gamma] = phase.cell().map(cells::number);
            let text = format!("{a} {b} {c} Å   {alpha} {beta} {gamma}°");
            fact(ui, desk.colors, "cell", &text);
            let atoms: Vec<String> = phase.sites().into_iter().map(|site| site.label).collect();
            fact(ui, desk.colors, "atoms", &atoms.join(", "));
            if ui.button(format!("Parameters of {}", phase.name)).clicked() {
                requests.push(Request::Parameters(format!("{}/*", phase.name)));
            }
            self.shape(ui, desk, member, Some(index));
            let shown = phase.symmetry().join("; ");
            let key = format!("{}: symmetry", phase.name);
            desk.line(ui, &key, "symmetry instead", &shown, |text| {
                let operations = text.split(';').map(|part| part.trim().to_owned());
                Ok(vec![Command::SetSymmetry {
                    phase: phase.name.clone(),
                    operations: operations.filter(|part| !part.is_empty()).collect(),
                }])
            });
            self.intensities(ui, desk, member, index, requests);
            form_factors(ui, desk, member, phase);
        }
        if !member.setup.phases.is_empty() {
            ui.label(colored(crate::curves::EXAMPLE, desk.colors.muted));
        }
        heading(ui, "Another phase");
        ui.horizontal(|ui| {
            ui.label("name");
            let edit = egui::TextEdit::singleline(&mut self.phase_name).desired_width(110.0);
            let response = ui.add(edit);
            name(ui.ctx(), response.id, "name of the new phase");
            if ui.button("Add from CIF…").clicked() {
                let name = self.phase_name.trim().to_owned();
                requests.push(Request::Files(Purpose::Phase { name }));
            }
        });
    }

    fn intensities(
        &mut self,
        ui: &mut Ui,
        desk: &mut Desk<'_>,
        member: &Member,
        index: usize,
        requests: &mut Vec<Request>,
    ) {
        let phase = &member.setup.phases[index];
        if let Some(listing) = &phase.intensities {
            ui.horizontal(|ui| {
                super::desk::caption(ui, desk.colors, "intensities");
                ui.label(format!("{} given in a list", listing.reflections.len()));
                if ui.button("Use the atoms").clicked() {
                    desk.change(vec![Command::SetIntensities {
                        pattern: member.name.clone(),
                        phase: phase.name.clone(),
                        intensities: None,
                    }]);
                }
            });
            return;
        }
        ui.menu_button("Load intensities…", |ui| {
            for (amount, text) in [
                (Amount::Area, "areas"),
                (Amount::Strength, "multiplicity × |F|²"),
                (Amount::Amplitude, "|F| of the cell"),
                (Amount::ReducedAmplitude, "|F| of the primitive cell"),
            ] {
                if ui.button(text).clicked() {
                    requests.push(Request::Files(Purpose::Intensities {
                        pattern: member.name.clone(),
                        phase: phase.name.clone(),
                        amount,
                    }));
                }
            }
        });
    }
}

fn excluded(ui: &mut Ui, desk: &mut Desk<'_>, member: &Member) {
    let snapshot = std::sync::Arc::clone(&desk.view.snapshot);
    let regions = snapshot.excluded(&member.name);
    let set = |regions| {
        vec![Command::SetExcluded {
            pattern: member.name.clone(),
            regions,
        }]
    };
    let key = format!("{}: excluded", member.name);
    for (index, [low, high]) in regions.iter().enumerate() {
        let number = index + 1;
        let key = format!("{key} {number}");
        ui.horizontal(|ui| {
            super::desk::caption(
                ui,
                desk.colors,
                if index == 0 { "excluded (°)" } else { "" },
            );
            let shown = format!("{low} to {high}");
            desk.edit(ui, &key, &key, &shown, 150.0, |text| {
                let mut changed = regions.to_vec();
                changed[index] = model::region(text)?;
                Ok(set(changed))
            });
            let remove = ui.button("Remove");
            let label = format!("Remove excluded region {number}");
            name(ui.ctx(), remove.id, &label);
            if remove.clicked() {
                desk.change(set(model::without(regions, index)));
            }
        });
        desk.reason(ui, &key);
    }
    desk.line(ui, &key, "exclude", "", |text| {
        let mut more = regions.to_vec();
        more.push(model::region(text)?);
        Ok(set(more))
    });
    let measured = snapshot.measured(&member.name);
    let left_out =
        measured.map_or(0, |all| all.two_theta.len()) - member.setup.data.two_theta.len();
    let text = match regions.is_empty() {
        true => "as 20 to 21.5, or press exclude above the curves and drag".to_owned(),
        false => format!("{left_out} points are excluded and count nowhere"),
    };
    ui.label(colored(text, desk.colors.muted));
}

fn restraints(ui: &mut Ui, desk: &mut Desk<'_>, all: &[Restraint]) {
    let set = |all| vec![Command::SetRestraints(all)];
    for (index, restraint) in all.iter().enumerate() {
        ui.horizontal(|ui| {
            let remove = ui.button("Remove");
            name(
                ui.ctx(),
                remove.id,
                &format!("Remove restraint {}", index + 1),
            );
            if remove.clicked() {
                let mut left = all.to_vec();
                left.remove(index);
                desk.change(set(left));
            }
            ui.label(hrpd_mcp::restraints::text(restraint));
        });
    }
    desk.line(ui, "restraint", "add", "", |text| {
        let mut more = all.to_vec();
        more.push(hrpd_mcp::restraints::parse(text)?);
        Ok(set(more))
    });
    ui.label(colored(hrpd_mcp::restraints::EXAMPLE, desk.colors.muted));
}

/// Each with its fields and a way to take it out.
fn list(
    ui: &mut Ui,
    desk: &mut Desk<'_>,
    key: &str,
    all: &[Value],
    phases: &[String],
    set: impl Fn(Vec<Value>) -> model::Commands,
) {
    for (index, spec) in all.iter().enumerate() {
        let key = format!("{key} {}", index + 1);
        let kind = crate::forms::kind(spec).replace('_', " ");
        ui.horizontal(|ui| {
            heading(ui, &kind);
            let remove = ui.button("Remove");
            name(ui.ctx(), remove.id, &format!("Remove {kind}"));
            if remove.clicked() {
                match set(model::without(all, index)) {
                    Ok(commands) => desk.change(commands),
                    Err(_) => unreachable!("what is left was there before"),
                }
            }
        });
        let changed = |spec| set(model::replaced(all, index, spec));
        desk.form(ui, &key, spec, phases, changed);
        // What a file holds is not shown, so it cannot be typed either.
        if !matches!(&*kind, "resolution file" | "measured") {
            desk.json(ui, &key, spec, changed);
        }
    }
}

fn add(
    ui: &mut Ui,
    desk: &Desk<'_>,
    title: &str,
    all: &[Value],
    examples: &[Value],
    set: impl Fn(Vec<Value>) -> model::Commands,
) {
    ui.menu_button(title, |ui| {
        for example in examples {
            if ui.button(model::example_name(example)).clicked()
                && let Ok(commands) = set(model::added(all, example))
            {
                desk.change(commands);
            }
        }
    });
}
