//! Sizes, strains and shifts of the peaks by the direction in the crystal.

use crate::engine::{ExtraSize, HklShift, SizeShape, TermSpec, laue_class};

use super::codes::Codes;
use super::pattern::{Plan, leave_term};
use super::{Loss, at};
use crate::pcr::convert::VARIANCE;
use crate::pcr::convert::anisotropy::Crystal;
use crate::pcr::convert::anisotropy::inverse::{Correlation, Law};
use crate::pcr::convert::strain_unit;
use crate::pcr::model::{Block, Contribution, Param};
use crate::pcr::text::Number;

/// The first profile function that reads a share of the strain.
const FIRST_SHARED: i32 = 7;

fn strains(plan: &Plan, place: usize) -> Option<(usize, i32)> {
    let mut terms = plan.terms.iter().enumerate();
    terms.find_map(|(i, term)| match term {
        TermSpec::Strain { phase, .. } if *phase == place => Some((i, 1)),
        TermSpec::CorrelatedStrain { phase, .. } if *phase == place => Some((i, 0)),
        TermSpec::HarmonicStrain { phase, .. } if *phase == place => Some((i, 4)),
        _ => None,
    })
}

/// `Str`, one number for a phase in all patterns, and `Sol`.
pub fn kinds(plans: &[Plan], places: &[Option<usize>]) -> (i32, i32) {
    let there = || (plans.iter().zip(places)).filter_map(|(plan, at)| Some((plan, (*at)?)));
    let strain = there().find_map(|(plan, place)| strains(plan, place));
    let is_of = |place: usize| move |term: &TermSpec| matches!(term, TermSpec::HklShifts { phase, .. } if *phase == place);
    let shifted = there().any(|(plan, place)| plan.terms.iter().any(is_of(place)));
    (strain.map_or(0, |(_, kind)| kind), i32::from(shifted))
}

/// What the written phase has of the reflections of the whole phase.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Listed {
    /// One of each family that the space group does not extinguish.
    Families,
    /// All but the opposite ones, of moments with the period of the cell.
    Halves,
    /// None with whole indices.
    Satellites,
}

struct Writer<'a, 'b, 'c> {
    plan: &'a Plan<'a>,
    place: usize,
    crystal: Crystal,
    laue: &'static str,
    codes: &'b mut Codes<'c>,
}

impl Writer<'_, '_, '_> {
    fn own(&self, name: &str) -> String {
        let phase = &self.plan.phases[self.place].name;
        self.plan.scope.name(self.codes, &format!("{phase}/{name}"))
    }

    fn leave(&mut self, term: &TermSpec, what: &str) {
        leave_term(self.codes, self.plan.scope, self.plan.setup, term, what);
    }

    /// All parameters of a term but those of its mixing, without the phase.
    fn names(&self, term: &TermSpec) -> Vec<String> {
        let mut terms = self.plan.setup.terms.iter();
        let known = terms.find(|own| own.spec().as_ref() == Some(term));
        let names = known.into_iter().flat_map(|own| own.parameters());
        names
            .filter_map(|own| Some(own.name.rsplit_once('/')?.1.to_owned()))
            .filter(|name| !name.ends_with("_mixing"))
            .collect()
    }

    /// What one of the program is here, over one of a pattern of angles.
    fn unit(&self, law: Law) -> f64 {
        let strain = (self.plan.energies).map_or(1.0, |own| strain_unit(own.c));
        match law {
            Law::Quartic => strain,
            Law::Harmonics => strain.sqrt(),
            Law::Size => 1.0,
            Law::Shift if self.plan.flight.is_some() => 1.0_f64.to_degrees(),
            Law::Shift if self.plan.energies.is_some() => 0.5_f64.to_degrees(),
            Law::Shift => 1.0,
        }
    }

    /// The first model that says all parameters of the term, and its lines.
    fn by_model(&mut self, law: Law, term: &TermSpec) -> Option<(i32, Vec<Block>)> {
        let names = self.names(term);
        let models = law.models(self.laue).into_iter();
        let inverse = models
            .filter_map(|model| self.crystal.inverse(law, model))
            .find(|inverse| {
                let mut others = names.iter().filter(|name| !inverse.names.contains(*name));
                others.all(|name| self.codes.value(&self.own(name)) == 0.0)
            })?;
        for name in names.iter().filter(|name| !inverse.names.contains(*name)) {
            let own = self.own(name);
            self.codes.constant(&own, "it");
        }
        let less = self.unit(law).recip();
        let numbers = inverse.numbers.iter().map(|sum| {
            let sum = sum.iter().map(|(n, gain)| (self.own(n), less * gain));
            let sum: Vec<_> = sum.collect();
            self.codes.sum(&sum)
        });
        let numbers: Vec<Param> = numbers.collect();
        Some((inverse.model, lines(&numbers, law.counts(inverse.model))))
    }

    fn axis(&mut self, vector: [i32; 3]) -> Option<Block> {
        let planes = self.crystal.planes(vector)?;
        Some(Block::Plain(at(planes.map(Number::from).to_vec())))
    }

    fn shifts(&mut self) -> Vec<Block> {
        let place = self.place;
        let term = self.plan.terms.iter().find_map(|term| match term {
            TermSpec::HklShifts { phase, shifts } if *phase == place => Some((term, shifts)),
            _ => None,
        });
        let mut first = vec![Param::default(); 3];
        let none = |first| vec![Block::Shifts(first, at(0))];
        let Some((term, shifts)) = term else {
            return none(first);
        };
        let along = match shifts[..] {
            [HklShift::Cosine(axis)] => Some((1, axis, "shift_cos")),
            [HklShift::Sine(axis)] => Some((-1, axis, "shift_sin")),
            _ => None,
        };
        if let Some((model, axis, name)) = along
            && let Some(axis) = self.axis(axis)
        {
            let name = self.own(name);
            first[0] = self.codes.scaled(&name, 1.0);
            return vec![Block::Shifts(first, at(model)), axis];
        }
        let are_forms = shifts.iter().all(|own| matches!(own, HklShift::Form(_)));
        if are_forms && let Some((model, lines)) = self.by_model(Law::Shift, term) {
            let mut blocks = vec![Block::Shifts(first, at(model))];
            blocks.extend(lines);
            return blocks;
        }
        self.leave(term, "shifts of classes of reflections");
        none(first)
    }

    fn size(&mut self, made: &mut Contribution) {
        let place = self.place;
        let Some(term) = (self.plan.terms.iter())
            .find(|term| matches!(term, TermSpec::Size { phase, .. } if *phase == place))
        else {
            return;
        };
        let TermSpec::Size { shape, extra, .. } = term else {
            return;
        };
        let mixing = self.own("size_mixing");
        let is_lorentzian = self.codes.value(&mixing) == 1.0;
        let found = match (shape, &extra[..]) {
            _ if !is_lorentzian => None,
            (SizeShape::Harmonics(_), []) => self.by_model(Law::Size, term),
            (_, [ExtraSize::Platelet(axis)]) => self.along(term, 1, *axis, "size_plate", made),
            (_, [ExtraSize::Needle(axis)]) => self.along(term, -1, *axis, "size_needle", made),
            _ => None,
        };
        let Some((model, lines)) = found else {
            self.leave(term, "the size");
            return;
        };
        self.codes.constant(&mixing, "the shape of the size");
        made.size_model = at(model);
        made.anisotropic.extend(lines);
    }

    fn along(
        &mut self,
        term: &TermSpec,
        model: i32,
        vector: [i32; 3],
        name: &str,
        made: &mut Contribution,
    ) -> Option<(i32, Vec<Block>)> {
        let others = self.names(term).into_iter().filter(|own| own != name);
        let others: Vec<String> = others.map(|own| self.own(&own)).collect();
        if others.iter().any(|own| self.codes.value(own) != 0.0) {
            return None;
        }
        let axis = self.axis(vector)?;
        for own in others {
            self.codes
                .constant(&own, "a part of the size beside another");
        }
        let name = self.own(name);
        let size = self.codes.scaled(&name, 1.0);
        match &mut made.flight {
            Some(flight) => flight.l_size = size,
            None => made.widths.lor_siz = size,
        }
        Some((model, vec![axis]))
    }

    /// The first model of `Str` 0 that says the parameters.
    fn correlated(&mut self, forms: &[[f64; 6]], made: &mut Contribution) -> Option<i32> {
        let between = |i: usize, j: usize| format!("strain{i}_{j}");
        let known = self.crystal.deviations(forms);
        let known = known.into_iter().find(|known| {
            known.correlations.iter().all(|(i, j, by)| match by {
                Correlation::Number(x) => {
                    let name = self.own(&between(*i, *j));
                    self.codes.is_fixed(&name) && self.codes.value(&name) == *x
                }
                Correlation::Param(..) => true,
            })
        })?;
        let mut numbers = vec![Param::default(); known.count];
        let less = self.unit(Law::Quartic).sqrt().recip();
        for (place, i, gain) in known.sizes {
            let name = self.own(&format!("strain{i}"));
            numbers[place] = self.codes.scaled(&name, less * gain);
        }
        for (i, j, by) in known.correlations {
            let name = self.own(&between(i, j));
            match by {
                Correlation::Number(_) => self.codes.claim(&name),
                Correlation::Param(place, sign) => {
                    numbers[place] = self.codes.scaled(&name, sign);
                }
            }
        }
        let sample = &mut made.sample;
        [sample.str1, sample.str2, sample.str3] = [numbers[0], numbers[1], numbers[2]];
        if numbers.len() > 3 {
            made.anisotropic.push(Block::Coded(numbers.split_off(3)));
        }
        Some(known.model)
    }

    fn strain(&mut self, kind: i32, made: &mut Contribution) {
        let own = strains(self.plan, self.place).map(|(i, own)| (&self.plan.terms[i], own));
        let law = match kind {
            1 => Some(Law::Quartic),
            4 => Some(Law::Harmonics),
            _ => None,
        };
        let model = match (own, law) {
            (Some((term, own)), _) if own != kind => {
                self.leave(
                    term,
                    "the strain, of another kind than in the first pattern,",
                );
                None
            }
            (Some((TermSpec::CorrelatedStrain { components, .. }, _)), _) => {
                let forms: Vec<[f64; 6]> = components.iter().map(|own| own.form).collect();
                self.correlated(&forms, made)
            }
            (Some((term, _)), Some(law)) => self.by_model(law, term).map(|(model, lines)| {
                made.anisotropic.extend(lines);
                if kind == 4 && model == 1 {
                    made.anisotropic
                        .push(Block::Plain(at(vec![Number::default(); 3])));
                }
                model
            }),
            _ => None,
        };
        // `Str` is that of all patterns, so one without a strain has its lines too.
        let is_said = model.is_some();
        let model = model.or_else(|| {
            let law = law?;
            let model = law.models(self.laue).first().copied()?;
            let counts = law.counts(model);
            let none = vec![Param::default(); counts.iter().sum()];
            made.anisotropic.extend(lines(&none, counts));
            if kind == 4 && model == 1 {
                made.anisotropic
                    .push(Block::Plain(at(vec![Number::default(); 3])));
            }
            Some(model)
        });
        let Some(model) = model else {
            if let Some((term, _)) = own {
                self.leave(term, "the strain");
            }
            return;
        };
        made.strain_model = at(model);
        let mut share = Param::default();
        if let Some((term, _)) = own.filter(|(_, own)| *own == kind) {
            if is_said {
                let mixing = self.own("strain_mixing");
                if made.control.item.npr >= FIRST_SHARED {
                    share = self.codes.scaled(&mixing, 1.0);
                } else {
                    if self.codes.is_active(&mixing) {
                        let reason = "the shape has no Lorentzian width in the program";
                        self.codes.leave(&mixing, reason, Loss::Curve);
                    }
                    self.codes.claim(&mixing);
                }
            } else {
                self.leave(term, "the strain");
            }
        }
        if made.control.item.npr >= FIRST_SHARED {
            made.anisotropic.push(Block::Pairs(vec![share]));
        }
    }

    /// Widths and shifts of single reflections.
    fn single(&mut self, listed: Listed, made: &mut Contribution) {
        let mut terms = self.plan.terms.iter();
        let Some((term, reflections)) = terms.find_map(|term| match term {
            TermSpec::Single {
                phase, reflections, ..
            } if *phase == self.place => Some((term, reflections)),
            _ => None,
        }) else {
            return;
        };
        let is_of_times = self.plan.flight.is_some();
        if self.plan.energies.is_some() || !is_of_times && made.control.item.npr != 7 {
            self.leave(term, "the widths of single reflections");
            return;
        }
        let group = self.plan.phases[self.place].space_group();
        for &hkl in reflections {
            let [h, k, l] = hkl;
            for kind in ["fwhm", "eta", "fwhm_right", "eta_right"] {
                let name = self.own(&format!("{kind}_{h}_{k}_{l}"));
                if self.codes.is_active(&name) {
                    let reason = "a special reflection has no FWHM or eta to add";
                    self.codes.leave(&name, reason, Loss::Curve);
                }
                self.codes.claim(&name);
            }
            let there = match listed {
                Listed::Satellites => continue,
                Listed::Halves => self.crystal.halves(hkl),
                Listed::Families if group.is_systematically_absent(hkl) == Ok(true) => continue,
                Listed::Families => self.crystal.listed(hkl).into_iter().collect(),
            };
            if there.is_empty() {
                let what = format!("the width of {h} {k} {l} of {}", self.plan.scope.pattern);
                let reason = "which of the equivalent reflections the program lists is not known";
                for kind in ["variance", "lorentzian", "shift", "rise", "fall"] {
                    let name = self.own(&format!("{kind}_{h}_{k}_{l}"));
                    self.codes.claim(&name);
                }
                self.codes.leave(what, reason, Loss::Curve);
                continue;
            }
            let variance = if is_of_times { 1.0 } else { VARIANCE.recip() };
            let mut numbers: Vec<Param> =
                [("variance", variance), ("lorentzian", 1.0), ("shift", 1.0)]
                    .map(|(kind, gain)| {
                        let name = self.own(&format!("{kind}_{h}_{k}_{l}"));
                        self.codes.scaled(&name, gain)
                    })
                    .to_vec();
            for kind in ["rise", "fall"] {
                let name = self.own(&format!("{kind}_{h}_{k}_{l}"));
                numbers.push(self.codes.scaled(&name, 1.0));
            }
            for hkl in there {
                let indices = hkl.map(Number::from);
                let indices = indices.into_iter().chain([Number::default()]).collect();
                let line = Block::Special(at(indices), numbers.clone());
                made.anisotropic.push(line);
                made.control.item.nsp_ref += 1;
            }
        }
    }
}

fn lines(numbers: &[Param], counts: &[usize]) -> Vec<Block> {
    let mut rest = numbers;
    let mut lines = Vec::new();
    for &count in counts {
        let (line, after) = rest.split_at(count);
        lines.push(Block::Coded(line.to_vec()));
        rest = after;
    }
    lines
}

/// After the shape, whose number tells whether a strain has a share.
pub fn crystallite(
    plan: &Plan,
    (place, reflections): (usize, Listed),
    (strain, shifts): (i32, i32),
    made: &mut Contribution,
    codes: &mut Codes,
) {
    let phase = &plan.phases[place];
    let mut writer = Writer {
        plan,
        place,
        crystal: Crystal::new(phase.space_group(), phase.cell()),
        laue: laue_class(phase.space_group()),
        codes,
    };
    if shifts != 0 {
        made.anisotropic = writer.shifts();
    }
    writer.size(made);
    writer.strain(strain, made);
    writer.single(reflections, made);
    let mut terms = plan.terms.iter();
    if let Some(term) =
        terms.find(|term| matches!(term, TermSpec::DirectedStrain { phase, .. } if *phase == place))
    {
        writer.leave(term, "the strain by laws of the direction");
    }
}
