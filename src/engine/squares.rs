use crate::engine::experiment::{Patterns, Reflections, Stack};
use crate::engine::known::resolve;
use crate::engine::pattern::{Intensities, execution};
use crate::engine::refine::sigma_of;
use crate::engine::{EngineError, Extracted, Outcome};

/// χ² of a whole pattern as a function of the areas a of one phase, with all else as a Le Bail fit
/// left it: `rest` − 2 `right`·a + a·`normal`·a. That is the Rietveld χ² of any structure whose
/// areas these are: David, J. Appl. Cryst. 37 (2004) 621.
#[derive(Clone, Debug)]
pub struct AreaSquares {
    /// Those of the phase, by position.
    pub reflections: Vec<Extracted>,
    /// By reflection: the elements with those before it, as far back as they overlap, and its own
    /// as the last.
    pub normal: Vec<Vec<f64>>,
    pub right: Vec<f64>,
    /// Of the data without the background and the other phases.
    pub rest: f64,
}

/// Those of `phase` in the pattern `number` of a [Le Bail fit](crate::engine::lebail) that ended with
/// `outcome`.
pub fn area_squares<'a>(
    patterns: impl Into<Patterns<'a>>,
    outcome: &Outcome,
    number: usize,
    phase: &str,
) -> Result<AreaSquares, EngineError> {
    let patterns = patterns.into();
    let params = resolve(patterns.clone(), &outcome.params)?;
    let stack = Stack::new(&patterns, &Reflections::Observed(&params))?;
    let (part, fitted) = (&stack.parts[number], &outcome.patterns[number]);
    let own = fitted.extracted.iter().filter(|own| own.phase == phase);
    let mut reflections: Vec<Extracted> = own.cloned().collect();
    reflections.sort_by(|a, b| a.position.total_cmp(&b.position));

    let local = part.local(&params)?;
    let count = part.model.extracted_count();
    let intensities = vec![1.0; count];
    let shapes = (part.model).evaluate(&local, &Intensities::Extracted(&intensities), &[])?;
    let mut shapes = part.model.filtered(shapes, &local, &[])?.reflections;
    let mut numbered = reflections.clone();
    for (i, one) in numbered.iter_mut().enumerate() {
        one.area = (i + 1) as f64;
    }
    let mut columns = vec![(0, Vec::new()); reflections.len()];
    for (shape, place) in shapes.iter_mut().zip(part.model.areas(&numbered, &local)?) {
        if place > 0.0 {
            columns[place as usize - 1] = (shape.start, std::mem::take(&mut shape.values));
        }
    }

    let roots = match sigma_of(part.setup, &fitted.calculated, fitted.factors.free)? {
        Some(sigma) => sigma.iter().map(|sigma| sigma.recip()).collect(),
        None => vec![1.0; fitted.calculated.len()],
    };
    let data = &part.setup.data.intensity;
    let mut net: Vec<f64> = (data.iter().zip(&fitted.calculated))
        .map(|(y, calculated)| y - calculated)
        .collect();
    for ((start, column), one) in columns.iter_mut().zip(&reflections) {
        for ((v, net), root) in column
            .iter_mut()
            .zip(&mut net[*start..])
            .zip(&roots[*start..])
        {
            *net += one.area * *v;
            *v *= root;
        }
    }
    for (net, root) in net.iter_mut().zip(&roots) {
        *net *= root;
    }

    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
    let common = |i: usize, j: usize| {
        let ((a, first), (b, second)) = (&columns[i], &columns[j]);
        *a.max(b)..(a + first.len()).min(b + second.len())
    };
    let both = |i: usize, j: usize| {
        let points = common(i, j);
        let of = |k: usize| {
            let (start, column) = &columns[k];
            &column[points.start - start..points.end - start]
        };
        match points.is_empty() {
            true => 0.0,
            false => dot(of(i), of(j)),
        }
    };
    let normal = execution().map_ordered(columns.len(), 2, |i| {
        let first = (0..i).find(|&j| !common(i, j).is_empty());
        (first.unwrap_or(i)..=i).map(|j| both(i, j)).collect()
    });
    let right = columns.iter();
    Ok(AreaSquares {
        right: right.map(|(start, v)| dot(v, &net[*start..])).collect(),
        rest: dot(&net, &net),
        reflections,
        normal,
    })
}
