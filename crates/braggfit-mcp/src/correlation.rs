//! How far the data tell the refined parameters apart.

use std::fmt::Write as _;

use braggfit_project::Snapshot;
use serde::Serialize;

/// What is a strong correlation when nobody says.
pub const STRONG: f64 = 0.5;

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Pair {
    pub parameters: [String; 2],
    pub correlation: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Correlations {
    pub names: Vec<String>,
    /// Row by row, 1 on the diagonal.
    pub matrix: Vec<Vec<f64>>,
}

impl Correlations {
    /// Of the refinement that made `snapshot`. A parameter that ended at a bound is not in it.
    pub fn of(snapshot: &Snapshot) -> Result<Self, String> {
        let fit = (snapshot.fit.as_ref()).ok_or("this snapshot is not of a refinement")?;
        let covariance = (fit.covariance.as_ref())
            .ok_or("the refinement did not end in a state that has uncertainties")?;
        let size = covariance.names().len().max(1);
        let matrix = covariance.correlations();
        Ok(Self {
            names: covariance.names().to_vec(),
            matrix: matrix.chunks(size).map(<[f64]>::to_vec).collect(),
        })
    }

    /// The pairs of at least `above`, whatever the sign, the strongest first.
    #[must_use]
    pub fn strong(&self, above: f64) -> Vec<Pair> {
        let size = self.names.len();
        let all = (0..size).flat_map(|i| (i + 1..size).map(move |j| (i, j)));
        let mut pairs: Vec<Pair> = all
            .filter(|&(i, j)| self.matrix[i][j].abs() >= above)
            .map(|(i, j)| Pair {
                parameters: [self.names[i].clone(), self.names[j].clone()],
                correlation: self.matrix[i][j],
            })
            .collect();
        pairs.sort_by(|a, b| b.correlation.abs().total_cmp(&a.correlation.abs()));
        pairs
    }

    #[must_use]
    pub fn pairs_text(&self, above: f64) -> String {
        let mut text = String::new();
        for Pair {
            parameters: [a, b],
            correlation,
        } in self.strong(above)
        {
            let _ = writeln!(text, "{correlation:+.3}  {a}  {b}");
        }
        text
    }

    /// The whole matrix, a numbered line for each parameter with its name at the end.
    #[must_use]
    pub fn text(&self) -> String {
        let mut text = String::from("#     ");
        for i in 1..=self.names.len() {
            let _ = write!(text, "{i:>7}");
        }
        text.push('\n');
        for (i, (name, row)) in self.names.iter().zip(&self.matrix).enumerate() {
            let _ = write!(text, "{:<6}", i + 1);
            for value in row {
                let _ = write!(text, "{value:>7.3}");
            }
            let _ = writeln!(text, "  {name}");
        }
        text
    }
}
