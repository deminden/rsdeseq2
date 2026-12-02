//! Evaluate Converged dispersion estimates at fixed oracle inputs.

use rayon::prelude::*;
use rsdeseq2::dispersion::gene_est::{
    DispersionFitInput, DispersionPrior, DispersionRootRoute, GeneWiseDispersionOptions,
    line_search_dispersion,
};
use rsdeseq2::errors::DeseqError;
use rsdeseq2::options::Precision;
use rsdeseq2::prelude::DesignMatrix;
use serde::{Deserialize, Serialize};

#[derive(Deserialize)]
struct Case {
    contrast: String,
    gene: String,
    counts: Vec<u32>,
    means: Vec<f64>,
    design: Vec<Vec<f64>>,
    bounds: [f64; 2],
    prior: [f64; 2],
}

#[derive(Serialize)]
struct Fit {
    dispersion: f64,
    route: &'static str,
    stationary_points: u32,
    score_evaluations: usize,
}

#[derive(Serialize)]
struct Results {
    contrast: String,
    gene: String,
    gene_wise: Fit,
    map: Fit,
}

fn evaluate(case: Case) -> Result<Results, DeseqError> {
    let rows = case.design.len();
    let columns = case.design.first().map_or(0, Vec::len);
    if let Some(row) = case.design.iter().find(|row| row.len() != columns) {
        return Err(DeseqError::InvalidDimensions {
            context: "dispersion probe design columns".into(),
            expected: columns,
            actual: row.len(),
        });
    }
    let design = DesignMatrix::from_row_major(
        rows,
        columns,
        case.design.into_iter().flatten().collect(),
        None,
    )?;
    let options = GeneWiseDispersionOptions {
        precision: Precision::Converged,
        min_disp: case.bounds[0],
        max_disp: Some(case.bounds[1]),
        ..Default::default()
    };
    let fit = |prior: Option<DispersionPrior>, initial| {
        let mut input = DispersionFitInput::new(&case.counts, &case.means, initial, options, rows)
            .design(&design);
        if let Some(prior) = prior {
            input = input.prior(prior);
        }
        let result = line_search_dispersion(input)?;
        let diagnostics = result
            .root_diagnostics
            .ok_or_else(|| DeseqError::InvalidDispersion {
                reason: "Converged dispersion probe needs a route".into(),
            })?;
        let route = match diagnostics.route {
            DispersionRootRoute::LowerBound => "lower_bound",
            DispersionRootRoute::UpperBound => "upper_bound",
            DispersionRootRoute::Interior => "interior_root",
        };
        Ok::<_, DeseqError>(Fit {
            dispersion: result.dispersion,
            route,
            stationary_points: diagnostics.stationary_points,
            score_evaluations: result.iter,
        })
    };
    let gene_wise = fit(None, case.prior[0])?;
    let map = fit(
        Some(DispersionPrior::new(
            rcompat_numeric::numeric::math::ProfileMath::ln_p(case.prior[0]),
            case.prior[1],
        )?),
        gene_wise.dispersion,
    )?;
    Ok(Results {
        contrast: case.contrast,
        gene: case.gene,
        gene_wise,
        map,
    })
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let cases: Vec<Case> = serde_json::from_reader(std::io::stdin().lock())?;
    let fitted: Vec<_> = cases.into_par_iter().map(evaluate).collect();
    let fitted = fitted.into_iter().collect::<Result<Vec<_>, _>>()?;
    serde_json::to_writer(std::io::stdout().lock(), &fitted)?;
    Ok(())
}
