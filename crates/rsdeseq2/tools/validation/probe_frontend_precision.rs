//! Export the library analysis used by the cross-frontend precision check.
//!
//! MODE `compatible` or `converged` runs the validated settings: no outlier
//! replacement, Cook's masking or independent filtering. MODE `defaults`
//! runs a bare `Analysis::new` on a default builder, as a first user would.

use rsdeseq2::core::Replacement;
use rsdeseq2::io::read_design_matrix_tsv;
use rsdeseq2::io::{read_count_matrix_tsv, write_deseq_results_tsv};
use rsdeseq2::options::Precision;
use rsdeseq2::prelude::{Analysis, DeseqBuilder};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args_os().skip(1).collect::<Vec<_>>();
    let [counts, design, reduced, mode, output, options @ ..] = args.as_slice() else {
        return Err("usage: probe_frontend_precision COUNTS DESIGN REDUCED|- MODE OUTPUT [--log-probabilities]".into());
    };
    let log_probabilities = match options {
        [] => false,
        [flag] if flag == "--log-probabilities" => true,
        _ => return Err("unknown frontend probe options".into()),
    };
    let counts = read_count_matrix_tsv(counts)?;
    let design = read_design_matrix_tsv(design)?;
    let reduced = if reduced == "-" {
        None
    } else {
        Some(read_design_matrix_tsv(reduced)?)
    };
    if mode == "defaults" {
        let fitted = DeseqBuilder::new()
            .threads(1)
            .run(&Analysis::new(&counts, &design))?;
        write_deseq_results_tsv(output, fitted.results().ok_or("missing results")?)?;
        return Ok(());
    }
    let precision = match mode.to_str() {
        Some("compatible") => Precision::Compatible,
        Some("converged") => Precision::Converged,
        _ => return Err("unknown precision mode".into()),
    };
    let builder = DeseqBuilder::new()
        .automatic_dispersion_means()
        .disable_cooks_cutoff()
        .disable_independent_filtering()
        .threads(1);
    let request = Analysis::new(&counts, &design)
        .replacement(Replacement::Off)
        .precision(precision)
        .log_probabilities(log_probabilities);
    let request = match reduced.as_ref() {
        Some(reduced) => request.lrt(reduced),
        None => request,
    };
    let fitted = builder.run(&request)?;
    write_deseq_results_tsv(output, fitted.results().ok_or("missing results")?)?;
    Ok(())
}
