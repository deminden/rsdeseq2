//! Borrowed primitive statistics. Every calculation is in the standalone core.
use super::{input_slice, output_slice, run_backend};
use rsdeseq2::glm::{WaldAlternative, WaldTestOptions};

pub(super) unsafe fn borrowed_wald_options(
    genes: usize,
    threshold: f64,
    alternative: i32,
    use_t: u8,
    df_len: usize,
    df: *const f64,
) -> Result<WaldTestOptions, String> {
    let alternative = match alternative {
        0 => WaldAlternative::GreaterAbs,
        1 => WaldAlternative::GreaterAbsUpshot,
        2 => WaldAlternative::GreaterAbs2014,
        3 => WaldAlternative::LessAbs,
        4 => WaldAlternative::Greater,
        5 => WaldAlternative::Less,
        _ => return Err("unknown Wald alternative".into()),
    };
    if use_t > 1 {
        return Err("Wald useT flag must be zero or one".into());
    }
    let options = if use_t == 0 {
        if df_len != 0 || !df.is_null() {
            return Err("missing Wald df buffer".into());
        }
        WaldTestOptions::normal()
    } else {
        // SAFETY: the C caller passes a readable buffer of these dimensions that stays valid for this call (see the export's safety contract).
        let df = unsafe { input_slice(df, df_len, "Wald df")? };
        if df.len() == 1 {
            WaldTestOptions::t_degrees_of_freedom(df[0])
        } else if df.len() == genes {
            WaldTestOptions::t_per_gene_degrees_of_freedom(df.to_vec())
        } else {
            return Err("Wald df must be scalar or one per gene".into());
        }
    }
    .with_lfc_threshold(threshold, alternative);
    Ok(options)
}

/// # Safety
/// C validates G-element beta/SE/output arrays, scalar or G-element df, and
/// scalar options. Buffers are borrowed only for this synchronous call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rsdeseq2_r_wald_statistics(
    genes: usize,
    beta: *const f64,
    se: *const f64,
    threshold: f64,
    alternative: i32,
    use_t: u8,
    df_len: usize,
    df: *const f64,
    missing: f64,
    stat: *mut f64,
    pvalue: *mut f64,
) -> i32 {
    run_backend(|| {
        let options =
            // SAFETY: these pointers come from the C caller under this export's contract, which satisfies the helper's `# Safety` requirements.
            unsafe { borrowed_wald_options(genes, threshold, alternative, use_t, df_len, df)? };
        // SAFETY: the C caller passes a readable buffer of these dimensions that stays valid for this call (see the export's safety contract).
        let beta = unsafe { input_slice(beta, genes, "Wald estimates")? };
        // SAFETY: the C caller passes a readable buffer of these dimensions that stays valid for this call (see the export's safety contract).
        let se = unsafe { input_slice(se, genes, "Wald standard errors")? };
        let result = rsdeseq2::glm::wald_test_from_estimates(beta, se, &options)
            .map_err(|e| e.to_string())?;
        // SAFETY: the C caller passes a writable buffer of this length, uniquely borrowed for this call (see the export's safety contract).
        let stat = unsafe { output_slice(stat, genes, "Wald statistics")? };
        // SAFETY: the C caller passes a writable buffer of this length, uniquely borrowed for this call (see the export's safety contract).
        let pvalue = unsafe { output_slice(pvalue, genes, "Wald p-values")? };
        for gene in 0..genes {
            stat[gene].write(result.stat[gene].unwrap_or(missing));
            pvalue[gene].write(result.pvalue[gene].unwrap_or(missing));
        }
        Ok(())
    })
}

/// # Safety
/// C validates G-element statistics/output and scalar or G-element df. No
/// pointer is retained, and the missing sentinel is transport formatting only.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rsdeseq2_r_lrt_pvalues(
    genes: usize,
    statistics: *const f64,
    df_len: usize,
    df: *const f64,
    missing: f64,
    output: *mut f64,
) -> i32 {
    run_backend(|| {
        // SAFETY: the C caller passes a readable buffer of these dimensions that stays valid for this call (see the export's safety contract).
        let statistics = unsafe { input_slice(statistics, genes, "LRT statistics")? };
        // SAFETY: the C caller passes a readable buffer of these dimensions that stays valid for this call (see the export's safety contract).
        let df = unsafe { input_slice(df, df_len, "LRT df")? };
        let result = rsdeseq2::glm::lrt_pvalues_from_statistics(statistics, df)
            .map_err(|e| e.to_string())?;
        // SAFETY: the C caller passes a writable buffer of this length, uniquely borrowed for this call (see the export's safety contract).
        let output = unsafe { output_slice(output, genes, "LRT p-values")? };
        for (target, value) in output.iter_mut().zip(result) {
            target.write(value.unwrap_or(missing));
        }
        Ok(())
    })
}

/// # Safety
/// The caller supplies one writable double and one writable flag. The flag
/// distinguishes an absent saturated-model cutoff from a numerical value.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rsdeseq2_r_default_cooks_cutoff(
    samples: usize,
    coefficients: usize,
    output: *mut f64,
    present: *mut u8,
) -> i32 {
    run_backend(|| {
        let cutoff = rsdeseq2::results::default_cooks_cutoff(samples, coefficients)
            .map_err(|e| e.to_string())?;
        // SAFETY: the C caller passes a writable buffer of this length, uniquely borrowed for this call (see the export's safety contract).
        let output = unsafe { output_slice(output, 1, "Cook's cutoff")? };
        // SAFETY: the C caller passes a writable buffer of this length, uniquely borrowed for this call (see the export's safety contract).
        let present = unsafe { output_slice(present, 1, "Cook's cutoff flag")? };
        output[0].write(cutoff.unwrap_or(0.0));
        present[0].write(u8::from(cutoff.is_some()));
        Ok(())
    })
}

/// # Safety
/// C validates five readable arrays and two distinct writable arrays of
/// `genes` doubles, and scalar or per-gene df when the selected test needs it.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rsdeseq2_r_log_result_probabilities(
    genes: usize,
    columns: *const *const f64,
    threshold: f64,
    alternative: i32,
    use_t: u8,
    df_len: usize,
    df: *const f64,
    is_lrt: u8,
    missing: f64,
    log_pvalue: *mut f64,
    log_padj: *mut f64,
) -> i32 {
    run_backend(|| {
        // SAFETY: the C caller passes five readable pointers of the stated length.
        let columns = unsafe { input_slice(columns, 5, "result columns")? };
        // SAFETY: each column points to a readable buffer for this synchronous call.
        let [beta, se, statistic, pvalue, padj] = unsafe {
            [
                input_slice(columns[0], genes, "result coefficients")?,
                input_slice(columns[1], genes, "result standard errors")?,
                input_slice(columns[2], genes, "result statistics")?,
                input_slice(columns[3], genes, "result p-values")?,
                input_slice(columns[4], genes, "result adjusted p-values")?,
            ]
        };
        let mut values = if is_lrt == 1 {
            // SAFETY: the LRT route receives a readable df array of length df_len.
            let df = unsafe { input_slice(df, df_len, "LRT df")? };
            rsdeseq2::glm::lrt::lrt_log_pvalues_from_statistics(statistic, df)
        } else {
            // SAFETY: the Wald route receives the documented scalar and df transport.
            let options =
                unsafe { borrowed_wald_options(genes, threshold, alternative, use_t, df_len, df)? };
            rsdeseq2::glm::wald_log_pvalues_from_results(beta, se, statistic, pvalue, &options)
        }
        .map_err(|error| error.to_string())?;
        for (value, ordinary) in values.iter_mut().zip(pvalue) {
            if !ordinary.is_finite() {
                *value = None;
            }
        }
        let selected = values
            .iter()
            .zip(padj)
            .map(|(&log_pvalue, ordinary)| ordinary.is_finite().then_some(log_pvalue).flatten())
            .collect::<Vec<_>>();
        let adjusted = rsdeseq2::multiple_testing::bh_adjust_log(&selected);
        // SAFETY: C allocates two distinct writable gene-length vectors for these results.
        let (p_output, q_output) = unsafe {
            (
                output_slice(log_pvalue, genes, "log p-values")?,
                output_slice(log_padj, genes, "log adjusted p-values")?,
            )
        };
        for ((target_p, target_q), (p, q)) in p_output
            .iter_mut()
            .zip(q_output)
            .zip(values.into_iter().zip(adjusted))
        {
            target_p.write(p.unwrap_or(missing));
            target_q.write(q.unwrap_or(missing));
        }
        Ok(())
    })
}
