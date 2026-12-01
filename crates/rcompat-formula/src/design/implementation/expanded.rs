use super::*;
use crate::matrix::try_alloc_matrix;
/// Build a primitive expanded one-factor design and matching standard design.
///
/// The expanded matrix has columns `Intercept`, then one indicator per factor
/// level. The standard matrix has `Intercept`, then one treatment-style
/// indicator for every non-reference level. This helper owns only the matrix
/// construction step; callers still choose how to use the returned
/// `coefficient_groups` in beta-prior fitting and result assembly.
pub fn expanded_factor_design<S: AsRef<str>>(
    factor: &str,
    sample_levels: &[S],
    reference: &str,
) -> Result<ExpandedFactorDesign, Error> {
    validate_factor_design_inputs(factor, sample_levels, reference)?;
    let levels = ordered_levels(sample_levels, reference);
    let n_samples = sample_levels.len();

    let mut expanded_names = Vec::with_capacity(levels.len() + 1);
    expanded_names.push("Intercept".to_string());
    expanded_names.extend(
        levels
            .iter()
            .map(|level| expanded_factor_coefficient_name(factor, level)),
    );
    let mut expanded_values =
        try_alloc_matrix(n_samples, expanded_names.len(), "expanded factor design")?;
    for level in sample_levels {
        let level = level.as_ref();
        expanded_values.push(1.0);
        for candidate in &levels {
            expanded_values.push((level == candidate) as u8 as f64);
        }
    }
    let expanded_design = DesignMatrix::from_row_major(
        n_samples,
        expanded_names.len(),
        expanded_values,
        Some(expanded_names),
    )?;

    let non_reference_levels = levels
        .iter()
        .filter(|level| level.as_str() != reference)
        .collect::<Vec<_>>();
    let mut standard_names = Vec::with_capacity(non_reference_levels.len() + 1);
    standard_names.push("Intercept".to_string());
    standard_names.extend(
        non_reference_levels
            .iter()
            .map(|level| standard_factor_coefficient_name(factor, level, reference)),
    );
    let mut standard_values =
        try_alloc_matrix(n_samples, standard_names.len(), "standard factor design")?;
    for level in sample_levels {
        let level = level.as_ref();
        standard_values.push(1.0);
        for candidate in &non_reference_levels {
            standard_values.push((level == candidate.as_str()) as u8 as f64);
        }
    }
    let standard_design = DesignMatrix::from_row_major(
        n_samples,
        standard_names.len(),
        standard_values,
        Some(standard_names),
    )?;

    let mut coefficient_groups = Vec::with_capacity(standard_design.n_coefficients());
    coefficient_groups.push(vec![0]);
    for level in non_reference_levels {
        let expanded_column = levels
            .iter()
            .position(|candidate| candidate == level)
            .map(|idx| idx + 1)
            .ok_or_else(|| {
                crate::errors::invalid_options(format!(
                    "factor level '{}' is not present in expanded levels",
                    level
                ))
            })?;
        coefficient_groups.push(vec![expanded_column]);
    }

    let origin = DesignOrigin::formula(vec![factor.to_string()])?;
    Ok(ExpandedFactorDesign {
        expanded_design: expanded_design.with_origin(origin.clone()),
        standard_design: standard_design.with_origin(origin),
        coefficient_groups,
        levels,
    })
}

/// Build an expanded additive-factor design and matching standard design.
///
/// This covers primitive `~ factor1 + factor2 + ...` model-matrix
/// construction for categorical terms. The expanded matrix has one intercept
/// plus one indicator per level of each factor. The standard matrix has one
/// intercept plus one treatment-style indicator per non-reference level of
/// each factor. Interactions, nested terms, continuous covariates, and formula
/// parsing remain caller or wrapper responsibilities.
pub fn expanded_additive_factor_design(
    factors: &[ExpandedFactorSpec<'_>],
) -> Result<ExpandedAdditiveFactorDesign, Error> {
    expanded_additive_design(factors, &[])
}

/// Build an expanded additive design with categorical factors and numeric covariates.
///
/// Categorical terms use expanded indicator columns and treatment-style
/// reported columns as in [`expanded_additive_factor_design`]. Numeric
/// covariates are included unchanged in both expanded and standard designs and
/// are mapped one-to-one in the coefficient groups. Interactions, splines,
/// nested terms, transformed variables, and formula parsing remain caller or
/// wrapper responsibilities.
pub fn expanded_additive_design(
    factors: &[ExpandedFactorSpec<'_>],
    numeric_covariates: &[ExpandedNumericSpec<'_>],
) -> Result<ExpandedAdditiveFactorDesign, Error> {
    expanded_additive_design_with_interactions(factors, numeric_covariates, &[])
}

/// Build an expanded additive design with categorical factors, numerics, and factor interactions.
///
/// Factor-by-factor interactions add all level-pair products to the expanded
/// design and non-reference-by-non-reference treatment-style products to the
/// standard design. The interaction terms reference factor names already
/// supplied in `factors`.
pub fn expanded_additive_design_with_interactions(
    factors: &[ExpandedFactorSpec<'_>],
    numeric_covariates: &[ExpandedNumericSpec<'_>],
    interactions: &[ExpandedFactorInteractionSpec<'_>],
) -> Result<ExpandedAdditiveFactorDesign, Error> {
    expanded_additive_design_with_all_interactions(
        factors,
        numeric_covariates,
        interactions,
        &[],
        &[],
    )
}

/// Build an expanded additive design with all primitive pairwise interaction types.
pub fn expanded_additive_design_with_all_interactions(
    factors: &[ExpandedFactorSpec<'_>],
    numeric_covariates: &[ExpandedNumericSpec<'_>],
    factor_interactions: &[ExpandedFactorInteractionSpec<'_>],
    factor_numeric_interactions: &[ExpandedFactorNumericInteractionSpec<'_>],
    numeric_interactions: &[ExpandedNumericInteractionSpec<'_>],
) -> Result<ExpandedAdditiveFactorDesign, Error> {
    let n_samples = additive_design_sample_count(factors, numeric_covariates)?;
    if !factors.is_empty() {
        validate_additive_factor_specs(factors)?;
    }
    validate_numeric_covariate_specs(numeric_covariates, n_samples)?;
    let interaction_indices = resolve_interaction_indices(factors, factor_interactions)?;
    let factor_numeric_indices = resolve_factor_numeric_interaction_indices(
        factors,
        numeric_covariates,
        factor_numeric_interactions,
    )?;
    let numeric_interaction_indices =
        resolve_numeric_interaction_indices(numeric_covariates, numeric_interactions)?;
    let factor_levels = factors
        .iter()
        .map(|factor| {
            ordered_levels_with_declared(factor.sample_levels, factor.reference, factor.levels)
        })
        .collect::<Vec<_>>();

    let mut columns = AdditiveColumns::new();
    columns.add_main_effects(factors, numeric_covariates, &factor_levels);
    columns.add_factor_pairs(factors, &factor_levels, &interaction_indices);
    columns.add_factor_numeric(
        factors,
        &factor_levels,
        numeric_covariates,
        &factor_numeric_indices,
    );
    columns.add_numeric_pairs(numeric_covariates, &numeric_interaction_indices);

    let AdditiveMatrices {
        expanded: expanded_design,
        reported: standard_design,
        coefficient_groups,
    } = columns.materialize(n_samples)?;

    let variables = factors
        .iter()
        .map(|f| f.factor.to_string())
        .chain(numeric_covariates.iter().map(|v| v.name.to_string()))
        .collect();
    let origin = DesignOrigin::formula(variables)?;
    Ok(ExpandedAdditiveFactorDesign {
        expanded_design: expanded_design.with_origin(origin.clone()),
        standard_design: standard_design.with_origin(origin),
        coefficient_groups,
        factor_levels,
        numeric_covariates: numeric_covariates
            .iter()
            .map(|covariate| covariate.name.to_string())
            .collect(),
        interactions: factor_interactions
            .iter()
            .map(|interaction| format!("{}:{}", interaction.left_factor, interaction.right_factor))
            .collect(),
        factor_numeric_interactions: factor_numeric_interactions
            .iter()
            .map(|interaction| format!("{}:{}", interaction.factor, interaction.numeric))
            .collect(),
        numeric_interactions: numeric_interactions
            .iter()
            .map(|interaction| {
                format!("{}:{}", interaction.left_numeric, interaction.right_numeric)
            })
            .collect(),
        higher_order_interactions: Vec::new(),
    })
}

#[derive(Clone, Copy)]
struct FactorLevel<'a> {
    samples: &'a [String],
    level: &'a str,
}

impl FactorLevel<'_> {
    fn present(self, sample: usize) -> bool {
        self.samples[sample] == self.level
    }
}

enum ColumnValues<'a> {
    Intercept,
    Factor(FactorLevel<'a>),
    Numeric(&'a [f64]),
    FactorPair(FactorLevel<'a>, FactorLevel<'a>),
    FactorNumeric(FactorLevel<'a>, &'a [f64]),
    NumericPair(&'a [f64], &'a [f64]),
}

impl ColumnValues<'_> {
    fn at(&self, sample: usize) -> f64 {
        match *self {
            Self::Intercept => 1.0,
            Self::Factor(level) => f64::from(level.present(sample)),
            Self::Numeric(values) => values[sample],
            Self::FactorPair(left, right) => {
                f64::from(left.present(sample) && right.present(sample))
            }
            Self::FactorNumeric(level, values) => f64::from(level.present(sample)) * values[sample],
            Self::NumericPair(left, right) => left[sample] * right[sample],
        }
    }
}

struct AdditiveColumn<'a> {
    expanded_name: String,
    reported_name: Option<String>,
    values: ColumnValues<'a>,
}

struct AdditiveColumns<'a> {
    columns: Vec<AdditiveColumn<'a>>,
}

struct AdditiveMatrices {
    expanded: DesignMatrix,
    reported: DesignMatrix,
    coefficient_groups: Vec<Vec<usize>>,
}

impl<'a> AdditiveColumns<'a> {
    fn new() -> Self {
        Self {
            columns: vec![AdditiveColumn {
                expanded_name: "Intercept".into(),
                reported_name: Some("Intercept".into()),
                values: ColumnValues::Intercept,
            }],
        }
    }

    fn add_main_effects(
        &mut self,
        factors: &[ExpandedFactorSpec<'a>],
        numeric: &[ExpandedNumericSpec<'a>],
        levels: &'a [Vec<String>],
    ) {
        for (factor, levels) in factors.iter().zip(levels) {
            for level in levels {
                let expanded_name = expanded_factor_coefficient_name(factor.factor, level);
                let reported_name = (level != factor.reference).then(|| {
                    standard_factor_coefficient_name(factor.factor, level, factor.reference)
                });
                self.columns.push(AdditiveColumn {
                    expanded_name,
                    reported_name,
                    values: ColumnValues::Factor(FactorLevel {
                        samples: factor.sample_levels,
                        level,
                    }),
                });
            }
        }
        for covariate in numeric {
            self.columns.push(AdditiveColumn {
                expanded_name: covariate.name.to_owned(),
                reported_name: Some(covariate.name.to_owned()),
                values: ColumnValues::Numeric(covariate.values),
            });
        }
    }

    fn add_factor_pairs(
        &mut self,
        factors: &[ExpandedFactorSpec<'a>],
        levels: &'a [Vec<String>],
        indices: &[(usize, usize)],
    ) {
        for &(left_index, right_index) in indices {
            let left = &factors[left_index];
            let right = &factors[right_index];
            for left_level in &levels[left_index] {
                for right_level in &levels[right_index] {
                    let expanded_name = interaction_coefficient_name(
                        left.factor,
                        left_level,
                        right.factor,
                        right_level,
                    );
                    let reported_name = (left_level != left.reference
                        && right_level != right.reference)
                        .then(|| {
                            standard_interaction_coefficient_name(
                                left.factor,
                                left_level,
                                left.reference,
                                right.factor,
                                right_level,
                                right.reference,
                            )
                        });
                    self.columns.push(AdditiveColumn {
                        expanded_name,
                        reported_name,
                        values: ColumnValues::FactorPair(
                            FactorLevel {
                                samples: left.sample_levels,
                                level: left_level,
                            },
                            FactorLevel {
                                samples: right.sample_levels,
                                level: right_level,
                            },
                        ),
                    });
                }
            }
        }
    }

    fn add_factor_numeric(
        &mut self,
        factors: &[ExpandedFactorSpec<'a>],
        levels: &'a [Vec<String>],
        numeric: &[ExpandedNumericSpec<'a>],
        indices: &[(usize, usize)],
    ) {
        for &(factor_index, numeric_index) in indices {
            let factor = &factors[factor_index];
            let numeric = &numeric[numeric_index];
            for level in &levels[factor_index] {
                let expanded_name =
                    factor_numeric_interaction_coefficient_name(factor.factor, level, numeric.name);
                let reported_name = (level != factor.reference).then(|| {
                    standard_factor_numeric_interaction_coefficient_name(
                        factor.factor,
                        level,
                        factor.reference,
                        numeric.name,
                    )
                });
                self.columns.push(AdditiveColumn {
                    expanded_name,
                    reported_name,
                    values: ColumnValues::FactorNumeric(
                        FactorLevel {
                            samples: factor.sample_levels,
                            level,
                        },
                        numeric.values,
                    ),
                });
            }
        }
    }

    fn add_numeric_pairs(
        &mut self,
        numeric: &[ExpandedNumericSpec<'a>],
        indices: &[(usize, usize)],
    ) {
        for &(left_index, right_index) in indices {
            let left = &numeric[left_index];
            let right = &numeric[right_index];
            let name = numeric_interaction_coefficient_name(left.name, right.name);
            self.columns.push(AdditiveColumn {
                reported_name: Some(name.clone()),
                expanded_name: name,
                values: ColumnValues::NumericPair(left.values, right.values),
            });
        }
    }

    fn materialize(self, samples: usize) -> Result<AdditiveMatrices, Error> {
        let n_expanded = self.columns.len();
        let mut expanded_names = Vec::with_capacity(n_expanded);
        let mut terms = Vec::with_capacity(n_expanded);
        let mut reported_names = Vec::new();
        let mut reported_indices = Vec::new();
        for (index, column) in self.columns.into_iter().enumerate() {
            expanded_names.push(column.expanded_name);
            terms.push(column.values);
            if let Some(name) = column.reported_name {
                reported_names.push(name);
                reported_indices.push(index);
            }
        }
        validate_unique_coefficient_names(&expanded_names, "expanded additive design")?;
        let mut expanded_values =
            try_alloc_matrix(samples, n_expanded, "expanded additive design")?;
        for sample in 0..samples {
            expanded_values.extend(terms.iter().map(|term| term.at(sample)));
        }
        let expanded = DesignMatrix::from_row_major(
            samples,
            n_expanded,
            expanded_values,
            Some(expanded_names),
        )?;

        validate_unique_coefficient_names(&reported_names, "standard additive design")?;
        let n_reported = reported_indices.len();
        let mut reported_values =
            try_alloc_matrix(samples, n_reported, "standard additive design")?;
        for sample in 0..samples {
            let row = expanded.matrix().row(sample)?;
            reported_values.extend(reported_indices.iter().map(|&index| row[index]));
        }
        let reported = DesignMatrix::from_row_major(
            samples,
            n_reported,
            reported_values,
            Some(reported_names),
        )?;
        let coefficient_groups = reported_indices
            .into_iter()
            .map(|index| vec![index])
            .collect();
        Ok(AdditiveMatrices {
            expanded,
            reported,
            coefficient_groups,
        })
    }
}
