//! Compare warnings by kind.
//!
//! The R reference fixtures keep the warning text R printed; they are recorded
//! outputs. Rust reports its own typed warnings with its own wording, so the
//! tests map each recorded message to the kind of condition it reports and
//! compare sequences of kinds. A recorded message without a mapping fails.

use rsdeseq2::shrinkage::ShrinkageWarning;

/// Recorded message prefix and the warning kind it reports.
const RECORDED: [(&str, &str); 9] = [
    (
        "Failed to converge within iterations limit",
        "mixture_solver_iteration_limit",
    ),
    (
        "Optimization failed to converge",
        "mixture_weights_not_converged",
    ),
    (
        "Use of halfuniform without nullbiased prior",
        "half_uniform_without_null_penalty",
    ),
    ("Can't constrain grange", "grid_range_ignored"),
    (
        "number of items to replace is not a multiple",
        "qvalues_recycled_unevenly",
    ),
    ("NaNs produced", "likelihood_not_a_number"),
    (
        "longer argument not a multiple of length of shorter",
        "likelihood_lengths_recycled",
    ),
    ("the line search routine failed", "posterior_not_converged"),
    ("Input df is ignored", "degrees_of_freedom_ignored"),
];

/// The kind of a recorded R warning message.
pub fn recorded_kind(message: &str) -> &'static str {
    RECORDED
        .iter()
        .find(|(prefix, _)| message.starts_with(prefix))
        .map(|(_, kind)| *kind)
        .unwrap_or_else(|| panic!("no warning kind for recorded message {message:?}"))
}

/// Kinds of recorded messages, in order.
pub fn recorded_kinds<'a>(messages: impl IntoIterator<Item = &'a str>) -> Vec<&'static str> {
    messages.into_iter().map(recorded_kind).collect()
}

/// Kinds of recorded messages held in a JSON array of strings.
pub fn recorded_json_kinds(messages: &serde_json::Value) -> Vec<&'static str> {
    recorded_kinds(
        messages
            .as_array()
            .expect("recorded warnings array")
            .iter()
            .map(|m| m.as_str().expect("recorded warning text")),
    )
}

/// Kinds of Rust warnings, in order.
pub fn kinds(warnings: &[ShrinkageWarning]) -> Vec<&'static str> {
    warnings.iter().map(ShrinkageWarning::kind).collect()
}
