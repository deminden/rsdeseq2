# Recorded warnings of the reference packages, mapped to the kinds rsdeseq2
# reports. rsdeseq2 raises its own wording with the class rsdeseq2_<kind>, so
# tests compare kinds. A recorded message without a mapping is an error.
.recorded_warning_kinds <- c(
  "Failed to converge within iterations limit" = "mixture_solver_iteration_limit",
  "Optimization failed to converge" = "mixture_weights_not_converged",
  "Use of halfuniform without nullbiased prior" = "half_uniform_without_null_penalty",
  "Can't constrain grange" = "grid_range_ignored",
  "number of items to replace is not a multiple" = "qvalues_recycled_unevenly",
  "NaNs produced" = "likelihood_not_a_number",
  "longer argument not a multiple of length of shorter" = "likelihood_lengths_recycled",
  "the line search routine failed" = "posterior_not_converged",
  "Input df is ignored" = "degrees_of_freedom_ignored"
)
recorded_warning_kind <- function(messages) {
  vapply(messages, function(message) {
    hit <- names(.recorded_warning_kinds)[startsWith(message, names(.recorded_warning_kinds))]
    if (length(hit) != 1L) stop("no warning kind for recorded message: ", message, call. = FALSE)
    .recorded_warning_kinds[[hit]]
  }, "", USE.NAMES = FALSE)
}
rsdeseq2_warning_kind <- function(condition) {
  stopifnot(inherits(condition, "rsdeseq2_shrinkage_warning"))
  sub("^rsdeseq2_", "", class(condition)[[1L]])
}
