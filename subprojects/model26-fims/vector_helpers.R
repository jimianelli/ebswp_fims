# FIMS R module vector setters, adapted from fims-rust/export_reference.R.
set_real <- function(vector, values) {
  vector$resize(length(values))
  for (i in seq_along(values)) vector$set(i - 1L, values[i])
}

set_variables <- function(vector, values, estimate = FALSE) {
  vector$resize(length(values))
  for (i in seq_along(values)) {
    vector[i]$value <- values[i]
    vector[i]$estimation_type$set(if (estimate) "fixed_effects" else "constant")
  }
}
