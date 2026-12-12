# One simulated dataset with policy means, contrasts, and centered Wald intervals.
# Usage from any directory: Rscript --vanilla path/to/example_simulation.R [T] [seed]
# T = 1 or 2; both examples use N = 500, eta = 0.5, and h = 1.

parse_example_args <- function(args) {
  if (length(args) > 2L || (length(args) >= 1L && !args[1L] %in% c("1", "2"))) {
    stop("Usage: example_simulation.R [1|2] [integer seed]", call. = FALSE)
  }
  T <- if (length(args)) as.integer(args[1L]) else 1L
  seed <- if (T == 1L) 8040001L else 9100001L
  if (length(args) == 2L) {
    if (!grepl("^[0-9]+$", args[2L])) stop("Invalid seed.", call. = FALSE)
    value <- as.numeric(args[2L])
    if (!is.finite(value) || value > .Machine$integer.max) {
      stop("Invalid seed.", call. = FALSE)
    }
    seed <- as.integer(value)
  }
  list(T = T, seed = seed)
}

run_simulation_example <- function(root, T = 1L, seed = if (T == 1L) 8040001L else 9100001L) {
  modules <- c("R/config.R", "simulation/network_design.R",
               "simulation/data_generation.R", "R/exposure_mechanism.R",
               "R/outcome_regression.R", "R/estimators.R",
               "R/estimating_equations.R", "R/network_covariance.R")
  model <- new.env(parent = baseenv())
  for (file in modules) {
    source(file.path(root, file), local = model, keep.source = FALSE)
  }
  config <- model$simulation_config(T = T)
  design <- model$build_network_design(config)
  sim <- model$generate_simulation_data(config, design, seed = seed, h = 1)
  dependency <- model$build_dependency_graph(design, config)
  row <- config$main_scenarios
  results <- list()
  format_report <- function(report, type, labels, method, specification, rep_name) {
    data.frame(T = config$T, N = row$N, n_focal = row$n, eta = row$eta,
               h = 1L, seed = as.integer(seed), representation = rep_name,
               method = method, specification = specification, type = type,
               id = seq_along(labels), label = labels,
               estimate = as.numeric(report$estimate), se = as.numeric(report$se),
               lower = as.numeric(report$ci[, 1L]), upper = as.numeric(report$ci[, 2L]),
               inference_valid = as.logical(report$inference_valid),
               stringsAsFactors = FALSE)
  }
  for (rep_name in c("updated", "frozen")) {
    representation <- sim$representations[[rep_name]]
    em <- model$fit_exposure_branches(representation, config)
    or <- model$fit_outcome_branches(representation, config)
    # Match the method and representation combinations used in the study.
    methods <- if (rep_name == "updated") c("A", "G", "P") else "A"
    for (method in methods) {
      specs <- if (method == "A") config$working_models$S_mapping$S_id else c("full", "reduced")
      use_em <- if (method == "G") NULL else em
      use_or <- if (method == "P") NULL else or
      for (specification in specs) {
        eq <- model$build_estimating_system(method, specification, representation,
                                            config, use_em, use_or)
        inference <- model$compute_network_inference(eq, representation, design,
                                                     config, use_em, use_or, dependency)
        results[[length(results) + 1L]] <- rbind(
          format_report(inference$reported_targets, "target", config$targets$path_display,
                        method, specification, rep_name),
          format_report(inference$reported_contrasts, "contrast", rownames(config$contrast_matrix),
                        method, specification, rep_name))
      }
    }
  }
  out <- do.call(rbind, results)
  rownames(out) <- NULL
  out
}

if (sys.nframe() == 0L) {
  args <- parse_example_args(commandArgs(trailingOnly = TRUE))
  script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(script) != 1L) stop("Run this file with Rscript.", call. = FALSE)
  root <- dirname(dirname(normalizePath(sub("^--file=", "", script), winslash = "/", mustWork = TRUE)))
  result <- run_simulation_example(root, args$T, args$seed)
  utils::write.table(result, file = "", sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
