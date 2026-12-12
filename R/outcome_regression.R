# Recursive outcome regression for the longitudinal simulation examples.
# Fits focal-weighted regressions and averages fitted means over target
# exposure distributions at successive treatment occasions.

two_occasion_terminal_or_matrix <- function(data, or_spec, working_models,
                                             candidate_a1 = NULL,
                                             candidate_u1 = NULL) {
  or_spec <- match.arg(or_spec, c("full", "reduced"))
  candidate <- data
  if (!is.null(candidate_a1)) candidate$A1 <- rep_len(candidate_a1, nrow(candidate))
  if (!is.null(candidate_u1)) candidate$U1 <- rep_len(candidate_u1, nrow(candidate))
  select_model_matrix(two_occasion_features(candidate),
                        working_models$terminal_or[[or_spec]])
}

two_occasion_early_or_matrix <- function(data, or_spec, working_models) {
  or_spec <- match.arg(or_spec, c("full", "reduced"))
  select_model_matrix(two_occasion_features(data),
                        working_models$early_or[[or_spec]])
}

two_occasion_candidate_terminal_matrices <- function(data, or_spec, states,
                                                      working_models) {
  out <- lapply(seq_len(nrow(states)), function(s) {
    two_occasion_terminal_or_matrix(
      data, or_spec, working_models,
      candidate_a1 = states$a[[s]], candidate_u1 = states$u[[s]]
    )
  })
  names(out) <- paste0("state_id_", states$state_id)
  out
}

fit_weighted_or <- function(response, design_matrix, data,
                                    component, representation, or_spec,
                                    fit_call_id, target_id = NA_integer_) {
  focal <- data$is_focal
  w <- data$omega[focal]
  xw <- sqrt(w) * design_matrix[focal,, drop = FALSE]
  yw <- sqrt(w) * response[focal]
  qr_fit <- qr(xw)
  rank <- as.integer(qr_fit$rank)
  if (rank != ncol(design_matrix)) stop("Rank-deficient OR matrix for ", fit_call_id,
                                        call. = FALSE)
  beta <- as.numeric(qr.coef(qr_fit, yw))
  names(beta) <- colnames(design_matrix)
  fitted <- as.numeric(design_matrix %*% beta)
  residual <- response - fitted
  normalized_score <- as.numeric(colSums(data$omega * design_matrix * residual) /
                                   nrow(data))
  names(normalized_score) <- colnames(design_matrix)
  valid <- all(is.finite(beta)) && all(is.finite(fitted)) &&
    max(abs(normalized_score)) <= 1e-7
  list(
    component = component, representation = representation, or_spec = or_spec,
    target_id = if (is.na(target_id)) NA_integer_ else as.integer(target_id),
    beta_hat = beta, parameter_names = colnames(design_matrix),
    matrix_rank = rank, normalized_score = normalized_score,
    max_abs_normalized_score = max(abs(normalized_score)),
    fitted_values = fitted, residual = residual,
    fit_population = "focal_only_via_omega",
    fit_call_id = fit_call_id,
    fit_status = if (valid) "success" else "failure",
    failure_reason = if (valid) NA_character_ else "OR score diagnostic failed"
  )
}

fit_two_occasion_terminal_or <- function(data, representation, or_spec,
                                    working_models, fit_call_id) {
  x <- two_occasion_terminal_or_matrix(data, or_spec, working_models)
  fit <- fit_weighted_or(
    data$Y, x, data, "terminal_or", representation, or_spec, fit_call_id
  )
  fit$beta1_hat <- fit$beta_hat
  fit$fitted_terminal_mean <- fit$fitted_values
  fit
}

two_occasion_fitted_R1 <- function(data, terminal_fit, target, states,
                                      working_models) {
  candidate_matrices <- two_occasion_candidate_terminal_matrices(
    data, terminal_fit$or_spec, states, working_models
  )
  candidate_means <- vapply(candidate_matrices, function(x)
    as.numeric(x %*% terminal_fit$beta1_hat), numeric(nrow(data)))
  q1 <- two_occasion_target_probability(target$a1, target$alpha, states)
  R1_hat <- as.numeric(candidate_means %*% q1)
  list(R1_hat = R1_hat, q1 = q1, candidate_means = candidate_means,
       candidate_parameter_names = lapply(candidate_matrices, colnames),
       source = "fitted_terminal_beta1")
}

fit_two_occasion_early_or <- function(data, representation, or_spec, target,
                                 fitted_R1, working_models, fit_call_id) {
  x <- two_occasion_early_or_matrix(data, or_spec, working_models)
  fit <- fit_weighted_or(
    fitted_R1$R1_hat, x, data, "early_or", representation, or_spec,
    fit_call_id, target$target_id
  )
  fit$beta0_hat <- fit$beta_hat
  fit$R1_hat <- fitted_R1$R1_hat
  fit$q1 <- fitted_R1$q1
  fit$fitted_m0_observed <- fit$fitted_values
  fit$R1_source <- fitted_R1$source
  fit
}

two_occasion_candidate_early_matrices <- function(data, or_spec, states,
                                                    working_models) {
  out <- lapply(seq_len(nrow(states)), function(s) {
    candidate <- data
    candidate$A0 <- rep(states$a[[s]], nrow(data))
    candidate$U0 <- rep(states$u[[s]], nrow(data))
    two_occasion_early_or_matrix(candidate, or_spec, working_models)
  })
  names(out) <- paste0("state_id_", states$state_id)
  out
}

two_occasion_recursion <- function(data, beta1, beta0, target, states,
                                      or_spec, working_models) {
  x1_obs <- two_occasion_terminal_or_matrix(data, or_spec, working_models)
  m1_obs <- as.numeric(x1_obs %*% beta1)
  x1_candidates <- two_occasion_candidate_terminal_matrices(
    data, or_spec, states, working_models
  )
  m1_candidates <- vapply(x1_candidates, function(x)
    as.numeric(x %*% beta1), numeric(nrow(data)))
  q1 <- two_occasion_target_probability(target$a1, target$alpha, states)
  R1 <- as.numeric(m1_candidates %*% q1)

  x0_obs <- two_occasion_early_or_matrix(data, or_spec, working_models)
  m0_obs <- as.numeric(x0_obs %*% beta0)
  x0_candidates <- two_occasion_candidate_early_matrices(
    data, or_spec, states, working_models
  )
  m0_candidates <- vapply(x0_candidates, function(x)
    as.numeric(x %*% beta0), numeric(nrow(data)))
  q0 <- two_occasion_target_probability(target$a0, target$alpha, states)
  R0 <- as.numeric(m0_candidates %*% q0)
  list(x1_observed = x1_obs, m1_observed = m1_obs,
       x1_candidates = x1_candidates, m1_candidates = m1_candidates,
       q1 = q1, R1 = R1, x0_observed = x0_obs, m0_observed = m0_obs,
       x0_candidates = x0_candidates, m0_candidates = m0_candidates,
       q0 = q0, R0 = R0)
}

three_occasion_or_matrix <- function(data, stage, spec, models, a = NULL, u = NULL) {
  d <- data
  if (!is.null(a)) d[[paste0("A", stage)]] <- rep_len(a, nrow(d))
  if (!is.null(u)) d[[paste0("U", stage)]] <- rep_len(u, nrow(d))
  columns <- switch(as.character(stage), `2` = models$terminal_or[[spec]],
                    `1` = models$middle_or[[spec]], `0` = models$early_or[[spec]])
  select_three_occasion_matrix(d, columns)
}

three_occasion_candidate_matrices <- function(data, stage, spec, states, models) {
  out <- lapply(seq_len(nrow(states)), function(s)
    three_occasion_or_matrix(data, stage, spec, models, states$a[[s]], states$u[[s]]))
  names(out) <- paste0("state_id_", states$state_id); out
}

fit_three_occasion_or <- function(response, x, data, component, representation, spec,
                           fit_call_id, target_id = NA_integer_) {
  fit_weighted_or(response, x, data, component, representation, spec,
                          fit_call_id, target_id)
}

three_occasion_recursion <- function(data, parsed, target, states, spec, models) {
  x2obs <- three_occasion_or_matrix(data, 2L, spec, models)
  x2can <- three_occasion_candidate_matrices(data, 2L, spec, states, models)
  m2can <- vapply(x2can, function(x) as.numeric(x %*% parsed$beta2), numeric(nrow(data)))
  q2 <- three_occasion_target_probability(target$a2, target$alpha, states); R2 <- as.numeric(m2can %*% q2)
  id <- as.character(target$target_id); b1 <- parsed$beta1[[id]]; b0 <- parsed$beta0[[id]]
  x1obs <- three_occasion_or_matrix(data, 1L, spec, models)
  x1can <- three_occasion_candidate_matrices(data, 1L, spec, states, models)
  m1can <- vapply(x1can, function(x) as.numeric(x %*% b1), numeric(nrow(data)))
  q1 <- three_occasion_target_probability(target$a1, target$alpha, states); R1 <- as.numeric(m1can %*% q1)
  x0obs <- three_occasion_or_matrix(data, 0L, spec, models)
  x0can <- three_occasion_candidate_matrices(data, 0L, spec, states, models)
  m0can <- vapply(x0can, function(x) as.numeric(x %*% b0), numeric(nrow(data)))
  q0 <- three_occasion_target_probability(target$a0, target$alpha, states); R0 <- as.numeric(m0can %*% q0)
  list(x2_observed = x2obs, x2_candidates = x2can, m2_observed = as.numeric(x2obs %*% parsed$beta2),
    q2 = q2, R2 = R2, x1_observed = x1obs, x1_candidates = x1can,
    m1_observed = as.numeric(x1obs %*% b1), q1 = q1, R1 = R1,
    x0_observed = x0obs, x0_candidates = x0can,
    m0_observed = as.numeric(x0obs %*% b0), q0 = q0, R0 = R0)
}

two_occasion_bar_matrix <- function(candidate_matrices, q) {
  out <- candidate_matrices[[1L]] * q[[1L]]
  if (length(candidate_matrices) > 1L)
    for (s in 2:length(candidate_matrices)) out <- out +
      candidate_matrices[[s]] * q[[s]]
  out
}

three_occasion_bar_matrix <- function(x, q) {
  out <- x[[1L]] * q[[1L]]
  for (i in 2:length(x)) out <- out + x[[i]] * q[[i]]
  out
}

# Fit both outcome working models for one network representation.
fit_outcome_branches <- function(representation, config,
                                 scenario_metadata = list(scenario_id = "example", case_id = 1L)) {
  T <- config$T
  if (length(T) != 1L || !T %in% c(1L, 2L)) {
    stop("T must be 1 or 2.", call. = FALSE)
  }
  rep_name <- representation$representation
  if (length(rep_name) != 1L || !rep_name %in% c("updated", "frozen") ||
      !identical(names(representation$neighbors), as.character(0:T))) {
    stop("Network representation does not match the configuration.", call. = FALSE)
  }
  targets <- config$targets
  states <- config$local_states
  working_models <- config$working_models
  data <- representation$data
  if (!identical(targets$target_id, 1:4)) {
    stop("Expected the four configured targets in order.", call. = FALSE)
  }
  if (T == 1L) {
    prefix <- paste(scenario_metadata$scenario_id,
                    paste0("case", sprintf("%02d", scenario_metadata$case_id)),
                    rep_name, sep = ":")
    targets <- targets[, c("target_id", "a0", "a1", "alpha"), drop = FALSE]
    or_branches <- list()
    for (spec in c("full", "reduced")) {
      terminal <- fit_two_occasion_terminal_or(
        data, rep_name, spec, working_models,
        paste(prefix, "OR", spec, "terminal", sep = ":")
      )
      early <- list()
      fitted_R1 <- list()
      for (target_index in seq_len(nrow(targets))) {
        target <- targets[target_index,, drop = FALSE]
        target_id <- as.character(target$target_id[[1L]])
        fitted_R1[[target_id]] <- two_occasion_fitted_R1(
          data, terminal, target, states, working_models
        )
        early[[target_id]] <- fit_two_occasion_early_or(
          data, rep_name, spec, target, fitted_R1[[target_id]], working_models,
          paste(prefix, "OR", spec, paste0("target", target_id), "early", sep = ":")
        )
      }
      or_branches[[spec]] <- list(
        branch_id = paste(prefix, "OR", spec, sep = ":"),
        terminal = terminal, fitted_R1 = fitted_R1, early = early
      )
    }
    or_branches
  } else {
    d <- data
    models <- working_models
    prefix <- paste(scenario_metadata$scenario_id, scenario_metadata$case_id,
                    rep_name, sep = ":")
    or <- list()
    for (spec in c("full", "reduced")) {
      x2 <- three_occasion_or_matrix(d, 2L, spec, models)
      beta2 <- fit_three_occasion_or(d$Y, x2, d, "terminal_or", rep_name, spec,
                              paste(prefix, "OR", spec, "beta2", sep = ":"))
      beta1 <- beta0 <- R2 <- R1 <- list()
      x2cand <- three_occasion_candidate_matrices(d, 2L, spec, states, models)
      m2cand <- vapply(x2cand, function(x) as.numeric(x %*% beta2$beta_hat),
                       numeric(nrow(d)))
      for (target_id in 1:4) {
        target <- targets[target_id, , drop = FALSE]; id <- as.character(target_id)
        q2 <- three_occasion_target_probability(target$a2, target$alpha, states)
        R2[[id]] <- as.numeric(m2cand %*% q2)
        x1 <- three_occasion_or_matrix(d, 1L, spec, models)
        beta1[[id]] <- fit_three_occasion_or(R2[[id]], x1, d, "middle_or", rep_name,
          spec, paste(prefix, "OR", spec, paste0("target", id), "beta1", sep = ":"), target_id)
        x1cand <- three_occasion_candidate_matrices(d, 1L, spec, states, models)
        m1cand <- vapply(x1cand, function(x) as.numeric(x %*% beta1[[id]]$beta_hat),
                         numeric(nrow(d)))
        q1 <- three_occasion_target_probability(target$a1, target$alpha, states)
        R1[[id]] <- as.numeric(m1cand %*% q1)
        x0 <- three_occasion_or_matrix(d, 0L, spec, models)
        beta0[[id]] <- fit_three_occasion_or(R1[[id]], x0, d, "early_or", rep_name,
          spec, paste(prefix, "OR", spec, paste0("target", id), "beta0", sep = ":"), target_id)
      }
      or[[spec]] <- list(beta2 = beta2, beta1 = beta1, beta0 = beta0,
                         R2 = R2, R1 = R1, m2_candidates = m2cand)
    }
    or
  }
}
