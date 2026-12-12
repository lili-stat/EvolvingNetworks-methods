# Exposure mechanisms for the longitudinal simulation examples.
# Fits the local-state composite likelihood and evaluates policy weights.
# The two-peer exposure model is used at every treatment occasion.

# Working-model matrices for two treatment occasions.

two_occasion_features <- function(data) {
  data.frame(
    `(Intercept)` = rep(1, nrow(data)),
    c = data$c,
    X = data$X,
    Q = data$Q,
    A0 = data$A0,
    U0 = data$U0,
    L1 = data$L1,
    A1 = data$A1,
    U1 = data$U1,
    A1_U1 = data$A1 * data$U1,
    c_A1 = data$c * data$A1,
    c_U1 = data$c * data$U1,
    X_A0 = data$X * data$A0,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

select_model_matrix <- function(library, columns) {
  if (!all(columns %in% names(library)))
    stop("Unknown working-model columns: ",
         paste(setdiff(columns, names(library)), collapse = ", "), call. = FALSE)
  out <- as.matrix(library[, columns, drop = FALSE])
  storage.mode(out) <- "double"
  colnames(out) <- columns
  out
}

two_occasion_em_matrix <- function(data, time, em_spec, working_models) {
  time <- as.integer(time)
  em_spec <- match.arg(em_spec, c("full", "reduced"))
  if (!time %in% 0:1) stop("time must be 0 or 1", call. = FALSE)
  columns <- working_models$exposure_mechanism[[as.character(time)]][[em_spec]]
  select_model_matrix(two_occasion_features(data), columns)
}

# Working-model matrices for three treatment occasions.

three_occasion_features <- function(data) data.frame(
  `(Intercept)` = rep(1, nrow(data)), c = data$c, X = data$X, Q = data$Q,
  A0 = data$A0, U0 = data$U0, L1 = data$L1,
  A1 = data$A1, U1 = data$U1, L2 = data$L2,
  A2 = data$A2, U2 = data$U2,
  A2_U2 = data$A2 * data$U2, c_A2 = data$c * data$A2,
  c_U2 = data$c * data$U2, X_A0 = data$X * data$A0,
  X_A1 = data$X * data$A1, check.names = FALSE)

select_three_occasion_matrix <- function(data, columns) {
  lib <- three_occasion_features(data)
  if (!all(columns %in% names(lib))) stop("Unknown T2 feature")
  x <- as.matrix(lib[, columns, drop = FALSE]); storage.mode(x) <- "double"; x
}

three_occasion_em_matrix <- function(data, time, spec, models) {
  select_three_occasion_matrix(data, models$exposure_mechanism[[as.character(time)]][[spec]])
}

# Target and observed exposure probabilities for two treatment occasions.

two_occasion_target_probability <- function(a_target, alpha, states) {
  a_target <- as.integer(a_target)
  if (length(a_target) != 1L || !a_target %in% 0:1 ||
      length(alpha) != 1L || !is.finite(alpha) || alpha < 0 || alpha > 1)
    stop("Invalid target treatment or alpha", call. = FALSE)
  q <- as.numeric((states$a == a_target) * choose(2L, states$k) *
                    alpha^states$k * (1 - alpha)^(2L - states$k))
  names(q) <- paste0("state_id_", states$state_id)
  q
}

two_occasion_local_probability <- function(individual_probability, neighbor_index, states) {
  p <- as.numeric(individual_probability)
  N <- length(p)
  if (!identical(dim(neighbor_index), c(N, 2L)))
    stop("neighbor_index must be N x 2", call. = FALSE)
  p1 <- p[neighbor_index[, 1L]]
  p2 <- p[neighbor_index[, 2L]]
  b <- cbind((1 - p1) * (1 - p2),
             p1 * (1 - p2) + (1 - p1) * p2,
             p1 * p2)
  out <- matrix(NA_real_, nrow = N, ncol = nrow(states),
                dimnames = list(as.character(seq_len(N)),
                                paste0("state_id_", states$state_id)))
  for (s in seq_len(nrow(states))) {
    a <- states$a[[s]]
    k <- states$k[[s]]
    out[, s] <- p^a * (1 - p)^(1L - a) * b[, k + 1L]
  }
  out
}

two_occasion_observed_probability <- function(values, state_id) {
  as.numeric(values[cbind(seq_len(nrow(values)), as.integer(state_id))])
}

# Target and observed exposure probabilities for three treatment occasions.

local_exposure_states <- function() data.frame(state_id = 1:6,
  a = as.integer(c(0, 0, 0, 1, 1, 1)),
  k = as.integer(c(0, 1, 2, 0, 1, 2)),
  u = c(0, 0.5, 1, 0, 0.5, 1))

three_occasion_target_probability <- function(a_target, alpha, states = local_exposure_states()) {
  q <- as.numeric(states$a == as.integer(a_target)) * choose(2, states$k) *
    alpha^states$k * (1 - alpha)^(2 - states$k)
  names(q) <- paste0("state_id_", states$state_id)
  q
}

three_occasion_local_probability <- function(p, neighbors, states = local_exposure_states()) {
  p1 <- p[neighbors[, 1L]]; p2 <- p[neighbors[, 2L]]
  b <- cbind((1 - p1) * (1 - p2),
             p1 * (1 - p2) + (1 - p1) * p2, p1 * p2)
  out <- vapply(seq_len(nrow(states)), function(s)
    p^states$a[[s]] * (1 - p)^(1 - states$a[[s]]) * b[, states$k[[s]] + 1L],
    numeric(length(p)))
  colnames(out) <- paste0("state_id_", states$state_id)
  out
}

three_occasion_observed_probability <- function(pi, state_id) {
  as.numeric(pi[cbind(seq_len(nrow(pi)), as.integer(state_id))])
}

# Composite likelihood, analytic scores, and two-occasion fitting.

individual_treatment_probability <- function(design_matrix, gamma) {
  if (ncol(design_matrix) != length(gamma)) stop("gamma dimension mismatch",
                                                 call. = FALSE)
  as.numeric(stats::plogis(drop(design_matrix %*% gamma)))
}

observed_local_probability <- function(p, treatment, peer_count,
                                              neighbors) {
  N <- length(p)
  if (!identical(dim(neighbors), c(N, 2L))) stop("neighbors must be N x 2",
                                                call. = FALSE)
  if (any(!peer_count %in% 0:2)) stop("peer_count must be 0, 1, or 2",
                                      call. = FALSE)
  p1 <- p[neighbors[, 1L]]
  p2 <- p[neighbors[, 2L]]
  b <- cbind((1 - p1) * (1 - p2),
             p1 * (1 - p2) + (1 - p1) * p2,
             p1 * p2)
  peer_probability <- b[cbind(seq_len(N), as.integer(peer_count) + 1L)]
  as.numeric(p^treatment * (1 - p)^(1L - treatment) * peer_probability)
}

unit_composite_score <- function(gamma, design_matrix, treatment,
                                                 peer_count, neighbors) {
  p <- individual_treatment_probability(design_matrix, gamma)
  p1 <- p[neighbors[, 1L]]
  p2 <- p[neighbors[, 2L]]
  x1 <- design_matrix[neighbors[, 1L],, drop = FALSE]
  x2 <- design_matrix[neighbors[, 2L],, drop = FALSE]
  score <- (treatment - p) * design_matrix
  k0 <- peer_count == 0L
  k1 <- peer_count == 1L
  k2 <- peer_count == 2L
  if (any(k0)) score[k0, ] <- score[k0, , drop = FALSE] -
    p1[k0] * x1[k0, , drop = FALSE] - p2[k0] * x2[k0, , drop = FALSE]
  if (any(k2)) score[k2, ] <- score[k2, , drop = FALSE] +
    (1 - p1[k2]) * x1[k2, , drop = FALSE] +
    (1 - p2[k2]) * x2[k2, , drop = FALSE]
  if (any(k1)) {
    b1 <- p1[k1] * (1 - p2[k1]) + (1 - p1[k1]) * p2[k1]
    db1 <- p1[k1] * (1 - p1[k1]) * (1 - 2 * p2[k1]) *
      x1[k1, , drop = FALSE] +
      p2[k1] * (1 - p2[k1]) * (1 - 2 * p1[k1]) *
      x2[k1, , drop = FALSE]
    score[k1, ] <- score[k1, , drop = FALSE] + db1 / b1
  }
  colnames(score) <- colnames(design_matrix)
  score
}

composite_objective <- function(gamma, design_matrix, treatment,
                                        peer_count, neighbors, omega) {
  p <- individual_treatment_probability(design_matrix, gamma)
  pi_observed <- observed_local_probability(
    p, treatment, peer_count, neighbors
  )
  focal <- omega > 0
  if (any(!is.finite(pi_observed[focal])) || any(pi_observed[focal] <= 0)) return(Inf)
  -sum(omega[focal] * log(pi_observed[focal]))
}

composite_gradient <- function(gamma, design_matrix, treatment,
                                       peer_count, neighbors, omega) {
  unit_score <- unit_composite_score(
    gamma, design_matrix, treatment, peer_count, neighbors
  )
  -as.numeric(colSums(omega * unit_score))
}

fit_two_occasion_em <- function(data, neighbors, time, representation, em_spec,
                           working_models, control, fit_call_id) {
  x <- two_occasion_em_matrix(data, time, em_spec, working_models)
  treatment <- if (time == 0L) data$A0 else data$A1
  peer_count <- if (time == 0L) data$K0 else data$K1
  focal <- data$is_focal
  initial <- suppressWarnings(stats::glm.fit(
    x = x[focal,, drop = FALSE], y = treatment[focal], family = stats::binomial()
  ))
  initial_value <- as.numeric(initial$coefficients)
  initial_ok <- isTRUE(initial$converged) && length(initial_value) == ncol(x) &&
    all(is.finite(initial_value))
  if (!initial_ok) stop("Deterministic focal glm.fit initialization failed for ",
                        fit_call_id, call. = FALSE)
  names(initial_value) <- colnames(x)
  fit <- stats::optim(
    par = initial_value,
    fn = composite_objective,
    gr = composite_gradient,
    design_matrix = x, treatment = treatment, peer_count = peer_count,
    neighbors = neighbors, omega = data$omega,
    method = control$optim_method,
    control = list(maxit = control$optim_maxit, reltol = control$optim_reltol)
  )
  gamma_hat <- as.numeric(fit$par)
  names(gamma_hat) <- colnames(x)
  fitted_p <- individual_treatment_probability(x, gamma_hat)
  observed_pi <- observed_local_probability(
    fitted_p, treatment, peer_count, neighbors
  )
  unit_score <- unit_composite_score(
    gamma_hat, x, treatment, peer_count, neighbors
  )
  normalized_score <- as.numeric(colSums(data$omega * unit_score) / nrow(data))
  names(normalized_score) <- colnames(x)
  max_score <- max(abs(normalized_score))
  valid <- fit$convergence == 0L && all(is.finite(gamma_hat)) &&
    is.finite(fit$value) && all(is.finite(fitted_p)) &&
    all(fitted_p > 0 & fitted_p < 1) &&
    all(is.finite(observed_pi[focal]) & observed_pi[focal] > 0) &&
    max_score <= control$normalized_score_tolerance
  list(
    component = "exposure_mechanism", time = as.integer(time),
    representation = representation, em_spec = em_spec,
    gamma_hat = gamma_hat, parameter_names = colnames(x),
    initial_value = initial_value,
    initial_fit_status = if (initial_ok) "success" else "failure",
    optim_convergence = as.integer(fit$convergence),
    objective_value = as.numeric(fit$value),
    normalized_score = normalized_score,
    max_abs_normalized_score = max_score,
    fitted_p = fitted_p, observed_fitted_pi = observed_pi,
    min_fitted_p = min(fitted_p), max_fitted_p = max(fitted_p),
    min_observed_fitted_pi = min(observed_pi[focal]),
    max_observed_fitted_pi = max(observed_pi[focal]),
    unit_score = unit_score,
    fit_population = "focal_only_via_omega",
    final_estimation_method = "local_state_composite_BFGS",
    probability_truncation = FALSE, weight_truncation = FALSE,
    fit_call_id = fit_call_id,
    fit_status = if (valid) "success" else "failure",
    failure_reason = if (valid) NA_character_ else
      "EM convergence, score, or probability diagnostic failed"
  )
}

# Three-occasion fitting.

fit_three_occasion_em <- function(data, neighbors, time, representation, spec, models,
                           control, fit_call_id) {
  x <- three_occasion_em_matrix(data, time, spec, models)
  A <- data[[paste0("A", time)]]; K <- data[[paste0("K", time)]]
  focal <- data$is_focal
  initial <- suppressWarnings(stats::glm.fit(x[focal, , drop = FALSE], A[focal],
                                      family = stats::binomial()))
  initial_value <- as.numeric(initial$coefficients)
  if (!isTRUE(initial$converged) || length(initial_value) != ncol(x) ||
      any(!is.finite(initial_value))) stop("T2 EM initialization failure: ", fit_call_id)
  names(initial_value) <- colnames(x)
  fit <- stats::optim(initial_value, composite_objective, composite_gradient,
    design_matrix = x, treatment = A, peer_count = K, neighbors = neighbors,
    omega = data$omega, method = control$optim_method,
    control = list(maxit = control$optim_maxit, reltol = control$optim_reltol))
  gamma <- as.numeric(fit$par); names(gamma) <- colnames(x)
  p <- individual_treatment_probability(x, gamma)
  piobs <- observed_local_probability(p, A, K, neighbors)
  unit <- unit_composite_score(gamma, x, A, K, neighbors)
  score <- colSums(data$omega * unit) / nrow(data)
  valid <- fit$convergence == 0L && all(is.finite(gamma)) && all(p > 0 & p < 1) &&
    all(is.finite(piobs[focal]) & piobs[focal] > 0) &&
    max(abs(score)) <= control$normalized_score_tolerance
  list(gamma_hat = gamma, design_matrix = x, fitted_p = p,
    observed_fitted_pi = piobs, unit_score = unit,
    optim_convergence = fit$convergence, objective_value = fit$value,
    max_abs_normalized_score = max(abs(score)), min_fitted_p = min(p),
    max_fitted_p = max(p), min_observed_fitted_pi = min(piobs[focal]),
    fit_status = if (valid) "success" else "failure", fit_call_id = fit_call_id,
    probability_truncation = FALSE, weight_truncation = FALSE)
}

# Cumulative policy weights for two treatment occasions.

two_occasion_probability_bundle <- function(data, neighbors, gamma0, gamma1,
                                        target, states, em_spec,
                                        working_models) {
  x0 <- two_occasion_em_matrix(data, 0L, em_spec, working_models)
  x1 <- two_occasion_em_matrix(data, 1L, em_spec, working_models)
  p0 <- individual_treatment_probability(x0, gamma0)
  p1 <- individual_treatment_probability(x1, gamma1)
  pi0 <- two_occasion_local_probability(p0, neighbors[["0"]], states)
  pi1 <- two_occasion_local_probability(p1, neighbors[["1"]], states)
  pi0_obs <- two_occasion_observed_probability(pi0, data$state0_id)
  pi1_obs <- two_occasion_observed_probability(pi1, data$state1_id)
  q0 <- two_occasion_target_probability(target$a0, target$alpha, states)
  q1 <- two_occasion_target_probability(target$a1, target$alpha, states)
  q0_obs <- as.numeric(q0[data$state0_id])
  q1_obs <- as.numeric(q1[data$state1_id])
  r0 <- q0_obs / pi0_obs
  r1 <- q1_obs / pi1_obs
  list(x0 = x0, x1 = x1, p0 = p0, p1 = p1, pi0 = pi0, pi1 = pi1,
       pi0_observed = pi0_obs, pi1_observed = pi1_obs,
       q0 = q0, q1 = q1, q0_observed = q0_obs, q1_observed = q1_obs,
       r0 = r0, r1 = r1, W0 = r0, W1 = r0 * r1,
       probability_truncated = FALSE, weight_truncated = FALSE,
       weight_normalized = FALSE)
}

# Cumulative policy weights for three treatment occasions.

three_occasion_probability_bundle <- function(data, neighbors, parsed, target, states, spec, models) {
  out <- list(); cumulative <- rep(1, nrow(data))
  for (time in 0:2) {
    x <- three_occasion_em_matrix(data, time, spec, models)
    p <- individual_treatment_probability(x, parsed[[paste0("gamma", time)]])
    pi <- three_occasion_local_probability(p, neighbors[[as.character(time)]], states)
    piobs <- three_occasion_observed_probability(pi, data[[paste0("state", time, "_id")]])
    q <- three_occasion_target_probability(target[[paste0("a", time)]], target$alpha, states)
    qobs <- q[data[[paste0("state", time, "_id")]]]
    r <- qobs / piobs; cumulative <- cumulative * r
    out[[paste0("t", time)]] <- list(x = x, p = p, pi = pi,
      pi_observed = piobs, q = q, q_observed = qobs, r = r)
    out[[paste0("W", time)]] <- cumulative
  }
  out$probability_truncated <- FALSE; out$weight_truncated <- FALSE; out
}

# Fit both exposure working models for one network representation.
fit_exposure_branches <- function(representation, config,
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
  data <- representation$data
  models <- config$working_models
  control <- config$fitting_control
  if (T == 1L) {
    prefix <- paste(scenario_metadata$scenario_id,
                    paste0("case", sprintf("%02d", scenario_metadata$case_id)),
                    rep_name, sep = ":")
    em <- list()
    for (spec in c("full", "reduced")) {
      em[[spec]] <- list(
        `0` = fit_two_occasion_em(data, representation$neighbors[["0"]], 0L,
          rep_name, spec, models, control, paste(prefix, "EM", spec, "t0", sep = ":")),
        `1` = fit_two_occasion_em(data, representation$neighbors[["1"]], 1L,
          rep_name, spec, models, control, paste(prefix, "EM", spec, "t1", sep = ":"))
      )
      em[[spec]]$branch_id <- paste(prefix, "EM", spec, sep = ":")
    }
  } else {
    prefix <- paste(scenario_metadata$scenario_id, scenario_metadata$case_id,
                    rep_name, sep = ":")
    em <- list()
    for (spec in c("full", "reduced")) {
      em[[spec]] <- stats::setNames(lapply(0:2, function(time) fit_three_occasion_em(
        data, representation$neighbors[[as.character(time)]], time, rep_name, spec,
        models, control, paste(prefix, "EM", spec, paste0("t", time), sep = ":"))),
        as.character(0:2))
    }
  }
  em
}
