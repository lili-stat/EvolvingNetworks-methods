# Data generation for the two- and three-occasion simulation examples.
# The observed data use evolving neighborhoods. Frozen exposures are
# constructed from the same treatment paths, covariates, and outcomes.

generate_two_occasion_innovations <- function(N, seed, config) {
  N <- as.integer(N)
  if (length(N) != 1L || is.na(N) || N < 1L) stop("N must be positive", call. = FALSE)
  out <- with_design_rng(seed, config$innovation_rng, function() {
    data.frame(
      node_id = as.integer(seq_len(N)),
      X = stats::runif(N, min = -1, max = 1),
      E0 = stats::runif(N, min = 0, max = 1),
      E1 = stats::runif(N, min = 0, max = 1),
      epsilonL = stats::runif(N, min = -0.5, max = 0.5),
      zeta = stats::rnorm(N, mean = 0, sd = 1),
      stringsAsFactors = FALSE
    )
  })
  attr(out, "seed") <- as.integer(seed)
  attr(out, "rng") <- config$innovation_rng
  out
}

assert_two_occasion_innovations <- function(innovations, N) {
  required <- c("node_id", "X", "E0", "E1", "epsilonL", "zeta")
  if (!identical(names(innovations), required))
    stop("Innovation columns or order are invalid", call. = FALSE)
  if (!identical(innovations$node_id, as.integer(seq_len(N))))
    stop("Innovation node_id is invalid", call. = FALSE)
  if (any(!is.finite(as.matrix(innovations[-1L]))))
    stop("Innovations must be finite", call. = FALSE)
  if (any(innovations$X < -1 | innovations$X > 1) ||
      any(innovations$E0 < 0 | innovations$E0 > 1) ||
      any(innovations$E1 < 0 | innovations$E1 > 1) ||
      any(innovations$epsilonL < -0.5 | innovations$epsilonL > 0.5))
    stop("Innovation values are outside registered supports", call. = FALSE)
  invisible(TRUE)
}

two_occasion_exposure <- function(treatment, neighbor_index) {
  N <- length(treatment)
  if (!identical(dim(neighbor_index), c(N, 2L)))
    stop("neighbor_index must be N x 2", call. = FALSE)
  K <- as.integer(rowSums(matrix(treatment[neighbor_index], nrow = N, ncol = 2L)))
  list(K = K, U = K / 2)
}

two_occasion_outcome_error <- function(zeta, peer_union,
                                       marginal_sd = 0.5,
                                       peer_coefficient = 0.4) {
  N <- length(zeta)
  if (length(peer_union) != N) stop("peer_union length differs from zeta", call. = FALSE)
  sizes <- as.integer(lengths(peer_union))
  if (any(sizes < 1L)) stop("Every peer union must be nonempty", call. = FALSE)
  peer_sums <- vapply(peer_union, function(ids) sum(zeta[ids]), numeric(1L))
  scale <- marginal_sd / sqrt(1 + peer_coefficient^2)
  as.numeric(scale * (zeta + peer_coefficient * peer_sums / sqrt(sizes)))
}

true_treatment_probability0 <- function(nodes, X, Q) {
  stats::plogis(-0.5 + 0.25 * nodes$c + 0.5 * X + 0.7 * Q)
}

true_treatment_probability1 <- function(nodes, X, Q, A0, L1) {
  stats::plogis(-0.4 + 0.2 * nodes$c + 0.4 * X + 0.5 * A0 +
           0.4 * L1 + 0.5 * Q + 0.4 * X * A0)
}

compute_two_occasion_dgp <- function(design, innovations, h = 1, config) {
  assert_two_occasion_design(design)
  N <- design$metadata$N
  assert_two_occasion_innovations(innovations, N)
  nodes <- design$nodes
  X <- innovations$X
  Q <- X^2 - 1/3
  p0 <- true_treatment_probability0(nodes, X, Q)
  A0 <- as.integer(innovations$E0 <= p0)
  exposure0 <- two_occasion_exposure(A0, design$N0)
  L1 <- 0.25 * h * nodes$c + 0.5 * X + 0.4 * A0 +
    0.3 * exposure0$U + innovations$epsilonL
  p1 <- true_treatment_probability1(nodes, X, Q, A0, L1)
  A1 <- as.integer(innovations$E1 <= p1)
  exposure1 <- two_occasion_exposure(A1, design$N1)

  error_cfg <- config$known_mechanisms$outcome_error
  epsilonY <- two_occasion_outcome_error(
    innovations$zeta, design$peer_union,
    error_cfg$outcome_error_marginal_sd,
    error_cfg$outcome_error_peer_coefficient
  )
  conditional_mean <- 4 + 0.35 * h * nodes$c + 0.35 * X + 0.30 * Q -
    0.25 * A0 - 0.20 * exposure0$U + 0.25 * L1 -
    0.35 * A1 - 0.40 * exposure1$U - 0.30 * A1 * exposure1$U -
    0.20 * h * nodes$c * A1 - 0.20 * h * nodes$c * exposure1$U
  Y <- conditional_mean + epsilonY

  observed_data <- data.frame(
    node_id = nodes$node_id, c = nodes$c, is_focal = nodes$is_focal,
    Rnet = nodes$Rnet, omega = nodes$omega,
    X = X, Q = Q, A0 = A0, K0 = exposure0$K, U0 = exposure0$U,
    L1 = L1, A1 = A1, K1 = exposure1$K, U1 = exposure1$U, Y = Y,
    stringsAsFactors = FALSE
  )
  validation_truth <- list(
    innovations = innovations,
    p0 = as.numeric(p0), p1 = as.numeric(p1),
    epsilonY = epsilonY,
    outcome_conditional_mean = as.numeric(conditional_mean),
    peer_union = design$peer_union
  )
  list(
    metadata = list(
      scenario_id = design$metadata$scenario_id,
      N = N, eta = design$metadata$eta, h = h,
      seed = attr(innovations, "seed"),
      config_version = config$config_version,
      schema_version = config$schema_version,
      observed_network = "updated",
      target_or_alpha_used_in_observed_DGP = FALSE
    ),
    observed_data = observed_data,
    validation_truth = validation_truth
  )
}

match_local_state <- function(a, k, states) {
  key <- paste(as.integer(a), as.integer(k), sep = ":")
  registry_key <- paste(states$a, states$k, sep = ":")
  id <- match(key, registry_key)
  if (anyNA(id)) stop("Observed local state is outside the six-state registry",
                      call. = FALSE)
  as.integer(states$state_id[id])
}

build_two_occasion_representation <- function(observed_data, design,
                                         representation = c("updated", "frozen"),
                                         states) {
  representation <- match.arg(representation)
  neighbor_map <- design$neighbors[[representation]]
  exposure0 <- two_occasion_exposure(observed_data$A0, neighbor_map[["0"]])
  exposure1 <- two_occasion_exposure(observed_data$A1, neighbor_map[["1"]])
  data <- observed_data
  data$K0 <- exposure0$K
  data$U0 <- exposure0$U
  data$K1 <- exposure1$K
  data$U1 <- exposure1$U
  data$state0_id <- match_local_state(data$A0, data$K0, states)
  data$state1_id <- match_local_state(data$A1, data$K1, states)
  list(
    representation = representation,
    neighbors = list(`0` = neighbor_map[["0"]], `1` = neighbor_map[["1"]]),
    data = data
  )
}

# Three treatment occasions use a separate longitudinal data-generating model.

generate_three_occasion_innovations <- function(N, seed, config) {
  N <- as.integer(N)
  with_design_rng(seed, config$innovation_rng, function() list(
    X = stats::runif(N, -1, 1), E0 = stats::runif(N),
    E1 = stats::runif(N), E2 = stats::runif(N),
    epsilon1 = stats::runif(N, -0.5, 0.5), epsilon2 = stats::runif(N, -0.5, 0.5),
    zeta = stats::rnorm(N), seed = as.integer(seed),
    rng = c(kind = "Mersenne-Twister", normal.kind = "Inversion",
            sample.kind = "Rejection")))
}

three_occasion_exposure <- function(A, neighbors) {
  K <- as.integer(rowSums(matrix(A[neighbors], nrow = nrow(neighbors))))
  list(K = K, U = K / 2)
}

three_occasion_outcome_error <- function(zeta, peer_union) {
  scale <- 0.5 / sqrt(1 + 0.4^2)
  vapply(seq_along(peer_union), function(i) {
    p <- peer_union[[i]]
    scale * (zeta[[i]] + 0.4 / sqrt(length(p)) * sum(zeta[p]))
  }, numeric(1L))
}

compute_three_occasion_dgp <- function(design, innovations, h = 1) {
  N <- design$metadata$N
  needed <- c("X", "E0", "E1", "E2", "epsilon1", "epsilon2", "zeta")
  if (!all(needed %in% names(innovations)) ||
      any(vapply(innovations[needed], length, integer(1L)) != N))
    stop("T2 innovation schema/dimension mismatch", call. = FALSE)
  nodes <- design$nodes
  X <- innovations$X
  Q <- X^2 - 1 / 3
  p0 <- stats::plogis(-0.5 + 0.25 * nodes$c + 0.5 * X + 0.7 * Q)
  A0 <- as.integer(innovations$E0 <= p0)
  e0 <- three_occasion_exposure(A0, design$N0)
  L0 <- rep(0, N)
  L1 <- 0.4 * L0 + 0.25 * h * nodes$c + 0.5 * X + 0.4 * A0 +
    0.3 * e0$U + innovations$epsilon1
  p1 <- stats::plogis(-0.4 + 0.2 * nodes$c + 0.4 * X + 0.5 * A0 +
    0.4 * L1 + 0.5 * Q + 0.4 * X * A0)
  A1 <- as.integer(innovations$E1 <= p1)
  e1 <- three_occasion_exposure(A1, design$N1)
  L2 <- 0.4 * L1 + 0.25 * h * nodes$c + 0.5 * X + 0.4 * A1 +
    0.3 * e1$U + innovations$epsilon2
  p2 <- stats::plogis(-0.4 + 0.2 * nodes$c + 0.4 * X + 0.5 * A1 +
    0.4 * L2 + 0.5 * Q + 0.4 * X * A1)
  A2 <- as.integer(innovations$E2 <= p2)
  e2 <- three_occasion_exposure(A2, design$N2)
  epsilonY <- three_occasion_outcome_error(innovations$zeta, design$peer_union)
  muY <- 4 + 0.35 * h * nodes$c + 0.35 * X + 0.30 * Q -
    0.25 * A0 - 0.25 * A1 - 0.35 * A2 - 0.20 * e0$U -
    0.20 * e1$U - 0.40 * e2$U + 0.25 * L2 - 0.30 * A2 * e2$U -
    0.20 * h * nodes$c * A2 - 0.20 * h * nodes$c * e2$U
  observed <- data.frame(node_id = nodes$node_id, c = nodes$c,
    is_focal = nodes$is_focal, omega = nodes$omega, X = X, Q = Q, L0 = L0,
    A0 = A0, K0 = e0$K, U0 = e0$U, L1 = L1, A1 = A1,
    K1 = e1$K, U1 = e1$U, L2 = L2, A2 = A2, K2 = e2$K,
    U2 = e2$U, Y = muY + epsilonY, stringsAsFactors = FALSE)
  list(observed_data = observed,
    validation_truth = list(p0 = p0, p1 = p1, p2 = p2,
      epsilon1 = innovations$epsilon1, epsilon2 = innovations$epsilon2,
      zeta = innovations$zeta, epsilonY = epsilonY, conditional_mean_Y = muY),
    innovations = innovations)
}

three_occasion_state_id <- function(a, k) as.integer(1L + as.integer(k) + 3L * as.integer(a))

build_three_occasion_representation <- function(observed_data, design, representation) {
  representation <- match.arg(representation, c("updated", "frozen"))
  data <- observed_data
  neighbors <- design$neighbors[[representation]]
  for (time in 0:2) {
    A <- data[[paste0("A", time)]]
    exposure <- three_occasion_exposure(A, neighbors[[as.character(time)]])
    data[[paste0("K", time)]] <- exposure$K
    data[[paste0("U", time)]] <- exposure$U
    data[[paste0("state", time, "_id")]] <- three_occasion_state_id(A, exposure$K)
  }
  list(representation = representation, data = data, neighbors = neighbors,
       observed_outcome_source = "single_updated_DGP")
}

# Generate one dataset and both network representations.
generate_simulation_data <- function(config, design, seed, h = 1) {
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
      seed != floor(seed) || seed < 0 || seed > .Machine$integer.max) {
    stop("Supply a nonnegative integer seed.", call. = FALSE)
  }
  if (!is.list(config) || !is.numeric(config$T) || length(config$T) != 1L ||
      !is.finite(config$T) || !config$T %in% c(1, 2)) {
    stop("Use a configuration from simulation_config().", call. = FALSE)
  }
  if (!is.numeric(h) || length(h) != 1L || !is.finite(h) || !h %in% c(0, 1)) {
    stop("h must be 0 or 1.", call. = FALSE)
  }
  if (config$T == 2L && h != 1) {
    stop("The three-occasion example uses h = 1.", call. = FALSE)
  }
  row <- config$main_scenarios
  N <- design$metadata$N
  if (!is.data.frame(row) || nrow(row) != 1L ||
      !identical(N, row$N) || !identical(design$metadata$eta, row$eta) ||
      !identical(design$metadata$scenario_id, row$scenario_id) ||
      !identical(design$metadata$base_design_seed, config$design_seeds$base_design_seed) ||
      !identical(design$metadata$turnover_seed, config$design_seeds$turnover_seed) ||
      !identical(!is.null(design$N2), config$T == 2L)) {
    stop("The network design does not match the configuration.", call. = FALSE)
  }
  if (config$T == 1L) {
    innovations <- generate_two_occasion_innovations(N, seed, config)
    dgp <- compute_two_occasion_dgp(design, innovations, h, config)
    representations <- list(
      updated = build_two_occasion_representation(
        dgp$observed_data, design, "updated", config$local_states),
      frozen = build_two_occasion_representation(
        dgp$observed_data, design, "frozen", config$local_states))
  } else {
    innovations <- generate_three_occasion_innovations(N, seed, config)
    dgp <- compute_three_occasion_dgp(design, innovations, h)
    representations <- list(
      updated = build_three_occasion_representation(dgp$observed_data, design, "updated"),
      frozen = build_three_occasion_representation(dgp$observed_data, design, "frozen"))
  }
  list(innovations = innovations, dgp = dgp, representations = representations)
}
