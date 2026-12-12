# Configuration for the longitudinal network simulation examples.
# T = 1 uses two treatment occasions and T = 2 uses three.

simulation_config <- function(T = 1L, N = 500L, eta = 0.5,
                              base_design_seed = NULL, turnover_seed = NULL) {
  if (!is.numeric(T) || length(T) != 1L || !is.finite(T) || !T %in% c(1, 2)) {
    stop("T must be 1 or 2.", call. = FALSE)
  }
  if (!is.numeric(N) || length(N) != 1L || !is.finite(N) ||
      !N %in% c(250, 500, 1000)) {
    stop("N must be 250, 500, or 1000.", call. = FALSE)
  }
  if (!is.numeric(eta) || length(eta) != 1L || !is.finite(eta) ||
      !eta %in% c(0, 0.5, 1)) {
    stop("eta must be 0, 0.5, or 1.", call. = FALSE)
  }
  T <- as.integer(T)
  N <- as.integer(N)
  eta <- as.numeric(eta)
  if (T == 2L && (N != 500L || eta != 0.5)) {
    stop("The T = 2 example uses N = 500 and eta = 0.5.", call. = FALSE)
  }
  if (N == 500L) {
    if (is.null(base_design_seed)) base_design_seed <- 1100500L
    if (is.null(turnover_seed)) turnover_seed <- 1200500L
  }
  valid_seed <- function(x) {
    is.numeric(x) && length(x) == 1L && is.finite(x) &&
      x == floor(x) && x >= 0 && x <= .Machine$integer.max
  }
  if (!valid_seed(base_design_seed) || !valid_seed(turnover_seed)) {
    stop("Supply integer design and turnover seeds.", call. = FALSE)
  }

  a <- c(0L, 1L, 0L, 1L)
  alpha <- c(0.3, 0.3, 0.5, 0.5)
  if (T == 1L) {
    targets <- data.frame(
      target_id = 1:4, a0 = a, a1 = a, alpha = alpha,
      truth = c(3.8425, 3.2525, 3.7375, 3.0875),
      path_display = c("(0,0;0.3)", "(1,1;0.3)", "(0,0;0.5)", "(1,1;0.5)"),
      stringsAsFactors = FALSE
    )
    contrast_names <- c("DE(11,00;0.3)", "DE(11,00;0.5)",
                        "IE(11;0.5,0.3)", "IE(00;0.5,0.3)")
  } else {
    targets <- data.frame(
      target_id = 1:4, a0 = a, a1 = a, a2 = a, alpha = alpha,
      truth = c(3.7915, 2.9915, 3.6525, 2.7925),
      path_display = c("Psi(000;0.3)", "Psi(111;0.3)",
                       "Psi(000;0.5)", "Psi(111;0.5)"),
      stringsAsFactors = FALSE
    )
    contrast_names <- c("DE(111,000;0.3)", "DE(111,000;0.5)",
                        "IE(111;0.5,0.3)", "IE(000;0.5,0.3)")
  }
  C <- matrix(c(-1, 1, 0, 0, 0, 0, -1, 1,
                0, -1, 0, 1, -1, 0, 1, 0), nrow = 4L, byrow = TRUE,
              dimnames = list(contrast_names, paste0("target_id_", 1:4)))
  if (T == 1L) storage.mode(C) <- "integer"
  states <- data.frame(state_id = 1:6, a = rep(c(0L, 1L), each = 3L),
                       k = rep(0:2, times = 2L), u = rep(c(0, 0.5, 1), 2L))

  # Full and reduced nuisance models retain their original column order.
  em <- list(
    `0` = list(full = c("(Intercept)", "c", "X", "Q"),
               reduced = c("(Intercept)", "c", "X")),
    `1` = list(full = c("(Intercept)", "c", "X", "A0", "L1", "Q", "X_A0"),
               reduced = c("(Intercept)", "c", "X", "A0", "L1"))
  )
  early <- list(full = c("(Intercept)", "c", "X", "Q", "A0", "U0"),
                reduced = c("(Intercept)", "c", "X", "A0", "U0"))
  if (T == 1L) {
    terminal <- list(
      full = c("(Intercept)", "c", "X", "Q", "A0", "U0", "L1", "A1",
               "U1", "A1_U1", "c_A1", "c_U1"),
      reduced = c("(Intercept)", "c", "X", "A0", "U0", "L1", "A1", "U1")
    )
    models <- list(terminal_or = terminal, early_or = early,
                   exposure_mechanism = em)
  } else {
    em[["2"]] <- list(
      full = c("(Intercept)", "c", "X", "A1", "L2", "Q", "X_A1"),
      reduced = c("(Intercept)", "c", "X", "A1", "L2")
    )
    terminal <- list(
      full = c("(Intercept)", "c", "X", "Q", "A0", "U0", "A1", "U1", "L2",
               "A2", "U2", "A2_U2", "c_A2", "c_U2"),
      reduced = c("(Intercept)", "c", "X", "A0", "U0", "A1", "U1", "L2", "A2", "U2")
    )
    middle <- list(full = c("(Intercept)", "c", "X", "Q", "L1", "A0", "U0", "A1", "U1"),
                   reduced = c("(Intercept)", "c", "X", "L1", "A0", "U0", "A1", "U1"))
    models <- list(exposure_mechanism = em, terminal_or = terminal,
                   middle_or = middle, early_or = early)
  }
  models$S_mapping <- data.frame(
    S_id = c("S1", "S2", "S3", "S4"),
    or_spec = c("full", "full", "reduced", "reduced"),
    em_spec = c("full", "reduced", "full", "reduced"),
    stringsAsFactors = FALSE
  )

  rng <- list(kind = "Mersenne-Twister", normal.kind = "Inversion",
              sample.kind = "Rejection")
  scenario <- data.frame(
    scenario_id = sprintf("N%04d_eta%03d", N, as.integer(100 * eta)),
    N = N, n = as.integer(0.8 * N), eta = eta, h = 1, network_dgp = "updated",
    stringsAsFactors = FALSE
  )
  seeds <- data.frame(N = N, base_design_seed = as.integer(base_design_seed),
                      turnover_seed = as.integer(turnover_seed))
  list(
    T = T, targets = targets, local_states = states, contrast_matrix = C,
    working_models = models,
    fitting_control = list(normalized_score_tolerance = 1e-7,
                           optim_method = "BFGS", optim_maxit = 2000L,
                           optim_reltol = 1e-12),
    rng = rng, innovation_rng = rng,
    main_scenarios = scenario, design_seeds = seeds,
    schema_version = "paper2-simulation-schema-1.0.0",
    config_version = "public-example-1.0.0",
    registry_ids = list(targets = "main_targets_v1", contrasts = "main_contrasts_v1",
                        local_states = "six_local_states_v1"),
    fixed_design = list(peer_order_rule =
      "N0/N1 rows: formula column order; cross-time union: ascending node_id"),
    known_mechanisms = list(outcome_error = list(
      outcome_error_marginal_sd = 0.5, outcome_error_peer_coefficient = 0.4))
  )
}

# Numerical thresholds used by the centered covariance procedure.
inference_config <- function() {
  list(tolerances = list(solve_relative = 1e-10, psd_eigen = 1e-10))
}
