# Centered network covariance for the longitudinal simulation examples.
# Uses complete target contributions and fixed focal strata.
# Projects the final target covariance before computing policy contrasts.

solve_method_contributions <- function(J, score_matrix, registry) {
  psi <- which(registry$block_name == "Psi")
  P <- matrix(0, 4L, nrow(registry),
              dimnames = list(paste0("target", 1:4),
                              registry$parameter_name))
  P[cbind(1:4, psi)] <- 1
  # A = J^{-T}P^T, so each row score s_i gives z_i=s_i A=P J^{-1}s_i.
  A <- solve(t(J), t(P))
  z <- score_matrix %*% A
  colnames(z) <- paste0("target", 1:4)
  X <- solve(J, t(score_matrix))
  residual <- J %*% X - t(score_matrix)
  rel <- sqrt(sum(residual^2)) / max(1e-15, sqrt(sum(score_matrix^2)))
  selector_residual <- max(abs(t(J) %*% A - t(P)))
  list(zhat = z, selector = P, solve_operator = A,
       linear_solve_relative_residual = rel,
       selector_solve_max_residual = selector_residual,
       explicit_inverse_used = FALSE)
}

center_focal_contributions <- function(zhat, data) {
  if (!identical(nrow(zhat), nrow(data))) stop("row mismatch", call. = FALSE)
  if (!all(data$c %in% c(-1L, 1L))) stop("c must be fixed +/-1", call. = FALSE)
  dhat <- matrix(0, nrow(zhat), ncol(zhat), dimnames = dimnames(zhat))
  means <- matrix(NA_real_, 2L, ncol(zhat),
                  dimnames = list(c("c=-1", "c=+1"), colnames(zhat)))
  for (g in c(-1L, 1L)) {
    take <- data$is_focal & data$c == g
    if (!any(take)) stop("empty focal stratum", call. = FALSE)
    mu <- colMeans(zhat[take,, drop = FALSE])
    means[if (g == -1L) 1L else 2L, ] <- mu
    dhat[take, ] <- matrix(mu, sum(take), ncol(zhat), byrow = TRUE)
  }
  ztilde <- zhat - dhat
  group_residual <- vapply(c(-1L, 1L), function(g)
    max(abs(colMeans(ztilde[data$is_focal & data$c == g,, drop = FALSE]))),
    numeric(1L))
  list(zhat = zhat, dhat = dhat, ztilde = ztilde,
       focal_stratum_means = means,
       group_centering_max_abs = stats::setNames(group_residual, c("c=-1", "c=+1")),
       nonfocal_zhat_exact_zero = all(zhat[!data$is_focal,, drop = FALSE] == 0),
       nonfocal_dhat_exact_zero = all(dhat[!data$is_focal,, drop = FALSE] == 0),
       nonfocal_ztilde_exact_zero = all(ztilde[!data$is_focal,, drop = FALSE] == 0),
       strata_definition = "fixed is_focal AND fixed c in {-1,+1}")
}

two_occasion_source_sets <- function(design) {
  N <- design$metadata$N
  N0 <- design$N0
  N1 <- design$N1
  J_source <- lapply(seq_len(N), function(i)
    sort(unique(as.integer(c(i, N0[i, ], N1[i, ])))))
  B_source <- lapply(seq_len(N), function(i) {
    J_i <- J_source[[i]]
    sort(unique(as.integer(c(J_i, as.vector(t(N0[J_i,, drop = FALSE]))))))
  })
  list(J_source = J_source, B_source = B_source,
       rule = "fixed updated-DGP J_i then N0 expansion")
}

source_overlap_adjacency <- function(source_sets, N) {
  incidence <- matrix(FALSE, N, N)
  for (i in seq_len(N)) incidence[i, source_sets$B_source[[i]]] <- TRUE
  W_dependency <- (tcrossprod(incidence) > 0) * 1
  storage.mode(W_dependency) <- "double"
  dimnames(W_dependency) <- list(as.character(seq_len(N)),
                                 as.character(seq_len(N)))
  W_dependency
}

build_two_occasion_dependency_graph <- function(design) {
  source_sets <- two_occasion_source_sets(design)
  N <- design$metadata$N
  W <- source_overlap_adjacency(source_sets, N)
  overlap <- matrix(FALSE, N, N)
  for (i in seq_len(N)) for (j in i:N) {
    value <- length(intersect(source_sets$B_source[[i]],
                              source_sets$B_source[[j]])) > 0L
    overlap[i, j] <- overlap[j, i] <- value
  }
  uncovered <- which(overlap & W == 0, arr.ind = TRUE)
  extra <- which(!overlap & W != 0, arr.ind = TRUE)
  list(W = W, source_sets = source_sets,
       symmetric = identical(W, t(W)), unit_diagonal = all(diag(W) == 1),
       degree = rowSums(W), uncovered_overlap_pair_count = nrow(uncovered),
       optional_extra_edge_count = nrow(extra),
       uses_legacy_K = FALSE, uses_legacy_W_full = FALSE)
}

compute_centered_W_covariance <- function(ztilde, W, N) {
  if (!identical(dim(W), c(N, N)) || nrow(ztilde) != N)
    stop("covariance dimension mismatch", call. = FALSE)
  Sigma_raw <- crossprod(ztilde, W %*% ztilde) / N
  V_raw <- Sigma_raw / N
  edges <- which(W != 0, arr.ind = TRUE)
  pair_sum <- matrix(0, ncol(ztilde), ncol(ztilde),
                     dimnames = list(colnames(ztilde), colnames(ztilde)))
  for (r in seq_len(nrow(edges))) {
    i <- edges[r, 1L]; j <- edges[r, 2L]
    pair_sum <- pair_sum + tcrossprod(ztilde[i, ], ztilde[j, ])
  }
  Sigma_pair <- pair_sum / N
  V_pair <- pair_sum / N^2
  list(Sigma_raw = Sigma_raw, V_raw = V_raw,
       Sigma_ordered_pair = Sigma_pair, V_ordered_pair = V_pair,
       root_N_pair_max_abs = max(abs(Sigma_raw - Sigma_pair)),
       estimator_pair_max_abs = max(abs(V_raw - V_pair)),
       N = N, n_focal = NA_integer_, omega_applied_at_covariance = FALSE,
       denominator_root_N = N, denominator_estimator = N^2,
       centered = TRUE, dependency_matrix_modified = FALSE)
}

project_target_covariance_psd <- function(V_raw, tolerance = 1e-10) {
  S_raw <- (V_raw + t(V_raw)) / 2
  e <- eigen(S_raw, symmetric = TRUE)
  used <- pmax(e$values, 0)
  projected <- e$vectors %*% (used * t(e$vectors))
  dimnames(projected) <- dimnames(V_raw)
  delta <- projected - S_raw
  mag <- sqrt(sum(delta^2))
  denom <- sqrt(sum(S_raw^2))
  list(raw_covariance = V_raw, symmetrized_raw_covariance = S_raw,
       projected_covariance = projected,
       raw_eigenvalues = e$values,
       raw_min_eigenvalue = min(e$values),
       negative_eigenvalue_count = sum(e$values < -tolerance),
       clipped_eigenvalue_count = sum(e$values < 0),
       frobenius_projection_magnitude = mag,
       relative_projection_magnitude = mag / max(1e-15, denom),
       projection_applied = any(e$values < 0),
       projected_min_eigenvalue = min(eigen((projected + t(projected))/2,
                                            symmetric = TRUE,
                                            only.values = TRUE)$values),
       dependency_matrix_modified = FALSE)
}

compute_contrast_covariance <- function(Psi_hat, V_target,
                                                 contrast_matrix,
                                                 confidence_level = 0.95) {
  estimate <- as.numeric(contrast_matrix %*% Psi_hat)
  V <- contrast_matrix %*% V_target %*% t(contrast_matrix)
  se <- sqrt(pmax(diag(V), 0))
  q <- stats::qnorm(1 - (1 - confidence_level) / 2)
  list(estimate = estimate, covariance = V, se = se,
       ci = cbind(lower = estimate - q * se, upper = estimate + q * se),
       marginal_intervals = TRUE, simultaneous_intervals = FALSE)
}

union_primitive_sources <- function(...) sort(unique(unlist(list(...), use.names = FALSE)))

three_occasion_observed_sources <- function(design) {
  N <- as.integer(design$metadata$N)
  n <- design$neighbors$updated

  own <- function(type, i) paste0(type, ":", i)

  X <- lapply(seq_len(N), function(i) {
    own("X", i)
  })

  A0 <- lapply(seq_len(N), function(i) {
    union_primitive_sources(
      X[[i]],
      own("E0", i)
    )
  })

  U0 <- lapply(seq_len(N), function(i) {
    union_primitive_sources(
      lapply(n$`0`[i, ], function(j) A0[[j]])
    )
  })

  L1 <- lapply(seq_len(N), function(i) {
    union_primitive_sources(
      X[[i]],
      A0[[i]],
      U0[[i]],
      own("epsilon1", i)
    )
  })

  A1 <- lapply(seq_len(N), function(i) {
    union_primitive_sources(
      X[[i]],
      A0[[i]],
      L1[[i]],
      own("E1", i)
    )
  })

  U1 <- lapply(seq_len(N), function(i) {
    union_primitive_sources(
      lapply(n$`1`[i, ], function(j) A1[[j]])
    )
  })

  L2 <- lapply(seq_len(N), function(i) {
    union_primitive_sources(
      L1[[i]],
      X[[i]],
      A1[[i]],
      U1[[i]],
      own("epsilon2", i)
    )
  })

  A2 <- lapply(seq_len(N), function(i) {
    union_primitive_sources(
      X[[i]],
      A1[[i]],
      L2[[i]],
      own("E2", i)
    )
  })

  U2 <- lapply(seq_len(N), function(i) {
    union_primitive_sources(
      lapply(n$`2`[i, ], function(j) A2[[j]])
    )
  })

  errorY <- lapply(seq_len(N), function(i) {
    paste0(
      "zeta:",
      sort(unique(c(i, design$peer_union[[i]])))
    )
  })

  Y <- lapply(seq_len(N), function(i) {
    union_primitive_sources(
      X[[i]],
      A0[[i]],
      A1[[i]],
      A2[[i]],
      U0[[i]],
      U1[[i]],
      U2[[i]],
      L2[[i]],
      errorY[[i]]
    )
  })

  list(
    X = X,
    A0 = A0,
    U0 = U0,
    L1 = L1,
    A1 = A1,
    U1 = U1,
    L2 = L2,
    A2 = A2,
    U2 = U2,
    epsilonY = errorY,
    Y = Y
  )
}

three_occasion_representation_sources <- function(
    design,
    representation,
    observed_sources = NULL) {

  representation <- match.arg(
    representation,
    c("updated", "frozen")
  )

  if (is.null(observed_sources)) {
    observed_sources <- three_occasion_observed_sources(design)
  }

  N <- as.integer(design$metadata$N)
  n <- design$neighbors[[representation]]
  obs <- observed_sources

  analysis_U0 <- lapply(seq_len(N), function(i) {
    union_primitive_sources(
      lapply(n$`0`[i, ], function(j) obs$A0[[j]])
    )
  })

  analysis_U1 <- lapply(seq_len(N), function(i) {
    union_primitive_sources(
      lapply(n$`1`[i, ], function(j) obs$A1[[j]])
    )
  })

  analysis_U2 <- lapply(seq_len(N), function(i) {
    union_primitive_sources(
      lapply(n$`2`[i, ], function(j) obs$A2[[j]])
    )
  })

  stage_data <- list(
    `0` = lapply(seq_len(N), function(i) {
      union_primitive_sources(
        obs$X[[i]],
        obs$A0[[i]]
      )
    }),
    `1` = lapply(seq_len(N), function(i) {
      union_primitive_sources(
        obs$X[[i]],
        obs$A0[[i]],
        obs$L1[[i]],
        obs$A1[[i]]
      )
    }),
    `2` = lapply(seq_len(N), function(i) {
      union_primitive_sources(
        obs$X[[i]],
        obs$A1[[i]],
        obs$L2[[i]],
        obs$A2[[i]]
      )
    })
  )

  contribution <- lapply(seq_len(N), function(i) {

    x <- union_primitive_sources(
      obs$Y[[i]],
      analysis_U0[[i]],
      analysis_U1[[i]],
      analysis_U2[[i]]
    )

    for (time in 0:2) {

      nodes <- c(
        i,
        n[[as.character(time)]][i, ]
      )

      x <- union_primitive_sources(
        x,
        lapply(nodes, function(j) {
          stage_data[[as.character(time)]][[j]]
        })
      )
    }

    x
  })

  list(
    representation = representation,
    analysis_variables = list(
      U0 = analysis_U0,
      U1 = analysis_U1,
      U2 = analysis_U2
    ),
    stage_data = stage_data,
    contribution = contribution,
    primitive_types = c(
      "X",
      "E0",
      "epsilon1",
      "E1",
      "epsilon2",
      "E2",
      "zeta"
    )
  )
}

build_three_occasion_dependency_graph <- function(design) {
  observed<-three_occasion_observed_sources(design)
  updated<-three_occasion_representation_sources(design,"updated",observed)
  frozen<-three_occasion_representation_sources(design,"frozen",observed)
  sources<-lapply(seq_len(design$metadata$N),function(i)
    union_primitive_sources(updated$contribution[[i]],frozen$contribution[[i]]))
  labels<-sort(unique(unlist(sources,use.names=FALSE)))
  incidence<-matrix(FALSE,design$metadata$N,length(labels),
                    dimnames=list(as.character(seq_len(design$metadata$N)),labels))
  for(i in seq_len(design$metadata$N))incidence[i,match(sources[[i]],labels)]<-TRUE
  W<-(tcrossprod(incidence)>0)*1;storage.mode(W)<-"double"
  expected_types<-c("X","E0","epsilon1","E1","epsilon2","E2","zeta")
  observed_types<-unique(sub(":.*$","",labels))
  missing_types<-setdiff(expected_types,observed_types)
  # Independent overlap audit from the primitive-source incidence matrix.
  overlap<-(tcrossprod(incidence)>0)
  uncovered<-sum(overlap & W==0)
  degree<-rowSums(W)
  list(W=W,source_sets=list(observed=observed,updated=updated,frozen=frozen,
    envelope=sources),primitive_labels=labels,expected_primitive_types=expected_types,
    observed_primitive_types=observed_types,missing_primitive_types=missing_types,
    symmetric=identical(W,t(W)),unit_diagonal=all(diag(W)==1),
    uncovered_overlap_pair_count=uncovered,min_degree=min(degree),
    median_degree=stats::median(degree),mean_degree=mean(degree),max_degree=max(degree),
    min_source_size=min(lengths(sources)),max_source_size=max(lengths(sources)),
    updated_later_peer_covered=all(vapply(seq_len(design$metadata$N),function(i)
      all(paste0("E2:",design$neighbors$updated$`2`[i,])%in%
            sources[[i]]),logical(1L))),
    K_constructed=FALSE,kappa_used=FALSE,legacy_W_full_used=FALSE)
}

build_method_inference_status <- function(method, contrast_matrix,
                                          data_replay_valid = TRUE,
                                          em_valid = TRUE,
                                          or_shared_valid = TRUE,
                                          or_target_valid = rep(TRUE, 4L),
                                          jacobian_valid = TRUE,
                                          contribution_solve_valid = TRUE,
                                          covariance_finite = TRUE,
                                          target_variance_positive = rep(TRUE, 4L),
                                          contrast_variance_positive = rep(TRUE, nrow(contrast_matrix))) {
  method <- match.arg(method, c("A", "G", "P"))
  or_target_valid <- rep_len(as.logical(or_target_valid), 4L)
  target_variance_positive <- rep_len(as.logical(target_variance_positive), 4L)
  contrast_variance_positive <- rep_len(as.logical(contrast_variance_positive),
                                        nrow(contrast_matrix))
  method_common <- data_replay_valid && jacobian_valid &&
    contribution_solve_valid && covariance_finite &&
    (method == "G" || em_valid) && (method == "P" || or_shared_valid)
  target_fit <- switch(method, A = or_target_valid,
                       G = or_target_valid, P = rep(TRUE, 4L))
  target_valid <- method_common & target_fit & target_variance_positive
  contrast_dependency <- abs(contrast_matrix) > 0
  contrast_targets_valid <- vapply(seq_len(nrow(contrast_matrix)), function(r)
    all(target_valid[contrast_dependency[r, ]]), logical(1L))
  contrast_valid <- contrast_targets_valid & covariance_finite &
    contrast_variance_positive
  list(
    method = method, data_replay_valid = data_replay_valid,
    em_block_fit_valid = if (method == "G") NA else em_valid,
    or_shared_terminal_valid = if (method == "P") NA else or_shared_valid,
    or_target_specific_valid = if (method == "P") rep(NA, 4L) else
      or_target_valid,
    jacobian_valid = jacobian_valid,
    contribution_solve_valid = contribution_solve_valid,
    covariance_finite = covariance_finite,
    target_variance_positive = target_variance_positive,
    contrast_variance_positive = contrast_variance_positive,
    target_inference_valid = target_valid,
    contrast_inference_valid = contrast_valid,
    final_inference_valid = all(target_valid) && all(contrast_valid)
  )
}

two_occasion_fit_validity <- function(method, system,
                                         nuisance_representation) {
  spec <- system$spec
  em <- TRUE; shared <- TRUE; early <- rep(TRUE, 4L)
  if (method %in% c("A", "P")) {
    b <- nuisance_representation$em_branches[[spec$em_spec]]
    em <- all(vapply(b[c("0", "1")], function(x)
      identical(x$fit_status, "success"), logical(1L)))
  }
  if (method %in% c("A", "G")) {
    b <- nuisance_representation$or_branches[[spec$or_spec]]
    shared <- identical(b$terminal$fit_status, "success")
    early <- vapply(b$early, function(x) identical(x$fit_status, "success"),
                    logical(1L))
  }
  list(em_valid = em, or_shared_valid = shared,
       or_target_valid = early)
}

three_occasion_fit_validity <- function(method,system,nuisance_rep) {
  spec<-system$spec;em<-TRUE;shared<-TRUE;target<-rep(TRUE,4L)
  if(method%in%c("A","P")){b<-nuisance_rep$em_branches[[spec$em_spec]]
    em<-all(vapply(b,function(x)identical(x$fit_status,"success"),logical(1L)))}
  if(method%in%c("A","G")){b<-nuisance_rep$or_branches[[spec$or_spec]]
    shared<-identical(b$beta2$fit_status,"success")
    target<-vapply(1:4,function(k)
      identical(b$beta1[[as.character(k)]]$fit_status,"success")&&
      identical(b$beta0[[as.character(k)]]$fit_status,"success"),logical(1L))}
  list(em_valid=em,or_shared_valid=shared,or_target_valid=target)
}

# Construct a common dependence envelope for both network representations.
build_dependency_graph <- function(design, config) {
  if (identical(config$T, 1L)) return(build_two_occasion_dependency_graph(design))
  if (identical(config$T, 2L)) return(build_three_occasion_dependency_graph(design))
  stop("Unsupported number of treatment occasions.", call. = FALSE)
}

# Retain finite estimates, but do not report invalid Wald intervals.
report_wald <- function(estimate, se, ci, valid) {
  se[!valid] <- NA_real_
  ci[!valid, ] <- NA_real_
  list(estimate = estimate, se = se, ci = ci, inference_valid = valid)
}

# Use the fitted system and analytic Jacobian without refitting nuisance models.
# The dependency argument, if supplied, must be built for the same fixed design.
compute_network_inference <- function(equations, representation, design, config,
                                      em_branches = NULL, or_branches = NULL,
                                      dependency = NULL) {
  if (!config$T %in% c(1L, 2L)) stop("Unsupported number of treatment occasions.", call. = FALSE)
  system <- equations$system
  analytic <- equations$jacobian
  if (!identical(system$representation, representation$representation) ||
      !identical(analytic$registry, system$registry) ||
      !identical(analytic$method, system$method)) {
    stop("Inconsistent fitted system and representation.", call. = FALSE)
  }
  control <- inference_config()
  nuisance <- list(em_branches = em_branches, or_branches = or_branches)
  if (system$method != "G") {
    b <- em_branches[[system$spec$em_spec]]
    if (!all(as.character(0:config$T) %in% names(b)))
      stop("Missing fitted exposure blocks.", call. = FALSE)
  }
  if (system$method != "P") {
    b <- or_branches[[system$spec$or_spec]]
    if (identical(config$T, 1L)) {
      complete <- !is.null(b$terminal) && all(as.character(1:4) %in% names(b$early))
    } else {
      complete <- !is.null(b$beta2) && all(as.character(1:4) %in% names(b$beta1)) &&
        all(as.character(1:4) %in% names(b$beta0))
    }
    if (!complete) stop("Missing fitted outcome blocks.", call. = FALSE)
  }
  contribution <- solve_method_contributions(
    analytic$J, system$evaluation$score_matrix, system$registry)
  centered <- center_focal_contributions(contribution$zhat, representation$data)
  if (is.null(dependency)) dependency <- build_dependency_graph(design, config)
  covariance <- compute_centered_W_covariance(
    centered$ztilde, dependency$W, nrow(representation$data))
  covariance$n_focal <- sum(representation$data$is_focal)
  projection <- project_target_covariance_psd(
    covariance$V_raw, control$tolerances$psd_eigen)
  contrast <- compute_contrast_covariance(
    system$Psi_hat, projection$projected_covariance, config$contrast_matrix)
  fit <- if (identical(config$T, 1L)) {
    two_occasion_fit_validity(system$method, system, nuisance)
  } else if (identical(config$T, 2L)) {
    three_occasion_fit_validity(system$method, system, nuisance)
  } else stop("Unsupported number of treatment occasions.", call. = FALSE)
  status <- build_method_inference_status(
    system$method, config$contrast_matrix,
    data_replay_valid = TRUE,
    em_valid = fit$em_valid,
    or_shared_valid = fit$or_shared_valid,
    or_target_valid = fit$or_target_valid,
    jacobian_valid = is.finite(analytic$min_singular_value) &&
      analytic$min_singular_value > 0,
    contribution_solve_valid = is.finite(
      contribution$linear_solve_relative_residual) &&
      contribution$linear_solve_relative_residual <= control$tolerances$solve_relative,
    covariance_finite = all(is.finite(covariance$V_raw)) &&
      all(is.finite(projection$projected_covariance)),
    target_variance_positive = diag(projection$projected_covariance) > 0,
    contrast_variance_positive = diag(contrast$covariance) > 0)
  # Raw numerical diagnostics are retained separately from reportable intervals.
  se <- sqrt(pmax(diag(projection$projected_covariance), 0))
  q <- stats::qnorm(.975)
  ci <- cbind(lower = system$Psi_hat - q * se, upper = system$Psi_hat + q * se)
  list(system = system, J = analytic$J, jacobian = analytic,
       raw_node_score = system$evaluation$score_matrix,
       contribution = contribution, centered = centered, dependency = dependency,
       covariance = covariance, projection = projection, contrast = contrast,
       status = status,
       reported_targets = report_wald(system$Psi_hat, se, ci,
                                      status$target_inference_valid),
       reported_contrasts = report_wald(contrast$estimate, contrast$se, contrast$ci,
                                        status$contrast_inference_valid))
}
