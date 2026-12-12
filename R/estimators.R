# Policy mean estimation by g-computation, IPW and AIPW.
# Uses fitted nuisance models and retains finite point estimates separately
# from the validity of subsequent statistical inference.

two_occasion_aipw_contribution <- function(R0, W0, R1, m0_observed,
                                              W1, Y, m1_observed) {
  as.numeric(R0 + W0 * (R1 - m0_observed) +
               W1 * (Y - m1_observed))
}

focal_weighted_mean <- function(value, data) {
  as.numeric(sum(data$omega * value) / nrow(data))
}

three_occasion_aipw_contribution <- function(rec, prob, Y) rec$R0 + prob$W0 * (rec$R1 - rec$m0_observed) +
  prob$W1 * (rec$R2 - rec$m1_observed) + prob$W2 * (Y - rec$m2_observed)

resolve_method_specification <- function(method, specification, config) {
  method <- match.arg(method, c("A", "G", "P"))
  if (method == "A") {
    specification <- match.arg(specification,
                                config$working_models$S_mapping$S_id)
    z <- config$working_models$S_mapping[
      config$working_models$S_mapping$S_id == specification,, drop = FALSE]
    return(list(label = specification, S_id = specification,
                or_spec = z$or_spec[[1L]], em_spec = z$em_spec[[1L]]))
  }
  specification <- match.arg(specification, c("full", "reduced"))
  list(label = specification, S_id = NA_character_,
       or_spec = if (method == "G") specification else NA_character_,
       em_spec = if (method == "P") specification else NA_character_)
}

two_occasion_point_parts <- function(method, parsed, data, neighbors,
                                       targets, states, spec, working_models) {
  prob_common <- NULL
  if (method %in% c("A", "P")) prob_common <- two_occasion_probability_bundle(
    data, neighbors, parsed$gamma0, parsed$gamma1, targets[1L,, drop = FALSE],
    states, spec$em_spec, working_models
  )
  target_parts <- stats::setNames(vector("list", 4L), as.character(1:4))
  for (k in 1:4) {
    target <- targets[k,, drop = FALSE]
    prob <- if (method %in% c("A", "P")) two_occasion_probability_bundle(
      data, neighbors, parsed$gamma0, parsed$gamma1, target, states,
      spec$em_spec, working_models) else NULL
    rec <- if (method %in% c("A", "G")) two_occasion_recursion(
      data, parsed$beta1, parsed$beta0[[as.character(k)]], target, states,
      spec$or_spec, working_models) else NULL
    a <- switch(method,
      A = two_occasion_aipw_contribution(
        rec$R0, prob$W0, rec$R1, rec$m0_observed,
        prob$W1, data$Y, rec$m1_observed),
      G = rec$R0,
      P = prob$W1 * data$Y)
    target_parts[[as.character(k)]] <- list(
      target = target, probability = prob, recursion = rec, a = as.numeric(a),
      focal_mean = focal_weighted_mean(a, data))
  }
  list(probability_common = prob_common, targets = target_parts)
}

three_occasion_point_parts <- function(method,parsed,representation,targets,states,
                                   spec,models) {
  d<-representation$data
  common<-if(method%in%c("A","P"))three_occasion_probability_bundle(
    d,representation$neighbors,parsed,targets[1,],states,spec$em_spec,models) else NULL
  parts<-stats::setNames(vector("list",4L),1:4)
  for(k in 1:4){target<-targets[k,]
    prob<-if(method%in%c("A","P"))three_occasion_probability_bundle(
      d,representation$neighbors,parsed,target,states,spec$em_spec,models) else NULL
    rec<-if(method%in%c("A","G"))three_occasion_recursion(
      d,parsed,target,states,spec$or_spec,models) else NULL
    a<-switch(method,A=three_occasion_aipw_contribution(rec,prob,d$Y),G=rec$R0,P=prob$W2*d$Y)
    parts[[as.character(k)]]<-list(target=target,probability=prob,recursion=rec,
      a=as.numeric(a),focal_mean=sum(d$omega*a)/nrow(d))}
  list(common_probability=common,targets=parts)
}

# Compute four policy means and their contrasts for one method.
estimate_policy_means <- function(method, specification, representation, config,
                                  em_branches = NULL, or_branches = NULL) {
  method <- match.arg(method, c("A", "G", "P"))
  T <- config$T
  if (length(T) != 1L || !T %in% c(1L, 2L)) {
    stop("T must be 1 or 2.", call. = FALSE)
  }
  if (!identical(names(representation$neighbors), as.character(0:T)) ||
      !identical(config$targets$target_id, 1:4)) {
    stop("Network representation or target order does not match the configuration.", call. = FALSE)
  }
  spec <- resolve_method_specification(method, specification, config)
  parsed <- list()
  if (method %in% c("A", "P")) {
    b <- em_branches[[spec$em_spec]]
    if (is.null(b)) stop("Required exposure branch is missing.", call. = FALSE)
    for (t in 0:T) {
      value <- b[[as.character(t)]]$gamma_hat
      if (!identical(names(value), config$working_models$exposure_mechanism[[as.character(t)]][[spec$em_spec]])) {
        stop("Exposure coefficient names do not match the model.", call. = FALSE)
      }
      parsed[[paste0("gamma", t)]] <- value
    }
  }
  if (method %in% c("A", "G")) {
    b <- or_branches[[spec$or_spec]]
    if (is.null(b)) stop("Required outcome branch is missing.", call. = FALSE)
    if (T == 1L) {
      parsed$beta1 <- b$terminal$beta1_hat
      parsed$beta0 <- lapply(b$early, function(x) x$beta0_hat)
    } else {
      parsed$beta2 <- b$beta2$beta_hat
      parsed$beta1 <- lapply(b$beta1, function(x) x$beta_hat)
      parsed$beta0 <- lapply(b$beta0, function(x) x$beta_hat)
    }
    terminal <- parsed[[paste0("beta", T)]]
    early <- parsed$beta0
    if (!identical(names(terminal), config$working_models$terminal_or[[spec$or_spec]]) ||
        !identical(names(early), as.character(1:4)) ||
        !all(vapply(early, function(x) identical(names(x), config$working_models$early_or[[spec$or_spec]]), logical(1L)))) {
      stop("Outcome coefficient names or target order do not match the model.", call. = FALSE)
    }
    if (T == 2L && (!identical(names(parsed$beta1), as.character(1:4)) ||
        !all(vapply(parsed$beta1, function(x) identical(names(x), config$working_models$middle_or[[spec$or_spec]]), logical(1L))))) {
      stop("Middle outcome coefficients do not match the model.", call. = FALSE)
    }
  }
  if (T == 1L) {
    targets <- config$targets[, c("target_id", "a0", "a1", "alpha"), drop = FALSE]
    parts <- two_occasion_point_parts(method, parsed, representation$data,
      representation$neighbors, targets, config$local_states, spec, config$working_models)
  } else {
    parts <- three_occasion_point_parts(method, parsed, representation,
      config$targets, config$local_states, spec, config$working_models)
  }
  psi <- vapply(parts$targets, function(x) x$focal_mean, numeric(1L))
  contrast <- as.numeric(config$contrast_matrix %*% psi)
  names(contrast) <- rownames(config$contrast_matrix)
  list(method = method, specification = specification,
       representation = representation$representation, spec = spec,
       Psi_hat = psi, contrast_hat = contrast, parts = parts,
       target_point_finite = is.finite(psi), contrast_point_finite = is.finite(contrast),
       point_valid = all(is.finite(psi)), contrast_point_valid = all(is.finite(contrast)))
}
