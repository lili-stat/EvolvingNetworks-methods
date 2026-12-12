# Method-specific estimating equations and analytic Jacobians.
# Scores include focal weights. The Jacobian is the negative derivative
# of the mean node score.

two_occasion_parameter_registry <- function(method, specification, config) {
  spec <- resolve_method_specification(method, specification, config)
  rows <- list()
  add <- function(block, target_id, features, shared, underlying) {
    offset <- sum(vapply(rows, nrow, integer(1L))) + 1L
    prefix <- if (block == "Psi") paste0("Psi", target_id) else block
    rows[[length(rows) + 1L]] <<- data.frame(
      parameter_index = offset + seq_along(features) - 1L,
      method = method, specification = spec$label,
      block_name = block,
      target_id = if (is.na(target_id)) NA_integer_ else as.integer(target_id),
      offset = offset, dimension = length(features),
      shared = as.logical(shared),
      scope = if (shared) "shared" else "target-specific",
      underlying_fitting_object = underlying,
      feature_name = features,
      parameter_name = if (block == "Psi") prefix else
        paste0(prefix, "::", features),
      stringsAsFactors = FALSE
    )
  }
  wm <- config$working_models
  if (method %in% c("A", "P")) {
    em <- spec$em_spec
    add("gamma0", NA, wm$exposure_mechanism$`0`[[em]], TRUE,
        paste0("em_branches$", em, "$0$gamma_hat"))
    add("gamma1", NA, wm$exposure_mechanism$`1`[[em]], TRUE,
        paste0("em_branches$", em, "$1$gamma_hat"))
  }
  if (method %in% c("A", "G")) {
    or <- spec$or_spec
    add("beta1", NA, wm$terminal_or[[or]], TRUE,
        paste0("or_branches$", or, "$terminal$beta1_hat"))
    for (k in 1:4) add(
      paste0("beta0_target", k), k, wm$early_or[[or]], FALSE,
      paste0("or_branches$", or, "$early$", k, "$beta0_hat")
    )
  }
  for (k in 1:4) add("Psi", k, paste0("target", k), FALSE,
                      paste0("target_equation$", k))
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  attr(out, "method") <- method
  attr(out, "spec") <- spec
  attr(out, "psi_indices") <- which(out$block_name == "Psi")
  out
}

two_occasion_registry_indices <- function(registry, block_name,
                                     target_id = NULL) {
  take <- registry$block_name == block_name
  if (!is.null(target_id)) take <- take & registry$target_id == target_id
  registry$parameter_index[take]
}

parse_two_occasion_theta <- function(theta, registry) {
  if (length(theta) != nrow(registry)) stop("theta/registry mismatch",
                                            call. = FALSE)
  get <- function(block) {
    idx <- two_occasion_registry_indices(registry, block)
    if (!length(idx)) return(NULL)
    structure(as.numeric(theta[idx]), names = registry$feature_name[idx])
  }
  list(
    gamma0 = get("gamma0"), gamma1 = get("gamma1"), beta1 = get("beta1"),
    beta0 = stats::setNames(lapply(1:4, function(k) get(paste0("beta0_target", k))),
                     as.character(1:4)),
    Psi = stats::setNames(vapply(1:4, function(k) {
      idx <- two_occasion_registry_indices(registry, "Psi", k)
      as.numeric(theta[idx])
    }, numeric(1L)), as.character(1:4))
  )
}

assemble_two_occasion_theta <- function(method, specification,
                                          nuisance_representation,
                                          Psi, config) {
  registry <- two_occasion_parameter_registry(method, specification, config)
  spec <- attr(registry, "spec")
  theta <- numeric(nrow(registry))
  put <- function(block, value) {
    idx <- two_occasion_registry_indices(registry, block)
    if (!identical(names(value), registry$feature_name[idx]))
      stop("Coefficient feature mismatch for ", block, call. = FALSE)
    theta[idx] <<- as.numeric(value)
  }
  if (method %in% c("A", "P")) {
    put("gamma0", nuisance_representation$em_branches[[spec$em_spec]]$`0`$gamma_hat)
    put("gamma1", nuisance_representation$em_branches[[spec$em_spec]]$`1`$gamma_hat)
  }
  if (method %in% c("A", "G")) {
    branch <- nuisance_representation$or_branches[[spec$or_spec]]
    put("beta1", branch$terminal$beta1_hat)
    for (k in 1:4) put(paste0("beta0_target", k),
                        branch$early[[as.character(k)]]$beta0_hat)
  }
  theta[registry$block_name == "Psi"] <- as.numeric(Psi)
  names(theta) <- registry$parameter_name
  list(theta = theta, registry = registry, spec = spec)
}

validate_two_occasion_registry <- function(registry) {
  shared_terminal <- sum(!duplicated(registry$block_name) &
                           registry$block_name == "beta1")
  ok <- identical(registry$parameter_index, seq_len(nrow(registry))) &&
    !anyDuplicated(registry$parameter_name) &&
    !anyDuplicated(registry$parameter_index) &&
    (sum(registry$block_name == "beta1") == 0L || shared_terminal == 1L)
  list(pass = ok, dimension = nrow(registry),
       shared_terminal_blocks = shared_terminal,
       psi_dimension = sum(registry$block_name == "Psi"))
}

resolve_three_occasion_specification <- function(method,specification,models) {
  method <- match.arg(method,c("A","G","P"))
  if (method=="A") {
    specification <- match.arg(specification,models$S_mapping$S_id)
    z <- models$S_mapping[models$S_mapping$S_id==specification,,drop=FALSE]
    return(list(label=specification,S_id=specification,
                or_spec=z$or_spec[[1L]],em_spec=z$em_spec[[1L]]))
  }
  specification <- match.arg(specification,c("full","reduced"))
  list(label=specification,S_id=NA_character_,
       or_spec=if(method=="G") specification else NA_character_,
       em_spec=if(method=="P") specification else NA_character_)
}

three_occasion_parameter_registry <- function(method,specification,models) {
  spec <- resolve_three_occasion_specification(method,specification,models)
  rows <- list()
  add <- function(block,occasion,target,features,shared,source) {
    offset <- sum(vapply(rows,nrow,integer(1L)))+1L
    prefix <- if(block=="Psi") paste0("Psi",target) else block
    rows[[length(rows)+1L]] <<- data.frame(
      parameter_index=offset+seq_along(features)-1L,method=method,
      specification=spec$label,block_name=block,
      occasion=if(is.na(occasion)) NA_integer_ else as.integer(occasion),
      target_id=if(is.na(target)) NA_integer_ else as.integer(target),
      offset=offset,dimension=length(features),shared=as.logical(shared),
      scope=if(shared)"shared" else "target-specific",
      source_fit_object=source,feature_name=features,
      parameter_name=if(block=="Psi")prefix else paste0(prefix,"::",features),
      stringsAsFactors=FALSE)
  }
  if(method%in%c("A","P")) for(t in 0:2) add(
    paste0("gamma",t),t,NA,
    models$exposure_mechanism[[as.character(t)]][[spec$em_spec]],TRUE,
    paste0("em_branches$",spec$em_spec,"$",t,"$gamma_hat"))
  if(method%in%c("A","G")) {
    add("beta2",2,NA,models$terminal_or[[spec$or_spec]],TRUE,
        paste0("or_branches$",spec$or_spec,"$beta2$beta_hat"))
    for(k in 1:4) {
      add(paste0("beta1_target",k),1,k,models$middle_or[[spec$or_spec]],FALSE,
          paste0("or_branches$",spec$or_spec,"$beta1$",k,"$beta_hat"))
      add(paste0("beta0_target",k),0,k,models$early_or[[spec$or_spec]],FALSE,
          paste0("or_branches$",spec$or_spec,"$beta0$",k,"$beta_hat"))
    }
  }
  for(k in 1:4) add("Psi",NA,k,paste0("target",k),FALSE,
                    paste0("target_equation$",k))
  out <- do.call(rbind,rows); rownames(out)<-NULL
  attr(out,"method")<-method; attr(out,"spec")<-spec
  attr(out,"psi_indices")<-which(out$block_name=="Psi")
  out
}

three_occasion_registry_indices <- function(registry,block,target_id=NULL) {
  take <- registry$block_name==block
  if(!is.null(target_id)) take <- take & registry$target_id==target_id
  registry$parameter_index[take]
}

parse_three_occasion_theta <- function(theta,registry) {
  get <- function(block) {i<-three_occasion_registry_indices(registry,block);if(!length(i))return(NULL)
    structure(as.numeric(theta[i]),names=registry$feature_name[i])}
  list(gamma0=get("gamma0"),gamma1=get("gamma1"),gamma2=get("gamma2"),
    beta2=get("beta2"),
    beta1=stats::setNames(lapply(1:4,function(k)get(paste0("beta1_target",k))),1:4),
    beta0=stats::setNames(lapply(1:4,function(k)get(paste0("beta0_target",k))),1:4),
    Psi=stats::setNames(vapply(1:4,function(k)as.numeric(theta[
      three_occasion_registry_indices(registry,"Psi",k)]),numeric(1L)),1:4))
}

assemble_three_occasion_theta <- function(method,specification,nuisance_rep,Psi,models) {
  registry <- three_occasion_parameter_registry(method,specification,models)
  spec <- attr(registry,"spec"); theta<-numeric(nrow(registry))
  put <- function(block,value){i<-three_occasion_registry_indices(registry,block)
    if(!identical(names(value),registry$feature_name[i]))stop("T2 coefficient mismatch: ",block)
    theta[i]<<-as.numeric(value)}
  if(method%in%c("A","P")) for(t in 0:2) put(paste0("gamma",t),
    nuisance_rep$em_branches[[spec$em_spec]][[as.character(t)]]$gamma_hat)
  if(method%in%c("A","G")) {
    b<-nuisance_rep$or_branches[[spec$or_spec]]; put("beta2",b$beta2$beta_hat)
    for(k in 1:4){put(paste0("beta1_target",k),b$beta1[[as.character(k)]]$beta_hat)
      put(paste0("beta0_target",k),b$beta0[[as.character(k)]]$beta_hat)}
  }
  theta[registry$block_name=="Psi"]<-Psi;names(theta)<-registry$parameter_name
  list(theta=theta,registry=registry,spec=spec)
}

validate_three_occasion_registry <- function(registry) {
  method<-unique(registry$method);spec<-unique(registry$specification)
  expected<-switch(method,A=switch(spec,S1=96L,S2=91L,S3=84L,S4=79L),
    G=if(spec=="full")78L else 66L,P=if(spec=="full")22L else 17L)
  beta2_blocks<-length(unique(registry$block_name[registry$block_name=="beta2"]))
  ok<-identical(registry$parameter_index,seq_len(nrow(registry)))&&
    !anyDuplicated(registry$parameter_name)&&nrow(registry)==expected&&
    (method=="P"||beta2_blocks==1L)&&
    (method=="P"||sum(grepl("^beta1_target",unique(registry$block_name)))==4L)&&
    (method=="P"||sum(grepl("^beta0_target",unique(registry$block_name)))==4L)
  list(pass=ok,dimension=nrow(registry),expected=expected,
       shared_beta2_blocks=beta2_blocks,psi_dimension=sum(registry$block_name=="Psi"))
}

evaluate_two_occasion_scores <- function(theta, method, specification,
                                   representation_data, neighbors, targets,
                                   states, registry, config) {
  spec <- resolve_method_specification(method, specification, config)
  parsed <- parse_two_occasion_theta(theta, registry)
  data <- representation_data
  N <- nrow(data)
  raw <- matrix(0, N, nrow(registry),
                dimnames = list(as.character(data$node_id),
                                registry$parameter_name))
  parts <- two_occasion_point_parts(
    method, parsed, data, neighbors, targets, states, spec,
    config$working_models)
  if (method %in% c("A", "P")) {
    p <- parts$probability_common
    raw[, two_occasion_registry_indices(registry, "gamma0")] <-
      unit_composite_score(
        parsed$gamma0, p$x0, data$A0, data$K0, neighbors[["0"]])
    raw[, two_occasion_registry_indices(registry, "gamma1")] <-
      unit_composite_score(
        parsed$gamma1, p$x1, data$A1, data$K1, neighbors[["1"]])
  }
  if (method %in% c("A", "G")) {
    rec1 <- parts$targets[["1"]]$recursion
    raw[, two_occasion_registry_indices(registry, "beta1")] <-
      rec1$x1_observed *
      (data$Y - as.numeric(rec1$x1_observed %*% parsed$beta1))
    for (k in 1:4) {
      rec <- parts$targets[[as.character(k)]]$recursion
      raw[, two_occasion_registry_indices(registry, paste0("beta0_target", k))] <-
        rec$x0_observed * (rec$R1 - rec$m0_observed)
    }
  }
  for (k in 1:4) raw[, two_occasion_registry_indices(registry, "Psi", k)] <-
    parts$targets[[as.character(k)]]$a - parsed$Psi[[as.character(k)]]
  official <- data$omega * raw
  list(theta = theta, parsed_theta = parsed, registry = registry,
       method = method, specification = spec$label, spec = spec,
       raw_score_matrix = raw, score_matrix = official, parts = parts,
       omega = data$omega,
       nonfocal_exact_zero = all(official[!data$is_focal,, drop = FALSE] == 0),
       probability_truncated = FALSE, weight_truncated = FALSE,
       weight_normalized = FALSE)
}

evaluate_three_occasion_scores <- function(theta,method,specification,representation,
                                      targets,states,registry,config) {
  models<-config$working_models;spec<-resolve_three_occasion_specification(method,specification,models)
  parsed<-parse_three_occasion_theta(theta,registry);d<-representation$data;N<-nrow(d)
  raw<-matrix(0,N,nrow(registry),dimnames=list(as.character(d$node_id),
                                               registry$parameter_name))
  parts<-three_occasion_point_parts(method,parsed,representation,targets,states,spec,models)
  if(method%in%c("A","P")) for(t in 0:2){block<-paste0("gamma",t)
    pt<-parts$common_probability[[paste0("t",t)]]
    raw[,three_occasion_registry_indices(registry,block)]<-unit_composite_score(
      parsed[[block]],pt$x,d[[paste0("A",t)]],d[[paste0("K",t)]],
      representation$neighbors[[as.character(t)]])}
  if(method%in%c("A","G")){
    rec1<-parts$targets[["1"]]$recursion
    raw[,three_occasion_registry_indices(registry,"beta2")]<-rec1$x2_observed*
      (d$Y-as.numeric(rec1$x2_observed%*%parsed$beta2))
    for(k in 1:4){rec<-parts$targets[[as.character(k)]]$recursion
      raw[,three_occasion_registry_indices(registry,paste0("beta1_target",k))]<-
        rec$x1_observed*(rec$R2-rec$m1_observed)
      raw[,three_occasion_registry_indices(registry,paste0("beta0_target",k))]<-
        rec$x0_observed*(rec$R1-rec$m0_observed)}
  }
  for(k in 1:4) raw[,three_occasion_registry_indices(registry,"Psi",k)]<-
    parts$targets[[as.character(k)]]$a-parsed$Psi[[as.character(k)]]
  official<-d$omega*raw
  list(theta=theta,parsed_theta=parsed,registry=registry,method=method,
    specification=spec$label,spec=spec,raw_score_matrix=raw,
    score_matrix=official,parts=parts,omega=d$omega,
    nonfocal_exact_zero=all(official[!d$is_focal,,drop=FALSE]==0),
    probability_truncated=FALSE,weight_truncated=FALSE,weight_normalized=FALSE)
}

score_outer_product <- function(x, y = x) tcrossprod(as.numeric(x), as.numeric(y))

local_score_hessian <- function(gamma, design_matrix,
                                                treatment, peer_count,
                                                neighbors) {
  N <- nrow(design_matrix)
  p_dim <- ncol(design_matrix)
  if (length(gamma) != p_dim || length(treatment) != N ||
      length(peer_count) != N || !identical(dim(neighbors), c(N, 2L)))
    stop("Local Hessian input dimension mismatch", call. = FALSE)
  p <- individual_treatment_probability(design_matrix, gamma)
  out <- array(0, dim = c(N, p_dim, p_dim),
               dimnames = list(as.character(seq_len(N)), colnames(design_matrix),
                               colnames(design_matrix)))
  for (i in seq_len(N)) {
    j1 <- neighbors[i, 1L]
    j2 <- neighbors[i, 2L]
    pi <- p[[i]]; p1 <- p[[j1]]; p2 <- p[[j2]]
    vi <- pi * (1 - pi); v1 <- p1 * (1 - p1); v2 <- p2 * (1 - p2)
    xi <- design_matrix[i, ]; x1 <- design_matrix[j1, ]; x2 <- design_matrix[j2, ]
    h <- -vi * score_outer_product(xi)
    k <- peer_count[[i]]
    if (k == 0L || k == 2L) {
      h <- h - v1 * score_outer_product(x1) - v2 * score_outer_product(x2)
    } else if (k == 1L) {
      b1 <- p1 + p2 - 2 * p1 * p2
      db <- v1 * (1 - 2 * p2) * x1 + v2 * (1 - 2 * p1) * x2
      d2b <- v1 * (1 - 2 * p1) * (1 - 2 * p2) * score_outer_product(x1) +
        v2 * (1 - 2 * p2) * (1 - 2 * p1) * score_outer_product(x2) -
        2 * v1 * v2 * (score_outer_product(x1, x2) + score_outer_product(x2, x1))
      h <- h + d2b / b1 - score_outer_product(db) / b1^2
    } else stop("peer_count must be 0, 1, or 2", call. = FALSE)
    out[i,, ] <- h
  }
  out
}

weighted_hessian_mean <- function(hessian, omega) {
  apply(hessian * omega, c(2L, 3L), sum) / length(omega)
}

weighted_crossprod_mean <- function(x, y, omega) {
  crossprod(x, omega * y) / nrow(x)
}

two_occasion_analytic_jacobian <- function(evaluation, representation_data,
                                             neighbors, targets, states,
                                             config) {
  method <- evaluation$method
  registry <- evaluation$registry
  parsed <- evaluation$parsed_theta
  data <- representation_data
  omega <- data$omega
  N <- nrow(data)
  J <- matrix(0, nrow(registry), nrow(registry),
              dimnames = list(registry$parameter_name,
                              registry$parameter_name))
  g0 <- g1 <- NULL
  if (method %in% c("A", "P")) {
    common <- evaluation$parts$probability_common
    i0 <- two_occasion_registry_indices(registry, "gamma0")
    i1 <- two_occasion_registry_indices(registry, "gamma1")
    h0 <- local_score_hessian(
      parsed$gamma0, common$x0, data$A0, data$K0, neighbors[["0"]])
    h1 <- local_score_hessian(
      parsed$gamma1, common$x1, data$A1, data$K1, neighbors[["1"]])
    J[i0, i0] <- -weighted_hessian_mean(h0, omega)
    J[i1, i1] <- -weighted_hessian_mean(h1, omega)
    g0 <- unit_composite_score(
      parsed$gamma0, common$x0, data$A0, data$K0, neighbors[["0"]])
    g1 <- unit_composite_score(
      parsed$gamma1, common$x1, data$A1, data$K1, neighbors[["1"]])
  }
  if (method %in% c("A", "G")) {
    ib1 <- two_occasion_registry_indices(registry, "beta1")
    x1 <- evaluation$parts$targets[["1"]]$recursion$x1_observed
    J[ib1, ib1] <- weighted_crossprod_mean(x1, x1, omega)
    for (k in 1:4) {
      rec <- evaluation$parts$targets[[as.character(k)]]$recursion
      ib0 <- two_occasion_registry_indices(registry, paste0("beta0_target", k))
      J[ib0, ib0] <- weighted_crossprod_mean(
        rec$x0_observed, rec$x0_observed, omega)
      bar_x1 <- two_occasion_bar_matrix(rec$x1_candidates, rec$q1)
      J[ib0, ib1] <- -weighted_crossprod_mean(
        rec$x0_observed, bar_x1, omega)
    }
  }
  for (k in 1:4) {
    ip <- two_occasion_registry_indices(registry, "Psi", k)
    part <- evaluation$parts$targets[[as.character(k)]]
    if (method == "A") {
      prob <- part$probability; rec <- part$recursion
      bar_x1 <- two_occasion_bar_matrix(rec$x1_candidates, rec$q1)
      bar_x0 <- two_occasion_bar_matrix(rec$x0_candidates, rec$q0)
      e0 <- rec$R1 - rec$m0_observed
      e1 <- data$Y - rec$m1_observed
      derivatives <- list(
        gamma0 = -g0 * (prob$W0 * e0 + prob$W1 * e1),
        gamma1 = -g1 * (prob$W1 * e1),
        beta1 = prob$W0 * bar_x1 - prob$W1 * rec$x1_observed,
        beta0 = bar_x0 - prob$W0 * rec$x0_observed)
      for (nm in c("gamma0", "gamma1", "beta1")) {
        idx <- two_occasion_registry_indices(registry, nm)
        J[ip, idx] <- -colSums(omega * derivatives[[nm]]) / N
      }
      ib0 <- two_occasion_registry_indices(registry, paste0("beta0_target", k))
      J[ip, ib0] <- -colSums(omega * derivatives$beta0) / N
    } else if (method == "G") {
      rec <- part$recursion
      bar_x0 <- two_occasion_bar_matrix(rec$x0_candidates, rec$q0)
      ib0 <- two_occasion_registry_indices(registry, paste0("beta0_target", k))
      J[ip, ib0] <- -colSums(omega * bar_x0) / N
      # No direct beta1 derivative; its effect propagates through the
      # beta0-score/beta1 bread block in the full linear solve.
    } else {
      prob <- part$probability
      d0 <- -g0 * (prob$W1 * data$Y)
      d1 <- -g1 * (prob$W1 * data$Y)
      J[ip, two_occasion_registry_indices(registry, "gamma0")] <-
        -colSums(omega * d0) / N
      J[ip, two_occasion_registry_indices(registry, "gamma1")] <-
        -colSums(omega * d1) / N
    }
    J[ip, ip] <- sum(omega) / N
  }
  list(J = J, convention = "negative derivative of mean node score",
       method = method, registry = registry,
       min_singular_value = min(svd(J, nu = 0, nv = 0)$d))
}

three_occasion_analytic_jacobian <- function(evaluation,representation,
                                                targets,states,config) {
  method<-evaluation$method;registry<-evaluation$registry
  parsed<-evaluation$parsed_theta;d<-representation$data;N<-nrow(d);omega<-d$omega
  J<-matrix(0,nrow(registry),nrow(registry),
            dimnames=list(registry$parameter_name,registry$parameter_name))
  gscore<-vector("list",3L)
  if(method%in%c("A","P")) for(t in 0:2){block<-paste0("gamma",t)
    idx<-three_occasion_registry_indices(registry,block)
    pt<-evaluation$parts$common_probability[[paste0("t",t)]]
    h<-local_score_hessian(parsed[[block]],pt$x,
      d[[paste0("A",t)]],d[[paste0("K",t)]],
      representation$neighbors[[as.character(t)]])
    J[idx,idx]<- -weighted_hessian_mean(h,omega)
    gscore[[t+1L]]<-unit_composite_score(parsed[[block]],pt$x,
      d[[paste0("A",t)]],d[[paste0("K",t)]],
      representation$neighbors[[as.character(t)]])}
  if(method%in%c("A","G")){
    i2<-three_occasion_registry_indices(registry,"beta2")
    x2<-evaluation$parts$targets[["1"]]$recursion$x2_observed
    J[i2,i2]<-weighted_crossprod_mean(x2,x2,omega)
    for(k in 1:4){rec<-evaluation$parts$targets[[as.character(k)]]$recursion
      i1<-three_occasion_registry_indices(registry,paste0("beta1_target",k))
      i0<-three_occasion_registry_indices(registry,paste0("beta0_target",k))
      bar2<-three_occasion_bar_matrix(rec$x2_candidates,rec$q2)
      bar1<-three_occasion_bar_matrix(rec$x1_candidates,rec$q1)
      J[i1,i1]<-weighted_crossprod_mean(rec$x1_observed,rec$x1_observed,omega)
      J[i1,i2]<- -weighted_crossprod_mean(rec$x1_observed,bar2,omega)
      J[i0,i0]<-weighted_crossprod_mean(rec$x0_observed,rec$x0_observed,omega)
      J[i0,i1]<- -weighted_crossprod_mean(rec$x0_observed,bar1,omega)}
  }
  for(k in 1:4){ip<-three_occasion_registry_indices(registry,"Psi",k)
    part<-evaluation$parts$targets[[as.character(k)]]
    if(method=="A"){
      rec<-part$recursion;prob<-part$probability
      bar2<-three_occasion_bar_matrix(rec$x2_candidates,rec$q2)
      bar1<-three_occasion_bar_matrix(rec$x1_candidates,rec$q1)
      bar0<-three_occasion_bar_matrix(rec$x0_candidates,rec$q0)
      e0<-rec$R1-rec$m0_observed;e1<-rec$R2-rec$m1_observed;e2<-d$Y-rec$m2_observed
      dg<-list(-gscore[[1]]*(prob$W0*e0+prob$W1*e1+prob$W2*e2),
               -gscore[[2]]*(prob$W1*e1+prob$W2*e2),
               -gscore[[3]]*(prob$W2*e2))
      for(t in 0:2){idx<-three_occasion_registry_indices(registry,paste0("gamma",t))
        J[ip,idx]<- -colSums(omega*dg[[t+1L]])/N}
      db2<-prob$W1*bar2-prob$W2*rec$x2_observed
      db1<-prob$W0*bar1-prob$W1*rec$x1_observed
      db0<-bar0-prob$W0*rec$x0_observed
      J[ip,three_occasion_registry_indices(registry,"beta2")]<- -colSums(omega*db2)/N
      J[ip,three_occasion_registry_indices(registry,paste0("beta1_target",k))]<-
        -colSums(omega*db1)/N
      J[ip,three_occasion_registry_indices(registry,paste0("beta0_target",k))]<-
        -colSums(omega*db0)/N
    } else if(method=="G"){
      rec<-part$recursion;bar0<-three_occasion_bar_matrix(rec$x0_candidates,rec$q0)
      J[ip,three_occasion_registry_indices(registry,paste0("beta0_target",k))]<-
        -colSums(omega*bar0)/N
    } else {
      prob<-part$probability
      for(t in 0:2){idx<-three_occasion_registry_indices(registry,paste0("gamma",t))
        deriv<- -gscore[[t+1L]]*(prob$W2*d$Y)
        J[ip,idx]<- -colSums(omega*deriv)/N}
    }
    J[ip,ip]<-sum(omega)/N
  }
  list(J=J,method=method,registry=registry,
       convention="negative derivative of mean node score",
       min_singular_value=min(svd(J,nu=0,nv=0)$d))
}

# Assemble the fitted parameter system and its analytic derivative.
# Finite estimates and score diagnostics do not establish valid inference.
build_estimating_system <- function(method, specification, representation, config,
                                    em_branches = NULL, or_branches = NULL) {
  point <- estimate_policy_means(method, specification, representation, config,
                                 em_branches, or_branches)
  method <- point$method
  nuisance <- list(em_branches = em_branches, or_branches = or_branches)
  states <- config$local_states
  if (config$T == 1L) {
    targets <- config$targets[, c("target_id", "a0", "a1", "alpha"), drop = FALSE]
    z <- assemble_two_occasion_theta(method, specification, nuisance,
                                      point$Psi_hat, config)
    if (!isTRUE(validate_two_occasion_registry(z$registry)$pass)) {
      stop("Invalid parameter registry.", call. = FALSE)
    }
    evaluation <- evaluate_two_occasion_scores(z$theta, method, specification,
      representation$data, representation$neighbors, targets, states, z$registry, config)
    analytic <- two_occasion_analytic_jacobian(evaluation, representation$data,
      representation$neighbors, targets, states, config)
  } else {
    targets <- config$targets
    z <- assemble_three_occasion_theta(method, specification, nuisance,
                                        point$Psi_hat, config$working_models)
    if (!isTRUE(validate_three_occasion_registry(z$registry)$pass)) {
      stop("Invalid parameter registry.", call. = FALSE)
    }
    evaluation <- evaluate_three_occasion_scores(z$theta, method, specification,
      representation, targets, states, z$registry, config)
    analytic <- three_occasion_analytic_jacobian(evaluation, representation,
      targets, states, config)
  }
  system <- list(method = method, specification = specification,
                 representation = representation$representation,
                 theta_hat = z$theta, Psi_hat = point$Psi_hat,
                 registry = z$registry, evaluation = evaluation, spec = z$spec)
  list(system = system, jacobian = analytic)
}
