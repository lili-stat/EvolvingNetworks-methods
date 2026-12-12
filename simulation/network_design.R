# Fixed network designs for the longitudinal simulation examples.
# Constructs balanced focal populations and updated and frozen neighborhoods.
# RNG settings and the stored seed are restored after design generation.

with_design_rng <- function(seed, rng, fun) {
  old_kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)

  on.exit({
    do.call(RNGkind, list(kind = old_kind[[1L]], normal.kind = old_kind[[2L]],
                          sample.kind = old_kind[[3L]]))
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)

  RNGkind(kind = rng$kind, normal.kind = rng$normal.kind,
          sample.kind = rng$sample.kind)
  set.seed(as.integer(seed))
  fun()
}

design_seed_row <- function(N, config) {
  row <- config$design_seeds[config$design_seeds$N == as.integer(N), , drop = FALSE]
  if (nrow(row) != 1L) stop("No unique design seed row for N=", N, call. = FALSE)
  row
}

build_base_node_design <- function(N, config) {
  N <- as.integer(N)
  if (length(N) != 1L || is.na(N) || N %% 2L != 0L) {
    stop("N must be one positive even integer", call. = FALSE)
  }
  scenario_rows <- config$main_scenarios[config$main_scenarios$N == N, , drop = FALSE]
  if (!nrow(scenario_rows)) stop("N is not included in the configuration", call. = FALSE)
  n <- unique(scenario_rows$n)
  if (length(n) != 1L || n %% 2L != 0L) stop("The focal population size must be even", call. = FALSE)
  seed_row <- design_seed_row(N, config)

  with_design_rng(seed_row$base_design_seed, config$rng, function() {
    node_id <- seq_len(N)
    # Balance node types and select focal units within each type.
    plus_ids <- sample(node_id, size = N %/% 2L, replace = FALSE)
    c_value <- rep.int(-1L, N)
    c_value[plus_ids] <- 1L
    focal <- rep.int(FALSE, N)
    focal_per_type <- n %/% 2L
    for (type_value in c(-1L, 1L)) {
      candidates <- node_id[c_value == type_value]
      focal[sample(candidates, size = focal_per_type, replace = FALSE)] <- TRUE
    }
    data.frame(
      node_id = as.integer(node_id),
      c = as.integer(c_value),
      is_focal = focal,
      omega = as.numeric((N / n) * focal),
      stringsAsFactors = FALSE
    )
  })
}

build_turnover_flags <- function(base_nodes, eta, config) {
  eta <- as.numeric(eta)
  if (length(eta) != 1L || !eta %in% c(0, 0.5, 1)) {
    stop("eta must be one of 0, 0.5, 1", call. = FALSE)
  }
  N <- nrow(base_nodes)
  if (!identical(base_nodes$node_id, as.integer(seq_len(N)))) {
    stop("base_nodes must be in explicit node_id order 1,...,N", call. = FALSE)
  }
  if (eta == 0) return(rep.int(0L, N))
  if (eta == 1) return(rep.int(1L, N))

  seed_row <- design_seed_row(N, config)
  with_design_rng(seed_row$turnover_seed, config$rng, function() {
    selected <- rep.int(FALSE, N)
    # Select half of the focal units within each type.
    total_nonfocal_needed <- N %/% 2L - sum(base_nodes$is_focal) %/% 2L
    neg_nonfocal_count <- floor(sum(base_nodes$c == -1L & !base_nodes$is_focal) / 2)
    pos_nonfocal_count <- total_nonfocal_needed - neg_nonfocal_count

    for (type_value in c(-1L, 1L)) {
      focal_ids <- base_nodes$node_id[base_nodes$c == type_value & base_nodes$is_focal]
      selected[sample(focal_ids, length(focal_ids) %/% 2L, replace = FALSE)] <- TRUE
    }
    for (type_value in c(-1L, 1L)) {
      nonfocal_ids <- base_nodes$node_id[base_nodes$c == type_value & !base_nodes$is_focal]
      count <- if (type_value == -1L) neg_nonfocal_count else pos_nonfocal_count
      if (count > 0L) selected[sample(nonfocal_ids, count, replace = FALSE)] <- TRUE
    }
    as.integer(selected)
  })
}

wrap_node_id <- function(j, N) as.integer(1L + ((as.integer(j) - 1L) %% as.integer(N)))

build_network_indices <- function(node_table) {
  N <- nrow(node_table)
  if (!identical(node_table$node_id, as.integer(seq_len(N)))) {
    stop("node_table rows must correspond exactly to node_id 1,...,N", call. = FALSE)
  }
  if (!is.integer(node_table$Rnet) || any(!node_table$Rnet %in% 0:1)) {
    stop("Rnet must be an integer 0/1 field", call. = FALSE)
  }
  i <- node_table$node_id
  N0 <- cbind(
    neighbor_1 = wrap_node_id(i + 1L, N),
    neighbor_2 = wrap_node_id(i + 2L, N)
  )
  N1 <- cbind(
    neighbor_1 = wrap_node_id(i + 1L, N),
    neighbor_2 = wrap_node_id(i + 2L + node_table$Rnet, N)
  )
  storage.mode(N0) <- "integer"
  storage.mode(N1) <- "integer"
  rownames(N0) <- as.character(i)
  rownames(N1) <- as.character(i)
  list(N0 = N0, N1 = N1)
}

edges_from_neighbors <- function(representation, time, neighbors) {
  N <- nrow(neighbors)
  data.frame(
    representation = rep.int(as.character(representation), 2L * N),
    time = rep.int(as.integer(time), 2L * N),
    source = as.integer(rep(seq_len(N), each = 2L)),
    target = as.integer(as.vector(t(neighbors))),
    stringsAsFactors = FALSE
  )
}

build_two_occasion_design <- function(N, eta, config) {
  N <- as.integer(N)
  eta <- as.numeric(eta)
  row <- config$main_scenarios[
    config$main_scenarios$N == N & config$main_scenarios$eta == eta, , drop = FALSE
  ]
  if (nrow(row) != 1L) stop("The design setting must be unique", call. = FALSE)
  seeds <- design_seed_row(N, config)

  nodes <- build_base_node_design(N, config)
  nodes$Rnet <- build_turnover_flags(nodes, eta, config)
  nodes <- nodes[, c("node_id", "c", "is_focal", "Rnet", "omega")]
  indices <- build_network_indices(nodes)
  updated <- list(`0` = indices$N0, `1` = indices$N1)
  frozen <- list(`0` = indices$N0, `1` = indices$N0)
  edges <- do.call(rbind, list(
    edges_from_neighbors("updated", 0L, updated[["0"]]),
    edges_from_neighbors("updated", 1L, updated[["1"]]),
    edges_from_neighbors("frozen", 0L, frozen[["0"]]),
    edges_from_neighbors("frozen", 1L, frozen[["1"]])
  ))
  rownames(edges) <- NULL

  # Use the union of updated neighborhoods across treatment occasions.
  peer_union <- lapply(seq_len(N), function(i) {
    sort(unique(as.integer(c(indices$N0[i, ], indices$N1[i, ]))))
  })
  names(peer_union) <- as.character(seq_len(N))
  intersection_size <- as.integer(vapply(seq_len(N), function(i) {
    length(intersect(indices$N0[i, ], indices$N1[i, ]))
  }, integer(1L)))
  union_size <- as.integer(lengths(peer_union))
  turnover <- 1 - intersection_size / union_size
  turnover_table <- data.frame(
    node_id = as.integer(seq_len(N)),
    intersection_size = intersection_size,
    union_size = union_size,
    turnover = as.numeric(turnover),
    stringsAsFactors = FALSE
  )

  list(
    metadata = list(
      scenario_id = row$scenario_id[[1L]], N = N, n = as.integer(row$n[[1L]]),
      eta = eta, h = row$h[[1L]], dgp_network = row$network_dgp[[1L]],
      schema_version = config$schema_version,
      config_version = config$config_version,
      target_registry_id = config$registry_ids$targets,
      contrast_registry_id = config$registry_ids$contrasts,
      state_registry_id = config$registry_ids$local_states,
      base_design_seed = as.integer(seeds$base_design_seed[[1L]]),
      turnover_seed = as.integer(seeds$turnover_seed[[1L]]),
      rng = config$rng,
      edge_orientation = "row/source nominates column/target",
      peer_order_rule = config$fixed_design$peer_order_rule,
      fixed_across_replications = TRUE,
      h_invariant = TRUE
    ),
    nodes = nodes,
    N0 = indices$N0,
    N1 = indices$N1,
    neighbors = list(updated = updated, frozen = frozen),
    edges = edges,
    peer_union = peer_union,
    turnover = turnover_table
  )
}

assert_two_occasion_design <- function(design) {
  required <- c("metadata", "nodes", "N0", "N1", "neighbors", "edges",
                "peer_union", "turnover")
  missing <- setdiff(required, names(design))
  if (length(missing)) stop("Design is missing fields: ", paste(missing, collapse = ", "),
                            call. = FALSE)
  N <- design$metadata$N
  if (!identical(design$nodes$node_id, as.integer(seq_len(N)))) {
    stop("Design node_id order is invalid", call. = FALSE)
  }
  if (!identical(dim(design$N0), c(N, 2L)) ||
      !identical(dim(design$N1), c(N, 2L))) {
    stop("Design neighbor-index dimensions are invalid", call. = FALSE)
  }
  invisible(TRUE)
}

extend_three_occasion_design <- function(main_design) {
  N <- as.integer(main_design$metadata$N)
  if (N != 500L || main_design$metadata$scenario_id != "N0500_eta050")
    stop("The T = 2 example requires N = 500 and eta = 0.5.", call. = FALSE)
  i <- seq_len(N)
  # Extend the same node design to the third treatment occasion.
  N2 <- cbind(wrap_node_id(i + 1L, N),
              wrap_node_id(i + 2L + 2L * main_design$nodes$Rnet, N))
  storage.mode(N2) <- "integer"
  dimnames(N2) <- list(as.character(i), c("peer_1", "peer_2"))
  peer_union <- lapply(i, function(z) sort(unique(as.integer(c(
    main_design$N0[z, ], main_design$N1[z, ], N2[z, ])))))
  names(peer_union) <- as.character(i)
  edge <- function(neighbor, time, representation) data.frame(
    representation = representation, time = as.integer(time),
    source = rep(i, each = 2L), target = as.integer(t(neighbor)),
    stringsAsFactors = FALSE)
  edges <- rbind(edge(main_design$N0, 0L, "updated"),
                 edge(main_design$N1, 1L, "updated"),
                 edge(N2, 2L, "updated"),
                 edge(main_design$N0, 0L, "frozen"),
                 edge(main_design$N0, 1L, "frozen"),
                 edge(main_design$N0, 2L, "frozen"))
  out <- list(
    metadata = c(main_design$metadata, list(
      appendix_scenario_id = "T2_N0500_eta050_h1", T = 2L,
      source_design_id = "N0500_eta050",
      N2_rule = "{v_N(i+1),v_N(i+2+2*Rnet_i)}",
      observed_dgp_representation = "updated")),
    nodes = main_design$nodes, N0 = main_design$N0, N1 = main_design$N1,
    N2 = N2,
    neighbors = list(updated = list(`0` = main_design$N0, `1` = main_design$N1,
                                    `2` = N2),
                     frozen = list(`0` = main_design$N0, `1` = main_design$N0,
                                   `2` = main_design$N0)),
    edges = edges, peer_union = peer_union)
  out
}

# Construct the network for the selected number of treatment occasions.
build_network_design <- function(config = simulation_config()) {
  if (!is.list(config) || !is.numeric(config$T) || length(config$T) != 1L ||
      !is.finite(config$T) || !config$T %in% c(1, 2)) {
    stop("Use a configuration from simulation_config().", call. = FALSE)
  }
  row <- config$main_scenarios
  if (!is.data.frame(row) || nrow(row) != 1L ||
      !all(c("N", "eta") %in% names(row))) {
    stop("The configuration must specify one network design.", call. = FALSE)
  }
  design <- build_two_occasion_design(row$N, row$eta, config)
  assert_two_occasion_design(design)
  if (config$T == 2L) design <- extend_three_occasion_design(design)
  design
}
