# Prepare the primary NetHealth Health6 analysis data.
# The common focal sample uses G2/Beer3 and G4/Beer5; the frozen
# representation uses G2 twice. Raw data and individual records stay local.

norm_char <- function(x) {
  y <- as.character(x)
  y[is.na(y)] <- ""
  trimws(y)
}

normalize_case_code <- function(x) {
  y <- norm_char(x)
  sub("^([0-9]+)\\.0$", "\\1", y)
}

n_digits <- function(x) {
  y <- normalize_case_code(x)
  out <- rep(NA_integer_, length(y))
  ok <- grepl("^[0-9]+$", y)
  out[ok] <- nchar(y[ok])
  out
}

parse_wave <- function(x) {
  y <- tolower(norm_char(x))
  out <- suppressWarnings(as.integer(y))

  bad <- is.na(out) & nzchar(y)
  if (any(bad)) {
    m <- regexec(".*(?:wave|w)?\\s*([1-8])\\s*$", y[bad], perl = TRUE)
    rr <- regmatches(y[bad], m)
    parsed <- vapply(
      rr,
      function(z) {
        if (length(z) >= 2L) suppressWarnings(as.integer(z[length(z)]))
        else NA_integer_
      },
      integer(1)
    )
    out[bad] <- parsed
  }

  out[!(out %in% 1:8)] <- NA_integer_
  out
}

safe_read_csv_character <- function(path) {
  if (!file.exists(path)) stop("File does not exist: ", path, call. = FALSE)

  first <- readLines(path, n = 1L, warn = FALSE, encoding = "UTF-8")
  comma_n <- if (length(first)) {
    lengths(regmatches(first, gregexpr(",", first, fixed = TRUE)))
  } else 0L
  semi_n <- if (length(first)) {
    lengths(regmatches(first, gregexpr(";", first, fixed = TRUE)))
  } else 0L

  sep <- if (semi_n > comma_n) ";" else ","

  utils::read.table(
    path,
    header = TRUE,
    sep = sep,
    quote = "\"",
    comment.char = "",
    fill = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    colClasses = "character",
    na.strings = c("", "NA", "NaN"),
    fileEncoding = "UTF-8"
  )
}

decode_study_status <- function(x) {
  y <- tolower(norm_char(x))
  out <- rep(NA_integer_, length(y))

  out[y %in% c("1", "in study", "instudy")] <- 1L
  out[y %in% c(
    "2", "not enrolled - in master file",
    "not enrolled-in master file"
  )] <- 2L
  out[y %in% c(
    "3", "not enrolled - no in master file",
    "not enrolled-no in master file"
  )] <- 3L

  out
}

decode_tier <- function(x) {
  y <- tolower(norm_char(x))
  out <- suppressWarnings(as.integer(y))
  out[grepl("tier\\s*1", y)] <- 1L
  out[grepl("tier\\s*2", y)] <- 2L
  out[grepl("tier\\s*3", y)] <- 3L
  out[!(out %in% 1:3)] <- NA_integer_
  out
}

decode_gender <- function(x) {
  y <- tolower(norm_char(x))
  out <- rep(NA_integer_, length(y))
  out[y %in% c("1", "male")] <- 1L
  out[y %in% c("2", "female")] <- 2L
  out
}

decode_race <- function(x) {
  y <- tolower(norm_char(x))
  out <- suppressWarnings(as.integer(y))

  labels <- c(
    "foreign student" = 1L,
    "latino/a" = 2L,
    "latino" = 2L,
    "african-american" = 3L,
    "african american" = 3L,
    "asian-american" = 4L,
    "asian american" = 4L,
    "white" = 5L,
    "other" = 6L
  )

  for (nm in names(labels)) {
    out[y == nm] <- labels[[nm]]
  }
  out[!(out %in% 1:6)] <- NA_integer_
  out
}

decode_beer <- function(x) {
  y <- tolower(norm_char(x))
  out <- rep(NA_integer_, length(y))

  num <- suppressWarnings(as.integer(y))
  ok_num <- !is.na(num) & num %in% 0:4
  out[ok_num] <- as.integer(num[ok_num] >= 1L)

  out[y == "not at all"] <- 0L
  out[y %in% c(
    "less than 1-2 times a month",
    "1-2 times a month",
    "1-2 times a week",
    "three times a week or more"
  )] <- 1L

  out
}

decode_health <- function(x) {
  y <- tolower(norm_char(x))
  out <- suppressWarnings(as.numeric(y))

  labels <- c(
    "poor" = 1,
    "fair" = 2,
    "good" = 3,
    "excellent" = 4
  )
  for (nm in names(labels)) out[y == nm] <- labels[[nm]]
  out[!(out %in% 1:4)] <- NA_real_
  out
}

decode_friend <- function(x) {
  y <- tolower(norm_char(x))
  out <- rep(NA, length(y))

  out[y %in% c("true", "t", "yes", "y")] <- TRUE
  out[y %in% c("false", "f", "no", "n")] <- FALSE

  # Official codebook numeric coding:
  #   1 = False
  #   2 = True
  out[y == "1"] <- FALSE
  out[y == "2"] <- TRUE

  out
}

apply_supported_factors <- function(df, support_reference) {
  out <- df
  out$gender <- factor(out$gender_raw, levels = support_reference$gender)
  out$race   <- factor(out$race_raw,   levels = support_reference$race)
  out$Tier   <- factor(out$Tier_raw,   levels = support_reference$Tier)

  if (anyNA(out$gender) || anyNA(out$race) || anyNA(out$Tier)) {
    stop("Factor support mismatch while applying deterministic coding.")
  }
  out
}

build_support_reference <- function(df) {
  list(
    gender = sort(unique(df$gender_raw[!is.na(df$gender_raw)])),
    race   = sort(unique(df$race_raw[!is.na(df$race_raw)])),
    Tier   = sort(unique(df$Tier_raw[!is.na(df$Tier_raw)]))
  )
}

build_peer_list <- function(edge_df, wave, eligible_egos) {
  z <- edge_df[edge_df$.__wave == wave, , drop = FALSE]
  sp <- split(z$.__alter, z$.__ego)

  out <- vector("list", length(eligible_egos))
  names(out) <- eligible_egos

  for (i in seq_along(eligible_egos)) {
    ego <- eligible_egos[i]
    vv <- sp[[ego]]
    out[[i]] <- if (is.null(vv)) character(0) else unique(as.character(vv))
  }

  out
}

make_named_map <- function(ids, vals) {
  ok <- !is.na(vals) & nzchar(ids)
  out <- vals[ok]
  names(out) <- ids[ok]
  out
}

local_state <- function(egos, peer_list, treatment_map) {
  n <- length(egos)

  degree <- integer(n)
  complete <- logical(n)
  empty <- logical(n)
  k_treated <- integer(n)
  U <- rep(NA_real_, n)
  missing_peer_N <- integer(n)

  for (i in seq_along(egos)) {
    ego <- egos[i]
    peers <- peer_list[[ego]]
    if (is.null(peers)) peers <- character(0)
    peers <- unique(peers)

    degree[i] <- length(peers)

    if (length(peers) == 0L) {
      complete[i] <- TRUE
      empty[i] <- TRUE
      k_treated[i] <- 0L
      U[i] <- NA_real_
      missing_peer_N[i] <- 0L
    } else {
      got <- peers %in% names(treatment_map)
      missing_peer_N[i] <- sum(!got)
      complete[i] <- all(got)

      if (complete[i]) {
        vals <- as.integer(treatment_map[peers])
        k_treated[i] <- sum(vals)
        U[i] <- mean(vals)
      }
    }
  }

  data.frame(
    ego = egos,
    degree = degree,
    complete = complete,
    empty = empty,
    k_treated = k_treated,
    U = U,
    missing_peer_N = missing_peer_N,
    stringsAsFactors = FALSE
  )
}

# Baseline histories and supported factor levels are defined on each support set.
nethealth_baseline <- function(basic, ids) {
  idx_map <- stats::setNames(seq_len(nrow(basic)), basic$.__id)
  idx <- unname(idx_map[ids])
  if (anyNA(idx)) stop("Unknown participant ID in baseline features.")
  data.frame(
    id = ids,
    gender_raw = basic$.__gender[idx],
    race_raw = basic$.__race[idx],
    Tier_raw = basic$.__tier[idx],
    prior_beer = as.numeric(basic$.__beer2[idx]),
    baseline_outcome = as.numeric(basic$.__health2[idx]),
    stringsAsFactors = FALSE
  )
}

nethealth_history_complete <- function(ids, basic, id_index, beer3_map, occasion) {
  idx <- unname(id_index[ids])
  if (anyNA(idx)) return(rep(FALSE, length(ids)))
  base_ok <-
    !is.na(basic$.__gender[idx]) &
    !is.na(basic$.__race[idx]) &
    !is.na(basic$.__tier[idx]) &
    !is.na(basic$.__beer2[idx]) &
    !is.na(basic$.__health2[idx])
  if (occasion == 0L) return(base_ok)
  base_ok & ids %in% names(beer3_map)
}

nethealth_representation <- function(focal_ids, p0, p1, loc0, loc1,
                                     basic, id_index, beer3_map, beer5_map, y6_map) {
  people0 <- unique(unlist(lapply(focal_ids, function(ego) c(ego, p0[[ego]])),
                           use.names = FALSE))
  people1 <- unique(unlist(lapply(focal_ids, function(ego) c(ego, p1[[ego]])),
                           use.names = FALSE))
  if (!all(nethealth_history_complete(people0, basic, id_index, beer3_map, 0L)) ||
      !all(nethealth_history_complete(people1, basic, id_index, beer3_map, 1L))) {
    stop("Participant history is incomplete on the fixed support set.")
  }
  base0 <- nethealth_baseline(basic, people0)
  support0 <- build_support_reference(base0)
  df0 <- apply_supported_factors(base0, support0)
  base1 <- nethealth_baseline(basic, people1)
  support1 <- build_support_reference(base1)
  df1 <- apply_supported_factors(base1, support1)
  df1$A0 <- as.numeric(beer3_map[df1$id])

  m0 <- match(focal_ids, loc0$ego)
  m1 <- match(focal_ids, loc1$ego)
  if (anyNA(m0) || anyNA(m1) || !all(loc0$complete[m0]) || !all(loc1$complete[m1])) {
    stop("Local treatment records are incomplete.")
  }
  local0 <- lapply(seq_along(focal_ids), function(i) {
    ego <- focal_ids[i]
    peers <- p0[[ego]]
    if (is.null(peers)) peers <- character(0)
    list(focal_id = ego, peer_ids = unique(peers),
         a_focal = as.integer(beer3_map[[ego]]),
         k_peer = as.integer(loc0$k_treated[m0[i]]))
  })
  local1 <- lapply(seq_along(focal_ids), function(i) {
    ego <- focal_ids[i]
    peers <- p1[[ego]]
    if (is.null(peers)) peers <- character(0)
    list(focal_id = ego, peer_ids = unique(peers),
         a_focal = as.integer(beer5_map[[ego]]),
         k_peer = as.integer(loc1$k_treated[m1[i]]))
  })
  or_base <- nethealth_baseline(basic, focal_ids)
  or_support <- build_support_reference(or_base)
  or_df <- apply_supported_factors(or_base, or_support)
  or_df$A0 <- as.numeric(beer3_map[focal_ids])
  or_df$U0_numeric <- ifelse(loc0$empty[m0], 0, loc0$U[m0])
  or_df$E0_empty <- as.integer(loc0$empty[m0])
  or_df$A1 <- as.numeric(beer5_map[focal_ids])
  or_df$U1_numeric <- ifelse(loc1$empty[m1], 0, loc1$U[m1])
  or_df$E1_empty <- as.integer(loc1$empty[m1])
  y <- unname(y6_map[focal_ids])
  if (any(!is.finite(y))) stop("Missing or nonfinite focal outcome.")
  A0_observed <- beer3_map[people0]
  A1_observed <- beer5_map[people1]
  if (anyNA(A0_observed) || anyNA(A1_observed)) stop("Incomplete support-set treatments.")
  list(focal_ids = focal_ids, people0 = people0, people1 = people1,
       peer0 = p0, peer1 = p1, df0 = df0, df1 = df1,
       support0 = support0, support1 = support1, local0 = local0, local1 = local1,
       A0_observed = A0_observed, A1_observed = A1_observed,
       or_df = or_df, or_support = or_support, y = y)
}

nethealth_local_records <- function(updated, frozen) {
  record <- function(x, i, occasion, representation, network_wave) {
    r <- if (occasion == 0L) x$local0[[i]] else x$local1[[i]]
    d <- length(r$peer_ids)
    data.frame(representation = representation, focal_id = r$focal_id,
               occasion = occasion, network_wave = network_wave,
               own_treatment = r$a_focal, peer_degree = d,
               treated_peer_count = r$k_peer,
               U_numeric = if (d == 0L) 0 else r$k_peer / d,
               EMPTY = as.integer(d == 0L),
               peer_ids = paste(sort(unique(r$peer_ids)), collapse = "|"),
               stringsAsFactors = FALSE)
  }
  rows <- lapply(seq_along(updated$focal_ids), function(i) {
    list(record(updated, i, 0L, "UPDATED", 2L),
         record(updated, i, 1L, "UPDATED", 4L),
         record(frozen, i, 0L, "FROZEN", 2L),
         record(frozen, i, 1L, "FROZEN", 2L))
  })
  do.call(rbind, unlist(rows, recursive = FALSE, use.names = FALSE))
}

prepare_nethealth <- function(data_dir) {
  if (!is.character(data_dir) || length(data_dir) != 1L || is.na(data_dir) ||
      !dir.exists(data_dir)) stop("Supply the directory containing both original survey CSVs.")
  paths <- file.path(data_dir, c("BasicSurvey(3-6-20).csv", "NetWorkSurvey(2-28-20).csv"))
  expected <- c("db97dbc53768b3f8f4526886e5a43347", "eb7c31002f7ce0360ce9a5bac775faa3")
  if (!all(file.exists(paths)) || any(dir.exists(paths)) ||
      !identical(unname(tools::md5sum(paths)), expected)) {
    stop("Raw survey version mismatch. Check the original CSV files.")
  }
  basic <- safe_read_csv_character(paths[1L])
  network <- safe_read_csv_character(paths[2L])
  required_basic <- c("egoid", "Tier", "StudyStatus", "gender_1", "race_1",
                      "usebeer_2", "usebeer_3", "usebeer_5", "Health_2", "Health_6")
  required_network <- c("egoid", "alterid", "wave", "friend")
  if (!all(required_basic %in% names(basic)) || !all(required_network %in% names(network))) {
    stop("Required survey columns are missing.")
  }
  basic$.__id <- normalize_case_code(basic$egoid)
  if (anyDuplicated(basic$.__id[nzchar(basic$.__id)])) stop("Basic egoid is not unique.")
  decoder <- list(StudyStatus = decode_study_status, Tier = decode_tier,
                  gender_1 = decode_gender, race_1 = decode_race,
                  usebeer_2 = decode_beer, usebeer_3 = decode_beer,
                  usebeer_5 = decode_beer, Health_2 = decode_health, Health_6 = decode_health)
  fields <- c(".__study", ".__tier", ".__gender", ".__race", ".__beer2",
              ".__beer3", ".__beer5", ".__health2", ".__health6")
  for (i in seq_along(decoder)) {
    raw <- basic[[names(decoder)[i]]]
    val <- decoder[[i]](raw)
    if (sum(nzchar(norm_char(raw))) != sum(!is.na(val))) {
      stop("Unrecognized survey coding in ", names(decoder)[i], ".")
    }
    basic[[fields[i]]] <- val
  }

  # Directed outgoing friendship nominations between five-digit participant IDs.
  network$.__ego <- normalize_case_code(network$egoid)
  network$.__alter <- normalize_case_code(network$alterid)
  network$.__wave <- parse_wave(network$wave)
  network$.__ego_digits <- n_digits(network$.__ego)
  network$.__alter_digits <- n_digits(network$.__alter)
  network$.__friend <- decode_friend(network$friend)
  friend_nonmissing <- nzchar(norm_char(network$friend))
  if (any(is.na(network$.__friend[friend_nonmissing]))) stop("Unrecognized friend values.")
  friend_edges <- unique(network[
    network$.__ego_digits == 5L & network$.__alter_digits == 5L &
      network$.__friend & nzchar(network$.__ego) & nzchar(network$.__alter) &
      network$.__ego != network$.__alter & !is.na(network$.__wave),
    c(".__ego", ".__alter", ".__wave"), drop = FALSE])
  ego_by_wave <- lapply(1:8, function(w) {
    sort(unique(network$.__ego[network$.__wave == w &
        network$.__ego_digits == 5L & nzchar(network$.__ego)]))
  })
  names(ego_by_wave) <- as.character(1:8)
  G0 <- 2L
  G1 <- 4L
  timing <- c(G0 = G0, A0 = 3L, G1 = G1, A1 = 5L, Y = 6L)
  eligible_population <- basic$.__id[basic$.__study == 1L &
    basic$.__tier %in% c(1L, 2L) & nzchar(basic$.__id)]
  network_eligible <- Reduce(intersect, list(eligible_population,
    ego_by_wave[[as.character(G0)]], ego_by_wave[[as.character(G1)]]))
  peer0_all <- build_peer_list(friend_edges, G0, network_eligible)
  peer1_all <- build_peer_list(friend_edges, G1, network_eligible)
  beer3_map <- make_named_map(basic$.__id, basic$.__beer3)
  beer5_map <- make_named_map(basic$.__id, basic$.__beer5)
  y6_map <- make_named_map(basic$.__id, basic$.__health6)
  id_index <- stats::setNames(seq_len(nrow(basic)), basic$.__id)

  # Select the common focal population using the updated representation.
  own_complete <- network_eligible[network_eligible %in% names(beer3_map) &
    network_eligible %in% names(beer5_map)]
  loc0 <- local_state(own_complete, peer0_all[own_complete], beer3_map)
  loc1 <- local_state(own_complete, peer1_all[own_complete], beer5_map)
  local_complete_ids <- own_complete[loc0$complete & loc1$complete]
  hist_ok <- vapply(local_complete_ids, function(ego) {
    p0 <- peer0_all[[ego]]
    p1 <- peer1_all[[ego]]
    all(nethealth_history_complete(unique(c(ego, p0)), basic, id_index, beer3_map, 0L)) &&
      all(nethealth_history_complete(unique(c(ego, p1)), basic, id_index, beer3_map, 1L))
  }, logical(1L), USE.NAMES = FALSE)
  focal_ids <- local_complete_ids[hist_ok & local_complete_ids %in% names(y6_map)]
  if (length(focal_ids) != 53L || anyDuplicated(focal_ids)) {
    stop("The primary 53-unit focal population was not reconstructed.")
  }
  p0 <- peer0_all[focal_ids]
  p1 <- peer1_all[focal_ids]
  updated <- nethealth_representation(focal_ids, p0, p1, loc0, loc1,
                                      basic, id_index, beer3_map, beer5_map, y6_map)
  frozen_loc1 <- local_state(focal_ids, p0, beer5_map)
  if (!all(frozen_loc1$complete)) stop("Frozen G2/Beer5 exposure is incomplete.")
  frozen <- nethealth_representation(focal_ids, p0, p0, loc0, frozen_loc1,
                                     basic, id_index, beer3_map, beer5_map, y6_map)
  if (!identical(frozen$or_df$E0_empty, frozen$or_df$E1_empty)) {
    stop("Frozen empty-neighborhood indicators disagree.")
  }
  observed_path <- paste0(as.integer(beer3_map[focal_ids]), as.integer(beer5_map[focal_ids]))
  path_counts <- table(factor(observed_path, levels = c("00", "01", "10", "11")))
  if (!identical(as.integer(path_counts), c(19L, 4L, 4L, 26L))) stop("Treatment path counts differ.")
  focal_data <- updated$or_df
  focal_data$focal_id <- focal_ids
  focal_data$Health6 <- as.numeric(updated$y)
  focal_data$observed_path <- observed_path
  focal_data <- focal_data[, c("focal_id", setdiff(names(focal_data), "focal_id")), drop = FALSE]
  population_counts <- data.frame(
    quantity = c("eligible_population", "network_eligible", "own_complete",
                 "local_complete", "history_complete", "final_focal",
                 "support_t0", "support_t1", "support_union"),
    N = c(length(eligible_population), length(network_eligible), length(own_complete),
          length(local_complete_ids), sum(hist_ok), length(focal_ids),
          length(updated$people0), length(updated$people1),
          length(union(updated$people0, updated$people1))), stringsAsFactors = FALSE)
  if (!identical(as.integer(population_counts$N), c(488L,251L,193L,70L,65L,53L,89L,95L,105L))) {
    stop("Primary sample-flow counts differ from the study design.")
  }
  local_records <- nethealth_local_records(updated, frozen)
  if (nrow(local_records) != 212L) stop("Unexpected local-record count.")
  # Return individual-level data in memory; do not write or print these records.
  list(timing = timing, focal_ids = focal_ids, focal_data = focal_data,
       updated = updated, frozen = frozen, frozen_local1 = frozen_loc1,
       local_records = local_records, population_counts = population_counts,
       path_counts = path_counts)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 1L) stop("Usage: Rscript --vanilla application/prepare_nethealth.R DATA_DIR")
  result <- prepare_nethealth(args[1L])
  print(result$population_counts, row.names = FALSE)
  print(result$path_counts)
  cat("NETHEALTH_PREPARATION_COMPLETE = TRUE\n")
}
