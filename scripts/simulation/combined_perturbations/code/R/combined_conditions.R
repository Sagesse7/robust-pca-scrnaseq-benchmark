# Combined perturbations, built on the unchanged simulation utilities (R/simulation_utils.R).
# Common dropout -> source-singlet shifts -> frozen-donor doublet sums.
.combined_config_dir <- normalizePath(file.path(dirname(sys.frame(1)$ofile), "..", "config"))
apply_run_defaults <- function(cli, file) {
  tab <- as.data.frame(data.table::fread(file.path(.combined_config_dir, "run_settings.csv"), colClasses = "character"))
  tab <- tab[!is.na(tab$Setting) & nzchar(tab$Setting), , drop = FALSE]
  if (!all(c("Setting", "Value") %in% names(tab)) || anyDuplicated(tab$Setting)) stop("Invalid run_settings.csv.")
  vals <- setNames(as.list(tab$Value), tab$Setting)
  keys <- c("repeats", "base-seed", "kpc", "methods", "alphas", "de-fac-loc",
            "background-dropout-mid", "clustering-seed-mode", "gmm-itmax")
  if (length(setdiff(keys, names(vals)))) stop("Missing required run settings.")
  for (key in keys) if (is.null(cli[[key]])) cli[[key]] <- vals[[key]]
  for (key in c("repeats", "base-seed", "kpc", "gmm-itmax")) {
    v <- suppressWarnings(as.numeric(cli[[key]]))
    if (length(v) != 1L || !is.finite(v) || v < 1 || v != floor(v)) stop("Invalid setting: ", key)
  }
  if (as.integer(cli$kpc) != 20L) stop("This bundle evaluates PC10 and PC20; kpc must be 20.")
  if (!identical(vals[["perturbation-order"]], "dropout_source_shift_doublet") ||
      !identical(vals[["cell-overlap-policy"]], "independent_source_shift_and_doublet_targets") ||
      !identical(vals[["score-exclusion"]], "doublets_only")) stop("Unsupported protocol setting.")
  methods <- cli_csv(cli$methods, all_method_names())
  if (any(!methods %in% all_method_names()) || anyDuplicated(methods)) stop("Invalid method list.")
  alphas <- cli_numeric_csv(cli$alphas, .05)
  if (!length(alphas) || any(!is.finite(alphas)) || any(alphas <= 0 | alphas >= 1) || anyDuplicated(alphas)) stop("Invalid alphas.")
  for (key in c("de-fac-loc", "background-dropout-mid")) {
    if (!is.finite(suppressWarnings(as.numeric(cli[[key]])))) stop("Invalid ", key)
  }
  cli
}
read_parameter_grid <- function(file, cli) {
  z <- data.table::as.data.table(readxl::read_excel(file, sheet = 1, na = c("", "/")))
  required <- c("CellType", "Cell", "Gene", "de_prob", "dropout_mid", "cell_frac",
                "gene_frac", "meanlog", "sdlog", "doublet_frac", "ParamID")
  if (length(setdiff(required, names(z)))) stop("Missing required parameter columns.")
  numeric_cols <- c("CellType", "Cell", "Gene", "de_prob", "dropout_mid", "cell_frac",
                    "gene_frac", "meanlog", "sdlog", "doublet_frac", "ParamID",
                    "OriginalParamID", "BackgroundDropoutMid", "DoubletControlParamID", "ShiftControlParamID")
  for (key in intersect(numeric_cols, names(z))) {
    old <- z[[key]]; value <- suppressWarnings(as.numeric(old))
    if (any(!is.na(old) & !is.finite(value))) stop("Invalid numeric values: ", key)
    data.table::set(z, j = key, value = value)
  }
  map <- data.table::fread(file.path(.combined_config_dir, "condition_map.csv"), na.strings = "")
  if (anyDuplicated(map$ParamID) || any(!z$ParamID %in% map$ParamID)) {
    stop("Every workbook ParamID must have one entry in condition_map.csv.")
  }
  extra <- setdiff(names(map), "ParamID")
  z <- cbind(z, map[match(z$ParamID, map$ParamID), ..extra])
  if (anyDuplicated(z$ParamID) || any(!is.finite(z$ParamID)) ||
      any(z$ParamID < 1 | z$ParamID != floor(z$ParamID))) stop("Invalid ParamID.")
  for (key in c("CellType", "Cell", "Gene")) {
    if (any(!is.finite(z[[key]]) | z[[key]] < 2 | z[[key]] != floor(z[[key]]))) stop("Invalid count: ", key)
  }
  if (any(!is.finite(z$de_prob) | z$de_prob <= 0 | z$de_prob > 1)) stop("Invalid de_prob.")
  if (any(!is.na(z$dropout_mid))) stop("Use the common dropout background, not an extra dropout sweep.")
  for (key in c("doublet_frac", "cell_frac")) {
    value <- z[[key]]
    if (any(!is.na(value) & (value < 0 | value >= 1))) stop("Invalid fraction: ", key)
  }
  if (any(!is.finite(z$BackgroundDropoutMid)) ||
      any(z$BackgroundDropoutMid != as.numeric(cli[["background-dropout-mid"]]))) stop("BackgroundDropoutMid differs from the effective setting.")
  for (i in seq_len(nrow(z))) {
    p <- z[i]; condition <- combined_condition_name(p)
    expected <- switch(condition, clean = "reference", doublet = "doublet_control",
                       shift = "shift_control", combined = "combined")
    if (p$Role != expected) stop("Role/perturbation mismatch: ParamID ", p$ParamID)
    if (condition %in% c("shift", "combined") &&
        (is.na(p$gene_frac) || p$gene_frac <= 0 || p$gene_frac > 1 ||
         is.na(p$meanlog) || p$meanlog <= 0 || is.na(p$sdlog) || p$sdlog < 0)) stop("Invalid shift parameters.")
  }
  if (any(z$Cell <= 21 | z$Gene <= 21)) stop("PC20 needs more than 21 cells and genes.")
  z
}
combined_condition_name <- function(p) {
  d <- !is.na(p$doublet_frac) && p$doublet_frac > 0
  s <- !is.na(p$cell_frac) && p$cell_frac > 0
  if (d && s) {
    if (!is.na(p$dropout_mid)) stop("Do not stack a dropout sweep on the common background.")
    return("combined")
  }
  isolated_condition_name(p)
}
# Replay only the original donor-index draws, preserving the caller's RNG state.
# Counts are always produced by the unchanged add_doublets(), not this helper.
doublet_origins <- function(ncells, fraction, seed) {
  donors <- matrix(NA_integer_, nrow = ncells, ncol = 2L,
                   dimnames = list(NULL, c("donor1", "donor2")))
  if (is.na(fraction) || fraction <= 0) return(list(cells = integer(), donors = donors))
  rng <- get(".Random.seed", envir = .GlobalEnv)
  on.exit(assign(".Random.seed", rng, envir = .GlobalEnv))
  set.seed(seed)
  cells <- sample.int(ncells, max(1L, round(fraction * ncells)))
  for (j in cells) donors[j, ] <- sample(setdiff(seq_len(ncells), j), 2L)
  list(cells = cells, donors = donors)
}
make_combined_background_condition <- function(sce_base, p, seed, background_mid = 0) {
  condition <- combined_condition_name(p)
  if (condition != "combined") {
    out <- make_background_dropout_condition(sce_base, p, seed, background_mid)
    out$doublet_mask <- if (condition == "doublet") out$contaminated else rep(FALSE, ncol(out$counts))
    source_shift_mask <- if (condition == "shift") out$contaminated else rep(FALSE, ncol(out$counts))
  } else {
    reference <- as.list(p)
    for (key in c("dropout_mid", "doublet_frac", "cell_frac", "gene_frac", "meanlog", "sdlog")) reference[[key]] <- NA_real_
    out <- make_background_dropout_condition(sce_base, reference, seed, background_mid)
    set.seed(perturbation_seed(seed, "shift"))
    s <- add_gene_subset_shift(out$background_counts, p$cell_frac, p$gene_frac, p$meanlog, p$sdlog)
    set.seed(perturbation_seed(seed, "doublet"))
    d <- add_doublets(s$C, p$doublet_frac)
    out$counts <- d$C; out$condition <- "combined"; out$perturbation_seed <- NA_integer_
    out$doublet_donor_design <- "two_frozen_post_shift_singlets"
    out$doublet_mask <- seq_len(ncol(out$counts)) %in% d$cells
    source_shift_mask <- seq_len(ncol(out$counts)) %in% s$cells
  }
  out$source_shift_mask <- source_shift_mask
  out$doublet_seed <- if (any(out$doublet_mask)) perturbation_seed(seed, "doublet") else NA_integer_
  out$shift_seed <- if (any(source_shift_mask)) perturbation_seed(seed, "shift") else NA_integer_
  origins <- doublet_origins(ncol(out$counts), p$doublet_frac, out$doublet_seed)
  stopifnot(identical(out$doublet_mask, seq_len(ncol(out$counts)) %in% origins$cells))
  out$donor_indices <- origins$donors
  out$shifted_donor_count <- rep(NA_integer_, ncol(out$counts))
  out$shift_mask <- source_shift_mask
  if (length(origins$cells)) {
    idx <- origins$cells
    out$shifted_donor_count[idx] <- rowSums(matrix(source_shift_mask[origins$donors[idx, , drop = FALSE]], ncol = 2L))
    # A doublet inherits shift status from its donors, not from the overwritten target.
    out$shift_mask[idx] <- out$shifted_donor_count[idx] > 0L
  }
  out$contaminated <- out$doublet_mask | out$shift_mask
  out$background_hash <- digest::digest(out$background_counts, algo = "sha256")
  out
}
combined_condition_diagnostics <- function(out) {
  list(DoubletCells = sum(out$doublet_mask), ShiftedCells = sum(out$shift_mask),
    SourceShiftedCells = sum(out$source_shift_mask),
    ReplacedShiftedSourceCells = sum(out$doublet_mask & out$source_shift_mask),
    DoubletsWithShiftedDonors = sum(out$doublet_mask & out$shift_mask),
    DoubletsWithTwoShiftedDonors = sum(out$shifted_donor_count == 2L, na.rm = TRUE),
    OverlapCells = sum(out$doublet_mask & out$shift_mask),
    ScoredCells = sum(!out$doublet_mask), ShiftedScoredCells = sum(out$shift_mask & !out$doublet_mask),
    DoubletSeed = out$doublet_seed, ShiftSeed = out$shift_seed, BackgroundCountsHash = out$background_hash,
    PerturbationOrder = "dropout_source_shift_doublet", CellOverlapPolicy = "independent_source_shift_and_doublet_targets",
    RunClass = "formal")
}
