#!/usr/bin/env Rscript
# Build the Source Data of the combined-perturbation, no-background-dropout and PcaGrid diagnostic
# analyses from the full-rerun outputs, and derive the Figure 3/S1 maximum files, the Table S3 file
# and the Figure 9 evidence table from the v1.0.2 Source Data.
#
# Inputs (not distributed; see scripts/README.md):
#   --combined-results    combined-perturbation run root containing clustering/ and subspace/
#   --no-dropout-results  no-background-dropout run root containing clustering/
#   --pcagrid-run         PcaGrid diagnostic run directory after merge_results.R
#   --v102-source-data    Source_Data/ directory of release v1.0.2
#   --output-dir          new, empty directory for the Source Data CSV files
#
# No model is fitted here. Every value is copied or averaged from the run outputs or the
# v1.0.2 Source Data.

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(name) {
  prefix <- paste0("--", name, "=")
  hit <- args[startsWith(args, prefix)]
  if (length(hit) != 1L) stop("Required once: --", name)
  substring(hit, nchar(prefix) + 1L)
}
combined_root <- normalizePath(arg_value("combined-results"), mustWork = TRUE)
nodrop_root <- normalizePath(arg_value("no-dropout-results"), mustWork = TRUE)
grid_run <- normalizePath(arg_value("pcagrid-run"), mustWork = TRUE)
v102_sd <- normalizePath(arg_value("v102-source-data"), mustWork = TRUE)
out <- arg_value("output-dir")
if (dir.exists(out) && length(list.files(out, all.files = TRUE, no.. = TRUE))) {
  stop("Use an empty output directory; existing Source Data are not overwritten.")
}
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write_sd <- function(x, name) fwrite(x, file.path(out, name))

publication_method <- function(x) {
  x <- as.character(x)
  x[x == "Grid"] <- "PcaGrid"
  x[x == "Hubert"] <- "PcaHubert"
  x[x == "Tau"] <- "K's tau"
  x
}
methods_pub <- c("PCA", "PcaGrid", "PcaHubert", "PCP", "K's tau",
                 "Winsor", "Quad", "Ball", "Shell", "LR")
alpha_005 <- function(x) x[is.na(Alpha) | abs(Alpha - 0.05) < 1e-12]
check_grid <- function(x, ids, label) {
  if (anyDuplicated(x, by = c("ParamID", "Replicate", "Method")) ||
      !setequal(x$ParamID, ids) || !setequal(x$Method, methods_pub) ||
      !setequal(x$Replicate, 1:10) || nrow(x) != length(ids) * 100L ||
      any(x[, .N, by = .(ParamID, Method)]$N != 10L)) {
    stop(label, ": expected 10 replicates for every condition and method.")
  }
}
metric_cols <- c(outer(c("ARI", "NMI"), c("gmm", "kmeans", "louvain"), paste, sep = "_"))
metric_cols <- c(paste0(metric_cols, "_pc10"), paste0(metric_cols, "_pc20"))
max_flag <- function(v) {
  flag <- abs(v - max(v)) < 1e-12
  if (sum(flag) != 1L) stop("The column maximum is not unique.")
  flag
}

# ---- 1. Replicate-level inputs of the combined and no-dropout simulations ----
comb1 <- alpha_005(fread(file.path(combined_root, "clustering", "simulation1_background_metrics_long.csv")))
comb2 <- alpha_005(fread(file.path(combined_root, "subspace", "simulation2_background_similarity_long.csv")))
nod1 <- alpha_005(fread(file.path(nodrop_root, "clustering", "simulation1_background_metrics_long.csv")))
comb1[, Method := publication_method(Method)]
comb2[, Method := publication_method(Method)]
nod1[, Method := publication_method(Method)]
# Design and code-version labels as written by the distributed code
# (the formal runs recorded earlier internal names for the same settings).
set_run_label <- function(x, col, value) {
  if (!col %in% names(x)) return(invisible(NULL))
  if (uniqueN(x[[col]]) != 1L) stop("Expected a single value in ", col)
  set(x, j = col, value = value)
}
for (col in c("NoiseDesign", "NoiseDesignDiagnostic")) {
  set_run_label(comb1, col, "combined_background_dropout_mid0")
  set_run_label(comb2, col, "combined_background_dropout_mid0")
}
for (col in c("CodeVersion", "CleanCodeVersion")) {
  set_run_label(comb1, col, "20261126_combined_source_shift_then_doublet")
  set_run_label(comb2, col, "20261126_combined_source_shift_then_doublet")
}
set_run_label(nod1, "CodeVersion", "20261201_no_background_dropout")
comb_ids <- c(1, 7, 8, 9, 11, 12, 16, 22:29)
check_grid(comb1, comb_ids, "Combined clustering")
check_grid(comb2, setdiff(comb_ids, 1), "Combined subspace")
check_grid(nod1, c(1, 7:21), "No-dropout clustering")
stopifnot(all(comb1$BackgroundDropoutMid == 0), all(comb2$BackgroundDropoutMid == 0),
          all(nod1$NoiseDesign == "no_background_dropout"), all(is.na(nod1$BackgroundDropoutMid)),
          all(comb1$GmmItmax == 1000L), all(nod1$GmmItmax == 1000L))
for (x in list(comb1, nod1)) {
  if (any(!is.finite(as.matrix(x[, c(metric_cols, "k_gmm_pc10", "k_gmm_pc20"), with = FALSE])))) {
    stop("Non-finite clustering metric.")
  }
}
stopifnot(all(is.finite(comb2$SimilarityPC10)), all(is.finite(comb2$SimilarityPC20)))

# Provenance paths become relative to the run root, as in release v1.0.2.
relative_to_run <- function(paths) {
  paths <- as.character(paths)
  root <- unique(sub("/formal/.*$", "/", paths[startsWith(paths, "/")]))
  if (length(root) > 1L) stop("RDS paths do not share one run root.")
  if (length(root)) paths[startsWith(paths, root)] <- substring(paths[startsWith(paths, root)], nchar(root) + 1L)
  if (any(startsWith(paths, "/")) || any(grepl("(^|/)\\.\\.(/|$)", paths))) stop("Unportable RDS path.")
  paths
}
comb2[, `:=`(RDS_Path = relative_to_run(RDS_Path), CleanPath = relative_to_run(CleanPath))]
comb1[, SourceFile := "clustering/simulation1_background_metrics_long.csv"]
nod1[, SourceFile := "clustering/simulation1_background_metrics_long.csv"]
comb2[, `:=`(MethodKey = Method, SourceFile = "subspace/simulation2_background_similarity_long.csv")]
tail1 <- c("GmmItmax", "EvaluationRuntimeSec", "SourceFile", "CodeVersion", "DoubletDonorDesign")
setcolorder(comb1, c(setdiff(names(comb1), tail1), tail1))
setcolorder(nod1, c(setdiff(names(nod1), tail1), tail1))
tail2 <- c("MethodKey", "SourceFile", "CodeVersion", "DoubletDonorDesign", "CleanSeedReference", "CleanGeneHash")
setcolorder(comb2, c(setdiff(names(comb2), tail2), tail2))
setorder(comb1, ParamID, Replicate, Method); setorder(comb2, ParamID, Replicate, Method)
setorder(nod1, ParamID, Replicate, Method)
write_sd(comb1, "combined_simulation_clustering_input_alpha005.csv")
write_sd(comb2, "combined_simulation_subspace_input_alpha005.csv")
write_sd(nod1, "no_dropout_simulation_clustering_input_alpha005.csv")

# ---- 2. Figures 3 and S1: v1.0.2 values plus the column-maximum flag ----
f3 <- fread(file.path(v102_sd, "Figure03_simulation1_gmm_pc10_clustering_ari_nmi_source_data.csv"))
s1 <- fread(file.path(v102_sd, "FigureS01_simulation1_gmm_pc10_ari_with_k_source_data.csv"))
stopifnot(nrow(f3) == 400L, nrow(s1) == 200L)
f3[, IsMaximum := max_flag(Mean), by = .(Metric, PerturbationCondition, Level)]
s1[, IsMaximum := max_flag(MeanARI), by = .(PerturbationCondition, Level)]
chk <- merge(s1[IsMaximum == TRUE, .(PerturbationCondition, Level = as.character(Level), Method)],
             f3[Metric == "ARI" & IsMaximum == TRUE, .(PerturbationCondition, Level = as.character(Level), Method)],
             by = c("PerturbationCondition", "Level"))
stopifnot(nrow(chk) == 20L, all(chk$Method.x == chk$Method.y))
write_sd(f3, "Figure03_simulation1_gmm_pc10_clustering_ari_nmi_maximum_source_data.csv")
write_sd(s1, "FigureS01_simulation1_gmm_pc10_ari_with_k_maximum_source_data.csv")

# ---- 3. Figure S9: PcaGrid diagnostics ----
genes <- fread(file.path(grid_run, "gene_MAD_replicate1.csv"), colClasses = list(character = "DominantComponent"))
genes[is.na(DominantComponent), DominantComponent := ""]
reps <- fread(file.path(grid_run, "merged_10_replicates.csv"))
stopifnot(nrow(genes) == 1989L, nrow(reps) == 30L, uniqueN(reps$BaseSeed) == 10L,
          all(genes[MAD != 0, ZeroFraction] <= 0.5))
grid_methods <- c(PcaGrid_original = "PcaGrid (default)", PcaGrid_full_SVD = "PcaGrid (SVD-rotated)", PCA = "PCA")
s9 <- reps[, .(Replicate = BaseSeed - 13345L, BaseSeed, Method = unname(grid_methods[Method]), Genes,
               MedianLargestSquaredLoading_PC1toPC10 = MedianLargestSquaredLoading,
               MinLargestSquaredLoading_PC1toPC10 = MinLargestSquaredLoading, PC1_MAD,
               BestSingleGeneMAD = BestGeneMAD, GMM_ARI_PC10 = ARI_gmm, KMeans_ARI_PC10 = ARI_kmeans,
               DominantGeneZeroFractionMin = DomZeroMin, DominantGeneZeroFractionMax = DomZeroMax)]
stopifnot(!anyNA(s9$Method), all(s9$Replicate %in% 1:10))
setorder(s9, Replicate, Method)
write_sd(genes, "FigureS09a_pcagrid_gene_mad_source_data.csv")
write_sd(s9, "FigureS09b-d_pcagrid_replicate_metrics_source_data.csv")

# ---- 4. Figure S10: combined synthetic doublets and gene-subset mean shifts ----
cond <- data.table(ParamID = c(1, 12, 16, 7, 22, 23, 8, 24, 25, 9, 26, 27, 11, 28, 29),
                   DoubletFractionPct = rep(c(0, 2, 5, 8, 15), each = 3),
                   ShiftedSourceSingletPct = rep(c(0, 2, 10), times = 5))
design <- unique(comb1[, .(ParamID, doublet_frac, cell_frac)])
design <- merge(design, cond, by = "ParamID")
stopifnot(nrow(design) == 15L,
          all(fcoalesce(design$doublet_frac, 0) * 100 == design$DoubletFractionPct),
          all(fcoalesce(design$cell_frac, 0) * 100 == design$ShiftedSourceSingletPct))
s10a <- comb1[, .(Mean = mean(ARI_gmm_pc10), SD = sd(ARI_gmm_pc10), N = .N), by = .(ParamID, Method)]
s10a <- merge(s10a, cond, by = "ParamID")
s10a[, IsMaximum := max_flag(Mean), by = ParamID]
s10a <- s10a[, .(Panel = "a", ParamID, DoubletFractionPct, ShiftedSourceSingletPct, Method,
                 Metric = "GMM ARI (PC10)", Mean, SD, N, IsMaximum)]
# Rows follow the publication method order within each condition.
s10a <- s10a[order(DoubletFractionPct, ShiftedSourceSingletPct, match(Method, methods_pub))]
series <- c("Doublets only", "+ 2% shifted source singlets", "+ 10% shifted source singlets")
s10b <- merge(comb2[, .(ParamID, Method, Replicate, SimilarityPC10)], cond, by = "ParamID")[DoubletFractionPct > 0]
s10b[, Series := series[match(ShiftedSourceSingletPct, c(0, 2, 10))]]
s10b <- s10b[, .(Panel = "b", Series, ParamID, DoubletFractionPct, ShiftedSourceSingletPct, Method, Replicate, SimilarityPC10)]
s10b <- s10b[order(match(Method, methods_pub), DoubletFractionPct, ShiftedSourceSingletPct, Replicate)]
stopifnot(nrow(s10a) == 150L, nrow(s10b) == 1200L, !anyNA(s10b$Series))
write_sd(s10a, "FigureS10a_combined_gmm_pc10_ari_source_data.csv")
write_sd(s10b, "FigureS10b_combined_subspace_pc10_source_data.csv")

# ---- 5. Figures S11 and S12: clustering without background dropout ----
long <- melt(nod1, id.vars = c("ParamID", "Condition", "Replicate", "Method"), measure.vars = metric_cols,
             variable.name = "Measure", value.name = "Value")
parts <- tstrsplit(as.character(long$Measure), "_")
long[, `:=`(Metric = parts[[1]],
            Algorithm = unname(c(gmm = "GMM", kmeans = "k-means", louvain = "Louvain")[parts[[2]]]),
            PCs = as.integer(sub("pc", "", parts[[3]])))]
nsum <- long[, .(N = .N, Mean = mean(Value), SD = sd(Value), Min = min(Value), Max = max(Value)),
             by = .(ParamID, Condition, Method, Metric, Algorithm, PCs)]
setorder(nsum, Algorithm, PCs, Metric, ParamID, Method)
stopifnot(nrow(nsum) == 1920L, all(nsum$N == 10L))
write_sd(nsum, "no_dropout_clustering_summary.csv")
s11 <- nsum[ParamID == 1L, .(Condition, Method, Metric, Algorithm, PCs, N, Mean, SD, Min, Max)]
setorder(s11, Metric, Algorithm, PCs, Method)
stopifnot(nrow(s11) == 120L)
write_sd(s11, "FigureS11_no_dropout_baseline_source_data.csv")
sweep <- data.table(ParamID = 7:21,
                    PerturbationCondition = rep(c("Doublet fraction", "Shifted-cell fraction", "Shift magnitude"), each = 5),
                    Level = c("2%", "5%", "8%", "10%", "15%", "2%", "4%", "6%", "8%", "10%", "1.5", "2", "3", "4", "5"))
s12 <- merge(nsum[Algorithm == "GMM" & PCs == 10L], sweep, by = "ParamID")
s12[, IsMaximum := max_flag(Mean), by = .(Metric, ParamID)]
setorder(s12, Metric, ParamID, Method)
s12 <- s12[, .(Metric, PerturbationCondition, Level, Condition, Method, N, Mean, SD, Min, Max, IsMaximum)]
stopifnot(nrow(s12) == 300L)
write_sd(s12, "FigureS12_no_dropout_gmm_pc10_source_data.csv")

# ---- 6. Paired comparison with the published midpoint-0 background ----
mid0 <- fread(file.path(v102_sd, "simulation_figures_input_alpha005.csv"))[ParamID %in% c(1, 7:21)]
check_grid(mid0, c(1, 7:21), "Published midpoint-0 clustering")
paired_metrics <- c("ARI_gmm_pc10", "NMI_gmm_pc10", "k_gmm_pc10", "ARI_kmeans_pc10", "NMI_kmeans_pc10",
                    "ARI_louvain_pc10", "NMI_louvain_pc10")
key <- c("ParamID", "Method", "Replicate")
as_numeric_metrics <- function(d) {
  d <- copy(d[, c(key, paired_metrics), with = FALSE])
  d[, (paired_metrics) := lapply(.SD, as.numeric), .SDcols = paired_metrics]
  d
}
pair <- merge(melt(as_numeric_metrics(nod1), id.vars = key, variable.name = "Metric", value.name = "NoDropout"),
              melt(as_numeric_metrics(mid0), id.vars = key, variable.name = "Metric", value.name = "Midpoint0"),
              by = c(key, "Metric"))
stopifnot(nrow(pair) == 1600L * length(paired_metrics))
# ParamID 18 (2% shifted cells, factor 2) repeats ParamID 12 in both backgrounds.
for (d in list(nod1, mid0)) {
  a <- d[ParamID == 12L, c("Method", "Replicate", paired_metrics), with = FALSE]
  b <- d[ParamID == 18L, c("Method", "Replicate", paired_metrics), with = FALSE]
  setorder(a, Method, Replicate); setorder(b, Method, Replicate)
  stopifnot(isTRUE(all.equal(a, b, check.attributes = FALSE, tolerance = 0)))
}
cmp <- pair[, .(N = .N, NoDropoutMean = mean(NoDropout), Midpoint0Mean = mean(Midpoint0)), by = .(ParamID, Method, Metric)]
cmp[, Difference := NoDropoutMean - Midpoint0Mean]
labels <- rbind(data.table(ParamID = 1L, PerturbationCondition = "None", Level = "Unperturbed"), sweep[, .(ParamID, PerturbationCondition, Level)])
cmp <- merge(labels, cmp, by = "ParamID")
cmp[, UniqueCondition := ParamID != 18L]
setcolorder(cmp, c("ParamID", "PerturbationCondition", "Level", "UniqueCondition", "Method", "Metric", "N"))
setorder(cmp, Metric, ParamID, Method)
write_sd(cmp, "no_dropout_vs_midpoint0_paired_comparison.csv")

# ---- 7. Table S3 (Table S4 in v1.0.2): same file, named after the current table number ----
stopifnot(file.copy(file.path(v102_sd, "TableS04_subspace_clustering_correlations_source_data.csv"),
                    file.path(out, "TableS03_subspace_clustering_correlations_source_data.csv")))

# ---- 8. Figure 9 evidence table: the replicate-level table is now Table S2 ----
# The v1.0.2 file cites the replicate-level comparison table as Supplementary Table S3 in its
# ten Dropout rows. Only these ten references change; the file is edited as bytes so that
# every other character, quote and number format is kept.
ev_file <- file.path(v102_sd, "Figure09_evidence_table.csv")
ev_text <- rawToChar(readBin(ev_file, "raw", file.size(ev_file)))
count_ref <- function(pattern, fixed) sum(gregexpr(pattern, ev_text, fixed = fixed, useBytes = TRUE)[[1]] > 0)
stopifnot(count_ref("Table S[0-9]", FALSE) == 10L, count_ref("Supplementary Table S3", TRUE) == 10L)
ev_text <- gsub("Supplementary Table S3", "Supplementary Table S2", ev_text, fixed = TRUE, useBytes = TRUE)
ev <- fread(text = ev_text, encoding = "UTF-8")
stopifnot(ev[Dimension == "Dropout", .N] == 10L,
          ev[Dimension == "Dropout", all(Figure == "Figure 3; Supplementary Table S2")])
writeBin(charToRaw(ev_text), file.path(out, "Figure09_evidence_table.csv"))

cat("Wrote", length(list.files(out)), "Source Data files to", normalizePath(out), "\n")
