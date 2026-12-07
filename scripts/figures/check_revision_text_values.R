#!/usr/bin/env Rscript
# Recompute, from Source Data only, the values quoted in the manuscript text
# (Supplementary sections on PcaGrid, combined perturbations and clustering without
# background dropout; captions of Figures 3, S1, S10 and S12). Prints each value next to
# the wording used in the manuscript and stops if a value no longer matches. Coverage checks
# stop the script if a summary lacks an expected condition, method or replicate.
#
# Usage (from the repository root):
#   Rscript scripts/figures/check_revision_text_values.R [--source-data=Source_Data]
suppressPackageStartupMessages(library(data.table))
script <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1])
root <- dirname(dirname(dirname(normalizePath(script))))
hit <- sub('^--source-data=', '', grep('^--source-data=', commandArgs(TRUE), value = TRUE))
sd <- normalizePath(if (length(hit)) hit else file.path(root, 'Source_Data'), mustWork = TRUE)
rd <- function(f, ...) fread(file.path(sd, f), ...)
report <- function(label, value, text, ok) {
  cat(sprintf('%-4s %-62s %-18s text: %s\n', if (ok) 'OK' else 'FAIL', label, value, text))
  if (!ok) failures <<- failures + 1L
}
coverage <- function(label, ok) {
  cat(sprintf('%-4s coverage: %s\n', if (ok) 'OK' else 'FAIL', label))
  if (!ok) failures <<- failures + 1L
}
failures <- 0L
r2 <- function(x) sprintf('%.2f', x); r3 <- function(x) sprintf('%.3f', x)

cat('\n== Figures 3 and S1: column maxima ==\n')
f3 <- rd('Figure03_simulation1_gmm_pc10_clustering_ari_nmi_maximum_source_data.csv')
s1 <- rd('FigureS01_simulation1_gmm_pc10_ari_with_k_maximum_source_data.csv')
coverage('Figure 3: 400 cells (40 columns x 10 methods); Figure S1: 200 cells (20 x 10)',
         nrow(f3) == 400L && nrow(s1) == 200L && uniqueN(f3$Method) == 10L && uniqueN(s1$Method) == 10L)
report('Figure 3 outlined cells (one per column)', sum(f3$IsMaximum), '40 columns', sum(f3$IsMaximum) == 40L)
report('Figure S1 outlined cells (one per column)', sum(s1$IsMaximum), '20 columns', sum(s1$IsMaximum) == 20L)

cat('\n== Supplementary Figure S9 and the PcaGrid section ==\n')
g <- rd('FigureS09a_pcagrid_gene_mad_source_data.csv', colClasses = list(character = 'DominantComponent'))
r <- rd('FigureS09b-d_pcagrid_replicate_metrics_source_data.csv')
w <- dcast(r, Replicate ~ Method, value.var = c('GMM_ARI_PC10', 'PC1_MAD'))
coverage('Figure S9b-d: 10 replicates x 3 methods',
         nrow(r) == 30L && uniqueN(r$Method) == 3L && nrow(w) == 10L && !anyNA(w))
report('Genes per replicate', paste(range(r$Genes), collapse = '-'), '1,988--1,996 genes',
       identical(range(r$Genes), c(1988L, 1996L)))
report('Genes in replicate 1 (panel a)', nrow(g), '1,989 genes', nrow(g) == 1989L)
report('Genes with MAD > 0 all have zero fraction <= 0.5', g[MAD > 0, max(ZeroFraction)], 'dashed line at 0.5',
       g[MAD > 0, max(ZeroFraction)] <= 0.5)
dz <- range(c(r$DominantGeneZeroFractionMin, r$DominantGeneZeroFractionMax), na.rm = TRUE)
report('Zero fraction of genes dominating default PC1-PC10', paste(sprintf('%.3f', dz), collapse = '-'),
       'nearly half of the cells', dz[1] > 0.45 && dz[2] < 0.5)
ml <- r[Method == 'PcaGrid (default)', min(MinLargestSquaredLoading_PC1toPC10)]
report('Smallest largest squared loading, default PC1-PC10', r3(ml),
       'each component dominated by one gene', ml > 0.5)
ratio <- w[['PC1_MAD_PcaGrid (SVD-rotated)']] / w[['PC1_MAD_PcaGrid (default)']]
report('PC1 MAD ratio, rotated/default (every replicate)', paste(sprintf('%.2f', range(ratio)), collapse = '-'),
       '1.9--2.0 times', round(min(ratio), 1) == 1.9 && round(max(ratio), 1) == 2.0)
gm <- c(mean(w[['GMM_ARI_PC10_PcaGrid (default)']]), mean(w[['GMM_ARI_PC10_PcaGrid (SVD-rotated)']]), mean(w[['GMM_ARI_PC10_PCA']]))
report('Mean GMM ARI: default / rotated / PCA', paste(r3(gm), collapse = ' / '), '0.001 to 0.559, vs 0.628',
       identical(r3(gm), c('0.001', '0.559', '0.628')))
nlow <- sum(w[['GMM_ARI_PC10_PcaGrid (SVD-rotated)']] < w[['GMM_ARI_PC10_PCA']])
report('Replicates with rotated GMM ARI below PCA', nlow, '9 of the 10 replicates', nlow == 9L)

cat('\n== Supplementary Figure S10 and the combined-perturbation section ==\n')
a <- rd('FigureS10a_combined_gmm_pc10_ari_source_data.csv')[DoubletFractionPct > 0]
b <- rd('FigureS10b_combined_subspace_pc10_source_data.csv')
nb <- b[, .N, by = .(DoubletFractionPct, ShiftedSourceSingletPct, Method)]
coverage('Figure S10: 12 conditions with doublets x 10 methods, 10 replicates each',
         nrow(a) == 120L && all(a$N == 10L) && uniqueN(a$Method) == 10L &&
           nrow(nb) == 120L && all(nb$N == 10L) && uniqueN(nb$Method) == 10L)
d <- merge(a[ShiftedSourceSingletPct > 0, .(DoubletFractionPct, ShiftedSourceSingletPct, Method, Mean)],
           a[ShiftedSourceSingletPct == 0, .(DoubletFractionPct, Method, Ref = Mean)], by = c('DoubletFractionPct', 'Method'))
report('Max change in mean GMM ARI from adding shifts', r3(max(abs(d$Mean - d$Ref))), 'largest change 0.070',
       r3(max(abs(d$Mean - d$Ref))) == '0.070')
med <- b[, .(Med = median(SimilarityPC10)), by = .(DoubletFractionPct, ShiftedSourceSingletPct, Method)]
e <- merge(med[ShiftedSourceSingletPct > 0], med[ShiftedSourceSingletPct == 0, .(DoubletFractionPct, Method, Ref = Med)],
           by = c('DoubletFractionPct', 'Method'))
report('Max change in median subspace similarity, non-PcaGrid', r3(e[Method != 'PcaGrid', max(abs(Med - Ref))]),
       'largest change 0.021', r3(e[Method != 'PcaGrid', max(abs(Med - Ref))]) == '0.021')
report('Max change in median subspace similarity, PcaGrid', r3(e[Method == 'PcaGrid', max(abs(Med - Ref))]),
       'largest change 0.096', r3(e[Method == 'PcaGrid', max(abs(Med - Ref))]) == '0.096')
cc <- a[ShiftedSourceSingletPct > 0]; mc <- med[ShiftedSourceSingletPct > 0]
by_cond <- c('DoubletFractionPct', 'ShiftedSourceSingletPct')
top_gmm <- cc[, .(Best = Method[which.max(Mean)], Worst = Method[which.min(Mean)]), by = by_cond]
top_sub <- mc[, .(Best = Method[which.max(Med)], Worst = Method[which.min(Med)]), by = by_cond]
report('PCP highest / PcaGrid lowest mean GMM ARI (8 conditions)',
       paste(sum(top_gmm$Best == 'PCP'), sum(top_gmm$Worst == 'PcaGrid'), sep = ' / '), 'every combined condition',
       nrow(top_gmm) == 8L && all(top_gmm$Best == 'PCP') && all(top_gmm$Worst == 'PcaGrid'))
report('PCP highest / PcaGrid lowest median subspace (8 conditions)',
       paste(sum(top_sub$Best == 'PCP'), sum(top_sub$Worst == 'PcaGrid'), sep = ' / '), 'every combined condition',
       nrow(top_sub) == 8L && all(top_sub$Best == 'PCP') && all(top_sub$Worst == 'PcaGrid'))
v <- c('Winsor', 'Quad', 'Ball', 'Shell', 'LR')
xs <- merge(mc[Method %in% v], mc[Method == "K's tau", .(DoubletFractionPct, ShiftedSourceSingletPct, K = Med)], by = by_cond)
xg <- merge(cc[Method %in% v], cc[Method == "K's tau", .(DoubletFractionPct, ShiftedSourceSingletPct, K = Mean)], by = by_cond)
report('Variant median subspace above K\'s tau (variant x condition)', paste(sum(xs$Med > xs$K), 'of', nrow(xs)),
       'all five variants higher', nrow(xs) == 40L && all(xs$Med > xs$K))
report('Variant mean GMM ARI below K\'s tau (variant x condition)', paste(sum(xg$Mean < xg$K), 'of', nrow(xg)),
       'generally lower', nrow(xg) == 40L && mean(xg$Mean < xg$K) >= 0.9)

cat('\n== Supplementary Figures S11-S12 and the no-dropout section ==\n')
p <- rd('no_dropout_vs_midpoint0_paired_comparison.csv')
coverage('Paired comparison: 16 settings x 10 methods x 7 metrics, 10 replicates each',
         nrow(p) == 1120L && all(p$N == 10L) && uniqueN(p$ParamID) == 16L && uniqueN(p$Method) == 10L &&
           uniqueN(p$Metric) == 7L && nrow(unique(p[, .(ParamID, Method, Metric)])) == 1120L)
u <- p[UniqueCondition == TRUE]
gmm <- p[Metric == 'ARI_gmm_pc10']
best <- gmm[, .(Best = Method[which.max(NoDropoutMean)], Worst = Method[which.min(NoDropoutMean)]), by = ParamID]
report('PCP highest / PcaGrid lowest GMM ARI without dropout (16 settings)',
       paste(sum(best$Best == 'PCP'), sum(best$Worst == 'PcaGrid'), sep = ' / '), 'every condition',
       nrow(best) == 16L && all(best$Best == 'PCP') && all(best$Worst == 'PcaGrid'))
top_other <- function(col) u[Metric == 'ARI_gmm_pc10' & Method != 'PCP', .(Top = Method[which.max(get(col))]), by = ParamID]
t_nd <- top_other('NoDropoutMean'); t_m0 <- top_other('Midpoint0Mean')
report('K\'s tau top among non-PCP methods, no dropout (unique)', paste(sum(t_nd$Top == "K's tau"), 'of', nrow(t_nd)),
       '13 of the 15 unique conditions', sum(t_nd$Top == "K's tau") == 13L && nrow(t_nd) == 15L)
report('K\'s tau top among non-PCP methods, midpoint 0 (unique)', paste(sum(t_m0$Top == "K's tau"), 'of', nrow(t_m0)),
       'as with the midpoint-0 background', sum(t_m0$Top == "K's tau") == 13L && nrow(t_m0) == 15L)
dg <- u[Metric == 'ARI_gmm_pc10' & Method != 'PcaGrid', mean(Difference)]
report('Mean GMM ARI difference (no dropout - midpoint 0), non-PcaGrid', r3(dg), '0.10 lower', r2(dg) == '-0.10')
kk <- u[Metric == 'k_gmm_pc10' & Method != 'PcaGrid', .(ND = mean(NoDropoutMean), M0 = mean(Midpoint0Mean))]
report('Mean BIC-selected components: no dropout / midpoint 0', paste(sprintf('%.2f', unlist(kk)), collapse = ' / '),
       '9.6 vs 7.5', sprintf('%.1f', kk$ND) == '9.6' && sprintf('%.1f', kk$M0) == '7.5')
km <- p[Metric %in% c('ARI_kmeans_pc10', 'ARI_louvain_pc10') & Method != 'PcaGrid', .(Min = min(NoDropoutMean)), by = Metric]
report('Lowest mean k-means / Louvain ARI without dropout, non-PcaGrid', paste(r3(km$Min), collapse = ' / '),
       'close to 1 for most methods', all(km$Min > 0.8))
pg <- gmm[ParamID == 1L & Method == 'PcaGrid', NoDropoutMean]
report('PcaGrid GMM ARI, unperturbed data without dropout', sprintf('%.4f', pg), 'near-zero', pg < 0.01)

cat(sprintf('\n%d check(s) failed.\n', failures))
if (failures) quit(status = 1L)
