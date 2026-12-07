#!/usr/bin/env Rscript
# Supplementary Figure S9: gene-level MAD and default versus SVD-rotated PcaGrid in the
# baseline simulation (background dropout midpoint 0, 10 replicates, benchmark preprocessing).
#   a   : FigureS09a_pcagrid_gene_mad_source_data.csv (replicate 1, seed 13346)
#   b-d : FigureS09b-d_pcagrid_replicate_metrics_source_data.csv (seeds 13346-13355)
#
# Usage (from the repository root):
#   Rscript scripts/figures/plot_figureS09_pcagrid_diagnostics.R [--source-data=Source_Data] [--output-dir=figures]
suppressPackageStartupMessages({ library(ggplot2); library(data.table); library(patchwork) })
script <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1])
here <- dirname(normalizePath(script)); root <- dirname(dirname(here))
source(file.path(dirname(here), 'utils', 'figure_style.R'))
args <- commandArgs(TRUE)
arg <- function(name, default) {
  hit <- sub(paste0('^--', name, '='), '', grep(paste0('^--', name, '='), args, value = TRUE))
  if (length(hit)) hit[length(hit)] else default
}
sd <- normalizePath(arg('source-data', file.path(root, 'Source_Data')), mustWork = TRUE)
out <- arg('output-dir', file.path(root, 'figures'))

z <- fread(file.path(sd, 'FigureS09a_pcagrid_gene_mad_source_data.csv'), colClasses = list(character = 'DominantComponent'))
z[is.na(DominantComponent), DominantComponent := '']
r <- fread(file.path(sd, 'FigureS09b-d_pcagrid_replicate_metrics_source_data.csv'))
stopifnot(nrow(z) == 1989L, nrow(r) == 30L, uniqueN(r$Replicate) == 10L,
          sum(z$DominantComponent != '') >= 1L, max(z$MAD) < 2.25, max(r$PC1_MAD) < 4.3)
nm <- c('PcaGrid (default)', 'PcaGrid (SVD-rotated)', 'PCA')
best_gene <- mean(unique(r[, .(Replicate, BestSingleGeneMAD)])$BestSingleGeneMAD)
lab <- c('PcaGrid\n(default)', 'PcaGrid\n(SVD-rotated)', 'PCA')
grid_col <- METHOD_GROUP_POINTS[['Reference']]
cols <- setNames(c(grid_col, grid_col, METHOD_COLORS[['PCA']]), lab)
fm <- function(x) factor(lab[match(x, nm)], levels = lab)
base <- 8; txt <- (base - 1) / .pt
# a: x = zero fraction of each gene, y = MAD of that gene (one replicate)
pa <- ggplot(z, aes(ZeroFraction, MAD)) +
  geom_vline(xintercept = 0.5, linetype = 'dashed', colour = '#6C6C6C', linewidth = 0.35) +
  geom_point(colour = '#A9B2B7', size = 0.55, alpha = 0.6) +
  geom_point(data = z[DominantComponent != ''], shape = 17, size = 1.6, colour = grid_col) +
  annotate('segment', x = 0.575, xend = 0.522, y = 1.90, yend = 1.90, colour = '#404040', linewidth = 0.3,
           arrow = arrow(length = grid::unit(1.1, 'mm'), type = 'closed')) +
  annotate('text', x = 0.585, y = 1.90, label = 'Dominant genes of\nPcaGrid PC1\u2013PC10', hjust = 0, vjust = 0.5,
           size = txt, family = 'Arial', lineheight = 0.9, colour = '#202020') +
  scale_x_continuous(breaks = seq(0, 1, 0.25), limits = c(0, 1)) +
  scale_y_continuous(limits = c(0, 2.25), breaks = seq(0, 2, 0.5)) +
  labs(x = 'Fraction of cells with zero counts', y = 'MAD after standardization', title = 'Individual genes') +
  theme_journal(base)
# b-d: x = method, y = metric; one point per simulation replicate
dot <- function(d, ylab, ttl, lims, brk) {
  ggplot(d, aes(M, Value, colour = M)) +
    geom_point(shape = 16, size = 1.9, position = position_jitter(width = 0.12, height = 0, seed = 2)) +
    scale_colour_manual(values = cols, guide = 'none') +
    scale_y_continuous(limits = lims, breaks = brk) +
    scale_x_discrete(expand = expansion(add = 0.5)) +
    labs(x = NULL, y = ylab, title = ttl) + theme_journal(base) +
    theme(axis.text.x = element_text(lineheight = 0.9))
}
pb <- dot(r[, .(M = fm(Method), Value = MedianLargestSquaredLoading_PC1toPC10)],
          'Largest squared gene loading\n(median over PC1\u2013PC10)', 'Loading concentration', c(0, 1), seq(0, 1, 0.25))
pc <- dot(r[, .(M = fm(Method), Value = PC1_MAD)], 'MAD of PC1 scores', 'First component', c(0, 4.3), 0:4) +
  geom_hline(yintercept = best_gene, linetype = 'dotted', colour = '#6C6C6C', linewidth = 0.4) +
  annotate('text', x = 3.45, y = best_gene - 0.25, label = 'Best single gene', hjust = 1, vjust = 0.5,
           size = txt, family = 'Arial', colour = '#404040')
pd <- dot(r[, .(M = fm(Method), Value = GMM_ARI_PC10)], 'GMM ARI (PC10)', 'Clustering agreement', c(-0.03, 1), seq(0, 1, 0.25))
fig <- (free(pa, type = 'label', side = 'b') + pb + pc + pd) + plot_layout(ncol = 2) + plot_annotation(tag_levels = 'a')
save_pub_r(fig, file.path(out, 'Appendix', 'FigureS09_PcaGrid_diagnostics'), 166, 112)

# ---- values quoted in the Supplementary text ----
w <- dcast(r, Replicate ~ Method, value.var = c('GMM_ARI_PC10', 'PC1_MAD', 'MedianLargestSquaredLoading_PC1toPC10'))
cat(sprintf('genes %d-%d\n', min(r$Genes), max(r$Genes)))
cat(sprintf('default median largest squared loading %.3f-%.3f\n',
            min(w[['MedianLargestSquaredLoading_PC1toPC10_PcaGrid (default)']]),
            max(w[['MedianLargestSquaredLoading_PC1toPC10_PcaGrid (default)']])))
ratio <- w[['PC1_MAD_PcaGrid (SVD-rotated)']] / w[['PC1_MAD_PcaGrid (default)']]
cat(sprintf('PC1 MAD ratio rotated/default %.3f-%.3f\n', min(ratio), max(ratio)))
cat(sprintf('mean GMM ARI: default %.3f, rotated %.3f, PCA %.3f\n', mean(w[['GMM_ARI_PC10_PcaGrid (default)']]),
            mean(w[['GMM_ARI_PC10_PcaGrid (SVD-rotated)']]), mean(w[['GMM_ARI_PC10_PCA']])))
cat(sprintf('rotated < PCA in GMM ARI: %d of 10 replicates\n',
            sum(w[['GMM_ARI_PC10_PcaGrid (SVD-rotated)']] < w[['GMM_ARI_PC10_PCA']])))
cat(sprintf('zero fraction of dominant genes (default PcaGrid, PC1-PC10): %.4f-%.4f\n',
            min(r$DominantGeneZeroFractionMin, na.rm = TRUE), max(r$DominantGeneZeroFractionMax, na.rm = TRUE)))
