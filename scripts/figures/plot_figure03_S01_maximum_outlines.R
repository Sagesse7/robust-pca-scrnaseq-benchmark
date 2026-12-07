#!/usr/bin/env Rscript
# Figure 3 and Supplementary Figure S1 with black outlines on column maxima.
# Values, layout, cell size, fonts and colours are those of plot_simulation1_clustering_combined.R
# and plot_simulation_support_from_source_data.R. In addition, a black outline marks the highest
# unrounded mean in each column (ARI and NMI separately in Figure 3; ARI in Figure S1), and the
# colour bar is drawn with 600 colour steps, so that it exceeds 300 ppi at print size.
#
# Usage (from the repository root):
#   Rscript scripts/figures/plot_figure03_S01_maximum_outlines.R [--source-data=Source_Data] [--output-dir=figures]
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(svglite); library(rsvg) })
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

conditions <- c('Dropout midpoint', 'Doublet fraction', 'Shifted-cell fraction', 'Shift magnitude')
level_sets <- list(c('-1', '0', '1', '2', '3'), c('2%', '5%', '8%', '10%', '15%'),
                   c('2%', '4%', '6%', '8%', '10%'), c('1.5', '2', '3', '4', '5'))
maps <- rbindlist(lapply(seq_along(conditions), function(i)
  data.table(PerturbationCondition = conditions[i], Level = level_sets[[i]],
             LevelKey = paste(i, seq_along(level_sets[[i]]), sep = '__'))))
level_labels <- setNames(maps$Level, maps$LevelKey)
fill_scale <- function(name) scale_fill_viridis_c(option = 'E', limits = c(0, 1), oob = scales::squish,
                                                  breaks = c(0, 0.5, 1), name = name)
bar <- guides(fill = guide_colourbar(barwidth = grid::unit(28, 'mm'), barheight = grid::unit(2, 'mm'),
                                     title.position = 'left', nbin = 600))
outline_layer <- function(d)
  geom_tile(data = d[IsMaximum == TRUE], fill = NA, colour = '#151515', linewidth = 0.28, show.legend = FALSE)
# The stored flag must equal the highest unrounded mean of each column.
check_flags <- function(d, value, by) {
  d[, Recomputed := abs(get(value) - max(get(value))) < 1e-12, by = by]
  stopifnot(d[, sum(IsMaximum), by = by][, all(V1 == 1L)], identical(d$Recomputed, d$IsMaximum))
  d[, Recomputed := NULL]
}

# ---- Figure 3: GMM PC10 ARI and NMI ----
z <- fread(file.path(sd, 'Figure03_simulation1_gmm_pc10_clustering_ari_nmi_maximum_source_data.csv'))
stopifnot(nrow(z) == 400L, all(z$N == 10L), all(is.finite(z$Mean)))
z[, Level := as.character(Level)]
z <- merge(z, maps, by = c('PerturbationCondition', 'Level'), all.x = TRUE, sort = FALSE)
stopifnot(!anyNA(z$LevelKey))
check_flags(z, 'Mean', c('Metric', 'PerturbationCondition', 'Level'))
z[, `:=`(Label = sprintf('%.2f', fifelse(abs(Mean) < 0.005, 0, Mean)),
         TextColour = ifelse(Mean < 0.43, 'white', '#151515'))]
z[, `:=`(Metric = factor(Metric, c('ARI', 'NMI')), PerturbationCondition = factor(PerturbationCondition, conditions),
         Method = factor(Method, PUBLICATION_METHOD_ORDER), LevelKey = factor(LevelKey, maps$LevelKey))]
p3 <- ggplot(z, aes(LevelKey, Method, fill = Mean)) +
  geom_tile(colour = 'white', linewidth = 0.22) + outline_layer(z) +
  geom_text(aes(label = Label, colour = TextColour), size = 2.0, lineheight = 0.85, show.legend = FALSE) +
  scale_colour_identity() + scale_y_discrete(limits = rev(PUBLICATION_METHOD_ORDER)) +
  scale_x_discrete(labels = level_labels, drop = TRUE) + fill_scale('Score') +
  facet_grid(Metric ~ PerturbationCondition, scales = 'free_x', space = 'free_x', switch = 'y') +
  labs(x = NULL, y = NULL) + bar + theme_heatmap(6.2) +
  theme(legend.position = 'bottom',
        legend.title = element_text(size = 6.8, margin = margin(r = 12)), legend.text = element_text(size = 6.3),
        strip.placement = 'outside', strip.background = element_rect(fill = '#F1F1F1', colour = NA),
        strip.text.x = element_text(size = 7.4, face = 'bold'),
        strip.text.y.left = element_text(size = 6.8, face = 'bold', angle = 0, margin = margin(2, 1, 2, 1)),
        axis.text.x = element_text(size = 6.7, angle = 0, hjust = 0.5, vjust = 1),
        axis.text.y = element_text(size = 6.9),
        panel.spacing.x = grid::unit(1.2, 'mm'), panel.spacing.y = grid::unit(1.3, 'mm'),
        plot.margin = margin(3, 4, 3, 3))
save_pub_r(p3, file.path(out, 'Simulation_1', 'Figure03_simulation1_gmm_pc10_clustering_ari_nmi'), 178, 128)

# ---- Figure S1: GMM PC10 ARI with BIC-selected G ----
s <- fread(file.path(sd, 'FigureS01_simulation1_gmm_pc10_ari_with_k_maximum_source_data.csv'))
stopifnot(nrow(s) == 200L, all(s$N == 10L), all(is.finite(s$MeanARI)))
s[, Level := as.character(Level)]
s <- merge(s, maps, by = c('PerturbationCondition', 'Level'), all.x = TRUE, sort = FALSE)
stopifnot(!anyNA(s$LevelKey))
check_flags(s, 'MeanARI', c('PerturbationCondition', 'Level'))
# The outlined S1 cells must be the Figure 3 ARI maxima (same GMM PC10 ARI values).
chk <- merge(s[IsMaximum == TRUE, .(PerturbationCondition = as.character(PerturbationCondition), Level, Method)],
             z[Metric == 'ARI' & IsMaximum == TRUE, .(PerturbationCondition = as.character(PerturbationCondition),
                                                      Level, Method = as.character(Method))],
             by = c('PerturbationCondition', 'Level'))
stopifnot(nrow(chk) == 20L, all(chk$Method.x == chk$Method.y))
s[, `:=`(Label = sprintf('%.2f\nG=%.1f', fifelse(abs(MeanARI) < 0.005, 0, MeanARI), MeanG),
         TextColour = ifelse(MeanARI < 0.43, 'white', '#151515'))]
s[, `:=`(PerturbationCondition = factor(PerturbationCondition, conditions),
         Method = factor(Method, PUBLICATION_METHOD_ORDER), LevelKey = factor(LevelKey, maps$LevelKey))]
p1 <- ggplot(s, aes(LevelKey, Method, fill = MeanARI)) +
  geom_tile(colour = 'white', linewidth = 0.22) + outline_layer(s) +
  geom_text(aes(label = Label, colour = TextColour), size = 2.05, lineheight = 0.95, show.legend = FALSE) +
  scale_colour_identity() + scale_y_discrete(limits = rev(PUBLICATION_METHOD_ORDER)) +
  scale_x_discrete(labels = level_labels, drop = TRUE) + fill_scale('ARI') +
  facet_wrap(~PerturbationCondition, ncol = 2, scales = 'free_x', axes = 'all_y') +
  labs(x = NULL, y = NULL) + bar + theme_heatmap(6.2) +
  theme(legend.position = 'bottom',
        legend.title = element_text(size = 6.8, margin = margin(r = 12)),
        strip.background = element_rect(fill = '#F1F1F1', colour = NA),
        strip.text.x = element_text(size = 7.4, face = 'bold'),
        axis.text.x = element_text(size = 6.7, angle = 0, hjust = 0.5, vjust = 1),
        axis.text.y = element_text(size = 6.9),
        panel.spacing.x = grid::unit(4, 'mm'), panel.spacing.y = grid::unit(4, 'mm'),
        plot.margin = margin(3, 4, 3, 3))
save_pub_r(p1, file.path(out, 'Appendix', 'FigureS01_simulation1_gmm_pc10_ari_with_k'), 178, 155)
cat('Figure 3 outlined cells:', sum(z$IsMaximum), ' Figure S1 outlined cells:', sum(s$IsMaximum), '\n')
