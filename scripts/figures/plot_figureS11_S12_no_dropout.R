#!/usr/bin/env Rscript
# Supplementary Figures S11 and S12: clustering without background dropout.
#   S11 : FigureS11_no_dropout_baseline_source_data.csv (unperturbed counts, GMM/k-means/Louvain, PC10/PC20)
#   S12 : FigureS12_no_dropout_gmm_pc10_source_data.csv (GMM PC10, single perturbations, column maxima)
# Heatmap design of Figures 3 and S1-S3; S12 has black outlines on column maxima, S11 has none.
#
# Usage (from the repository root):
#   Rscript scripts/figures/plot_figureS11_S12_no_dropout.R [--source-data=Source_Data] [--output-dir=figures]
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
dir.create(file.path(out, 'Appendix'), recursive = TRUE, showWarnings = FALSE)

# Center the colorbar title on the bar (save_pub_r does this only for Figure03/S01-S03 stems).
center_colourbar_title <- function(stem, label, width_mm) {
  svg_file <- paste0(stem, ".svg")
  doc <- xml2::read_xml(svg_file)
  title <- xml2::xml_find_all(doc, paste0("//*[local-name()='text' and text()='", label, "']"))
  bar <- xml2::xml_find_all(doc, "//*[local-name()='image']")
  stopifnot(length(title) == 1L, length(bar) == 1L)
  style <- xml2::xml_attr(title, "style")
  size <- as.numeric(sub(".*font-size: ([0-9.]+)px.*", "\\1", style))
  family <- sub('.*font-family: "([^"]+)".*', "\\1", style)
  metrics <- systemfonts::glyph_info(strsplit(label, "", fixed = TRUE)[[1]],
                                     family = family, size = size, res = 7200)
  ink_top <- max(metrics$y_bearing) / 100
  ink_bottom <- min(metrics$y_bearing - metrics$height) / 100
  center <- as.numeric(xml2::xml_attr(bar, "y")) + as.numeric(xml2::xml_attr(bar, "height")) / 2
  xml2::xml_attr(title, "y") <- sprintf("%.3f", center + (ink_top + ink_bottom) / 2)
  xml2::write_xml(doc, svg_file)
  rsvg::rsvg_pdf(svg_file, paste0(stem, ".pdf"))
  rsvg::rsvg_png(svg_file, paste0(stem, ".png"), width = round(width_mm / 25.4 * 240))
}

heat_theme <- theme(legend.position = 'bottom',
  legend.title = element_text(size = 6.8, margin = margin(r = 12)), legend.text = element_text(size = 6.3),
  strip.placement = 'outside', strip.background = element_rect(fill = '#F1F1F1', colour = NA),
  strip.text.x = element_text(size = 7.4, face = 'bold'),
  strip.text.y.left = element_text(size = 6.8, face = 'bold', angle = 0, margin = margin(2, 1, 2, 1)),
  axis.text.x = element_text(size = 6.7, angle = 0, hjust = .5, vjust = 1), axis.text.y = element_text(size = 6.9),
  panel.spacing.x = grid::unit(1.2, 'mm'), panel.spacing.y = grid::unit(1.3, 'mm'), plot.margin = margin(3, 4, 3, 3))
fill_scale <- scale_fill_viridis_c(option = 'E', limits = c(0, 1), oob = scales::squish, breaks = c(0, .5, 1), name = 'Score')
bar <- guides(fill = guide_colourbar(barwidth = grid::unit(28, 'mm'), barheight = grid::unit(2, 'mm'), title.position = 'left', nbin = 600))
lab <- function(d) d[, `:=`(Label = sprintf('%.2f', Mean), TextColour = ifelse(Mean < .43, 'white', '#151515'))]

# ---- Figure S11: unperturbed data without dropout ----
b <- lab(fread(file.path(sd, 'FigureS11_no_dropout_baseline_source_data.csv')))
stopifnot(nrow(b) == 120L, all(b$N == 10L), all(b$Condition == 'clean'))
b[, `:=`(Metric = factor(Metric, c('ARI', 'NMI')), Algorithm = factor(Algorithm, c('GMM', 'k-means', 'Louvain')),
         Method = factor(Method, PUBLICATION_METHOD_ORDER), PCLabel = factor(paste0('PC', PCs), c('PC10', 'PC20')))]
stopifnot(!anyNA(b$Metric), !anyNA(b$Algorithm), !anyNA(b$Method))
p <- ggplot(b, aes(PCLabel, Method, fill = Mean)) + geom_tile(colour = 'white', linewidth = .22) +
  geom_text(aes(label = Label, colour = TextColour), size = 2.0, lineheight = .85, show.legend = FALSE) +
  scale_colour_identity() + scale_y_discrete(limits = rev(PUBLICATION_METHOD_ORDER)) + scale_x_discrete(drop = TRUE) +
  fill_scale + facet_grid(Metric ~ Algorithm, switch = 'y') + labs(x = NULL, y = NULL) + bar + theme_heatmap(6.2) + heat_theme
W11 <- 71.40; stem11 <- file.path(out, 'Appendix', 'FigureS11_no_dropout_baseline')
save_pub_r(p, stem11, W11, 128)
center_colourbar_title(stem11, 'Score', W11)

# ---- Figure S12: GMM, PC10, single perturbations without background dropout ----
map <- data.table(
  PerturbationCondition = rep(c('Doublet fraction', 'Shifted-cell fraction', 'Shift magnitude'), each = 5),
  Level = c('2%', '5%', '8%', '10%', '15%', '2%', '4%', '6%', '8%', '10%', '1.5', '2', '3', '4', '5'),
  LevelKey = paste(rep(1:3, each = 5), rep(1:5, 3), sep = '__'))
h <- fread(file.path(sd, 'FigureS12_no_dropout_gmm_pc10_source_data.csv'), colClasses = list(character = 'Level'))
h <- lab(merge(h, map, by = c('PerturbationCondition', 'Level'), all.x = TRUE, sort = FALSE))
stopifnot(nrow(h) == 300L, all(h$N == 10L), !anyNA(h$LevelKey))
# The stored flag must equal the highest unrounded mean of each column.
h[, Recomputed := abs(Mean - max(Mean)) < 1e-12, by = .(Metric, LevelKey)]
stopifnot(identical(h$Recomputed, h$IsMaximum), all(h[, sum(IsMaximum), by = .(Metric, LevelKey)]$V1 == 1L))
h[, Recomputed := NULL]
h[, `:=`(Metric = factor(Metric, c('ARI', 'NMI')), Method = factor(Method, PUBLICATION_METHOD_ORDER),
         PerturbationCondition = factor(PerturbationCondition, c('Doublet fraction', 'Shifted-cell fraction', 'Shift magnitude')),
         LevelKey = factor(LevelKey, map$LevelKey))]
p <- ggplot(h, aes(LevelKey, Method, fill = Mean)) + geom_tile(colour = 'white', linewidth = .22) +
  geom_tile(data = h[IsMaximum == TRUE], fill = NA, colour = '#151515', linewidth = .28, show.legend = FALSE) +
  geom_text(aes(label = Label, colour = TextColour), size = 2.0, lineheight = .85, show.legend = FALSE) +
  scale_colour_identity() + scale_y_discrete(limits = rev(PUBLICATION_METHOD_ORDER)) +
  scale_x_discrete(labels = setNames(map$Level, map$LevelKey), drop = TRUE) + fill_scale +
  facet_grid(Metric ~ PerturbationCondition, scales = 'free_x', space = 'free_x', switch = 'y') +
  labs(x = NULL, y = NULL) + bar + theme_heatmap(6.2) + heat_theme
W12 <- 138.24; stem12 <- file.path(out, 'Appendix', 'FigureS12_no_dropout_gmm_pc10')
save_pub_r(p, stem12, W12, 128)
center_colourbar_title(stem12, 'Score', W12)
cat('S12 maxima:', h[IsMaximum == TRUE, paste(Metric, PerturbationCondition, Level, Method)], sep = '\n')
