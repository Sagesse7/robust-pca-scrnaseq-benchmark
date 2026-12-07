#!/usr/bin/env Rscript
# Supplementary Figure S10: combined synthetic doublets and gene-subset mean shifts.
#   a : FigureS10a_combined_gmm_pc10_ari_source_data.csv (mean GMM PC10 ARI, column maxima)
#   b : FigureS10b_combined_subspace_pc10_source_data.csv (replicate-level PC10 subspace similarity)
# Panel a uses the heatmap design of Figures 3 and S1-S3; panel b uses the boxplot design of Figure 4.
#
# Usage (from the repository root):
#   Rscript scripts/figures/plot_figureS10_combined_perturbations.R [--source-data=Source_Data] [--output-dir=figures]
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
here <- dirname(normalizePath(script_file)); root <- dirname(dirname(here))
source(file.path(dirname(here), "utils", "figure_style.R"))
args <- commandArgs(TRUE)
arg <- function(name, default) {
  hit <- sub(paste0("^--", name, "="), "", grep(paste0("^--", name, "="), args, value = TRUE))
  if (length(hit)) hit[length(hit)] else default
}
sd <- normalizePath(arg("source-data", file.path(root, "Source_Data")), mustWork = TRUE)
out <- arg("output-dir", file.path(root, "figures"))

sa <- fread(file.path(sd, "FigureS10a_combined_gmm_pc10_ari_source_data.csv"))
sb <- fread(file.path(sd, "FigureS10b_combined_subspace_pc10_source_data.csv"))
stopifnot(nrow(sa) == 150L, all(sa$N == 10L), nrow(sb) == 1200L,
          !anyDuplicated(sa[, .(ParamID, Method)]), !anyDuplicated(sb[, .(ParamID, Method, Replicate)]),
          all(sb[, .N, by = .(ParamID, Method)]$N == 10L))

# ---- condition map: doublet fraction x shifted source-singlet fraction ------
cond <- data.table(
  ParamID = c(1, 12, 16, 7, 22, 23, 8, 24, 25, 9, 26, 27, 11, 28, 29),
  Doublet = rep(c(0, 2, 5, 8, 15), each = 3),
  Shift   = rep(c(0, 2, 10), times = 5))
cond[, Block := factor(paste0(Doublet, "% doublets"), levels = paste0(c(0, 2, 5, 8, 15), "% doublets"))]
cond[, Key := factor(paste(Doublet, Shift, sep = "__"), levels = paste(Doublet, Shift, sep = "__"))]
key_labels <- setNames(paste0(cond$Shift, "%"), as.character(cond$Key))

# ---- panel a: mean GMM ARI heatmap (Figure 3 / S1 parameters) ---------------
# Rows are put in the order used when the published figure was drawn from the run outputs:
# tiles by condition and the method order of the run, points by condition, replicate and
# internal method key. Tile order affects only anti-aliasing at shared tile edges; point order
# determines the seeded jitter in panel b.
run_method_order <- c("PcaGrid", "PcaHubert", "PCP", "PCA", "K's tau", "Winsor", "Quad", "Ball", "Shell", "LR")
method_key <- c(PcaGrid = "Grid", PcaHubert = "Hubert", "K's tau" = "Tau")
key0 <- function(m) fifelse(m %in% names(method_key), method_key[m], m)
a <- merge(sa[, .(ParamID, Method, Mean, SD, N, IsMaximum)], cond, by = "ParamID")
a <- a[order(ParamID, match(Method, run_method_order))]
stopifnot(nrow(a) == 150L)
# The stored flag must equal the highest unrounded mean of each column.
a[, Recomputed := abs(Mean - max(Mean)) < 1e-12, by = ParamID]
stopifnot(identical(a$Recomputed, a$IsMaximum), all(a[, sum(IsMaximum), by = ParamID]$V1 == 1L))
a[, Recomputed := NULL]
a[, Method := factor(Method, levels = PUBLICATION_METHOD_ORDER)]
a[, `:=`(Label = sprintf("%.2f", Mean), TextColour = ifelse(Mean < 0.43, "white", "#151515"))]

pa <- ggplot(a, aes(Key, Method, fill = Mean)) +
  geom_tile(colour = "white", linewidth = 0.22) +
  geom_tile(data = a[IsMaximum == TRUE], fill = NA, colour = "#151515", linewidth = 0.28, show.legend = FALSE) +
  geom_text(aes(label = Label, colour = TextColour), size = 2.0, lineheight = 0.85, show.legend = FALSE) +
  scale_colour_identity() +
  scale_y_discrete(limits = rev(PUBLICATION_METHOD_ORDER)) +
  scale_x_discrete(labels = key_labels, drop = TRUE) +
  scale_fill_viridis_c(option = "E", limits = c(0, 1), oob = scales::squish,
                       breaks = c(0, 0.5, 1), name = "ARI") +
  facet_grid(. ~ Block, scales = "free_x", space = "free_x") +
  labs(x = "Shifted source singlets", y = NULL) +
  guides(fill = guide_colourbar(barwidth = grid::unit(28, "mm"), barheight = grid::unit(2, "mm"),
                                title.position = "left", nbin = 600)) +
  theme_heatmap(6.2) +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 6.8, margin = margin(r = 12)),
    legend.text = element_text(size = 6.3),
    strip.background = element_rect(fill = "#F1F1F1", colour = NA),
    strip.text.x = element_text(size = 7.4, face = "bold"),
    axis.text.x = element_text(size = 6.7, angle = 0, hjust = 0.5, vjust = 1),
    axis.text.y = element_text(size = 6.9),
    axis.title.x = element_text(size = 6.8, margin = margin(t = 3)),
    panel.spacing.x = grid::unit(1.2, "mm"),
    plot.margin = margin(3, 4, 3, 3)
  )

# ---- panel b: subspace similarity (Figure 4 / S8 parameters) -----------------
b <- merge(sb[, .(ParamID, Method, Replicate, SimilarityPC10)], cond, by = "ParamID")
stopifnot(nrow(b) == 1200L, all(b$Doublet > 0))
b <- b[order(ParamID, Replicate, key0(Method), method = "radix")]
series_levels <- c("Doublets only", "+ 2% shifted source singlets", "+ 10% shifted source singlets")
b[, Series := factor(series_levels[match(Shift, c(0, 2, 10))], levels = series_levels)]
b[, DoubletF := factor(Doublet, levels = c(2, 5, 8, 15))]
b[, Method := factor(Method, levels = PUBLICATION_METHOD_ORDER)]
# "Doublets only" uses the Figure 4 box fill so it reads as the same condition.
series_fill <- setNames(c("#D7E0EA", "#8FA9C4", "#3F6A94"), series_levels)

pb <- ggplot(b, aes(DoubletF, SimilarityPC10, fill = Series)) +
  geom_boxplot(position = position_dodge2(width = 0.70, preserve = "single"),
               width = 0.62, outlier.shape = NA, colour = "#333333", linewidth = 0.28) +
  geom_point(position = position_jitterdodge(jitter.width = 0.10, jitter.height = 0,
                                             dodge.width = 0.70, seed = 405L),
             size = 0.28, alpha = 0.22, colour = "#222222", show.legend = FALSE) +
  facet_wrap(~Method, ncol = 5) +
  coord_cartesian(ylim = c(0, 1.02)) +
  scale_y_continuous(breaks = c(0, 0.5, 1)) +
  scale_fill_manual(values = series_fill, name = NULL) +
  labs(x = "Doublet fraction (%)", y = "Subspace similarity (PC10)") +
  theme_journal(5.2) +
  theme(
    legend.position = "top", legend.justification = "left",
    legend.margin = margin(0, 0, 0, 0), legend.box.spacing = grid::unit(1.5, "mm"),
    legend.text = element_text(size = 6.3),
    strip.text = element_text(size = 6.3, face = "bold"),
    axis.text = element_text(size = 6.3),
    axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 1, margin = margin(t = 2, b = 0)),
    axis.ticks.length.x = unit(0.7, "mm"),
    axis.title = element_text(size = 6.5),
    axis.title.x = element_text(margin = margin(t = 4)),
    panel.spacing = unit(1.2, "mm")
  )

# Panel a uses the tile size of the submitted Figures 3 and S2-S3 (about 7.43 x 5.27 mm):
# 15 columns + 4 facet gaps of 1.2 mm wide, 10 rows high. Panel b keeps its facet size.
PA_W <- as.numeric(Sys.getenv("PA_W", "123.53"))   # panel area incl. small axis expansion; fitted
PA_H <- as.numeric(Sys.getenv("PA_H", "53.49"))
pa_row <- (pa | plot_spacer()) + plot_layout(widths = unit(c(PA_W, 1), c("mm", "null")))
fig <- (pa_row / pb) + plot_layout(heights = unit(c(PA_H, 1), c("mm", "null"))) +
  plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(size = 8, face = "bold"))
stem <- file.path(out, "Appendix", "FigureS10_combined_perturbations")
# Height 158 mm keeps the figure and its legend within the supplement text block at full width.
save_pub_r(fig, stem, width_mm = 178, height_mm = as.numeric(Sys.getenv("FIG_H", "158.00")))

# save_pub_r() centers the colorbar title on the bar only for files named
# Figure03/S01-S03. Apply the same SVG adjustment here, then re-render PDF/PNG.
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
center_colourbar_title(stem, "ARI", 178)

cat("Panel a cells:", nrow(a), " Panel b points:", nrow(b), " maxima:", sum(a$IsMaximum), "\n")
