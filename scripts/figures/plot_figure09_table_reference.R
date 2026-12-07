#!/usr/bin/env Rscript
# Figure 9: method comparison. The drawing code is that of plot_main_figures_02_09.R. The evidence
# row cites Figure 3 only for the doublet/mean-shift GMM column (Supplementary Figures S2 and S3
# show k-means and Louvain, not GMM) and Supplementary Table S2 for the dropout GMM column, as in
# Figure09_evidence_table.csv.
#
# Run in a UTF-8 locale (e.g. LANG=en_US.UTF-8) so that the +/-, minus and en-dash glyphs render.
#
# Usage (from the repository root):
#   Rscript scripts/figures/plot_figure09_table_reference.R [--source-data=Source_Data] [--output-dir=figures]
suppressPackageStartupMessages({
  library(data.table); library(grid); library(ragg); library(rsvg); library(svglite)
})
script <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1])
root <- dirname(dirname(dirname(normalizePath(script))))
args <- commandArgs(TRUE)
arg <- function(name, default) {
  hit <- sub(paste0('^--', name, '='), '', grep(paste0('^--', name, '='), args, value = TRUE))
  if (length(hit)) hit[length(hit)] else default
}
source_data_dir <- normalizePath(arg('source-data', file.path(root, 'Source_Data')), mustWork = TRUE)
out <- arg('output-dir', file.path(root, 'figures'))
dir.create(file.path(out, 'main_paper'), recursive = TRUE, showWarnings = FALSE)
tmp_dir <- tempfile('figure09_'); dir.create(tmp_dir)

save_drawable <- function(draw, stem, width_mm, height_mm, bg = "white") {
  width_in <- width_mm / 25.4
  height_in <- height_mm / 25.4
  svg_file <- paste0(stem, ".svg")
  pdf_file <- paste0(stem, ".pdf")
  png_file <- paste0(stem, ".png")

  svglite(svg_file, width = width_in, height = height_in, bg = bg,
          system_fonts = list(sans = "Arial"))
  draw()
  dev.off()
  rsvg_pdf(svg_file, pdf_file)

  agg_png(png_file, width = width_in, height = height_in,
          units = "in", res = 220, background = bg)
  draw()
  dev.off()
  invisible(c(pdf = pdf_file, svg = svg_file, png = png_file))
}

# Figure 9: method map and empirical evidence index
# Contract: theoretical identity is descriptive; + / +/- / - are explicitly
# qualitative summaries that direct readers to quantitative result figures.
# -----------------------------------------------------------------------------

method_summary_file <- file.path(source_data_dir, "Figure09_method_summary_source_data.csv")
if (!file.exists(method_summary_file)) stop("Missing Figure 9 summary data: ", method_summary_file)
method_summary <- fread(method_summary_file)
method_summary[, Proposed := Method %in% c("Winsor", "Quad", "Ball", "Shell", "LR")]

metric_cols <- c(
  "Doublets / mean shifts", "Dropout", "PC-wise", "Subspace", "Clustering",
  "Runtime"
)
score_fill <- c("+" = "#DCECE7", "+/-" = "#EEE9D7", "-" = "#E8EAEC")
score_label <- c("+" = "+", "+/-" = "±", "-" = "−")

draw_figure09 <- function() {
  grid.newpage()
  grid.rect(gp = gpar(fill = "white", col = NA))
  x0 <- 0.025
  x1 <- 0.985
  widths <- c(0.12, 0.19, rep(0.115, 6))
  widths <- widths / sum(widths) * (x1 - x0)
  edges <- c(x0, x0 + cumsum(widths))
  centers <- (head(edges, -1) + tail(edges, -1)) / 2

  group_y0 <- 0.925
  group_y1 <- 0.985
  group_spec <- list(
    c(1, 2, "Method characteristics", "#F1F1F1"),
    c(3, 4, "GMM clustering", "#F1F1F1"),
    c(5, 6, "Stability", "#F1F1F1"),
    c(7, 7, "Clustering", "#F1F1F1"),
    c(8, 8, "Feasibility", "#F1F1F1")
  )
  for (g in group_spec) {
    a <- as.integer(g[[1]]); b <- as.integer(g[[2]])
    grid.rect(
      x = unit((edges[a] + edges[b + 1]) / 2, "npc"),
      y = unit((group_y0 + group_y1) / 2, "npc"),
      width = unit(edges[b + 1] - edges[a], "npc"),
      height = unit(group_y1 - group_y0, "npc"),
      gp = gpar(fill = g[[4]], col = "white", lwd = 0.8)
    )
    grid.text(g[[3]], unit((edges[a] + edges[b + 1]) / 2, "npc"),
              unit((group_y0 + group_y1) / 2, "npc"),
              gp = gpar(fontfamily = "Arial", fontsize = 8.2, fontface = "bold", col = "#26323A"))
  }

  headers <- c("Method", "Mechanism", metric_cols)
  header_y0 <- 0.865
  header_y1 <- group_y0
  for (j in seq_along(headers)) {
    grid.rect(x = unit(centers[j], "npc"), y = unit((header_y0 + header_y1) / 2, "npc"),
              width = unit(widths[j], "npc"), height = unit(header_y1 - header_y0, "npc"),
              gp = gpar(fill = "#FAFAFA", col = "white", lwd = 0.8))
    header_label <- if (headers[j] == "Doublets / mean shifts") "Doublets /\nmean shifts" else headers[j]
    grid.text(header_label, unit(centers[j], "npc"), unit((header_y0 + header_y1) / 2, "npc"),
              gp = gpar(fontfamily = "Arial", fontsize = 7.1, fontface = "bold", col = "#30363B",
                        lineheight = 0.92))
  }

  body_y0 <- 0.145
  body_y1 <- header_y0
  row_h <- (body_y1 - body_y0) / nrow(method_summary)
  for (i in seq_len(nrow(method_summary))) {
    yt <- body_y1 - (i - 1) * row_h
    yb <- yt - row_h
    yc <- (yt + yb) / 2
    char_fill <- "#FFFFFF"
    vals <- c(method_summary$Method[i], method_summary$Mechanism[i])
    if (method_summary$Proposed[i]) vals[1] <- paste0("* ", vals[1])
    for (j in 1:2) {
      grid.rect(unit(centers[j], "npc"), unit(yc, "npc"),
                width = unit(widths[j], "npc"), height = unit(row_h, "npc"),
                gp = gpar(fill = char_fill, col = "#D8DDE1", lwd = 0.45))
      grid.text(vals[j], unit(centers[j], "npc"), unit(yc, "npc"),
                gp = gpar(fontfamily = "Arial", fontsize = if (j == 1) 7.7 else 7.2,
                          fontface = if (j == 1) "bold" else "plain",
                          col = "#252A2E", lineheight = 0.92))
    }
    for (k in seq_along(metric_cols)) {
      j <- k + 2
      raw_score <- method_summary[[metric_cols[k]]][i]
      grid.rect(unit(centers[j], "npc"), unit(yc, "npc"),
                width = unit(widths[j], "npc"), height = unit(row_h, "npc"),
                gp = gpar(fill = score_fill[[raw_score]], col = "#D8DDE1", lwd = 0.45))
      grid.text(score_label[[raw_score]], unit(centers[j], "npc"), unit(yc, "npc"),
                gp = gpar(fontfamily = "Arial", fontsize = 9.4, fontface = "bold", col = "#252A2E"))
    }
  }

  evidence <- c(
    "Evidence", "",
    "Fig. 3",
    "Fig. 3;\nTable S2",
    "Figs. S4–S5",
    "Figs. 4–5, 7",
    "Figs. 3, 6;\nFigs. S1–S3",
    "Fig. 8"
  )
  ev_y0 <- 0.075
  ev_y1 <- body_y0
  for (j in seq_along(evidence)) {
    grid.rect(unit(centers[j], "npc"), unit((ev_y0 + ev_y1) / 2, "npc"),
              width = unit(widths[j], "npc"), height = unit(ev_y1 - ev_y0, "npc"),
              gp = gpar(fill = "#F5F7F9", col = "#D8DDE1", lwd = 0.45))
    grid.text(evidence[j], unit(centers[j], "npc"), unit((ev_y0 + ev_y1) / 2, "npc"),
              gp = gpar(fontfamily = "Arial", fontsize = if (j == 1) 6.4 else 6.0,
                        fontface = if (j == 1) "bold" else "plain", col = "#4B555D"))
  }
  grid.text("* Proposed methods     + relatively favorable     ± mixed or condition-dependent     − relatively weak",
            unit(x0, "npc"), unit(0.038, "npc"), just = "left",
            gp = gpar(fontfamily = "Arial", fontsize = 6.1, col = "#4B555D"))
}

save_drawable(
  draw_figure09,
  file.path(tmp_dir, "Figure09_method_comparison"),
  width_mm = 183, height_mm = 110
)

src <- file.path(tmp_dir, paste0('Figure09_method_comparison.', c('pdf', 'svg', 'png')))
dst <- file.path(out, 'main_paper', basename(src))
stopifnot(all(file.copy(src, dst, overwrite = TRUE)))
cat('Figure 9 written to:', dst, sep = '\n')
