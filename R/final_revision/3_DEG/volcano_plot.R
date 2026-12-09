# Volcano plots from the pseudobulk edgeR results (Step_5_DEG_v2.R).
#
# Usage:
#   source("volcano_plot.R")
#   p <- plot_volcano(results, cell_type = "<cell type>", contrast = "<test> vs <ref>")
#   ggsave("volcano.png", p, width = 7, height = 6, dpi = 300)
#   save_volcanoes(results, out_dir = "volcano")      # one PNG per cell type x contrast
#
# x = log2FC (test / ref), y = -log10(P value). Genes are significant when
# FDR < thr_FDR and |log2FC| > log2(thr_FC), the same rule as results$sig.
# The horizontal line is drawn at the largest P value that still has FDR < thr_FDR,
# i.e. exactly where the FDR cutoff falls on this axis.

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
})

volcano_cols <- c(Up = "#e34948", Down = "#2a78d6", "n.s." = "#c3c2b7")
volcano_ink  <- c(primary = "#0b0b0b", secondary = "#52514e", muted = "#898781",
                  grid = "#e1e0d9", axis = "#c3c2b7", surface = "#fcfcfb")

plot_volcano <- function(res, cell_type, contrast, thr_FDR = 0.05, thr_FC = 1.5,
                         n_label = 10, label_genes = NULL) {
  d <- res[res$cell_type == cell_type & res$contrast == contrast, , drop = FALSE]
  if (nrow(d) == 0) stop("No results for cell type '", cell_type, "' and contrast '", contrast, "'")

  sig   <- d$FDR < thr_FDR & abs(d$log2FC) > log2(thr_FC)
  d$dir <- factor(ifelse(sig & d$log2FC > 0, "Up", ifelse(sig & d$log2FC < 0, "Down", "n.s.")),
                  levels = c("Up", "Down", "n.s."))
  d$nlp <- -log10(pmax(d$PValue, .Machine$double.xmin))    # avoid Inf for P = 0
  d     <- d[order(d$dir == "n.s.", decreasing = TRUE), ]  # significant genes drawn on top

  n_dir   <- table(d$dir)
  leg_lab <- c(Up   = sprintf("Up in %s (%d)", sub(" vs .*", "", contrast), n_dir[["Up"]]),
               Down = sprintf("Down in %s (%d)", sub(" vs .*", "", contrast), n_dir[["Down"]]),
               "n.s." = sprintf("Not significant (%d)", n_dir[["n.s."]]))

  # Genes to label: the most significant up and down genes (n_label in total, split
  # between the two sides), plus any requested by name
  lab <- do.call(rbind, lapply(c("Up", "Down"), function(s) {
    x <- d[d$dir == s, , drop = FALSE]
    head(x[order(x$PValue), , drop = FALSE], ceiling(n_label / 2))
  }))
  if (!is.null(label_genes)) lab <- unique(rbind(lab, d[d$gene %in% label_genes, ]))

  x_max <- max(abs(d$log2FC), log2(thr_FC)) * 1.05
  p_cut <- suppressWarnings(max(d$PValue[d$FDR < thr_FDR]))

  reps <- if (all(c("n_rep_test", "n_rep_ref") %in% names(d))) {
    sprintf("  |  %d vs %d replicates", d$n_rep_test[1], d$n_rep_ref[1])
  } else ""

  p <- ggplot(d, aes(log2FC, nlp)) +
    geom_vline(xintercept = c(-1, 1) * log2(thr_FC), colour = volcano_ink[["muted"]],
               linewidth = 0.3, linetype = "22") +
    geom_point(aes(fill = dir), shape = 21, colour = volcano_ink[["surface"]],
               stroke = 0.25, size = 1.8, show.legend = TRUE) +
    scale_fill_manual(values = volcano_cols, labels = leg_lab, drop = FALSE, name = NULL) +
    scale_x_continuous(limits = c(-x_max, x_max)) +
    labs(x = sprintf("log2 fold change (%s)", contrast), y = "-log10(P value)",
         title = cell_type,
         subtitle = sprintf("%s%s  |  FDR < %g, |FC| > %g", contrast, reps, thr_FDR, thr_FC)) +
    theme_minimal(base_size = 11) +
    theme(plot.background  = element_rect(fill = volcano_ink[["surface"]], colour = NA),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = volcano_ink[["grid"]], linewidth = 0.3),
          axis.line        = element_line(colour = volcano_ink[["axis"]], linewidth = 0.3),
          axis.text        = element_text(colour = volcano_ink[["secondary"]]),
          axis.title       = element_text(colour = volcano_ink[["secondary"]]),
          plot.title       = element_text(colour = volcano_ink[["primary"]], face = "bold"),
          plot.subtitle    = element_text(colour = volcano_ink[["secondary"]]),
          legend.text      = element_text(colour = volcano_ink[["primary"]]),
          legend.position  = "top", legend.justification = "left") +
    guides(fill = guide_legend(override.aes = list(size = 3, stroke = 0)))

  if (is.finite(p_cut)) {
    p <- p +
      geom_hline(yintercept = -log10(p_cut), colour = volcano_ink[["muted"]],
                 linewidth = 0.3, linetype = "22") +
      annotate("text", x = x_max, y = -log10(p_cut), label = sprintf("FDR %g", thr_FDR),
               hjust = 1, vjust = -0.5, size = 3, colour = volcano_ink[["muted"]])
  }
  if (nrow(lab) > 0) {
    p <- p + geom_text_repel(data = lab, aes(label = gene), size = 3,
                             colour = volcano_ink[["primary"]], segment.colour = volcano_ink[["muted"]],
                             segment.size = 0.3, min.segment.length = 0, max.overlaps = Inf,
                             box.padding = 0.4, seed = 1)
  }
  p
}

# One PNG per cell type x contrast. only_sig = TRUE skips combinations with no DE genes.
save_volcanoes <- function(res, out_dir, thr_FDR = 0.05, thr_FC = 1.5, n_label = 10,
                           only_sig = FALSE, width = 7, height = 6, dpi = 300) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  combos <- unique(res[, c("contrast", "cell_type")])
  for (i in seq_len(nrow(combos))) {
    d <- res[res$contrast == combos$contrast[i] & res$cell_type == combos$cell_type[i], ]
    if (only_sig && !any(d$FDR < thr_FDR & abs(d$log2FC) > log2(thr_FC))) next
    p  <- plot_volcano(res, combos$cell_type[i], combos$contrast[i], thr_FDR, thr_FC, n_label)
    fn <- gsub("[^A-Za-z0-9._-]+", "_", paste0("volcano_", combos$contrast[i], "_", combos$cell_type[i], ".png"))
    ggsave(file.path(out_dir, fn), p, width = width, height = height, dpi = dpi)
  }
  invisible(list.files(out_dir, pattern = "^volcano_.*\\.png$", full.names = TRUE))
}
