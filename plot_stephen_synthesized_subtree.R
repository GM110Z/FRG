#!/usr/bin/env Rscript
# Replaces the six original accessions in the no-LRS4 figure with Stephen's
# corresponding "Selected" accessions (Ideas for FRG hits.xlsx, Sheet2).
suppressPackageStartupMessages({
    library(ape)
    library(ggtree)
    library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
    stop("Usage: Rscript plot_stephen_synthesized_subtree.R MIDPOINT_TREE OUTPUT_PREFIX")
}
tree_path <- args[1L]
prefix <- args[2L]

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE))
tips <- read.delim(file.path(script_dir, "../inputs/stephen_no_LRS4_panel.tsv"),
                   colClasses = "character", quote = "", comment.char = "")
required <- c("protein_id", "family", "role", "colour")
if (!all(required %in% names(tips)) || nrow(tips) < 2L ||
    anyNA(tips[required]) || any(!nzchar(tips$protein_id)) ||
    anyDuplicated(tips$protein_id)) {
    stop("The panel table needs at least two distinct accessions with labels, roles and colours.")
}

tree <- ape::read.tree(tree_path)
if (!inherits(tree, "phylo") || !ape::is.rooted(tree)) {
    stop("Supply the midpoint-rooted IQ-TREE Newick file.")
}
if (anyDuplicated(tree$tip.label)) {
    stop("Input tree has duplicate accession labels.")
}
missing <- setdiff(tips$protein_id, tree$tip.label)
if (length(missing)) {
    stop("Required accessions missing from tree: ", paste(missing, collapse = ", "))
}
if (is.null(tree$edge.length) || any(!is.finite(tree$edge.length)) ||
    any(tree$edge.length < 0)) {
    stop("The scale bar requires finite, non-negative branch lengths.")
}

subtree <- ape::ladderize(ape::keep.tip(tree, tips$protein_id), right = FALSE)
subtree$node.label <- NULL
figure <- ggtree(subtree, ladderize = FALSE, linewidth = 0.55, colour = "#535353")
plot_tips <- figure$data[figure$data$isTip, c("label", "x", "y")]
tip_index <- match(plot_tips$label, tips$protein_id)
if (anyNA(tip_index) || length(tip_index) != nrow(tips)) {
    stop("The plotted tips do not match the expected accession list.")
}
plot_tips$display_label <- paste0(tips$family[tip_index], "  (", plot_tips$label, ")")
tip_colours <- setNames(tips$colour, tips$protein_id)
span <- max(plot_tips$x)
if (!is.finite(span) || span <= 0) stop("The subtree has no positive branch lengths.")
scale_choices <- pretty(c(0, span / 4), n = 4)
scale_width <- max(scale_choices[scale_choices > 0 & scale_choices <= span / 4],
                   span / 10)

figure <- figure +
    geom_point(data = plot_tips, aes(x, y, colour = label), inherit.aes = FALSE,
               shape = 8, size = 3.6, stroke = 0.8) +
    geom_text(data = plot_tips, aes(x, y, label = display_label), inherit.aes = FALSE,
              hjust = 0, nudge_x = span * 0.04, size = 3.3) +
    scale_colour_manual(values = tip_colours, guide = "none") +
    annotate("segment", x = 0, xend = scale_width, y = 0.15, yend = 0.15,
             linewidth = 0.55) +
    annotate("text", x = scale_width / 2, y = 0.4,
             label = format(scale_width, trim = TRUE, scientific = FALSE), size = 2.9) +
    coord_cartesian(xlim = c(0, span * 1.8),
                    ylim = c(0, max(plot_tips$y) + 0.5), clip = "off") +
    theme_tree() +
    labs(title = "EfaFRG and Stephen's synthesis selections",
         subtitle = "Subtree of the midpoint-rooted IQ-TREE analysis",
         caption = "Scale bar in substitutions per site. Tip names use the original construct labels.") +
    theme(plot.title = element_text(size = 14, face = "bold"),
          plot.subtitle = element_text(size = 10, colour = "#535353"),
          plot.caption = element_text(size = 8.5, hjust = 0, margin = margin(t = 7)),
          plot.margin = margin(12, 24, 12, 12))

dir.create(dirname(prefix), recursive = TRUE, showWarnings = FALSE)
ape::write.tree(subtree, file = paste0(prefix, ".treefile"), digits = 12)
write.table(tips[match(subtree$tip.label, tips$protein_id), c("protein_id", "family", "role")],
            file = paste0(prefix, "_tips.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
ggsave(paste0(prefix, ".pdf"), figure, width = 9, height = 5.3, bg = "white")
ggsave(paste0(prefix, ".png"), figure, width = 9, height = 5.3, dpi = 300, bg = "white")
cat("Plotted", ape::Ntip(subtree), "verified accessions. Output prefix:", prefix, "\n")
