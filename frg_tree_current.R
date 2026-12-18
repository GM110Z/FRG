suppressPackageStartupMessages({
  library(ape)
  library(phytools)
  library(ggtree)
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: Rscript frg_tree_original_candidates.R TREE ANNOTATIONS_TSV OUTPUT_PREFIX")
}

tree_file <- args[[1]]
annotation_file <- args[[2]]
output_prefix <- args[[3]]

tree <- read.tree(tree_file)
if (is.null(tree$edge.length)) stop("Tree has no branch lengths")
tree <- ladderize(phytools::midpoint.root(tree), right = FALSE)

annotations <- read_tsv(annotation_file, show_col_types = FALSE, progress = FALSE) %>%
  transmute(
    marker_id = as.character(marker_id),
    label = trimws(as.character(protein_id)),
    family = trimws(as.character(family)),
    domain_score_bits = as.character(domain_score_bits),
    pfam_ga_bits = as.character(pfam_ga_bits),
    support = trimws(as.character(support)),
    display_label = paste0(marker_id, ". ", family)
  ) %>%
  distinct(label, .keep_all = TRUE)

marker_data <- data.frame(label = tree$tip.label, stringsAsFactors = FALSE) %>%
  left_join(annotations, by = "label") %>%
  mutate(candidate = !is.na(family))

present <- marker_data %>% filter(candidate)
absent <- annotations %>% filter(!label %in% tree$tip.label)
write_tsv(present %>% select(marker_id, label, family, domain_score_bits, pfam_ga_bits, support),
          paste0(output_prefix, "_highlighted_original_tips.tsv"))
write_tsv(absent, paste0(output_prefix, "_original_candidates_not_in_tree.tsv"))
write.tree(tree, file = paste0(output_prefix, "_midpoint_rooted.treefile"))

family_colours <- c(
  "DUF6452" = "#1B9E77",
  "DUF6782 + M78" = "#D95F02",
  "HNH_4" = "#7570B3",
  "KwaB" = "#E7298A",
  "LRS4" = "#66A61E",
  "NACHT_N" = "#E6AB02",
  "Phage_DsbA" = "#A6761D",
  "pYEATS" = "#1F78B4",
  "RNase_T" = "#E31A1C",
  "SpoIIID" = "#6A3D9A",
  "Stephen original FRG" = "#111111"
)

support_shapes <- c(
  "Below Pfam GA" = 21,
  "Mixed: M78 passes GA" = 23,
  "Passes Pfam GA" = 24,
  "Reference FRG" = 22
)

full_plot <- suppressWarnings(
  ggtree(tree, layout = "circular", branch.length = "none", open.angle = 8, size = 0)
) %<+% marker_data +
  geom_tree(
    aes(linewidth = ifelse(isTip, 0.018, 0.080)),
    colour = "grey45"
  ) +
  scale_linewidth_identity() +
  geom_point2(
    aes(subset = isTip & candidate, colour = family),
    shape = 8, size = 4.2, stroke = 0.9
  ) +
  geom_text2(
    aes(subset = isTip & candidate, label = marker_id),
    colour = "black", size = 2.6, fontface = "bold", nudge_x = 2
  ) +
  scale_colour_manual(values = family_colours, name = "Candidate / reference", drop = FALSE) +

  guides(
    colour = guide_legend(ncol = 2, override.aes = list(shape = 8, size = 4.2))
  ) +
  labs(
    title = paste0("All ", format(Ntip(tree), big.mark = ","), " FRG proteins"),
    subtitle = paste0(nrow(present), " reference accessions highlighted; midpoint-rooted topology")
  ) +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    legend.title = element_text(size = 9.5, face = "bold"),
    legend.text = element_text(size = 8.5),
    plot.title = element_text(size = 15, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 10.5, hjust = 0.5, colour = "grey30"),
    plot.background = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.margin = margin(8, 8, 8, 8)
  )

if (nrow(present) < 2) stop("Fewer than two references present")
candidate_tree <- keep.tip(tree, present$label)
candidate_tree <- ladderize(candidate_tree, right = FALSE)
candidate_data <- annotations %>%
  filter(label %in% candidate_tree$tip.label) %>%
  select(label, everything())

candidate_plot <- suppressWarnings(
  ggtree(candidate_tree, branch.length = "none", size = 0.55, colour = "grey35")
) %<+% candidate_data +
  geom_point2(
    aes(subset = isTip, colour = family),
    shape = 8, size = 4.5, stroke = 0.9,
    show.legend = FALSE
  ) +
  geom_tiplab(
    aes(label = display_label),
    size = 3.15, offset = 0.35, align = FALSE
  ) +
  scale_colour_manual(values = family_colours, drop = FALSE) +

  xlim(0, 12.5) +
  labs(
    title = "Candidate-only subtree",
    subtitle = "Induced topology from the same IQ-TREE tree"
  ) +
  theme_tree2() +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.title = element_blank(),
    plot.title = element_text(size = 15, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 10.5, hjust = 0.5, colour = "grey30"),
    plot.background = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.margin = margin(8, 20, 8, 8)
  )

combined <- full_plot + candidate_plot +
  plot_layout(widths = c(1.38, 0.82), guides = "collect") +
  plot_annotation(
    title = "Expanded FRG dataset: original candidates and Stephen's reference",
    subtitle = "Stars locate reference proteins; candidate names are historical labels",
    theme = theme(
      plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 11.5, hjust = 0.5, colour = "grey30")
    )
  ) &
  theme(legend.position = "bottom")

ggsave(
  paste0(output_prefix, "_tree.pdf"), combined,
  device = "pdf", width = 20, height = 14.5, units = "in",
  bg = "white", limitsize = FALSE
)
ggsave(
  paste0(output_prefix, "_tree.png"), combined,
  device = "png", width = 20, height = 14.5, units = "in", dpi = 300,
  bg = "white", limitsize = FALSE
)

cat("Tree tips:", Ntip(tree), "\n")
cat("Highlighted original representatives:", nrow(present), "\n")
cat("Original representatives absent from tree:", nrow(absent), "\n")

for (panel_name in c("full", "candidates")) {
    panel <- if (panel_name == "full") full_plot else candidate_plot
    panel_width <- if (panel_name == "full") 14 else 12
    panel_height <- if (panel_name == "full") 14 else 7
    for (extension in c("pdf", "png")) {
        ggsave(
            paste0(output_prefix, "_", panel_name, ".", extension),
            plot = panel, width = panel_width, height = panel_height,
            units = "in", dpi = 300, bg = "white", limitsize = FALSE
        )
    }
}

