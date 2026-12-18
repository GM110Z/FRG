suppressPackageStartupMessages({
  library(ape)
  library(phytools)
  library(ggtree)
  library(ggtreeExtra)
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(RColorBrewer)
  library(stringr)
  library(grid)
})

# ============================================================
# USER SETTINGS
# ============================================================


args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: Rscript plot_frg_plus_other_architectures.R TREE ARCHITECTURE_MEMBERS_TSV OUTPUT_PREFIX")
}
tree_file <- args[1L]
architecture_file <- args[2L]
output_prefix <- args[3L]

# FALSE produces a clearer topology-only tree.
# TRUE retains IQ-TREE branch lengths.
use_branch_lengths <- FALSE

open_angle <- 8

# Gap between tree and architecture ring.
ring_offset <- 0.012

# Radial thickness of the architecture ring.
# This is now much chunkier.
ring_width <- 0.45

# Width of each tile along the circumference.
tile_width <- 1.9

# Branch thicknesses.
internal_branch_width <- 0.085
terminal_branch_width <- 0.018

plot_width <- 15
plot_height <- 15

# Legend layout.
legend_columns <- 2
legend_wrap_width <- 52
legend_text_size <- 2.8


# ============================================================
# CHECK INPUT FILES
# ============================================================

if (!file.exists(tree_file)) {
  stop("Tree file not found: ", tree_file)
}

if (!file.exists(architecture_file)) {
  stop("Architecture file not found: ", architecture_file)
}


# ============================================================
# READ AND MIDPOINT-ROOT TREE
# ============================================================

cat("Reading tree...\n")

tree <- read.tree(tree_file)

if (
  is.null(tree$tip.label) ||
  length(tree$tip.label) == 0L
) {
  stop("No tip labels were found in the tree.")
}

if (is.null(tree$edge.length)) {
  stop("Tree has no branch lengths, so midpoint rooting cannot be performed.")
}

cat("Tree tips:", Ntip(tree), "\n")
cat("Midpoint-rooting tree...\n")

tree <- phytools::midpoint.root(tree)

tree <- ladderize(
  tree,
  right = FALSE
)

rooted_tree_file <- paste0(
  output_prefix,
  "_midpoint_rooted.treefile"
)

write.tree(
  tree,
  file = rooted_tree_file
)


# ============================================================
# READ FRGITECT ARCHITECTURE TABLE
# ============================================================

cat("Reading architecture table...\n")

architecture_data <- read_tsv(
  architecture_file,
  show_col_types = FALSE,
  progress = FALSE,
  trim_ws = TRUE
)

required_columns <- c(
  "protein_id",
  "architecture"
)

missing_columns <- setdiff(
  required_columns,
  colnames(architecture_data)
)

if (length(missing_columns) > 0L) {
  stop(
    "Missing required columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

architecture_data <- architecture_data %>%
  transmute(
    protein_id = trimws(as.character(protein_id)),
    architecture = trimws(as.character(architecture))
  ) %>%
  filter(
    !is.na(protein_id),
    protein_id != "",
    !is.na(architecture),
    architecture != ""
  ) %>%
  distinct(
    protein_id,
    .keep_all = TRUE
  )


# ============================================================
# MATCH TREE TIPS TO ARCHITECTURES
# ============================================================

plot_data <- data.frame(
  label = tree$tip.label,
  stringsAsFactors = FALSE
) %>%
  left_join(
    architecture_data,
    by = c("label" = "protein_id")
  ) %>%
  mutate(
    architecture = ifelse(
      is.na(architecture) |
        architecture == "",
      "Unassigned",
      architecture
    ),
    track = "Architecture"
  )

cat(
  "Matched architectures for",
  sum(plot_data$architecture != "Unassigned"),
  "of",
  nrow(plot_data),
  "tips\n"
)

write_tsv(
  plot_data,
  paste0(
    output_prefix,
    "_tip_architectures.tsv"
  )
)

if (any(plot_data$architecture == "Unassigned")) {
  write_tsv(
    plot_data %>%
      filter(architecture == "Unassigned"),
    paste0(
      output_prefix,
      "_unmatched_tips.tsv"
    )
  )
}


# ============================================================
# ORDER ARCHITECTURES BY ABUNDANCE
# ============================================================

architecture_counts <- plot_data %>%
  count(
    architecture,
    sort = TRUE,
    name = "n_proteins"
  )

architecture_levels <- architecture_counts$architecture

plot_data$architecture <- factor(
  plot_data$architecture,
  levels = architecture_levels
)

write_tsv(
  architecture_counts,
  paste0(
    output_prefix,
    "_architecture_counts.tsv"
  )
)


# ============================================================
# DISTINCT QUALITATIVE COLOURS
# ============================================================

make_qualitative_palette <- function(n) {
  
  if (n == 0L) {
    return(character(0))
  }
  
  base_colours <- unique(c(
    brewer.pal(8, "Dark2"),
    brewer.pal(9, "Set1"),
    brewer.pal(8, "Set2"),
    brewer.pal(12, "Paired"),
    brewer.pal(8, "Accent"),
    brewer.pal(12, "Set3")
  ))
  
  base_colours <- base_colours[
    !base_colours %in% c(
      "#FFFFB3",
      "#FFFF99",
      "#FFED6F",
      "#FFFFCC",
      "#FFFFD4"
    )
  ]
  
  if (n <= length(base_colours)) {
    return(base_colours[seq_len(n)])
  }
  
  n_extra <- n - length(base_colours)
  
  extra_hues <- (
    (seq_len(n_extra) - 1L) *
      137.507764
  ) %% 360
  
  extra_colours <- grDevices::hcl(
    h = extra_hues,
    c = rep(
      c(100, 78, 92, 70),
      length.out = n_extra
    ),
    l = rep(
      c(48, 62, 72, 54),
      length.out = n_extra
    ),
    fixup = TRUE
  )
  
  c(
    base_colours,
    extra_colours
  )
}

architecture_colours <- setNames(
  make_qualitative_palette(
    length(architecture_levels)
  ),
  architecture_levels
)

if ("Unassigned" %in% names(architecture_colours)) {
  architecture_colours["Unassigned"] <- "#D9D9D9"
}

write_tsv(
  data.frame(
    architecture = names(architecture_colours),
    colour = unname(architecture_colours)
  ),
  paste0(
    output_prefix,
    "_architecture_colours.tsv"
  )
)


# ============================================================
# BUILD MIDPOINT-ROOTED CIRCULAR TREE
# ============================================================

cat("Building circular tree...\n")

if (use_branch_lengths) {
  
  p <- suppressWarnings(
    ggtree(
      tree,
      layout = "circular",
      open.angle = open_angle,
      size = 0
    )
  )
  
} else {
  
  p <- suppressWarnings(
    ggtree(
      tree,
      layout = "circular",
      branch.length = "none",
      open.angle = open_angle,
      size = 0
    )
  )
}


# ============================================================
# DRAW INTERNAL AND TERMINAL BRANCHES SEPARATELY
# ============================================================

p <- p +
  
  geom_tree(
    aes(
      linewidth = ifelse(
        isTip,
        terminal_branch_width,
        internal_branch_width
      )
    ),
    colour = "grey20"
  ) +
  
  scale_linewidth_identity()


# ============================================================
# ADD CHUNKY ARCHITECTURE RING
# ============================================================

cat("Adding architecture ring...\n")

p <- p +
  
  geom_fruit(
    data = plot_data,
    geom = geom_tile,
    mapping = aes(
      y = label,
      x = track,
      fill = architecture
    ),
    offset = ring_offset,
    pwidth = ring_width,
    width = tile_width,
    colour = NA
  ) +
  
  scale_fill_manual(
    values = architecture_colours,
    limits = architecture_levels,
    drop = FALSE
  ) +
  
  theme_void() +
  
  theme(
    legend.position = "none",
    
    plot.background = element_rect(
      fill = "white",
      colour = NA
    ),
    
    panel.background = element_rect(
      fill = "white",
      colour = NA
    ),
    
    plot.margin = margin(
      8,
      8,
      8,
      8
    )
  )


# ============================================================
# SAVE MAIN TREE
# ============================================================

pdf_file <- paste0(
  output_prefix,
  "_tree.pdf"
)

png_file <- paste0(
  output_prefix,
  "_tree.png"
)

cat("Saving tree PDF...\n")

ggsave(
  filename = pdf_file,
  plot = p,
  device = "pdf",
  width = plot_width,
  height = plot_height,
  units = "in",
  bg = "white",
  limitsize = FALSE
)

cat("Saving tree PNG...\n")

ggsave(
  filename = png_file,
  plot = p,
  device = "png",
  width = plot_width,
  height = plot_height,
  units = "in",
  dpi = 300,
  bg = "white",
  limitsize = FALSE
)

if (!file.exists(pdf_file)) {
  stop("Tree PDF was not created.")
}

if (!file.exists(png_file)) {
  stop("Tree PNG was not created.")
}


# ============================================================
# MAKE A PROPER SEPARATE LEGEND
# ============================================================

cat("Building clean architecture legend...\n")

n_architectures <- length(architecture_levels)

legend_rows <- ceiling(
  n_architectures /
    legend_columns
)

legend_data <- data.frame(
  architecture = architecture_levels,
  stringsAsFactors = FALSE
)

legend_data$column <- rep(
  seq_len(legend_columns),
  each = legend_rows,
  length.out = n_architectures
)

legend_data$row <- rep(
  seq_len(legend_rows),
  times = legend_columns,
  length.out = n_architectures
)

legend_data$y <- legend_rows -
  legend_data$row + 1

column_spacing <- 110

legend_data$tile_x <- (
  legend_data$column - 1
) * column_spacing

legend_data$text_x <- legend_data$tile_x + 4

legend_data$label <- stringr::str_wrap(
  legend_data$architecture,
  width = legend_wrap_width
)

legend_plot <- ggplot() +
  
  geom_tile(
    data = legend_data,
    aes(
      x = tile_x,
      y = y,
      fill = architecture
    ),
    width = 3,
    height = 0.72,
    colour = "grey30",
    linewidth = 0.15
  ) +
  
  geom_text(
    data = legend_data,
    aes(
      x = text_x,
      y = y,
      label = label
    ),
    hjust = 0,
    vjust = 0.5,
    size = legend_text_size,
    lineheight = 0.9
  ) +
  
  scale_fill_manual(
    values = architecture_colours,
    limits = architecture_levels,
    drop = FALSE
  ) +
  
  coord_cartesian(
    xlim = c(
      -3,
      legend_columns * column_spacing
    ),
    ylim = c(
      0,
      legend_rows + 1
    ),
    clip = "off"
  ) +
  
  theme_void() +
  
  theme(
    legend.position = "none",
    
    plot.background = element_rect(
      fill = "white",
      colour = NA
    ),
    
    panel.background = element_rect(
      fill = "white",
      colour = NA
    ),
    
    plot.margin = margin(
      10,
      20,
      10,
      10
    )
  )

legend_file <- paste0(
  output_prefix,
  "_legend.pdf"
)

legend_height <- max(
  8,
  legend_rows * 0.38
)

ggsave(
  filename = legend_file,
  plot = legend_plot,
  device = "pdf",
  width = 22,
  height = legend_height,
  units = "in",
  bg = "white",
  limitsize = FALSE
)

if (!file.exists(legend_file)) {
  stop("Legend PDF was not created.")
}


# ============================================================
# FINISHED
# ============================================================

cat("\nDONE\n")
cat("Tree PDF:", normalizePath(pdf_file), "\n")
cat("Tree PNG:", normalizePath(png_file), "\n")
cat("Rooted tree:", normalizePath(rooted_tree_file), "\n")
cat("Legend:", normalizePath(legend_file), "\n")

