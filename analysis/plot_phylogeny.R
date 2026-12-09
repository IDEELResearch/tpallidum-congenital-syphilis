# ============================================================
# 1. Load packages
# ============================================================

library(ape)
library(ggplot2)
library(ggtree)
library(ggnewscale)

# ============================================================
# 2. Input and output files
# ============================================================

cs_tree_file <- paste0(
  "~/remote/longleaf_scratch/dataAndanalysis_for_UConn/",
  "2025-01-014_CongenitalSyphilis/phylogeny/iqtree/",
  "TPal_CS_usaAfter2000Only.snp.manualMasked.withRef.aln.",
  "iqtree.phylo.treefile"
)

cs_meta_file <- paste0(
  "~/remote/longleaf_scratch/dataAndanalysis_for_UConn/",
  "2025-01-014_CongenitalSyphilis/list/",
  "TPal_total.usaAfter2000Only.meta.txt"
)

output_file <- paste0(
  "~/remote/longleaf_scratch/",
  "2025-01-014_CongenitalSyphilis/phylogeny/iqtree/",
  "TPal_CS_usaAfter2000Only.snp.manualMasked.withRef.aln.",
  "iqtree.phylo.rename.treefile.png"
)

# ============================================================
# 3. Read metadata and tree
# ============================================================

cs_meta <- read.table(
  cs_meta_file,
  header = FALSE,
  sep = "\t",
  col.names = c(
    "SRA", "Country", "Continent", "Disease",
    "Year", "Study", "Clade", "ID"
  ),
  stringsAsFactors = FALSE,
  quote = "",
  comment.char = ""
)

cs_tree <- ape::read.tree(cs_tree_file)

# Check the outgroup before rooting
if (!"Samoa_D" %in% cs_tree$tip.label) {
  stop("The outgroup 'Samoa_D' was not found in the tree tip labels.")
}

cs_tree_root <- ape::root(cs_tree, outgroup = "Samoa_D")

# ============================================================
# 4. Check metadata and prepare heatmap data
# ============================================================

if (anyNA(cs_meta$ID) || any(cs_meta$ID == "")) {
  stop("The metadata ID column contains missing or empty values.")
}

if (anyDuplicated(cs_meta$ID)) {
  stop("The metadata ID column contains duplicate values.")
}

missing_meta <- setdiff(cs_tree_root$tip.label, cs_meta$ID)
extra_meta <- setdiff(cs_meta$ID, cs_tree_root$tip.label)

if (length(missing_meta) > 0) {
  warning(
    "Tree tips without metadata: ",
    paste(missing_meta, collapse = ", ")
  )
}

if (length(extra_meta) > 0) {
  message(
    "Metadata IDs not found in the tree: ",
    paste(extra_meta, collapse = ", ")
  )
}

# Use tree tip IDs as row names for gheatmap
rownames(cs_meta) <- cs_meta$ID

clade_data <- cs_meta[, "Clade", drop = FALSE]
year_data <- cs_meta[, "Year", drop = FALSE]
year_data$Year <- as.character(year_data$Year)

# Place ID first so %<+% matches metadata to tree tip labels
tip_meta <- cs_meta[, c("ID", "Study")]

# ============================================================
# 5. Define colors
# ============================================================

study_colors <- c(
  "Public" = "#AAAAAA",
  "This_study" = "#201f62",
  "NCBI" = "#000000"
)

clade_colors <- c(
  "SS14" = "#98bae1",
  "Nichols" = "#E67932",
  "Pertenue" = "#46353A"
)

year_colors <- c(
  "1912" = "#C2E3D2",
  "1953" = "#A8D8DC",
  "1977" = "#8DCBE4",
  "2000" = "#E8ECFB",
  "2001" = "#DDD8EF",
  "2002" = "#D1C1E1",
  "2003" = "#C3A8D1",
  "2004" = "#B58FC2",
  "2005" = "#A778B4",
  "2006" = "#9B62A7",
  "2007" = "#6059A9",
  "2011" = "#870239",
  "2017" = "#c10352",
  "2018" = "#c71c63",
  "2019" = "#d34e85",
  "2020" = "#e081a8",
  "2024" = "#ecb3cb"
)

# Warn if metadata contains categories without assigned colors
check_colors <- function(values, palette, name) {
  unknown <- setdiff(unique(na.omit(as.character(values))), names(palette))

  if (length(unknown) > 0) {
    warning(
      name, " values without assigned colors: ",
      paste(unknown, collapse = ", ")
    )
  }
}

check_colors(cs_meta$Study, study_colors, "Study")
check_colors(cs_meta$Clade, clade_colors, "Clade")
check_colors(cs_meta$Year, year_colors, "Year")

# ============================================================
# 6. Draw the tree
# ============================================================

p <- ggtree(cs_tree_root, size = 0.5) +
  vexpand(0.1) +
  hexpand(0.1) +

  # Mark internal nodes with numeric support > 80
  geom_point2(
    aes(
      subset = !isTip &
        !is.na(suppressWarnings(as.numeric(label))) &
        suppressWarnings(as.numeric(label)) > 80
    ),
    color = "#e12937",
    size = 2
  ) +

  # Scale bar above the tree, near the left
  geom_treescale(
    x = 0,
    y = length(cs_tree_root$tip.label) + 1,
    width = 5e-05,
    linesize = 0.5,
    fontsize = 3,
    color = "black"
  ) +

  theme(
    plot.margin = grid::unit(c(0, 0, 0, 0), "cm"),
    text = element_text(size = 20)
  )

# ============================================================
# 7. Add tip labels and study colors
# ============================================================

p_tree <- p %<+% tip_meta +
  geom_tiplab(
    aes(label = label, color = Study),
    align = TRUE,
    linetype = "dotted",
    size = 3
  ) +
  scale_color_manual(
    values = study_colors,
    guide = "none"
  )

# ============================================================
# 8. First heatmap: clade
# ============================================================

p1 <- gheatmap(
  p_tree,
  clade_data,
  offset = 0.0001,
  width = 0.07,
  colnames_position = "top",
  colnames_angle = 60,
  hjust = 0,
  font.size = 5
) +
  scale_fill_manual(
    values = clade_colors,
    name = "Clade",
    guide = guide_legend(
      keywidth = 0.5,
      keyheight = 0.5,
      order = 1
    )
  )

# ============================================================
# 9. Second heatmap: collection year
# ============================================================

# Give the year heatmap its own fill scale
p2 <- p1 + ggnewscale::new_scale_fill()

p2 <- gheatmap(
  p2,
  year_data,
  offset = 0.00015,
  width = 0.07,
  colnames_position = "top",
  colnames_angle = 60,
  hjust = 0,
  font.size = 5
) +
  scale_fill_manual(
    values = year_colors,
    name = "Collection\nyear",
    guide = guide_legend(
      keywidth = 0.5,
      keyheight = 0.5,
      order = 2
    )
  ) +
  theme(
    legend.title = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 12),
    legend.margin = margin(0, 5, 0, 0)
  )


# ============================================================
# 10. Save PNG
# ============================================================

# Create the output directory if it does not already exist
dir.create(
  dirname(path.expand(output_file)),
  recursive = TRUE,
  showWarnings = FALSE
)

ggsave(
  filename = output_file,
  plot = p2,
  width = 8,
  height = 11,
  units = "in",
  dpi = 600,
  bg = "white"
)
