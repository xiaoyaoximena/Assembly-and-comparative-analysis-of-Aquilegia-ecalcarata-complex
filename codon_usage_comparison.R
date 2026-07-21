#!/usr/bin/env Rscript
# -*- coding: utf-8 -*-
#
# Codon Usage RSCU Visualization
# R version: Ensure correct RSCU stacking, sum = number of codons

# ==================== Load required packages ====================

if (!require("ggplot2")) install.packages("ggplot2", repos = "https://cloud.r-project.org/")
if (!require("dplyr")) install.packages("dplyr", repos = "https://cloud.r-project.org/")
if (!require("tidyr")) install.packages("tidyr", repos = "https://cloud.r-project.org/")
if (!require("stringr")) install.packages("stringr", repos = "https://cloud.r-project.org/")
if (!require("grid")) install.packages("grid", repos = "https://cloud.r-project.org/")

library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)
library(grid)

# ==================== Configuration ====================

# Color list (from bottom to top)
CODON_COLORS <- c("#60B679","#7C7DB3","#849BCD","#B5E2E5","#E8C4AC","#E7D79C")

# Amino acid order (excluding TER)
AA_ORDER <- c("Phe", "Leu", "Ile", "Met", "Val", "Ser", "Pro", "Thr", "Ala",
              "Tyr", "His", "Gln", "Asn", "Lys", "Asp", "Glu", "Cys", "Trp", "Arg", "Gly")

# Stop codons
STOP_CODONS <- c("UAA", "UAG", "UGA")

# ==================== Parse command line arguments ====================

args <- commandArgs(trailingOnly = TRUE)

# Number of arguments must be even (pairs of species_name file_name)
if (length(args) < 2 || length(args) %% 2 != 0) {
  cat("Usage: Rscript codon_usage.R species1 file1 species2 file2 ...\n")
  cat(sprintf("Current number of arguments: %d\n", length(args)))
  cat("Arguments:", paste(args, collapse = " "), "\n")
  quit(status = 1)
}

species_names <- args[seq(1, length(args), by = 2)]
file_paths <- args[seq(2, length(args), by = 2)]

cat("Reading data...\n")
cat(sprintf("Species: %s\n", paste(species_names, collapse = ", ")))
cat(sprintf("Files: %s\n", paste(file_paths, collapse = ", ")))

# ==================== Parse codon data ====================

parse_codon_file <- function(filepath, species_name) {
  # Parse codon usage data for a single species

  if (!file.exists(filepath)) {
    cat(sprintf("Warning: File does not exist: %s\n", filepath))
    return(data.frame())
  }

  lines <- readLines(filepath, warn = FALSE)
  data <- data.frame()
  current_aa <- NULL

  # All possible amino acid identifiers (including TER)
  all_aa_identifiers <- c(AA_ORDER, "TER")

  for (line in lines) {
    line <- str_trim(line)
    if (line == "") next

    parts <- str_split(line, "\\s+")[[1]]
    parts <- parts[parts != ""]

    # Determine line format: must be 4 parts with first being known AA/TER, or 3 parts continuation
    is_new_aa <- length(parts) >= 4 && parts[1] %in% all_aa_identifiers
    is_continuation <- length(parts) >= 3 && !is.null(current_aa) && !parts[1] %in% all_aa_identifiers

    if (is_new_aa) {
      # New amino acid line: Phe UUU 362 1.18 or TER UAA 18 1.68
      aa <- parts[1]
      codon <- parts[2]
      count <- parts[3]
      rscu <- parts[4]
      current_aa <- aa
    } else if (is_continuation) {
      # Continuation line: UUU 362 1.18
      aa <- current_aa
      codon <- parts[1]
      count <- parts[2]
      rscu <- parts[3]
    } else {
      next
    }

    # Strictly skip stop codons (including TER-labeled and known stop codons)
    if (aa == "TER" || codon %in% STOP_CODONS) {
      current_aa <- NULL  # Reset current_aa to prevent subsequent lines from being misclassified
      next
    }

    # Only keep amino acids in AA_ORDER
    if (!(aa %in% AA_ORDER)) next

    # Attempt to convert to numeric values
    count_val <- suppressWarnings(as.numeric(count))
    rscu_val <- suppressWarnings(as.numeric(rscu))

    if (!is.na(count_val) && !is.na(rscu_val)) {
      row <- data.frame(
        Species = species_name,
        AA = aa,
        Codon = codon,
        Count = count_val,
        RSCU = rscu_val,
        stringsAsFactors = FALSE
      )
      data <- rbind(data, row)
    }
  }

  return(data)
}

# ==================== Read all data ====================

all_records <- data.frame()

for (i in seq_along(species_names)) {
  sp_name <- species_names[i]
  filepath <- file_paths[i]

  cat(sprintf("Reading: %s -> %s\n", sp_name, filepath))
  records <- parse_codon_file(filepath, sp_name)

  if (nrow(records) > 0) {
    all_records <- rbind(all_records, records)
    cat(sprintf("  %s: %d records\n", sp_name, nrow(records)))
  } else {
    cat(sprintf("  %s: No data\n", sp_name))
  }
}

df <- all_records
cat(sprintf("Total: %d records\n", nrow(df)))

if (nrow(df) == 0) {
  cat("No data, exiting\n")
  quit(status = 1)
}

# ==================== Data preprocessing ====================

# Filter existing amino acids
existing_aa <- AA_ORDER[AA_ORDER %in% df$AA]
df <- df %>% filter(AA %in% existing_aa)

# Set factor levels
df$AA <- factor(df$AA, levels = existing_aa, ordered = TRUE)
df$Species <- factor(df$Species, levels = species_names, ordered = TRUE)

# ==================== Key: Assign colors and order to codons for each amino acid ====================

assign_codon_order <- function(group_df) {
  # Assign order and color to synonymous codons

  # Sort codons alphabetically
  sorted_codons <- sort(unique(group_df$Codon))
  codon_map <- setNames(seq_along(sorted_codons) - 1, sorted_codons)  # 0-based index

  group_df <- group_df %>%
    mutate(
      Codon_idx = codon_map[Codon],
      Color = CODON_COLORS[(Codon_idx %% length(CODON_COLORS)) + 1],
      Stack_order = Codon_idx
    )

  return(group_df)
}

df <- df %>%
  group_by(AA) %>%
  group_modify(~ assign_codon_order(.x)) %>%
  ungroup()

# Verify number of codons per amino acid
cat("\nNumber of codons per amino acid:\n")
check <- df %>%
  group_by(AA) %>%
  summarise(
    n_codon = n_distinct(Codon),
    codons = paste(sort(unique(Codon)), collapse = ","),
    .groups = "drop"
  )
print(check)

# Verify RSCU sums
cat("\nRSCU sum verification per amino acid:\n")
sum_check <- df %>%
  group_by(Species, AA) %>%
  summarise(total_rscu = sum(RSCU), .groups = "drop")
print(head(sum_check, 20))

# ==================== Create plot data (with gaps version) ====================

# Define inter-group gap size (gap width between amino acid groups, in "bar width" units)
# 0 = no gap (original style), 0.5 = half bar width, 1 = one bar width
GROUP_GAP <- 0.8  # Adjust this value to control gap size

# Create X-axis grouping: AA_Species (keep original logic)
df$Group <- paste0(df$AA, "_", df$Species)

# Create X-axis tick labels and positions (with gaps)
group_levels <- c()
group_positions <- c()  # New X-axis positions
current_pos <- 0

for (aa in existing_aa) {
  for (sp in species_names) {
    group_levels <- c(group_levels, paste0(aa, "_", sp))
    group_positions <- c(group_positions, current_pos)
    current_pos <- current_pos + 1
  }
  # Add gap after each amino acid (except the last one)
  if (aa != tail(existing_aa, 1)) {
    current_pos <- current_pos + GROUP_GAP
  }
}

df$Group <- factor(df$Group, levels = group_levels, ordered = TRUE)

# Create position mapping table
pos_map <- setNames(group_positions, group_levels)
df$x_pos <- pos_map[as.character(df$Group)]

# Sort data: ensure correct stacking order (bottom to top) - keep original logic
df <- df %>% arrange(Group, Stack_order)

# ==================== Plotting ====================

cat("\nGenerating plot...\n")

n_species <- length(species_names)
n_aa <- length(existing_aa)

# Calculate cumulative height for each bar (for stacking) - keep original logic
df <- df %>%
  group_by(Group) %>%
  mutate(
    bottom = cumsum(lag(RSCU, default = 0)),
    top = cumsum(RSCU)
  ) %>%
  ungroup()

# Create X-axis breaks and labels (only show actual data points, not gap positions)
x_breaks <- group_positions
x_labels <- sapply(strsplit(group_levels, "_"), function(x) x[2])

# Create plot
p <- ggplot(df, aes(x = x_pos)) +
  # Stacked bar plot
  geom_rect(aes(
    xmin = x_pos - 0.3,
    xmax = x_pos + 0.3,
    ymin = bottom,
    ymax = top,
    fill = Color
  ), color = "black", linewidth = 0.4) +

  # Set colors (manual mapping)
  scale_fill_identity() +

  # X-axis settings - using positions with gaps
  scale_x_continuous(
    breaks = x_breaks,
    labels = x_labels,
    expand = c(0, 0.5)
  ) +

  # Y-axis settings
  scale_y_continuous(
    limits = c(0, 7),
    breaks = 0:6,
    expand = c(0, 0)
  ) +

  # Labels
  labs(
    title = "Codon Usage Bias (RSCU) Across Species",
    y = "RSCU"
  ) +

  # Theme settings
  theme_minimal() +
  theme(
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5, margin = margin(b = 20)),
    axis.title.x = element_blank(),
    axis.title.y = element_text(size = 14, face = "bold"),
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 9),
    axis.text.y = element_text(size = 10),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    panel.grid.major.y = element_line(color = "gray90"),
    plot.margin = margin(b = 60)  # Increase bottom margin to accommodate amino acid labels
  )

# Add amino acid labels (using annotation_custom) - calculate center positions with gaps
for (i in seq_along(existing_aa)) {
  aa <- existing_aa[i]
  # Find positions for all species of this amino acid
  aa_positions <- group_positions[grepl(paste0("^", aa, "_"), group_levels)]
  x_center <- mean(aa_positions)

  p <- p + annotation_custom(
    grob = textGrob(
      label = aa,
      gp = gpar(fontsize = 11, fontface = "bold")
    ),
    xmin = x_center, xmax = x_center,
    ymin = -0.4, ymax = -0.4
  )
}

# Add separator lines (between amino acid groups) - calculate positions within gaps
for (i in seq(2, n_aa)) {
  prev_aa <- existing_aa[i-1]
  curr_aa <- existing_aa[i]

  # Find the last species position of previous amino acid and first species position of current amino acid
  prev_pos <- max(group_positions[grepl(paste0("^", prev_aa, "_"), group_levels)])
  curr_pos <- min(group_positions[grepl(paste0("^", curr_aa, "_"), group_levels)])

  x_line <- (prev_pos + curr_pos) / 2
  p <- p + geom_vline(xintercept = x_line, color = "gray", linewidth = 0.5)
}

# Adjust coordinate system to display bottom labels
p <- p + coord_cartesian(clip = "off")

# Save plot - adjust width based on gaps
adjusted_width <- 28 + (n_aa * GROUP_GAP * 0.5)
output_file <- "codon_usage_comparison.png"
ggsave(output_file, plot = p, width = adjusted_width, height = 14, dpi = 300, bg = "white")
cat(sprintf("Saved: %s\n", output_file))

# Save color table
color_df <- df %>%
  select(AA, Codon, Codon_idx, Color) %>%
  distinct() %>%
  arrange(AA, Codon_idx)

write.csv(color_df, "codon_colors.csv", row.names = FALSE)

cat("Done!\n")