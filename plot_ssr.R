#!/usr/bin/env Rscript

# Get command line arguments
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 2) {
  stop("Usage: Rscript plot_ssr.R <input_file> <output_file>\n
       Example: Rscript plot_ssr.R data.txt output.pdf")
}

input_file <- args[1]
output_file <- args[2]

library(ggplot2)
library(reshape2)

# Read data
data <- read.table(input_file, header = TRUE, sep = "\t", check.names = FALSE, row.names = 1)

# Use original data directly
data$Repeat_Type <- rownames(data)

# Convert to long format
data_long <- melt(data, id.vars = "Repeat_Type", variable.name = "Species", value.name = "Count")

# Define color scheme
color_map <- c(
  "Akan" = "#8CB2E6",
  "AecaA" = "#B8A9C9",
  "AecaB" = "#EBC8DC",
  "Ayan" = "#D4A5A5",
  "Ayab" = "#E8D5B7"
)

# Set order of repeat types
repeat_order <- c("Monomeric", "Dimeric", "Trimeric",
                  "Tetrameric", "Pentameric", "Hexameric")
data_long$Repeat_Type <- factor(data_long$Repeat_Type, levels = repeat_order)

# Set order of species
species_order <- c("Akan", "AecaA", "AecaB", "Ayan", "Ayab")
data_long$Species <- factor(as.character(data_long$Species), levels = species_order)

# Ensure Count is numeric
data_long$Count <- as.numeric(as.character(data_long$Count))

# ==================== Position mapping parameters ====================

INNER_GAP <- 0.3        # Gap between bars within the same group
GROUP_GAP <- 2          # Gap between different repeat type groups
BAR_WIDTH <- 0.7777777  # Width of each bar

repeats <- levels(data_long$Repeat_Type)

# Create position mapping for each bar
pos_map <- character(0)
pos_values <- numeric(0)
current_pos <- 0

for (i in seq_along(repeats)) {
  repeat_type <- repeats[i]
  for (j in seq_along(species_order)) {
    sp <- species_order[j]
    key <- paste0(repeat_type, "_", sp)
    pos_map <- c(pos_map, key)
    pos_values <- c(pos_values, current_pos)
    if (j < length(species_order)) {
      current_pos <- current_pos + BAR_WIDTH + INNER_GAP
    }
  }
  if (i < length(repeats)) {
    current_pos <- current_pos + GROUP_GAP
  }
}

names(pos_values) <- pos_map

# Assign x positions to data
data_long$x_pos <- NA_real_
for (i in 1:nrow(data_long)) {
  key <- paste0(as.character(data_long$Repeat_Type[i]), "_", as.character(data_long$Species[i]))
  if (key %in% names(pos_values)) {
    data_long$x_pos[i] <- pos_values[key]
  }
}

# ==================== Create label data frame for repeat types ====================

repeat_labels <- data.frame(
  Repeat_Type = repeats,
  x_pos = numeric(length(repeats)),
  y_pos = -2,  # Position below the x-axis
  stringsAsFactors = FALSE
)

for (i in seq_along(repeats)) {
  repeat_type <- repeats[i]
  keys <- paste0(repeat_type, "_", species_order)
  positions <- pos_values[keys]
  repeat_labels$x_pos[i] <- mean(positions)  # Center the label under each group
}

# ==================== Create Y-axis tick data frame ====================

y_max <- max(data_long$Count, na.rm = TRUE)
y_limit <- ceiling(y_max / 10) * 10  # Round up to the nearest multiple of 10

# Manually create Y-axis tick marks and labels
y_breaks <- seq(0, y_limit, by = 10)

# Calculate X-axis range (data area only)
x_min <- min(data_long$x_pos) - BAR_WIDTH
x_max <- max(data_long$x_pos) + BAR_WIDTH

# Y-axis position (left of the data area) - adjusted so the 0 tick connects with the X-axis
y_axis_x <- x_min - 0.3

# ==================== Plotting ====================

p <- ggplot(data_long, aes(x = x_pos, y = Count, fill = Species)) +
  # Bar plot
  geom_bar(
    stat = "identity",
    width = BAR_WIDTH,
    color = "gray",
    linewidth = 0.2
  ) +
  # Value labels above bars
  geom_text(
    aes(label = Count, y = Count + 1),
    size = 2.5,
    family = "Times New Roman",
    vjust = 0
  ) +
  # Repeat type labels (at the bottom)
  geom_text(
    data = repeat_labels,
    aes(x = x_pos, y = y_pos, label = Repeat_Type),
    inherit.aes = FALSE,
    size = 4,
    family = "Times New Roman",
    vjust = 1
  ) +
  # Manually add Y-axis tick marks (starting from 0, gray)
  geom_segment(
    data = data.frame(y = y_breaks),
    aes(x = y_axis_x, xend = y_axis_x - 0.2, y = y, yend = y),
    color = "gray50",
    linewidth = 0.1,
    inherit.aes = FALSE
  ) +
  # Manually add Y-axis tick labels
  geom_text(
    data = data.frame(y = y_breaks, label = as.character(y_breaks)),
    aes(x = y_axis_x - 0.6, y = y, label = label),
    color = "black",
    size = 3,
    family = "Times New Roman",
    hjust = 1,
    vjust = 0.5,
    inherit.aes = FALSE
  ) +
  # Add Y-axis line (from 0 upward, gray) - starting point connects to X-axis
  geom_segment(
    x = y_axis_x, xend = y_axis_x,
    y = 0, yend = y_limit,
    color = "gray50",
    linewidth = 0.2
  ) +
  # Key modification: X-axis line starts from the Y-axis position, ensuring connection with Y-axis
  geom_segment(
    x = y_axis_x, xend = x_max,
    y = 0, yend = 0,
    color = "gray50",
    linewidth = 0.2
  ) +
  scale_fill_manual(values = color_map, drop = FALSE) +
  scale_y_continuous(
    limits = c(-5, y_limit + 3),
    breaks = NULL,
    expand = c(0, 0)
  ) +
  scale_x_continuous(
    limits = c(y_axis_x - 1.5, x_max + 0.5),
    expand = c(0, 0)
  ) +
  labs(
    title = "SSR Repeats Distribution",
    y = NULL,
    fill = NULL
  ) +
  theme_minimal(base_family = "Times New Roman") +
  theme(
    plot.title = element_text(
      size = 16,
      face = "bold",
      hjust = 0.5,
      margin = margin(b = 20),
      family = "Times New Roman"
    ),
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    plot.background = element_blank(),
    plot.margin = margin(t = 20, r = 20, b = 50, l = 20),
    legend.position = "bottom",
    legend.text = element_text(size = 14, family = "Times New Roman"),
    legend.key.size = unit(1.5, "lines"),
    legend.spacing.x = unit(0.5, "cm"),
    legend.margin = margin(t = 10, r = 0, b = 0, l = 0)
  )

# ==================== Save plot ====================

adjusted_width <- 12
adjusted_height <- 8

if (grepl("\\.pdf$", output_file, ignore.case = TRUE)) {
  ggsave(output_file, plot = p, width = adjusted_width, height = adjusted_height,
         units = "in", device = cairo_pdf, limitsize = FALSE)
} else if (grepl("\\.png$", output_file, ignore.case = TRUE)) {
  ggsave(output_file, plot = p, width = adjusted_width, height = adjusted_height,
         units = "in", dpi = 300, bg = "white", limitsize = FALSE)
} else if (grepl("\\.svg$", output_file, ignore.case = TRUE)) {
  ggsave(output_file, plot = p, width = adjusted_width, height = adjusted_height,
         units = "in", limitsize = FALSE)
} else {
  ggsave(output_file, plot = p, width = adjusted_width, height = adjusted_height,
         units = "in", device = cairo_pdf, limitsize = FALSE)
}

cat("Plot saved to:", output_file, "\n")