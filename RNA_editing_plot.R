#!/usr/bin/env Rscript

# RNA Editing Sites Visualization Script
# 两行布局，每行17个基因，带图例
# 修改：手动绘制坐标轴，Y轴和X轴在0点完美连接，无背景网格线

# 获取命令行参数
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 2) {
  stop("Usage: Rscript plot_rna_editing.R <input_file> <output_file>\n
       Example: Rscript plot_rna_editing.R data.txt output.pdf")
}

input_file <- args[1]
output_file <- args[2]

# 检查并安装必要的包
if (!require("ggplot2", quietly = TRUE)) {
  install.packages("ggplot2", repos = "https://cloud.r-project.org/")
}
if (!require("reshape2", quietly = TRUE)) {
  install.packages("reshape2", repos = "https://cloud.r-project.org/")
}

library(ggplot2)
library(reshape2)

# 读取数据
data <- read.table(input_file, header = TRUE, sep = "\t", check.names = FALSE)

# 检查必需的列
required_cols <- c("Gene", "Akan", "AecaA", "AecaB", "Ayan", "Ayab", "Pane")
missing_cols <- setdiff(required_cols, colnames(data))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# 定义颜色方案
color_map <- c(
  "Akan" = "#8CB2E6",
  "AecaA" = "#B8A9C9",
  "AecaB" = "#EBC8DC",
  "Ayan" = "#D4A5A5",
  "Ayab" = "#E8D5B7",
  "Pane" = "#DCDCDC"
)

# 将数据从宽格式转换为长格式
data_long <- melt(data, id.vars = "Gene", variable.name = "Sample", value.name = "Count")

# 确保Gene按照输入文件的顺序排列
data_long$Gene <- factor(data_long$Gene, levels = data$Gene)

# 样本顺序
sample_order <- c("Akan", "AecaA", "AecaB", "Ayan", "Ayab", "Pane")
data_long$Sample <- factor(data_long$Sample, levels = sample_order)

# ==================== 分成两行 ====================

genes <- levels(data_long$Gene)
n_genes <- length(genes)

n_per_row <- 17
genes_row1 <- genes[1:min(n_per_row, n_genes)]
genes_row2 <- if (n_genes > n_per_row) genes[(n_per_row+1):n_genes] else c()

data_long$Row <- ifelse(data_long$Gene %in% genes_row1, "Row1", "Row2")
data_long$Row <- factor(data_long$Row, levels = c("Row1", "Row2"))

# ==================== 创建位置映射 ====================

GROUP_GAP <- 0.3
BAR_WIDTH <- 0.55

create_positions <- function(gene_list) {
  if (length(gene_list) == 0) return(list())
  pos_map <- list()
  current_pos <- 0

  for (i in seq_along(gene_list)) {
    gene <- gene_list[i]
    for (sp in sample_order) {
      key <- paste0(gene, "_", sp)
      pos_map[[key]] <- current_pos
      current_pos <- current_pos + 1
    }
    if (i < length(gene_list)) {
      current_pos <- current_pos + GROUP_GAP
    }
  }
  return(pos_map)
}

pos_map1 <- create_positions(genes_row1)
pos_map2 <- create_positions(genes_row2)

# 为数据添加位置
data_long$x_pos <- sapply(1:nrow(data_long), function(i) {
  key <- paste0(as.character(data_long$Gene[i]), "_", as.character(data_long$Sample[i]))
  if (data_long$Row[i] == "Row1") {
    pos_map1[[key]]
  } else {
    pos_map2[[key]]
  }
})

# ==================== 创建基因标签数据框 ====================

gene_labels <- data.frame()

for (gene in genes_row1) {
  gene_keys <- paste0(gene, "_", sample_order)
  positions <- unlist(pos_map1[gene_keys])
  if (length(positions) > 0) {
    gene_labels <- rbind(gene_labels, data.frame(
      Gene = gene,
      x_pos = mean(positions),
      y_pos = -0.5,
      Row = "Row1"
    ))
  }
}

for (gene in genes_row2) {
  gene_keys <- paste0(gene, "_", sample_order)
  positions <- unlist(pos_map2[gene_keys])
  if (length(positions) > 0) {
    gene_labels <- rbind(gene_labels, data.frame(
      Gene = gene,
      x_pos = mean(positions),
      y_pos = -0.5,
      Row = "Row2"
    ))
  }
}

gene_labels$Row <- factor(gene_labels$Row, levels = c("Row1", "Row2"))

# ==================== 创建坐标轴数据（每个facet独立） ====================

y_max <- max(data_long$Count, na.rm = TRUE)
y_limit <- ceiling(y_max / 5) * 5 + 2
y_breaks <- seq(0, ceiling(y_max / 5) * 5, by = 5)

# 为每个Row创建Y轴数据
create_y_axis_data <- function(row_name, pos_map, genes_list) {
  # 计算该行的x范围
  x_positions <- c()
  for (gene in genes_list) {
    for (sp in sample_order) {
      key <- paste0(gene, "_", sp)
      if (key %in% names(pos_map)) {
        x_positions <- c(x_positions, pos_map[[key]])
      }
    }
  }

  x_min <- min(x_positions) - BAR_WIDTH
  x_max <- max(x_positions) + BAR_WIDTH
  y_axis_x <- x_min - 0.3

  # Y轴刻度线
  y_ticks <- data.frame(
    x = y_axis_x,
    xend = y_axis_x - 0.2,
    y = y_breaks,
    yend = y_breaks,
    Row = row_name
  )

  # Y轴标签
  y_labels <- data.frame(
    x = y_axis_x - 0.6,
    y = y_breaks,
    label = as.character(y_breaks),
    Row = row_name
  )

  # Y轴线（从0开始）
  y_line <- data.frame(
    x = y_axis_x,
    xend = y_axis_x,
    y = 0,
    yend = y_limit,
    Row = row_name
  )

  # X轴线（从Y轴位置开始）
  x_line <- data.frame(
    x = y_axis_x,
    xend = x_max,
    y = 0,
    yend = 0,
    Row = row_name
  )

  list(ticks = y_ticks, labels = y_labels, y_line = y_line, x_line = x_line,
       y_axis_x = y_axis_x, x_max = x_max)
}

y_axis_row1 <- create_y_axis_data("Row1", pos_map1, genes_row1)
y_axis_row2 <- create_y_axis_data("Row2", pos_map2, genes_row2)

# 合并数据
y_ticks_all <- rbind(y_axis_row1$ticks, y_axis_row2$ticks)
y_labels_all <- rbind(y_axis_row1$labels, y_axis_row2$labels)
y_line_all <- rbind(y_axis_row1$y_line, y_axis_row2$y_line)
x_line_all <- rbind(y_axis_row1$x_line, y_axis_row2$x_line)

# ==================== 绘图 ====================

p <- ggplot(data_long, aes(x = x_pos, y = Count, fill = Sample)) +
  # 柱状图
  geom_bar(
    stat = "identity",
    position = position_dodge(width = 0.8),
    width = BAR_WIDTH,
    color = "gray",
    linewidth = 0.2
  ) +
  # 基因标签 - 斜体
  geom_text(
    data = gene_labels,
    aes(x = x_pos, y = y_pos, label = Gene),
    inherit.aes = FALSE,
    size = 4.5,
    fontface = "italic",
    family = "Times New Roman",
    vjust = 1
  ) +
  # 手动添加Y轴刻度线
  geom_segment(
    data = y_ticks_all,
    aes(x = x, xend = xend, y = y, yend = yend),
    color = "gray50",
    linewidth = 0.5,
    inherit.aes = FALSE
  ) +
  # 手动添加Y轴标签
  geom_text(
    data = y_labels_all,
    aes(x = x, y = y, label = label),
    color = "black",
    size = 4,
    family = "Times New Roman",
    hjust = 1,
    vjust = 0.5,
    inherit.aes = FALSE
  ) +
  # 手动添加Y轴线
  geom_segment(
    data = y_line_all,
    aes(x = x, xend = xend, y = y, yend = yend),
    color = "gray50",
    linewidth = 0.2,
    inherit.aes = FALSE
  ) +
  # 手动添加X轴线（从Y轴位置开始）
  geom_segment(
    data = x_line_all,
    aes(x = x, xend = xend, y = y, yend = yend),
    color = "gray50",
    linewidth = 0.2,
    inherit.aes = FALSE
  ) +
  scale_fill_manual(values = color_map) +
  scale_y_continuous(
    limits = c(-1.5, y_limit),
    breaks = NULL,  # 禁用自动Y轴
    expand = c(0, 0)
  ) +
  scale_x_continuous(
    limits = c(min(y_axis_row1$y_axis_x, y_axis_row2$y_axis_x) - 1.5,
               max(y_axis_row1$x_max, y_axis_row2$x_max) + 0.5),
    expand = c(0, 0)
  ) +
  labs(
    title = "RNA Editing Sites",
    y = NULL,
    fill = NULL
  ) +
  theme_minimal(base_family = "Times New Roman") +
  theme(
    plot.title = element_text(
      size = 12,
      face = "bold",
      hjust = 0.5,
      margin = margin(b = 20),
      family = "Times New Roman"
    ),
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_blank(),  # 禁用自动Y轴文字
    axis.ticks.y = element_blank(),  # 禁用自动Y轴刻度
    axis.line.y = element_blank(),   # 禁用自动Y轴线
    # 移除所有背景网格线
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    plot.background = element_blank(),
    strip.background = element_blank(),
    strip.text = element_blank(),
    panel.spacing = unit(3, "lines"),
    plot.margin = margin(t = 20, r = 20, b = 20, l = 20),
    # 图例设置
    legend.position = "bottom",
    legend.text = element_text(size = 14, family = "Times New Roman"),
    legend.key.size = unit(1, "lines")
  ) +
  facet_wrap(~Row, scales = "free_x", nrow = 2, strip.position = "top")

# ==================== 保存 ====================

max_genes_in_row <- max(length(genes_row1), length(genes_row2))
adjusted_width <- min(20, max(12, max_genes_in_row * 0.5))
adjusted_height <- 12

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
cat(sprintf("Dimensions: %.1f x %.1f inches\n", adjusted_width, adjusted_height))
