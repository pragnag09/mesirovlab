library(dplyr)
library(tidyr)
library(ggplot2)
library(cowplot)
library(patchwork)

print("loading data\n")

output_dir <- "jasmine_results"
expr_csv   <- file.path(output_dir, "selected_expr.csv")
meta_csv   <- file.path(output_dir, "selected_meta.csv")
jasmine_file <- "JASMINE_V1_11October2021.r"

jasmine_lines <- readLines(jasmine_file)
jasmine_lines <- jasmine_lines[
  !grepl("^\\s*Result\\s*=\\s*JASMINE\\(", jasmine_lines)
]

eval(parse(text = paste(jasmine_lines, collapse = "\n")))

# read data

expr_mat <- as.matrix(
  read.csv(expr_csv, row.names = 1, check.names = FALSE)
)

storage.mode(expr_mat) <- "numeric"
expr_mat[is.na(expr_mat)] <- 0

meta_df <- read.csv(
  meta_csv,
  row.names = 1,
  stringsAsFactors = FALSE
)

# load gene sets

jnk_genes <- c(
  "MAP3K5","MAPK8","MAPK9","MAPK10",
  "MAP2K4","MAP2K7",
  "JUN","JUNB","JUND",
  "FOS","FOSB",
  "ATF2","ATF3","ATF4",
  "ELK1",
  "NFATC1","NFATC2","NFATC3"
)

erk_genes <- c(
  "MAPK1","MAPK3",
  "MAP2K1","MAP2K2",
  "BRAF","RAF1","ARAF",
  "HRAS","KRAS","NRAS",
  "ELK1","MYC",
  "FOS","FOSB",
  "EGFR","ERBB2","ERBB3","ERBB4"
)

# run JASMINE

run_jasmine_aligned <- function(mat, genes) {

  res <- JASMINE(
    mat,
    genes,
    method = "oddsratio" # or "likelihood"
  )

  res$JAS_Scores[
    match(colnames(mat), res$SampleID)
  ]
}

meta_df$score_erk <- run_jasmine_aligned(expr_mat, erk_genes)
meta_df$score_jnk <- run_jasmine_aligned(expr_mat, jnk_genes)

# format metadata

meta_df <- meta_df %>%
  mutate(
    time = factor(
      timepoint,
      levels = c("S","M","E"),
      labels = c("start","mid","end")
    ),
    arm_name = factor(
      arm,
      levels = c("A","B","C"),
      labels = c(
        "letrozole alone",
        "high dose intermittent",
        "low dose continuous"
      )
    )
  )

meta_long <- meta_df %>%
  pivot_longer(
    cols = c(score_erk, score_jnk),
    names_to = "pathway",
    values_to = "score"
  ) %>%
  mutate(
    pathway = factor(
      pathway,
      levels = c("score_erk","score_jnk"),
      labels = c("ERK","JNK")
    )
  )

# boxplots

pathway_colors <- c(
  "ERK" = "#4A90D9",
  "JNK" = "#E8864A"
)

boxplot_fig <- ggplot(
  meta_long,
  aes(x = time, y = score, fill = pathway)
) +
  geom_boxplot(
    position = position_dodge(0.8),
    width = 0.65,
    alpha = 0.8,
    outlier.shape = NA
  ) +
  facet_wrap(~arm_name, nrow = 1) +
  scale_fill_manual(values = pathway_colors) +
  theme_bw(base_size = 12) +
  labs(
    title = "JASMINE Pathway Scores",
    x = "Timepoint",
    y = "JASMINE Score"
  )

# variance plots

variance_df <- meta_long %>%
  group_by(arm_name, time, pathway) %>%
  summarise(
    variance = var(score, na.rm = TRUE),
    .groups = "drop"
  )

variance_fig <- ggplot(
  variance_df,
  aes(
    x = time,
    y = variance,
    color = pathway,
    group = pathway
  )
) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  facet_wrap(~arm_name, nrow = 1) +
  scale_color_manual(values = pathway_colors) +
  theme_bw(base_size = 12) +
  labs(
    title = "Variance of JASMINE Scores",
    x = "Timepoint",
    y = "Variance"
  )

# save figures

ggsave(
  file.path(output_dir, "jasmine_boxplots.png"),
  boxplot_fig,
  width = 14,
  height = 5
)

ggsave(
  file.path(output_dir, "jasmine_variance.png"),
  variance_fig,
  width = 14,
  height = 5
)

combined <- boxplot_fig / variance_fig

ggsave(
  file.path(output_dir, "jasmine_combined.png"),
  combined,
  width = 14,
  height = 10
)

cat("complete\n")