#!/usr/bin/env Rscript
## Generate GPU-acceleration figures for README.md (fig/ascent_gpu_*.png).
## Compares the GPU bootstrap (JAX, fixed 50k replicates on every pair) against
## the ASCENT CPU engine run at the SAME fixed 50k schedule, on 1,800 CD14 Mono
## peak-gene pairs. NOTE: this benchmark is FIXED 50k on all pairs (equal work);
## the "Why ASCENT?" benchmarks use the ADAPTIVE bootstrap schedule.
## Usage: Rscript scripts/generate_gpu_figures.R
library(ggplot2); library(patchwork)

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)])
if (length(script_path) == 0) script_path <- "scripts/generate_gpu_figures.R"
basedir <- normalizePath(file.path(dirname(script_path), ".."))
figdir  <- file.path(basedir, "fig"); dir.create(figdir, showWarnings = FALSE)
gdir    <- file.path(basedir, "benchmark_gpu_output")

GPU_COL <- "#762A83"   # GPU (purple)
CPU_COL <- "#B2182B"   # CPU (red)

## ── Load + join (GPU idx is 0-based row position into params) ────────────────
cpu <- read.csv(file.path(gdir, "cpu_result_fixed50k.csv"), stringsAsFactors = FALSE)
gpu <- read.csv(file.path(gdir, "gpu_bootp.csv"), stringsAsFactors = FALSE)
par <- read.csv(file.path(gdir, "params.csv"), stringsAsFactors = FALSE)
gpu$gene <- par$gene[gpu$idx + 1L]; gpu$peak <- par$peak[gpu$idx + 1L]
m <- merge(cpu[, c("gene","peak","boot_basic_p")], gpu, by = c("gene","peak"))
cat(sprintf("joined %d pairs\n", nrow(m)))
nlp <- function(p) -log10(pmax(pmin(p, 1), 1e-12))
rho <- cor(m$boot_basic_p, m$boot_p_s1, method = "spearman")
pr  <- cor(nlp(m$boot_basic_p), nlp(m$boot_p_s1))
sl  <- coef(lm(nlp(m$boot_p_s1) ~ nlp(m$boot_basic_p)))[2]

## ── Figure: accuracy (GPU vs CPU) + GPU self-consistency (MC floor) ──────────
pa <- ggplot(m, aes(nlp(boot_basic_p), nlp(boot_p_s1))) +
  geom_point(alpha = 0.3, size = 0.8, color = GPU_COL) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red") +
  labs(x = "-log10(boot_p)  CPU (fixed 50k)", y = "-log10(boot_p)  GPU (fixed 50k)",
       title = sprintf("GPU vs CPU  (r=%.3f, slope=%.2f)", pr, sl)) +
  theme_bw(base_size = 11) + coord_fixed()

pb <- ggplot(m, aes(nlp(boot_p_s1), nlp(boot_p_s2))) +
  geom_point(alpha = 0.3, size = 0.8, color = "#4D4D4D") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red") +
  labs(x = "-log10(boot_p)  GPU seed 1", y = "-log10(boot_p)  GPU seed 2",
       title = expression("GPU self-consistency (MC floor ~ 1/" * sqrt(50*k) * ")")) +
  theme_bw(base_size = 11) + coord_fixed()

fig_acc <- pa + pb +
  plot_annotation(
    title = "GPU bootstrap accuracy — Negative Binomial, 1,800 CD14 pairs, fixed 50,000 replicates",
    subtitle = "Bootstrap p-values agree with the ASCENT CPU engine to Monte-Carlo sampling error",
    theme = theme(plot.title = element_text(size = 13, face = "bold")))
ggsave(file.path(figdir, "ascent_gpu_accuracy.png"), fig_acc, width = 12, height = 5.8, dpi = 150)
cat("Saved ascent_gpu_accuracy.png\n")

## ── Figure: runtime (GPU vs CPU), fixed 50k, equal work ─────────────────────
tm <- read.csv(file.path(gdir, "timings.csv"), stringsAsFactors = FALSE)
tm <- tm[tm$bootstrap == "fixed 50k all pairs", ]
lab <- c(gpu_fixed50k = "GPU\n(L40, 1 GPU)", cpu_fixed50k = "CPU\n(8 cores)")
tm$Method <- factor(lab[tm$run], levels = c(lab["cpu_fixed50k"], lab["gpu_fixed50k"]))
tm$col    <- ifelse(tm$run == "gpu_fixed50k", GPU_COL, CPU_COL)
ref <- tm$wall_sec[tm$run == "cpu_fixed50k"]
tm$Speedup <- ref / tm$wall_sec
tm$hr <- tm$wall_sec / 3600
tm$lbl <- ifelse(tm$wall_sec < 60, sprintf("%.1f s", tm$wall_sec),
          ifelse(tm$wall_sec < 3600, sprintf("%.1f min", tm$wall_sec/60),
                 sprintf("%.1f hr", tm$hr)))
tm$lbl <- ifelse(tm$run == "gpu_fixed50k", sprintf("%s\n(%.0fx faster)", tm$lbl, tm$Speedup), tm$lbl)

p_time <- ggplot(tm, aes(Method, hr, fill = Method)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = lbl), vjust = -0.3, size = 4) +
  scale_fill_manual(values = setNames(tm$col, tm$Method)) +
  labs(title = "Runtime — 1,800 pairs, fixed 50k bootstrap (equal work)",
       y = "Time (hours)", x = NULL) +
  theme_bw(base_size = 12) +
  theme(legend.position = "none") +
  expand_limits(y = max(tm$hr) * 1.25)
ggsave(file.path(figdir, "ascent_gpu_benchmark.png"), p_time, width = 7, height = 5, dpi = 150)
cat("Saved ascent_gpu_benchmark.png\n")
cat("\nFigures saved to:", figdir, "\n")
