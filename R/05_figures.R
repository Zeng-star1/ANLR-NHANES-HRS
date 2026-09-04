#!/usr/bin/env Rscript

# Render publication figures from aggregate analysis outputs only.
source(file.path("config", "paths.R"))
if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2.", call. = FALSE)

curve_path <- file.path(PATHS$results, "association", "rcs_curves.csv")
if (!file.exists(curve_path)) stop("Run R/02_association_models.R first.", call. = FALSE)
curves <- utils::read.csv(curve_path, check.names = FALSE)
primary <- curves[curves$specification == "winsorized_primary", , drop = FALSE]
p <- ggplot2::ggplot(primary, ggplot2::aes(x = ANLR, y = HR)) +
  ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), fill = "grey85", colour = NA) +
  ggplot2::geom_line(linewidth = 0.8, colour = "#0072B2") +
  ggplot2::geom_vline(xintercept = 2.19, linetype = 2, colour = "grey35") +
  ggplot2::scale_y_log10() +
  ggplot2::labs(x = "ANLR", y = "Hazard ratio", title = "Five-year all-cause mortality") +
  ggplot2::theme_classic(base_size = 11)
figure_dir <- file.path(PATHS$results, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
ggplot2::ggsave(file.path(figure_dir, "nhanes_rcs_primary.png"), p, width = 6.5, height = 4.5, dpi = 600)
message("Aggregate-only figure written to ", figure_dir)
