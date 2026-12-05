# Shared configuration for RNA-seq analysis
# Sex-specific transcriptional changes in Alzheimer's disease

# ============================================================
# Diagnostic group labels
# ============================================================

group_levels <- c(
  "ND_F", "AD_F",
  "ND_M", "AD_M"
)

group_labels <- c(
  ND_F = "CU Female",
  AD_F = "ADD Female",
  ND_M = "CU Male",
  AD_M = "ADD Male"
)

# ============================================================
# Color palettes
# ============================================================

sex_colors <- c(
  Female = "#CC6677",
  Male = "#4477AA"
)

group_colors <- c(
  "CU Female" = "#EEA9B8",
  "ADD Female" = "#B2182B",
  "CU Male" = "#92C5DE",
  "ADD Male" = "#2166AC"
)

disease_colors <- c(
  CU = "#999999",
  ADD = "#D55E00"
)

# ============================================================
# Publication-style plotting theme
# ============================================================

theme_publication <- function(base_size = 12) {

  ggplot2::theme_classic(
    base_size = base_size
  ) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold",
        hjust = 0.5
      ),
      axis.title = ggplot2::element_text(
        face = "bold"
      ),
      axis.text = ggplot2::element_text(
        color = "black"
      ),
      legend.title = ggplot2::element_text(
        face = "bold"
      ),
      legend.position = "right",
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(
        face = "bold"
      )
    )
}

# ============================================================
# Figure export
# ============================================================

save_plot <- function(
    plot,
    filename,
    width = 7,
    height = 5,
    dpi = 300) {

  dir.create(
    dirname(filename),
    recursive = TRUE,
    showWarnings = FALSE
  )

  ggplot2::ggsave(
    filename = paste0(filename, ".pdf"),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    bg = "white"
  )

  ggplot2::ggsave(
    filename = paste0(filename, ".png"),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = dpi,
    bg = "white"
  )

  invisible(NULL)
}
