
# =============================================================================
# Pakistani OSCC vs PJL: Pathway-level genomic variation
# Updated Pakistani denominator: 30
# PJL denominator: 96
# =============================================================================

library(ggplot2)
library(dplyr)
library(tidyr)

# -----------------------------------------------------------------------------
# 1. Cohort colour palette
# -----------------------------------------------------------------------------

palette_cohort <- c(
  "Pakistani" = "#D55E00",
  "TCGA_EUR"  = "#0072B2",
  "PJL"       = "#009E73"
)

# -----------------------------------------------------------------------------
# 2. Pakistani OSCC pathway data
# -----------------------------------------------------------------------------


pak <- data.frame(
  Pathway = c(
    "DDR", "WNT", "PI3K", "RAS",
    "NOTCH", "TP53_CellCycle", "FAT1"
  ),
  Pak_n = c(
    22, 11, 11, 9,
    16, 20, 13
  ),
  Pak_total = 30
) %>%
  dplyr::mutate(
    Pak_pct = round(100 * Pak_n / Pak_total, 1)
  )

print(pak)

# -----------------------------------------------------------------------------
# 3. PJL pathway data from your Bash analysis
# -----------------------------------------------------------------------------

pjl <- data.frame(
  Pathway = c(
    "DDR",
    "WNT",
    "PI3K",
    "RAS",
    "NOTCH",
    "TP53_CellCycle",
    "FAT1"
  ),
  PJL_n = c(
    31,
    35,
    14,
    9,
    7,
    3,
    17
  ),
  PJL_total = 96
) %>%
  mutate(
    PJL_pct = round(100 * PJL_n / PJL_total, 1)
  )

# -----------------------------------------------------------------------------
# 4. Combine datasets for plotting
# -----------------------------------------------------------------------------

plot_data <- full_join(
  pak %>%
    dplyr::select(Pathway, Pak_pct),
  pjl %>%
    dplyr::select(Pathway, PJL_pct),
  by = "Pathway"
) %>%
  pivot_longer(
    cols = c(Pak_pct, PJL_pct),
    names_to = "Cohort",
    values_to = "Percentage"
  ) %>%
  mutate(
    Cohort = recode(
      Cohort,
      "Pak_pct" = "Pakistani",
      "PJL_pct" = "PJL"
    ),
    Pathway = recode(
      Pathway,
      "TP53_CellCycle" = "TP53 / Cell cycle"
    )
  )

# -----------------------------------------------------------------------------
# 5. Set pathway order
# -----------------------------------------------------------------------------

pathway_order <- c(
  "DDR",
  "WNT",
  "PI3K",
  "RAS",
  "NOTCH",
  "TP53 / Cell cycle",
  "FAT1"
)

plot_data$Pathway <- factor(
  plot_data$Pathway,
  levels = rev(pathway_order)
)

plot_data$Cohort <- factor(
  plot_data$Cohort,
  levels = c("Pakistani", "PJL")
)

# -----------------------------------------------------------------------------
# 6. Generate coloured figure
# -----------------------------------------------------------------------------

p <- ggplot(
  plot_data,
  aes(
    x = Percentage,
    y = Pathway,
    fill = Cohort
  )
) +
  geom_col(
    width = 0.68,
    na.rm = TRUE
  ) +
  geom_text(
    aes(
      label = ifelse(
        is.na(Percentage),
        "",
        sprintf("%.1f%%", Percentage)
      )
    ),
    hjust = -0.15,
    size = 3.5,
    na.rm = TRUE
  ) +
  facet_wrap(
    ~Cohort,
    ncol = 2
  ) +
  scale_fill_manual(
    values = palette_cohort,
    drop = FALSE
  ) +
  scale_x_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, 20),
    expand = expansion(
      mult = c(0, 0.08)
    )
  ) +
  labs(
    title = "Pathway-level genomic variation across datasets",
    x = "Samples or individuals (%)",
    y = NULL,
    caption = paste(
      "Pakistani OSCC: somatic tumour alterations (n = 30).",
      "PJL: individuals carrying at least one qualifying rare",
      "genotype in the pathway gene set (n = 96).",
      "Variant definitions differ between cohorts;",
      "percentages are descriptive and not directly comparable."
    )
  ) +
  theme_classic(
    base_size = 12
  ) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 14
    ),
    strip.background = element_rect(
      fill = "grey90",
      colour = NA
    ),
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    axis.text.y = element_text(
      colour = "black"
    ),
    panel.spacing = grid::unit(
      1.2,
      "lines"
    ),
    plot.caption = element_text(
      size = 9,
      hjust = 0
    ),
    legend.position = "none"
  )

# Display figure
print(p)

# -----------------------------------------------------------------------------
# 7. Save high-resolution figures
# -----------------------------------------------------------------------------

ggsave(
  filename = "Pakistani_OSCC_vs_PJL_pathway_variation.png",
  plot = p,
  width = 10,
  height = 5.5,
  dpi = 600,
  bg = "white"
)

ggsave(
  filename = "Pakistani_OSCC_vs_PJL_pathway_variation.pdf",
  plot = p,
  width = 10,
  height = 5.5,
  bg = "white"
)

# -----------------------------------------------------------------------------
# 8. Print the data used in the figure for verification
# -----------------------------------------------------------------------------

cat("\nPakistani OSCC pathway percentages:\n")
print(pak)

cat("\nPJL pathway percentages:\n")
print(pjl)

cat("\nFigure saved as:\n")
cat("  Pakistani_OSCC_vs_PJL_pathway_variation.png\n")
cat("  Pakistani_OSCC_vs_PJL_pathway_variation.pdf\n")
