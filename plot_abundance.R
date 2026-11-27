library(dplyr)
library(tidyr)
library(ggplot2)

# 1. Load and convert to relative abundance (%)
df <- read.csv("results/species_abundance_matrix.csv", check.names = FALSE)
rel_df <- df %>%
  mutate(across(-Taxon, ~ (.x / sum(.x)) * 100))

write.csv(rel_df, "results/species_relative_abundance.csv", row.names = FALSE)

# 2. Pick Top 15 taxa (excluding Unclassified) and group the rest into 'Other / Unclassified'
top15 <- rel_df %>%
  filter(Taxon != "Unclassified") %>%
  mutate(mean_abund = rowMeans(across(-Taxon))) %>%
  slice_max(mean_abund, n = 15) %>%
  pull(Taxon)

plot_long <- rel_df %>%
  mutate(Taxon_grouped = ifelse(Taxon %in% top15, Taxon, "Other / Unclassified")) %>%
  group_by(Taxon_grouped) %>%
  summarise(across(-Taxon, sum), .groups = "drop") %>%
  pivot_longer(-Taxon_grouped, names_to = "Sample", values_to = "Abundance")

# Keep 'Other / Unclassified' at the top of the stacked bars
plot_long$Taxon_grouped <- factor(
  plot_long$Taxon_grouped,
  levels = c(top15, "Other / Unclassified")
)

# 3. Plot
p <- ggplot(plot_long, aes(x = Sample, y = Abundance, fill = Taxon_grouped)) +
  geom_bar(stat = "identity", width = 0.78, color = "white", linewidth = 0.2) +
  scale_fill_manual(values = c(scales::hue_pal()(15), "#D3D3D3")) +
  labs(
    title = "Top 15 Gut Bacterial Taxa Across Samples (16S DADA2)",
    x = "Sample ID",
    y = "Relative Abundance (%)",
    fill = "Taxon"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.major.x = element_blank()
  )

ggsave("results/top15_species_barplot.png", p, width = 12, height = 6, dpi = 300)
