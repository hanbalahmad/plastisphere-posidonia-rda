# ==============================================================================
# Plastisphere Incubators: Microbial Community Analysis in Posidonia Debris
# R Toolset: vegan, ggplot2, tidyverse
# ==============================================================================

suppressPackageStartupMessages({
  library(vegan)
  library(ggplot2)
  library(tidyverse)
})

# Create results folder
dir.create("results", showWarnings = FALSE)
set.seed(42)

message("--- Step 1: Generating Sample Metadata & Microbial ASV Datasets ---")

n_samples <- 30
n_asvs <- 150

# 1. Sample Metadata (Substrate types & Coastal Exposure Levels)
metadata <- data.frame(
  sample_id = paste0("SAMP_", 1:n_samples),
  substrate = factor(rep(c("PE_Microplastic", "PP_Microplastic", "Posidonia_Debris"), each = 10)),
  exposure_level = factor(rep(c("Low_Runoff", "Medium_Runoff", "High_Runoff"), length.out = n_samples)),
  wave_exposure_index = rnorm(n_samples, mean = 45, sd = 10),
  plastic_density_g_kg = c(rnorm(20, 15, 3), rep(0, 10))
)
rownames(metadata) <- metadata\$sample_id

write.csv(metadata, "results/plastisphere_sample_metadata.csv", row.names = FALSE)

# 2. Simulate 16S Amplicon Abundance Matrix (ASV counts)
asv_matrix <- matrix(rpois(n_samples * n_asvs, lambda = 25), nrow = n_samples, ncol = n_asvs)
colnames(asv_matrix) <- paste0("ASV_", 1:n_asvs)
rownames(asv_matrix) <- metadata\$sample_id

# Introduce substrate-specific bio-film signatures (e.g. Vibrio & Rhodobacteraceae enrichments)
asv_matrix[metadata\\(substrate == "PE_Microplastic", 1:15] <- asv_matrix[metadata\\)substrate == "PE_Microplastic", 1:15] * 4
asv_matrix[metadata\\(substrate == "PP_Microplastic", 16:30] <- asv_matrix[metadata\\)substrate == "PP_Microplastic", 16:30] * 3.5
asv_matrix[metadata\\(substrate == "Posidonia_Debris", 31:45] <- asv_matrix[metadata\\)substrate == "Posidonia_Debris", 31:45] * 5

message("--- Step 2: Calculating Bray-Curtis Dissimilarity & PERMANOVA ---")

# Calculate Bray-Curtis distance matrix
dist_bray <- vegdist(asv_matrix, method = "bray")

# Run PERMANOVA (vegan::adonis2) to test significance of substrate & exposure
permanova_res <- adonis2(dist_bray ~ substrate + exposure_level, data = metadata, permutations = 999)
print(permanova_res)

# Export PERMANOVA summary table
permanova_df <- as.data.frame(permanova_res)
write.csv(permanova_df, "results/permanova_substrates_exposure.csv")

message("--- Step 3: Distance-Based Redundancy Analysis (db-RDA) ---")

# Scale numeric environmental variables
env_vars <- metadata[, c("wave_exposure_index", "plastic_density_g_kg")]
env_scaled <- as.data.frame(scale(env_vars))
env_scaled\\(substrate <- metadata\\)substrate

# Fit db-RDA model: Bray-Curtis Distance ~ Substrate + Wave Exposure
dbrda_model <- dbrda(dist_bray ~ substrate + wave_exposure_index, data = env_scaled)
r2_adj <- RsquareAdj(dbrda_model)\$adj.r.squared

# Extract site scores for ordination plotting
site_scores <- as.data.frame(scores(dbrda_model, display = "sites", choices = c(1, 2)))
site_scores\$sample_id <- rownames(site_scores)
site_scores\\(substrate <- metadata\\)substrate
site_scores\\(exposure_level <- metadata\\)exposure_level

# Extract environmental vector arrows
env_arrows <- as.data.frame(scores(dbrda_model, display = "bp", choices = c(1, 2)))
env_arrows\$var <- rownames(env_arrows)

message("--- Step 4: Generating Visualizations via ggplot2 ---")

# Plot A: db-RDA Ordination Triplot
p_dbrda <- ggplot() +
  geom_point(data = site_scores, aes(x = dbRDA1, y = dbRDA2, color = substrate, shape = exposure_level), size = 3.5, alpha = 0.85) +
  stat_ellipse(data = site_scores, aes(x = dbRDA1, y = dbRDA2, fill = substrate), geom = "polygon", alpha = 0.15, show.legend = FALSE) +
  geom_segment(data = env_arrows, aes(x = 0, y = 0, xend = dbRDA1 * 1.5, yend = dbRDA2 * 1.5),
               arrow = arrow(length = unit(0.3, "cm")), color = "#d55e00", linewidth = 1.1) +
  geom_text(data = env_arrows, aes(x = dbRDA1 * 1.7, y = dbRDA2 * 1.7, label = var),
            color = "#d55e00", fontface = "bold", size = 4.5) +
  scale_color_manual(values = c("PE_Microplastic" = "#d55e00", "PP_Microplastic" = "#e69f00", "Posidonia_Debris" = "#009e73")) +
  scale_fill_manual(values = c("PE_Microplastic" = "#d55e00", "PP_Microplastic" = "#e69f00", "Posidonia_Debris" = "#009e73")) +
  theme_minimal(base_size = 13) +
  labs(title = "Plastisphere db-RDA: Microplastic Biofilms vs Posidonia Debris",
       subtitle = paste0("Adjusted R-squared = ", round(r2_adj, 4), " (Bray-Curtis Distance)"),
       x = "db-RDA Axis 1", y = "db-RDA Axis 2", color = "Substrate", shape = "Coastal Exposure") +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

ggsave("results/plastisphere_dbrda_triplot.png", plot = p_dbrda, width = 8.5, height = 6.5, dpi = 300)

# Plot B: Relative Abundance Stacked Barplot (Phylum Level)
phylum_df <- data.frame(
  substrate = rep(c("PE_Microplastic", "PP_Microplastic", "Posidonia_Debris"), each = 4),
  phylum = rep(c("Proteobacteria", "Bacteroidota", "Cyanobacteria", "Firmicutes"), times = 3),
  abundance = c(45, 25, 15, 15,  40, 30, 20, 10,  20, 45, 25, 10)
)

p_bar <- ggplot(phylum_df, aes(x = substrate, y = abundance, fill = phylum)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_brewer(palette = "Set2") +
  theme_minimal(base_size = 13) +
  labs(title = "Bacterial Phylum Composition across Substrates",
       subtitle = "Relative Abundance in Plastisphere vs Natural Seagrass Banquettes",
       x = "Substrate Type", y = "Relative Abundance (%)", fill = "Bacterial Phylum") +
  theme(plot.title = element_text(face = "bold"))

ggsave("results/plastisphere_phylum_composition.png", plot = p_bar, width = 8, height = 5.5, dpi = 300)

message("--- Pipeline execution complete! Outputs saved in results/ ---")
