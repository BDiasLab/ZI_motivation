# =============================================================================
# PIT Sound Probe Analysis - Linear Mixed-Effects Models
# =============================================================================

# Load required packages
library(tidyverse)
library(lme4)
library(lmerTest)    # For p-values in mixed models
library(emmeans)     # For post-hoc comparisons
library(car)         # For Type III ANOVA
library(ggpubr)      # For stat_compare_means
library(performance) # For model diagnostics
library(effectsize)  # For effect sizes

# =============================================================================
# DATA LOADING AND PREPARATION
# =============================================================================

pit_sound_probe <- read.csv("/Users/laura/Desktop/GRADSCHOOL/DIAS/experiments_cohorts/vgat_cohort/pit/pit_sound_probe2_rate_cno_veh.csv")

# Set factor levels
pit_sound_probe$block <- factor(pit_sound_probe$block,
                                 levels = c("beginning", "sound1", "light1", "sound2", "light2"))
pit_sound_probe$treatm <- factor(pit_sound_probe$treatm, levels = c("veh", "cno"))
pit_sound_probe$group <- factor(pit_sound_probe$group, levels = c("gfp", "gi"))
pit_sound_probe$animal <- factor(pit_sound_probe$animal)  # Ensure animal is a factor

# Color schemes
sex_colors <- c("male" = "#4292C6", "female" = "#E34A33")

# Comparison lists for plots
block_comp <- list(
  c("beginning", "sound1"),
  c("sound1", "light1"),
  c("beginning", "light1"),
  c("light1", "sound2"),
  c("sound1", "sound2"),
  c("light2", "sound2"),
  c("light1", "light2")
)

# =============================================================================
# VISUALIZATION 1: Full 5-block data
# =============================================================================

ggplot(pit_sound_probe, aes(x = block, y = rate)) +
  geom_boxplot(aes(fill = block), alpha = 0.5, width = 0.5) +
  geom_jitter(aes(color = sex), width = 0.15, size = 2.5, alpha = 0.7) +
  scale_fill_manual(values = c("#CCCCCC", "lightblue", "lightyellow", "lightblue", "lightyellow")) +
  scale_color_manual(values = sex_colors, name = "Sex") +
  labs(title = "Probe Test After PIT: Paired Comparisons",
       x = "Block",
       y = "Pressing Rate") +
  theme_classic() +
  theme(
    plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 9),
    axis.text = element_text(size = 8),
    legend.position = "right",
    legend.title = element_text(size = 8),
    legend.text = element_text(size = 7),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5)
  ) +
  facet_wrap(. ~ group * treatm) +
  stat_compare_means(method = "wilcox.test", paired = TRUE, size = 3, comparisons = block_comp)

# =============================================================================
# LINEAR MIXED-EFFECTS MODEL 1: Full 5-block data
# =============================================================================

# Model with block, group, treatment, and all interactions
# Random intercept for animal (repeated measures)
lmm_full <- lmer(
  rate ~ block * group * treatm + (1 | animal),
  data = pit_sound_probe,
  REML = TRUE
)

# Model summary
cat("\n===============================================================\n")
cat("LINEAR MIXED-EFFECTS MODEL: Full 5-Block Data\n")
cat("===============================================================\n\n")
summary(lmm_full)

# Type III ANOVA table
cat("\n--- Type III ANOVA Table ---\n")
anova_full <- anova(lmm_full, type = 3, ddf = "Satterthwaite")
print(anova_full)

# Effect sizes (eta-squared)
cat("\n--- Effect Sizes (Eta-squared) ---\n")
eta_sq_full <- effectsize::eta_squared(anova_full, partial = TRUE, ci = 0.95)
print(eta_sq_full)

# Model diagnostics
cat("\n--- Model Diagnostics ---\n")
check_model(lmm_full)

# Post-hoc: Pairwise comparisons of blocks within each group x treatment
cat("\n--- Post-hoc: Block comparisons within Group x Treatment ---\n")
emm_block_full <- emmeans(lmm_full, pairwise ~ block | group:treatm, adjust = "tukey")
print(emm_block_full$contrasts)

# Post-hoc: Group comparisons within each block x treatment
cat("\n--- Post-hoc: Gi vs GFP within Block x Treatment ---\n")
emm_group_full <- emmeans(lmm_full, pairwise ~ group | block:treatm, adjust = "bonferroni")
print(emm_group_full$contrasts)

# Post-hoc: Treatment comparisons within each block x group
cat("\n--- Post-hoc: CNO vs Vehicle within Block x Group ---\n")
emm_treatm_full <- emmeans(lmm_full, pairwise ~ treatm | block:group, adjust = "bonferroni")
print(emm_treatm_full$contrasts)

# Key interaction: Does CNO effect in Gi differ from CNO effect in GFP?
cat("\n--- Interaction Contrast: CNO effect (Gi) vs CNO effect (GFP) ---\n")
emm_interaction_full <- emmeans(lmm_full, ~ group * treatm | block)
interaction_contrasts_full <- contrast(emm_interaction_full, interaction = "pairwise")
print(interaction_contrasts_full)

# =============================================================================
# AVERAGED DATA: Collapse across sound1/sound2 and light1/light2
# =============================================================================

pit_sound_probe_av <- pit_sound_probe %>%
  dplyr::group_by(animal, sex, treatm, group, block2) %>%
  dplyr::summarise(rate = mean(rate, na.rm = TRUE), .groups = "drop")

pit_sound_probe_av$block2 <- factor(pit_sound_probe_av$block2,
                                     levels = c("beginning", "sound", "light"))
pit_sound_probe_av$animal <- factor(pit_sound_probe_av$animal)

block_comp_av <- list(
  c("beginning", "sound"),
  c("beginning", "light"),
  c("sound", "light")
)

# =============================================================================
# VISUALIZATION 2: Averaged 3-block data
# =============================================================================

ggplot(pit_sound_probe_av, aes(x = block2, y = rate)) +
  geom_boxplot(aes(fill = block2), alpha = 0.5, width = 0.5) +
  geom_jitter(aes(color = sex), width = 0.15, size = 2.5, alpha = 0.7) +
  scale_fill_manual(values = c("#CCCCCC", "lightblue", "lightyellow")) +
  scale_color_manual(values = sex_colors, name = "Sex") +
  labs(title = "Probe Test After PIT: Averaged Blocks",
       x = "Epoch",
       y = "Pressing Rate") +
  theme_classic() +
  theme(
    plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 9),
    axis.text = element_text(size = 8),
    legend.position = "right",
    legend.title = element_text(size = 8),
    legend.text = element_text(size = 7),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5)
  ) +
  facet_wrap(. ~ group * treatm) +
  stat_compare_means(method = "wilcox.test", paired = TRUE, size = 3, comparisons = block_comp_av)

# =============================================================================
# LINEAR MIXED-EFFECTS MODEL 2: Averaged 3-block data (epoch analysis)
# =============================================================================

# Rename block2 to epoch for clarity in manuscript
pit_sound_probe_av <- pit_sound_probe_av %>%
  rename(epoch = block2)

# Model with epoch (baseline=beginning, CS+=sound, CS-=light), group, treatment
lmm_avg <- lmer(
  rate ~ epoch * group * treatm + (1 | animal),
  data = pit_sound_probe_av,
  REML = TRUE
)

cat("\n===============================================================\n")
cat("LINEAR MIXED-EFFECTS MODEL: Averaged Data (Epoch Analysis)\n")
cat("Epoch levels: beginning (baseline), sound (CS+), light (CS-)\n")
cat("===============================================================\n\n")
summary(lmm_avg)

# Type III ANOVA table
cat("\n--- Type III ANOVA Table ---\n")
anova_avg <- anova(lmm_avg, type = 3, ddf = "Satterthwaite")
print(anova_avg)

# Effect sizes
cat("\n--- Effect Sizes (Partial Eta-squared) ---\n")
eta_sq_avg <- effectsize::eta_squared(anova_avg, partial = TRUE, ci = 0.95)
print(eta_sq_avg)

# Post-hoc: Epoch comparisons within each group x treatment
cat("\n--- Post-hoc: Epoch (Baseline vs CS+ vs CS-) within Group x Treatment ---\n")
emm_epoch <- emmeans(lmm_avg, pairwise ~ epoch | group:treatm, adjust = "tukey")
print(emm_epoch$contrasts)

# Estimated marginal means
cat("\n--- Estimated Marginal Means by Epoch x Group x Treatment ---\n")
print(emm_epoch$emmeans)

# Post-hoc: Group comparisons (Gi vs GFP) within each epoch x treatment
cat("\n--- Post-hoc: Gi vs GFP within Epoch x Treatment ---\n")
emm_group_avg <- emmeans(lmm_avg, pairwise ~ group | epoch:treatm, adjust = "bonferroni")
print(emm_group_avg$contrasts)

# Post-hoc: Treatment comparisons (CNO vs Vehicle) within each epoch x group
cat("\n--- Post-hoc: CNO vs Vehicle within Epoch x Group ---\n")
emm_treatm_avg <- emmeans(lmm_avg, pairwise ~ treatm | epoch:group, adjust = "bonferroni")
print(emm_treatm_avg$contrasts)

# Critical test: Group x Treatment interaction within each epoch
# Does CNO have a different effect in Gi vs GFP?
cat("\n--- Critical Test: Group x Treatment Interaction by Epoch ---\n")
emm_gxt <- emmeans(lmm_avg, ~ group * treatm | epoch)
interaction_test <- contrast(emm_gxt, interaction = "pairwise")
print(interaction_test)

# =============================================================================
# SPECIFIC CONTRASTS FOR MANUSCRIPT
# =============================================================================

cat("\n===============================================================\n")
cat("KEY CONTRASTS FOR MANUSCRIPT\n")
cat("===============================================================\n\n")

# 1. Does CS+ (sound) increase pressing relative to baseline?
cat("--- CS+ (sound) vs Baseline ---\n")
emm_cs_plus <- emmeans(lmm_avg, pairwise ~ epoch, at = list(epoch = c("beginning", "sound")))
print(emm_cs_plus$contrasts)

# 2. Does CS- (light) increase pressing relative to baseline?
cat("\n--- CS- (light) vs Baseline ---\n")
emm_cs_minus <- emmeans(lmm_avg, pairwise ~ epoch, at = list(epoch = c("beginning", "light")))
print(emm_cs_minus$contrasts)

# 3. CS+ vs CS- (transfer specificity)
cat("\n--- CS+ vs CS- (Transfer Specificity) ---\n")
emm_transfer <- emmeans(lmm_avg, pairwise ~ epoch, at = list(epoch = c("sound", "light")))
print(emm_transfer$contrasts)

# 4. CNO effect in Gi group specifically (the key manipulation)
cat("\n--- CNO Effect in Gi Group (Key Manipulation) ---\n")
emm_gi_cno <- emmeans(lmm_avg, pairwise ~ treatm | epoch,
                       at = list(group = "gi"))
print(emm_gi_cno$contrasts)

# 5. CNO effect in GFP group (control - should be null)
cat("\n--- CNO Effect in GFP Group (Control) ---\n")
emm_gfp_cno <- emmeans(lmm_avg, pairwise ~ treatm | epoch,
                        at = list(group = "gfp"))
print(emm_gfp_cno$contrasts)

# =============================================================================
# MODEL WITH SEX AS COVARIATE (exploratory)
# =============================================================================

cat("\n===============================================================\n")
cat("EXPLORATORY: Model Including Sex\n")
cat("===============================================================\n\n")

lmm_sex <- lmer(
  rate ~ epoch * group * treatm + sex + (1 | animal),
  data = pit_sound_probe_av,
  REML = TRUE
)

anova_sex <- anova(lmm_sex, type = 3, ddf = "Satterthwaite")
cat("--- Type III ANOVA with Sex as Covariate ---\n")
print(anova_sex)

# Test sex effect
cat("\n--- Sex Effect ---\n")
emm_sex <- emmeans(lmm_sex, pairwise ~ sex)
print(emm_sex)

# =============================================================================
# FORMAT RESULTS FOR MANUSCRIPT
# =============================================================================

cat("\n===============================================================\n")
cat("FORMATTED RESULTS FOR MANUSCRIPT\n")
cat("===============================================================\n\n")

# Function to format LMM results
format_lmm_result <- function(anova_table, effect_name) {
  row <- anova_table[effect_name, ]
  p_val <- row$`Pr(>F)`
  p_formatted <- ifelse(p_val < 0.001, "p < 0.001", sprintf("p = %.3f", p_val))
  sprintf("%s: F(%.0f, %.1f) = %.2f, %s",
          effect_name, row$NumDF, row$DenDF, row$`F value`, p_formatted)
}

cat("--- Main Effects and Interactions (Averaged Model) ---\n")
for (effect in rownames(anova_avg)) {
  cat(format_lmm_result(anova_avg, effect), "\n")
}

# =============================================================================
# SUMMARY TABLE
# =============================================================================

cat("\n--- Summary Statistics by Condition ---\n")
summary_table <- pit_sound_probe_av %>%
  group_by(epoch, group, treatm) %>%
  summarise(
    n = n(),
    mean = mean(rate, na.rm = TRUE),
    sd = sd(rate, na.rm = TRUE),
    sem = sd / sqrt(n),
    median = median(rate, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(group, treatm, epoch)

print(summary_table, n = Inf)

# =============================================================================
# EXPORT RESULTS
# =============================================================================

# Save ANOVA results
write.csv(as.data.frame(anova_avg), "pit_lmm_anova_averaged.csv", row.names = TRUE)
write.csv(as.data.frame(anova_full), "pit_lmm_anova_full.csv", row.names = TRUE)

# Save post-hoc comparisons
write.csv(as.data.frame(emm_epoch$contrasts), "pit_posthoc_epoch.csv", row.names = FALSE)
write.csv(as.data.frame(emm_group_avg$contrasts), "pit_posthoc_group.csv", row.names = FALSE)
write.csv(as.data.frame(emm_treatm_avg$contrasts), "pit_posthoc_treatment.csv", row.names = FALSE)

# Save summary statistics
write.csv(summary_table, "pit_summary_statistics.csv", row.names = FALSE)

cat("\n\nResults exported to CSV files.\n")
