# =============================================================================
# PIT Analysis: GFP Control Group - Epoch Effects
# Statistics for manuscript: Testing epoch effect in GFP-vehicle and GFP-CNO
# =============================================================================

# Load packages
library(lme4)
library(lmerTest)
library(emmeans)
library(tidyverse)

# =============================================================================
# DATA LOADING AND PREPARATION
# =============================================================================

pit_sound_probe <- read.csv("/Users/laura/Desktop/GRADSCHOOL/DIAS/experiments_cohorts/vgat_cohort/pit/pit_sound_probe2_rate_cno_veh.csv")

pit_sound_probe$block <- factor(pit_sound_probe$block,
                                 levels = c("beginning", "sound1", "light1", "sound2", "light2"))
pit_sound_probe$treatm <- factor(pit_sound_probe$treatm, levels = c("veh", "cno"))
pit_sound_probe$group <- factor(pit_sound_probe$group, levels = c("gfp", "gi"))
pit_sound_probe$animal <- factor(pit_sound_probe$animal)

# Create epoch column by collapsing sound1/sound2 and light1/light2
pit_sound_probe <- pit_sound_probe %>%
  dplyr::mutate(epoch = dplyr::case_when(
    block == "beginning" ~ "beginning",
    block %in% c("sound1", "sound2") ~ "sound",
    block %in% c("light1", "light2") ~ "light"
  ))

# Create averaged epoch data (beginning, sound, light)
pit_avg <- pit_sound_probe %>%
  dplyr::group_by(animal, sex, treatm, group, epoch) %>%
  dplyr::summarise(rate = mean(rate, na.rm = TRUE), .groups = "drop")

pit_avg$epoch <- factor(pit_avg$epoch, levels = c("beginning", "sound", "light"))

# =============================================================================
# ANALYSIS 1: GFP-Vehicle group - Test epoch effect
# =============================================================================

gfp_veh <- pit_avg %>% dplyr::filter(group == "gfp" & treatm == "veh")

lmm_gfp_veh <- lmer(rate ~ epoch + (1 | animal), data = gfp_veh)
anova_gfp_veh <- anova(lmm_gfp_veh, type = 3, ddf = "Satterthwaite")

cat("\n=== GFP-Vehicle: Epoch Effect ===\n")
print(anova_gfp_veh)

# Extract values for manuscript
f_val_gfp_veh <- anova_gfp_veh["epoch", "F value"]
df1_gfp_veh <- anova_gfp_veh["epoch", "NumDF"]
df2_gfp_veh <- anova_gfp_veh["epoch", "DenDF"]
p_val_gfp_veh <- anova_gfp_veh["epoch", "Pr(>F)"]

cat(sprintf("\nGFP-Vehicle: F(%d, %.1f) = %.2f, p = %.3f\n",
            df1_gfp_veh, df2_gfp_veh, f_val_gfp_veh, p_val_gfp_veh))

# =============================================================================
# ANALYSIS 2: GFP-CNO group - Test epoch effect
# =============================================================================

gfp_cno <- pit_avg %>% dplyr::filter(group == "gfp" & treatm == "cno")

lmm_gfp_cno <- lmer(rate ~ epoch + (1 | animal), data = gfp_cno)
anova_gfp_cno <- anova(lmm_gfp_cno, type = 3, ddf = "Satterthwaite")

cat("\n=== GFP-CNO: Epoch Effect ===\n")
print(anova_gfp_cno)

# Extract values for manuscript
f_val_gfp_cno <- anova_gfp_cno["epoch", "F value"]
df1_gfp_cno <- anova_gfp_cno["epoch", "NumDF"]
df2_gfp_cno <- anova_gfp_cno["epoch", "DenDF"]
p_val_gfp_cno <- anova_gfp_cno["epoch", "Pr(>F)"]

cat(sprintf("\nGFP-CNO: F(%d, %.1f) = %.2f, p = %.3f\n",
            df1_gfp_cno, df2_gfp_cno, f_val_gfp_cno, p_val_gfp_cno))

# =============================================================================
# FORMATTED OUTPUT FOR MANUSCRIPT
# =============================================================================

cat("\n\n=== COPY-PASTE FOR MANUSCRIPT ===\n")
cat(sprintf("GFP-vehicle: F(2, %.1f) = %.2f, p = %.3f\n",
            df2_gfp_veh, f_val_gfp_veh, p_val_gfp_veh))
cat(sprintf("GFP-CNO: F(2, %.1f) = %.2f, p = %.3f\n",
            df2_gfp_cno, f_val_gfp_cno, p_val_gfp_cno))

# =============================================================================
# POST-HOC: Epoch comparisons to confirm no CS+ elevation
# =============================================================================

cat("\n=== Post-hoc: Epoch comparisons in GFP-Vehicle ===\n")
emm_gfp_veh <- emmeans(lmm_gfp_veh, pairwise ~ epoch, adjust = "tukey")
print(emm_gfp_veh$contrasts)

cat("\n=== Post-hoc: Epoch comparisons in GFP-CNO ===\n")
emm_gfp_cno <- emmeans(lmm_gfp_cno, pairwise ~ epoch, adjust = "tukey")
print(emm_gfp_cno$contrasts)

# =============================================================================
# ADDITIONAL: Gi group analyses for comparison
# =============================================================================

cat("\n\n=== BONUS: Gi Group Analyses ===\n")

# Gi-Vehicle
gi_veh <- pit_avg %>% dplyr::filter(group == "gi" & treatm == "veh")
lmm_gi_veh <- lmer(rate ~ epoch + (1 | animal), data = gi_veh)
anova_gi_veh <- anova(lmm_gi_veh, type = 3, ddf = "Satterthwaite")

cat("\n=== Gi-Vehicle: Epoch Effect ===\n")
print(anova_gi_veh)

f_val_gi_veh <- anova_gi_veh["epoch", "F value"]
df2_gi_veh <- anova_gi_veh["epoch", "DenDF"]
p_val_gi_veh <- anova_gi_veh["epoch", "Pr(>F)"]

cat(sprintf("\nGi-Vehicle: F(2, %.1f) = %.2f, p = %.3f\n",
            df2_gi_veh, f_val_gi_veh, p_val_gi_veh))

# Gi-CNO
gi_cno <- pit_avg %>% dplyr::filter(group == "gi" & treatm == "cno")
lmm_gi_cno <- lmer(rate ~ epoch + (1 | animal), data = gi_cno)
anova_gi_cno <- anova(lmm_gi_cno, type = 3, ddf = "Satterthwaite")

cat("\n=== Gi-CNO: Epoch Effect ===\n")
print(anova_gi_cno)

f_val_gi_cno <- anova_gi_cno["epoch", "F value"]
df2_gi_cno <- anova_gi_cno["epoch", "DenDF"]
p_val_gi_cno <- anova_gi_cno["epoch", "Pr(>F)"]

cat(sprintf("\nGi-CNO: F(2, %.1f) = %.2f, p = %.3f\n",
            df2_gi_cno, f_val_gi_cno, p_val_gi_cno))

# Post-hoc for Gi-CNO (the key condition)
cat("\n=== Post-hoc: Epoch comparisons in Gi-CNO ===\n")
emm_gi_cno <- emmeans(lmm_gi_cno, pairwise ~ epoch, adjust = "tukey")
print(emm_gi_cno$contrasts)

# =============================================================================
# FULL SUMMARY TABLE
# =============================================================================

cat("\n\n=== FULL SUMMARY FOR MANUSCRIPT ===\n")
cat(sprintf("GFP-vehicle: F(2, %.1f) = %.2f, p = %.3f\n",
            df2_gfp_veh, f_val_gfp_veh, p_val_gfp_veh))
cat(sprintf("GFP-CNO: F(2, %.1f) = %.2f, p = %.3f\n",
            df2_gfp_cno, f_val_gfp_cno, p_val_gfp_cno))
cat(sprintf("Gi-vehicle: F(2, %.1f) = %.2f, p = %.3f\n",
            df2_gi_veh, f_val_gi_veh, p_val_gi_veh))
cat(sprintf("Gi-CNO: F(2, %.1f) = %.2f, p = %.3f\n",
            df2_gi_cno, f_val_gi_cno, p_val_gi_cno))
