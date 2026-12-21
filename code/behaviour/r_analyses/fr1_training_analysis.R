# FR1 Training Progress Analysis - PIT cohort
# Plots learning progression split by group (GI/Control) and sex (Female/Male)

library(tidyverse)
library(lubridate)

# Read training data
data <- read.csv("/Users/laura/Desktop/GRADSCHOOL/DIAS/experiments_cohorts/vgat_cohort/pit/fr1_training/pit_fr1_training.csv")

# Clean column names (they have newlines in them)
colnames(data) <- c("subject", "date", "time", "experiment", "total_time", "presses")

# Read metadata
meta <- read_csv("/Users/laura/Desktop/GRADSCHOOL/DIAS/experiments_cohorts/vgat_cohort/pit/fr1_training/pit_gi_meta.csv")

# Select relevant columns and create labels
meta <- meta %>%
  select(animal, virus, sex) %>%
  mutate(
    group_label = case_when(
      virus == "GI" ~ "GI",
      virus == "GFP" ~ "Control",
      TRUE ~ virus
    ),
    sex_label = case_when(
      sex == "female" ~ "Female",
      sex == "male" ~ "Male",
      TRUE ~ sex
    )
  )

# Convert date to Date type
data <- data %>%
  mutate(date = mdy(date))

# For each animal, if multiple sessions on same day, keep the one with highest presses
data_filtered <- data %>%
  group_by(subject, date) %>%
  slice_max(presses, n = 1, with_ties = FALSE) %>%
  ungroup()

# For each animal, convert dates to training day (1, 2, 3, etc.)
data_with_day <- data_filtered %>%
  group_by(subject) %>%
  arrange(date) %>%
  mutate(training_day = dense_rank(date)) %>%
  ungroup()

# Join with metadata
data_merged <- data_with_day %>%
  left_join(meta, by = c("subject" = "animal"))

# Check for unmatched subjects
unmatched <- data_merged %>% filter(is.na(group_label)) %>% distinct(subject)
if(nrow(unmatched) > 0) {
  cat("Warning: Unmatched subjects:\n")
  print(unmatched)
}

# Filter to only matched subjects
data_merged <- data_merged %>%
  filter(!is.na(group_label))

# Save processed data
write_csv(data_merged, "fr1_training_processed.csv")

# Calculate mean and CI for each training day, group, and sex
summary_data <- data_merged %>%
  group_by(training_day, group_label, sex_label) %>%
  summarise(
    n = n(),
    mean_presses = mean(presses),
    sd_presses = sd(presses),
    se = sd_presses / sqrt(n),
    ci_lower = mean_presses - 1.96 * se,
    ci_upper = mean_presses + 1.96 * se,
    .groups = "drop"
  )

# Print summary
print(summary_data, n = 50)

# Filter to days 1-12, remove days 4 and 9, relabel as 1-10
summary_plot <- summary_data %>%
  filter(training_day <= 12, !training_day %in% c(4, 9)) %>%
  mutate(training_day_label = case_when(
    training_day <= 3 ~ training_day,
    training_day <= 8 ~ training_day - 1,  # shift days 5-8 to 4-7
    TRUE ~ training_day - 2  # shift days 10-12 to 8-10
  ))

# Create the 4-panel faceted plot
p1 <- ggplot(summary_plot, aes(x = training_day_label, y = mean_presses)) +
  geom_line(linewidth = 1, color = "steelblue") +
  geom_point(size = 2, color = "steelblue") +
  geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper),
                width = 0.2, color = "steelblue") +
  facet_grid(sex_label ~ group_label) +
  labs(
    title = "FR1 Training Progress",
    x = "Training Day",
    y = "Number of Lever Presses"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    strip.text = element_text(size = 11, face = "bold"),
    strip.background = element_rect(fill = "grey90")
  ) +
  scale_x_continuous(breaks = seq(1, 10, by = 1))

# Save faceted plot
ggsave("fr1_training_progress.png", p1, width = 10, height = 8, dpi = 300)

# Create combined plot with all groups color-coded
summary_plot <- summary_plot %>%
  mutate(group_sex = paste(group_label, sex_label, sep = " - "))

p2 <- ggplot(summary_plot, aes(x = training_day_label, y = mean_presses,
                                color = group_sex, group = group_sex)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper),
                width = 0.2) +
  labs(
    title = "FR1 Training Progress",
    x = "Training Day",
    y = "Number of Lever Presses",
    color = "Group"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    legend.position = "right"
  ) +
  scale_x_continuous(breaks = seq(1, 10, by = 1)) +
  scale_color_manual(values = c("Control - Female" = "#E69F00",
                                 "Control - Male" = "#56B4E9",
                                 "GI - Female" = "#D55E00",
                                 "GI - Male" = "#0072B2"))

# Save combined plot
ggsave("/Users/laura/Desktop/GRADSCHOOL/DIAS/experiments_cohorts/vgat_cohort/pit/fr1_training/fr1_training_progress_combined2.pdf", p2, width = 8, height = 5, dpi = 300)

print("Analysis complete. Files saved:")
print("  - fr1_training_processed.csv")
print("  - fr1_training_progress.png (4-panel faceted)")
print("  - fr1_training_progress_combined.png (color-coded)")
