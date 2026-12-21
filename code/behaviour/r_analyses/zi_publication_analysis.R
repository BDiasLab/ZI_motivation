# =============================================================================
# Zona Incerta Publication Analysis Script
# Generates a stacked bar chart of ZI publications by topic and decade
# =============================================================================

library(rentrez)
library(ggplot2)
library(dplyr)
library(tidyr)
library(scales)

# =============================================================================
# PART 1: Define Search Parameters
# =============================================================================

# Define time periods (updated to include 2025)
time_periods <- list(
  "1960-1969" = c(1960, 1969),
  "1970-1979" = c(1970, 1979),
  "1980-1989" = c(1980, 1989),
  "1990-1999" = c(1990, 1999),
  "2000-2009" = c(2000, 2009),
  "2010-2019" = c(2010, 2019),
  "2020-2025" = c(2020, 2025)
)

# Define topics and their PubMed search terms (updated list)
topics <- list(
  "Movement" = '("zona incerta") AND (movement OR locomotion OR locomotor OR motor) NOT (Parkinson OR DBS OR "deep brain stimulation")',
  "Feeding" = '("zona incerta") AND (feeding OR food OR hunger OR appetite OR eating OR orexin OR drinking OR consummatory)',
  "Hormones" = '("zona incerta") AND (hormone OR hormonal OR reproductive OR sexual OR estrogen OR testosterone OR gonadal)',
  "Parkinson's" = '("zona incerta") AND (Parkinson OR parkinsonian)',
  "Threat and Stress" = '("zona incerta") AND (threat OR fear OR stress OR anxiety OR defensive OR escape OR predator OR aversive)',
  "Motivation" = '("zona incerta") AND (motivation OR reward OR reinforcement OR incentive OR effort OR wanting)',
  "Deep Brain Stimulation" = '("zona incerta") AND ("deep brain stimulation" OR DBS)',
  "Pain" = '("zona incerta") AND (pain OR nociception OR nociceptive OR analgesia OR antinociception)',
  "Other" = NULL  # Will be calculated as remainder
)

# =============================================================================
# PART 2: Function to Query PubMed
# =============================================================================

search_pubmed <- function(query, year_start, year_end) {
  # Add date range to query
  full_query <- paste0(query, ' AND (', year_start, ':', year_end, '[dp])')

  # Add delay to avoid overwhelming the API
  Sys.sleep(0.4)

  # Perform search
  tryCatch({
    result <- entrez_search(db = "pubmed", term = full_query, retmax = 0)
    return(result$count)
  }, error = function(e) {
    message(paste("Error with query:", full_query))
    return(0)
  })
}

# Function to get total ZI publications for a time period
get_total_zi <- function(year_start, year_end) {
  query <- paste0('"zona incerta" AND (', year_start, ':', year_end, '[dp])')
  Sys.sleep(0.4)
  tryCatch({
    result <- entrez_search(db = "pubmed", term = query, retmax = 0)
    return(result$count)
  }, error = function(e) {
    return(0)
  })
}

# =============================================================================
# PART 3: Collect Data from PubMed
# =============================================================================

message("Querying PubMed... This may take a few minutes.")
message("=========================================")

# Initialize results dataframe
results <- data.frame(
  decade = character(),
  topic = character(),
  count = numeric(),
  stringsAsFactors = FALSE
)

# Loop through time periods and topics
for (period_name in names(time_periods)) {
  years <- time_periods[[period_name]]
  message(paste("\nSearching period:", period_name))

  # Get total ZI papers for this period
  total_zi <- get_total_zi(years[1], years[2])
  message(paste("  Total ZI papers:", total_zi))

  topic_sum <- 0

  # Search each topic
  for (topic_name in names(topics)) {
    if (topic_name != "Other" && !is.null(topics[[topic_name]])) {
      count <- search_pubmed(topics[[topic_name]], years[1], years[2])
      message(paste("  ", topic_name, ":", count))

      results <- rbind(results, data.frame(
        decade = period_name,
        topic = topic_name,
        count = count,
        stringsAsFactors = FALSE
      ))

      topic_sum <- topic_sum + count
    }
  }

  # Calculate "Other" as remainder (avoid negative values)
  other_count <- max(0, total_zi - topic_sum)
  message(paste("  Other:", other_count))

  results <- rbind(results, data.frame(
    decade = period_name,
    topic = "Other",
    count = other_count,
    stringsAsFactors = FALSE
  ))
}

message("\n=========================================")
message("Data collection complete!")

# =============================================================================
# PART 4: Prepare Data for Plotting
# =============================================================================

# Set factor levels for proper ordering
results$decade <- factor(results$decade,
                         levels = rev(c("1960-1969", "1970-1979", "1980-1989",
                                       "1990-1999", "2000-2009", "2010-2019",
                                       "2020-2025")))

results$topic <- factor(results$topic,
                        levels = c("Movement", "Feeding", "Hormones",
                                  "Parkinson's", "Threat and Stress",
                                  "Motivation", "Deep Brain Stimulation",
                                  "Pain", "Other"))

# =============================================================================
# PART 5: Define Colors and Create Plot
# =============================================================================

# Color palette - updated for new topics
topic_colors <- c(
  "Movement" = "#9BC4E2",
  "Feeding" = "#D2691E",
  "Hormones" = "#DDA0CB",
  "Parkinson's" = "#1E4D7A",
  "Threat and Stress" = "#4A7C59",
  "Motivation" = "#DAA520",
  "Deep Brain Stimulation" = "#0A1929",
  "Pain" = "#8B3A3A",
  "Other" = "#5A5A5A"
)

# Create the plot
p <- ggplot(results, aes(x = count, y = decade, fill = topic)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  scale_fill_manual(values = topic_colors,
                    name = NULL) +
  scale_x_continuous(expand = c(0, 0),
                     breaks = seq(0, 150, by = 10)) +
  labs(
    x = "Number of publications",
    y = "Date of publication",
    title = "Zona Incerta Publications by Research Topic"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    legend.position = "bottom",
    legend.text = element_text(size = 9),
    legend.key.size = unit(0.4, "cm"),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.text = element_text(size = 11, color = "black"),
    axis.title = element_text(size = 12),
    plot.margin = margin(20, 20, 20, 20)
  ) +
  guides(fill = guide_legend(nrow = 3, byrow = TRUE))

# Display the plot
print(p)

# =============================================================================
# PART 6: Save Outputs
# =============================================================================

# Save the figure
ggsave("zi_publications_by_topic.png", p,
       width = 10, height = 7, dpi = 300, bg = "white")
ggsave("zi_publications_by_topic.pdf", p,
       width = 10, height = 7)

message("\nFigures saved as:")
message("  - zi_publications_by_topic.png")
message("  - zi_publications_by_topic.pdf")

# Save the data as CSV for reference
results_wide <- results %>%
  pivot_wider(names_from = topic, values_from = count)

write.csv(results, "zi_publications_long.csv", row.names = FALSE)
write.csv(results_wide, "zi_publications_wide.csv", row.names = FALSE)

message("Data saved as:")
message("  - zi_publications_long.csv")
message("  - zi_publications_wide.csv")

# =============================================================================
# PART 7: Print Summary Statistics
# =============================================================================

message("\n=========================================")
message("SUMMARY STATISTICS")
message("=========================================\n")

# Total by decade
decade_totals <- results %>%
  group_by(decade) %>%
  summarise(total = sum(count)) %>%
  arrange(desc(decade))

message("Publications by decade:")
print(as.data.frame(decade_totals))

# Total by topic
topic_totals <- results %>%
  group_by(topic) %>%
  summarise(total = sum(count)) %>%
  arrange(desc(total))

message("\nPublications by topic (all time):")
print(as.data.frame(topic_totals))

# Motivation trend
motivated <- results %>%
  filter(topic == "Motivation") %>%
  arrange(decade)

message("\n'Motivation' publications over time:")
print(as.data.frame(motivated))

message("\n=========================================")
message("Analysis complete!")
message("=========================================")
