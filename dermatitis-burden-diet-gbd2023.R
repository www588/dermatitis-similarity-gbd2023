library(plm)
library(fixest)
library(tidyverse)   # tidyverse collection package, includes dplyr (data processing), ggplot2 (plotting) and other common functions
library(patchwork)   # patchwork package, conveniently combines multiple ggplot graphics into one integrated display
library(openxlsx)


# Read data
# Read CSV file "global_burden_disease_cause-year.csv" as data frame gbd_short
# df1 <- read.csv("Data/2023/1990-2003Disease.csv")
# df2 <- read.csv("Data/2023/2004-2014Disease.csv")
# df3 <- read.csv("Data/2023/2015-2023Disease.csv")

df <- rbind(df1, df2, df3)
head(df, 50)
# rm(df1, df2, df3)

# Data filtering and organization
library(dplyr)

#location == c('Low SDI','High SDI','High-middle SDI','Middle SDI','Low-middle SDI', "Global") 

############################################################################
##########------------ DALYs

asr_daly_data <- read.csv("data/2023/YLDS.csv")
head(asr_daly_data, 5)

plot_data <- asr_daly_data %>%
  filter(
    sex_name == "Both",  # Use only Both sexes data
    location_name %in% c("Global", "High-middle SDI", "Middle SDI", 
                         "Low-middle SDI", "Low SDI")) %>%
  # Create Chinese region labels
  mutate(
    # Ensure correct factor order
    location_name = factor(location_name, levels = c("Global", "High-middle SDI", "Middle SDI", 
                                                     "Low-middle SDI", "Low SDI"))
  ) %>%
  mutate(
    cause_name = factor(cause_name, 
                        levels = c("Dermatitis", "Atopic dermatitis", 
                                   "Contact dermatitis", "Seborrhoeic dermatitis"))
  )

# Facet by region, color by subtype
p_DALYs <- ggplot(plot_data, aes(x = as.numeric(year), y = val, color = location_name)) +
  geom_line(size = 0.6, alpha = 0.8) +
  scale_color_manual(
    values = c(
      "Global" = "#1b9e77",
      "High SDI" = "#d95f02",
      "High-middle SDI" = "#7570b3",
      "Middle SDI" = "#7ac7e2",
      "Low-middle SDI" = "#ABDDA4",
      "Low SDI" = "#E4A6BD"
    )
  ) + 
  facet_wrap(~ cause_name, scales = "free_y") +
  theme_minimal() +
  labs(
    title = "",
    x = "Year",
    y = "Age-Standardized DALY Rate (per 100,000)",
    color = ""
  ) +
  theme(
    plot.title = element_text(hjust = 0.5),
    strip.text = element_text(face = "bold")
  )

ggsave(p_DALYs, file = "Results/p_DALYs.tiff", width = 11, height = 6.5)

##########################################

#  View statistical summary of each dermatitis subtype across years

summary_stats <- plot_data %>%
  group_by(cause_name, location_name) %>%
  summarise(
    Mean_DALY = mean(val, na.rm = TRUE),
    SD_DALY = sd(val, na.rm = TRUE),
    Min_Year = min(year),
    Max_Year = max(year),
    .groups = 'drop'
  )
print(summary_stats, n = 30)


# View key changes from 1990 vs 2023
year_comparison <- plot_data %>%
  filter(year %in% c(1990, 2023)) %>%
  select(cause_name, location_name, year, val) %>%
  pivot_wider(names_from = year, values_from = val, names_prefix = "Year_") %>%
  mutate(Change = Year_2023 - Year_1990,
         Percent_Change = (Year_2023 - Year_1990) / Year_1990 * 100)
print(year_comparison, n = 30)


#View latest burden ranking by SDI region (2023)
latest_ranking <- plot_data %>%
  filter(year == 2023) %>%
  group_by(cause_name) %>%
  arrange(desc(val)) %>%
  select(cause_name, location_name, val)
print(latest_ranking, n = 24)

significance_analysis <- plot_data %>%
  filter(year %in% c(1990, 2023)) %>%
  select(cause_name, location_name, year, val, lower, upper) %>%
  pivot_wider(
    names_from = year,
    values_from = c(val, lower, upper),
    names_sep = "_"
  ) %>%
  mutate(
    # Determine if trend is "statistically significant": if 1990 and 2023 UIs do not overlap, may indicate significant change
    significant_change = (lower_1990 > upper_2023) | (lower_2023 > upper_1990),
    # Calculate UI width as measure of uncertainty
    ui_width_1990 = upper_1990 - lower_1990,
    ui_width_2023 = upper_2023 - lower_2023
  )

print(significance_analysis, n = 30)

##########################################
############ EAPC
# Get age-standardized DALY rates for 1990 and 2023
table_daly_data <- asr_daly_data %>%
  filter(
    year %in% c(1990, 2023)
  ) %>%
  select(cause_name, location_name, sex_name, year, val, lower, upper) %>%
  pivot_wider(
    names_from = year,
    values_from = c(val, lower, upper),
    names_glue = "{.value}_{year}"
  )

# Calculate EAPC (using method we discussed earlier)
# Function: Calculate EAPC for a single time series
# 1. Define EAPC calculation function
calculate_eapc <- function(data) {
  if (nrow(data) < 2) return(data.frame(eapc = NA, lower_ci = NA, upper_ci = NA))
  
  tryCatch({
    # Log-linear model: log(rate) ~ year
    model <- lm(log(val) ~ year, data = data)
    
    # Calculate EAPC = (exp(β) - 1) * 100%
    beta <- coef(model)["year"]
    eapc <- (exp(beta) - 1) * 100
    
    # Calculate 95% confidence interval
    ci <- confint(model)["year", ]
    eapc_ci_lower <- (exp(ci[1]) - 1) * 100
    eapc_ci_upper <- (exp(ci[2]) - 1) * 100
    
    return(data.frame(eapc = eapc, 
                      lower_ci = eapc_ci_lower, 
                      upper_ci = eapc_ci_upper))
  }, error = function(e) {
    return(data.frame(eapc = NA, lower_ci = NA, upper_ci = NA))
  })
}

# Calculate EAPC for each group
eapc_results <- asr_daly_data %>%
  #  filter(sex_name == "Both") %>%  # Ensure using Both sexes data
  group_by(cause_name, location_name, sex_name) %>%
  group_modify(~ calculate_eapc(.x)) %>%
  ungroup()

table_final <- table_daly_data %>%
  left_join(eapc_results, by = c("cause_name", "location_name", "sex_name"))

#Format for paper table
final_table_formatted <- table_final %>%
  mutate(
    # Format 1990 data: value (UI)
    `1990` = sprintf("%.1f (%.1f-%.1f)", val_1990, lower_1990, upper_1990),
    # Format 2023 data: value (UI)  
    `2023` = sprintf("%.1f (%.1f-%.1f)", val_2023, lower_2023, upper_2023),
    # Format EAPC: value (95% CI)
    `EAPC (95% CI)` = sprintf("%.2f (%.2f to %.2f)", eapc, lower_ci, upper_ci)
  ) %>%
  select(cause_name, location_name, sex_name, `1990`, `2023`, `EAPC (95% CI)`)  # Include sex_name

write.xlsx(final_table_formatted, "Results/S1_table.xlsx")

##########################################################################
############ Male-Female ratio

# Calculate Female-to-Male Ratio
gender_ratio_data <- final_table_formatted %>%
  filter(sex_name %in% c("Male", "Female")) %>%
  select(cause_name, location_name, sex_name, `2023`) %>%
  # Extract numerical part (remove UI)
  mutate(val_2023 = as.numeric(str_extract(`2023`, "[0-9]+\\.?[0-9]*"))) %>%
  select(-`2023`) %>%
  pivot_wider(names_from = sex_name, values_from = val_2023) %>%
  mutate(
    female_male_ratio = Female / Male,
    ratio_label = sprintf("%.2f", female_male_ratio)
  ) %>%
  filter(!is.na(female_male_ratio))

# Plot Female-to-Male Ratio
p_S1 <- ggplot(gender_ratio_data, aes(x = location_name, y = female_male_ratio, fill = cause_name)) +
  geom_col(position = "dodge", alpha = 0.8) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey", size = 0.8) +
  geom_text(aes(label = ratio_label), 
            position = position_dodge(width = 0.9), 
            vjust = -0.5, size = 3) +
  scale_fill_brewer(palette = "Set2") +
  labs(
    #    title = "Female-to-Male Ratio of Dermatitis DALY Rates by SDI Region, 2023",
    x = "SDI Region", 
    y = "Female-to-Male Ratio",
    fill = "Dermatitis Subtype"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom"
  )

ggsave(p_S1, file = "Results/p_S1.pdf", width = 11, height = 7)

# ============================================================================
# Spatiotemporal Similarity Analysis
# ============================================================================

df_Dermatitis <- asr_daly_data %>%
  filter(
    sex_name == "Both",
    cause_name == "Dermatitis", 
    metric_name == "Rate",
    location_name %in% c("Low SDI", "High-middle SDI", "Middle SDI", 
                         "Low-middle SDI", "Global")
  ) %>%
  group_by(year, location_name) %>%
  summarise(val = mean(val, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(
    id_cols = year,
    names_from = location_name,
    values_from = val
  ) %>%
  column_to_rownames(var = 'year')

# Recalculate time parameters
Time <- nrow(df_Dermatitis)
N <- ncol(df_Dermatitis)

# Print region order confirmation
locations <- colnames(df_Dermatitis)
print("Region order:")
print(locations)

# Step 1: Calculate standardized similarity matrix (Formula 1)
CM <- rep(list(matrix(0, nrow = N, ncol = N)), Time)

for(i in 1:N){
  for(j in 1:N) {
    for(t in 1:Time)  {
      # Calculate standardized values
      z_i <- (df_Dermatitis[t,i] - mean(df_Dermatitis[,i])) / sd(df_Dermatitis[,i])
      z_j <- (df_Dermatitis[t,j] - mean(df_Dermatitis[,j])) / sd(df_Dermatitis[,j])
      
      # Calculate similarity (Formula 1)
      CM[[t]][i,j] <- 1 - 0.5 * (z_i - z_j)^2
    }
  }
}

# Step 2: Stability transformation - Improved Fisher Z transformation (Formula 2)
TCM <- CM

for(i in 1:N) {
  for(j in 1:N) {
    for(t in 1:Time) {
      if(i != j) {
        # Use original code formula
        numerator <- 1 + (CM[[t]][i,j] / (2*Time - 3))
        denominator <- 1 - CM[[t]][i,j]
        TCM[[t]][i,j] = 0.5 * log(numerator / denominator)
      }
    }
  }
}

# Step 3: Follow original code logic - First calculate TCM average, then perform inverse transformation
# Initialize TCM average matrices
global_TCM <- matrix(0, nrow = Time, ncol = 1)          # Global
high_mid_TCM <- matrix(0, nrow = Time, ncol = 1)        # High-middle SDI  
low_TCM <- matrix(0, nrow = Time, ncol = 1)             # Low SDI
low_mid_TCM <- matrix(0, nrow = Time, ncol = 1)         # Low-middle SDI
mid_TCM <- matrix(0, nrow = Time, ncol = 1)             # Middle SDI

# Calculate average TCM value for each region (first average TCM)
for(t in 1:Time) {
  # Global average TCM with all other regions
  global_TCM[t,] <- mean(c(TCM[[t]][1, -1]), na.rm = TRUE)
  
  # High-middle SDI average TCM with all other regions
  high_mid_TCM[t,] <- mean(c(TCM[[t]][2, -2]), na.rm = TRUE)
  
  # Low SDI average TCM with all other regions
  low_TCM[t,] <- mean(c(TCM[[t]][3, -3]), na.rm = TRUE)
  
  # Low-middle SDI average TCM with all other regions
  low_mid_TCM[t,] <- mean(c(TCM[[t]][4, -4]), na.rm = TRUE)
  
  # Middle SDI average TCM with all other regions
  mid_TCM[t,] <- mean(c(TCM[[t]][5, -5]), na.rm = TRUE)
}

# Step 4: Perform inverse transformation to get final distance (following original code formula)
global_distance <- matrix(0, nrow = Time, ncol = 1)
high_mid_distance <- matrix(0, nrow = Time, ncol = 1)
low_distance <- matrix(0, nrow = Time, ncol = 1)
low_mid_distance <- matrix(0, nrow = Time, ncol = 1)
mid_distance <- matrix(0, nrow = Time, ncol = 1)

for(t in 1:Time){
  global_distance[t,] = 1 - (exp(2*global_TCM[t,])-1)/(exp(2*global_TCM[t,])+1)
  high_mid_distance[t,] = 1 - (exp(2*high_mid_TCM[t,])-1)/(exp(2*high_mid_TCM[t,])+1)
  low_distance[t,] = 1 - (exp(2*low_TCM[t,])-1)/(exp(2*low_TCM[t,])+1)
  low_mid_distance[t,] = 1 - (exp(2*low_mid_TCM[t,])-1)/(exp(2*low_mid_TCM[t,])+1)
  mid_distance[t,] = 1 - (exp(2*mid_TCM[t,])-1)/(exp(2*mid_TCM[t,])+1)
}

# Check final distance value ranges
cat("Global distance:", range(global_distance), "\n")
cat("High-middle SDI distance:", range(high_mid_distance), "\n")
cat("Low SDI distance:", range(low_distance), "\n")
cat("Low-middle SDI distance:", range(low_mid_distance), "\n")
cat("Middle SDI distance:", range(mid_distance), "\n")


# Create data frame - only include existing regions
Dermatitis_combine <- cbind(
  mid_combine,      # Middle SDI
  low_combine,      # Low SDI  
  global_combine,   # Global
  high_mid_combine, # High-middle SDI
  low_mid_combine   # Low-middle SDI
) %>%
  as.data.frame()

colnames(Dermatitis_combine) <- c("Middle SDI", "Low SDI", "Global", "High-middle SDI", "Low-middle SDI")

# Add time column
Dermatitis_combine$Time <- seq(from = 1990, length.out = nrow(Dermatitis_combine))

# Convert to long format
Dermatitis_combine_long <- Dermatitis_combine %>%
  pivot_longer(
    cols = -Time,
    names_to = "Region", 
    values_to = "Value"
  )

# Calculate overall quantiles
quantile_Dermatitis <- quantile(Dermatitis_combine_long$Value, probs = c(1/3, 2/3), na.rm = TRUE)

# Classification
Dermatitis_combine_long <- Dermatitis_combine_long %>%
  mutate(
    Category = case_when(
      Value <= quantile_Dermatitis[1] ~ "Low",
      Value >= quantile_Dermatitis[2] ~ "High", 
      TRUE ~ "Mid"
    )
  )

# Set region order (sorted by SDI level)
region_order <- c("Low SDI", "Low-middle SDI", "Middle SDI", "High-middle SDI", "Global")

Dermatitis_combine_long$Region <- factor(Dermatitis_combine_long$Region, levels = region_order)

# Custom colors
category_colors <- c("High" = "#e3716e", "Mid" = "#F7CCC6", "Low" = "#92C5DE")

# Plot
ggplot(Dermatitis_combine_long, aes(x = factor(Time), y = Region, fill = Category)) +
  geom_tile(color = "white", linewidth = 0.3) +  # Remove geom_text line, don't display values
  scale_fill_manual(values = category_colors, 
                    labels = c(
                      "High" = "High similarity",
                      "Low" = "Low similarity",
                      "Mid" = "Mid similarity"
                    ),
                    name = "") +
  scale_y_discrete("Region", 
                   expand = expansion(mult = c(0, 0))) +  # Compress y-axis expansion
  scale_x_discrete("Time Point",
                   expand = expansion(mult = c(0, 0))) +  # Compress x-axis expansion
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 60, hjust = 1, size = 8),  # Reduce x-axis text size
    axis.text.y = element_text(size = 9, margin = margin(r = 2)),  # Compress y-axis text margin
    panel.grid = element_blank(),
    plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
    plot.margin = margin(5, 5, 5, 5),  # Reduce plot margins
    panel.spacing = unit(0.1, "lines")  # Compress panel spacing
  ) +
  labs(title = "Temporal patterns of regional similarity in dermatitis burden across SDI regions (1990-2021)") +
  coord_fixed(ratio = 0.8)  # Adjust aspect ratio, further compress height

#############################################################
##Spatiotemporal similarity: analyze subtypes separately

calculate_similarity_metrics <- function(cause_name) {
  
  # Filter data
  df_subtype <- asr_daly_data %>%
    filter(
      sex_name == "Both",
      cause_name == !!cause_name, 
      metric_name == "Rate",
      location_name %in% c("Low SDI", "High-middle SDI", "Middle SDI", 
                           "Low-middle SDI", "Global")
    ) %>%
    group_by(year, location_name) %>%
    summarise(val = mean(val, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(
      id_cols = year,
      names_from = location_name,
      values_from = val
    ) %>%
    column_to_rownames(var = 'year')
  
  Time <- nrow(df_subtype)
  N <- ncol(df_subtype)
  locations <- colnames(df_subtype)
  
  # Calculate standardized similarity matrix
  CM <- rep(list(matrix(0, nrow = N, ncol = N)), Time)
  
  for(t in 1:Time) {
    for(i in 1:N){
      for(j in 1:N) {
        z_i <- (df_subtype[t,i] - mean(df_subtype[,i])) / sd(df_subtype[,i])
        z_j <- (df_subtype[t,j] - mean(df_subtype[,j])) / sd(df_subtype[,j])
        CM[[t]][i,j] <- 1 - 0.5 * (z_i - z_j)^2
      }
    }
  }
  
  #Modified Fisher Z transformation
  z_transform <- rep(list(matrix(0, nrow = N, ncol = N)), Time)
  
  for(t in 1:Time) {
    for(i in 1:N) {
      for(j in 1:N) {
        if(i != j) {
          # Apply modified Fisher Z transformation: z = 1/2 ln((1 + CM/(2T-3)) / (1 - CM))
          numerator <- 1 + (CM[[t]][i,j] / (2*Time - 3))
          denominator <- 1 - CM[[t]][i,j]
          z_transform[[t]][i,j] <- 0.5 * log(numerator / denominator)
        }
      }
    }
  }
  
  # Inverse transformation to get smoothed similarity matrix 
  ACM <- rep(list(matrix(0, nrow = N, ncol = N)), Time)
  TCM <- rep(list(matrix(0, nrow = N, ncol = N)), Time)
  
  for(t in 1:Time) {
    for(i in 1:N) {
      for(j in 1:N) {
        if(i != j) {
          # Apply inverse hyperbolic tangent transformation (Formula 3)
          ACM[[t]][i,j] <- tanh(z_transform[[t]][i,j])
        }
      }
    }
    
    # Build final smoothed similarity matrix 
    TCM[[t]] <- ACM[[t]]
  }
  
  # Calculate average similarity of each region with all other regions
  calculate_region_mean_similarity <- function(region_index, TCM_list) {
    similarities <- numeric(Time)
    for(t in 1:Time) {
      # Calculate average similarity of this region with all other regions
      similarities[t] <- mean(TCM_list[[t]][region_index, -region_index], na.rm = TRUE)
    }
    return(similarities)
  }
  
  # Calculate average similarity for each region
  global_similarity <- calculate_region_mean_similarity(1, TCM)  # Global
  high_mid_similarity <- calculate_region_mean_similarity(2, TCM) # High-middle SDI
  low_similarity <- calculate_region_mean_similarity(3, TCM)     # Low SDI
  low_mid_similarity <- calculate_region_mean_similarity(4, TCM) # Low-middle SDI
  mid_similarity <- calculate_region_mean_similarity(5, TCM)     # Middle SDI
  
  # Calculate dissimilarity distance 
  calculate_dissimilarity <- function(similarity_vector) {
    return(1 - tanh(similarity_vector))
  }
  
  global_distance <- calculate_dissimilarity(global_similarity)
  high_mid_distance <- calculate_dissimilarity(high_mid_similarity)
  low_distance <- calculate_dissimilarity(low_similarity)
  low_mid_distance <- calculate_dissimilarity(low_mid_similarity)
  mid_distance <- calculate_dissimilarity(mid_similarity)
  
  # Create data frame
  subtype_combine <- cbind(
    mid_distance, low_distance, global_distance, high_mid_distance, low_mid_distance
  ) %>%
    as.data.frame()
  
  colnames(subtype_combine) <- c("Middle SDI", "Low SDI", "Global", "High-middle SDI", "Low-middle SDI")
  subtype_combine$Time <- as.numeric(rownames(df_subtype))
  subtype_combine$Subtype <- cause_name
  
  return(subtype_combine)
}

# Calculate similarity metrics for all subtypes
all_subtypes_data <- map_dfr(dermatitis_subtypes, calculate_similarity_metrics)

#### Convert to wide format table
all_subtypes_wide <- all_subtypes_data %>%
  # Select needed columns
  select(Time, Subtype, `High-middle SDI`, `Low-middle SDI`, `Low SDI`, `Middle SDI`) %>%
  # Convert to long format for subsequent transformation
  pivot_longer(
    cols = c(`High-middle SDI`, `Low-middle SDI`, `Low SDI`, `Middle SDI`),
    names_to = "Region",
    values_to = "Distance"
  ) %>%
  # Convert to final wide format
  pivot_wider(
    id_cols = Time,
    names_from = c(Region, Subtype),
    values_from = Distance,
    names_sep = "_"
  ) %>%
  # Reorder columns according to target format
  select(
    Time,
    # High-middle SDI columns
    `High-middle SDI_Dermatitis`, `High-middle SDI_Atopic dermatitis`, 
    `High-middle SDI_Contact dermatitis`, `High-middle SDI_Seborrhoeic dermatitis`,
    # Low-middle SDI columns
    `Low-middle SDI_Dermatitis`, `Low-middle SDI_Atopic dermatitis`,
    `Low-middle SDI_Contact dermatitis`, `Low-middle SDI_Seborrhoeic dermatitis`,
    # Low SDI columns
    `Low SDI_Dermatitis`, `Low SDI_Atopic dermatitis`,
    `Low SDI_Contact dermatitis`, `Low SDI_Seborrhoeic dermatitis`,
    # Middle SDI columns
    `Middle SDI_Dermatitis`, `Middle SDI_Atopic dermatitis`,
    `Middle SDI_Contact dermatitis`, `Middle SDI_Seborrhoeic dermatitis`
  )

# Rename columns to more concise format (optional)
colnames(all_subtypes_wide) <- gsub("High-middle SDI_", "High_middle_", colnames(all_subtypes_wide))
colnames(all_subtypes_wide) <- gsub("Low-middle SDI_", "Low_middle_", colnames(all_subtypes_wide))
colnames(all_subtypes_wide) <- gsub("Low SDI_", "Low_", colnames(all_subtypes_wide))
colnames(all_subtypes_wide) <- gsub("Middle SDI_", "Middle_", colnames(all_subtypes_wide))
colnames(all_subtypes_wide) <- gsub("Atopic dermatitis", "AD", colnames(all_subtypes_wide))
colnames(all_subtypes_wide) <- gsub("Contact dermatitis", "CD", colnames(all_subtypes_wide))
colnames(all_subtypes_wide) <- gsub("Seborrhoeic dermatitis", "SD", colnames(all_subtypes_wide))

write.csv(all_subtypes_wide, "Results/all_subtypes_wide.csv")

# Convert to long format for plotting
all_subtypes_long <- all_subtypes_data %>%
  pivot_longer(
    cols = -c(Time, Subtype),
    names_to = "Region", 
    values_to = "Value"
  )

# Calculate overall quantiles (based on all subtype data)
quantile_all <- quantile(all_subtypes_long$Value, probs = c(1/3, 2/3), na.rm = TRUE)

# Classification
all_subtypes_long <- all_subtypes_long %>%
  mutate(
    Category = case_when(
      Value <= quantile_all[1] ~ "Low",
      Value >= quantile_all[2] ~ "High", 
      TRUE ~ "Mid"
    )
  )

# Set region order and subtype order
region_order <- c("Low SDI", "Low-middle SDI", "Middle SDI", "High-middle SDI", "Global")
subtype_order <- c("Dermatitis", "Atopic dermatitis", "Contact dermatitis", "Seborrhoeic dermatitis")

all_subtypes_long$Region <- factor(all_subtypes_long$Region, levels = region_order)
all_subtypes_long$Subtype <- factor(all_subtypes_long$Subtype, levels = subtype_order)

# Custom colors
category_colors <- c("High" = "#e3716e", "Mid" = "#F7CCC6", "Low" = "#92C5DE")

# Plot four subtypes in one graph
p2_sim <- ggplot(all_subtypes_long, aes(x = factor(Time), y = Region, fill = Category)) +
  geom_tile(color = "white", linewidth = 0.2) +
  facet_grid(Subtype ~ ., scales = "fixed") +
  scale_fill_manual(values = category_colors, 
                    labels = c(
                      "High" = "High similarity",
                      "Low" = "Low similarity",
                      "Mid" = "Mid similarity"
                    ),
                    name = "") +
  scale_y_discrete("Region", expand = expansion(mult = c(0, 0))) +
  scale_x_discrete("Time Point", expand = expansion(mult = c(0, 0))) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 60, hjust = 1, size = 8),
    axis.text.y = element_text(size = 8),
    strip.text.y = element_text(angle = 0, size = 8, face = "bold", margin = margin(b = 8, t = 8)),
    panel.grid = element_blank(),
    plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
    plot.margin = margin(5, 11, 8, 8),
    panel.spacing = unit(1, "lines"),
    strip.background = element_rect(fill = "#E8F4F8", color = "#B8D4E3", linewidth = 0.5),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.key.size = unit(0.4, "cm"),
    legend.key.width = unit(0.6, "cm"),
    legend.text = element_text(size = 8),
    legend.spacing.x = unit(1, "cm"),
    legend.margin = margin(t = -2, b = 4),  # Reduce legend top and bottom margins (negative values)
    legend.box.margin = margin(t = -10, b = -10)  # Reduce legend box margins (negative values)
  ) +
  guides(fill = guide_legend(
    nrow = 1,
    title.position = "top",
    label.position = "bottom"
  )) +
  coord_fixed(ratio = 0.8)

ggsave(p2_sim, filename = "Results/p2_sim.pdf", width = 12, height = 6)

# Save results
write.xlsx(all_subtypes_data, "Results/Similarity.xlsx")

# Display statistical summary for each subtype
subtype_summary <- all_subtypes_long %>%
  group_by(Subtype, Region) %>%
  summarise(
    Mean_Distance = mean(Value, na.rm = TRUE),
    Mean_Similarity = 1 - Mean_Distance,
    SD_Similarity = sd(1 - Value, na.rm = TRUE),
    .groups = 'drop'
  )

###########################################################
# Calculate time trends for each subtype
time_trend <- all_subtypes_long %>%
  group_by(Subtype, Time) %>%
  summarise(
    Overall_Similarity = 1 - mean(Value, na.rm = TRUE),
    .groups = 'drop'
  )
write.xlsx(time_trend, "Results/Time_trend.xlsx")

# Plot time trend
p3 <- ggplot(time_trend, aes(x = Time, y = Overall_Similarity, color = Subtype)) +
  geom_line(size = 0.6, alpha = 0.8) +  # Optional original trend line
  geom_point(size = 1.5) +
  # geom_smooth(method = "lm", se = FALSE, linetype = "dashed", size = 0.7) +  # Trend line
  scale_color_manual(values = c(
    "Dermatitis" = "#1b9e77",
    "Atopic dermatitis" = "#d95f02",
    "Contact dermatitis" = "#7570b3",
    "Seborrhoeic dermatitis" = "#7ac7e2"
  ))  + 
  theme_minimal() +
  labs(
    title = "",
    x = "Year",
    y = "Overall Similarity across regions",
    color = ""
  ) +
  theme(
    plot.title = element_text(hjust = 0.5),
    strip.text = element_text(face = "bold"),
    axis.text.x = element_text(angle = 60, hjust = 1, size = 9),
    axis.title.x = element_text(size = 10),
    axis.text.y = element_text(size = 9),
    axis.title.y = element_text(size = 10),
    legend.text = element_text(size = 9),       # Legend text size
    plot.margin = margin(t = 10, r = 10, b = 10, l = 20)  # top, right, bottom, left
  )

ggsave(p3, filename = "Results/p3_trend.pdf", width = 8, height = 5*0.75)

############################################################################3

# Extract needed SDI regions and dermatitis subtype data
eapc_analysis_data <- table_final %>%
  filter(
    location_name %in% c("Low SDI", "Low-middle SDI", "Middle SDI", "High-middle SDI"),
    cause_name %in% c("Dermatitis", "Atopic dermatitis", "Contact dermatitis", "Seborrhoeic dermatitis"),
    sex_name == "Both"
  ) %>%
  mutate(
    SDI_Region = location_name,
    Subtype = cause_name
  ) %>%
  select(SDI_Region, Subtype, val_1990, val_2023, eapc, lower_ci, upper_ci)

# Calculate approximate p-value (based on confidence interval)
eapc_analysis_data <- eapc_analysis_data %>%
  mutate(
    # Calculate approximate p-value based on confidence interval
    p_value_approx = ifelse(!is.na(lower_ci) & !is.na(upper_ci),
                            # If confidence interval doesn't contain 0, consider p < 0.05
                            ifelse(lower_ci > 0 | upper_ci < 0, "< 0.05", "≥ 0.05"),
                            NA),
    # More precise p-value classification
    p_value_category = case_when(
      lower_ci > 0 | upper_ci < 0 ~ "< 0.001",
      abs(eapc) > 0.1 ~ "< 0.01",
      abs(eapc) > 0.05 ~ "< 0.05", 
      TRUE ~ "≥ 0.05"
    ),
    Significance = case_when(
      p_value_category %in% c("< 0.001", "< 0.01", "< 0.05") ~ "significant",
      TRUE ~ "not significant"
    )
  )

s3_table <- eapc_analysis_data %>%
  mutate(
    `1990 Prevalence` = sprintf("%.1f", val_1990),
    `2023 Prevalence` = sprintf("%.1f", val_2023),
    EAPC = sprintf("%.4f", eapc),
    `95% CI` = sprintf("(%.4f to %.4f)", lower_ci, upper_ci),
    `P-value` = p_value_category
  ) %>%
  select(SDI_Region, Subtype, `1990 Prevalence`, `2023 Prevalence`, EAPC, `95% CI`, `P-value`) %>%
  arrange(SDI_Region, Subtype)

# Save table
write.xlsx(s3_table, "Results/S3_Table_EAPC_Detailed.xlsx")

#####################################################
## Figure 3

ggplot(eapc_analysis_data, aes(x = SDI_Region, y = Subtype, fill = eapc)) +
  geom_tile(color = "white", size = 1.2) +
  geom_text(aes(label = sprintf("%.4f\n%s", eapc, 
                                ifelse(p_value_category %in% c("< 0.001", "< 0.01", "< 0.05"), "*", ""))),
            size = 3.2, color = "black", fontface = "bold") +
  scale_fill_gradient2(
    low = "#2166ac",
    mid = "#f7f7f7",
    high = "#b2182b",
    midpoint = 0,
    name = "EAPC",
    limits = c(-0.15, 0.15),
    breaks = c(-0.15, -0.10, -0.05, 0, 0.05, 0.10, 0.15)
  ) +
  scale_x_discrete(limits = c("Low SDI", "Low-middle SDI", "Middle SDI", "High-middle SDI", "High SDI")) +
  scale_y_discrete(limits = c("Dermatitis", "Atopic dermatitis", "Contact dermatitis", "Seborrhoeic dermatitis")) +
  theme_minimal() +
  labs(
    title = "Estimated Annual Percentage Change (EAPC) in dermatitis prevalence across SDI regions",
    x = "SDI Region",
    y = "Dermatitis Subtype",
    caption = "* indicates statistically significant trend (p < 0.05)"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11, face = "bold"),
    axis.text.y = element_text(size = 11, face = "bold"),
    axis.title = element_text(size = 12, face = "bold"),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.caption = element_text(size = 10, face = "italic"),
    panel.grid = element_blank(),
    legend.position = "right"
  )

########################################################
#### age*sex
age_order <- c("<5 years", "5-9 years", "10-14 years", "15-19 years",
               "20-24 years", "25-29 years", "30-34 years", "35-39 years",
               "40-44 years", "45-49 years", "50-69 years", "70+ years")

df_rate <- df %>%
  filter(metric_name == "Rate", year == 2023,
         sex_name %in% c("Male","Female"),
         cause_name %in% c("Atopic dermatitis", "Contact dermatitis", "Seborrhoeic dermatitis")) %>%
  mutate(
    val_ui = paste0(round(val,1), " (", round(lower,1), "-", round(upper,1), ")")
  )

# Generate Male and Female tables separately
male_table <- df_rate %>%
  filter(sex_name == "Male") %>%
  group_by(age_name, cause_name) %>%
  slice(1) %>%  # If duplicates exist, take first row
  ungroup() %>%
  select(age_name, cause_name, val_ui) %>%
  pivot_wider(names_from = cause_name, values_from = val_ui) %>%
  arrange(factor(age_name, levels = age_order))

female_table <- df_rate %>%
  filter(sex_name == "Female") %>%
  group_by(age_name, cause_name) %>%
  slice(1) %>%
  ungroup() %>%
  select(age_name, cause_name, val_ui) %>%
  pivot_wider(names_from = cause_name, values_from = val_ui) %>%
  arrange(factor(age_name, levels = age_order))

#   Merge Male and Female
daly_table <- male_table %>%
  left_join(female_table, by = "age_name", suffix = c("_Male", "_Female"))

write.csv(daly_table, "Results/daly_age.csv")

#################################################
# Exposure analysis
df_expore <- read.csv("data/2023/expore.csv")

dietary_risks <- c(
  "Diet low in milk", 
  "Diet low in fruits", 
  "Diet low in fiber",
  "Diet high in sodium",
  "Diet high in sugar-sweetened beverages",
  "Diet high in processed meat",
  "Vitamin A deficiency",
  "Zinc deficiency"
)

# Clean data
df_expore_clean <- df_expore %>%
  filter(
    sex == "Both",
    age == "Age-standardized", 
    rei %in% dietary_risks,
    metric == "Rate"
  ) %>%
  select(location, year, rei, val) %>%
  # Convert to wide format: each row is a region-year, each column is a risk factor
  pivot_wider(
    names_from = rei,
    values_from = val,
    names_prefix = "exposure_"
  )

# Define color palette suitable for paper style
risk_colors <- c(
  "Low milk intake" = "#1b9e77",
  "Low fruit intake" = "#d95f02",
  "High sodium intake" = "#7570b3",
  "High sugar-sweetened beverages" = "#e7298a",
  "High processed meat" = "#66a61e"
)

####################################################3
# Plot slope heatmap
library(broom)
slope_df <- df_expore %>%
  filter(sex == "Both",
         age == "Age-standardized",
         rei %in% dietary_risks) %>%
  group_by(location, rei) %>%
  do(tidy(lm(val ~ year, data = .))) %>%
  filter(term == "year") %>%   # Extract slope
  ungroup() %>%
  rename(slope = estimate)

write.csv(slope_df, "Results/slope_df.csv")

p_S2 <- ggplot(slope_df, aes(x = rei, y = location, fill = slope)) +
  geom_tile(color = "gray90") +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    name = "Slope\n(1990-2023)"
  ) +
  labs(
    x = "Dietary Risk Category",
    y = "Location"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 11, color = "gray30"),
    axis.text.x = element_text(angle = 40, hjust = 1, size = 9),
    axis.text.y = element_text(size = 9),
    legend.text = element_text(size = 9),
    strip.text = element_text(face = "bold", size = 9),
    legend.position = "right",
    panel.grid = element_blank()
  )

ggsave(p_S2, filename = "Results/p_S2.pdf", width = 7, height = 7*0.75)


###############################################################################
#### Dietary exposures as ecological exposure variables, analyze association with dermatitis burden (YLD/DALY) in panel regression/LOESS models, while controlling for SDI, environmental, and occupational exposures as confounders

# 1. Prepare exposure data - convert to wide format
df_exposure_wide <- df_expore %>%
  filter(age == "Age-standardized", sex == "Both") %>%
  select(location, year, rei, val) %>%
  # Clean risk factor names
  mutate(rei = gsub(" ", "_", rei),
         rei = gsub("-", "_", rei),
         rei = tolower(rei),
         rei = paste0("exp_", rei)) %>%
  pivot_wider(
    names_from = rei,
    values_from = val
  )

# 2. Prepare disease data - separate by disease type
df_disease_wide <- asr_daly_data %>%
  filter(age_name == "Age-standardized", sex_name == "Both") %>%
  select(location_name, year, cause_name, val) %>%
  mutate(cause_name = gsub(" ", "_", cause_name),
         cause_name = tolower(cause_name)) %>%
  pivot_wider(
    names_from = cause_name,
    values_from = val,
    names_prefix = "daly_"
  )

# 3. Merge data
df_analysis <- df_disease_wide %>%
  rename(location = location_name) %>%
  left_join(df_exposure_wide, by = c("location", "year"))

# write.csv(df_analysis, "Results/df_panel.csv")

col_index <- which(names(df_analysis) == "exp_occupational_particulate_matter,_gases,_and_fumes")
names(df_analysis)[col_index] <- "exp_occupational_particulates"

diet_vars <- c("exp_vitamin_a_deficiency",                             
               "exp_zinc_deficiency",                               
               "exp_diet_high_in_sugar_sweetened_beverages",           
               "exp_diet_low_in_fruits" ,                              
               "exp_diet_high_in_processed_meat" ,                     
               "exp_diet_low_in_milk"  ,                               
               "exp_occupational_particulates",
               "exp_diet_low_in_fiber",                                
               "exp_diet_high_in_sodium" )

# df_analysis <- df_analysis %>% mutate(across(all_of(diet_vars), ~scale(.x, center = TRUE, scale = TRUE)))
write.csv(df_analysis, "Results/df_analysis.csv")

#  Calculate correlation matrix between dietary exposures
diet_corr <- df_analysis %>%
  select(all_of(diet_vars)) %>%
  cor(use = "pairwise.complete.obs")


# Long format merge - keep each risk factor-disease combination as a row
df_analysis_long <- asr_daly_data %>%
  filter(age_name == "Age-standardized", sex_name == "Both") %>%
  rename(location = location_name,
         cause = cause_name,
         daly_rate = val) %>%
  select(location, year, cause, daly_rate) %>%
  left_join(
    df_expore %>%
      filter(age == "Age-standardized", sex == "Both") %>%
      rename(exposure_rate = val) %>%
      select(location, year, rei, exposure_rate),
    by = c("location", "year"),
    relationship = "many-to-many"  # Explicitly declare many-to-many relationship
  )

########################################################
## SDI-stratified models for dietary exposures
# Remove Global and clean SDI factor levels
SDI_group <- c("Low-middle SDI","Low SDI","High-middle SDI",
               "Middle SDI")

df_analysis_sdi <- df_analysis %>%
  filter(location != "Global") %>%
  mutate(SDI_group = factor(location, levels = c("Low SDI","Low-middle SDI","Middle SDI","High-middle SDI")),
         year_factor = factor(year)
  )  # Convert year to factor as covariate

# Basic model formula
formula_main <- daly_dermatitis ~ 
  exp_diet_high_in_sugar_sweetened_beverages +
  exp_diet_low_in_fiber +
  exp_diet_high_in_sodium +
  exp_diet_high_in_processed_meat +
  exp_diet_low_in_milk +
  year   # Year as covariate

# SDI stratified fitting
sdi_levels <- levels(df_analysis_sdi$SDI_group)

models_sdi <- lapply(sdi_levels, function(g) {
  feols(
    formula_main,
    data = subset(df_analysis_sdi, SDI_group == g),
    vcov = "HC3"
  )
})

names(models_sdi) <- sdi_levels

#  Extract results and organize into table
results_sdi <- lapply(names(models_sdi), function(g) {
  tidy(models_sdi[[g]]) %>%
    filter(!grepl("^year_factor", term)) %>%  # Remove year dummies
    filter(!term %in% c("year")) %>%   # Remove year
    mutate(SDI_group = g)
}) %>%
  bind_rows() %>%
  select(SDI_group, term, estimate, std.error, statistic, p.value)


library(forcats)

#  Extract coefficients + 95% CI
exposure_vars <- c(
  "exp_diet_high_in_sugar_sweetened_beverages",
  "exp_diet_low_in_fiber",
  "exp_diet_high_in_sodium",
  "exp_diet_high_in_processed_meat",
  "exp_diet_low_in_milk"
)

results_sdi <- lapply(names(models_sdi), function(g) {
  tidy(models_sdi[[g]]) %>%
    filter(term %in% exposure_vars) %>%
    mutate(SDI_group = g)
}) %>%
  bind_rows() %>%
  mutate(
    conf.low = estimate - 1.96 * std.error,
    conf.high = estimate + 1.96 * std.error,
    term_clean = case_match(term,
                            "exp_diet_high_in_sugar_sweetened_beverages" ~ "High sugar beverages",
                            "exp_diet_low_in_fiber" ~ "Low fiber",
                            "exp_diet_high_in_sodium" ~ "High sodium",
                            "exp_diet_high_in_processed_meat" ~ "High processed meat",
                            "exp_diet_low_in_milk" ~ "Low milk"
    ),
    term_clean = fct_rev(factor(term_clean))
  )

write.csv(results_sdi, "Results/results_sdi.csv")


p_SDI <- ggplot(results_sdi,
                aes(x = estimate, y = term_clean,
                    xmin = conf.low, xmax = conf.high,
                    color = SDI_group)) +
  geom_point(position = position_dodge(width = 0.7), size = 3) +
  geom_errorbar(position = position_dodge(width = 0.7), width = 0.18) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.6) +
  labs(
    x = "Ecological association (coefficient with 95% CI)",
    y = "Dietary exposure indicator",
    color = "SDI Level"
  ) +
  theme_minimal(base_size = 13)

ggsave(p_SDI, filename = "Results/p_SDI.pdf", width = 9, height = 7*0.7)

##############################################################
######## Add confounding control

formula_adj <- daly_dermatitis ~ 
  exp_diet_high_in_sugar_sweetened_beverages +
  exp_diet_low_in_fiber +
  exp_diet_high_in_sodium +
  exp_diet_high_in_processed_meat +
  exp_diet_low_in_milk +
  exp_high_temperature +
  exp_particulate_matter_pollution +
  exp_occupational_particulates +
  year

models_sdi_adj <- lapply(sdi_levels, function(g) {
  feols(
    formula_adj,
    data = subset(df_analysis_sdi, SDI_group == g),
    vcov = "HC3"
  )
})

# Define exposure variables
exposure_vars <- c(
  "exp_diet_high_in_sugar_sweetened_beverages",
  "exp_diet_low_in_fiber",
  "exp_diet_high_in_sodium",
  "exp_diet_high_in_processed_meat",
  "exp_diet_low_in_milk"
)

# Name the list (if not already named)
if(is.null(names(models_sdi_adj))) {
  names(models_sdi_adj) <- paste0("SDI_group_", seq_along(models_sdi_adj))
}

results_sdi_adj <- lapply(seq_along(models_sdi_adj), function(i) {
  mod <- models_sdi_adj[[i]]
  coef_names <- rownames(mod$coeftable)  # fixest object coefficient names
  keep_vars <- coef_names[coef_names %in% exposure_vars]
  
  if(length(keep_vars) == 0) return(NULL)
  
  coefs <- coef(mod)[keep_vars]
  ses   <- sqrt(diag(vcov(mod)))[keep_vars]
  
  data.frame(
    term      = keep_vars,
    estimate  = as.numeric(coefs),
    std.error = as.numeric(ses),
    SDI_group = names(models_sdi_adj)[i],
    stringsAsFactors = FALSE
  )
}) %>% 
  bind_rows() %>%
  mutate(
    conf.low  = estimate - 1.96 * std.error,
    conf.high = estimate + 1.96 * std.error,
    term_clean = case_match(term,
                            "exp_diet_high_in_sugar_sweetened_beverages" ~ "High sugar beverages",
                            "exp_diet_low_in_fiber" ~ "Low fiber",
                            "exp_diet_high_in_sodium" ~ "High sodium",
                            "exp_diet_high_in_processed_meat" ~ "High processed meat",
                            "exp_diet_low_in_milk" ~ "Low milk"
    ),
    term_clean = fct_rev(factor(term_clean))
  )

results_sdi_adj <-results_sdi_adj %>%
  mutate(SDI_group = case_when(
    SDI_group == "SDI_group_1" ~ "Low SDI",
    SDI_group == "SDI_group_2" ~ "Low-middle SDI",
    SDI_group == "SDI_group_3" ~ "Middle SDI",
    SDI_group == "SDI_group_4" ~ "High-middle SDI"
  ))

write.csv(results_sdi_adj, "Results/results_sdi_adj.csv")

p_SDI_adj <- ggplot(results_sdi_adj,
                    aes(x = estimate, y = term_clean,
                        xmin = conf.low, xmax = conf.high,
                        color = SDI_group)) +
  geom_point(position = position_dodge(width = 0.7), size = 3) +
  geom_errorbar(position = position_dodge(width = 0.7), width = 0.18) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.6) +
  labs(
    x = "Ecological association (coefficient with 95% CI)",
    y = "Dietary exposure indicator",
    color = "SDI Level"
  ) +
  theme_minimal(base_size = 13)

ggsave(p_SDI_adj, filename = "Results/p_SDI_adj.pdf", width = 9, height = 7*0.7)

#################################################################
###### SDI effect

library(splines)
write.csv(df_analysis_sdi, "Results/df_analysis_sdi.csv")

# 1️⃣ SDI and SDI² continuous variable sensitivity analysis
df_analysis_sdi <- df_analysis_sdi %>%
  mutate(
    SDI_cont = case_when(
      SDI_group == "Low SDI" ~ 0.2,
      SDI_group == "Low-middle SDI" ~ 0.4,
      SDI_group == "Middle SDI" ~ 0.6,
      SDI_group == "High-middle SDI" ~ 0.8,
      TRUE ~ NA_real_
    ),
    SDI_cont2 = SDI_cont^2
  )

formula_sdi_cont <- daly_dermatitis ~ 
  exp_diet_high_in_sugar_sweetened_beverages +
  exp_diet_low_in_fiber +
  exp_diet_high_in_sodium +
  exp_diet_high_in_processed_meat +
  exp_diet_low_in_milk +
  SDI_cont + SDI_cont2 +
  exp_high_temperature +
  exp_particulate_matter_pollution +
  exp_occupational_particulates +
  year

model_sdi_cont <- feols(
  formula_sdi_cont,
  data = df_analysis_sdi,
  vcov = "HC3"
)

model_sdi_res <- tidy(model_sdi_cont) %>%
  filter(grepl("exp_diet", term)) %>%
  mutate(conf.low = estimate - 1.96 * std.error,
         conf.high = estimate + 1.96 * std.error)

# Leave-one-region-out
regions <- unique(df_analysis_sdi$location)
loo_results <- lapply(regions, function(r) {
  df_tmp <- df_analysis_sdi %>% filter(location != r)
  mod <- feols(
    daly_dermatitis ~ 
      exp_diet_high_in_sugar_sweetened_beverages +
      exp_diet_low_in_fiber +
      exp_diet_high_in_sodium +
      exp_diet_high_in_processed_meat +
      exp_diet_low_in_milk +
      exp_high_temperature +
      exp_particulate_matter_pollution +
      exp_occupational_particulates +
      year,
    data = df_tmp,
    vcov = "HC3"
  )
  
  tidy(mod) %>%
    filter(grepl("exp_diet", term)) %>%
    mutate(leave_out = r)
}) %>%
  bind_rows()

# Spline fitting
library(splines)

formula_spline <- daly_dermatitis ~ 
  ns(exp_diet_high_in_sugar_sweetened_beverages, df=3) +
  ns(exp_diet_low_in_fiber, df=3) +
  ns(exp_diet_high_in_sodium, df=3) +
  ns(exp_diet_high_in_processed_meat, df=3) +
  ns(exp_diet_low_in_milk, df=3) +
  exp_high_temperature +
  exp_particulate_matter_pollution +
  exp_occupational_particulates +
  year

model_spline <- feols(formula_spline, data = df_analysis_sdi, vcov = "HC3")

model_spline_res <- tidy(model_spline) %>%
  filter(grepl("exp_diet", term)) %>%
  mutate(conf.low = estimate - 1.96 * std.error,
         conf.high = estimate + 1.96 * std.error)

# 6️⃣ Summarize all sensitivity analysis results into one table
results_sensitivity <- bind_rows(
  model_sdi_res %>% mutate(model = "SDI_cont+SDI2"),
  model_spline_res %>% mutate(model = "Spline"),
  loo_results %>% mutate(model = "Leave_one_region_out")
) %>%
  mutate(conf.low = estimate - 1.96 * std.error,
         conf.high = estimate + 1.96 * std.error)


#### Summary table
# Create results summary table for paper
final_results_table <- results_sensitivity %>%
  # 1️⃣ Modify column names
  rename(
    Exposure = term,
    Coefficient = estimate,
    SE = std.error,
    t_value = statistic,
    P = p.value,
    CI_low = conf.low,
    CI_high = conf.high,
    Model = model,
    Leave_out_region = leave_out
  ) %>%
  # 2️⃣ Process spline terms, replace ns(...)1/2/3 with original variable names
  mutate(Exposure = str_replace_all(
    Exposure,
    "ns\\((exp_[^,]+), df = 3\\)\\d", "\\1"
  )) %>%
  # 3️⃣ If needed, format confidence intervals + significance markers
  mutate(
    significance = case_when(
      P < 0.001 ~ "***",
      P < 0.01 ~ "**",
      P < 0.05 ~ "*",
      TRUE ~ ""
    ),
    Estimate_CI = sprintf("%.3f (%.3f to %.3f)%s",
                          Coefficient, CI_low, CI_high, significance)
  ) %>%
  select(Exposure, Model, Estimate_CI, Leave_out_region)

write.csv(final_results_table, "Results/final_results_table.csv", row.names = FALSE)

#### Visualization plotting

# Prepare data for visualization
plot_data <- results_sensitivity %>%
  filter(!grepl("^ns\\(", term)) %>%  # Remove spline terms, only look at main effects
  mutate(
    significance = ifelse(p.value < 0.05, "p < 0.05", "p ≥ 0.05"),
    model_type = case_when(
      model == "SDI_cont+SDI2" ~ "Basic model",
      model == "Spline" ~ "Nonlinear test", 
      model == "Leave_one_region_out" ~ "Robustness test"
    )
  )

# Trend plot for main risk factors
key_factors <- c("exp_diet_low_in_fiber", "exp_diet_high_in_processed_meat")

key_plot_data <- plot_data %>%
  filter(term %in% key_factors) %>%
  mutate(
    leave_out = ifelse(is.na(leave_out), "Full", leave_out),
    term_clean = case_when(
      term == "exp_diet_low_in_fiber" ~ "Low fiber",
      term == "exp_diet_high_in_processed_meat" ~ "High processed meat"
    )
  )