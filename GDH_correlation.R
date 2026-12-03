library(dplyr)
library(purrr)  
library(readr)
library(tidyr)
library(phyloseq)
library(readxl)
library(ggplot2)
library(openxlsx)
library(stringr)
library(tibble)
library(writexl)
library(ggtext)

setwd("/Users/kristinasorokolet/Library/CloudStorage/Box-Box/Wright Lab Operations/Student Folders/Kris/KS_2/Revision_stats/GDH_correlations/")

#upload all files ----------

DAI_males <- read_xlsx("DAI_males.xlsx")
DAI_females <- read_xlsx("DAI_females.xlsx")

metadata_males <- read_xlsx("metadata_males.xlsx")
metadata_females <- read_xlsx("metadata_females.xlsx")

c_perf_males <- read_xlsx("c_perfr_males.xlsx")
c_perf_females <- read_xlsx("c_perfr_females.xlsx")

GDH_males_abundance <- read_xlsx("GDH_males_abundance.xlsx")
GDH_females_abundance <- read_xlsx("GDH_females_abundance.xlsx")

imputed_data_males <- read_xlsx("imputed_data_males.xlsx")
imputed_data_females <- read_xlsx("imputed_data_females.xlsx")

c_perf_abund_males <- read_xlsx("c_perf_abundance_males.xlsx")
c_perf_abund_females <- read_xlsx("c_perf_abundance_females.xlsx")

# MALES PROCESSING --------

#cleanup data ----------

#format DAI tables -------

DAI_males_transposed <- t(DAI_males)

# Set the first row as column names
colnames(DAI_males_transposed) <- as.character(DAI_males_transposed[1, ])

# Remove the first row (since it is now the header)
DAI_males_transposed <- DAI_males_transposed[-1, ]

class(DAI_males_transposed)
DAI_males_transposed <- as.data.frame(DAI_males_transposed)

DAI_males_transposed <- DAI_males_transposed %>%
  rownames_to_column(var = "SampleID")

DAI_males_d7 <- DAI_males_transposed %>%
  select(
    SampleID,
    "7"
  )

#extract mean log2 GDH from imputed data --------

# Keep Protein, sample ID columns, and Function
imputed_males_filtered <- imputed_data_males %>%
  select(
    Protein,
    matches("^\\d+$"),
    Function
  )

# Filter by keyword in the Function column
keyword <- "glutamate dehydrogenase"  

imputed_males_GDH <- imputed_males_filtered %>%
  filter(
    str_detect(Function, regex(keyword, ignore_case = TRUE))
  )

mean_log2_GDH_males <- imputed_males_GDH %>%
  select(-Protein, -Function) %>%
  summarise(
    across(everything(), ~ mean(.x, na.rm = TRUE))
  )

mean_log2_GDH_males <- mean_log2_GDH_males %>%
  pivot_longer(
    cols = everything(),
    names_to = "SampleID",
    values_to = "Mean_log2_intensity"
  )

write.xlsx(
  mean_log2_GDH_males,
  "mean_log2_GDH_males.xlsx",
  rowNames = FALSE
)

# combine all data into one table -------

# Rename measurement columns so they are easy to identify
DAI_data <- DAI_males_d7 %>%
  rename(DAI = "7")

c_perf_data <- c_perf_males %>%
  rename(c_perfr_reads = Reads)

mean_log2_GDH <- mean_log2_GDH_males %>%
  rename(GDH_mean_log2 = Mean_log2_intensity)

GDH_abund <- GDH_males_abundance %>%
  rename(GDH_abund = Abundance)

c_perf_abund <- c_perf_abund_males %>%
  rename(c_perf_abund = Abundance)

#convert SampleID to character
DAI_data <- DAI_data %>%
  mutate(SampleID = as.character(SampleID))

c_perf_data <- c_perf_data %>%
  mutate(SampleID = as.character(SampleID))

mean_log2_GDH <- mean_log2_GDH %>%
  mutate(SampleID = as.character(SampleID))

GDH_abund <- GDH_abund %>%
  mutate(SampleID = as.character(SampleID))

c_perf_abund <- c_perf_abund %>%
  mutate(SampleID = as.character(SampleID))

# Combine all datasets using SampleID
combined_males_data <- DAI_data %>%
  inner_join(c_perf_data, by = "SampleID") %>%
  inner_join(mean_log2_GDH, by = "SampleID") %>%
  inner_join(GDH_abund, by = "SampleID") %>%
  inner_join(c_perf_abund, by = "SampleID")

#running spearman correlation analysis ---------------

# Variables to correlate with DAI
variables_to_test <- c(
  "c_perfr_reads",
  "GDH_mean_log2",
  "GDH_abund",
  "c_perf_abund"
)

# Run a separate Spearman test for each variable
spearman_results <- map_dfr(
  variables_to_test,
  function(variable) {
    
    # Keep samples with complete measurements
    test_data <- combined_males_data %>%
      select(DAI, all_of(variable)) %>%
      filter(complete.cases(.))
    
    # Stop if there are too few samples or no variation
    if (
      nrow(test_data) < 3 ||
      sd(test_data$DAI) == 0 ||
      sd(test_data[[variable]]) == 0
    ) {
      return(tibble(
        Variable = variable,
        N = nrow(test_data),
        Spearman_rho = NA_real_,
        P_value = NA_real_
      ))
    }
    
    # Perform Spearman correlation
    test <- cor.test(
      test_data$DAI,
      test_data[[variable]],
      method = "spearman",
      exact = FALSE
    )
    
    # Store the results
    tibble(
      Variable = variable,
      N = nrow(test_data),
      Spearman_rho = unname(test$estimate),
      P_value = test$p.value
    )
  }
)


# Display results
print(spearman_results)

write_xlsx(
  spearman_results,
  "spearman_DAI_males_results.xlsx"
)

# plot correlation results



# plot correlation results

# 1. Convert measurements into long format
plot_data <- combined_males_data %>%
  select(
    SampleID,
    DAI,
    c_perfr_reads,
    GDH_mean_log2,
    GDH_abund,
    c_perf_abund
  ) %>%
  pivot_longer(
    cols = c(c_perfr_reads, GDH_mean_log2, GDH_abund, c_perf_abund),
    names_to = "Variable",
    values_to = "Measurement"
  ) %>%
  drop_na(DAI, Measurement) %>%
  mutate(
    Variable = recode(
      Variable,
      c_perfr_reads = "C. perfringens reads in males",
      GDH_mean_log2 = "Mean log2 GDH intensity in males",
      GDH_abund = "GDH abundance in males",
      c_perf_abund = "C. perfringens abundance in males"
    )
  )

# 2. Prepare Spearman correlation statistics
cor_labels <- spearman_results %>%
  mutate(
    Variable = recode(
      Variable,
      c_perfr_reads = "C. perfringens reads in males",
      GDH_mean_log2 = "Mean log2 GDH intensity in males",
      GDH_abund = "GDH abundance in males",
      c_perf_abund = "C. perfringens abundance in males"
    ),
    label = paste0(
      "Spearman rho = ",
      round(Spearman_rho, 2),
      "\np-value = ",
      format.pval(P_value, digits = 2, eps = 0.001),
      "\nN = ",
      N
    )
  )

# 3. Define a function to create one independent plot
make_DAI_plot <- function(variable_name, line_method, line_label) {
  
  # Select data for one measurement only
  single_data <- plot_data %>%
    filter(Variable == variable_name)
  
  # Select the matching correlation statistics
  single_label <- cor_labels %>%
    filter(Variable == variable_name)
  
  # Replace C. perfringens with italicized HTML for display
  display_name <- gsub(
    "C\\. perfringens",
    "<i>C. perfringens</i>",
    variable_name
  )
  
  # Create plot
  p <- ggplot(
    single_data,
    aes(x = DAI, y = Measurement)
  ) +
    geom_point(
      size = 3,
      alpha = 0.85,
      color = "black"
    ) +
    geom_smooth(
      method = line_method,
      formula = y ~ x,
      se = FALSE,
      color = "#40BFC1",
      linewidth = 0.9
    ) +
    geom_text(
      data = single_label,
      aes(
        x = -Inf,
        y = Inf,
        label = label
      ),
      inherit.aes = FALSE,
      hjust = -0.05,
      vjust = 1.2,
      size = 3.5
    ) +
    theme_classic(base_size = 12) +
    theme(
      axis.title = element_text(face = "bold"),
      axis.title.y = ggtext::element_markdown(),
      plot.title = ggtext::element_markdown(face = "bold")
    ) +
    labs(
      x = "Disease activity index (DAI)",
      y = display_name,
      title = paste(display_name, "-", line_label)
    )
  
  return(p)
}

# 4. Create the four linear regression plots
p_cperf_linear <- make_DAI_plot(
  "C. perfringens reads in males", "lm", "Linear regression"
)

p_gdh_mean_linear <- make_DAI_plot(
  "Mean log2 GDH intensity in males", "lm", "Linear regression"
)

p_gdh_abund_linear <- make_DAI_plot(
  "GDH abundance in males", "lm", "Linear regression"
)

p_cperf_abund_linear <- make_DAI_plot(
  "C. perfringens abundance in males", "lm", "Linear regression"
)

# 5. Create the four LOESS plots
p_cperf_loess <- make_DAI_plot(
  "C. perfringens reads in males", "loess", "LOESS smoothing"
)

p_gdh_mean_loess <- make_DAI_plot(
  "Mean log2 GDH intensity in males", "loess", "LOESS smoothing"
)

p_gdh_abund_loess <- make_DAI_plot(
  "GDH abundance in males", "loess", "LOESS smoothing"
)

p_cperf_abund_loess <- make_DAI_plot(
  "C. perfringens abundance in males", "loess", "LOESS smoothing"
)

# 6. Display all eight plots individually
print(p_cperf_linear)
print(p_gdh_mean_linear)
print(p_gdh_abund_linear)
print(p_cperf_abund_linear)

print(p_cperf_loess)
print(p_gdh_mean_loess)
print(p_gdh_abund_loess)
print(p_cperf_abund_loess)

# 7. Save each plot as a separate PNG file
ggsave(
  "DAI_males_C_perfringens_linear.png",
  p_cperf_linear, width = 6, height = 5, dpi = 300
)

ggsave(
  "DAI_males_GDH_mean_log2_linear.png",
  p_gdh_mean_linear, width = 6, height = 5, dpi = 300
)

ggsave(
  "DAI_males_GDH_abundance_linear.png",
  p_gdh_abund_linear, width = 6, height = 5, dpi = 300
)

ggsave(
  "DAI_males_C_perfringens_abundance_linear.png",
  p_cperf_abund_linear, width = 6, height = 5, dpi = 300
)

ggsave(
  "DAI_males_C_perfringens_loess.png",
  p_cperf_loess, width = 6, height = 5, dpi = 300
)

ggsave(
  "DAI_males_GDH_mean_log2_loess.png",
  p_gdh_mean_loess, width = 6, height = 5, dpi = 300
)

ggsave(
  "DAI_males_GDH_abundance_loess.png",
  p_gdh_abund_loess, width = 6, height = 5, dpi = 300
)

ggsave(
  "DAI_males_C_perfringens_abundance_loess.png",
  p_cperf_abund_loess, width = 6, height = 5, dpi = 300
)


# FEMALES PROCESSING ------------
#cleanup data ----------

#format DAI tables -------

DAI_females_transposed <- t(DAI_females)

# Set the first row as column names
colnames(DAI_females_transposed) <- as.character(DAI_females_transposed[1, ])

# Remove the first row (since it is now the header)
DAI_females_transposed <- DAI_females_transposed[-1, ]

class(DAI_females_transposed)
DAI_females_transposed <- as.data.frame(DAI_females_transposed)

DAI_females_transposed <- DAI_females_transposed %>%
  rownames_to_column(var = "SampleID")

DAI_females_d7 <- DAI_females_transposed %>%
  select(
    SampleID,
    "7"
  )

#extract mean log2 GDH from imputed data --------

# Keep Protein, sample ID columns, and Function
imputed_females_filtered <- imputed_data_females %>%
  select(
    Protein,
    matches("^\\d+$"),
    Function
  )

# Filter by keyword in the Function column
keyword <- "glutamate dehydrogenase"  

imputed_females_GDH <- imputed_females_filtered %>%
  filter(
    str_detect(Function, regex(keyword, ignore_case = TRUE))
  )

mean_log2_GDH_females <- imputed_females_GDH %>%
  select(-Protein, -Function) %>%
  summarise(
    across(everything(), ~ mean(.x, na.rm = TRUE))
  )

mean_log2_GDH_females <- mean_log2_GDH_females %>%
  pivot_longer(
    cols = everything(),
    names_to = "SampleID",
    values_to = "Mean_log2_intensity"
  )

write.xlsx(
  mean_log2_GDH_females,
  "mean_log2_GDH_females.xlsx",
  rowNames = FALSE
)

# combine all data into one table -------

# Rename measurement columns so they are easy to identify
DAI_data <- DAI_females_d7 %>%
  rename(DAI = "7")

c_perf_data <- c_perf_females %>%
  rename(c_perfr_reads = Reads)

mean_log2_GDH <- mean_log2_GDH_females %>%
  rename(GDH_mean_log2 = Mean_log2_intensity)

GDH_abund <- GDH_females_abundance %>%
  rename(GDH_abund = Abundance)

c_perf_abund <- c_perf_abund_females %>%
  rename(c_perf_abund = Abundance)

#convert SampleID to character
DAI_data <- DAI_data %>%
  mutate(SampleID = as.character(SampleID))

c_perf_data <- c_perf_data %>%
  mutate(SampleID = as.character(SampleID))

mean_log2_GDH <- mean_log2_GDH %>%
  mutate(SampleID = as.character(SampleID))

GDH_abund <- GDH_abund %>%
  mutate(SampleID = as.character(SampleID))

c_perf_abund <- c_perf_abund %>%
  mutate(SampleID = as.character(SampleID))

# Combine all datasets using SampleID
combined_females_data <- DAI_data %>%
  inner_join(c_perf_data, by = "SampleID") %>%
  inner_join(mean_log2_GDH, by = "SampleID") %>%
  inner_join(GDH_abund, by = "SampleID") %>%
  inner_join(c_perf_abund, by = "SampleID")

#running spearman correlation analysis ---------------

# Variables to correlate with DAI
variables_to_test <- c(
  "c_perfr_reads",
  "GDH_mean_log2",
  "GDH_abund",
  "c_perf_abund"
)

# Run a separate Spearman test for each variable
spearman_results <- map_dfr(
  variables_to_test,
  function(variable) {
    
    # Keep samples with complete measurements
    test_data <- combined_females_data %>%
      select(DAI, all_of(variable)) %>%
      filter(complete.cases(.))
    
    # Stop if there are too few samples or no variation
    if (
      nrow(test_data) < 3 ||
      sd(test_data$DAI) == 0 ||
      sd(test_data[[variable]]) == 0
    ) {
      return(tibble(
        Variable = variable,
        N = nrow(test_data),
        Spearman_rho = NA_real_,
        P_value = NA_real_
      ))
    }
    
    # Perform Spearman correlation
    test <- cor.test(
      test_data$DAI,
      test_data[[variable]],
      method = "spearman",
      exact = FALSE
    )
    
    # Store the results
    tibble(
      Variable = variable,
      N = nrow(test_data),
      Spearman_rho = unname(test$estimate),
      P_value = test$p.value
    )
  }
)


# Display results
print(spearman_results)

write_xlsx(
  spearman_results,
  "spearman_DAI_females_results.xlsx"
)

# plot correlation results ------------



# plot correlation results

# 1. Convert measurements into long format
plot_data <- combined_females_data %>%
  select(
    SampleID,
    DAI,
    c_perfr_reads,
    GDH_mean_log2,
    GDH_abund,
    c_perf_abund
  ) %>%
  pivot_longer(
    cols = c(c_perfr_reads, GDH_mean_log2, GDH_abund, c_perf_abund),
    names_to = "Variable",
    values_to = "Measurement"
  ) %>%
  drop_na(DAI, Measurement) %>%
  mutate(
    Variable = recode(
      Variable,
      c_perfr_reads = "C. perfringens reads in females",
      GDH_mean_log2 = "Mean log2 GDH intensity in females",
      GDH_abund = "GDH abundance in females",
      c_perf_abund = "C. perfringens abundance in females"
    )
  )

# 2. Prepare Spearman correlation statistics
cor_labels <- spearman_results %>%
  mutate(
    Variable = recode(
      Variable,
      c_perfr_reads = "C. perfringens reads in females",
      GDH_mean_log2 = "Mean log2 GDH intensity in females",
      GDH_abund = "GDH abundance in females",
      c_perf_abund = "C. perfringens abundance in females"
    ),
    label = paste0(
      "Spearman rho = ",
      round(Spearman_rho, 2),
      "\np-value = ",
      format.pval(P_value, digits = 2, eps = 0.001),
      "\nN = ",
      N
    )
  )

# 3. Define a function to create one independent plot
make_DAI_plot <- function(variable_name, line_method, line_label) {
  
  # Select data for one measurement only
  single_data <- plot_data %>%
    filter(Variable == variable_name)
  
  # Select the matching correlation statistics
  single_label <- cor_labels %>%
    filter(Variable == variable_name)
  
  # Replace C. perfringens with italicized HTML for display
  display_name <- gsub(
    "C\\. perfringens",
    "<i>C. perfringens</i>",
    variable_name
  )
  
  # Create plot
  p <- ggplot(
    single_data,
    aes(x = DAI, y = Measurement)
  ) +
    geom_point(
      size = 3,
      alpha = 0.85,
      color = "black"
    ) +
    geom_smooth(
      method = line_method,
      formula = y ~ x,
      se = FALSE,
      color = "#E78AC3",
      linewidth = 0.9
    ) +
    geom_text(
      data = single_label,
      aes(
        x = -Inf,
        y = Inf,
        label = label
      ),
      inherit.aes = FALSE,
      hjust = -0.05,
      vjust = 1.2,
      size = 3.5
    ) +
    theme_classic(base_size = 12) +
    theme(
      axis.title = element_text(face = "bold"),
      axis.title.y = ggtext::element_markdown(),
      plot.title = ggtext::element_markdown(face = "bold")
    ) +
    labs(
      x = "Disease activity index (DAI)",
      y = display_name,
      title = paste(display_name, "-", line_label)
    )
  
  return(p)
}

# 4. Create the four linear regression plots
p_cperf_linear <- make_DAI_plot(
  "C. perfringens reads in females", "lm", "Linear regression"
)

p_gdh_mean_linear <- make_DAI_plot(
  "Mean log2 GDH intensity in females", "lm", "Linear regression"
)

p_gdh_abund_linear <- make_DAI_plot(
  "GDH abundance in females", "lm", "Linear regression"
)

p_cperf_abund_linear <- make_DAI_plot(
  "C. perfringens abundance in females", "lm", "Linear regression"
)

# 5. Create the four LOESS plots
p_cperf_loess <- make_DAI_plot(
  "C. perfringens reads in females", "loess", "LOESS smoothing"
)

p_gdh_mean_loess <- make_DAI_plot(
  "Mean log2 GDH intensity in females", "loess", "LOESS smoothing"
)

p_gdh_abund_loess <- make_DAI_plot(
  "GDH abundance in females", "loess", "LOESS smoothing"
)

p_cperf_abund_loess <- make_DAI_plot(
  "C. perfringens abundance in females", "loess", "LOESS smoothing"
)

# 6. Display all eight plots individually
print(p_cperf_linear)
print(p_gdh_mean_linear)
print(p_gdh_abund_linear)
print(p_cperf_abund_linear)

print(p_cperf_loess)
print(p_gdh_mean_loess)
print(p_gdh_abund_loess)
print(p_cperf_abund_loess)

# 7. Save each plot as a separate PNG file
ggsave(
  "DAI_females_C_perfringens_linear.png",
  p_cperf_linear, width = 6, height = 5, dpi = 300
)

ggsave(
  "DAI_females_GDH_mean_log2_linear.png",
  p_gdh_mean_linear, width = 6, height = 5, dpi = 300
)

ggsave(
  "DAI_females_GDH_abundance_linear.png",
  p_gdh_abund_linear, width = 6, height = 5, dpi = 300
)

ggsave(
  "DAI_females_C_perfringens_abundance_linear.png",
  p_cperf_abund_linear, width = 6, height = 5, dpi = 300
)

ggsave(
  "DAI_females_C_perfringens_loess.png",
  p_cperf_loess, width = 6, height = 5, dpi = 300
)

ggsave(
  "DAI_females_GDH_mean_log2_loess.png",
  p_gdh_mean_loess, width = 6, height = 5, dpi = 300
)

ggsave(
  "DAI_females_GDH_abundance_loess.png",
  p_gdh_abund_loess, width = 6, height = 5, dpi = 300
)

ggsave(
  "DAI_females_C_perfringens_abundance_loess.png",
  p_cperf_abund_loess, width = 6, height = 5, dpi = 300
)
