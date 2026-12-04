## BLOOD CFU --------

library(dplyr)
library(purrr)  
library(readr)
library(tidyr)
library(phyloseq)
library(readxl)
library(ggplot2)
library(writexl)
library(stringr)
library(KEGGREST)
library(tibble)
library(tidyverse)
library(rstatix)
library(ggbreak)
library(broom)
library(openxlsx)
library(car)
library(dplyr)
library(tibble)

setwd(
  "/Users/kristinasorokolet/Library/CloudStorage/Box-Box/Wright Lab Operations/Student Folders/Kris/KS_2/Review/blood_plates/"
)

males <- read.xlsx("blood_CFU_males.xlsx")
females <- read.xlsx("blood_CFU_females.xlsx")

males <- males %>%
  mutate(
    colony_count = as.numeric(colony_count),
    per_mL_blood = colony_count / 0.07
  )

females <- females %>%
  mutate(
    colony_count = as.numeric(colony_count),
    per_mL_blood = colony_count / 0.07
  )

# Male summary
males_summary <- males %>%
  group_by(group) %>%
  summarise(
    mean_CFU = mean(colony_count, na.rm = TRUE),
    SEM = sd(colony_count, na.rm = TRUE) /
      sqrt(sum(!is.na(colony_count))),
    .groups = "drop"
  )

# Female summary
females_summary <- females %>%
  group_by(group) %>%
  summarise(
    mean_CFU = mean(colony_count, na.rm = TRUE),
    SEM = sd(colony_count, na.rm = TRUE) /
      sqrt(sum(!is.na(colony_count))),
    .groups = "drop"
  )


# Define group colors
group_colors <- c(
  Control = "#0072B2",
  HFiD = "#E69F00",
  DSS = "#CC79A7",
  "DSS+HFiD" = "#009E73"
)

# Set group order
group_order <- c("Control", "HFiD", "DSS", "DSS+HFiD")

# Apply group order to datasets
males$group <- factor(males$group, levels = group_order)
females$group <- factor(females$group, levels = group_order)

males_summary$group <- factor(males_summary$group, levels = group_order)
females_summary$group <- factor(females_summary$group, levels = group_order)

# Male range
males_summary %>%
  mutate(
    lower = mean_CFU - SEM,
    upper = mean_CFU + SEM
  ) %>%
  select(group, mean_CFU, SEM, lower, upper)

# Female range
females_summary %>%
  mutate(
    lower = mean_CFU - SEM,
    upper = mean_CFU + SEM
  ) %>%
  select(group, mean_CFU, SEM, lower, upper)

# plot -------

make_expression_plot <- function(data, summary_data, plot_title,
                                 y_max) {
  
  ggplot() +
    
    geom_col(
      data = summary_data,
      aes(x = group, y = mean_CFU, fill = group),
      width = 0.65,
      color = "black"
    ) +
    
    geom_errorbar(
      data = summary_data,
      aes(
        x = group,
        ymin = pmax(mean_CFU - SEM, 0),
        ymax = mean_CFU + SEM
      ),
      width = 0.2,
      linewidth = 0.6
    ) +
    
    scale_fill_manual(values = group_colors, drop = FALSE) +
    
    scale_y_continuous(
      limits = c(0, y_max),
      expand = expansion(mult = c(0, 0.02))
    ) +
    
    labs(
      title = plot_title,
      x = NULL,
      y = "CFU/mL blood"
    ) +
    
    theme_classic(base_size = 14) +
    
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text = element_text(color = "black"),
      axis.title.y = element_text(face = "bold")
    )
}


male_plot <- make_expression_plot(
  males,
  males_summary,
  "Male blood bacterial burden",
  y_max = 400
) +
  scale_y_break(c(1, 100), scales = 0.8) + 
  scale_y_continuous(
    breaks = c(0, 1, 100, 200, 300, 400)
  )

male_plot

female_plot <- make_expression_plot(
  females,
  females_summary,
  "Female blood bacterial burden",
  y_max = 200
) +
  scale_y_break(c(5, 45), scales = 0.5) +
  scale_y_continuous(
    breaks = c(0, 1, 3, 45, 90, 100, 200)
  )

female_plot

ggsave("blood_CFU_males.pdf", male_plot, height = 5, width = 5)
ggsave("blood_CFU_females.pdf", female_plot, height = 5, width = 5)

# stats ------

run_anova_tukey <- function(data, sex_label) {
  
  # Log10 transform CFU/mL values
  data <- data %>%
    mutate(
      log_CFU = log10(per_mL_blood + 1),
      group = factor(group)
    )
  
  # One-way ANOVA
  anova_model <- aov(log_CFU ~ group, data = data)
  
  anova_results <- broom::tidy(anova_model) %>%
    mutate(sex = sex_label)
  
  # Tukey post-hoc test
  tukey_results <- TukeyHSD(anova_model, "group")$group %>%
    as.data.frame() %>%
    rownames_to_column("comparison") %>%
    mutate(sex = sex_label) %>%
    rename(
      mean_difference = diff,
      lower_CI = lwr,
      upper_CI = upr,
      adjusted_p_value = `p adj`
    )
  
  # Return results
  list(
    model = anova_model,
    anova = anova_results,
    tukey = tukey_results
  )
}

# Run statistics
male_stats <- run_anova_tukey(males, "Male")

female_stats <- run_anova_tukey(females, "Female")

# View results
male_stats$anova
female_stats$anova

male_stats$tukey
female_stats$tukey

stats_export <- list(
  
  Male_ANOVA = male_stats$anova,
  
  Male_Tukey = male_stats$tukey,
  
  Female_ANOVA = female_stats$anova,
  
  Female_Tukey = female_stats$tukey
  
)

write.xlsx(
  stats_export,
  file = "blood_CFU_ANOVA_Tukey_statistics.xlsx",
  overwrite = TRUE
)


# add to the plot

get_tukey_comparison <- function(tukey_results) {
  
  tukey_results %>%
    filter(
      comparison %in% c(
        "DSS+HFiD-DSS",
        "DSS+HFiD-Control"
      )
    ) %>%
    mutate(
      significance = case_when(
        adjusted_p_value < 0.0001 ~ "****",
        adjusted_p_value < 0.001  ~ "***",
        adjusted_p_value < 0.01   ~ "**",
        adjusted_p_value < 0.05   ~ "*",
        TRUE ~ "ns"
      )
    )
}

male_comparison <- get_tukey_comparison(male_stats$tukey)

female_comparison <- get_tukey_comparison(female_stats$tukey)

male_plot <- male_plot +
  stat_pvalue_manual(
    data = male_comparison %>%
      mutate(
        group1 = case_when(
          comparison == "DSS+HFiD-DSS" ~ "DSS",
          comparison == "DSS+HFiD-Control" ~ "Control"
        ),
        group2 = "DSS+HFiD",
        y.position = c(450, 480)
      ),
    label = "significance",
    xmin = "group1",
    xmax = "group2",
    y.position = "y.position",
    tip.length = 0.02,
    bracket.size = 0.6,
    size = 5
  )

male_plot

female_plot <- female_plot +
  stat_pvalue_manual(
    data = female_comparison %>%
      mutate(
        group1 = case_when(
          comparison == "DSS+HFiD-DSS" ~ "DSS",
          comparison == "DSS+HFiD-Control" ~ "Control"
        ),
        group2 = "DSS+HFiD",
        y.position = c(150, 180)
      ),
    label = "significance",
    xmin = "group1",
    xmax = "group2",
    y.position = "y.position",
    tip.length = 0.02,
    bracket.size = 0.6,
    size = 5
  )

female_plot

ggsave("blood_CFU_males_stats.pdf", male_plot,
       height = 7, width = 6)

ggsave("blood_CFU_females_stats.pdf", female_plot,
       height = 7, width = 6)




#LIVER CFU --------

library(dplyr)
library(purrr)  
library(readr)
library(tidyr)
library(phyloseq)
library(readxl)
library(ggplot2)
library(writexl)
library(stringr)
library(KEGGREST)
library(tibble)
library(tidyverse)
library(rstatix)
library(ggbreak)
library(broom)
library(openxlsx)
library(car)
library(dplyr)
library(tibble)

setwd(
  "/Users/kristinasorokolet/Library/CloudStorage/Box-Box/Wright Lab Operations/Student Folders/Kris/KS_2/Review/Liver_CFU/"
)

males <- read.xlsx("liver_CFU_males.xlsx")
females <- read.xlsx("liver_CFU_females.xlsx")


# Male summary
males_summary <- males %>%
  group_by(group) %>%
  summarise(
    mean_CFU = mean(CFU_per_mg_liver, na.rm = TRUE),
    SEM = sd(CFU_per_mg_liver, na.rm = TRUE) /
      sqrt(sum(!is.na(CFU_per_mg_liver))),
    .groups = "drop"
  )

# Female summary
females_summary <- females %>%
  group_by(group) %>%
  summarise(
    mean_CFU = mean(CFU_per_mg_liver, na.rm = TRUE),
    SEM = sd(CFU_per_mg_liver, na.rm = TRUE) /
      sqrt(sum(!is.na(CFU_per_mg_liver))),
    .groups = "drop"
  )


# Define group colors
group_colors <- c(
  Control = "#0072B2",
  HFiD = "#E69F00",
  DSS = "#CC79A7",
  "DSS+HFiD" = "#009E73"
)

# Set group order
group_order <- c("Control", "HFiD", "DSS", "DSS+HFiD")

# Apply group order to datasets
males$group <- factor(males$group, levels = group_order)
females$group <- factor(females$group, levels = group_order)

males_summary$group <- factor(males_summary$group, levels = group_order)
females_summary$group <- factor(females_summary$group, levels = group_order)

# Male range
males_summary %>%
  mutate(
    lower = mean_CFU - SEM,
    upper = mean_CFU + SEM
  ) %>%
  select(group, mean_CFU, SEM, lower, upper)

# Female range
females_summary %>%
  mutate(
    lower = mean_CFU - SEM,
    upper = mean_CFU + SEM
  ) %>%
  select(group, mean_CFU, SEM, lower, upper)

# plot -------

make_expression_plot <- function(data, summary_data, plot_title,
                                 y_max) {
  
  ggplot() +
    
    geom_col(
      data = summary_data,
      aes(x = group, y = mean_CFU, fill = group),
      width = 0.65,
      color = "black"
    ) +
    
    geom_errorbar(
      data = summary_data,
      aes(
        x = group,
        ymin = pmax(mean_CFU - SEM, 0),
        ymax = mean_CFU + SEM
      ),
      width = 0.2,
      linewidth = 0.6
    ) +
    
    scale_fill_manual(values = group_colors, drop = FALSE) +
    
    scale_y_continuous(
      limits = c(0, y_max),
      expand = expansion(mult = c(0, 0.02))
    ) +
    
    labs(
      title = plot_title,
      x = NULL,
      y = "CFU/mg liver"
    ) +
    
    theme_classic(base_size = 14) +
    
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text = element_text(color = "black"),
      axis.title.y = element_text(face = "bold")
    )
}


male_plot <- make_expression_plot(
  males,
  males_summary,
  "Male liver bacterial burden",
  y_max = 350
) +
  scale_y_break(c(40, 130), scales = 0.5) + 
  scale_y_continuous(
    breaks = c(0, 5, 20, 30, 130, 200, 350)
  )

male_plot

female_plot <- make_expression_plot(
  females,
  females_summary,
  "Female liver bacterial burden",
  y_max = 450
) +
  scale_y_break(c(2, 200), scales = 0.5) +
  scale_y_continuous(
    breaks = c(0, 1, 2, 45, 100, 200, 300, 400)
  )

female_plot

ggsave("liver_CFU_males.pdf", male_plot, height = 5, width = 5)
ggsave("liver_CFU_females.pdf", female_plot, height = 5, width = 5)

# stats ------



run_anova_tukey <- function(data, sex_label) {
  
  # Log10 transform CFU values
  data <- data %>%
    mutate(
      log_CFU = log10(CFU_per_mg_liver + 1),
      group = factor(group)
    )
  
  # One-way ANOVA
  anova_model <- aov(log_CFU ~ group, data = data)
  
  anova_results <- broom::tidy(anova_model) %>%
    mutate(sex = sex_label)
  
  # Tukey post-hoc test
  tukey_results <- TukeyHSD(anova_model, "group")$group %>%
    as.data.frame() %>%
    rownames_to_column("comparison") %>%
    mutate(sex = sex_label) %>%
    rename(
      mean_difference = diff,
      lower_CI = lwr,
      upper_CI = upr,
      adjusted_p_value = `p adj`
    )
  
  # Return results
  list(
    model = anova_model,
    anova = anova_results,
    tukey = tukey_results
  )
}

male_stats <- run_anova_tukey(males, "Male")

female_stats <- run_anova_tukey(females, "Female")

male_stats$anova
female_stats$anova

male_stats$tukey
female_stats$tukey

stats_export <- list(
  
  Male_ANOVA = male_stats$anova,
  
  Male_Tukey = male_stats$tukey,
  
  Female_ANOVA = female_stats$anova,
  
  Female_Tukey = female_stats$tukey
  
)

write.xlsx(
  stats_export,
  file = "liver_CFU_ANOVA_Tukey_statistics.xlsx",
  overwrite = TRUE
)

# show on plot -----

get_tukey_comparison <- function(tukey_results) {
  
  tukey_results %>%
    filter(
      comparison %in% c(
        "DSS+HFiD-DSS",
        "DSS-DSS+HFiD"
      )
    ) %>%
    mutate(
      significance = case_when(
        adjusted_p_value < 0.0001 ~ "****",
        adjusted_p_value < 0.001  ~ "***",
        adjusted_p_value < 0.01   ~ "**",
        adjusted_p_value < 0.05   ~ "*",
        TRUE ~ "ns"
      )
    )
}

male_comparison <- get_tukey_comparison(male_stats$tukey)

female_comparison <- get_tukey_comparison(female_stats$tukey)


male_plot <- male_plot +
  stat_pvalue_manual(
    data = male_comparison %>%
      mutate(
        group1 = "DSS",
        group2 = "DSS+HFiD",
        y.position = 240
      ),
    label = "significance",
    xmin = "group1",
    xmax = "group2",
    y.position = "y.position",
    tip.length = 0.02,
    bracket.size = 0.6,
    size = 5
  )

male_plot

female_plot <- female_plot +
  stat_pvalue_manual(
    data = female_comparison %>%
      mutate(
        group1 = "DSS",
        group2 = "DSS+HFiD",
        y.position = 430
      ),
    label = "significance",
    xmin = "group1",
    xmax = "group2",
    y.position = "y.position",
    tip.length = 0.02,
    bracket.size = 0.6,
    size = 5
  )

female_plot

ggsave("liver_CFU_males_stats.pdf", male_plot, height = 6.5, width = 5)

ggsave("liver_CFU_females_stats.pdf", female_plot, height = 6.5, width = 5)


#KIDNEY IL-6  ----------


library(dplyr)
library(purrr)  
library(readr)
library(tidyr)
library(phyloseq)
library(readxl)
library(ggplot2)
library(writexl)
library(stringr)
library(KEGGREST)
library(tibble)
library(tidyverse)
library(rstatix)


setwd(
  "/Users/kristinasorokolet/Library/CloudStorage/Box-Box/Wright Lab Operations/Student Folders/Kris/KS_2/Review/Organ_cytokines/"
)

males <- read.xlsx("males_KDN_Ct.xlsx")
females <- read.xlsx("females_KDN_Ct.xlsx")

# Function to calculate delta Ct and relative expression
calculate_expression <- function(data) {
  data %>%
    mutate(
      delta_Ct = IL6 - `b-actin`,
      relative_expression = 2^(-delta_Ct)
    )
}

# Apply to males and females
males <- calculate_expression(males)
females <- calculate_expression(females)

# Male summary
males_summary <- males %>%
  group_by(group) %>%
  summarise(
    mean_expression = mean(relative_expression, na.rm = TRUE),
    SEM = sd(relative_expression, na.rm = TRUE) /
      sqrt(sum(!is.na(relative_expression))),
    .groups = "drop"
  )

# Female summary
females_summary <- females %>%
  group_by(group) %>%
  summarise(
    mean_expression = mean(relative_expression, na.rm = TRUE),
    SEM = sd(relative_expression, na.rm = TRUE) /
      sqrt(sum(!is.na(relative_expression))),
    .groups = "drop"
  )

# Define group colors
group_colors <- c(
  Control = "#0072B2",
  HFiD = "#E69F00",
  DSS = "#CC79A7",
  "DSS+HFiD" = "#009E73"
)

# Set group order
group_order <- c("Control", "HFiD", "DSS", "DSS+HFiD")

# Apply group order to datasets
males$group <- factor(males$group, levels = group_order)
females$group <- factor(females$group, levels = group_order)

males_summary$group <- factor(males_summary$group, levels = group_order)
females_summary$group <- factor(females_summary$group, levels = group_order)


# Plotting function
make_expression_plot <- function(data, summary_data, plot_title) {
  
  ggplot(data, aes(x = group, y = relative_expression, fill = group)) +
    
    # Mean bars
    geom_col(
      data = summary_data,
      aes(x = group, y = mean_expression, fill = group),
      width = 0.65,
      color = "black",
      inherit.aes = FALSE
    ) +
    
    # SEM error bars
    geom_errorbar(
      data = summary_data,
      aes(
        x = group,
        ymin = mean_expression - SEM,
        ymax = mean_expression + SEM
      ),
      width = 0.2,
      linewidth = 0.6,
      inherit.aes = FALSE
    ) +
    
    # Individual samples (black dots)
    geom_jitter(
      aes(x = group, y = relative_expression),
      width = 0.12,
      size = 2.5,
      color = "black",
      alpha = 0.9
    ) +
    
    # Colors
    scale_fill_manual(values = group_colors, drop = FALSE) +
    
    labs(
      title = plot_title,
      x = NULL,
      y = expression(2^{-Delta * Ct})
    ) +
    
    theme_classic(base_size = 14) +
    
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text = element_text(color = "black"),
      axis.title.y = element_text(face = "bold")
    )
}

# Generate plots
male_plot <- make_expression_plot(males, males_summary, "Males")
female_plot <- make_expression_plot(females, females_summary, "Females")

# Display
male_plot
female_plot

ggsave("males_KDN_IL-6_norm.pdf", male_plot, height = 5, width = 5)
ggsave("females_KDN_IL-6_norm.pdf", female_plot, height = 5, width = 5)



# stats
library(rstatix)
library(ggpubr)
library(tidyverse)


males <- males %>%
  mutate(
    delta_Ct = IL6 - `b-actin`,
    relative_expression = 2^(-delta_Ct)
  )

females <- females %>%
  mutate(
    delta_Ct = IL6 - `b-actin`,
    relative_expression = 2^(-delta_Ct)
  )

# one way anova with tukeys post hoc
# Males
males_anova <- aov(delta_Ct ~ group, data = males)
summary(males_anova)

males_tukey <- tukey_hsd(males, delta_Ct ~ group)

# Females
females_anova <- aov(delta_Ct ~ group, data = females)
summary(females_anova)

females_tukey <- tukey_hsd(females, delta_Ct ~ group)


# Extract ANOVA results
males_anova_results <- as.data.frame(summary(males_anova)[[1]]) %>%
  rownames_to_column("Source")

females_anova_results <- as.data.frame(summary(females_anova)[[1]]) %>%
  rownames_to_column("Source")


# Export all results
write_xlsx(
  list(
    Males_ANOVA = males_anova_results,
    Males_Tukey = males_tukey,
    Females_ANOVA = females_anova_results,
    Females_Tukey = females_tukey
  ),
  "IL6_qPCR_statistics.xlsx"
)

