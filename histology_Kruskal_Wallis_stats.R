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
  "/Users/kristinasorokolet/Library/CloudStorage/Box-Box/Wright Lab Operations/Student Folders/Kris/KS_2/Review/Stats_question/histology/"
)

# MALES ---------

males_metadata <- read_xlsx("metadata_males.xlsx")

males_hist <- read_xlsx("males_hist.xlsx")

# Make ID and SampleID compatible for joining --------

males_hist <- males_hist %>%
  mutate(ID = as.character(ID))

males_metadata <- males_metadata %>%
  mutate(SampleID = as.character(SampleID))

# Combine histology scores with group information --------

males_hist <- males_hist %>%
  left_join(
    males_metadata %>% select(SampleID, group),
    by = c("ID" = "SampleID")
  )

# Check that all samples were matched --------

males_hist %>%
  filter(is.na(group))

# Kruskal-Wallis test --------

males_hist_KW <- males_hist %>%
  kruskal_test(total_score ~ group)

# View results
print(males_hist_KW)


# Pairwise Wilcoxon post-hoc tests --------

males_hist_Wilcox <- males_hist %>%
  pairwise_wilcox_test(
    total_score ~ group,
    paired = FALSE,
    p.adjust.method = "BH"
  ) %>%
  mutate(
    significance = case_when(
      p.adj < 0.001 ~ "***",
      p.adj < 0.01  ~ "**",
      p.adj < 0.05  ~ "*",
      TRUE ~ "ns"
    )
  )

# View results
print(males_hist_KW)
print(males_hist_Wilcox)


# Export statistical results --------

write_xlsx(
  list(
    Kruskal_Wallis = males_hist_KW,
    Wilcoxon_Posthoc = males_hist_Wilcox
  ),
  "males_Histology_Statistical_Results.xlsx"
)

# FEMALES ---------

females_metadata <- read_xlsx("metadata_females.xlsx")

females_hist <- read_xlsx("females_hist.xlsx")

# Make ID and SampleID compatible for joining
females_hist <- females_hist %>%
  mutate(ID = as.character(ID))

females_metadata <- females_metadata %>%
  mutate(SampleID = as.character(SampleID))

# Combine histology scores with group information
females_hist <- females_hist %>%
  left_join(
    females_metadata %>% select(SampleID, group),
    by = c("ID" = "SampleID")
  )

# Check that all samples were matched
females_hist %>%
  filter(is.na(group))

# Kruskal-Wallis test --------

females_hist_KW <- females_hist %>%
  kruskal_test(total_score ~ group)

# View results
print(females_hist_KW)


# Pairwise Wilcoxon post-hoc tests --------

females_hist_Wilcox <- females_hist %>%
  pairwise_wilcox_test(
    total_score ~ group,
    paired = FALSE,
    p.adjust.method = "BH"
  ) %>%
  mutate(
    significance = case_when(
      p.adj < 0.001 ~ "***",
      p.adj < 0.01  ~ "**",
      p.adj < 0.05  ~ "*",
      TRUE ~ "ns"
    )
  )

# View results
print(females_hist_KW)
print(females_hist_Wilcox)


# Export statistical results --------

write_xlsx(
  list(
    Kruskal_Wallis = females_hist_KW,
    Wilcoxon_Posthoc = females_hist_Wilcox
  ),
  "females_Histology_Statistical_Results.xlsx"
)


# FEMALES --------


females_metadata <- read_xlsx("metadata_females.xlsx")

females_hist <- read_xlsx("females_hist.xlsx")

# Make ID and SampleID compatible for joining --------

females_hist <- females_hist %>%
  mutate(ID = as.character(ID))

females_metadata <- females_metadata %>%
  mutate(SampleID = as.character(SampleID))

# Combine histology scores with group information --------

females_hist <- females_hist %>%
  left_join(
    females_metadata %>% select(SampleID, group),
    by = c("ID" = "SampleID")
  )

# Check that all samples were matched --------

females_hist %>%
  filter(is.na(group))

# Kruskal-Wallis test --------

females_hist_KW <- females_hist %>%
  kruskal_test(total_score ~ group)

# View results
print(females_hist_KW)


# Dunn's post-hoc test --------

females_hist_Dunn <- females_hist %>%
  dunn_test(
    total_score ~ group,
    p.adjust.method = "BH"
  ) %>%
  mutate(
    significance = case_when(
      p.adj < 0.001 ~ "***",
      p.adj < 0.01  ~ "**",
      p.adj < 0.05  ~ "*",
      TRUE ~ "ns"
    )
  )

# View results
print(females_hist_KW)
print(females_hist_Dunn)


# Export statistical results --------

write_xlsx(
  list(
    Kruskal_Wallis = females_hist_KW,
    Dunn_Posthoc = females_hist_Dunn
  ),
  "females_Histology_Statistical_Results_Dunn.xlsx"
)
