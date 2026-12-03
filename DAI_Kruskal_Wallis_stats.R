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
  "/Users/kristinasorokolet/Library/CloudStorage/Box-Box/Wright Lab Operations/Student Folders/Kris/KS_2/Review/Stats_question/DAI_scores/"
)

# MALES ---------

males_metadata <- read_xlsx("metadata_males.xlsx")

males_DAI <- read_xlsx("males_DAI.xlsx")

# change DAI into long format

# Rename first column to Day
colnames(males_DAI)[1] <- "Day"

males_DAI_long <- males_DAI %>%
  pivot_longer(
    cols = -Day,
    names_to = "SampleID",
    values_to = "DAI"
  ) %>%
  mutate(
    SampleID = as.character(SampleID),
    DAI = as.numeric(DAI)
  )


# add metadata and check

males_metadata <- males_metadata %>%
  mutate(SampleID = as.character(SampleID))

males_DAI_long <- males_DAI_long %>%
  left_join(
    males_metadata %>% select(SampleID, group),
    by = "SampleID"
  )

# Check group assignments
table(males_DAI_long$group, useNA = "ifany")


# Kruskal-Wallis test for each day with BH correction --------

males_DAI_KW <- males_DAI_long %>%
  group_by(Day) %>%
  kruskal_test(DAI ~ group) %>%
  ungroup() %>%
  mutate(
    p.adj = p.adjust(p, method = "BH"),
    significance = case_when(
      p.adj < 0.001 ~ "***",
      p.adj < 0.01  ~ "**",
      p.adj < 0.05  ~ "*",
      TRUE ~ "ns"
    )
  )

# View results
print(males_DAI_KW)


# Pairwise Wilcoxon post-hoc tests --------

males_DAI_Wilcox <- males_DAI_long %>%
  group_by(Day) %>%
  pairwise_wilcox_test(
    DAI ~ group,
    paired = FALSE,
    p.adjust.method = "BH"
  ) %>%
  ungroup() %>%
  mutate(
    significance = case_when(
      p.adj < 0.001 ~ "***",
      p.adj < 0.01  ~ "**",
      p.adj < 0.05  ~ "*",
      TRUE ~ "ns"
    )
  )

# View results
print(males_DAI_KW)
print(males_DAI_Wilcox)


# Export statistical results --------

write_xlsx(
  list(
    Kruskal_Wallis = males_DAI_KW,
    Wilcoxon_Posthoc = males_DAI_Wilcox
  ),
  "males_DAI_Statistical_Results.xlsx"
)

# plot-------

group_colors <- c(
  "control" = "#0072B2",
  "dss" = "#D55E00",
  "dss_hfid" = "#009E73",
  "hfid" = "#E69F00"
)

males_DAI_summary <- males_DAI_long %>%
  group_by(Day, group) %>%
  summarise(
    n = sum(!is.na(DAI)),
    mean_DAI = mean(DAI, na.rm = TRUE),
    sd_DAI = sd(DAI, na.rm = TRUE),
    sem_DAI = sd_DAI / sqrt(n),
    .groups = "drop"
  )

p_males_DAI <- ggplot() +
  
  # Individual mouse trajectories
  geom_line(
    data = males_DAI_long,
    aes(
      x = Day,
      y = DAI,
      group = SampleID,
      color = group
    ),
    alpha = 0.18,
    linewidth = 0.4
  ) +
  
  # Group mean trajectories
  geom_line(
    data = males_DAI_summary,
    aes(
      x = Day,
      y = mean_DAI,
      color = group,
      group = group
    ),
    linewidth = 1.1
  ) +
  
  # Mean points
  geom_point(
    data = males_DAI_summary,
    aes(
      x = Day,
      y = mean_DAI,
      color = group
    ),
    size = 2
  ) +
  
  # SEM
  geom_errorbar(
    data = males_DAI_summary,
    aes(
      x = Day,
      ymin = mean_DAI - sem_DAI,
      ymax = mean_DAI + sem_DAI,
      color = group
    ),
    width = 0.6,
    linewidth = 0.5
  ) +
  
  scale_color_manual(values = group_colors) +
  
  scale_x_continuous(
    breaks = sort(unique(males_DAI_long$Day))
  ) +
  
  labs(
    x = "Study Day",
    y = "Average DAI Score",
    color = "Treatment",
    title = "Disease Activity Index Over Time"
  ) +
  
  theme_classic(base_size = 13) +
  
  theme(
    axis.title = element_text(face = "bold"),
    legend.position = "right",
    plot.title = element_text(face = "bold", hjust = 0.5)
  )

print(p_males_DAI)

ggsave(
  "males_DAI_over_time.pdf",
  p_males_DAI,
  width = 10,
  height = 6
)


#FEMALES ---------

females_metadata <- read_xlsx("metadata_females.xlsx")

females_DAI <- read_xlsx("females_DAI.xlsx")

# change DAI into long format

# Rename first column to Day
colnames(females_DAI)[1] <- "Day"

females_DAI_long <- females_DAI %>%
  pivot_longer(
    cols = -Day,
    names_to = "SampleID",
    values_to = "DAI"
  ) %>%
  mutate(
    SampleID = as.character(SampleID),
    DAI = as.numeric(DAI)
  )


# add metadata and check

females_metadata <- females_metadata %>%
  mutate(SampleID = as.character(SampleID))

females_DAI_long <- females_DAI_long %>%
  left_join(
    females_metadata %>% select(SampleID, group),
    by = "SampleID"
  )

# Check group assignments
table(males_DAI_long$group, useNA = "ifany")

# Kriskal-Wallis test for each day with BH correction --------

females_DAI_KW <- females_DAI_long %>%
  group_by(Day) %>%
  kruskal_test(DAI ~ group) %>%
  ungroup() %>%
  mutate(
    p.adj = p.adjust(p, method = "BH"),
    significance = case_when(
      p.adj < 0.001 ~ "***",
      p.adj < 0.01 ~ "**",
      p.adj < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  )

# View results
print(females_DAI_KW)


# Pairwise Wilcoxon post-hoc tests --------

females_DAI_Wilcox <- females_DAI_long %>%
  group_by(Day) %>%
  pairwise_wilcox_test(
    DAI ~ group,
    paired = FALSE,
    p.adjust.method = "BH"
  ) %>%
  ungroup() %>%
  mutate(
    significance = case_when(
      p.adj < 0.001 ~ "***",
      p.adj < 0.01  ~ "**",
      p.adj < 0.05  ~ "*",
      TRUE ~ "ns"
    )
  )

# View results
print(females_DAI_KW)
print(females_DAI_Wilcox)


# Export statistical results --------

write_xlsx(
  list(
    Kruskal_Wallis = females_DAI_KW,
    Wilcoxon_Posthoc = females_DAI_Wilcox
  ),
  "females_DAI_Statistical_Results.xlsx"
)

# plot-------

group_colors <- c(
  "control" = "#0072B2",
  "dss" = "#D55E00",
  "dss_hfid" = "#009E73",
  "hfid" = "#E69F00"
)

females_DAI_summary <- females_DAI_long %>%
  group_by(Day, group) %>%
  summarise(
    n = sum(!is.na(DAI)),
    mean_DAI = mean(DAI, na.rm = TRUE),
    sd_DAI = sd(DAI, na.rm = TRUE),
    sem_DAI = sd_DAI / sqrt(n),
    .groups = "drop"
  )

p_females_DAI <- ggplot() +
  
  # Individual mouse trajectories
  geom_line(
    data = females_DAI_long,
    aes(
      x = Day,
      y = DAI,
      group = SampleID,
      color = group
    ),
    alpha = 0.18,
    linewidth = 0.4
  ) +
  
  # Group mean trajectories
  geom_line(
    data = females_DAI_summary,
    aes(
      x = Day,
      y = mean_DAI,
      color = group,
      group = group
    ),
    linewidth = 1.1
  ) +
  
  # Mean points
  geom_point(
    data = females_DAI_summary,
    aes(
      x = Day,
      y = mean_DAI,
      color = group
    ),
    size = 2
  ) +
  
  # SEM
  geom_errorbar(
    data = females_DAI_summary,
    aes(
      x = Day,
      ymin = mean_DAI - sem_DAI,
      ymax = mean_DAI + sem_DAI,
      color = group
    ),
    width = 0.6,
    linewidth = 0.5
  ) +
  
  scale_color_manual(values = group_colors) +
  
  scale_x_continuous(
    breaks = sort(unique(females_DAI_long$Day))
  ) +
  
  labs(
    x = "Study Day",
    y = "Average DAI Score",
    color = "Treatment",
    title = "Disease Activity Index Over Time"
  ) +
  
  theme_classic(base_size = 13) +
  
  theme(
    axis.title = element_text(face = "bold"),
    legend.position = "right",
    plot.title = element_text(face = "bold", hjust = 0.5)
  )

print(p_females_DAI)

ggsave(
  "females_DAI_over_time.pdf",
  p_females_DAI,
  width = 10,
  height = 6
)


