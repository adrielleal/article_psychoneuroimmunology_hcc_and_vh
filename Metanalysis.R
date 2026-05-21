library(dplyr)
library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(openxlsx)
library(metafor)
library(scales)
library(tidyr)
library(irr)
library(janitor)
library(ggplot2)


# Metanalysis -------------------------------------------------------------
# Plasmas Metrics Calculation
setwd("/Users/adrielnobile/Documents/DataSets/Artigo 2 - Revisao/DataBases/ATUAL - HCC and Pshychoneuroimmunogy/Viral Hepatitis/Artigos Incluidos/")

# Loading cytokines values data
seric_tables <- read.xlsx("Incluidos/Concentracao Serica/CSerica.xlsx", sheet = 12)

# padronizing units for pg/mL
seric_tables_pg <- seric_tables %>%
  mutate(
    Metric = str_trim(Metric),
    conv_factor = case_when(
      Metric == "pg/mL" ~ 1,
      Metric == "ng/mL" ~ 1000,
      Metric == "ng/L"  ~ 1,     # ng/L == pg/mL
      TRUE ~ NA_real_
    ),
    Median = Median * conv_factor,
    Q1     = Q1 * conv_factor,
    Q3     = Q3 * conv_factor,
    Metric = if_else(!is.na(conv_factor), "pg/mL", Metric)
  ) %>%
  select(-conv_factor)

# Scaling Huckans data
seric_tables_pg2 <- seric_tables_pg %>%
  mutate(
    fix_huckans_scale = (Author == "Huckans, 2014" &
                           NPD_Type == "MDD, anxiety and PTSD" &
                           Cytokine %in% c("IL-6", "TNFα", "TNF-α") &
                           Group %in% c("G1", "G3")),
    Median = if_else(fix_huckans_scale, Median/1000, Median),
    Q1     = if_else(fix_huckans_scale, Q1/1000, Q1),
    Q3     = if_else(fix_huckans_scale, Q3/1000, Q3)
  ) %>%
  select(-fix_huckans_scale)

# Preparing dat for meta-regression
dat <- seric_tables_pg2 %>%
  mutate(
    Cytokine = str_trim(Cytokine),
    Cytokine = str_replace_all(Cytokine, "TNF-α", "TNFα"),
    Cytokine = str_replace_all(Cytokine, "^IIL-", "IL-"),
    Cytokine = str_replace_all(Cytokine, "^IFNy$", "IFNγ"),
    Cytokine = str_replace_all(Cytokine, "^IFN-a$", "IFNα"),
    
    # order: G3=0 (healthy), G2=1 (hepatitis no NPD), G1=2 (hepatitis + NPD)
    Severity = case_when(
      Group == "G3" ~ 0,
      Group == "G2" ~ 1,
      Group == "G1" ~ 2,
      TRUE ~ NA_real_
    ),
    
    # correcting Q1/Q3
    Q1c = pmin(Q1, Q3),
    Q3c = pmax(Q1, Q3),
    
    mean_approx = Median,
    sd_approx   = (Q3c - Q1c) / 1.35,
    vi = (sd_approx^2) / Samples,
    
    Study_ID = paste(Author, Virus, NPD_Type, Cytokine, sep = " | ")
  ) %>%
  filter(
    !is.na(Severity),
    Samples > 1,
    is.finite(vi),
    vi > 0
  )
dat %>% count(Cytokine) %>% arrange(desc(n))

# function for meta-regression
run_ordinal_meta <- function(cyt){
  d <- dat %>% filter(Cytokine == cyt)
  
  if (nrow(d) <= 1) {
    message("Sem dados suficientes para ", cyt, " (n = ", nrow(d), "). Retornando NULL.")
    return(NULL)
  }
  
  if (nrow(d) < 6) {
    message("Poucos dados para ", cyt, " (n = ", nrow(d), "). Interpretação fraca.")
  }
  
  m <- rma.mv(
    yi = mean_approx,
    V  = vi,
    mods = ~ Severity,
    random = ~ 1 | Study_ID,
    data = d,
    method = "REML"
  )
  
  list(data = d, model = m)
}

# Execution meta-regression for cytokines
res_il6  <- run_ordinal_meta("IL-6")
if (!is.null(res_il6)) summary(res_il6$model)

res_tnf  <- run_ordinal_meta("TNFα")
if (!is.null(res_tnf)) summary(res_tnf$model)

res_il8  <- run_ordinal_meta("IL-8")
if (!is.null(res_il8)) summary(res_il8$model)

# IFNγ (pois no seu print atual aparece IFNy):
res_ifny <- run_ordinal_meta("IFNγ")
if (!is.null(res_ifny)) summary(res_ifny$model)

#ForestPlot
forest_singlearm_gg2 <- function(res_obj, cyt_name,
                                 forest_min = -50,
                                 forest_max = 150,
                                 ref_line = 0) {
  
  library(dplyr)
  library(ggplot2)
  library(metafor)
  
  d <- res_obj$data %>%
    mutate(
      Group = case_when(
        Severity == 0 ~ "G3",
        Severity == 1 ~ "G2",
        Severity == 2 ~ "G1",
        TRUE ~ NA_character_
      ),
      Group = factor(Group, levels = c("G3", "G2", "G1")),
      Study = Author,
      ci.lb = mean_approx - 1.96 * sqrt(vi),
      ci.ub = mean_approx + 1.96 * sqrt(vi)
    ) %>%
    arrange(Group, Author, Virus)
  
  m_pool <- metafor::rma.uni(
    yi = mean_approx,
    vi = vi,
    method = "REML",
    data = d
  )
  
  w <- weights(m_pool)
  d <- d %>%
    mutate(
      Weight = 100 * w / sum(w),
      Estimate_CI = sprintf("%.2f [%.2f; %.2f]", mean_approx, ci.lb, ci.ub)
    )
  
  pooled_row <- data.frame(
    Study = "Random effects model",
    Virus = "",
    Group = "",
    Samples = NA,
    Weight = 100,
    mean_approx = as.numeric(m_pool$b),
    ci.lb = as.numeric(m_pool$ci.lb),
    ci.ub = as.numeric(m_pool$ci.ub),
    Estimate_CI = sprintf(
      "%.2f [%.2f; %.2f]",
      as.numeric(m_pool$b),
      as.numeric(m_pool$ci.lb),
      as.numeric(m_pool$ci.ub)
    )
  )
  
  plot_df <- bind_rows(d, pooled_row) %>%
    mutate(
      row_id = rev(seq_len(n())),
      is_pooled = Study == "Random effects model"
    )
  
  # 3) Layout 
  forest_width <- forest_max - forest_min
  
  study_x   <- forest_min - 0.85 * forest_width
  virus_x   <- forest_min - 0.45 * forest_width
  group_x   <- forest_min - 0.25 * forest_width
  weight_x  <- forest_max + 0.18 * forest_width
  est_x     <- forest_max + 0.75 * forest_width
  
  panel_min <- study_x - 0.05 * forest_width
  panel_max <- est_x + 0.05 * forest_width
  
  header_y <- max(plot_df$row_id) + 1.8
  line_y   <- max(plot_df$row_id) + 1.0
  
  hetero_text <- paste0(
    "Heterogeneity: I² = ", round(m_pool$I2, 1),
    "%, \u03C4² = ", round(m_pool$tau2, 3),
    ", p = ", signif(m_pool$QEp, 3)
  )
  
  # pooled
  pooled_df <- plot_df %>% filter(is_pooled)
  
  diamond_df <- NULL
  if (nrow(pooled_df) == 1) {
    diamond_h <- 0.28
    diamond_df <- data.frame(
      x = c(pooled_df$ci.lb, pooled_df$mean_approx, pooled_df$ci.ub, pooled_df$mean_approx),
      y = c(pooled_df$row_id, pooled_df$row_id + diamond_h, pooled_df$row_id, pooled_df$row_id - diamond_h)
    )
  }
  
  # X breaks
  x_breaks <- pretty(c(forest_min, forest_max), n = 5)
  x_breaks <- x_breaks[x_breaks >= forest_min & x_breaks <= forest_max]
  
  p <- ggplot() +
    
    geom_vline(xintercept = ref_line, linewidth = 0.5) +
    geom_vline(xintercept = ref_line, linetype = 2, linewidth = 0.4, alpha = 0.6) +
    
    geom_segment(
      data = plot_df %>% filter(!is_pooled),
      aes(x = ci.lb, xend = ci.ub, y = row_id, yend = row_id),
      linewidth = 0.5,
      color = "grey30"
    ) +
    
    geom_point(
      data = plot_df %>% filter(!is_pooled),
      aes(x = mean_approx, y = row_id, size = Weight),
      shape = 15,
      fill = "grey55",
      alpha = 0.5,
      color = "grey55"
    ) +
    
    {
      if (!is.null(diamond_df))
        geom_polygon(
          data = diamond_df,
          aes(x = x, y = y),
          fill = "grey75",
          color = "black",
          linewidth = 0.4
        )
    } +
    
    scale_size_continuous(range = c(2.5, 6), guide = "none") +
    
    geom_text(
      data = plot_df,
      aes(x = study_x, y = row_id, label = Study),
      hjust = 0, size = 4,
      fontface = ifelse(plot_df$is_pooled, "bold", "plain")
    ) +
    geom_text(
      data = plot_df,
      aes(x = virus_x, y = row_id, label = Virus),
      hjust = 0, size = 3.8
    ) +
    geom_text(
      data = plot_df,
      aes(x = group_x, y = row_id, label = Group),
      hjust = 0, size = 3.8
    ) +
    
    geom_text(
      data = plot_df %>% filter(!is_pooled),
      aes(x = weight_x, y = row_id, label = sprintf("%.1f%%", Weight)),
      hjust = 1, size = 3.8
    ) +
    geom_text(
      data = plot_df,
      aes(x = est_x, y = row_id, label = Estimate_CI),
      hjust = 1, size = 3.8,
      fontface = ifelse(plot_df$is_pooled, "bold", "plain")
    ) +
    
    annotate("text", x = study_x, y = header_y, label = "Study", hjust = 0, fontface = "bold", size = 4.2) +
    annotate("text", x = virus_x, y = header_y, label = "Virus", hjust = 0, fontface = "bold", size = 4.2) +
    annotate("text", x = group_x, y = header_y, label = "Group", hjust = 0, fontface = "bold", size = 4.2) +
    annotate("text", x = (forest_min + forest_max) / 2, y = header_y, label = cyt_name, fontface = "bold", size = 4.2) +
    annotate("text", x = weight_x, y = header_y, label = "Weight", hjust = 1, fontface = "bold", size = 4.2) +
    annotate("text", x = est_x, y = header_y, label = "Estimate [95% CI]", hjust = 1, fontface = "bold", size = 4.2) +
    
    annotate(
      "segment",
      x = study_x, xend = est_x,
      y = line_y, yend = line_y,
      linewidth = 0.6
    ) +
    
    annotate(
      "text",
      x = study_x, y = 0,
      label = hetero_text,
      hjust = 0, size = 4, color = "grey35"
    ) +
    
    scale_y_continuous(NULL, breaks = NULL) +
    scale_x_continuous(
      name = paste0(cyt_name, " level (pg/mL)"),
      limits = c(panel_min, panel_max),
      breaks = x_breaks
    ) +
    
    theme_classic(base_size = 12) +
    theme(
      axis.title.y = element_blank(),
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank(),
      plot.title = element_blank(),
      panel.border = element_blank()
    )
  
  return(p)
}

p_tnf <- forest_singlearm_gg2(res_tnf, "TNFα", forest_min = -50, forest_max = 150)
p_il6 <- forest_singlearm_gg2(res_il6, "IL-6", forest_min = -10, forest_max = 70)
p_il8 <- forest_singlearm_gg2(res_il8, "IL-8", forest_min = -10, forest_max = 450)
p_ifny <- forest_singlearm_gg2(res_ifny, "IFNγ", forest_min = 0, forest_max = 5)

print(p_tnf)
print(p_il6)
print(p_il8)
print(p_ifny)

ggsave("forest_tnfa.pdf", plot = p_tnf, width = 16, height = 6)
ggsave("forest_il6.pdf", plot = p_il6, width = 16, height = 6)
ggsave("forest_il8.pdf", plot = p_il8, width = 12, height = 4)
ggsave("forest_ifny.pdf", plot = p_ifny, width = 12, height = 3)

# HCC x VH forestplot -----------------------------------------------------

meta_dat <- data.frame(
  Group = c(
    "VH", "VH", "VH",
    "HCC", "HCC",
    "HCC", "HCC"
  ),
  Study = c(
    "Kraus et al., 2007",
    "Smith et al., 2012",
    "Smith et al., 2012",
    "Steel et al., 2018",
    "Steel et al., 2018",
    "Steel et al., 2007",
    "Steel et al., 2007"
  ),
  EffectType = c(
    "OR", "OR", "OR",
    "HR", "HR",
    "HR", "HR"
  ),
  Comparison = c(
    "HTR1A-1019G homozygosity",
    "rs9657182 (IDO1), CT vs TT",
    "rs9657182 (IDO1), CC vs TT",
    "Depression at diagnosis",
    "Vascular invasion at diagnosis",
    "Vascular invasion: present vs absent",
    "CES-D >=16 vs <16"
  ),
  Estimate = c(
    2.95,
    1.61,
    2.91,
    1.036,
    2.135,
    4.09,
    1.91
  ),
  CI_low = c(
    1.32,
    0.89,
    1.48,
    1.009,
    1.229,
    2.116,
    1.069
  ),
  CI_high = c(
    6.56,
    2.90,
    5.73,
    1.063,
    3.170,
    7.918,
    3.422
  ),
  stringsAsFactors = FALSE
)

# Preparing labels and orders
meta_dat <- meta_dat %>%
  mutate(
    Label = paste0(Study, " - ", Comparison),
    Label = factor(Label, levels = rev(unique(Label)))
  )

# yi and sei

meta_dat <- meta_dat %>%
  mutate(
    yi = log(Estimate),
    sei = (log(CI_high) - log(CI_low)) / (2 * 1.96)
  )

#OVERALL EFFECT
overall_df <- meta_dat %>%
  group_by(EffectType) %>%
  group_modify(~{
    
    res <- rma(
      yi = yi,
      sei = sei,
      data = .x,
      method = "REML"
    )
    
    tibble(
      Group = "Overall",
      Study = "Overall effect",
      Comparison = "",
      Estimate = exp(as.numeric(res$b)),
      CI_low = exp(res$ci.lb),
      CI_high = exp(res$ci.ub),
      yi = as.numeric(res$b),
      sei = res$se,
      is_overall = TRUE
    )
  }) %>%
  ungroup()

#Binding INDIVIDUAIS + OVERALL
plot_df <- meta_dat %>%
  mutate(is_overall = FALSE) %>%
  bind_rows(overall_df) %>%
  mutate(
    Estimate_CI = sprintf("%.2f [%.2f; %.2f]", Estimate, CI_low, CI_high)
  ) %>%
  arrange(EffectType, is_overall, Group, Estimate) %>%
  group_by(EffectType) %>%
  mutate(row_id = rev(seq_len(n()))) %>%
  ungroup()

#Positions
study_x  <- 0.08
comp_x   <- 0.18
group_x  <- 0.70
est_x    <- 14.0

forest_min <- 0.95
forest_max <- 5.8

header_df <- plot_df %>%
  group_by(EffectType) %>%
  summarise(
    header_y = max(row_id) + 1.5,
    line_y = max(row_id) + 0.8,
    .groups = "drop"
  )

#Forest Plot for HR and OR
forest_HR_OR <- ggplot() +
  
  geom_vline(xintercept = 1, linewidth = 0.5) +
  geom_vline(xintercept = 1, linetype = 2, linewidth = 0.4, alpha = 0.6) +
  
  geom_segment(
    data = plot_df %>% filter(!is_overall),
    aes(x = CI_low, xend = CI_high, y = row_id, yend = row_id, color = Group),
    linewidth = 0.6
  ) +
  
  geom_point(
    data = plot_df %>% filter(!is_overall),
    aes(x = Estimate, y = row_id, color = Group),
    size = 3,
    shape = 15,
    alpha = 0.7
  ) +
  
  geom_segment(
    data = plot_df %>% filter(is_overall),
    aes(x = CI_low, xend = CI_high, y = row_id, yend = row_id),
    linewidth = 0.9,
    color = "black"
  ) +
  
  geom_point(
    data = plot_df %>% filter(is_overall),
    aes(x = Estimate, y = row_id),
    size = 4,
    shape = 18,
    color = "black"
  ) +
  
  geom_text(
    data = plot_df %>% filter(!is_overall),
    aes(x = study_x, y = row_id, label = Study),
    hjust = 0, size = 3.8
  ) +
  geom_text(
    data = plot_df %>% filter(is_overall),
    aes(x = study_x, y = row_id, label = Study),
    hjust = 0, size = 3.8, fontface = "bold"
  ) +
  
  geom_text(
    data = plot_df %>% filter(!is_overall),
    aes(x = comp_x, y = row_id, label = Comparison),
    hjust = 0, size = 3.6
  ) +
  
  geom_text(
    data = plot_df %>% filter(!is_overall),
    aes(x = group_x, y = row_id, label = Group),
    hjust = 0, size = 3.8
  ) +
  
  geom_text(
    data = plot_df %>% filter(!is_overall),
    aes(x = est_x, y = row_id, label = Estimate_CI),
    hjust = 1, size = 3.8
  ) +
  geom_text(
    data = plot_df %>% filter(is_overall),
    aes(x = est_x, y = row_id, label = Estimate_CI),
    hjust = 1, size = 3.8, fontface = "bold"
  ) +
  
  geom_text(
    data = header_df,
    aes(x = study_x, y = header_y),
    label = "Study",
    hjust = 0, fontface = "bold", size = 4.2,
    inherit.aes = FALSE
  ) +
  geom_text(
    data = header_df,
    aes(x = comp_x, y = header_y),
    label = "Comparison",
    hjust = 0, fontface = "bold", size = 4.2,
    inherit.aes = FALSE
  ) +
  geom_text(
    data = header_df,
    aes(x = group_x, y = header_y),
    label = "Group",
    hjust = 0, fontface = "bold", size = 4.2,
    inherit.aes = FALSE
  ) +
  geom_text(
    data = header_df,
    aes(x = (forest_min + forest_max) / 2, y = header_y),
    label = "Effect",
    fontface = "bold", size = 4.2,
    inherit.aes = FALSE
  ) +
  geom_text(
    data = header_df,
    aes(x = est_x, y = header_y),
    label = "Estimate [95% CI]",
    hjust = 1, fontface = "bold", size = 4.2,
    inherit.aes = FALSE
  ) +
  
  geom_segment(
    data = header_df,
    aes(x = study_x, xend = est_x, y = line_y, yend = line_y),
    linewidth = 0.6,
    inherit.aes = FALSE
  ) +
  
  facet_wrap(~ EffectType, scales = "free_y", ncol = 1) +
  
  scale_color_manual(
    values = c(
      "HCC" = "#AF3E3E",
      "VH"  = "#B7B7B7"
    )
  ) +
  
  scale_x_log10(
    limits = c(0.055, 15),
    breaks = c(0.1, 0.25, 0.5, 1, 2, 4, 8),
    labels = c("0.1", "0.25", "0.5", "1", "2", "4", "8")
  ) +
  
  scale_y_continuous(NULL, breaks = NULL) +
  
  labs(
    x = "Effect size",
    color = "Group"
  ) +
  
  theme_classic(base_size = 12) +
  theme(
    axis.title.y = element_blank(),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    plot.title = element_blank(),
    panel.border = element_blank(),
    strip.text = element_text(face = "bold"),
    strip.background = element_blank(),
    legend.position = "bottom"
  )

ggsave("forest_HR_OR.tiff", forest_HR_OR, width = 12, height = 6, dpi = 300)

#FunnelPlot for single-arm analyis

median_to_mean <- function(x) x
iqr_to_sd <- function(q1, q3) (q3 - q1) / 1.35

make_pair_data_all <- function(df) {
  
  d <- df %>%
    mutate(
      Cytokine = str_trim(Cytokine),
      Cytokine = str_replace_all(Cytokine, "TNF-α", "TNFα"),
      Cytokine = str_replace_all(Cytokine, "^IIL-", "IL-"),
      Cytokine = str_replace_all(Cytokine, "^IFNy$", "IFNγ"),
      Q1c = pmin(Q1, Q3, na.rm = TRUE),
      Q3c = pmax(Q1, Q3, na.rm = TRUE)
    ) %>%
    mutate(
      pair_key = case_when(
        Author == "Cunha, 2019" ~ paste(Author, Cytokine, "MDE_vs_Control", sep = " | "),
        Author == "Huckans, 2014" ~ paste(Author, Cytokine, "MDD_anxiety_PTSD", sep = " | "),
        Author == "Bahramabadi, 2018" & NPD_Type %in% c("MDD", "Control") ~ paste(Author, Cytokine, "MDD_vs_Control", sep = " | "),
        Author == "Bahramabadi, 2018" & NPD_Type %in% c("Anxiety", "Control") ~ paste(Author, Cytokine, "Anxiety_vs_Control", sep = " | "),
        Author == "Hilsabeck, 2010" ~ paste(Author, Cytokine, "MDD_vs_Control", sep = " | "),
        Author == "Abu Faddan, 2016" ~ paste(Author, Cytokine, "PoorCognition_G1_vs_G3", sep = " | "),
        TRUE ~ paste(Author, Cytokine, NPD_Type, sep = " | ")
      )
    )
  
  wide <- d %>%
    group_by(pair_key, Author, Cytokine) %>%
    summarise(
      n_G1   = dplyr::first(Samples[Group == "G1"]),
      med_G1 = dplyr::first(Median[Group == "G1"]),
      q1_G1  = dplyr::first(Q1c[Group == "G1"]),
      q3_G1  = dplyr::first(Q3c[Group == "G1"]),
      
      n_G2   = dplyr::first(Samples[Group == "G2"]),
      med_G2 = dplyr::first(Median[Group == "G2"]),
      q1_G2  = dplyr::first(Q1c[Group == "G2"]),
      q3_G2  = dplyr::first(Q3c[Group == "G2"]),
      
      n_G3   = dplyr::first(Samples[Group == "G3"]),
      med_G3 = dplyr::first(Median[Group == "G3"]),
      q1_G3  = dplyr::first(Q1c[Group == "G3"]),
      q3_G3  = dplyr::first(Q3c[Group == "G3"]),
      .groups = "drop"
    ) %>%
    mutate(
      comparator = case_when(
        !is.na(n_G2) ~ "G2",
        !is.na(n_G3) ~ "G3",
        TRUE ~ NA_character_
      ),
      n_c   = if_else(comparator == "G2", n_G2, n_G3),
      med_c = if_else(comparator == "G2", med_G2, med_G3),
      q1_c  = if_else(comparator == "G2", q1_G2, q1_G3),
      q3_c  = if_else(comparator == "G2", q3_G2, q3_G3)
    ) %>%
    filter(!is.na(n_G1), !is.na(n_c))
  
  wide <- wide %>%
    mutate(
      mean_G1 = median_to_mean(med_G1),
      sd_G1   = iqr_to_sd(q1_G1, q3_G1),
      mean_c  = median_to_mean(med_c),
      sd_c    = iqr_to_sd(q1_c, q3_c)
    ) %>%
    filter(
      is.finite(sd_G1), is.finite(sd_c),
      sd_G1 > 0, sd_c > 0,
      n_G1 > 1, n_c > 1
    )
  
  esc <- metafor::escalc(
    measure = "SMD",
    m1i = wide$mean_G1, sd1i = wide$sd_G1, n1i = wide$n_G1,
    m2i = wide$mean_c,  sd2i = wide$sd_c,  n2i = wide$n_c
  )
  
  wide$yi  <- esc$yi
  wide$vi  <- esc$vi
  wide$sei <- sqrt(esc$vi)
  
  wide
}

# Aggregating 1 effect by study
make_study_level_data <- function(df) {
  
  d_all <- make_pair_data_all(df)
  
  d_study <- d_all %>%
    group_by(Author) %>%
    summarise(
      k_effects = n(),
      yi = weighted.mean(yi, w = 1 / vi, na.rm = TRUE),
      vi = 1 / sum(1 / vi, na.rm = TRUE),
      sei = sqrt(vi),
      .groups = "drop"
    )
  
  d_study
}

# Funnel plot
plot_funnel_study_gg <- function(df) {
  
  d <- make_study_level_data(df)
  
  if (nrow(d) < 3) {
    message("Pouquíssimos estudos para funnel plot. Interpretação fraca.")
  }
  
  m <- rma.uni(yi = yi, vi = vi, method = "REML", data = d)
  pooled <- as.numeric(m$b)
  
  se_seq <- seq(0, max(d$sei, na.rm = TRUE) * 1.1, length.out = 200)
  funnel_lines <- data.frame(
    sei = se_seq,
    left = pooled - 1.96 * se_seq,
    right = pooled + 1.96 * se_seq
  )
  
  ggplot(d, aes(x = yi, y = sei)) +
    geom_point(size = 3) +
    ggrepel::geom_text_repel(
      aes(label = Author),
      size = 3,
      seed = 123,
      box.padding = 0.3,
      point.padding = 0.2,
      min.segment.length = 0,
      max.overlaps = Inf
    ) +
    geom_vline(xintercept = pooled, linetype = 2) +
    geom_line(data = funnel_lines, aes(x = left, y = sei), linetype = 3, inherit.aes = FALSE) +
    geom_line(data = funnel_lines, aes(x = right, y = sei), linetype = 3, inherit.aes = FALSE) +
    scale_y_reverse() +
    labs(
      title = "Funnel plot by study",
      subtitle = "One pooled SMD per study (aggregated across cytokines)",
      x = "Standardized Mean Difference (study-level pooled SMD)",
      y = "Standard Error"
    ) +
    theme_bw()
}

p_study_funnel <- plot_funnel_study_gg(seric_tables_pg2)
print(p_study_funnel)

ggsave("vh_studys_funnel.tiff", plot = p_study_funnel, width = 4, height = 3, dpi = 600)

# FunnelPlot HCC ----------------------------------------------------------
# Tables

df_funnel <- data.frame(
  Study = c("Steel et al., 2007", "Steel et al., 2018"),
  Year = c(2007, 2018),
  N = c(101, 294),
  EffectMeasure = c("HR", "HR"),
  Comparison = c("CES-D >=16 vs <16", "Depression at diagnosis"),
  Estimate = c(1.91, 1.036),
  CI_low = c(1.069, 1.009),
  CI_high = c(3.422, 1.063),
  stringsAsFactors = FALSE
)

# log(HR)

df_funnel <- df_funnel %>%
  mutate(
    yi = log(Estimate),
    sei = (log(CI_high) - log(CI_low)) / (2 * 1.96),
    vi = sei^2
  )

m_hr <- rma.uni(
  yi = yi,
  vi = vi,
  method = "REML",
  data = df_funnel
)

pooled <- as.numeric(m_hr$b)

se_seq <- seq(0, max(df_funnel$sei) * 1.1, length.out = 200)

funnel_lines <- data.frame(
  sei = se_seq,
  left = pooled - 1.96 * se_seq,
  right = pooled + 1.96 * se_seq
)

# FUNNEL PLOT in ggplot

p_hcc_study_funnel <- ggplot(df_funnel, aes(x = yi, y = sei)) +
  geom_point(size = 3, shape = 19, color = "black") +
  ggrepel::geom_text_repel(
    aes(label = Study),
    size = 3.5,
    seed = 123,
    box.padding = 0.3,
    point.padding = 0.2,
    min.segment.length = 0,
    max.overlaps = Inf
  ) +
  geom_vline(xintercept = pooled, linetype = 2) +
  geom_line(
    data = funnel_lines,
    aes(x = left, y = sei),
    linetype = 3,
    inherit.aes = FALSE
  ) +
  geom_line(
    data = funnel_lines,
    aes(x = right, y = sei),
    linetype = 3,
    inherit.aes = FALSE
  ) +
  scale_y_reverse() +
  labs(
    x = "Log Hazard Ratio",
    y = "Standard Error"
  ) +
  theme_bw(base_size = 12.5)

ggsave("hcc_studys_funnel.tiff", plot = p_hcc_study_funnel, width = 5, height = 3, dpi = 600)

#Funnel for cytokines
median_to_mean <- function(x) x
iqr_to_sd <- function(q1, q3) (q3 - q1) / 1.35

make_pair_data <- function(df, cytokine_name) {
  
  d <- df %>%
    mutate(
      Cytokine = str_trim(Cytokine),
      Cytokine = str_replace_all(Cytokine, "TNF-α", "TNFα"),
      Cytokine = str_replace_all(Cytokine, "^IIL-", "IL-"),
      Cytokine = str_replace_all(Cytokine, "^IFNy$", "IFNγ"),
      Q1c = pmin(Q1, Q3, na.rm = TRUE),
      Q3c = pmax(Q1, Q3, na.rm = TRUE)
    ) %>%
    filter(Cytokine == cytokine_name) %>%
    mutate(
      pair_key = case_when(
        Author == "Cunha, 2019" ~ paste(Author, Cytokine, "MDE_vs_Control", sep = " | "),
        Author == "Huckans, 2014" ~ paste(Author, Cytokine, "MDD_anxiety_PTSD", sep = " | "),
        Author == "Bahramabadi, 2018" & NPD_Type %in% c("MDD", "Control") ~ paste(Author, Cytokine, "MDD_vs_Control", sep = " | "),
        Author == "Bahramabadi, 2018" & NPD_Type %in% c("Anxiety", "Control") ~ paste(Author, Cytokine, "Anxiety_vs_Control", sep = " | "),
        Author == "Hilsabeck, 2010" ~ paste(Author, Cytokine, "MDD_vs_Control", sep = " | "),
        Author == "Abu Faddan, 2016" ~ paste(Author, Cytokine, "PoorCognition_G1_vs_G3", sep = " | "),
        TRUE ~ paste(Author, Cytokine, NPD_Type, sep = " | ")
      )
    )
  
  wide <- d %>%
    group_by(pair_key, Author, Cytokine) %>%
    summarise(
      n_G1   = dplyr::first(Samples[Group == "G1"]),
      med_G1 = dplyr::first(Median[Group == "G1"]),
      q1_G1  = dplyr::first(Q1c[Group == "G1"]),
      q3_G1  = dplyr::first(Q3c[Group == "G1"]),
      
      n_G2   = dplyr::first(Samples[Group == "G2"]),
      med_G2 = dplyr::first(Median[Group == "G2"]),
      q1_G2  = dplyr::first(Q1c[Group == "G2"]),
      q3_G2  = dplyr::first(Q3c[Group == "G2"]),
      
      n_G3   = dplyr::first(Samples[Group == "G3"]),
      med_G3 = dplyr::first(Median[Group == "G3"]),
      q1_G3  = dplyr::first(Q1c[Group == "G3"]),
      q3_G3  = dplyr::first(Q3c[Group == "G3"]),
      .groups = "drop"
    ) %>%
    mutate(
      comparator = case_when(
        !is.na(n_G2) ~ "G2",
        !is.na(n_G3) ~ "G3",
        TRUE ~ NA_character_
      ),
      n_c   = if_else(comparator == "G2", n_G2, n_G3),
      med_c = if_else(comparator == "G2", med_G2, med_G3),
      q1_c  = if_else(comparator == "G2", q1_G2, q1_G3),
      q3_c  = if_else(comparator == "G2", q3_G2, q3_G3)
    ) %>%
    filter(!is.na(n_G1), !is.na(n_c))
  
  wide <- wide %>%
    mutate(
      mean_G1 = median_to_mean(med_G1),
      sd_G1   = iqr_to_sd(q1_G1, q3_G1),
      mean_c  = median_to_mean(med_c),
      sd_c    = iqr_to_sd(q1_c, q3_c)
    ) %>%
    filter(
      is.finite(sd_G1), is.finite(sd_c),
      sd_G1 > 0, sd_c > 0,
      n_G1 > 1, n_c > 1
    )
  
  esc <- metafor::escalc(
    measure = "SMD",
    m1i = wide$mean_G1, sd1i = wide$sd_G1, n1i = wide$n_G1,
    m2i = wide$mean_c,  sd2i = wide$sd_c,  n2i = wide$n_c
  )
  
  wide$yi  <- esc$yi
  wide$vi  <- esc$vi
  wide$sei <- sqrt(esc$vi)
  
  wide
}

plot_funnel_gg <- function(df, cytokine_name) {
  
  d <- make_pair_data(df, cytokine_name)
  
  if (nrow(d) < 3) {
    message("Pouquíssimas comparações para ", cytokine_name, ". Funnel plot pouco informativo.")
  }
  
  m <- rma.uni(yi = yi, vi = vi, method = "REML", data = d)
  pooled <- as.numeric(m$b)
  
  se_seq <- seq(0, max(d$sei, na.rm = TRUE) * 1.1, length.out = 200)
  funnel_lines <- data.frame(
    sei = se_seq,
    left = pooled - 1.96 * se_seq,
    right = pooled + 1.96 * se_seq
  )
  
  ggplot(d, aes(x = yi, y = sei)) +
    geom_point(size = 2) +
    geom_vline(xintercept = pooled, linetype = 2) +
    geom_line(data = funnel_lines, aes(x = left, y = sei), linetype = 3, inherit.aes = FALSE) +
    geom_line(data = funnel_lines, aes(x = right, y = sei), linetype = 3, inherit.aes = FALSE) +
    scale_y_reverse() +
    labs(
      title = paste0("Funnel plot: ", cytokine_name),
      subtitle = "Effect size = SMD (G1 vs comparator); y-axis = SE",
      x = "Standardized Mean Difference (SMD)",
      y = "Standard Error"
    ) +
    theme_bw()
}

p_il6_funnel <- plot_funnel_gg(seric_tables_pg2, "IL-6")
print(p_il6_funnel)

p_tnf_funnel <- plot_funnel_gg(seric_tables_pg2, "TNFα")
print(p_tnf_funnel)

p_ifny_funnel <- plot_funnel_gg(seric_tables_pg2, "IFNγ")
print(p_ifny_funnel)

p_il8_funnel <- plot_funnel_gg(seric_tables_pg2, "IL-8")
print(p_il8_funnel)

ggsave("tnfa_funnel.tiff", plot = p_tnf_funnel, width = 4, height = 3, dpi = 600)
ggsave("il6_funnel.tiff", plot = p_il6_funnel, width = 4, height = 3, dpi = 600)
ggsave("il8_funnel.tiff", plot = p_il8_funnel, width = 4, height = 3, dpi = 600)
ggsave("ifny_funnel.tiff", plot = p_ifny_funnel, width = 4, height = 3, dpi = 600)

#For each cytokines
cytokines_to_run <- c("IL-6", "TNFα","IL-8", "IFNγ")  # ajuste
results <- lapply(cytokines_to_run, run_ordinal_meta)
names(results) <- cytokines_to_run
results

summary_table <- do.call(rbind, lapply(names(results), function(cyt){
  m <- results[[cyt]]$model
  b <- coef(m)
  se <- m$se
  z  <- b / se
  p  <- 2 * pnorm(abs(z), lower.tail = FALSE)
  
  data.frame(
    Cytokine = cyt,
    Intercept = b[1],
    Beta_Severity = b["Severity"],
    SE_Severity = se["Severity"],
    p_Severity = p["Severity"],
    k = nrow(results[[cyt]]$data)
  )
}))

summary_table

# Extract results
extract_mv <- function(res_obj, cyt){
  if (is.null(res_obj)) return(NULL)
  m <- res_obj[["model"]]
  
  data.frame(
    Cytokine = cyt,
    k = m$k,
    term = names(coef(m)),
    estimate = as.numeric(coef(m)),
    se = as.numeric(m$se),
    zval = as.numeric(coef(m) / m$se),
    pval = as.numeric(2 * pnorm(abs(coef(m) / m$se), lower.tail = FALSE)),
    ci.lb = as.numeric(m$ci.lb),
    ci.ub = as.numeric(m$ci.ub),
    row.names = NULL
  )
}

results_all <- dplyr::bind_rows(
  extract_mv(res_ifny, "IFNγ"),
  extract_mv(res_il6,  "IL-6"),
  extract_mv(res_tnf,  "TNFα"),
  extract_mv(res_il8,  "IL-8")
)

# Severity slope
sev_df <- results_all %>%
  filter(term == "Severity") %>%
  mutate(
    Cytokine_label = paste0(Cytokine, " (k=", k, ")")
  ) %>%
  arrange(estimate) %>%
  mutate(
    Cytokine_label = factor(Cytokine_label, levels = Cytokine_label)
  )

sev_df2 <- sev_df %>%
  mutate(sig = case_when(
    pval < 0.001 ~ "<0.001",
    pval < 0.01  ~ "<0.01",
    pval < 0.05  ~ "<0.05",
    pval < 0.10  ~ "<0.10",
    TRUE ~ "ns"
  ))

levels(sev_df2$Cytokine_label)

# Orders
sev_df2$Cytokine_label <- factor(
  sev_df2$Cytokine_label,
  levels = c(
    "IFNγ (k=2)",
    "IL-6 (k=11)",
    "TNFα (k=12)",
    "IL-8 (k=4)"
  )
)

p1 <- ggplot(sev_df2, aes(x = estimate, y = Cytokine_label)) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_errorbarh(aes(xmin = ci.lb, xmax = ci.ub), height = 0.2) +
  geom_point(aes(shape = sig), size = 2.5) +
  labs(
    title = "Severity slopes with significance categories",
    subtitle = "k = number of data points contributing to each cytokine model",
    x = "Change per step (pg/mL)",
    y = "Cytokine",
    shape = "p-value"
  ) +
  theme_bw() +
  theme(
    text = element_text(size = 16, color = "black")
  )


# Intercept
int_df <- results_all %>%
  filter(term == "intrcpt") %>%
  mutate(
    Cytokine_label = paste0(Cytokine, " (k=", k, ")")
  ) %>%
  arrange(estimate) %>%
  mutate(
    Cytokine_label = factor(Cytokine_label, levels = Cytokine_label)
  )

p2 <- ggplot(int_df, aes(x = estimate, y = Cytokine_label)) +
  geom_errorbarh(aes(xmin = ci.lb, xmax = ci.ub), height = 0.2) +
  geom_point(size = 2.5) +
  labs(
    title = "Estimated baseline level at Severity = 0 (G3 healthy controls)",
    subtitle = "k = number of data points contributing to each cytokine model",
    x = "Intercept (pg/mL)",
    y = "Cytokine"
  ) +
  theme_bw() +
  theme(
    text = element_text(size = 16, color = "black")
  )

#Saving figures
ggsave("p1_Severity_slope.tiff", plot = p1, width = 5, height = 3, dpi = 600)
ggsave("p2_healthy_intercept.tiff", plot = p2, width = 4, height = 3, dpi = 600)

#Saving tables
write.xlsx(sev_df2, "p1_Severity_slope.xlsx")
write.xlsx(int_df, "p2_healthy_intercept.xlsx")
write.xlsx(seric_tables_pg2, "funnel_and_forestplots.xlsx")

# Correlation Analysis ----------------------------------------------------
getwd()

setwd("/Users/adrielnobile/Documents/DataSets/Artigo 2 - Revisao/DataBases/ATUAL - HCC and Pshychoneuroimmunogy/Viral Hepatitis/Artigos Incluidos/")

correlation_tables <- read.xlsx("Incluidos/Correlation/Correlation.xlsx", sheet = 13)

#Table normalization

correlation_clean <- correlation_tables %>%
  dplyr::mutate(
    Metric = stringr::str_trim(Metric),
    Metric = tolower(Metric)
  ) %>%
  tidyr::pivot_wider(
    names_from = Metric,
    values_from = value,
    values_fn = dplyr::first
  ) %>%
  dplyr::rename(
    n = Samples
  ) %>%
  dplyr::mutate(
    study_id = paste(Author, Cytokine, NPD_Type, sep = " | "),
    r = as.numeric(r),
    p = as.numeric(p),
    n = as.numeric(n)
  ) %>%
  dplyr::select(
    study_id,
    Author,
    Virus,
    Correlation,
    NPD_Diagnosis,
    NPD_Type,
    Cytokine,
    r,
    p,
    n
  ) %>%
  dplyr::filter(!is.na(r), !is.na(n))

#Calculando fisher Z
correlation_meta <- correlation_clean %>%
  filter(
    is.finite(r),
    is.finite(n),
    n > 3
  ) %>%
  mutate(
    r_adj = pmin(pmax(r, -0.999999), 0.999999),
    z = atanh(r_adj),
    vi = 1 / (n - 3)
  )

#Metanalise by cytokines

run_corr_meta <- function(data, cytokine_name){
  
  df <- data %>%
    filter(Cytokine == cytokine_name)
  
  if(nrow(df) < 2){
    message("Not enough studies")
    return(NULL)
  }
  
  model <- rma(
    yi = z,
    vi = vi,
    method = "REML",
    data = df
  )
  
  return(list(
    model = model,
    data = df
  ))
}

#Metanalysis by cytokines
cytokines <- unique(correlation_meta$Cytokine)

corr_results <- lapply(cytokines, function(cyt){
  run_corr_meta(correlation_meta, cyt)
})

names(corr_results) <- cytokines

#Result extraction:
extract_corr <- function(res, cyt){
  
  if(is.null(res)) return(NULL)
  
  m <- res$model
  
  data.frame(
    Cytokine = cyt,
    k = m$k,
    z = as.numeric(m$b),
    ci.lb = m$ci.lb,
    ci.ub = m$ci.ub,
    p = m$pval
  )
}

summary_corr <- bind_rows(
  lapply(names(corr_results), function(cyt){
    extract_corr(corr_results[[cyt]], cyt)
  })
)

#Summary correlation
summary_corr <- summary_corr %>%
  mutate(
    r = tanh(z),
    r_ci_lb = tanh(ci.lb),
    r_ci_ub = tanh(ci.ub)
  )

#Forestplot
forest(corr_results[["IL-6"]]$model,
       slab = corr_results[["IL-6"]]$data$Author,
       xlab = "Correlation (Fisher z)")

#Heatmap
heatmap_data <- correlation_clean %>%
  group_by(Cytokine, NPD_Diagnosis, Author, Virus) %>%
  summarise(
    mean_r = mean(r, na.rm = TRUE),
    k = n(),
    .groups = "drop"
  )

# Heatmap
heatmap_data <- correlation_clean %>%
  group_by(Cytokine, NPD_Diagnosis, Author, Virus) %>%
  summarise(
    mean_r = mean(r, na.rm = TRUE),
    k = n(),
    p_min = min(p, na.rm = TRUE),                  # opcional: guardar o menor p do grupo
    sig = any(p < 0.05, na.rm = TRUE),            # TRUE/FALSE para desenhar "*"
    .groups = "drop"
  )

# Identification for columns
heatmap_data2 <- heatmap_data %>%
  mutate(
    ColID = paste(Author, Virus, NPD_Diagnosis, sep = " | ")
  )

# correlation (r) for matrix matriz

heatmap_matrix2 <- heatmap_data2 %>%
  select(Cytokine, ColID, mean_r) %>%
  pivot_wider(
    names_from = ColID,
    values_from = mean_r,
    values_fn = mean
  ) %>%
  as.data.frame()

rownames(heatmap_matrix2) <- heatmap_matrix2$Cytokine
heatmap_matrix2 <- heatmap_matrix2[, -1, drop = FALSE]

mat <- as.matrix(heatmap_matrix2)
mode(mat) <- "numeric"

# Puting  significance acording to matrix
sig_matrix2 <- heatmap_data2 %>%
  select(Cytokine, ColID, sig) %>%
  pivot_wider(
    names_from = ColID,
    values_from = sig,
    values_fn = \(x) any(x, na.rm = TRUE)
  ) %>%
  as.data.frame()

rownames(sig_matrix2) <- sig_matrix2$Cytokine
sig_matrix2 <- sig_matrix2[, -1, drop = FALSE]

sig_mat <- as.matrix(sig_matrix2)
mode(sig_mat) <- "logical"

# remove NA
mat <- mat[rowSums(!is.na(mat)) > 0, , drop = FALSE]
mat <- mat[, colSums(!is.na(mat)) > 0, drop = FALSE]

# align significance with data
sig_mat <- sig_mat[rownames(mat), colnames(mat), drop = FALSE]

# Metadata

col_info <- data.frame(
  ColID = colnames(mat),
  stringsAsFactors = FALSE
)

parts <- strsplit(col_info$ColID, " \\| ")

col_info$Author <- vapply(parts, `[`, character(1), 1)
col_info$Virus  <- vapply(parts, `[`, character(1), 2)
col_info$NPD    <- vapply(parts, `[`, character(1), 3)

desired_npd_order <- c(
  "Depression",
  "Anxiety",
  "Personality",
  "Cognition",
  "Fatigue",
  "Mental Health",
  "Physical Health",
  "Work Productivity"
)

col_info$NPD <- factor(col_info$NPD, levels = desired_npd_order)

# definig Virus groups
known_virus <- c("HCV+", "HCV-", "HCV+ Treat")
col_info$Virus <- ifelse(col_info$Virus %in% known_virus, col_info$Virus, "Other")
col_info$Virus <- factor(col_info$Virus, levels = c("HCV+", "HCV-", "HCV+ Treat", "Other"))

col_info <- col_info %>%
  arrange(NPD, Virus, Author)

mat <- mat[, col_info$ColID, drop = FALSE]
sig_mat <- sig_mat[, col_info$ColID, drop = FALSE]
col_info <- col_info[match(colnames(mat), col_info$ColID), , drop = FALSE]

# Colours

col_fun <- colorRamp2(
  c(-0.5, 0, 0.5),
  c("#2166AC", "white", "#B2182B")
)

npd_colors <- c(
  "Depression" = "#161212FF",
  "Anxiety" = "#3D1B28FF",
  "Personality" = "#64243EFF",
  "Cognition" = "#912534FF",
  "Fatigue" = "#BF2729FF",
  "Mental Health" = "#D9402AFF",
  "Physical Health" = "#F4A464FF",
  "Work Productivity" = "#FFEC9DFF"
)

virus_colors <- c(
  "HCV+" = "#AF3E3E",
  "HCV-" = "#2166AC",
  "HCV+ Treat" = "#B7B7B7",
  "Other" = "#999999"
)

author_levels <- unique(col_info$Author)

author_colors <- c(
  "Avila, 2018" = "#C2CEAAFF",
  "Radkowski M, 2023" = "#442327FF",
  "Pawlowski, 2014" = "#C0BC98FF",
  "Abu Faddan, 2014" = "#A6885DFF",
  "Loftis JM, 2008" = "#8A3230FF",
  "Hilsabeck, 2010" = "#973B2BFF"
)

missing_authors <- setdiff(author_levels, names(author_colors))
if (length(missing_authors) > 0) {
  extra_cols <- structure(
    circlize::rand_color(length(missing_authors)),
    names = missing_authors
  )
  author_colors <- c(author_colors, extra_cols)
}

#Top annotations
top_ha <- HeatmapAnnotation(
  Domain = col_info$NPD,
  Virus  = col_info$Virus,
  Author = col_info$Author,
  col = list(
    Domain = npd_colors,
    Virus = virus_colors,
    Author = author_colors
  ),
  annotation_name_side = "left",
  annotation_name_gp = gpar(fontsize = 11, fontface = "bold"),
  simple_anno_size = unit(0.4, "cm"),
  annotation_legend_param = list(
    Domain = list(
      title_gp = gpar(fontsize = 12),
      labels_gp = gpar(fontsize = 10)
    ),
    Virus = list(
      title_gp = gpar(fontsize = 12),
      labels_gp = gpar(fontsize = 10)
    ),
    Author = list(
      title_gp = gpar(fontsize = 12),
      labels_gp = gpar(fontsize = 8)
    )
  )
)

# Clusterin for cytokines
cluster_with_na <- function(m) {
  m2 <- m
  m2[is.na(m2)] <- 0
  hclust(dist(m2, method = "euclidean"), method = "ward.D2")
}

# 7) Heatmap with "*" for p < 0.05

ht <- Heatmap(
  mat,
  name = "Correlation (r)",
  col = col_fun,
  na_col = "grey95",
  
  top_annotation = top_ha,
  column_split = col_info$NPD,
  
  cluster_rows = cluster_with_na,
  cluster_columns = FALSE,
  
  show_row_dend = TRUE,
  row_dend_side = "left",
  
  show_row_names = TRUE,
  row_names_side = "left",
  row_names_gp = gpar(fontsize = 9, fontface = "bold"),
  
  show_column_names = FALSE,
  
  rect_gp = gpar(col = "grey85", lwd = 0.4),
  
  row_title_gp = gpar(fontsize = 11, fontface = "bold"),
  column_title_gp = gpar(fontsize = 11, fontface = "bold"),
  
  row_gap = unit(2, "mm"),
  column_gap = unit(2, "mm"),
  
  heatmap_legend_param = list(
    title = "Correlation (r)",
    at = c(-0.5, -0.25, 0, 0.25, 0.5),
    title_gp = gpar(fontsize = 12),
    labels_gp = gpar(fontsize = 10)
  ),
  
  cell_fun = function(j, i, x, y, width, height, fill) {
    if (!is.na(sig_mat[i, j]) && sig_mat[i, j]) {
      grid.text(
        "*",
        x = x, y = y,
        gp = gpar(fontsize = 10, fontface = "bold", col = "black")
      )
    }
  }
)

tiff(
  filename = "heatmap_cytokine_correlation.tiff",
  width = 220,      # largura em mm (ex: figura de 1 coluna)
  height = 220,     # altura em mm (ajuste conforme nº de palavras)
  units = "mm",
  res = 600        # DPI (300 ou 600)
)
draw(
  ht,
  merge_legend = FALSE,
  heatmap_legend_side = "right",
  annotation_legend_side = "right"
)
dev.off()

# Heatmap with only "IL-6", "IL-8", "TNF-α", "IFN-γ" cytokines ------------------------------------------------------

heatmap_filtered <- heatmap_data %>%
  filter(Cytokine %in% c("IL-6", "IL-8", "TNF-α", "IFN-γ"))

# Identification by columns
heatmap_data2 <- heatmap_filtered %>%
  mutate(
    ColID = paste(Author, Virus, NPD_Diagnosis, sep = " | ")
  )

heatmap_matrix2 <- heatmap_data2 %>%
  select(Cytokine, ColID, mean_r) %>%
  pivot_wider(
    names_from = ColID,
    values_from = mean_r,
    values_fn = mean
  ) %>%
  as.data.frame()

rownames(heatmap_matrix2) <- heatmap_matrix2$Cytokine
heatmap_matrix2 <- heatmap_matrix2[, -1, drop = FALSE]

mat <- as.matrix(heatmap_matrix2)
mode(mat) <- "numeric"

sig_matrix2 <- heatmap_data2 %>%
  select(Cytokine, ColID, sig) %>%
  pivot_wider(
    names_from = ColID,
    values_from = sig,
    values_fn = \(x) any(x, na.rm = TRUE)
  ) %>%
  as.data.frame()

rownames(sig_matrix2) <- sig_matrix2$Cytokine
sig_matrix2 <- sig_matrix2[, -1, drop = FALSE]

sig_mat <- as.matrix(sig_matrix2)
mode(sig_mat) <- "logical"

mat <- mat[rowSums(!is.na(mat)) > 0, , drop = FALSE]
mat <- mat[, colSums(!is.na(mat)) > 0, drop = FALSE]

sig_mat <- sig_mat[rownames(mat), colnames(mat), drop = FALSE]

col_info <- data.frame(
  ColID = colnames(mat),
  stringsAsFactors = FALSE
)

parts <- strsplit(col_info$ColID, " \\| ")

col_info$Author <- vapply(parts, `[`, character(1), 1)
col_info$Virus  <- vapply(parts, `[`, character(1), 2)
col_info$NPD    <- vapply(parts, `[`, character(1), 3)

desired_npd_order <- c(
  "Depression",
  "Anxiety",
  "Personality",
  "Cognition",
  "Fatigue",
  "Mental Health",
  "Physical Health",
  "Work Productivity"
)

col_info$NPD <- factor(col_info$NPD, levels = desired_npd_order)

# padronizar Virus para evitar erro de legenda
known_virus <- c("HCV+", "HCV-", "HCV+ Treat")
col_info$Virus <- ifelse(col_info$Virus %in% known_virus, col_info$Virus, "Other")
col_info$Virus <- factor(col_info$Virus, levels = c("HCV+", "HCV-", "HCV+ Treat", "Other"))

col_info <- col_info %>%
  arrange(NPD, Virus, Author)

mat <- mat[, col_info$ColID, drop = FALSE]
sig_mat <- sig_mat[, col_info$ColID, drop = FALSE]
col_info <- col_info[match(colnames(mat), col_info$ColID), , drop = FALSE]

col_fun <- colorRamp2(
  c(-0.5, 0, 0.5),
  c("#2166AC", "white", "#B2182B")
)

npd_colors <- c(
  "Depression" = "#161212FF",
  "Anxiety" = "#3D1B28FF",
  "Personality" = "#64243EFF",
  "Cognition" = "#912534FF",
  "Fatigue" = "#BF2729FF",
  "Mental Health" = "#D9402AFF",
  "Physical Health" = "#F4A464FF",
  "Work Productivity" = "#FFEC9DFF"
)

virus_colors <- c(
  "HCV+" = "#AF3E3E",
  "HCV-" = "#2166AC",
  "HCV+ Treat" = "#B7B7B7",
  "Other" = "#999999"
)

author_levels <- unique(col_info$Author)

author_colors <- c(
  "Avila, 2018" = "#C2CEAAFF",
  "Radkowski M, 2023" = "#442327FF",
  "Pawlowski, 2014" = "#C0BC98FF",
  "Abu Faddan, 2014" = "#A6885DFF",
  "Loftis JM, 2008" = "#8A3230FF",
  "Hilsabeck, 2010" = "#973B2BFF"
)

missing_authors <- setdiff(author_levels, names(author_colors))
if (length(missing_authors) > 0) {
  extra_cols <- structure(
    circlize::rand_color(length(missing_authors)),
    names = missing_authors
  )
  author_colors <- c(author_colors, extra_cols)
}

top_ha <- HeatmapAnnotation(
  Domain = col_info$NPD,
  Virus  = col_info$Virus,
  Author = col_info$Author,
  col = list(
    Domain = npd_colors,
    Virus = virus_colors,
    Author = author_colors
  ),
  annotation_name_side = "left",
  annotation_name_gp = gpar(fontsize = 11, fontface = "bold"),
  simple_anno_size = unit(0.4, "cm"),
  annotation_legend_param = list(
    Domain = list(
      title_gp = gpar(fontsize = 12),
      labels_gp = gpar(fontsize = 10)
    ),
    Virus = list(
      title_gp = gpar(fontsize = 12),
      labels_gp = gpar(fontsize = 10)
    ),
    Author = list(
      title_gp = gpar(fontsize = 12),
      labels_gp = gpar(fontsize = 8)
    )
  )
)

cluster_with_na <- function(m) {
  m2 <- m
  m2[is.na(m2)] <- 0
  hclust(dist(m2, method = "euclidean"), method = "ward.D2")
}

ht <- Heatmap(
  mat,
  name = "Correlation (r)",
  col = col_fun,
  na_col = "grey95",
  
  top_annotation = top_ha,
  
  # split das colunas por NPD
  column_split = col_info$NPD,
  
  cluster_rows = cluster_with_na,
  cluster_columns = FALSE,
  
  show_row_dend = TRUE,
  row_dend_side = "left",
  
  show_row_names = TRUE,
  row_names_side = "left",
  row_names_gp = gpar(fontsize = 9, fontface = "bold"),
  
  show_column_names = FALSE,
  
  rect_gp = gpar(col = "grey85", lwd = 0.4),
  
  row_title_gp = gpar(fontsize = 11, fontface = "bold"),
  column_title_gp = gpar(fontsize = 11, fontface = "bold"),
  
  row_gap = unit(2, "mm"),
  column_gap = unit(2, "mm"),
  
  heatmap_legend_param = list(
    title = "Correlation (r)",
    at = c(-0.5, -0.25, 0, 0.25, 0.5),
    title_gp = gpar(fontsize = 12),
    labels_gp = gpar(fontsize = 10)
  ),
  
  cell_fun = function(j, i, x, y, width, height, fill) {
    if (!is.na(sig_mat[i, j]) && sig_mat[i, j]) {
      grid.text(
        "*",
        x = x, y = y,
        gp = gpar(fontsize = 10, fontface = "bold", col = "black")
      )
    }
  }
)

tiff(
  filename = "heatmap_filtered_cytokine_correlation.tiff",
  width = 220,
  height = 40,
  units = "mm",
  res = 600
)

draw(
  ht,
  merge_legend = FALSE,
  heatmap_legend_side = "right",
  annotation_legend_side = "right"
)

dev.off()


# Metanalysis for Biochemical markers --------------------------------------
setwd("/Users/adrielnobile/Documents/DataSets/Artigo 2 - Revisao/DataBases/ATUAL - HCC and Pshychoneuroimmunogy/Viral Hepatitis/Artigos Incluidos/")

bioc_tables <- read.xlsx("Incluidos/Concentracao Serica/CSerica.xlsx", sheet = 13)

# Turning comparable

clean_num <- function(x) {
  x %>%
    str_replace_all(",", ".") %>%         # vírgula decimal -> ponto
    str_replace_all("—|–|−", "-") %>%     # padronizar traços
    str_squish()
}

parse_median_iqr <- function(x) {
  x2 <- clean_num(x)
  
  # 4.2 (3.9-4.4)
  m <- str_match(
    x2,
    "^\\s*([-+]?[0-9]*\\.?[0-9]+)\\s*\\(\\s*([-+]?[0-9]*\\.?[0-9]+)\\s*-\\s*([-+]?[0-9]*\\.?[0-9]+)\\s*\\)\\s*$"
  )
  
  tibble(
    median = suppressWarnings(as.numeric(m[, 2])),
    q1     = suppressWarnings(as.numeric(m[, 3])),
    q3     = suppressWarnings(as.numeric(m[, 4]))
  )
}

parse_mean_sd <- function(x) {
  x2 <- clean_num(x)
  
  # 4.2 ± 0.5 ; 4.2+/-0.5
  m <- str_match(
    x2,
    "^\\s*([-+]?[0-9]*\\.?[0-9]+)\\s*(?:±|\\+/-)\\s*([-+]?[0-9]*\\.?[0-9]+)\\s*$"
  )
  
  tibble(
    mean_raw = suppressWarnings(as.numeric(m[, 2])),
    sd_raw   = suppressWarnings(as.numeric(m[, 3]))
  )
}

median_iqr_to_mean_sd <- function(median, q1, q3) {
  tibble(
    mean_est = (q1 + median + q3) / 3,
    sd_est   = (q3 - q1) / 1.35
  )
}

bioc_tables_std <- bioc_tables %>%
  mutate(
    Statistic_Format = str_squish(Statistic_Format),
    Values = str_squish(Values)
  ) %>%
  bind_cols(
    parse_median_iqr(.$Values),
    parse_mean_sd(.$Values)
  ) %>%
  mutate(
    is_median_iqr = str_detect(Statistic_Format, regex("^Median", ignore_case = TRUE)),
    is_mean_sd    = str_detect(Statistic_Format, regex("^Mean\\s*[±+]", ignore_case = TRUE)) |
      str_detect(Statistic_Format, regex("^Mean\\s*\\+/-", ignore_case = TRUE)) |
      str_detect(Statistic_Format, regex("^Mean\\s*±\\s*SD$", ignore_case = TRUE)) |
      str_detect(Statistic_Format, regex("^Mean\\s*\\+/-\\s*SD$", ignore_case = TRUE)) |
      str_detect(Statistic_Format, regex("^Mean\\s*SD$", ignore_case = TRUE))
  ) %>%
  bind_cols(
    median_iqr_to_mean_sd(
      median = .$median,
      q1 = .$q1,
      q3 = .$q3
    )
  ) %>%
  mutate(
    mean_est = case_when(
      is_mean_sd ~ mean_raw,
      is_median_iqr ~ mean_est,
      TRUE ~ NA_real_
    ),
    sd_est = case_when(
      is_mean_sd ~ sd_raw,
      is_median_iqr ~ sd_est,
      TRUE ~ NA_real_
    )
  ) %>%
  select(
    Category, Variable, Statistic_Format, Values,
    Group, Unit, Sample_Size, NPD, Virus, p_value, Author,
    median, q1, q3, mean_est, sd_est
  )

# Padronizations
bioc_tables_std2 <- bioc_tables_std %>%
  mutate(
    Unit = str_trim(Unit),
    Unit = str_replace_all(Unit, fixed("(U/L)"), "U/L"),
    Unit = str_replace_all(Unit, fixed("(g/dL)"), "g/dL"),
    Unit = str_replace_all(Unit, fixed("(ng/L)"), "ng/L"),
    
    Variable = str_trim(Variable),
    Variable = str_replace_all(Variable, "^Serum Albumin$", "Albumin"),
    Variable = str_replace_all(Variable, "^Total Bilirubin$", "Bilirubin"),
    Variable = str_replace_all(Variable, "^Serum Ferritin$", "Ferritin"),
    Variable = str_replace_all(Variable, "^Serum Creatinine$", "Creatinine")
  )

# Function median, q1, q3
#mean sd
#log-normal
mean_sd_to_lognorm_quartiles <- function(mean, sd) {
  out <- tibble(
    median_est = rep(NA_real_, length(mean)),
    q1_est     = rep(NA_real_, length(mean)),
    q3_est     = rep(NA_real_, length(mean))
  )
  
  ok <- is.finite(mean) & is.finite(sd) & mean > 0 & sd > 0
  
  mu_log <- log((mean[ok]^2) / sqrt(sd[ok]^2 + mean[ok]^2))
  sd_log <- sqrt(log(1 + (sd[ok]^2 / mean[ok]^2)))
  
  out$median_est[ok] <- exp(mu_log)
  out$q1_est[ok]     <- exp(mu_log - 0.67449 * sd_log)
  out$q3_est[ok]     <- exp(mu_log + 0.67449 * sd_log)
  
  out
}

# proximity
mean_sd_to_normal_quartiles <- function(mean, sd) {
  tibble(
    median_est = mean,
    q1_est     = mean - 0.67449 * sd,
    q3_est     = mean + 0.67449 * sd
  )
}

# edian/q1/q3 for Mean ± SD studys
#    strategy:
#    - if median/q1/q3, remains
#    - if not, log-normal stimative
lognorm_q <- mean_sd_to_lognorm_quartiles(
  bioc_tables_std2$mean_est,
  bioc_tables_std2$sd_est
)

normal_q <- mean_sd_to_normal_quartiles(
  bioc_tables_std2$mean_est,
  bioc_tables_std2$sd_est
)

bioc_tables_std3 <- bioc_tables_std2 %>%
  bind_cols(
    lognorm_median = lognorm_q$median_est,
    lognorm_q1     = lognorm_q$q1_est,
    lognorm_q3     = lognorm_q$q3_est,
    normal_median  = normal_q$median_est,
    normal_q1      = normal_q$q1_est,
    normal_q3      = normal_q$q3_est
  ) %>%
  mutate(
    median = case_when(
      !is.na(median) ~ median,
      Statistic_Format == "Mean ± SD" ~ lognorm_median,
      TRUE ~ median
    ),
    q1 = case_when(
      !is.na(q1) ~ q1,
      Statistic_Format == "Mean ± SD" ~ lognorm_q1,
      TRUE ~ q1
    ),
    q3 = case_when(
      !is.na(q3) ~ q3,
      Statistic_Format == "Mean ± SD" ~ lognorm_q3,
      TRUE ~ q3
    )
  ) %>%
  select(
    Category, Variable, Statistic_Format, Values,
    Group, Unit, Sample_Size, NPD, Virus, p_value, Author,
    median, q1, q3, mean_est, sd_est
  )

unique(bioc_tables_std3$Unit)

# Prepare a comparable baseline for meta-analysis
# comparability will be by SMD, not by physical unit.
bioc_twoarm <- bioc_tables_std3 %>%
  filter(Group %in% c("G1", "G2")) %>%
  group_by(Author, Variable, Unit, Virus) %>%
  summarise(
    n1  = dplyr::first(Sample_Size[Group == "G1"]),
    m1  = dplyr::first(mean_est[Group == "G1"]),
    sd1 = dplyr::first(sd_est[Group == "G1"]),
    
    n2  = dplyr::first(Sample_Size[Group == "G2"]),
    m2  = dplyr::first(mean_est[Group == "G2"]),
    sd2 = dplyr::first(sd_est[Group == "G2"]),
    
    NPD_G1 = dplyr::first(NPD[Group == "G1"]),
    NPD_G2 = dplyr::first(NPD[Group == "G2"]),
    .groups = "drop"
  ) %>%
  filter(
    !is.na(n1), !is.na(n2),
    is.finite(m1), is.finite(m2),
    is.finite(sd1), is.finite(sd2),
    n1 > 1, n2 > 1,
    sd1 > 0, sd2 > 0
  )

# SMD for each variable
bioc_es <- escalc(
  measure = "SMD",
  m1i = m1, sd1i = sd1, n1i = n1,
  m2i = m2, sd2i = sd2, n2i = n2,
  data = bioc_twoarm
)

# meta-analysis by variable

run_bioc_meta <- function(var_name) {
  d <- bioc_es %>% filter(Variable == var_name)
  
  if (nrow(d) == 0) {
    message("Sem dados para ", var_name)
    return(NULL)
  }
  
  if (nrow(d) == 1) {
    message("Apenas 1 estudo para ", var_name, ". Retornando o efeito individual, sem meta-análise.")
    return(list(data = d, model = NULL))
  }
  
  m <- rma.uni(yi, vi, data = d, method = "REML")
  list(data = d, model = m)
}

res_alt <- run_bioc_meta("ALT")
res_ast <- run_bioc_meta("AST")
res_albumin <- run_bioc_meta("Albumin")

#Comparasion
all_effects <- bind_rows(
  res_alt$data,
  res_ast$data,
  res_albumin$data
)

all_effects %>%
  mutate(
    se = sqrt(vi),
    ci.lb = yi - 1.96*se,
    ci.ub = yi + 1.96*se
  ) %>%
  ggplot(aes(x = yi, y = Variable)) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_errorbarh(aes(xmin = ci.lb, xmax = ci.ub), height=.2) +
  geom_point(size = 3) +
  labs(
    x = "Hedges g (G1 vs G2)",
    y = NULL
  ) +
  theme_minimal()

# Function to extract individual effect

get_single_effect <- function(var_name, data_es) {
  
  d <- data_es %>%
    filter(Variable == var_name)
  
  if (nrow(d) == 0) {
    message("Sem dados para ", var_name)
    return(NULL)
  }
  
  d %>%
    mutate(
      se = sqrt(vi),
      ci.lb = yi - 1.96 * se,
      ci.ub = yi + 1.96 * se,
      effect_label = sprintf("%.2f [%.2f, %.2f]", yi, ci.lb, ci.ub)
    )
}

# Apply to variables (biochimical markers)
eff_alt <- get_single_effect("ALT", bioc_es)
eff_ast <- get_single_effect("AST", bioc_es)
eff_albumin <- get_single_effect("Albumin", bioc_es)

# join
single_effects <- bind_rows(
  eff_alt,
  eff_ast,
  eff_albumin
)

print(single_effects)


# Forest plot without pooling

forest_single_bioc <- function(df_effects, title = "Biochemical markers: individual effect sizes") {
  
  plot_df <- df_effects %>%
    mutate(
      Study = paste(Author, Virus, sep = " | "),
      row_id = rev(seq_len(n()))
    )
  
  ggplot(plot_df, aes(y = row_id, x = yi)) +
    geom_vline(xintercept = 0, linetype = 2, linewidth = 0.5) +
    
    geom_segment(
      aes(x = ci.lb, xend = ci.ub, yend = row_id),
      linewidth = 0.6,
      color = "grey30"
    ) +
    
    geom_point(size = 3, shape = 15, color = "grey30") +
    
    geom_text(
      aes(x = min(ci.lb, na.rm = TRUE) - 0.8, label = Variable),
      hjust = 0,
      size = 4,
      fontface = "bold"
    ) +
    
    geom_text(
      aes(x = max(ci.ub, na.rm = TRUE) + 0.6, label = effect_label),
      hjust = 1,
      size = 3.8
    ) +
    
    scale_y_continuous(NULL, breaks = NULL) +
    scale_x_continuous(
      name = "Hedges g (G1 vs G2)",
      limits = c(min(plot_df$ci.lb, na.rm = TRUE) - 1.2,
                 max(plot_df$ci.ub, na.rm = TRUE) + 1.2)
    ) +
    
    labs(title = title) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text.y = element_blank(),
      plot.title = element_text(face = "bold", hjust = 0.5)
    )
}

p_bioc_single <- forest_single_bioc(single_effects)
print(p_bioc_single)

ggsave("biochemical_single_effects_forest.pdf", plot = p_bioc_single, width = 10, height = 4)

# Single-Arms ForestPlot --------------------------------------------------
bioc_tables <- read.xlsx("Incluidos/Concentracao Serica/CSerica.xlsx", sheet = 13)

clean_num <- function(x) {
  x %>%
    str_replace_all(",", ".") %>%
    str_replace_all("—|–|−", "-") %>%
    str_squish()
}

parse_median_iqr <- function(x) {
  x2 <- clean_num(x)
  m <- str_match(
    x2,
    "^\\s*([-+]?[0-9]*\\.?[0-9]+)\\s*\\(\\s*([-+]?[0-9]*\\.?[0-9]+)\\s*-\\s*([-+]?[0-9]*\\.?[0-9]+)\\s*\\)\\s*$"
  )
  tibble(
    median = suppressWarnings(as.numeric(m[, 2])),
    q1     = suppressWarnings(as.numeric(m[, 3])),
    q3     = suppressWarnings(as.numeric(m[, 4]))
  )
}

parse_mean_sd <- function(x) {
  x2 <- clean_num(x)
  m <- str_match(
    x2,
    "^\\s*([-+]?[0-9]*\\.?[0-9]+)\\s*(?:±|\\+/-)\\s*([-+]?[0-9]*\\.?[0-9]+)\\s*$"
  )
  tibble(
    mean_raw = suppressWarnings(as.numeric(m[, 2])),
    sd_raw   = suppressWarnings(as.numeric(m[, 3]))
  )
}

mean_sd_to_lognorm_quartiles <- function(mean, sd) {
  out <- tibble(
    median_est = rep(NA_real_, length(mean)),
    q1_est     = rep(NA_real_, length(mean)),
    q3_est     = rep(NA_real_, length(mean))
  )
  
  ok <- is.finite(mean) & is.finite(sd) & mean > 0 & sd > 0
  
  mu_log <- log((mean[ok]^2) / sqrt(sd[ok]^2 + mean[ok]^2))
  sd_log <- sqrt(log(1 + (sd[ok]^2 / mean[ok]^2)))
  
  out$median_est[ok] <- exp(mu_log)
  out$q1_est[ok]     <- exp(mu_log - 0.67449 * sd_log)
  out$q3_est[ok]     <- exp(mu_log + 0.67449 * sd_log)
  
  out
}

bioc_tables_std <- bioc_tables %>%
  mutate(
    Statistic_Format = str_squish(Statistic_Format),
    Values = str_squish(Values),
    Unit = str_trim(Unit),
    Unit = str_replace_all(Unit, fixed("(U/L)"), "U/L"),
    Unit = str_replace_all(Unit, fixed("(g/dL)"), "g/dL"),
    Unit = str_replace_all(Unit, fixed("(ng/L)"), "ng/L"),
    Variable = str_trim(Variable),
    Variable = str_replace_all(Variable, "^Serum Albumin$", "Albumin"),
    Variable = str_replace_all(Variable, "^Total Bilirubin$", "Bilirubin"),
    Variable = str_replace_all(Variable, "^Serum Ferritin$", "Ferritin"),
    Variable = str_replace_all(Variable, "^Serum Creatinine$", "Creatinine")
  ) %>%
  bind_cols(
    parse_median_iqr(.$Values),
    parse_mean_sd(.$Values)
  ) %>%
  mutate(
    is_median_iqr = str_detect(Statistic_Format, regex("^Median", ignore_case = TRUE)),
    is_mean_sd    = str_detect(Statistic_Format, regex("^Mean", ignore_case = TRUE))
  )

# quartis log-normalization
lognorm_q <- mean_sd_to_lognorm_quartiles(
  bioc_tables_std$mean_raw,
  bioc_tables_std$sd_raw
)

bioc_tables_std <- bioc_tables_std %>%
  bind_cols(
    lognorm_median = lognorm_q$median_est,
    lognorm_q1     = lognorm_q$q1_est,
    lognorm_q3     = lognorm_q$q3_est
  ) %>%
  mutate(
    median = case_when(
      !is.na(median) ~ median,
      is_mean_sd ~ lognorm_median,
      TRUE ~ median
    ),
    q1 = case_when(
      !is.na(q1) ~ q1,
      is_mean_sd ~ lognorm_q1,
      TRUE ~ q1
    ),
    q3 = case_when(
      !is.na(q3) ~ q3,
      is_mean_sd ~ lognorm_q3,
      TRUE ~ q3
    ),
    mean_est = case_when(
      is_mean_sd ~ mean_raw,
      is_median_iqr ~ (q1 + median + q3) / 3,
      TRUE ~ NA_real_
    ),
    sd_est = case_when(
      is_mean_sd ~ sd_raw,
      is_median_iqr ~ (q3 - q1) / 1.35,
      TRUE ~ NA_real_
    )
  ) %>%
  select(
    Category, Variable, Statistic_Format, Values,
    Group, Unit, Sample_Size, NPD, Virus, p_value, Author,
    median, q1, q3, mean_est, sd_est
  )

#  AST, ALT e Albumin
dat_bioc <- bioc_tables_std %>%
  mutate(
    Variable = str_trim(Variable),
    
    Severity = case_when(
      Group == "G3" ~ 0,
      Group == "G2" ~ 1,
      Group == "G1" ~ 2,
      TRUE ~ NA_real_
    ),
    
    q1c = pmin(q1, q3, na.rm = TRUE),
    q3c = pmax(q1, q3, na.rm = TRUE),
    
    mean_approx = mean_est,
    sd_approx   = sd_est,
    vi = (sd_approx^2) / Sample_Size,
    
    Study_ID = paste(Author, Virus, NPD, Variable, sep = " | ")
  ) %>%
  filter(
    Variable %in% c("AST", "ALT", "Albumin"),
    !is.na(Severity),
    Sample_Size > 1,
    is.finite(mean_approx),
    is.finite(sd_approx),
    is.finite(vi),
    sd_approx > 0,
    vi > 0
  )

dat_bioc %>% count(Variable) %>% arrange(desc(n))

# Robust function for running ordinal meta-regression
run_ordinal_bioc <- function(var_name) {
  d <- dat_bioc %>% filter(Variable == var_name)
  
  if (nrow(d) <= 1) {
    message("Sem dados suficientes para ", var_name, " (n = ", nrow(d), "). Retornando NULL.")
    return(NULL)
  }
  
  if (nrow(d) < 6) {
    message("Poucos dados para ", var_name, " (n = ", nrow(d), "). Interpretação fraca.")
  }
  
  m <- rma.mv(
    yi = mean_approx,
    V  = vi,
    mods = ~ Severity,
    random = ~ 1 | Study_ID,
    data = d,
    method = "REML"
  )
  
  list(data = d, model = m)
}

res_ast <- run_ordinal_bioc("AST")
if (!is.null(res_ast)) summary(res_ast$model)

res_alt <- run_ordinal_bioc("ALT")
if (!is.null(res_alt)) summary(res_alt$model)

res_albumin <- run_ordinal_bioc("Albumin")
if (!is.null(res_albumin)) summary(res_albumin$model)

# Forest plot single-arm
forest_singlearm_gg2 <- function(res_obj, var_name,
                                 forest_min = -50,
                                 forest_max = 150,
                                 ref_line = 0) {
  
  library(dplyr)
  library(ggplot2)
  library(metafor)
  
  d <- res_obj$data %>%
    mutate(
      Group = case_when(
        Severity == 0 ~ "G3",
        Severity == 1 ~ "G2",
        Severity == 2 ~ "G1",
        TRUE ~ NA_character_
      ),
      Group = factor(Group, levels = c("G3", "G2", "G1")),
      Study = Author,
      ci.lb = mean_approx - 1.96 * sqrt(vi),
      ci.ub = mean_approx + 1.96 * sqrt(vi)
    ) %>%
    arrange(Group, Author, Virus)
  
  m_pool <- metafor::rma.uni(
    yi = mean_approx,
    vi = vi,
    method = "REML",
    data = d
  )
  
  w <- weights(m_pool)
  d <- d %>%
    mutate(
      Weight = 100 * w / sum(w),
      Estimate_CI = sprintf("%.2f [%.2f; %.2f]", mean_approx, ci.lb, ci.ub)
    )
  
  pooled_row <- data.frame(
    Study = "Random effects model",
    Virus = "",
    Group = "",
    Sample_Size = NA,
    Weight = 100,
    mean_approx = as.numeric(m_pool$b),
    ci.lb = as.numeric(m_pool$ci.lb),
    ci.ub = as.numeric(m_pool$ci.ub),
    Estimate_CI = sprintf(
      "%.2f [%.2f; %.2f]",
      as.numeric(m_pool$b),
      as.numeric(m_pool$ci.lb),
      as.numeric(m_pool$ci.ub)
    )
  )
  
  plot_df <- bind_rows(d, pooled_row) %>%
    mutate(
      row_id = rev(seq_len(n())),
      is_pooled = Study == "Random effects model"
    )
  
  forest_width <- forest_max - forest_min
  
  study_x   <- forest_min - 0.85 * forest_width
  virus_x   <- forest_min - 0.45 * forest_width
  group_x   <- forest_min - 0.25 * forest_width
  weight_x  <- forest_max + 0.18 * forest_width
  est_x     <- forest_max + 0.75 * forest_width
  
  panel_min <- study_x - 0.05 * forest_width
  panel_max <- est_x + 0.05 * forest_width
  
  header_y <- max(plot_df$row_id) + 1.8
  line_y   <- max(plot_df$row_id) + 1.0
  
  hetero_text <- paste0(
    "Heterogeneity: I² = ", round(m_pool$I2, 1),
    "%, \u03C4² = ", round(m_pool$tau2, 3),
    ", p = ", signif(m_pool$QEp, 3)
  )
  
  pooled_df <- plot_df %>% filter(is_pooled)
  
  diamond_df <- NULL
  if (nrow(pooled_df) == 1) {
    diamond_h <- 0.28
    diamond_df <- data.frame(
      x = c(pooled_df$ci.lb, pooled_df$mean_approx, pooled_df$ci.ub, pooled_df$mean_approx),
      y = c(pooled_df$row_id, pooled_df$row_id + diamond_h, pooled_df$row_id, pooled_df$row_id - diamond_h)
    )
  }
  
  x_breaks <- pretty(c(forest_min, forest_max), n = 5)
  x_breaks <- x_breaks[x_breaks >= forest_min & x_breaks <= forest_max]
  
  ggplot() +
    geom_vline(xintercept = ref_line, linewidth = 0.5) +
    geom_vline(xintercept = ref_line, linetype = 2, linewidth = 0.4, alpha = 0.6) +
    
    geom_segment(
      data = plot_df %>% filter(!is_pooled),
      aes(x = ci.lb, xend = ci.ub, y = row_id, yend = row_id),
      linewidth = 0.5,
      color = "grey30"
    ) +
    
    geom_point(
      data = plot_df %>% filter(!is_pooled),
      aes(x = mean_approx, y = row_id, size = Weight),
      shape = 15,
      fill = "grey55",
      alpha = 0.5,
      color = "grey55"
    ) +
    
    {
      if (!is.null(diamond_df))
        geom_polygon(
          data = diamond_df,
          aes(x = x, y = y),
          fill = "grey75",
          color = "black",
          linewidth = 0.4
        )
    } +
    
    scale_size_continuous(range = c(2.5, 6), guide = "none") +
    
    geom_text(
      data = plot_df,
      aes(x = study_x, y = row_id, label = Study),
      hjust = 0, size = 4,
      fontface = ifelse(plot_df$is_pooled, "bold", "plain")
    ) +
    geom_text(
      data = plot_df,
      aes(x = virus_x, y = row_id, label = Virus),
      hjust = 0, size = 3.8
    ) +
    geom_text(
      data = plot_df,
      aes(x = group_x, y = row_id, label = Group),
      hjust = 0, size = 3.8
    ) +
    
    geom_text(
      data = plot_df %>% filter(!is_pooled),
      aes(x = weight_x, y = row_id, label = sprintf("%.1f%%", Weight)),
      hjust = 1, size = 3.8
    ) +
    geom_text(
      data = plot_df,
      aes(x = est_x, y = row_id, label = Estimate_CI),
      hjust = 1, size = 3.8,
      fontface = ifelse(plot_df$is_pooled, "bold", "plain")
    ) +
    
    annotate("text", x = study_x, y = header_y, label = "Study", hjust = 0, fontface = "bold", size = 4.2) +
    annotate("text", x = virus_x, y = header_y, label = "Virus", hjust = 0, fontface = "bold", size = 4.2) +
    annotate("text", x = group_x, y = header_y, label = "Group", hjust = 0, fontface = "bold", size = 4.2) +
    annotate("text", x = (forest_min + forest_max) / 2, y = header_y, label = var_name, fontface = "bold", size = 4.2) +
    annotate("text", x = weight_x, y = header_y, label = "Weight", hjust = 1, fontface = "bold", size = 4.2) +
    annotate("text", x = est_x, y = header_y, label = "Estimate [95% CI]", hjust = 1, fontface = "bold", size = 4.2) +
    
    annotate(
      "segment",
      x = study_x, xend = est_x,
      y = line_y, yend = line_y,
      linewidth = 0.6
    ) +
    
    annotate(
      "text",
      x = study_x, y = 0,
      label = hetero_text,
      hjust = 0, size = 4, color = "grey35"
    ) +
    
    scale_y_continuous(NULL, breaks = NULL) +
    scale_x_continuous(
      name = paste0(var_name, " level"),
      limits = c(panel_min, panel_max),
      breaks = x_breaks
    ) +
    
    theme_classic(base_size = 12) +
    theme(
      axis.title.y = element_blank(),
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank(),
      plot.title = element_blank(),
      panel.border = element_blank()
    )
}

# Plot
p_ast <- forest_singlearm_gg2(res_ast, "AST", forest_min = 0, forest_max = 160)
p_alt <- forest_singlearm_gg2(res_alt, "ALT", forest_min = 0, forest_max = 160)
p_albumin <- forest_singlearm_gg2(res_albumin, "Albumin", forest_min = 0, forest_max = 4.8)

print(p_ast)
print(p_alt)
print(p_albumin)

ggsave("forest_ast.pdf", plot = p_ast, width = 12, height = 4)
ggsave("forest_alt.pdf", plot = p_alt, width = 12, height = 4)
ggsave("forest_albumin.pdf", plot = p_albumin, width = 12, height = 3)

markers_to_run <- c("Albumin", "AST", "ALT")

results_bioc <- lapply(markers_to_run, run_ordinal_bioc)
names(results_bioc) <- markers_to_run
results_bioc

#intercept and slope
summary_table_bioc <- do.call(rbind, lapply(names(results_bioc), function(var){
  
  if (is.null(results_bioc[[var]])) return(NULL)
  
  m <- results_bioc[[var]]$model
  b <- coef(m)
  se <- m$se
  z  <- b / se
  p  <- 2 * pnorm(abs(z), lower.tail = FALSE)
  
  data.frame(
    Marker = var,
    Intercept = unname(b[1]),
    Beta_Severity = unname(b["Severity"]),
    SE_Severity = unname(se["Severity"]),
    p_Severity = unname(p["Severity"]),
    k = nrow(results_bioc[[var]]$data),
    row.names = NULL
  )
}))

summary_table_bioc

# Function to extract results from the analysis.
extract_mv_bioc <- function(res_obj, var){
  if (is.null(res_obj)) return(NULL)
  
  m <- res_obj[["model"]]
  
  data.frame(
    Marker = var,
    k = m$k,
    term = names(coef(m)),
    estimate = as.numeric(coef(m)),
    se = as.numeric(m$se),
    zval = as.numeric(coef(m) / m$se),
    pval = as.numeric(2 * pnorm(abs(coef(m) / m$se), lower.tail = FALSE)),
    ci.lb = as.numeric(m$ci.lb),
    ci.ub = as.numeric(m$ci.ub),
    row.names = NULL
  )
}

results_all_bioc <- dplyr::bind_rows(
  extract_mv_bioc(results_bioc[["Albumin"]], "Albumin"),
  extract_mv_bioc(results_bioc[["AST"]], "AST"),
  extract_mv_bioc(results_bioc[["ALT"]], "ALT")
)

results_all_bioc

# Severity slope
sev_df_bioc <- results_all_bioc %>%
  filter(term == "Severity") %>%
  mutate(
    Marker_label = paste0(Marker, " (k=", k, ")")
  ) %>%
  arrange(estimate) %>%
  mutate(
    Marker_label = factor(Marker_label, levels = Marker_label)
  )

sev_df_bioc2 <- sev_df_bioc %>%
  mutate(sig = case_when(
    pval < 0.001 ~ "<0.001",
    pval < 0.01  ~ "<0.01",
    pval < 0.05  ~ "<0.05",
    pval < 0.10  ~ "<0.10",
    TRUE ~ "ns"
  ))

levels(sev_df_bioc2$Marker_label)

sev_df_bioc2$Marker_label <- factor(
  sev_df_bioc2$Marker_label,
  levels = c(
    "Albumin (k=2)",
    "AST (k=4)",
    "ALT (k=4)"
  )
)

p1_bioc <- ggplot(sev_df_bioc2, aes(x = estimate, y = Marker)) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_errorbarh(aes(xmin = ci.lb, xmax = ci.ub), height = 0.2) +
  geom_point(aes(shape = sig), size = 2.5) +
  labs(
    title = "Severity slopes with significance categories",
    subtitle = "k = number of data points contributing to each biochemical marker model",
    x = "Change per step",
    y = "Biochemical marker",
    shape = "p-value"
  ) +
  theme_bw() +
  theme(
    text = element_text(size = 16, color = "black")
  )

print(p1_bioc)

# Intercept
int_df_bioc <- results_all_bioc %>%
  filter(term == "intrcpt") %>%
  mutate(
    Marker_label = paste0(Marker, " (k=", k, ")")
  ) %>%
  arrange(estimate) %>%
  mutate(
    Marker_label = factor(Marker_label, levels = Marker_label)
  )

int_df_bioc$Marker_label <- factor(
  int_df_bioc$Marker_label,
  levels = c(
    "Albumin (k=2)",
    "AST (k=4)",
    "ALT (k=4)"
  )
)

p2_bioc <- ggplot(int_df_bioc, aes(x = estimate, y = Marker)) +
  geom_errorbarh(aes(xmin = ci.lb, xmax = ci.ub), height = 0.2) +
  geom_point(size = 2.5) +
  labs(
    title = "Estimated baseline level at Severity = 0 (G3 healthy controls)",
    subtitle = "k = number of data points contributing to each biochemical marker model",
    x = "Intercept",
    y = "Biochemical marker"
  ) +
  theme_bw() +
  theme(
    text = element_text(size = 16, color = "black")
  )

print(p2_bioc)

ggsave("p1bioc_Severity_slope.tiff", plot = p1_bioc, width = 5, height = 3, dpi = 600)
ggsave("p2bioc_healthy_intercept.tiff", plot = p2_bioc, width = 4, height = 3, dpi = 600)

# Viral Load --------------------------------------------------------------
setwd("/Users/adrielnobile/Documents/DataSets/Artigo 2 - Revisao/DataBases/ATUAL - HCC and Pshychoneuroimmunogy/Viral Hepatitis/Artigos Incluidos/")

viral_tables <- read.xlsx("Incluidos/Concentracao Serica/CSerica.xlsx", sheet = 14)

iqr_to_mean_sd <- function(median, q1, q3){
  
  iqr <- q3 - q1
  sd  <- iqr / 1.35
  mean <- median
  
  tibble(mean = mean, sd = sd)
}

mean_sd_to_iqr <- function(mean, sd){
  
  q1 <- mean - 0.674 * sd
  q3 <- mean + 0.674 * sd
  median <- mean
  
  tibble(median = median, q1 = q1, q3 = q3)
}

#Values extraction
viral_std <- viral_tables %>%
  
  mutate(
    
    Values = str_replace_all(Values, ",", ""),
    Values = str_replace_all(Values, "—|–|−", "-"),
    
    median = as.numeric(str_match(Values,
                                  "^([0-9\\.]+) \\(([0-9\\.]+)-([0-9\\.]+)\\)")[,2]),
    
    q1 = as.numeric(str_match(Values,
                              "^([0-9\\.]+) \\(([0-9\\.]+)-([0-9\\.]+)\\)")[,3]),
    
    q3 = as.numeric(str_match(Values,
                              "^([0-9\\.]+) \\(([0-9\\.]+)-([0-9\\.]+)\\)")[,4]),
    
    mean_raw = as.numeric(str_match(Values,
                                    "^([0-9\\.]+) ± ([0-9\\.]+)")[,2]),
    
    sd_raw = as.numeric(str_match(Values,
                                  "^([0-9\\.]+) ± ([0-9\\.]+)")[,3])
    
  )

viral_std <- viral_std %>%
  
  rowwise() %>%
  
  mutate(
    
    mean_est = ifelse(!is.na(mean_raw), mean_raw,
                      iqr_to_mean_sd(median, q1, q3)$mean),
    
    sd_est = ifelse(!is.na(sd_raw), sd_raw,
                    iqr_to_mean_sd(median, q1, q3)$sd),
    
    median_est = ifelse(!is.na(median), median,
                        mean_sd_to_iqr(mean_raw, sd_raw)$median),
    
    q1_est = ifelse(!is.na(q1), q1,
                    mean_sd_to_iqr(mean_raw, sd_raw)$q1),
    
    q3_est = ifelse(!is.na(q3), q3,
                    mean_sd_to_iqr(mean_raw, sd_raw)$q3)
    
  ) %>%
  
  ungroup()

# Final results
viral_std %>%
  select(Variable, Author, Group,
         mean_est, sd_est,
         median_est, q1_est, q3_est,
         Sample_Size)

viral_std <- viral_std %>%
  select(where(~ !any(is.na(.))))

viral_std <- viral_std %>%
  mutate(across(12:16, log10))

dat <- viral_std %>%
  mutate(vi = (sd_est^2) / Sample_Size)

res <- rma(
  yi = mean_est,
  vi = vi,
  method = "REML",
  data = dat
)

summary(res)

forest_singlearm_viral <- function(dat, model, var_name,
                                   forest_min = -2,
                                   forest_max = 8,
                                   ref_line = 0){
  
  library(dplyr)
  library(ggplot2)
  
  d <- dat %>%
    mutate(
      Study = Author,
      ci.lb = mean_est - 1.96 * sqrt(vi),
      ci.ub = mean_est + 1.96 * sqrt(vi)
    ) %>%
    arrange(Group, Author)
  
  w <- weights(model)
  
  d <- d %>%
    mutate(
      Weight = 100 * w / sum(w),
      Estimate_CI = sprintf("%.2f [%.2f; %.2f]", mean_est, ci.lb, ci.ub)
    )
  
  pooled_row <- data.frame(
    Study = "Random effects model",
    Virus = "",
    Group = "",
    Sample_Size = NA,
    Weight = 100,
    mean_est = as.numeric(model$b),
    ci.lb = as.numeric(model$ci.lb),
    ci.ub = as.numeric(model$ci.ub),
    Estimate_CI = sprintf(
      "%.2f [%.2f; %.2f]",
      as.numeric(model$b),
      as.numeric(model$ci.lb),
      as.numeric(model$ci.ub)
    )
  )
  
  plot_df <- bind_rows(d, pooled_row) %>%
    mutate(
      row_id = rev(seq_len(n())),
      is_pooled = Study == "Random effects model"
    )
  
  forest_width <- forest_max - forest_min
  
  study_x  <- forest_min - 0.8 * forest_width
  virus_x  <- forest_min - 0.45 * forest_width
  group_x  <- forest_min - 0.25 * forest_width
  weight_x <- forest_max + 0.18 * forest_width
  est_x    <- forest_max + 0.75 * forest_width
  
  panel_min <- study_x - 0.05 * forest_width
  panel_max <- est_x + 0.05 * forest_width
  
  hetero_text <- paste0(
    "Heterogeneity: I² = ", round(model$I2,1),
    "%, τ² = ", round(model$tau2,3),
    ", p = ", signif(model$QEp,3)
  )
  
  pooled_df <- plot_df %>% filter(is_pooled)
  
  diamond_df <- NULL
  
  if(nrow(pooled_df)==1){
    diamond_h <- 0.28
    diamond_df <- data.frame(
      x=c(pooled_df$ci.lb,
          pooled_df$mean_est,
          pooled_df$ci.ub,
          pooled_df$mean_est),
      y=c(pooled_df$row_id,
          pooled_df$row_id+diamond_h,
          pooled_df$row_id,
          pooled_df$row_id-diamond_h)
    )
  }
  
  ggplot() +
    
    geom_vline(xintercept = ref_line, linetype = 2) +
    
    geom_segment(
      data = plot_df %>% filter(!is_pooled),
      aes(x = ci.lb, xend = ci.ub,
          y = row_id, yend = row_id),
      color="grey30"
    ) +
    
    geom_point(
      data = plot_df %>% filter(!is_pooled),
      aes(x = mean_est, y = row_id, size = Weight),
      shape = 15,
      fill="grey55",
      color="grey55"
    ) +
    
    {
      if(!is.null(diamond_df))
        geom_polygon(
          data=diamond_df,
          aes(x=x,y=y),
          fill="grey75",
          color="black"
        )
    } +
    
    scale_size_continuous(range=c(2.5,6), guide="none") +
    
    geom_text(
      data = plot_df,
      aes(x = study_x, y = row_id, label = Study),
      hjust=0, size=4,
      fontface=ifelse(plot_df$is_pooled,"bold","plain")
    ) +
    
    geom_text(
      data = plot_df,
      aes(x = virus_x, y = row_id, label = Virus),
      hjust=0, size=3.8
    ) +
    
    geom_text(
      data = plot_df,
      aes(x = group_x, y = row_id, label = Group),
      hjust=0, size=3.8
    ) +
    
    geom_text(
      data = plot_df %>% filter(!is_pooled),
      aes(x = weight_x, y = row_id,
          label = sprintf("%.1f%%",Weight)),
      hjust=1, size=3.8
    ) +
    
    geom_text(
      data = plot_df,
      aes(x = est_x, y = row_id,
          label = Estimate_CI),
      hjust=1, size=3.8,
      fontface=ifelse(plot_df$is_pooled,"bold","plain")
    ) +
    
    annotate(
      "text",
      x = study_x,
      y = 0,
      label = hetero_text,
      hjust=0,
      size=4
    ) +
    
    scale_y_continuous(NULL, breaks=NULL) +
    
    scale_x_continuous(
      name=paste0(var_name," level"),
      limits=c(panel_min,panel_max)
    ) +
    
    theme_classic(base_size=12)
}

p_viral <- forest_singlearm_viral(
  dat = dat,
  model = res,
  var_name = "HCV viral load (log10)"
)

print(p_viral)

ggsave("forest_viraload.pdf", plot = p_viral, width = 12, height = 3)

# HCC Jozuka.et al Metrics Analysis ---------------------------------------------
setwd("/Users/adrielnobile/Documents/DataSets/Artigo 2 - Revisao/DataBases/ATUAL - HCC and Pshychoneuroimmunogy/HCC/Artigos Incluidos/")

jozuka_tables <- read.xlsx("CSerica_hcc.xlsx", sheet = 2)

df_long <- jozuka_tables %>%
  pivot_longer(
    cols = starts_with("Examination") | starts_with("First"),
    names_to = "time",
    values_to = "value"
  ) %>%
  mutate(
    time = case_when(
      str_detect(time, "First") ~ 0,
      str_detect(time, "3rd") ~ 3,
      str_detect(time, "6th") ~ 6,
      str_detect(time, "9th") ~ 9
    )
  )

df_long %>%
  group_by(Parameter) %>%
  mutate(
    baseline = value[time == 0],
    perc_change = (value - baseline) / baseline * 100
  )

df_long %>%
  filter(Parameter %in% c("IL-6","IL-12","IL-2","IFN-γ")) %>%
  group_by(Parameter) %>%
  summarise(
    rho = cor(time, value, method = "spearman", use = "complete.obs")
  )

df_plot <- df_long %>%
  filter(Parameter %in% c("IL-6","IL-12","IL-2","IFN-γ")) %>%
  filter(!is.na(value))

ggplot(df_plot, aes(x = time, y = value, color = Parameter)) +
  geom_point(size = 3) +
  geom_line() +
  geom_smooth(method = "lm", se = FALSE, linetype = "dashed") +
  facet_wrap(~Parameter, scales = "free_y") +
  theme_minimal() +
  labs(
    title = "Cytokine variation thought time",
    x = "Time (months)",
    y = "Concentration"
  )

df_perc <- df_long %>%
  group_by(Parameter) %>%
  mutate(
    baseline = value[time == 0],
    perc_change = (value - baseline) / baseline * 100
  ) %>%
  filter(Parameter %in% c("IL-6","IL-12","IL-2","IFN-γ")) %>%
  filter(!is.na(perc_change))

df_perc$Parameter <- factor(
  df_perc$Parameter,
  levels = c("IL-2", "IL-6", "IL-12", "IFN-γ")
)

p1 <- ggplot(df_perc, aes(x = time, y = perc_change, color = Parameter)) +
  geom_point(size = 3) +
  geom_line() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "black") +
  facet_wrap(~Parameter, scales = "free_y", nrow = 4, ncol = 1) +
  scale_x_continuous(breaks = c(0, 3, 6, 9)) +
  scale_color_manual(values = c(
    "IL-6" = "#F4A464FF",
    "IL-12" = "#D9402AFF",
    "IFN-γ" = "#64243EFF",
    "IL-2" = "#FFEC9DFF"
  )) +
  theme_bw() +
  theme(legend.position = "none",
        plot.title = element_text(size = 14, colour = "black"),
        axis.title.x = element_text(size = 14, colour = "black"),
        axis.title.y = element_text(size = 14, colour = "black"),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14),
        strip.text = element_text(size = 14, colour = "black"),
        legend.title = element_text(size = 14, colour = "black"),
        legend.text = element_text(size = 14, colour = "black")
  )+
  labs(
    title = "% Cytokine Variation",
    x = "Time (months)",
    y = "% Change"
  )

df_plot2 <- df_plot %>%
  mutate(
    Normal.values = str_replace_all(Normal.values, "–|—|−", "-"),
    normal_ref = case_when(
      str_detect(Normal.values, "^<\\s*[0-9.]+$") ~
        as.numeric(str_remove(Normal.values, "^<\\s*")),
      
      str_detect(Normal.values, "^[0-9.]+-[0-9.]+$") ~
        (as.numeric(str_extract(Normal.values, "^[0-9.]+")) +
           as.numeric(str_extract(Normal.values, "(?<=-)[0-9.]+$"))) / 2,
      
      TRUE ~ NA_real_
    )
  )

df_plot2$Parameter <- factor(
  df_plot2$Parameter,
  levels = c("IL-2", "IL-6", "IL-12", "IFN-γ")
)

p2 <- ggplot(df_plot2, aes(x = time, y = value, group = Parameter, color = Parameter)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  geom_hline(
    data = distinct(df_plot2, Parameter, normal_ref),
    aes(yintercept = normal_ref, color = "black"),
    linetype = "dashed", colour = "black",
    linewidth = 0.7,
    inherit.aes = FALSE
  ) +
  scale_x_continuous(breaks = c(0, 3, 6, 9)) +
  scale_color_manual(values = c(
    "IL-6" = "#F4A464FF",
    "IL-12" = "#D9402AFF",
    "IFN-γ" = "#64243EFF",
    "IL-2" = "#FFEC9DFF"
  )) +
  theme_bw() +
  theme(legend.position = "none",
        plot.title = element_text(size = 14, colour = "black"),
        axis.title.x = element_text(size = 14, colour = "black"),
        axis.title.y = element_text(size = 14, colour = "black"),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14),
        strip.text = element_text(size = 14, colour = "black"),
        legend.title = element_text(size = 14, colour = "black"),
        legend.text = element_text(size = 14, colour = "black")
  )+
  facet_wrap(~Parameter, scales = "free_y", nrow = 4, ncol = 1) +
  labs(
    title = "Direct comparation of cytokines",
    x = "Time (months)",
    y = "Concentration",
    color = "Parameter"
  )

df_plot2 %>%
  mutate(diff_normal = value - normal_ref) %>%
  group_by(Parameter) %>%
  summarise(
    slope_vs_normal = coef(lm(diff_normal ~ time))[2],
    .groups = "drop"
  )

p3 <- ggplot(df_plot2, aes(x = time, y = value - normal_ref, color = Parameter)) +
  geom_point(size = 2) +
  geom_smooth(method = "lm", se = FALSE) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  facet_wrap(~Parameter, scales = "free_y", nrow = 4, ncol = 1) +
  scale_color_manual(values = c(
    "IL-6" = "#F4A464FF",
    "IL-12" = "#D9402AFF",
    "IFN-γ" = "#64243EFF",
    "IL-2" = "#FFEC9DFF"
  )) +
  theme_bw() +
  scale_x_continuous(breaks = c(0, 3, 6, 9)) +
  theme(
    plot.title = element_text(size = 14, colour = "black"),
    axis.title.x = element_text(size = 14, colour = "black"),
    axis.title.y = element_text(size = 14, colour = "black"),
    axis.text.x = element_text(size = 14),
    axis.text.y = element_text(size = 14),
    strip.text = element_text(size = 14, colour = "black"),
    legend.title = element_text(size = 14, colour = "black"),
    legend.text = element_text(size = 14, colour = "black")
  ) +
  labs(
    title = "Change relative to normal values",
    x = "Time (months)",
    y = "Deviation from normality",
    color = "Cytokine"
  )

p_all <- p2 | p1 | p3

ggsave(
  filename = "Cytokine_HCC_Jozuka_v2.tiff",
  plot = p_all,
  width = 6.5,
  height = 8,
  units = "in",
  dpi = 600
)

ggsave(
  filename = "Cytokine_HCC_Jozuka_v2.svg",
  plot = p_all,
  width = 10,
  height = 8,
  units = "in"
)


# SDS Score ---------------------------------------------------------------

df_sds <- df_long %>%
  filter(Parameter %in% c("SDS")) %>%
  group_by(Parameter) %>%
  mutate(
    baseline = if_else(
      Parameter == "SDS",
      50,
      value[time == 0][1]
    ),
    perc_change = if_else(
      Parameter == "SDS",
      (value - 50) / 50 * 100,
      (value - baseline) / baseline * 100
    )
  ) %>%
  filter(!is.na(perc_change)) %>%
  ungroup()

df_sds$Parameter <- factor(
  df_sds$Parameter,
  levels = c("SDS")
)

ref_lines <- data.frame(
  Parameter = c("SDS"),
  yintercept = c(50)
)

p4 <- ggplot(df_sds, aes(x = time, y = value, color = Parameter)) +
  geom_point(size = 3) +
  geom_line() +
  geom_hline(
    data = ref_lines,
    aes(yintercept = yintercept),
    linetype = "dashed",
    colour = "black",
    inherit.aes = FALSE
  ) +
  facet_wrap(~Parameter, scales = "free_y", nrow = 1, ncol = 1) +
  scale_x_continuous(breaks = c(0, 3, 6, 9)) +
  scale_color_manual(values = c(
    "SDS score" = "gray"
  )) +
  theme_bw() +
  theme(
    plot.title = element_text(size = 22, colour = "black"),
    axis.title.x = element_text(size = 22, colour = "black"),
    axis.title.y = element_text(size = 22, colour = "black"),
    axis.text.x = element_text(size = 22),
    axis.text.y = element_text(size = 22),
    strip.text = element_text(size = 22, colour = "black"),
    legend.title = element_text(size = 22, colour = "black"),
    legend.text = element_text(size = 22, colour = "black")
  ) +
  labs(
    title = "",
    x = "Time (months)",
    y = "Score"
  )
p4

ggsave(
  filename = "SDS_HCC_Jozuka.tiff",
  plot = p4,
  width = 4,
  height = 4,
  units = "in",
  dpi = 600
)

ggsave(
  filename = "SDS_HCC_Jozuka_v2.tiff",
  plot = p4,
  width = 4,
  height = 4,
  units = "in",
  dpi = 600
)

# Biochimical Markers -----------------------------------------------------
df_long <- jozuka_tables %>%
  pivot_longer(
    cols = starts_with("Examination") | starts_with("First"),
    names_to = "time",
    values_to = "value"
  ) %>%
  mutate(
    time = case_when(
      str_detect(time, "First") ~ 0,
      str_detect(time, "3rd") ~ 3,
      str_detect(time, "6th") ~ 6,
      str_detect(time, "9th") ~ 9
    )
  )

df_long %>%
  group_by(Parameter) %>%
  mutate(
    baseline = value[time == 0],
    perc_change = (value - baseline) / baseline * 100
  )

df_long %>%
  filter(Parameter %in% c("AST","ALT","LDH","α-Fetoprotein")) %>%
  group_by(Parameter) %>%
  summarise(
    rho = cor(time, value, method = "spearman", use = "complete.obs")
  )

df_plot <- df_long %>%
  filter(Parameter %in% c("AST","ALT","LDH","α-Fetoprotein")) %>%
  filter(!is.na(value))

# df_perc <- df_long %>%
#   group_by(Parameter) %>%
#   mutate(
#     baseline = value[time == 0],
#     perc_change = (value - baseline) / baseline * 100
#   ) %>%
#   filter(Parameter %in% c("AST","ALT","LDH","α-Fetoprotein")) %>%
#   filter(!is.na(perc_change))

df_perc$Parameter <- factor(
  df_perc$Parameter,
  levels = c("AST","ALT","LDH","α-Fetoprotein")
)

# p1 <- ggplot(df_perc, aes(x = time, y = perc_change, color = Parameter)) +
#   geom_point(size = 3) +
#   geom_line() +
#   geom_hline(yintercept = 0, linetype = "dashed", colour = "black") +
#   facet_wrap(~Parameter, scales = "free_y", nrow = 4, ncol = 1) +
#   scale_x_continuous(breaks = c(0, 3, 6, 9)) +
#   scale_color_manual(values = c(
#     "AST" = "#F4A464FF",
#     "ALT" = "#D9402AFF",
#     "LDH" = "#64243EFF",
#     "α-Fetoprotein" = "#FFEC9DFF"
#   )) +
#   theme_bw() +
#   theme(legend.position = "none",
#         plot.title = element_text(size = 14, colour = "black"),
#         axis.title.x = element_text(size = 14, colour = "black"),
#         axis.title.y = element_text(size = 14, colour = "black"),
#         axis.text.x = element_text(size = 14),
#         axis.text.y = element_text(size = 14),
#         strip.text = element_text(size = 14, colour = "black"),
#         legend.title = element_text(size = 14, colour = "black"),
#         legend.text = element_text(size = 14, colour = "black")
#   )+
#   labs(
#     title = "% Cytokine Variation",
#     x = "Time (months)",
#     y = "% Change"
#   )

df_plot2 <- df_plot %>%
  mutate(
    Normal.values = str_replace_all(Normal.values, "–|—|−", "-"),
    normal_ref = case_when(
      str_detect(Normal.values, "^<\\s*[0-9.]+$") ~
        as.numeric(str_remove(Normal.values, "^<\\s*")),
      
      str_detect(Normal.values, "^[0-9.]+-[0-9.]+$") ~
        (as.numeric(str_extract(Normal.values, "^[0-9.]+")) +
           as.numeric(str_extract(Normal.values, "(?<=-)[0-9.]+$"))) / 2,
      
      TRUE ~ NA_real_
    )
  )

df_plot2$Parameter <- factor(
  df_plot2$Parameter,
  levels = c("AST","ALT","LDH","α-Fetoprotein")
)

df_plot2 %>%
  mutate(diff_normal = value - normal_ref) %>%
  group_by(Parameter) %>%
  summarise(
    slope_vs_normal = coef(lm(diff_normal ~ time))[2],
    .groups = "drop"
  )

p4 <- ggplot(df_plot2, aes(x = time, y = value - normal_ref, color = Parameter)) +
  geom_point(size = 2) +
  geom_smooth(method = "lm", se = FALSE) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  facet_wrap(~Parameter, scales = "free_y", nrow = 4, ncol = 1) +
  scale_color_manual(values = c(
    "AST" = "#C0BC98FF",
    "ALT" = "#A6885DFF",
    "LDH" = "#442327FF",
    "α-Fetoprotein" = "#973B2BFF"
  )) +
  theme_bw() +
  scale_x_continuous(breaks = c(0, 3, 6, 9)) +
  theme(
    plot.title = element_text(size = 14, colour = "black"),
    axis.title.x = element_text(size = 14, colour = "black"),
    axis.title.y = element_text(size = 14, colour = "black"),
    axis.text.x = element_text(size = 14),
    axis.text.y = element_text(size = 14),
    strip.text = element_text(size = 14, colour = "black"),
    legend.title = element_text(size = 14, colour = "black"),
    legend.text = element_text(size = 14, colour = "black")
  ) +
  labs(
    title = "Change relative to normal values",
    x = "Time (months)",
    y = "Deviation from normality",
    color = "Cytokine"
  )

ggsave(
  filename = "Biochimical_HCC_Jozuka_v2.tiff",
  plot = p4,
  width = 4.3,
  height = 8,
  units = "in",
  dpi = 600
)

ggsave(
  filename = "Biochimical_HCC_Jozuka_v2.svg",
  plot = p4,
  width = 4.3,
  height = 8,
  units = "in"
)

