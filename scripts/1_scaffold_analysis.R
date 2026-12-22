# =====================================================================
# Project : Biomaterial Scaffold Properties Analysis
# Script  : scripts/1_scaffold_analysis.R
# Usage   : open the .Rproj file in RStudio, then run this script
#           from top to bottom (source it or press Ctrl+Shift+Enter)
# =====================================================================

# ---- 1. Setup -------------------------------------------------------
options(timeout = 600)
options(repos = c(CRAN = "https://cloud.r-project.org"))

for (d in c("data", "scripts", "results", "figures", "report")) {
  dir.create(d, showWarnings = FALSE)
}

# ---- 2. Packages ----------------------------------------------------
required_packages <- c("tidyverse", "ggpubr", "corrplot", "broom",
                       "psych", "reshape2", "rmarkdown")
new_packages <- required_packages[!(required_packages %in%
                                      installed.packages()[, "Package"])]
if (length(new_packages) > 0) install.packages(new_packages)

invisible(lapply(c("tidyverse", "ggpubr", "corrplot", "broom",
                   "psych", "reshape2"),
                 library, character.only = TRUE))

set.seed(123)

# ---- 3. Data simulation (Step 4) ------------------------------------
n_per_material <- 30   # 4 materials x 30 = 120 scaffolds

material_params <- tibble(
  Material      = c("PCL", "PLA", "Hydroxyapatite", "Chitosan"),
  Porosity_mean = c(70, 75, 65, 80),        # %
  PoreSize_mean = c(300, 250, 200, 150),    # micrometres
  E0            = c(400, 3000, 8000, 150),  # dense-material modulus (MPa)
  S0            = c(25, 60, 120, 10)        # dense-material strength (MPa)
)

scaffold_data <- material_params %>%
  slice(rep(1:n(), each = n_per_material)) %>%
  mutate(
    Scaffold_ID = sprintf("S%03d", row_number()),
    Porosity    = pmin(pmax(rnorm(n(), Porosity_mean, 6), 40), 95),
    Pore_Size   = pmax(rnorm(n(), PoreSize_mean, 40), 50),
    phi         = Porosity / 100,
    Elastic_Modulus      = E0 * (1 - phi)^2   * exp(rnorm(n(), 0, 0.15)),
    Compressive_Strength = S0 * (1 - phi)^1.5 * exp(rnorm(n(), 0, 0.15))
  ) %>%
  select(Scaffold_ID, Material, Porosity, Pore_Size,
         Elastic_Modulus, Compressive_Strength) %>%
  mutate(
    Material = factor(Material,
                      levels = c("PCL", "PLA", "Hydroxyapatite", "Chitosan")),
    across(where(is.numeric), ~ round(.x, 2))
  )

# 3 deliberate missing values, for the cleaning step later
scaffold_data$Elastic_Modulus[sample(nrow(scaffold_data), 3)] <- NA

# ---- Step 5: Save dataset -------------------------------------------
write_csv(scaffold_data, "data/scaffold_data.csv")

# ---- 4. Exploratory analysis (Step 6) -------------------------------
scaffold <- read_csv("data/scaffold_data.csv", show_col_types = FALSE) %>%
  mutate(Material = factor(Material,
                           levels = c("PCL", "PLA", "Hydroxyapatite", "Chitosan")))

dim(scaffold)
glimpse(scaffold)
summary(scaffold)
table(scaffold$Material)
colSums(is.na(scaffold))

scaffold %>%
  group_by(Material) %>%
  summarise(
    n             = n(),
    mean_porosity = round(mean(Porosity), 1),
    mean_modulus  = round(mean(Elastic_Modulus, na.rm = TRUE), 1),
    mean_strength = round(mean(Compressive_Strength), 2)
  )

# ---- Step 7: Check and clean the dataset ----------------------------
sum(duplicated(scaffold$Scaffold_ID))
sum(duplicated(scaffold))

scaffold %>% filter(if_any(everything(), is.na))

scaffold %>%
  summarise(
    porosity_out_of_range = sum(Porosity < 0 | Porosity > 100),
    non_positive_values   = sum(Pore_Size <= 0 | Elastic_Modulus <= 0 |
                                  Compressive_Strength <= 0, na.rm = TRUE)
  )

scaffold_clean <- scaffold %>% drop_na()
nrow(scaffold) - nrow(scaffold_clean)
dim(scaffold_clean)

write_csv(scaffold_clean, "data/scaffold_clean.csv")

# ---- Step 8: Descriptive statistics ---------------------------------
num_vars <- c("Porosity", "Pore_Size", "Elastic_Modulus", "Compressive_Strength")

desc_overall <- psych::describe(scaffold_clean[, num_vars]) %>%
  as.data.frame() %>%
  rownames_to_column("Variable") %>%
  select(Variable, n, mean, sd, median, min, max, skew) %>%
  mutate(across(where(is.numeric), ~ round(.x, 2)))
desc_overall

desc_by_material <- scaffold_clean %>%
  pivot_longer(all_of(num_vars), names_to = "Variable", values_to = "Value") %>%
  group_by(Material, Variable) %>%
  summarise(
    n      = n(),
    mean   = mean(Value),
    sd     = sd(Value),
    median = median(Value),
    min    = min(Value),
    max    = max(Value),
    .groups = "drop"
  ) %>%
  mutate(across(where(is.numeric), ~ round(.x, 2)))
print(desc_by_material, n = Inf)

write_csv(desc_overall,     "results/descriptive_overall.csv")
write_csv(desc_by_material, "results/descriptive_by_material.csv")
# ---- 5. Statistics (Steps 9-13) -------------------------------------

# ---- Step 9: Correlation analysis ----
cor_data <- scaffold_clean %>% select(all_of(num_vars))

cor_pearson  <- cor(cor_data, method = "pearson")
cor_spearman <- cor(cor_data, method = "spearman")
round(cor_pearson, 2)
round(cor_spearman, 2)

cor_test <- psych::corr.test(cor_data, method = "spearman", adjust = "none")
round(cor_test$p, 4)

cor_within <- scaffold_clean %>%
  group_by(Material) %>%
  summarise(
    r_porosity_modulus  = cor(Porosity, Elastic_Modulus,      method = "spearman"),
    r_porosity_strength = cor(Porosity, Compressive_Strength, method = "spearman"),
    .groups = "drop"
  ) %>%
  mutate(across(where(is.numeric), ~ round(.x, 2)))
cor_within

write.csv(round(cor_pearson, 3),  "results/correlation_pearson.csv")
write.csv(round(cor_spearman, 3), "results/correlation_spearman.csv")
write_csv(cor_within,             "results/correlation_within_material.csv")

# ---- Step 10: Regression analysis ----
m_mod_simple <- lm(Elastic_Modulus ~ Porosity, data = scaffold_clean)
m_str_simple <- lm(Compressive_Strength ~ Porosity, data = scaffold_clean)
summary(m_mod_simple)
summary(m_str_simple)

m_mod_multi <- lm(log(Elastic_Modulus) ~ Porosity + Pore_Size + Material,
                  data = scaffold_clean)
m_str_multi <- lm(log(Compressive_Strength) ~ Porosity + Pore_Size + Material,
                  data = scaffold_clean)
summary(m_mod_multi)
summary(m_str_multi)

models <- list(
  "Modulus ~ Porosity (simple)"             = m_mod_simple,
  "Strength ~ Porosity (simple)"            = m_str_simple,
  "log Modulus ~ Porosity + Size + Material"  = m_mod_multi,
  "log Strength ~ Porosity + Size + Material" = m_str_multi
)

reg_coefs <- bind_rows(lapply(names(models), function(nm) {
  tidy(models[[nm]], conf.int = TRUE) %>% mutate(model = nm, .before = 1)
})) %>%
  mutate(across(where(is.numeric), ~ round(.x, 4)))

reg_fit <- bind_rows(lapply(names(models), function(nm) {
  glance(models[[nm]]) %>% mutate(model = nm, .before = 1)
})) %>%
  select(model, r.squared, adj.r.squared, sigma, p.value, nobs) %>%
  mutate(across(where(is.numeric), ~ round(.x, 4)))
reg_fit

write_csv(reg_coefs, "results/regression_coefficients.csv")
write_csv(reg_fit,   "results/regression_model_fit.csv") 
# ---- Step 11: Porosity and elastic modulus ----
mod_by_material <- scaffold_clean %>%
  group_by(Material) %>%
  group_modify(~ tidy(lm(log(Elastic_Modulus) ~ Porosity, data = .x),
                      conf.int = TRUE)) %>%
  ungroup() %>%
  filter(term == "Porosity") %>%
  mutate(pct_change_per_1pct_porosity = (exp(estimate) - 1) * 100) %>%
  select(Material, estimate, conf.low, conf.high, p.value,
         pct_change_per_1pct_porosity)

r2_mod_by_material <- scaffold_clean %>%
  group_by(Material) %>%
  summarise(r_squared = summary(lm(log(Elastic_Modulus) ~ Porosity))$r.squared,
            .groups = "drop")

mod_by_material <- mod_by_material %>%
  left_join(r2_mod_by_material, by = "Material") %>%
  mutate(across(where(is.numeric), ~ round(.x, 4)))
mod_by_material

# Power-law (Gibson-Ashby) fit: E ~ (1 - porosity)^n
m_ga_mod <- lm(log(Elastic_Modulus) ~ log(1 - Porosity / 100) + Material,
               data = scaffold_clean)
ga_mod_tidy <- tidy(m_ga_mod, conf.int = TRUE) %>%
  mutate(across(where(is.numeric), ~ round(.x, 4)))
ga_mod_tidy

# Does the porosity effect differ between materials?
m_add <- lm(log(Elastic_Modulus) ~ Porosity + Material,  data = scaffold_clean)
m_int <- lm(log(Elastic_Modulus) ~ Porosity * Material,  data = scaffold_clean)
anova_mod <- tidy(anova(m_add, m_int))
anova_mod

write_csv(mod_by_material, "results/modulus_porosity_by_material.csv")
write_csv(ga_mod_tidy,     "results/modulus_gibson_ashby.csv")
write_csv(anova_mod,       "results/modulus_interaction_test.csv") 
# ---- Step 12: Porosity and compressive strength ----
str_by_material <- scaffold_clean %>%
  group_by(Material) %>%
  group_modify(~ tidy(lm(log(Compressive_Strength) ~ Porosity, data = .x),
                      conf.int = TRUE)) %>%
  ungroup() %>%
  filter(term == "Porosity") %>%
  mutate(pct_change_per_1pct_porosity = (exp(estimate) - 1) * 100) %>%
  select(Material, estimate, conf.low, conf.high, p.value,
         pct_change_per_1pct_porosity)

r2_str_by_material <- scaffold_clean %>%
  group_by(Material) %>%
  summarise(r_squared = summary(lm(log(Compressive_Strength) ~ Porosity))$r.squared,
            .groups = "drop")

str_by_material <- str_by_material %>%
  left_join(r2_str_by_material, by = "Material") %>%
  mutate(across(where(is.numeric), ~ round(.x, 4)))
str_by_material

m_ga_str <- lm(log(Compressive_Strength) ~ log(1 - Porosity / 100) + Material,
               data = scaffold_clean)
ga_str_tidy <- tidy(m_ga_str, conf.int = TRUE) %>%
  mutate(across(where(is.numeric), ~ round(.x, 4)))
ga_str_tidy

m_add_s <- lm(log(Compressive_Strength) ~ Porosity + Material, data = scaffold_clean)
m_int_s <- lm(log(Compressive_Strength) ~ Porosity * Material, data = scaffold_clean)
anova_str <- tidy(anova(m_add_s, m_int_s))
anova_str

write_csv(str_by_material, "results/strength_porosity_by_material.csv")
write_csv(ga_str_tidy,     "results/strength_gibson_ashby.csv")
write_csv(anova_str,       "results/strength_interaction_test.csv")

# ---- Step 13: Compare different biomaterials ----
kw_results <- bind_rows(lapply(num_vars, function(v) {
  kt <- kruskal.test(scaffold_clean[[v]] ~ scaffold_clean$Material)
  tibble(Variable  = v,
         statistic = round(unname(kt$statistic), 2),
         df        = unname(kt$parameter),
         p.value   = signif(kt$p.value, 3))
}))
kw_results

tukey_mod <- tidy(TukeyHSD(aov(log(Elastic_Modulus) ~ Material,
                               data = scaffold_clean))) %>%
  mutate(variable = "log Elastic_Modulus")
tukey_str <- tidy(TukeyHSD(aov(log(Compressive_Strength) ~ Material,
                               data = scaffold_clean))) %>%
  mutate(variable = "log Compressive_Strength")
tukey_por <- tidy(TukeyHSD(aov(Porosity ~ Material,
                               data = scaffold_clean))) %>%
  mutate(variable = "Porosity")

tukey_all <- bind_rows(tukey_mod, tukey_str, tukey_por) %>%
  mutate(fold_change = ifelse(variable == "Porosity", NA, exp(estimate))) %>%
  select(variable, contrast, estimate, conf.low, conf.high,
         adj.p.value, fold_change) %>%
  mutate(across(c(estimate, conf.low, conf.high, fold_change), ~ round(.x, 2)),
         adj.p.value = signif(adj.p.value, 3))
print(tukey_all, n = Inf)

write_csv(kw_results, "results/material_kruskal_wallis.csv")
write_csv(tukey_all,  "results/material_tukey_pairwise.csv") 
# ---- 6. Plots (Steps 14-16) -----------------------------------------

# ---- Step 14: Scatter plots ----
mat_cols <- c(PCL            = "#0072B2",
              PLA            = "#E69F00",
              Hydroxyapatite = "#009E73",
              Chitosan       = "#CC79A7")

p_mod <- ggplot(scaffold_clean,
                aes(x = Porosity, y = Elastic_Modulus,
                    colour = Material, fill = Material)) +
  geom_point(alpha = 0.7, size = 2) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE,
              alpha = 0.15, linewidth = 0.8) +
  scale_y_log10() +
  scale_colour_manual(values = mat_cols) +
  scale_fill_manual(values = mat_cols) +
  labs(title = "Porosity vs elastic modulus",
       x = "Porosity (%)",
       y = "Elastic modulus (MPa, log scale)") +
  theme_bw(base_size = 12)

p_str <- ggplot(scaffold_clean,
                aes(x = Porosity, y = Compressive_Strength,
                    colour = Material, fill = Material)) +
  geom_point(alpha = 0.7, size = 2) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE,
              alpha = 0.15, linewidth = 0.8) +
  scale_y_log10() +
  scale_colour_manual(values = mat_cols) +
  scale_fill_manual(values = mat_cols) +
  labs(title = "Porosity vs compressive strength",
       x = "Porosity (%)",
       y = "Compressive strength (MPa, log scale)") +
  theme_bw(base_size = 12)

p_scatter <- ggarrange(p_mod, p_str, ncol = 2,
                       common.legend = TRUE, legend = "bottom")

p_pooled <- ggplot(scaffold_clean,
                   aes(x = Porosity, y = Elastic_Modulus)) +
  geom_point(aes(colour = Material), alpha = 0.7, size = 2) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black",
              se = FALSE, linewidth = 0.9) +
  scale_colour_manual(values = mat_cols) +
  labs(title = "Pooled fit across all materials",
       subtitle = "One line ignores material, so it understates the porosity effect",
       x = "Porosity (%)",
       y = "Elastic modulus (MPa)") +
  theme_bw(base_size = 12)

# ---- Step 15: Box plots ----
make_box <- function(var, ylab, log_scale = FALSE) {
  p <- ggplot(scaffold_clean,
              aes(x = Material, y = .data[[var]], fill = Material)) +
    geom_boxplot(alpha = 0.5, outlier.shape = NA, width = 0.6) +
    geom_jitter(aes(colour = Material), width = 0.12, alpha = 0.7, size = 1.6) +
    scale_fill_manual(values = mat_cols) +
    scale_colour_manual(values = mat_cols) +
    labs(x = NULL, y = ylab) +
    theme_bw(base_size = 11) +
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 25, hjust = 1))
  if (log_scale) p <- p + scale_y_log10()
  p
}

b_por <- make_box("Porosity",            "Porosity (%)")
b_siz <- make_box("Pore_Size",           "Pore size (um)")
b_mod <- make_box("Elastic_Modulus",     "Elastic modulus (MPa, log scale)",
                  log_scale = TRUE)
b_str <- make_box("Compressive_Strength", "Compressive strength (MPa, log scale)",
                  log_scale = TRUE)

p_box <- ggarrange(b_por, b_siz, b_mod, b_str,
                   ncol = 2, nrow = 2,
                   labels = c("A", "B", "C", "D")) 
# ---- Step 16: Correlation heatmaps ----
short_names <- c("Porosity", "Pore size", "Modulus", "Strength")

cor_plot_mat <- cor_spearman
p_mat        <- cor_test$p
dimnames(cor_plot_mat) <- list(short_names, short_names)
dimnames(p_mat)        <- list(short_names, short_names)

draw_corr <- function() {
  corrplot(cor_plot_mat,
           method = "color", type = "upper", diag = FALSE,
           addCoef.col = "black", number.cex = 0.9,
           tl.col = "black", tl.srt = 45,
           p.mat = p_mat, sig.level = 0.05, insig = "blank",
           col = colorRampPalette(c("#B2182B", "white", "#2166AC"))(200),
           title = "Spearman correlation (all materials pooled)",
           mar = c(0, 0, 2, 0))
}

cor_by_mat <- scaffold_clean %>%
  group_by(Material) %>%
  group_modify(~ reshape2::melt(cor(.x[, num_vars], method = "spearman"),
                                varnames = c("Var1", "Var2"),
                                value.name = "r")) %>%
  ungroup() %>%
  mutate(Var1 = factor(Var1, levels = num_vars, labels = short_names),
         Var2 = factor(Var2, levels = rev(num_vars), labels = rev(short_names)))

p_heat <- ggplot(cor_by_mat, aes(x = Var1, y = Var2, fill = r)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", r)), size = 3) +
  scale_fill_gradient2(low = "#B2182B", mid = "white", high = "#2166AC",
                       midpoint = 0, limits = c(-1, 1), name = "Spearman r") +
  facet_wrap(~ Material, nrow = 2) +
  labs(title = "Spearman correlations within each material",
       x = NULL, y = NULL) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1)) 
# ---- 7. Save outputs (Step 17) --------------------------------------
ggsave("figures/fig1_scatter_porosity_vs_properties.png", p_scatter,
       width = 11, height = 5.5, dpi = 300, bg = "white")
ggsave("figures/fig2_pooled_fit_modulus.png", p_pooled,
       width = 7, height = 5, dpi = 300, bg = "white")
ggsave("figures/fig3_boxplots_by_material.png", p_box,
       width = 8, height = 7, dpi = 300, bg = "white")
ggsave("figures/fig4_correlation_within_material.png", p_heat,
       width = 8, height = 6.5, dpi = 300, bg = "white")

png("figures/fig5_correlation_pooled.png",
    width = 6, height = 6, units = "in", res = 300, bg = "white")
draw_corr()
invisible(dev.off())

saveRDS(list(modulus_simple    = m_mod_simple,
             strength_simple   = m_str_simple,
             modulus_multiple  = m_mod_multi,
             strength_multiple = m_str_multi,
             modulus_gibson_ashby  = m_ga_mod,
             strength_gibson_ashby = m_ga_str),
        "results/fitted_models.rds")

writeLines(capture.output(sessionInfo()), "results/session_info.txt")

# ---- 8. Render the report -------------------------------------------
if (file.exists("report/research_report.Rmd")) {
  rmarkdown::render("report/research_report.Rmd",
                    output_format = "html_document", quiet = TRUE)
  rmarkdown::render("report/research_report.Rmd",
                    output_format = "word_document", quiet = TRUE)
} 
