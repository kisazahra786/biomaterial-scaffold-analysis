# Biomaterial Scaffold Properties Analysis

An R project that analyses how **porosity** and **pore size** relate to the
**elastic modulus** and **compressive strength** of tissue-engineering scaffolds,
and compares four biomaterials: PCL, PLA, hydroxyapatite and chitosan.

> **Note:** the dataset is **simulated** (generated in R from Gibson-Ashby
> power-law relationships plus random noise). The project demonstrates a complete,
> reproducible analysis workflow. Its results do not describe real laboratory scaffolds.

## Research questions

1. How strongly are porosity and pore size related to elastic modulus and
   compressive strength?
2. How large is the porosity effect once the material type is taken into account?
3. How do the four biomaterials compare?

## Main findings

- Porosity is negatively correlated with modulus (Spearman rho = -0.70) and strength
  (rho = -0.74) across all scaffolds, and more strongly within each material
  (rho = -0.72 to -0.95).
- After adjusting for material, +1 percentage point of porosity was associated with
  about 7.9% lower modulus and 5.9% lower strength.
- Modulus and strength follow power laws in (1 - porosity), with fitted exponents of
  2.03 (95% CI 1.91 to 2.15) and 1.45 (95% CI 1.33 to 1.57). The simulation used 2 and 1.5.
- Pore size has no detectable effect once porosity and material are in the model.
- Materials differ strongly. Hydroxyapatite is the stiffest and strongest, then PLA,
  then PCL, then chitosan.

## Project structure

```
biomaterial-scaffold-analysis/
+-- README.md
+-- data/        scaffold_data.csv (raw, 120 scaffolds), scaffold_clean.csv (117 after cleaning)
+-- scripts/     1_scaffold_analysis.R (full analysis)
+-- results/     statistics tables (CSV), fitted_models.rds, session_info.txt
+-- figures/     fig1 to fig5 (PNG)
+-- report/      research_report.Rmd / .html / .docx, results_interpretation.md,
|                limitations_future_research.md
+-- the RStudio project file (.Rproj)
```

## Methods in brief

Data simulation, cleaning (3 missing modulus values removed), descriptive statistics,
Pearson and Spearman correlation, linear and multiple regression (log scale),
per-material regression, Gibson-Ashby power-law fits, interaction tests,
Kruskal-Wallis and Tukey HSD comparisons, and plots (scatter, box, heatmap).

## How to run

1. Open the `.Rproj` file in RStudio, so the working directory is the project folder.
2. Install the required packages (once):

   ```r
   install.packages(c("tidyverse", "ggpubr", "corrplot", "broom", "psych", "reshape2",
                      "rmarkdown"))
   ```

3. Run `scripts/1_scaffold_analysis.R`. It creates the data, tables and figures.
4. Build the report:

   ```r
   rmarkdown::render("report/research_report.Rmd")
   ```

The random seed is fixed (`set.seed(123)`), so the results are reproducible.

## Requirements

- R 4.5 or newer (the code uses raw strings, available from R 4.0)
- Packages: tidyverse, ggpubr, corrplot, broom, psych, reshape2, rmarkdown

## Limitations

The data are simulated, the sample is small (117 scaffolds), and only a few scaffold
features are modelled. See `report/limitations_future_research.md` for details and
suggestions for future research.

## Author

Syeda Kisa Zahra
