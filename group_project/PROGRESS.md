# Group B — Project Workflow Summary

## Step 1: Understand the data

Read all 4 CSV files in `data/group_b_menstruation/` and figured out what
each one contains, what a single row represents, and what every column
means.

## Step 2: Build a data dictionary

Created `group_b_data_dictionary.qmd` — a Quarto document that loads each
file with `read_csv()`, prints it, and explains every column in a table.
Also included a diagram of how the 4 files connect through `pid` and
`sample_id`.

## Step 3: Initial analysis

Created `group_b_analysis.qmd` with 9 visualisations exploring how cytokine
concentrations vary by birth‑control arm and cycle time point. Used ridge
plots, raincloud plots, trajectories, correlation heatmaps, PCA, GGally
pairplots, linear model coefficient plots, and boxplots.

## Step 4: Merge into a unified report

Combined the data dictionary and analysis into one single document
(`group_b_unified_report.qmd`) with a logical flow:

- **Section 1 — Data dictionary:** explain every file and column
- **Section 2 — EDA:** demographics, sample counts, censoring patterns,
  immune cell composition (violin + boxplot + jitter, log scale)
- **Section 3 — Cytokine analysis:** ridge densities, boxplots, raincloud
  plots, individual trajectories, median heatmap, correlation matrix,
  linear model (`log₁₀(conc) ~ arm + time_point`) with coefficient plot,
  pairplot
- **Section 4 — Cytokine × cell-type correlations**
- **Section 5 — Summary of biological findings**

## Step 5: Refine the immune cell plot

Modified the violin plot of immune cell counts by:
- Reducing violin transparency
- Adding a semi‑transparent boxplot behind the jitter points
- Increasing point opacity so data points stand out
- Keeping the y‑axis on a log₁₀ scale

## Colour themes used

- Custom arm palette: pink `#E86A92` (birth control) / blue `#4A8FE4` (no BC)
- Viridis options: "rocket", "turbo", "D"
- Diverging blue‑white‑red for correlations
- Cosmo Quarto HTML theme
- Consistent custom `theme_gb()` across all plots

## Key technical decisions

- `code-fold: true` — all R code hidden behind clickable ▶ toggles
- `embed-resources: true` — self‑contained HTML (no external dependencies)
- Simple additive linear model (no interaction) for clarity
- log₁₀ transformation of cytokine concentrations throughout
- Non‑censored values only used for concentration‑based plots
- Preview launched with `setsid quarto preview` so it survives shell exit
- Codespace port forwarding URL: `https://{CODESPACE_NAME}-4321.app.github.dev/`

## Output files

```
group_project/
├── group_b_unified_report.qmd    ★ main report (data dict + EDA + analysis)
├── group_b_unified_report.html   ★ rendered HTML (live at port 4321)
├── group_b_data_dictionary.qmd     (kept for reference)
├── group_b_data_dictionary.html
├── group_b_analysis.qmd            (kept for reference)
├── group_b_analysis.html
└── PROGRESS.md                     (this file)
```

## How to rerender

```bash
cd /workspaces/DurbanDataScienceForBiology2026
quarto render group_project/group_b_unified_report.qmd
```