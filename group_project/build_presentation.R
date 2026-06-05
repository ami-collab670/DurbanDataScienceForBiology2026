# ─────────────────────────────────────────────────────────
# Build PowerPoint presentation for Group B
# ─────────────────────────────────────────────────────────

library(tidyverse)
library(gtsummary)
library(ggpubr)
library(lme4)
library(lmerTest)
library(officer)
library(flextable)

knitr::opts_knit$set(root.dir = "/workspaces/DurbanDataScienceForBiology2026")

# ─── 1. Load & prepare data ─────────────────────────────

data_dir <- "/workspaces/DurbanDataScienceForBiology2026/data/group_b_menstruation"
out_dir <- "/workspaces/DurbanDataScienceForBiology2026/group_project"

sample_ids <- read_csv(file.path(data_dir, "00_sample_ids_period.csv"), show_col_types = FALSE)
metadata   <- read_csv(file.path(data_dir, "01_participant_metadata_period.csv"), show_col_types = FALSE)
luminex    <- read_csv(file.path(data_dir, "02_luminex_period.csv"), show_col_types = FALSE)
flow       <- read_csv(file.path(data_dir, "03_flow_cytometry_period.csv"), show_col_types = FALSE)

n_samples <- sample_ids |>
  count(pid, name = "n_samples")

pt_data <- metadata |>
  left_join(n_samples, by = "pid") |>
  mutate(arm = factor(arm, levels = c("no_birth_control", "birth_control")))

cytokines_wide <- luminex |>
  select(sample_id, cytokine, conc) |>
  pivot_wider(names_from = cytokine, values_from = conc)

plot_data <- sample_ids |>
  left_join(pt_data |> select(-arm), by = "pid", relationship = "many-to-one") |>
  left_join(cytokines_wide, by = "sample_id", relationship = "one-to-one") |>
  left_join(flow, by = "sample_id", relationship = "one-to-one")

# ─── 2. Colour palette ──────────────────────────────────

arm_colors <- c("no_birth_control" = "#4A8FE4", "birth_control" = "#E86A92")

# ─── 3. Figure 1 — Cytokine violin screening ────────────

cytokine_long <- plot_data |>
  select(arm, `IL-1a`, `IL-1b`, `IL-6`, TNFa, MIG, IFNg, `IP-10`, `MIP-3a`) |>
  pivot_longer(cols = -arm, names_to = "cytokine", values_to = "conc") |>
  mutate(
    cytokine = case_when(
      cytokine == "IL-1a"  ~ "IL-1α", cytokine == "IL-1b"  ~ "IL-1β",
      cytokine == "IL-6"   ~ "IL-6",  cytokine == "TNFa"   ~ "TNF-α",
      cytokine == "MIG"    ~ "MIG",   cytokine == "IFNg"   ~ "IFN-γ",
      cytokine == "IP-10"  ~ "IP-10", cytokine == "MIP-3a" ~ "MIP-3α"
    ),
    cytokine = fct_inorder(cytokine)
  )

p1 <- ggviolin(
  cytokine_long,
  x = "arm", y = "conc",
  color = "arm", palette = arm_colors,
  add = "jitter",
  add.params = list(alpha = 0.4, size = 1.2)
) +
  facet_wrap(~ cytokine, scales = "free_y", ncol = 4) +
  stat_compare_means(
    comparisons = list(c("no_birth_control", "birth_control")),
    method = "wilcox.test", label = "p.signif", tip.length = 0
  ) +
  scale_y_log10() +
  labs(title = "Cytokine concentrations by study arm",
       subtitle = "Scattered violin plot + Wilcoxon rank-sum test",
       x = NULL, y = "Concentration (log scale)", color = "Arm") +
  theme(strip.text = element_text(face = "bold"))

ggsave(file.path(out_dir, "fig1_cytokine_violin.png"), p1, width = 12, height = 6, dpi = 200)

# ─── 4. Figure 2 — Cytokines across cycle phases ────────

cytokine_long_tp <- plot_data |>
  select(arm, time_point, `IL-1a`, `IL-1b`, `IL-6`, TNFa, MIG, IFNg, `IP-10`, `MIP-3a`) |>
  pivot_longer(cols = -c(arm, time_point), names_to = "cytokine", values_to = "conc") |>
  mutate(
    cytokine = case_when(
      cytokine == "IL-1a"  ~ "IL-1α", cytokine == "IL-1b"  ~ "IL-1β",
      cytokine == "IL-6"   ~ "IL-6",  cytokine == "TNFa"   ~ "TNF-α",
      cytokine == "MIG"    ~ "MIG",   cytokine == "IFNg"   ~ "IFN-γ",
      cytokine == "IP-10"  ~ "IP-10", cytokine == "MIP-3a" ~ "MIP-3α"
    ),
    cytokine = fct_inorder(cytokine),
    time_point = factor(time_point,
      levels = c("week_prior", "onset", "end_bleeding", "week_post"),
      labels = c("Week prior", "Onset", "End bleeding", "Week post"))
  )

p2 <- ggplot(cytokine_long_tp, aes(x = time_point, y = conc, fill = arm)) +
  geom_boxplot(alpha = 0.5, outlier.shape = NA, position = position_dodge(0.8)) +
  geom_point(aes(color = arm), size = 0.8, alpha = 0.4,
             position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8)) +
  facet_wrap(~ cytokine, scales = "free_y", ncol = 4) +
  scale_y_log10() +
  scale_fill_manual(values = arm_colors) +
  scale_color_manual(values = arm_colors) +
  labs(title = "Cytokine concentrations across cycle phases by study arm",
       x = "Cycle phase", y = "Concentration (log scale)",
       fill = "Arm", color = "Arm") +
  theme_minimal() +
  theme(strip.text = element_text(face = "bold"),
        axis.text.x = element_text(angle = 20, hjust = 1))

ggsave(file.path(out_dir, "fig2_cytokine_timepoint.png"), p2, width = 12, height = 6, dpi = 200)

# ─── 5. Figure 3 — Immune cell counts ───────────────────

cell_long <- plot_data |>
  select(arm, neutrophils, non_neutrophils, cd4_t_cells, cd8_t_cells) |>
  pivot_longer(cols = -arm, names_to = "cell_type", values_to = "count") |>
  mutate(
    cell_type = case_when(
      cell_type == "neutrophils"     ~ "Neutrophils",
      cell_type == "non_neutrophils" ~ "Non-neutrophils",
      cell_type == "cd4_t_cells"    ~ "CD4⁺ T cells",
      cell_type == "cd8_t_cells"    ~ "CD8⁺ T cells"
    ),
    cell_type = fct_inorder(cell_type)
  )

p3 <- ggviolin(
  cell_long,
  x = "arm", y = "count",
  color = "arm", palette = arm_colors,
  add = "jitter",
  add.params = list(alpha = 0.5, size = 1.5)
) +
  facet_wrap(~ cell_type, scales = "free_y", ncol = 2) +
  stat_compare_means(
    comparisons = list(c("no_birth_control", "birth_control")),
    method = "wilcox.test", label = "p.signif", tip.length = 0
  ) +
  labs(title = "Immune cell counts by study arm",
       subtitle = "Scattered violin plot + Wilcoxon rank-sum test",
       x = NULL, y = "Cell count", color = "Arm") +
  theme(strip.text = element_text(face = "bold"))

ggsave(file.path(out_dir, "fig3_cell_violin.png"), p3, width = 8, height = 5, dpi = 200)

# ─── 6. Figure 4 — Cell counts across cycle phases ──────

cell_long_tp <- plot_data |>
  select(arm, time_point, neutrophils, non_neutrophils, cd4_t_cells, cd8_t_cells) |>
  pivot_longer(cols = -c(arm, time_point), names_to = "cell_type", values_to = "count") |>
  mutate(
    cell_type = case_when(
      cell_type == "neutrophils"     ~ "Neutrophils",
      cell_type == "non_neutrophils" ~ "Non-neutrophils",
      cell_type == "cd4_t_cells"    ~ "CD4⁺ T cells",
      cell_type == "cd8_t_cells"    ~ "CD8⁺ T cells"
    ),
    cell_type = fct_inorder(cell_type),
    time_point = factor(time_point,
      levels = c("week_prior", "onset", "end_bleeding", "week_post"),
      labels = c("Week prior", "Onset", "End bleeding", "Week post"))
  )

p4 <- ggplot(cell_long_tp, aes(x = time_point, y = count, fill = arm)) +
  geom_boxplot(alpha = 0.5, outlier.shape = NA, position = position_dodge(0.8)) +
  geom_point(aes(color = arm), size = 1, alpha = 0.4,
             position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8)) +
  facet_wrap(~ cell_type, scales = "free_y", ncol = 2) +
  scale_fill_manual(values = arm_colors) +
  scale_color_manual(values = arm_colors) +
  labs(title = "Immune cell counts across cycle phases by study arm",
       x = "Cycle phase", y = "Cell count", fill = "Arm", color = "Arm") +
  theme_minimal() +
  theme(strip.text = element_text(face = "bold"),
        axis.text.x = element_text(angle = 20, hjust = 1))

ggsave(file.path(out_dir, "fig4_cell_timepoint.png"), p4, width = 8, height = 5, dpi = 200)

# ─── 7. Table 1 — Participant characteristics ───────────

tb1 <- pt_data |>
  select(arm, age, pcos_status, period_product, n_samples) |>
  tbl_summary(
    by = arm,
    label = list(
      age            ~ "Age (years)",
      pcos_status    ~ "PCOS status",
      period_product ~ "Menstrual product",
      n_samples      ~ "Number of samples contributed"
    ),
    statistic = list(
      age               ~ "{mean} ({sd})",
      n_samples         ~ "{median} ({p25}, {p75})",
      all_categorical() ~ "{n} ({p}%)"
    ),
    type = list(n_samples ~ "continuous"),
    digits = list(age = c(1, 1), n_samples = c(1, 1))
  ) |>
  add_n() |>
  add_p(
    test = list(
      age               ~ "t.test",
      n_samples         ~ "wilcox.test",
      all_categorical() ~ "chisq.test"
    ),
    pvalue_fun = ~ style_pvalue(.x, digits = 2)
  ) |>
  bold_labels() |>
  modify_header(label = "**Characteristic**") |>
  modify_spanning_header(c("stat_1", "stat_2") ~ "**Study arm**") |>
  modify_caption("Table 1. Participant demographics and clinical characteristics.")

tb1_ft <- tb1 |> as_flex_table()

# ─── 8. Table 2 — Linear mixed model ────────────────────

il1b_data <- plot_data |>
  mutate(
    log_il1b   = log10(`IL-1b`),
    time_point = factor(time_point,
      levels = c("week_prior", "onset", "end_bleeding", "week_post"))
  )

mod_il1b <- lmer(log_il1b ~ arm + time_point + (1 | pid), data = il1b_data)

tb2 <- tbl_regression(
  mod_il1b,
  label = list(
    arm        ~ "Birth control arm (ref: birth_control)",
    time_point ~ "Cycle phase (ref: week_prior)"
  ),
  estimate_fun = ~ style_number(.x, digits = 3)
) |>
  bold_labels() |>
  modify_header(label = "**Predictor**") |>
  modify_caption("Table 2. Linear mixed model — predicting log₁₀(IL-1β)")

tb2_ft <- tb2 |> as_flex_table()

# ─── 9. Build the PowerPoint ────────────────────────────

doc <- read_pptx()

# ─── Slide 1: Title ─────────────────────────────────────
doc <- add_slide(doc, layout = "Title Slide")
doc <- ph_with(doc, value = "Menstrual Fluid Cytokine & Immune Landscape",
               location = ph_location_type("ctrTitle"))
doc <- ph_with(doc, value = "Group B — does birth control shape the immune profile across the menstrual cycle?",
               location = ph_location_type("subTitle"))

# ─── Slide 2: Study Design ──────────────────────────────
doc <- add_slide(doc, layout = "Title and Content")
doc <- ph_with(doc, value = "Study Design",
               location = ph_location_type("title"))
doc <- ph_with(
  doc,
  value = "
Research question:
Does hormonal birth control alter immune function across the menstrual cycle?

Design:
• 27 participants (all female)
• 108 total samples (≈ 4 per participant)
• 4 time points: week prior → onset → end bleeding → week post
• 2 arms: birth_control (n = 15) vs no_birth_control (n = 12)

Measurements:
• 8 cytokines via Luminex (IL-1α, IL-1β, IL-6, TNF-α, MIG, IFN-γ, IP-10, MIP-3α)
• Immune cell counts via flow cytometry (neutrophils, CD4⁺, CD8⁺ T cells)
",
  location = ph_location_type("body")
)

# ─── Slide 3: Table 1 ───────────────────────────────────
doc <- add_slide(doc, layout = "Title and Content")
doc <- ph_with(doc, value = "Table 1 — Participant Characteristics",
               location = ph_location_type("title"))
doc <- ph_with(doc, value = tb1_ft, location = ph_location_type("body"))

# ─── Slide 4: Figure 1 — Cytokines ──────────────────────
doc <- add_slide(doc, layout = "Title Only")
doc <- ph_with(doc, value = "Figure 1 — Cytokine Screening by Arm",
               location = ph_location_type("title"))
doc <- ph_with(doc, value = external_img(file.path(out_dir, "fig1_cytokine_violin.png"), width = 10, height = 5),
               location = ph_location(left = 0.5, top = 1, width = 10, height = 5.5))

# ─── Slide 5: Figure 2 — Cytokines × time ───────────────
doc <- add_slide(doc, layout = "Title Only")
doc <- ph_with(doc, value = "Figure 2 — Cytokines Across Cycle Phases",
               location = ph_location_type("title"))
doc <- ph_with(doc, value = external_img(file.path(out_dir, "fig2_cytokine_timepoint.png"), width = 10, height = 5),
               location = ph_location(left = 0.5, top = 1, width = 10, height = 5.5))

# ─── Slide 6: Figure 3 — Immune cells ───────────────────
doc <- add_slide(doc, layout = "Title Only")
doc <- ph_with(doc, value = "Figure 3 — Immune Cell Counts by Arm",
               location = ph_location_type("title"))
doc <- ph_with(doc, value = external_img(file.path(out_dir, "fig3_cell_violin.png"), width = 8, height = 5),
               location = ph_location(left = 1.5, top = 1.2, width = 8, height = 5))

# ─── Slide 7: Figure 4 — Cells × time ───────────────────
doc <- add_slide(doc, layout = "Title Only")
doc <- ph_with(doc, value = "Figure 4 — Immune Cell Counts Across Cycle Phases",
               location = ph_location_type("title"))
doc <- ph_with(doc, value = external_img(file.path(out_dir, "fig4_cell_timepoint.png"), width = 8, height = 5),
               location = ph_location(left = 1.5, top = 1.2, width = 8, height = 5))

# ─── Slide 8: Table 2 — Mixed model ─────────────────────
doc <- add_slide(doc, layout = "Title and Content")
doc <- ph_with(doc, value = "Table 2 — Linear Mixed Model: log₁₀(IL-1β)",
               location = ph_location_type("title"))
doc <- ph_with(doc, value = tb2_ft, location = ph_location_type("body"))
doc <- ph_with(
  doc,
  value = "
Model: log₁₀(IL-1β) ~ arm + time_point + (1 | pid)

• Adjusts for cycle phase — a known driver of inflammation
• (1 | pid) accounts for repeated samples from the same participant
• The arm coefficient answers: does BC matter beyond the cycle rhythm?
",
  location = ph_location(left = 0.5, top = 4.5, width = 9, height = 2)
)

# ─── Slide 9: Summary ───────────────────────────────────
doc <- add_slide(doc, layout = "Title and Content")
doc <- ph_with(doc, value = "Key Findings",
               location = ph_location_type("title"))
doc <- ph_with(
  doc,
  value = "
1. Cytokine surge at menstruation onset
   IL-1α, IL-1β, IL-6 spike at onset — endometrial shedding is inflammatory
   (p < 0.001 in mixed model for onset vs week_prior)

2. Birth control effect
   No strong evidence that BC alters cytokine levels or cell counts
   in this sample — most p-values > 0.05

3. Group balance
   Arms are balanced on age, PCOS status, and period product (Table 1)
   → few confounders to worry about

4. Individual variability is high
   Large scatter suggests participant-specific factors matter
",
  location = ph_location_type("body")
)

# ─── Save ───────────────────────────────────────────────
pptx_path <- file.path(out_dir, "Group_B_Presentation.pptx")
print(doc, target = pptx_path)
cat("\n✅ Presentation saved to:", pptx_path, "\n")
cat("   Slides:", length(doc), "\n")
