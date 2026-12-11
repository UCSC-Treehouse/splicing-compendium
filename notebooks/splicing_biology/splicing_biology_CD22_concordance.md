# splicing_biological_findings_replication
Geoff Lyle
2026-12-11

## Splice Compendium Work

Using splice compendium that has been uploaded to Zenodo
(https://zenodo.org/records/22737043).

Downloading 2.0 GB file took ~20 minutes (unsure if internet issue or
just low download speed from Zenodo).

Contains two files:

- `cleaned_psi_matrix.txt` - ~14G
- `combined_compendium_metadata.tsv` - ~650K

Will use the metadata file to determine which subset of samples we want
to use for our analysis.

``` r
library(tidyverse)
```

    Warning: package 'ggplot2' was built under R version 4.4.3

    Warning: package 'tibble' was built under R version 4.4.3

    Warning: package 'tidyr' was built under R version 4.4.3

    Warning: package 'readr' was built under R version 4.4.3

    Warning: package 'purrr' was built under R version 4.4.3

    Warning: package 'dplyr' was built under R version 4.4.3

    Warning: package 'lubridate' was built under R version 4.4.3

    ── Attaching core tidyverse packages ──────────────────────── tidyverse 2.0.0 ──
    ✔ dplyr     1.2.0     ✔ readr     2.2.0
    ✔ forcats   1.0.1     ✔ stringr   1.6.0
    ✔ ggplot2   4.0.2     ✔ tibble    3.3.1
    ✔ lubridate 1.9.5     ✔ tidyr     1.3.2
    ✔ purrr     1.2.1     
    ── Conflicts ────────────────────────────────────────── tidyverse_conflicts() ──
    ✖ dplyr::filter() masks stats::filter()
    ✖ dplyr::lag()    masks stats::lag()
    ℹ Use the conflicted package (<http://conflicted.r-lib.org/>) to force all conflicts to become errors

``` r
library(patchwork)
```

## Import data

``` r
ball_metadata <- read_tsv("~/splicing-compendium/v1_splice_compendium_zenodo/B-ALL_CD22_concordance_samples.tsv")
```

    Rows: 261 Columns: 10
    ── Column specification ────────────────────────────────────────────────────────
    Delimiter: "\t"
    chr (9): Run, target_biospecimen_sample_id, patient, target_project_id, time...
    dbl (1): age_dx_years

    ℹ Use `spec()` to retrieve the full column specification for this data.
    ℹ Specify the column types or set `show_col_types = FALSE` to quiet this message.

``` r
psi_wide <- read_tsv("~/splicing-compendium/v1_splice_compendium_zenodo/BALL_LCL_CD22_psi.tsv")
```

    Rows: 310 Columns: 410
    ── Column specification ────────────────────────────────────────────────────────
    Delimiter: "\t"
    chr   (5): event_type, label, gene_name, gene_id, pos_id
    dbl (405): SRR1790984, SRR1791062, SRR1791018, SRR4416304, SRR1791069, SRR44...

    ℹ Use `spec()` to retrieve the full column specification for this data.
    ℹ Specify the column types or set `show_col_types = FALSE` to quiet this message.

## Analysis Parameters

``` r
out_dir <- file.path("results", "cd22_concordance")
fs::dir_create(out_dir)

# skipping-fraction thresholds used to call an event "present" in a sample
skip_thresholds <- c(0.05, 0.10, 0.25)
# samples with fewer quantified CD22 events than this are flagged as low coverage
min_quantified_events <- 100
# minimum samples per group for an event to enter the gene-wide background
min_samples_per_group <- 30

theme_set(theme_bw(base_size = 11))

# Unicode escapes keep the script portable across locales/encodings
# (\u0394 = Greek capital delta, \u2265 = greater-than-or-equal sign)
family_colors <- c(
  "\u0394ex2*" = "#b2182b",
  "\u0394ex5-6" = "#2166ac",
  "\u0394ex12" = "#1b7837"
)

group_levels <- c("B-ALL (diagnosis)", "EBV lymphocytes (GTEx)")
group_colors <- set_names(c("#b2182b", "#4d4d4d"), group_levels)
```

## CD22 canonical transcript

ENST00000085219 (CD22-201, Ensembl canonical), GRCh38, + strand. Exon
numbering matches the paper: exon 2 carries the AUG start codon.
Coordinates are 1-based; Shiba intron coordinates are written as
<upstream exon end>-<downstream exon start>, so they match these
directly.

``` r
cd22_exons <- tribble(
  ~exon, ~start,   ~end,     ~domain,
  1,     35329187, 35329230, "5' UTR",
  2,     35332019, 35332074, "AUG / signal peptide",
  3,     35332547, 35332924, "Ig domain 1 (V-set)",
  4,     35336036, 35336341, "Ig domain 2",
  5,     35337755, 35338021, "Ig domain 3",
  6,     35338168, 35338431, "Ig domain 4",
  7,     35340881, 35341138, "Ig domain 5",
  8,     35341343, 35341606, "Ig domain 6",
  9,     35341702, 35341965, "Ig domain 7",
  10,    35344829, 35344925, "",
  11,    35345051, 35345126, "",
  12,    35345602, 35345720, "",
  13,    35346151, 35346235, "",
  14,    35346566, 35347361, "cytoplasmic tail / 3' UTR"
)

exon_start <- set_names(cd22_exons$start, cd22_exons$exon)
exon_end <- set_names(cd22_exons$end, cd22_exons$exon)

# Build the Shiba pos_id expected for skipping a run of canonical exons.
# skipped: vector of exon numbers that are skipped (consecutive)
# acceptor: optional alternative acceptor coordinate (default: next exon start)
make_skip_pos_id <- function(skipped, acceptor = NULL) {
  first_skipped <- min(skipped)
  last_skipped <- max(skipped)
  donor <- exon_end[[as.character(first_skipped - 1)]]
  if (is.null(acceptor)) acceptor <- exon_start[[as.character(last_skipped + 1)]]
  exons <- str_c(exon_start[as.character(skipped)], "-", exon_end[as.character(skipped)],
                 collapse = ";")
  event_type <- if_else(length(skipped) == 1, "SE", "MSE")
  str_glue("{event_type}@chr19@{exons}@{donor}-{acceptor}")
}
```

## Publication Events

Exon 3 has tandem acceptors at 35,332,547 and 35,332,553 (6 nt apart)
that are both used even when exon 2 is included, so both are shown as
“Δex2”. Acceptors further into exon 3 (+47 nt, +106 nt) are candidates
for the paper’s “Δex2alt” (alternative 3’ splice site in exon 3).

``` r
target_events <- tribble(
  ~variant,                        ~family,  ~skipped, ~acceptor,
  "\u0394ex2 (E3 acceptor 547)",        "\u0394ex2*",  list(2),     NULL,
  "\u0394ex2 (E3 acceptor 553, +6 nt)", "\u0394ex2*",  list(2),     35332553,
  "\u0394ex2alt (E3 acceptor +47 nt)",  "\u0394ex2*",  list(2),     35332594,
  "\u0394ex2alt (E3 acceptor +106 nt)", "\u0394ex2*",  list(2),     35332653,
  "\u0394ex2-3",                        "\u0394ex2*",  list(2:3),   NULL,
  "\u0394ex2-4",                        "\u0394ex2*",  list(2:4),   NULL,
  "\u0394ex2-6",                        "\u0394ex2*",  list(2:6),   NULL,
  "\u0394ex5-6",                        "\u0394ex5-6", list(5:6),   NULL,
  "\u0394ex12",                         "\u0394ex12",  list(12),    NULL
) |>
  mutate(
    skipped = map(skipped, unlist),
    pos_id = map2_chr(skipped, acceptor, make_skip_pos_id),
    variant = fct_inorder(variant)
  )
```

# Read data ———————————————————————

``` r
sample_cols <- str_subset(names(psi_wide), "^SRR")
lcl_runs_file <- "~/splicing-compendium/v1_splice_compendium_zenodo/GTEx_EBV_Lymphocytes.tsv"

if (file.exists(lcl_runs_file)) {
  lcl_runs <- read_lines(lcl_runs_file) |> str_trim() |> discard(\(x) x == "")
} else {
  lcl_runs <- setdiff(sample_cols, ball_metadata$Run)
  message("No ", lcl_runs_file, "; treating ", length(lcl_runs),
          " non-B-ALL sample columns as EBV lymphocytes")
}

sample_info <- bind_rows(
  ball_metadata |>
    select(Run, patient, concordance_group, compartment) |>
    mutate(cohort = "B-ALL"),
  tibble(Run = lcl_runs, patient = lcl_runs,
         concordance_group = "gtex_lcl", cohort = "EBV lymphocytes")
) |>
  filter(Run %in% sample_cols) |>
  mutate(
    concordance_group = factor(
      concordance_group,
      levels = c("diagnosis_primary", "diagnosis_replicate",
                 "relapse_paired", "relapse_unpaired", "gtex_lcl")
    ),
    # comparison group: one diagnosis sample per B-ALL patient vs. all LCLs
    group = case_when(
      concordance_group == "diagnosis_primary" ~ group_levels[1],
      concordance_group == "gtex_lcl" ~ group_levels[2]
    ) |> factor(levels = group_levels)
  )

unassigned <- setdiff(sample_cols, sample_info$Run)
if (length(unassigned) > 0) {
  warning(length(unassigned), " sample columns are in neither the B-ALL metadata ",
          "nor the LCL list and are ignored")
}

psi_long <- psi_wide |>
  pivot_longer(cols = all_of(sample_cols), names_to = "Run", values_to = "PSI") |>
  inner_join(sample_info, by = "Run")

message("Events: ", n_distinct(psi_long$pos_id),
        "  B-ALL samples: ", sum(sample_info$cohort == "B-ALL"),
        "  EBV lymphocyte samples: ", sum(sample_info$cohort == "EBV lymphocytes"))
```

    Events: 310  B-ALL samples: 261  EBV lymphocyte samples: 144

# Sample-level coverage check —————————————————

A sample with almost no quantified CD22 events either does not express
CD22 or is not B-lineage (e.g. an unrecognised T-ALL), so it is flagged
and excluded from the summaries.

``` r
sample_coverage <- psi_long |>
  group_by(Run, cohort, patient, concordance_group, compartment) |>
  summarise(n_events_quantified = sum(!is.na(PSI)), .groups = "drop") |>
  mutate(low_coverage = n_events_quantified < min_quantified_events) |>
  arrange(n_events_quantified)

low_coverage_runs <- sample_coverage |>
  filter(low_coverage) |>
  pull(Run)

write_tsv(sample_coverage |> filter(low_coverage),
          file.path(out_dir, "low_coverage_samples.tsv"))

message("Low-coverage samples excluded: ", length(low_coverage_runs))
```

    Low-coverage samples excluded: 4

``` r
psi_long <- psi_long |>
  filter(!Run %in% low_coverage_runs)
```

# Target event PSI ————————————————————–

``` r
missing_targets <- setdiff(target_events$pos_id, psi_wide$pos_id)
if (length(missing_targets) > 0) {
  warning("Target events not found in the PSI matrix:\n",
          str_c(missing_targets, collapse = "\n"))
}

target_psi <- psi_long |>
  inner_join(target_events |> select(variant, family, pos_id), by = "pos_id") |>
  mutate(skip_fraction = 1 - PSI)
```

# comparison set: B-ALL diagnosis (one per patient) and EBV lymphocytes

``` r
comparison_psi <- target_psi |>
  filter(!is.na(group))

n_per_group <- comparison_psi |>
  distinct(group, Run) |>
  count(group, name = "n_samples")
```

# Per-group summary ————————————————————-

``` r
event_summary <- comparison_psi |>
  group_by(variant, family, pos_id, label, group) |>
  summarise(
    n_quantified = sum(!is.na(skip_fraction)),
    median_skip = median(skip_fraction, na.rm = TRUE),
    q25_skip = quantile(skip_fraction, 0.25, na.rm = TRUE),
    q75_skip = quantile(skip_fraction, 0.75, na.rm = TRUE),
    max_skip = max(skip_fraction, na.rm = TRUE),
    pct_skip_ge_05 = 100 * mean(skip_fraction >= 0.05, na.rm = TRUE),
    pct_skip_ge_10 = 100 * mean(skip_fraction >= 0.10, na.rm = TRUE),
    pct_skip_ge_25 = 100 * mean(skip_fraction >= 0.25, na.rm = TRUE),
    pct_skip_ge_50 = 100 * mean(skip_fraction >= 0.50, na.rm = TRUE),
    .groups = "drop"
  ) |>
  left_join(n_per_group, by = "group") |>
  mutate(pct_quantified = 100 * n_quantified / n_samples) |>
  arrange(variant, group)

write_tsv(event_summary, file.path(out_dir, "cd22_target_event_summary_by_group.tsv"))
```

# B-ALL vs. EBV lymphocytes: tests ———————————————-

Two-sided Wilcoxon rank-sum test per event, BH-adjusted across the
target events. Effect size: Cliff’s delta (-1 to 1) computed from the
Wilcoxon W; positive = more skipping in B-ALL.

``` r
compare_groups <- function(ball, lcl) {
  ball <- ball[!is.na(ball)]
  lcl <- lcl[!is.na(lcl)]
  if (length(ball) < 5 || length(lcl) < 5) {
    return(tibble(n_ball = length(ball), n_lcl = length(lcl),
                  cliffs_delta = NA_real_, p_value = NA_real_))
  }
  test <- suppressWarnings(wilcox.test(ball, lcl, exact = FALSE))
  tibble(
    n_ball = length(ball),
    n_lcl = length(lcl),
    cliffs_delta = 2 * unname(test$statistic) / (length(ball) * length(lcl)) - 1,
    p_value = test$p.value
  )
}

ball_vs_lcl <- comparison_psi |>
  group_by(variant, family, pos_id, label) |>
  summarise(
    median_skip_ball = median(skip_fraction[group == group_levels[1]], na.rm = TRUE),
    median_skip_lcl = median(skip_fraction[group == group_levels[2]], na.rm = TRUE),
    pct_ge_10_ball = 100 * mean(skip_fraction[group == group_levels[1]] >= 0.10, na.rm = TRUE),
    pct_ge_10_lcl = 100 * mean(skip_fraction[group == group_levels[2]] >= 0.10, na.rm = TRUE),
    test = list(compare_groups(skip_fraction[group == group_levels[1]],
                               skip_fraction[group == group_levels[2]])),
    .groups = "drop"
  ) |>
  unnest(test) |>
  mutate(
    delta_median_skip = median_skip_ball - median_skip_lcl,
    p_adj = p.adjust(p_value, method = "BH"),
    direction = case_when(
      p_adj >= 0.05 ~ "no difference",
      delta_median_skip > 0 ~ "higher in B-ALL",
      TRUE ~ "higher in EBV lymphocytes"
    )
  ) |>
  relocate(delta_median_skip, cliffs_delta, p_adj, direction, .after = median_skip_lcl)

write_tsv(ball_vs_lcl, file.path(out_dir, "cd22_ball_vs_lcl_tests.tsv"))
print(ball_vs_lcl |> select(variant, median_skip_ball, median_skip_lcl,
                            delta_median_skip, cliffs_delta, p_adj))
```

    # A tibble: 9 × 6
      variant        median_skip_ball median_skip_lcl delta_median_skip cliffs_delta
      <fct>                     <dbl>           <dbl>             <dbl>        <dbl>
    1 Δex2 (E3 acce…           0.135           0.120             0.0147       0.0585
    2 Δex2 (E3 acce…           0.357           0.227             0.130        0.570 
    3 Δex2alt (E3 a…           0.0622          0.0489            0.0133       0.0417
    4 Δex2alt (E3 a…           0.0750          0.191            -0.116       -0.503 
    5 Δex2-3                   0.164           0.0419            0.122        0.776 
    6 Δex2-4                   0.0602          0.0153            0.0450       0.644 
    7 Δex2-6                   0.417           0.0511            0.366        0.864 
    8 Δex5-6                   0.0985          0.0607            0.0377       0.654 
    9 Δex12                    0.183           0.0541            0.129        0.830 
    # ℹ 1 more variable: p_adj <dbl>

# Gene-wide background: every CD22 event —————————————-

Because B-ALL and GTEx differ in center and library prep, compare each
target event’s B-ALL vs. EBV shift with the shift seen across all CD22
events.

``` r
all_event_comparison <- psi_long |>
  filter(!is.na(group)) |>
  group_by(event_type, label, pos_id) |>
  filter(sum(!is.na(PSI[group == group_levels[1]])) >= min_samples_per_group,
         sum(!is.na(PSI[group == group_levels[2]])) >= min_samples_per_group) |>
  summarise(
    median_psi_ball = median(PSI[group == group_levels[1]], na.rm = TRUE),
    median_psi_lcl = median(PSI[group == group_levels[2]], na.rm = TRUE),
    test = list(compare_groups(PSI[group == group_levels[1]],
                               PSI[group == group_levels[2]])),
    .groups = "drop"
  ) |>
  unnest(test) |>
  mutate(
    delta_psi = median_psi_ball - median_psi_lcl,
    p_adj = p.adjust(p_value, method = "BH"),
    # percentile of |delta PSI| among all tested CD22 events
    abs_delta_percentile = 100 * percent_rank(abs(delta_psi))
  ) |>
  left_join(target_events |> select(pos_id, variant, family), by = "pos_id") |>
  arrange(desc(abs(delta_psi)))

write_tsv(all_event_comparison, file.path(out_dir, "cd22_all_events_ball_vs_lcl.tsv"))

message("CD22 events in background: ", nrow(all_event_comparison),
        "; |median dPSI| > 0.1 in ",
        round(100 * mean(abs(all_event_comparison$delta_psi) > 0.1)), "%")
```

    CD22 events in background: 250; |median dPSI| > 0.1 in 53%

# Figure 1: CD22 exon map with the skipping events —————————–

Exons are drawn at equal width (not to genomic scale) so short exons are
visible. Each event gets its own lane above the gene model: the bar runs
from the donor to the acceptor it joins, and line width scales with
median B-ALL skipping.

``` r
exon_layout <- cd22_exons |>
  mutate(
    x_start = (exon - 1) * 1.5,
    x_end = x_start + 1,
    x_mid = (x_start + x_end) / 2
  )

# x position of a genomic coordinate: interpolate inside the exon it falls in
coord_to_x <- function(coord) {
  map_dbl(coord, \(pos) {
    hit <- exon_layout |> filter(start <= pos, end >= pos)
    if (nrow(hit) == 0) return(NA_real_)
    hit$x_start + (pos - hit$start) / (hit$end - hit$start)
  })
}

lane_data <- target_events |>
  mutate(
    junction = str_match(pos_id, "@(\\d+)-(\\d+)$"),
    donor = as.numeric(junction[, 2]),
    acceptor_pos = as.numeric(junction[, 3]),
    x = coord_to_x(donor),
    xend = coord_to_x(acceptor_pos),
    lane = 0.9 + 0.45 * (rev(seq_len(n())) - 1)
  ) |>
  select(-junction) |>
  left_join(ball_vs_lcl |> select(variant, median_skip_ball, median_skip_lcl, p_adj),
            by = "variant") |>
  mutate(label = str_glue(
    "{variant}: B-ALL {scales::percent(median_skip_ball, 1)} vs. ",
    "EBV {scales::percent(median_skip_lcl, 1)}",
    "{if_else(p_adj < 0.05, '', '  (n.s.)')}"
  ))

fig1 <- ggplot() +
  geom_segment(
    aes(x = 0, xend = max(exon_layout$x_end), y = 0, yend = 0),
    color = "grey60"
  ) +
  geom_rect(
    data = exon_layout,
    aes(xmin = x_start, xmax = x_end, ymin = -0.3, ymax = 0.3,
        fill = exon %in% c(2, 5, 6, 12)),
    color = "grey20"
  ) +
  geom_text(data = exon_layout, aes(x = x_mid, y = 0, label = exon), size = 3.2) +
  # dotted drops from each lane to the donor and acceptor positions
  geom_segment(data = lane_data, aes(x = x, xend = x, y = 0.32, yend = lane, color = family),
               linewidth = 0.3, linetype = "dotted") +
  geom_segment(data = lane_data, aes(x = xend, xend = xend, y = 0.32, yend = lane, color = family),
               linewidth = 0.3, linetype = "dotted") +
  geom_segment(data = lane_data,
               aes(x = x, xend = xend, y = lane, yend = lane,
                   color = family, linewidth = median_skip_ball),
               lineend = "round") +
  geom_text(data = lane_data, aes(x = xend + 0.25, y = lane, label = label, color = family),
            hjust = 0, size = 3, show.legend = FALSE) +
  scale_fill_manual(values = c(`TRUE` = "#f4a582", `FALSE` = "grey90"), guide = "none") +
  scale_color_manual(values = family_colors) +
  scale_linewidth(range = c(0.5, 4), labels = scales::percent) +
  labs(
    title = "CD22 skipping events quantified by Shiba: pediatric B-ALL vs. EBV lymphocytes",
    subtitle = str_glue("Each bar joins the donor and acceptor of one skipping junction; ",
                        "width = median B-ALL skipping (1 - PSI). Labels give median skipping ",
                        "per group.\nExons not to scale; shaded exons are those skipped in the ",
                        "reported isoforms. n.s. = BH-adjusted p ≥ 0.05."),
    color = "Isoform family", linewidth = "Median B-ALL skipping"
  ) +
  coord_cartesian(xlim = c(0, max(exon_layout$x_end) + 5), clip = "off") +
  theme_void(base_size = 11) +
  theme(legend.position = "bottom", plot.margin = margin(10, 10, 10, 10))

print(fig1)
```

![](splicing_biology_CD22_concordance_files/figure-commonmark/unnamed-chunk-9-1.png)

# Figure 2: skipping fraction per event, B-ALL vs. EBV ————————–

``` r
test_labels <- ball_vs_lcl |>
  mutate(test_label = str_glue("Δ = {sprintf('%+.0f', 100 * delta_median_skip)} pts\n",
                               "p.adj = {format.pval(p_adj, digits = 2, eps = 1e-10)}"))

fig2 <- comparison_psi |>
  filter(!is.na(skip_fraction)) |>
  ggplot(aes(x = variant, y = skip_fraction, color = group)) +
  geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75,
                                             seed = 1),
             alpha = 0.3, size = 0.8) +
  geom_boxplot(aes(group = interaction(variant, group)),
               position = position_dodge(width = 0.75),
               outlier.shape = NA, fill = NA, width = 0.6, color = "grey15") +
  geom_hline(yintercept = 0.10, linetype = "dashed", color = "grey50") +
  geom_text(data = test_labels,
            aes(x = variant, y = 1.09, label = test_label),
            inherit.aes = FALSE, size = 2.5, lineheight = 0.85) +
  scale_y_continuous(labels = scales::percent, breaks = seq(0, 1, 0.25),
                     limits = c(0, 1.15)) +
  scale_color_manual(values = group_colors) +
  labs(
    title = "CD22 exon skipping: pediatric B-ALL at diagnosis vs. EBV-transformed lymphocytes",
    subtitle = str_glue("Each point is one sample; dashed line = 10% skipping. ",
                        "Δ = difference in median skipping (percentage points); ",
                        "two-sided Wilcoxon rank-sum, BH-adjusted"),
    x = NULL, y = "Skipping fraction (1 - PSI)", color = NULL
  ) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1),
        legend.position = "bottom")

print(fig2)
```

![](splicing_biology_CD22_concordance_files/figure-commonmark/unnamed-chunk-10-1.png)

# Figure 3: prevalence at several thresholds, by group ————————–

``` r
prevalence <- comparison_psi |>
  filter(!is.na(skip_fraction)) |>
  cross_join(tibble(threshold = skip_thresholds)) |>
  group_by(variant, family, group, threshold) |>
  summarise(pct_samples = 100 * mean(skip_fraction >= threshold), .groups = "drop") |>
  mutate(threshold = factor(str_c("Skipping ≥ ", scales::percent(threshold)),
                            levels = str_c("Skipping ≥ ",
                                           scales::percent(skip_thresholds))))

fig3 <- prevalence |>
  ggplot(aes(x = variant, y = pct_samples, fill = group)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  facet_wrap(~ threshold, ncol = 1) +
  scale_fill_manual(values = group_colors) +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) +
  labs(
    title = "How often each CD22 skipping event is detected",
    subtitle = "Percent of samples (quantified for that event) at or above each skipping threshold",
    x = NULL, y = "% of samples", fill = NULL
  ) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1),
        legend.position = "bottom")

print(fig3)
```

![](splicing_biology_CD22_concordance_files/figure-commonmark/unnamed-chunk-11-1.png)

# Figure 4: per-sample heatmap —————————————————

Samples ordered within each group by Δex2-6 skipping, the isoform the
paper reports as most common.

``` r
sample_order <- comparison_psi |>
  filter(variant == "Δex2-6") |>
  arrange(group, skip_fraction) |>
  pull(Run)

fig4 <- comparison_psi |>
  mutate(Run = factor(Run, levels = union(sample_order, unique(Run)))) |>
  ggplot(aes(x = Run, y = fct_rev(variant), fill = skip_fraction)) +
  geom_tile() +
  facet_grid(~ group, scales = "free_x", space = "free_x") +
  scale_fill_viridis_c(option = "magma", direction = -1, labels = scales::percent,
                       na.value = "grey85", limits = c(0, 1)) +
  labs(
    title = "CD22 skipping per sample",
    subtitle = "Columns = samples, ordered within each group by Δex2-6 skipping; grey = not quantified (< 10 reads)",
    x = "Samples", y = NULL, fill = "Skipping\n(1 - PSI)"
  ) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        panel.grid = element_blank(), strip.text = element_text(size = 11))

print(fig4)
```

![](splicing_biology_CD22_concordance_files/figure-commonmark/unnamed-chunk-12-1.png)

# Figure 5: diagnosis vs relapse (paired patients) ——————————

``` r
paired_psi <- target_psi |>
  filter(concordance_group %in% c("diagnosis_primary", "relapse_paired")) |>
  group_by(patient) |>
  filter(any(concordance_group == "relapse_paired")) |>
  ungroup() |>
  mutate(timepoint = if_else(concordance_group == "diagnosis_primary",
                             "Diagnosis", "Relapse")) |>
  # a few patients have two relapse samples: average them
  group_by(patient, variant, family, timepoint) |>
  summarise(skip_fraction = mean(skip_fraction, na.rm = TRUE), .groups = "drop") |>
  mutate(skip_fraction = na_if(skip_fraction, NaN))

paired_tests <- paired_psi |>
  pivot_wider(names_from = timepoint, values_from = skip_fraction) |>
  filter(!is.na(Diagnosis), !is.na(Relapse)) |>
  group_by(variant, family) |>
  summarise(
    n_pairs = n(),
    median_diagnosis = median(Diagnosis),
    median_relapse = median(Relapse),
    median_change = median(Relapse - Diagnosis),
    p_value = if (n() >= 5) {
      suppressWarnings(wilcox.test(Relapse, Diagnosis, paired = TRUE)$p.value)
    } else NA_real_,
    .groups = "drop"
  ) |>
  mutate(p_adj = p.adjust(p_value, method = "BH"))

write_tsv(paired_tests, file.path(out_dir, "cd22_diagnosis_vs_relapse_tests.tsv"))

fig5 <- paired_psi |>
  filter(!is.na(skip_fraction)) |>
  group_by(patient, variant) |>
  filter(n() == 2) |>
  ungroup() |>
  ggplot(aes(x = timepoint, y = skip_fraction)) +
  geom_line(aes(group = patient), color = "grey60", alpha = 0.6) +
  geom_point(aes(color = family), size = 1.2, alpha = 0.8) +
  geom_text(
    data = paired_tests,
    aes(x = 1.5, y = 1.05,
        label = str_glue("n = {n_pairs}, BH p = {signif(p_adj, 2)}")),
    size = 2.6
  ) +
  facet_wrap(~ variant, nrow = 2) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1.1)) +
  scale_color_manual(values = family_colors, guide = "none") +
  labs(
    title = "CD22 skipping at diagnosis vs. relapse (same patients)",
    subtitle = "TARGET relapses followed chemotherapy, not CD22-directed therapy; Wilcoxon signed-rank test",
    x = NULL, y = "Skipping fraction (1 - PSI)"
  )

print(fig5)
```

![](splicing_biology_CD22_concordance_files/figure-commonmark/unnamed-chunk-13-1.png)

# Figure 6: target events against every CD22 event ——————————

x = median PSI in EBV lymphocytes, y = median PSI in B-ALL. Points far
from the diagonal differ between groups; target events are labelled.

``` r
fig6 <- all_event_comparison |>
  mutate(is_target = !is.na(variant)) |>
  arrange(is_target) |>
  ggplot(aes(x = median_psi_lcl, y = median_psi_ball)) +
  geom_abline(slope = 1, intercept = 0, color = "grey40") +
  geom_abline(slope = 1, intercept = c(-0.1, 0.1), color = "grey60", linetype = "dashed") +
  geom_point(aes(color = if_else(is_target, family, "Other CD22 events"),
                 size = is_target, alpha = is_target)) +
  ggrepel::geom_text_repel(
    data = \(d) filter(d, is_target),
    aes(label = variant, color = family),
    size = 2.8, min.segment.length = 0, seed = 1, max.overlaps = Inf,
    box.padding = 0.4, show.legend = FALSE
  ) +
  scale_color_manual(values = c(family_colors, "Other CD22 events" = "grey70")) +
  scale_size_manual(values = c(`TRUE` = 2.6, `FALSE` = 1.2), guide = "none") +
  scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.6), guide = "none") +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(
    title = "Target events vs. all CD22 splicing events",
    subtitle = str_glue("{nrow(all_event_comparison)} CD22 events quantified in ≥ ",
                        "{min_samples_per_group} samples per group; dashed lines = ±0.1 PSI.\n",
                        "Lower PSI in B-ALL (below the diagonal) = more skipping in B-ALL."),
    x = "Median PSI, EBV lymphocytes (GTEx)", y = "Median PSI, B-ALL at diagnosis",
    color = NULL
  ) +
  theme(legend.position = "bottom")

print(fig6)
```

![](splicing_biology_CD22_concordance_files/figure-commonmark/unnamed-chunk-14-1.png)

# Unannotated CD22 events (candidate novel / leukemia-specific isoforms) ——–

``` r
unannotated_summary <- all_event_comparison |>
  filter(label == "unannotated") |>
  select(event_type, pos_id, n_ball, n_lcl, median_psi_ball, median_psi_lcl,
         delta_psi, cliffs_delta, p_adj) |>
  arrange(p_adj, desc(abs(delta_psi)))

write_tsv(unannotated_summary, file.path(out_dir, "cd22_unannotated_events.tsv"))
```

# Save figures ——————————————————————-

``` r
save_fig <- function(plot, name, width, height) {
  ggsave(file.path(out_dir, str_c(name, ".png")), plot,
         width = width, height = height, dpi = 300, bg = "white")
  ggsave(file.path(out_dir, str_c(name, ".pdf")), plot,
         width = width, height = height, device = cairo_pdf)
}

save_fig(fig1, "fig1_cd22_event_map", 12, 5.5)
```

    Warning in grSoftVersion(): unable to load shared object '/Library/Frameworks/R.framework/Resources/modules//R_X11.so':
      dlopen(/Library/Frameworks/R.framework/Resources/modules//R_X11.so, 0x0006): Library not loaded: /opt/X11/lib/libSM.6.dylib
      Referenced from: <34C5A480-1AC4-30DF-83C9-30A913FC042E> /Library/Frameworks/R.framework/Versions/4.4-arm64/Resources/modules/R_X11.so
      Reason: tried: '/opt/X11/lib/libSM.6.dylib' (no such file), '/System/Volumes/Preboot/Cryptexes/OS/opt/X11/lib/libSM.6.dylib' (no such file), '/opt/X11/lib/libSM.6.dylib' (no such file), '/Library/Frameworks/R.framework/Resources/lib/libSM.6.dylib' (no such file), '/Library/Java/JavaVirtualMachines/jdk-11.0.18+10/Contents/Home/lib/server/libSM.6.dylib' (no such file)

    Warning in cairoVersion(): unable to load shared object '/Library/Frameworks/R.framework/Resources/library/grDevices/libs//cairo.so':
      dlopen(/Library/Frameworks/R.framework/Resources/library/grDevices/libs//cairo.so, 0x0006): Library not loaded: /opt/X11/lib/libXrender.1.dylib
      Referenced from: <CD76626B-D45F-32D3-92D5-A00446919021> /Library/Frameworks/R.framework/Versions/4.4-arm64/Resources/library/grDevices/libs/cairo.so
      Reason: tried: '/opt/X11/lib/libXrender.1.dylib' (no such file), '/System/Volumes/Preboot/Cryptexes/OS/opt/X11/lib/libXrender.1.dylib' (no such file), '/opt/X11/lib/libXrender.1.dylib' (no such file), '/Library/Frameworks/R.framework/Resources/lib/libXrender.1.dylib' (no such file), '/Library/Java/JavaVirtualMachines/jdk-11.0.18+10/Contents/Home/lib/server/libXrender.1.dylib' (no such file)

    Warning in device(filename =
    "results/cd22_concordance/fig1_cd22_event_map.pdf", : failed to load cairo DLL

``` r
save_fig(fig2, "fig2_skipping_ball_vs_lcl", 12, 6.5)
```

    Warning in device(filename =
    "results/cd22_concordance/fig2_skipping_ball_vs_lcl.pdf", : failed to load
    cairo DLL

``` r
save_fig(fig3, "fig3_skipping_prevalence", 10, 8)
```

    Warning in device(filename =
    "results/cd22_concordance/fig3_skipping_prevalence.pdf", : failed to load cairo
    DLL

``` r
save_fig(fig4, "fig4_per_sample_heatmap", 12, 4.5)
```

    Warning in device(filename =
    "results/cd22_concordance/fig4_per_sample_heatmap.pdf", : failed to load cairo
    DLL

``` r
save_fig(fig5, "fig5_diagnosis_vs_relapse", 12, 6.5)
```

    Warning in device(filename =
    "results/cd22_concordance/fig5_diagnosis_vs_relapse.pdf", : failed to load
    cairo DLL

``` r
save_fig(fig6, "fig6_all_cd22_events_ball_vs_lcl", 8, 8.5)
```

    Warning in device(filename =
    "results/cd22_concordance/fig6_all_cd22_events_ball_vs_lcl.pdf", : failed to
    load cairo DLL

``` r
message("Done. Outputs in ", out_dir)
```

    Done. Outputs in results/cd22_concordance

# Comparison to Prior Publication

Publication Link: https://pmc.ncbi.nlm.nih.gov/articles/PMC9780083/
Modulation of CD22 Protein Expression in Childhood Leukemia by Pervasive
Splicing Aberrations: Implications for CD22-Directed Immunotherapies

![Figure 1](103fig1.jpg)

The publication found “the CD22 Δex2\* variants comprise over half of
the CD22 transcripts in many leukemias”. Our analysis finds the Δex2-6
exceeds 50% skipping in 39% of B-ALL patients, and in no EBV sample.  
As Shiba measeures each event separately, this number is not directly
comparable to what is found in the publication.

The publication finds the Δex2-6 is the most common and most abundant
Δex2\* isoform (Figure 1 F, the light pink color). Our findings show
Δex2-6 has the highest median skipping (42%, vs. 16% for Δex2–3 and 6%
for Δex2–4), and the larget B-ALL vs. EBV difference.

The publication “detected CD22 Δex5–6 expression in 16 of 18 assessed
samples without obvious specificity for discrete B-ALL genetic
subtypes”. Our data shows 92% of B-ALL samples are \>=5% skipping. We
found 47% of B-ALL vs. 3% of EBV samples have 10% skipping.
