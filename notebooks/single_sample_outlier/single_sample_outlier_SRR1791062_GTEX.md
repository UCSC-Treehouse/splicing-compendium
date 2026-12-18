# Single-sample splicing outlier analysis

2026-12-18

``` r
library(tidyverse)

knitr::opts_chunk$set(echo = TRUE)
theme_set(theme_bw(base_size = 11))

psi_file <- "~/splicing-compendium/v1_splice_compendium_zenodo/BALL_LCL_gene_panel_psi.tsv"                   # PSI matrix from extract_psi_columns.sh
sample_id <- "SRR1791062"                                   # the single sample to test
cohort_file <- "~/splicing-compendium/v1_splice_compendium_zenodo/GTEx_EBV_Lymphocytes.tsv"            # background cohort: one SRR Run ID per line
tukey_k <- 1.5                                              # Tukey multiplier (1.5 = standard, 3 = far out)
min_cohort_n <- 20                                          # min background samples with a PSI value per event
min_iqr <- 0                                                # drop events whose background IQR is below this
min_excess <- 0                                             # min distance past the fence, in PSI points
direction <- "both"                                         # "above", "below" or "both"
top_n_plot <- 20                                            # events shown in the detail figure
out_prefix <- "outlier"                                     # prefix for the written .tsv files
results_dir <- "results"                                    # folder for written .tsv files

stopifnot(direction %in% c("above", "below", "both"))

dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
out_file <- function(suffix) {
  file.path(results_dir, str_glue("{out_prefix}_{sample_id}_{suffix}"))
}
```

## Inputs

``` r
psi_wide <- read_tsv(psi_file, show_col_types = FALSE)

annot_cols <- intersect(c("event_type", "label", "gene_name", "gene_id", "pos_id"),
                        names(psi_wide))
sample_cols <- setdiff(names(psi_wide), annot_cols)

cohort_runs <- read_lines(cohort_file) |>
  str_trim() |>
  discard(\(x) x == "" || str_starts(x, "#")) |>
  unique()

# the test sample must never sit in its own background
cohort_in_matrix <- intersect(cohort_runs, sample_cols)
background_runs <- setdiff(cohort_in_matrix, sample_id)
sample_in_cohort <- sample_id %in% cohort_in_matrix

if (!sample_id %in% sample_cols) {
  stop("Sample '", sample_id, "' is not a column in ", psi_file)
}
if (length(background_runs) < min_cohort_n) {
  stop("Only ", length(background_runs), " background samples found; ",
       "min_cohort_n is ", min_cohort_n)
}

tibble(
  item = c("PSI matrix", "Events", "Genes", "Sample of interest",
           "Cohort IDs listed", "Cohort IDs found in matrix",
           "Background samples used", "Sample was in cohort list"),
  value = c(psi_file,
            format(nrow(psi_wide), big.mark = ","),
            format(n_distinct(psi_wide$gene_name), big.mark = ","),
            sample_id,
            length(cohort_runs),
            length(cohort_in_matrix),
            length(background_runs),
            if (sample_in_cohort) "yes - excluded from background" else "no")
) |>
  knitr::kable(col.names = c("", ""))
```

|  |  |
|:---|:---|
| PSI matrix | ~/splicing-compendium/v1_splice_compendium_zenodo/BALL_LCL_gene_panel_psi.tsv |
| Events | 7,133 |
| Genes | 100 |
| Sample of interest | SRR1791062 |
| Cohort IDs listed | 144 |
| Cohort IDs found in matrix | 144 |
| Background samples used | 144 |
| Sample was in cohort list | no |

``` r
missing_cohort <- setdiff(cohort_runs, sample_cols)
if (length(missing_cohort) > 0) {
  cat("Cohort IDs not present in the PSI matrix (", length(missing_cohort), "):\n",
      str_c(missing_cohort, collapse = ", "), "\n", sep = "")
}
```

## Background distribution and Tukey fences

For every event the background quartiles are taken across the cohort
samples that have a PSI value (Shiba returns `NA` below 10 supporting
reads), and the fences are

$$\text{low} = Q_1 - k \cdot IQR, \qquad \text{high} = Q_3 + k \cdot IQR$$

with $k$ = 1.5. PSI is bounded at 0 and 1, so a fence outside that range
can never be crossed; those events are flagged rather than dropped.

``` r
background_long <- psi_wide |>
  select(all_of(annot_cols), all_of(background_runs)) |>
  pivot_longer(all_of(background_runs), names_to = "Run", values_to = "PSI")

event_stats <- background_long |>
  group_by(across(all_of(annot_cols))) |>
  summarise(
    n_background = sum(!is.na(PSI)),
    q1 = quantile(PSI, 0.25, na.rm = TRUE),
    median_psi = median(PSI, na.rm = TRUE),
    q3 = quantile(PSI, 0.75, na.rm = TRUE),
    .groups = "drop"
  ) |>
  mutate(
    iqr = q3 - q1,
    tukey_low = q1 - tukey_k * iqr,
    tukey_high = q3 + tukey_k * iqr,
    # an event whose fence falls outside [0, 1] can never produce an outlier
    fence_unreachable_high = tukey_high >= 1,
    fence_unreachable_low = tukey_low <= 0,
    zero_iqr = iqr <= 0
  )

# One row per event, so the rows are mutually exclusive and sum to the number of
# events in the matrix. PSI is bounded at 0 and 1, so a fence outside that range
# can never be crossed, and an event with an IQR of 0.25 or more has both fences
# outside it and can never be called in either direction.
status_levels <- c(
  "tested: above or below",
  "tested: above only (low fence <= 0)",
  "tested: below only (high fence >= 1)",
  "tested: no call possible (both fences outside 0-1)",
  str_glue("not tested: background n < {min_cohort_n}"),
  "not tested: no background data"
)

event_stats |>
  mutate(
    status = case_when(
      is.na(iqr) ~ status_levels[6],
      n_background < min_cohort_n ~ as.character(status_levels[5]),
      fence_unreachable_high & fence_unreachable_low ~ status_levels[4],
      fence_unreachable_high ~ status_levels[3],
      fence_unreachable_low ~ status_levels[2],
      TRUE ~ status_levels[1]
    ) |> factor(levels = status_levels)
  ) |>
  group_by(status, .drop = FALSE) |>
  summarise(
    events = n(),
    `of which zero IQR` = sum(zero_iqr, na.rm = TRUE),
    .groups = "drop"
  ) |>
  mutate(percent = round(100 * events / sum(events), 1)) |>
  knitr::kable(col.names = c("", "events", "of which zero IQR", "% of all events"))
```

|  | events | of which zero IQR | % of all events |
|:---|---:|---:|---:|
| tested: above or below | 181 | 0 | 2.5 |
| tested: above only (low fence \<= 0) | 738 | 331 | 10.3 |
| tested: below only (high fence \>= 1) | 2950 | 1911 | 41.4 |
| tested: no call possible (both fences outside 0-1) | 7 | 0 | 0.1 |
| not tested: background n \< 20 | 850 | 567 | 11.9 |
| not tested: no background data | 2407 | 0 | 33.7 |

> [!NOTE]
>
> Events with a background IQR of zero give fences equal to Q1 and Q3,
> so any nonzero difference is called an outlier. Raise `min_iqr` to
> exclude them.

## Outlier calls for SRR1791062

> [!IMPORTANT]
>
> PSI is the *inclusion* fraction, so an `above` outlier means the
> sample includes the exon(s) **more** than the cohort, and a `below`
> outlier means it skips them more. Set `direction: "below"` to hunt for
> excess skipping, which is what “aberrant splicing” usually refers to.
> Note also that most events sit close to PSI = 1 in every sample, which
> pushes the high fence past 1 and makes an `above` call impossible for
> them; the count is reported in the previous section.

Distance past the fence is reported as `excess_psi_points`, the
difference in PSI points, which is the honest scale for a bounded
proportion.

Events that are NA in the sample are dropped from the analysis. The
total number of outlier_direction events will likely be lower than the
events tested number.

``` r
sample_psi <- psi_wide |>
  select(all_of(annot_cols), PSI_sample = all_of(sample_id))

# how many events survive each filter, in order
event_stats |>
  left_join(sample_psi, by = annot_cols) |>
  mutate(
    keep_n = n_background >= min_cohort_n,
    keep_iqr = keep_n & iqr >= min_iqr,
    keep_psi = keep_iqr & !is.na(PSI_sample)
  ) |>
  summarise(
    `all events in matrix` = n(),
    `background n >= min_cohort_n` = sum(keep_n, na.rm = TRUE),
    `  and background IQR >= min_iqr` = sum(keep_iqr, na.rm = TRUE),
    `  and sample has a PSI value` = sum(keep_psi, na.rm = TRUE)
  ) |>
  pivot_longer(everything(), names_to = "filter step", values_to = "events") |>
  knitr::kable()
```

| filter step                    | events |
|:-------------------------------|-------:|
| all events in matrix           |   7133 |
| background n \>= min_cohort_n  |   3876 |
| and background IQR \>= min_iqr |   3876 |
| and sample has a PSI value     |   3322 |

``` r
results <- event_stats |>
  left_join(sample_psi, by = annot_cols) |>
  filter(n_background >= min_cohort_n, iqr >= min_iqr, !is.na(PSI_sample)) |>
  mutate(
    outlier_direction = case_when(
      PSI_sample > tukey_high ~ "above",
      PSI_sample < tukey_low ~ "below",
      TRUE ~ "within"
    ),
    fence_crossed = case_when(
      outlier_direction == "above" ~ tukey_high,
      outlier_direction == "below" ~ tukey_low,
      TRUE ~ NA_real_
    ),
    excess_psi_points = case_when(
      outlier_direction == "above" ~ PSI_sample - tukey_high,
      outlier_direction == "below" ~ tukey_low - PSI_sample,
      TRUE ~ NA_real_
    ),
    # median-centred, IQR-scaled: how many IQRs from the cohort centre
    robust_score = if_else(iqr > 0, (PSI_sample - median_psi) / iqr, NA_real_)
  )

wanted <- if (direction == "both") c("above", "below") else direction

outliers <- results |>
  filter(outlier_direction %in% wanted, excess_psi_points >= min_excess) |>
  arrange(factor(outlier_direction, levels = c("above", "below")),
          desc(excess_psi_points))

results |>
  count(outlier_direction, name = "events") |>
  mutate(percent = round(100 * events / sum(events), 1)) |>
  knitr::kable()
```

| outlier_direction | events | percent |
|:------------------|-------:|--------:|
| above             |    163 |     4.9 |
| below             |    405 |    12.2 |
| within            |   2754 |    82.9 |

### Outlier table

``` r
outlier_table <- outliers |>
  transmute(
    gene = gene_name,
    event_type,
    label,
    pos_id,
    direction = outlier_direction,
    psi_sample = round(PSI_sample, 4),
    tukey_low = round(tukey_low, 4),
    tukey_high = round(tukey_high, 4),
    excess_psi_points = round(excess_psi_points, 4),
    robust_score = round(robust_score, 2),
    cohort_q1 = round(q1, 4),
    cohort_median = round(median_psi, 4),
    cohort_q3 = round(q3, 4),
    cohort_iqr = round(iqr, 4),
    n_background
  )

write_tsv(outlier_table, out_file("outlier_events.tsv"))
write_tsv(results, out_file("all_events.tsv"))

outlier_table
```

| gene | event_type | label | pos_id | direction | psi_sample | tukey_low | tukey_high | excess_psi_points | robust_score | cohort_q1 | cohort_median | cohort_q3 | cohort_iqr | n_background |
|:---|:---|:---|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| PIK3R5 | SE | unannotated | SE@chr17@8838296-8838406@8837871-8838564 | above | 0.6087 | 0.0786 | 0.3567 | 0.2520 | 5.70 | 0.1829 | 0.2124 | 0.2524 | 0.0695 | 144 |
| PIK3R4 | THREE | unannotated | THREE@chr3@130736827-130744486@130736002-130744486 | above | 0.2143 | 0.0000 | 0.0000 | 0.2143 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 139 |
| RPTOR | THREE | unannotated | THREE@chr17@80893865-80900634@80893865-80908811 | above | 0.2857 | -0.0469 | 0.0781 | 0.2076 | 9.14 | 0.0000 | 0.0000 | 0.0312 | 0.0312 | 141 |
| MAP2K4 | FIVE | unannotated | FIVE@chr17@12125735-12129139@12125371-12129139 | above | 0.2759 | -0.0420 | 0.0699 | 0.2059 | 9.86 | 0.0000 | 0.0000 | 0.0280 | 0.0280 | 144 |
| MAP2K4 | SE | unannotated | SE@chr17@12125621-12125735@12125371-12129139 | above | 0.3000 | -0.0361 | 0.0968 | 0.2032 | 8.20 | 0.0137 | 0.0279 | 0.0470 | 0.0332 | 144 |
| KRAS | SE | unannotated | SE@chr12@25213114-25213153@25209911-25225614 | above | 0.2113 | -0.0065 | 0.0108 | 0.2005 | 49.12 | 0.0000 | 0.0000 | 0.0043 | 0.0043 | 144 |
| KRAS | SE | annotated | SE@chr12@25213114-25213206@25209911-25225614 | above | 0.2000 | -0.0120 | 0.0199 | 0.1801 | 25.09 | 0.0000 | 0.0000 | 0.0080 | 0.0080 | 144 |
| PIK3CG | FIVE | unannotated | FIVE@chr7@106905012-106905109@106886292-106905109 | above | 0.1765 | 0.0000 | 0.0000 | 0.1765 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 102 |
| MAP2K4 | THREE | unannotated | THREE@chr17@12125371-12125621@12125371-12129139 | above | 0.3226 | -0.0740 | 0.1591 | 0.1635 | 4.86 | 0.0134 | 0.0396 | 0.0717 | 0.0583 | 144 |
| PIK3R5 | FIVE | annotated | FIVE@chr17@8837871-8838296@8837871-8838564 | above | 0.6897 | 0.1264 | 0.5276 | 0.1621 | 3.63 | 0.2768 | 0.3259 | 0.3771 | 0.1003 | 144 |
| MAP2K4 | SE | unannotated | SE@chr17@12125621-12125730@12125371-12129139 | above | 0.2500 | -0.0403 | 0.0914 | 0.1586 | 6.89 | 0.0091 | 0.0231 | 0.0420 | 0.0329 | 144 |
| PIK3C3 | SE | unannotated | SE@chr18@42045374-42048544@42043817-42049531 | above | 0.1515 | 0.0000 | 0.0000 | 0.1515 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| TSC1 | THREE | unannotated | THREE@chr9@132939276-132944543@132935095-132944543 | above | 0.1500 | 0.0000 | 0.0000 | 0.1500 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 117 |
| PIK3C3 | SE | unannotated | SE@chr18@42047588-42048544@42043817-42049531 | above | 0.1385 | 0.0000 | 0.0000 | 0.1385 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| HDAC7 | AFE | annotated | AFE@chr12@47798972-47820483@47798972-47819767 | above | 0.1333 | 0.0000 | 0.0000 | 0.1333 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 34 |
| MDM2 | SE | unannotated | SE@chr12@68808985-68809086@68808491-68809208 | above | 0.6397 | 0.0483 | 0.5170 | 0.1227 | 3.03 | 0.2240 | 0.2841 | 0.3412 | 0.1172 | 138 |
| PIK3CG | THREE | annotated | THREE@chr7@106882207-106882533@106882207-106883033 | above | 0.1203 | 0.0000 | 0.0000 | 0.1203 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 109 |
| PIK3R2 | THREE | annotated | THREE@chr19@18163388-18166023@18163388-18166160 | above | 0.1600 | -0.0248 | 0.0413 | 0.1187 | 9.68 | 0.0000 | 0.0000 | 0.0165 | 0.0165 | 142 |
| NTRK1 | THREE | unannotated | THREE@chr1@156787174-156791665@156787174-156791697 | above | 0.1152 | 0.0000 | 0.0000 | 0.1152 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| MDM2 | SE | unannotated | SE@chr12@68809016-68809086@68808491-68809208 | above | 0.6397 | 0.0474 | 0.5251 | 0.1146 | 2.96 | 0.2265 | 0.2857 | 0.3460 | 0.1194 | 138 |
| CCND3 | SE | unannotated | SE@chr6@41937594-41940585@41937394-42048501 | above | 0.6281 | 0.1145 | 0.5167 | 0.1114 | 3.06 | 0.2653 | 0.3200 | 0.3659 | 0.1005 | 37 |
| PIK3CG | SE | unannotated | SE@chr7@106889233-106905012@106886292-106905109 | above | 0.1111 | 0.0000 | 0.0000 | 0.1111 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 102 |
| KRAS | SE | annotated | SE@chr12@25213114-25215560@25209911-25225614 | above | 0.1765 | -0.0240 | 0.0708 | 0.1057 | 6.47 | 0.0115 | 0.0230 | 0.0352 | 0.0237 | 144 |
| CCND2 | FIVE | unannotated | FIVE@chr12@4290449-4299860@4288990-4299860 | above | 0.1176 | -0.0075 | 0.0126 | 0.1051 | 22.93 | 0.0000 | 0.0025 | 0.0050 | 0.0050 | 144 |
| PIK3CG | SE | unannotated | SE@chr7@106904890-106905012@106886292-106905109 | above | 0.1040 | 0.0000 | 0.0000 | 0.1040 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 102 |
| PIK3CD | FIVE | annotated | FIVE@chr1@9716241-9716440@9716078-9716440 | above | 0.1310 | -0.0168 | 0.0279 | 0.1031 | 11.32 | 0.0000 | 0.0046 | 0.0112 | 0.0112 | 141 |
| PIK3CG | SE | unannotated | SE@chr7@106889422-106905012@106886292-106905109 | above | 0.1483 | -0.0286 | 0.0477 | 0.1006 | 7.77 | 0.0000 | 0.0000 | 0.0191 | 0.0191 | 102 |
| PIK3CG | SE | unannotated | SE@chr7@106904761-106905012@106886292-106905109 | above | 0.0968 | 0.0000 | 0.0000 | 0.0968 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 102 |
| PIK3CG | SE | unannotated | SE@chr7@106904980-106905012@106886292-106905109 | above | 0.0968 | 0.0000 | 0.0000 | 0.0968 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 102 |
| PIK3R1 | SE | unannotated | SE@chr5@68242956-68243145@68227009-68273390 | above | 0.0886 | 0.0000 | 0.0000 | 0.0886 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| PIK3R1 | SE | unannotated | SE@chr5@68254319-68254491@68227009-68273390 | above | 0.0846 | 0.0000 | 0.0000 | 0.0846 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| STAT2 | FIVE | unannotated | FIVE@chr12@56257361-56257665@56257361-56257828 | above | 0.0833 | 0.0000 | 0.0000 | 0.0833 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 130 |
| HDAC7 | MSE | unannotated | MSE@chr12@47802224-47802274;47814635-47814794@47798972-47819767 | above | 0.7468 | 0.0941 | 0.6637 | 0.0830 | 2.80 | 0.3077 | 0.3478 | 0.4501 | 0.1424 | 35 |
| BRAF | AFE | unannotated | AFE@chr7@141006535-141014911@141010617-141014551;141006535-141010419 | above | 0.1060 | -0.0140 | 0.0233 | 0.0827 | 10.86 | 0.0000 | 0.0048 | 0.0093 | 0.0093 | 144 |
| HDAC7 | MSE | annotated | MSE@chr12@47802224-47802274;47819120-47819142@47798972-47819767 | above | 0.7383 | 0.1025 | 0.6584 | 0.0798 | 2.71 | 0.3110 | 0.3617 | 0.4500 | 0.1390 | 35 |
| KRAS | MSE | unannotated | MSE@chr12@25213114-25213206;25215437-25215560@25209911-25225614 | above | 0.1250 | -0.0155 | 0.0473 | 0.0777 | 6.94 | 0.0081 | 0.0161 | 0.0238 | 0.0157 | 144 |
| HDAC7 | MSE | unannotated | MSE@chr12@47802224-47802274;47806391-47806521@47798972-47819767 | above | 0.7383 | 0.0926 | 0.6607 | 0.0776 | 2.75 | 0.3056 | 0.3478 | 0.4477 | 0.1420 | 35 |
| CCND3 | THREE | unannotated | THREE@chr6@41940654-42048501@41940585-42048501 | above | 0.0772 | 0.0000 | 0.0000 | 0.0772 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 54 |
| KRAS | MSE | unannotated | MSE@chr12@25213114-25213153;25215437-25215560@25209911-25225614 | above | 0.1250 | -0.0164 | 0.0479 | 0.0771 | 6.82 | 0.0077 | 0.0155 | 0.0238 | 0.0161 | 144 |
| MDM2 | AFE | unannotated | AFE@chr12@68598635-68624642;68624873-68648699@68611052-68648699 | above | 0.2432 | -0.0102 | 0.1667 | 0.0766 | 3.72 | 0.0562 | 0.0786 | 0.1004 | 0.0442 | 144 |
| PIK3CG | SE | unannotated | SE@chr7@106882533-106882605@106882207-106883033 | above | 0.0764 | 0.0000 | 0.0000 | 0.0764 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 109 |
| VEGFA | AFE | unannotated | AFE@chr6@43770625-43774341@43771312-43774341 | above | 0.0714 | 0.0000 | 0.0000 | 0.0714 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| MS4A1 | THREE | annotated | THREE@chr11@60455945-60462185@60455945-60462359 | above | 0.1857 | 0.0029 | 0.1149 | 0.0708 | 4.50 | 0.0449 | 0.0597 | 0.0729 | 0.0280 | 144 |
| RPTOR | SE | unannotated | SE@chr17@80927810-80937799@80925480-80940496 | above | 0.0690 | 0.0000 | 0.0000 | 0.0690 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| PIK3R1 | AFE | unannotated | AFE@chr5@68215874-68215901;68217798-68226290;68227009-68240809;68240854-68242956;68243145-68273390;68273482-68273939;68274013-68279602;68279733-68280528;68280729-68280927;68281006-68292259@68288751-68292259 | above | 1.0000 | 0.1214 | 0.9384 | 0.0616 | 2.24 | 0.4278 | 0.5418 | 0.6320 | 0.2043 | 132 |
| PIK3R1 | SE | unannotated | SE@chr5@68242956-68252258@68227009-68273390 | above | 0.0580 | 0.0000 | 0.0000 | 0.0580 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| MDM2 | FIVE | annotated | FIVE@chr12@68809086-68809208@68808491-68809208 | above | 0.7803 | 0.1519 | 0.7230 | 0.0573 | 2.37 | 0.3661 | 0.4424 | 0.5088 | 0.1428 | 138 |
| HDAC7 | SE | unannotated | SE@chr12@47814635-47814794@47802274-47819767 | above | 0.0562 | 0.0000 | 0.0000 | 0.0562 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 55 |
| PIK3R1 | SE | unannotated | SE@chr5@68243572-68254491@68227009-68273390 | above | 0.0538 | 0.0000 | 0.0000 | 0.0538 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| TSC1 | SE | unannotated | SE@chr9@132943468-132943706@132935095-132944543 | above | 0.1282 | -0.0455 | 0.0758 | 0.0524 | 3.90 | 0.0000 | 0.0099 | 0.0303 | 0.0303 | 117 |
| AKT2 | FIVE | annotated | FIVE@chr19@40265351-40279107@40265351-40285181 | above | 0.1481 | -0.0220 | 0.0983 | 0.0499 | 3.63 | 0.0231 | 0.0391 | 0.0532 | 0.0301 | 144 |
| ARAF | FIVE | unannotated | FIVE@chrX@47566543-47566639@47565350-47566639 | above | 0.0970 | -0.0288 | 0.0481 | 0.0490 | 4.51 | 0.0000 | 0.0103 | 0.0192 | 0.0192 | 144 |
| IL6R | SE | unannotated | SE@chr1@154445950-154446042@154436110-154448125 | above | 0.0476 | 0.0000 | 0.0000 | 0.0476 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 64 |
| PIK3R1 | SE | unannotated | SE@chr5@68254319-68257342@68227009-68273390 | above | 0.0474 | 0.0000 | 0.0000 | 0.0474 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| RPTOR | THREE | unannotated | THREE@chr17@80925480-80929939@80925480-80940496 | above | 0.0471 | 0.0000 | 0.0000 | 0.0471 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| PIK3CD | THREE | unannotated | THREE@chr1@9597053-9597875@9597053-9598449 | above | 0.0455 | 0.0000 | 0.0000 | 0.0455 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 134 |
| PIK3R1 | MSE | unannotated | MSE@chr5@68240804-68240854;68242956-68243145@68227009-68273390 | above | 0.0452 | 0.0000 | 0.0000 | 0.0452 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| CCND3 | THREE | unannotated | THREE@chr6@41940654-41941452@41940585-41941452 | above | 0.0444 | 0.0000 | 0.0000 | 0.0444 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| PIK3R1 | MSE | unannotated | MSE@chr5@68240809-68240854;68242956-68243145@68227009-68273390 | above | 0.0424 | 0.0000 | 0.0000 | 0.0424 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| STAT5A | THREE | unannotated | THREE@chr17@42301454-42304052@42301454-42304342 | above | 0.0404 | 0.0000 | 0.0000 | 0.0404 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| PIK3CG | THREE | unannotated | THREE@chr7@106886292-106889422@106886292-106905109 | above | 0.1181 | -0.0467 | 0.0778 | 0.0403 | 3.79 | 0.0000 | 0.0000 | 0.0311 | 0.0311 | 102 |
| CCND2 | SE | unannotated | SE@chr12@4289105-4290449@4288990-4299860 | above | 0.0654 | -0.0088 | 0.0256 | 0.0398 | 6.70 | 0.0041 | 0.0078 | 0.0127 | 0.0086 | 144 |
| PIK3R4 | SE | unannotated | SE@chr3@130742213-130742272@130736002-130744486 | above | 0.0435 | -0.0026 | 0.0043 | 0.0392 | 25.57 | 0.0000 | 0.0000 | 0.0017 | 0.0017 | 139 |
| CCND3 | SE | annotated | SE@chr6@42030009-42030190@41937394-42048501 | above | 0.0381 | 0.0000 | 0.0000 | 0.0381 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 37 |
| BRAF | FIVE | annotated | FIVE@chr7@140808062-140808237@140808062-140808892 | above | 0.2188 | -0.0606 | 0.1818 | 0.0369 | 2.69 | 0.0303 | 0.0556 | 0.0909 | 0.0606 | 141 |
| PIK3R1 | MSE | unannotated | MSE@chr5@68237092-68239937;68240804-68240854;68242956-68243145@68227009-68273390 | above | 0.0354 | 0.0000 | 0.0000 | 0.0354 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| KRAS | ALE | unannotated | ALE@chr12@25208280-25208309;25213206-25225614@25209911-25225614 | above | 0.0345 | 0.0000 | 0.0000 | 0.0345 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| PIK3CG | THREE | unannotated | THREE@chr7@106886292-106889233@106886292-106905109 | above | 0.0345 | 0.0000 | 0.0000 | 0.0345 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 102 |
| MDM2 | AFE | unannotated | AFE@chr12@68598635-68624642;68624873-68648699@68611043-68648699 | above | 0.0909 | -0.0022 | 0.0586 | 0.0323 | 4.20 | 0.0206 | 0.0270 | 0.0358 | 0.0152 | 144 |
| ARAF | SE | unannotated | SE@chrX@47566441-47566543@47565350-47566639 | above | 0.0577 | -0.0178 | 0.0296 | 0.0281 | 4.27 | 0.0000 | 0.0071 | 0.0118 | 0.0118 | 144 |
| PIK3CG | FIVE | unannotated | FIVE@chr7@106882605-106883033@106882207-106883033 | above | 0.0280 | 0.0000 | 0.0000 | 0.0280 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 109 |
| AKT2 | AFE | unannotated | AFE@chr19@40284808-40294207;40265351-40279107@40265351-40285181 | above | 0.0800 | -0.0130 | 0.0528 | 0.0272 | 3.66 | 0.0117 | 0.0199 | 0.0281 | 0.0164 | 144 |
| JAK1 | SE | annotated | SE@chr1@64882892-64883063@64879148-64883277 | above | 0.0255 | 0.0000 | 0.0000 | 0.0255 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 141 |
| BRAF | THREE | annotated | THREE@chr7@140460243-140471883@140459936-140471883 | above | 0.0254 | 0.0000 | 0.0000 | 0.0254 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| MDM2 | SE | unannotated | SE@chr12@68713909-68713998@68713808-68715627 | above | 0.0588 | -0.0202 | 0.0336 | 0.0252 | 3.93 | 0.0000 | 0.0060 | 0.0135 | 0.0135 | 144 |
| ERBB3 | THREE | annotated | THREE@chr12@56152631-56153486@56152631-56153852 | above | 0.4651 | -0.1189 | 0.4406 | 0.0246 | 2.23 | 0.0909 | 0.1538 | 0.2308 | 0.1399 | 89 |
| STAT2 | SE | unannotated | SE@chr12@56257519-56257728@56257361-56257828 | above | 0.1200 | -0.0288 | 0.0958 | 0.0242 | 2.84 | 0.0179 | 0.0316 | 0.0491 | 0.0311 | 130 |
| PIK3R1 | AFE | annotated | AFE@chr5@68215953-68226290;68227009-68273390;68273482-68279602;68279733-68280528;68280729-68280927;68281006-68292259@68288751-68292259 | above | 1.0000 | 0.1859 | 0.9758 | 0.0242 | 2.07 | 0.4821 | 0.5919 | 0.6796 | 0.1975 | 134 |
| RPTOR | SE | unannotated | SE@chr17@80929939-80940191@80925480-80940496 | above | 0.0241 | 0.0000 | 0.0000 | 0.0241 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| STAT3 | THREE | annotated | THREE@chr17@42348520-42388279@42348517-42388279 | above | 0.5135 | 0.1977 | 0.4898 | 0.0237 | 2.29 | 0.3072 | 0.3463 | 0.3802 | 0.0730 | 140 |
| MS4A1 | SE | annotated | SE@chr11@60458049-60458208@60455945-60461072 | above | 0.0370 | -0.0020 | 0.0137 | 0.0233 | 7.96 | 0.0039 | 0.0058 | 0.0078 | 0.0039 | 144 |
| PIK3CD | SE | unannotated | SE@chr1@9597875-9598176@9597053-9598449 | above | 0.0233 | 0.0000 | 0.0000 | 0.0233 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 134 |
| MAP2K4 | SE | unannotated | SE@chr17@12129494-12129584@12129287-12139839 | above | 0.1064 | -0.0325 | 0.0835 | 0.0229 | 2.84 | 0.0110 | 0.0240 | 0.0400 | 0.0290 | 144 |
| HDAC7 | SE | unannotated | SE@chr12@47790206-47790463@47789920-47791259 | above | 0.0621 | -0.0242 | 0.0403 | 0.0218 | 3.85 | 0.0000 | 0.0000 | 0.0161 | 0.0161 | 131 |
| PIK3C3 | THREE | unannotated | THREE@chr18@42067513-42077638@42067513-42081123 | above | 0.0430 | -0.0132 | 0.0219 | 0.0211 | 4.90 | 0.0000 | 0.0000 | 0.0088 | 0.0088 | 144 |
| JAK1 | AFE | annotated | AFE@chr1@65066802-65067604;65066176-65066628;64886341-65066121@64886341-64966333 | above | 0.0207 | 0.0000 | 0.0000 | 0.0207 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| JAK3 | ALE | unannotated | ALE@chr19@17817059-17830108@17825641-17826124;17826910-17830108 | above | 0.1656 | -0.0870 | 0.1450 | 0.0206 | 2.40 | 0.0000 | 0.0267 | 0.0580 | 0.0580 | 143 |
| JAK3 | ALE | unannotated | ALE@chr19@17817059-17830108@17826015-17826049;17826910-17830108 | above | 0.1656 | -0.0870 | 0.1450 | 0.0206 | 2.40 | 0.0000 | 0.0267 | 0.0580 | 0.0580 | 143 |
| AKT2 | MSE | unannotated | MSE@chr19@40279107-40279279;40279738-40282776@40265351-40285181 | above | 0.0548 | -0.0070 | 0.0347 | 0.0201 | 3.96 | 0.0087 | 0.0136 | 0.0191 | 0.0104 | 144 |
| ROS1 | SE | unannotated | SE@chr6@117600096-117600171@117579064-117602004 | above | 0.1013 | -0.0302 | 0.0816 | 0.0196 | 2.71 | 0.0117 | 0.0255 | 0.0397 | 0.0280 | 144 |
| AKT2 | MSE | unannotated | MSE@chr19@40268584-40268685;40269423-40269530;40270498-40273630@40265351-40285181 | above | 0.0417 | -0.0088 | 0.0223 | 0.0194 | 4.54 | 0.0028 | 0.0064 | 0.0106 | 0.0078 | 144 |
| AKT2 | MSE | unannotated | MSE@chr19@40279107-40279252;40279738-40282444@40265351-40285181 | above | 0.0548 | -0.0077 | 0.0369 | 0.0179 | 3.61 | 0.0090 | 0.0144 | 0.0202 | 0.0112 | 144 |
| BRAF | SE | annotated | SE@chr7@140808237-140808316@140808062-140808892 | above | 0.1803 | -0.0372 | 0.1627 | 0.0176 | 2.36 | 0.0377 | 0.0625 | 0.0877 | 0.0500 | 141 |
| PIK3CG | THREE | unannotated | THREE@chr7@106886292-106904890@106886292-106905109 | above | 0.0175 | 0.0000 | 0.0000 | 0.0175 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 102 |
| FGFR1 | THREE | annotated | THREE@chr8@38414034-38414152@38414023-38414152 | above | 0.0174 | 0.0000 | 0.0000 | 0.0174 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 113 |
| PIK3R1 | AFE | annotated | AFE@chr5@68280263-68280528;68280729-68280927;68281006-68292259@68288751-68292259 | above | 1.0000 | 0.1395 | 0.9829 | 0.0171 | 2.04 | 0.4558 | 0.5691 | 0.6667 | 0.2109 | 133 |
| RAF1 | FIVE | annotated | FIVE@chr3@12608923-12609165@12608923-12609233 | above | 0.0325 | -0.0093 | 0.0155 | 0.0170 | 5.24 | 0.0000 | 0.0000 | 0.0062 | 0.0062 | 144 |
| PARP1 | FIVE | annotated | FIVE@chr1@226392314-226392917@226392314-226402214 | above | 0.0161 | 0.0000 | 0.0000 | 0.0161 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| JAK1 | SE | annotated | SE@chr1@64956934-64957017@64886341-64966333 | above | 0.0156 | 0.0000 | 0.0000 | 0.0156 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| STAT1 | FIVE | annotated | FIVE@chr2@191010004-191010367@191010004-191013525 | above | 0.0577 | -0.0052 | 0.0422 | 0.0155 | 3.43 | 0.0125 | 0.0171 | 0.0244 | 0.0118 | 144 |
| PIK3CG | FIVE | unannotated | FIVE@chr7@106874807-106879519@106874803-106879519 | above | 0.0152 | 0.0000 | 0.0000 | 0.0152 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 93 |
| CCND3 | SE | unannotated | SE@chr6@41959189-41959286@41940585-42048501 | above | 0.0150 | 0.0000 | 0.0000 | 0.0150 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 54 |
| CCND3 | FIVE | annotated | FIVE@chr6@41937394-42030009@41937394-42048501 | above | 0.0149 | 0.0000 | 0.0000 | 0.0149 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 37 |
| JAK2 | FIVE | unannotated | FIVE@chr9@5050413-5050686@5044520-5050686 | above | 0.0147 | 0.0000 | 0.0000 | 0.0147 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 136 |
| JAK2 | SE | unannotated | SE@chr9@4856212-4856272@4849550-4860125 | above | 0.0139 | 0.0000 | 0.0000 | 0.0139 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| JAK1 | FIVE | unannotated | FIVE@chr1@64847675-64848186@64847675-64850804 | above | 0.0138 | 0.0000 | 0.0000 | 0.0138 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| IL6R | THREE | unannotated | THREE@chr1@154449980-154454073@154449980-154454488 | above | 0.0128 | 0.0000 | 0.0000 | 0.0128 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 66 |
| RPTOR | THREE | unannotated | THREE@chr17@80949547-80955015@80949547-80957624 | above | 0.0123 | 0.0000 | 0.0000 | 0.0123 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 143 |
| PIK3C3 | SE | unannotated | SE@chr18@42077638-42077806@42067513-42081123 | above | 0.0300 | -0.0108 | 0.0180 | 0.0120 | 4.17 | 0.0000 | 0.0000 | 0.0072 | 0.0072 | 144 |
| PIK3CD | THREE | unannotated | THREE@chr1@9553805-9556182@9553805-9567284 | above | 0.0420 | -0.0181 | 0.0302 | 0.0118 | 3.48 | 0.0000 | 0.0000 | 0.0121 | 0.0121 | 144 |
| PIK3R1 | SE | unannotated | SE@chr5@68237092-68239937@68227009-68273390 | above | 0.0117 | 0.0000 | 0.0000 | 0.0117 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| FGFR1 | MSE | annotated | MSE@chr8@38429682-38429948;38440306-38440373@38428435-38457356 | above | 0.2500 | 0.0058 | 0.2384 | 0.0116 | 2.23 | 0.0930 | 0.1201 | 0.1512 | 0.0581 | 83 |
| ROS1 | FIVE | unannotated | FIVE@chr6@117569736-117570853@117569736-117570860 | above | 0.0114 | 0.0000 | 0.0000 | 0.0114 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| AKT2 | MSE | unannotated | MSE@chr19@40279107-40279249;40279738-40282444;40282708-40282776@40265351-40285181 | above | 0.0450 | -0.0063 | 0.0336 | 0.0113 | 3.14 | 0.0087 | 0.0136 | 0.0187 | 0.0100 | 144 |
| PARP1 | SE | annotated | SE@chr1@226392917-226392980@226392314-226402214 | above | 0.0108 | 0.0000 | 0.0000 | 0.0108 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| PIK3R1 | AFE | unannotated | AFE@chr5@68215953-68216064;68217045-68226290;68228199-68273390;68273482-68273939;68274013-68279602;68279733-68280528;68280729-68280927;68281006-68292259@68288751-68292259 | above | 1.0000 | 0.1839 | 0.9901 | 0.0099 | 2.00 | 0.4862 | 0.5976 | 0.6878 | 0.2016 | 134 |
| RAF1 | THREE | annotated | THREE@chr3@12591851-12599691@12591792-12599691 | above | 0.0297 | -0.0121 | 0.0202 | 0.0095 | 3.19 | 0.0000 | 0.0039 | 0.0081 | 0.0081 | 144 |
| FGFR4 | SE | unannotated | SE@chr5@177059241-177059387@177050936-177062058 | above | 0.0105 | -0.0006 | 0.0011 | 0.0095 | 24.46 | 0.0000 | 0.0000 | 0.0004 | 0.0004 | 144 |
| AKT2 | MSE | unannotated | MSE@chr19@40279107-40279252;40279738-40282444;40282708-40282776@40265351-40285181 | above | 0.0450 | -0.0059 | 0.0356 | 0.0094 | 2.99 | 0.0097 | 0.0140 | 0.0201 | 0.0104 | 144 |
| STAT2 | FIVE | annotated | FIVE@chr12@56351450-56354419@56351450-56354466 | above | 0.0784 | -0.0191 | 0.0692 | 0.0093 | 2.38 | 0.0140 | 0.0259 | 0.0361 | 0.0221 | 144 |
| PIK3C3 | SE | unannotated | SE@chr18@42010180-42010991@42004541-42013442 | above | 0.0093 | 0.0000 | 0.0000 | 0.0093 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| PIK3R4 | SE | unannotated | SE@chr3@130731608-130731734@130730442-130733548 | above | 0.0455 | -0.0217 | 0.0362 | 0.0092 | 3.14 | 0.0000 | 0.0000 | 0.0145 | 0.0145 | 141 |
| PIK3R1 | AFE | unannotated | AFE@chr5@68215953-68226290;68227009-68254319;68254491-68273390;68273482-68273939;68274013-68279602;68279733-68280528;68280729-68280927;68281006-68292259@68288751-68292259 | above | 1.0000 | 0.1840 | 0.9910 | 0.0090 | 1.98 | 0.4866 | 0.6005 | 0.6883 | 0.2017 | 134 |
| PIK3CG | THREE | unannotated | THREE@chr7@106869556-106872431@106869556-106872537 | above | 0.0085 | 0.0000 | 0.0000 | 0.0085 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 88 |
| STAT5A | THREE | unannotated | THREE@chr17@42306447-42307238@42306447-42307402 | above | 0.0084 | 0.0000 | 0.0000 | 0.0084 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| TSC1 | THREE | annotated | THREE@chr9@132906989-132907301@132906835-132907301 | above | 0.0455 | -0.0224 | 0.0373 | 0.0081 | 3.05 | 0.0000 | 0.0000 | 0.0149 | 0.0149 | 133 |
| JAK2 | SE | unannotated | SE@chr9@5060649-5060785@5055788-5064883 | above | 0.0080 | 0.0000 | 0.0000 | 0.0080 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 138 |
| PIK3R1 | SE | unannotated | SE@chr5@68240804-68240854@68227009-68273390 | above | 0.0071 | 0.0000 | 0.0000 | 0.0071 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| JAK2 | FIVE | unannotated | FIVE@chr9@5079263-5080229@5078444-5080229 | above | 0.2041 | -0.1184 | 0.1974 | 0.0067 | 2.09 | 0.0000 | 0.0388 | 0.0789 | 0.0789 | 142 |
| RAF1 | SE | annotated | SE@chr3@12662725-12663060@12618747-12663813 | above | 0.0066 | 0.0000 | 0.0000 | 0.0066 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| RPTOR | SE | unannotated | SE@chr17@80933963-80937799@80925480-80940496 | above | 0.0061 | 0.0000 | 0.0000 | 0.0061 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| PIK3CD | SE | unannotated | SE@chr1@9550187-9550246@9539747-9553626 | above | 0.0055 | 0.0000 | 0.0000 | 0.0055 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 140 |
| PIK3CD | SE | unannotated | SE@chr1@9550187-9550247@9539747-9553626 | above | 0.0055 | 0.0000 | 0.0000 | 0.0055 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 140 |
| FGFR1 | FIVE | annotated | FIVE@chr8@38348215-38381590@38348215-38381799 | above | 0.0429 | -0.0226 | 0.0376 | 0.0053 | 2.85 | 0.0000 | 0.0000 | 0.0150 | 0.0150 | 143 |
| PIK3C3 | SE | unannotated | SE@chr18@41993621-41993830@41993341-41995890 | above | 0.0050 | 0.0000 | 0.0000 | 0.0050 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| PIK3R1 | FIVE | annotated | FIVE@chr5@68239937-68273390@68227009-68273390 | above | 0.0047 | 0.0000 | 0.0000 | 0.0047 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| RPTOR | SE | unannotated | SE@chr17@80917653-80919608@80908929-80922724 | above | 0.0045 | 0.0000 | 0.0000 | 0.0045 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 137 |
| JAK1 | FIVE | unannotated | FIVE@chr1@64860262-64864160@64860262-64864787 | above | 0.0043 | 0.0000 | 0.0000 | 0.0043 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| STAT2 | MSE | unannotated | MSE@chr12@56291220-56291306;56291631-56291793@56286645-56300160 | above | 0.0187 | -0.0042 | 0.0154 | 0.0033 | 2.73 | 0.0032 | 0.0053 | 0.0081 | 0.0049 | 144 |
| JAK1 | AFE | unannotated | AFE@chr1@65058667-65066628;64992243-64994132;64989494-64991298;64979868-64989435;64886341-64974518@64886341-64966333 | above | 0.0032 | 0.0000 | 0.0000 | 0.0032 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| PIK3CA | THREE | unannotated | THREE@chr3@179347810-179348845@179347810-179348848 | above | 0.9565 | 0.8160 | 0.9535 | 0.0031 | 2.07 | 0.8676 | 0.8854 | 0.9019 | 0.0344 | 144 |
| TSC2 | SE | annotated | SE@chr16@2082436-2082504@2081798-2083695 | above | 0.0697 | -0.0283 | 0.0666 | 0.0031 | 2.11 | 0.0073 | 0.0196 | 0.0310 | 0.0237 | 144 |
| JAK1 | SE | unannotated | SE@chr1@64848186-64848510@64847675-64850804 | above | 0.0070 | -0.0027 | 0.0044 | 0.0025 | 3.92 | 0.0000 | 0.0000 | 0.0018 | 0.0018 | 144 |
| STAT1 | ALE | annotated | ALE@chr2@190964694-190970498;190970717-190974830;190974932-190975812;190975887-190976840;190977025-190978856;190979001-190979772;190979866-190980620;190980669-190982383;190982518-190983642;190983740-190984310;190984393-190985619;190985660-190986854;190986947-190987039;190987068-190989615;190989674-190991228;190991320-190995061;190995219-190997856;190998007-190998217@190969749-190998217 | above | 1.0000 | 0.9465 | 0.9975 | 0.0025 | 2.21 | 0.9656 | 0.9718 | 0.9784 | 0.0128 | 144 |
| CCND3 | FIVE | unannotated | FIVE@chr6@41937394-41937594@41937394-41940370 | above | 0.0025 | 0.0000 | 0.0000 | 0.0025 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| CCND3 | SE | unannotated | SE@chr6@41937594-41937784@41937394-41940370 | above | 0.0025 | 0.0000 | 0.0000 | 0.0025 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| STAT1 | ALE | unannotated | ALE@chr2@190960067-190970498;190970717-190974830;190974932-190975812;190975887-190976840;190977025-190978856;190979001-190979772;190979866-190980620;190980669-190982383;190982518-190983642;190983740-190984310;190984393-190985619;190985660-190986854;190986947-190987039;190987068-190989615;190989674-190991228;190991320-190995061;190995219-190997856;190998007-190998217@190969749-190998217 | above | 1.0000 | 0.9465 | 0.9975 | 0.0025 | 2.21 | 0.9656 | 0.9718 | 0.9784 | 0.0128 | 144 |
| STAT1 | ALE | unannotated | ALE@chr2@190945657-190946502;190970717-190974830;190974932-190975812;190975887-190976840;190977025-190978856;190979001-190979772;190979866-190980620;190980669-190982383;190982518-190983642;190983740-190984310;190984393-190985619;190985660-190986854;190986947-190987039;190987068-190989615;190989674-190991228;190991320-190995061;190995219-190997856;190998007-190998217@190969749-190998217 | above | 1.0000 | 0.9465 | 0.9975 | 0.0025 | 2.21 | 0.9656 | 0.9718 | 0.9784 | 0.0128 | 144 |
| PIK3R1 | SE | unannotated | SE@chr5@68240809-68240854@68227009-68273390 | above | 0.0024 | 0.0000 | 0.0000 | 0.0024 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| FGFR1 | MSE | annotated | MSE@chr8@38429682-38429948;38443397-38443492@38428435-38457356 | above | 0.2432 | 0.0043 | 0.2409 | 0.0023 | 2.05 | 0.0930 | 0.1220 | 0.1522 | 0.0592 | 83 |
| FGFR1 | MSE | unannotated | MSE@chr8@38429682-38429948;38440306-38454305@38428435-38457356 | above | 0.2432 | 0.0043 | 0.2409 | 0.0023 | 2.08 | 0.0930 | 0.1201 | 0.1522 | 0.0592 | 83 |
| CCND3 | FIVE | annotated | FIVE@chr6@41940585-42030009@41940585-42048501 | above | 0.0023 | 0.0000 | 0.0000 | 0.0023 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 54 |
| STAT1 | ALE | unannotated | ALE@chr2@190945657-190946502;190946566-190974830;190974932-190975812;190975887-190976840;190977025-190978856;190979001-190979772;190979866-190980620;190980669-190982383;190982518-190983642;190983740-190984310;190984393-190985619;190985660-190986854;190986947-190987039;190987068-190989615;190989674-190991228;190991320-190995061;190995219-190997856;190998007-190998217@190969749-190998217 | above | 1.0000 | 0.9431 | 0.9977 | 0.0023 | 2.17 | 0.9636 | 0.9704 | 0.9773 | 0.0137 | 144 |
| STAT1 | ALE | annotated | ALE@chr2@190909000-190974830;190974932-190975812;190975887-190976840;190977025-190978856;190979001-190979772;190979866-190980620;190980669-190982383;190982518-190983642;190983740-190984310;190984393-190985619;190985660-190986854;190986947-190987039;190987068-190989615;190989674-190991228;190991320-190995061;190995219-190997856;190998007-190998217@190969749-190998217 | above | 1.0000 | 0.9461 | 0.9979 | 0.0021 | 2.16 | 0.9655 | 0.9720 | 0.9785 | 0.0129 | 144 |
| STAT1 | ALE | annotated | ALE@chr2@190945657-190974830;190974932-190975812;190975887-190976840;190977025-190978856;190979001-190979772;190979866-190980620;190980669-190982383;190982518-190983642;190983740-190984310;190984393-190985619;190985660-190986854;190986947-190987039;190987068-190989615;190989674-190991228;190991320-190995061;190995219-190997856;190998007-190998217@190969749-190998217 | above | 1.0000 | 0.9461 | 0.9979 | 0.0021 | 2.16 | 0.9655 | 0.9720 | 0.9785 | 0.0129 | 144 |
| STAT1 | ALE | annotated | ALE@chr2@190945657-190974830;190974932-190975812;190975887-190976840;190977025-190978856;190979001-190980620;190980669-190982383;190982518-190983642;190983740-190984310;190984393-190985619;190985660-190986854;190986947-190987039;190987068-190989615;190989674-190991228;190991320-190995061;190995219-190997856;190998007-190998217@190969749-190998217 | above | 1.0000 | 0.9432 | 0.9980 | 0.0020 | 2.15 | 0.9637 | 0.9706 | 0.9774 | 0.0137 | 144 |
| HDAC7 | SE | annotated | SE@chr12@47788835-47788951@47788164-47789261 | above | 0.0019 | 0.0000 | 0.0000 | 0.0019 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 139 |
| MS4A1 | THREE | annotated | THREE@chr11@60463121-60463762@60463121-60464288 | above | 0.0130 | -0.0004 | 0.0112 | 0.0019 | 2.58 | 0.0039 | 0.0056 | 0.0068 | 0.0029 | 144 |
| AKT2 | THREE | annotated | THREE@chr19@40235467-40235890@40235350-40235890 | above | 0.0268 | -0.0086 | 0.0253 | 0.0016 | 2.31 | 0.0041 | 0.0073 | 0.0126 | 0.0085 | 144 |
| HSP90B1 | THREE | annotated | THREE@chr12@103931623-103932277@103931623-103932279 | above | 1.0000 | 0.9783 | 0.9986 | 0.0014 | 2.30 | 0.9859 | 0.9883 | 0.9910 | 0.0051 | 144 |
| AKT2 | THREE | annotated | THREE@chr19@40236142-40236257@40236104-40236257 | above | 0.0110 | -0.0059 | 0.0098 | 0.0012 | 2.81 | 0.0000 | 0.0000 | 0.0039 | 0.0039 | 144 |
| PARP1 | SE | unannotated | SE@chr1@226381377-226381539@226381208-226383036 | above | 0.0011 | 0.0000 | 0.0000 | 0.0011 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| HSP90AA1 | AFE | annotated | AFE@chr14@102086378-102139250@102086378-102086986 | above | 0.0008 | 0.0000 | 0.0000 | 0.0008 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| NTRK1 | THREE | unannotated | THREE@chr1@156787174-156791067@156787174-156791665 | below | 0.2857 | 0.9537 | 1.0278 | 0.6680 | -38.57 | 0.9815 | 1.0000 | 1.0000 | 0.0185 | 71 |
| PIK3R1 | AFE | annotated | AFE@chr5@68288751-68292259@68290834-68292259 | below | 0.0000 | 0.4790 | 1.0840 | 0.4790 | -5.02 | 0.7059 | 0.7600 | 0.8571 | 0.1513 | 109 |
| PARP2 | SE | unannotated | SE@chr14@20356590-20356689@20356434-20357051 | below | 0.5714 | 0.9498 | 1.0301 | 0.3784 | -21.00 | 0.9799 | 0.9928 | 1.0000 | 0.0201 | 144 |
| AKT3 | ALE | annotated | ALE@chr1@243488450-243499737;243499786-243512324;243512426-243545510;243545597-243552729;243552943-243563720;243563848-243572926;243573048-243613671;243613739-243615096;243615161-243637611;243637742-243645893;243646037-243664772;243664883-243695591@243687725-243695591 | below | 0.6296 | 1.0000 | 1.0000 | 0.3704 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 128 |
| AKT3 | ALE | annotated | ALE@chr1@243488450-243499737;243505334-243512324;243512426-243545510;243545597-243552729;243552943-243563720;243563848-243572926;243573048-243613671;243613739-243615096;243615161-243637611;243637742-243645893;243646037-243664772;243664883-243695591@243687725-243695591 | below | 0.6443 | 1.0000 | 1.0000 | 0.3557 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 130 |
| AKT3 | ALE | unannotated | ALE@chr1@243497495-243499737;243505334-243512324;243512426-243545510;243545597-243552729;243552943-243563720;243563848-243572926;243573048-243613671;243613739-243615096;243615161-243637611;243637742-243645893;243646037-243664772;243664883-243695591@243687725-243695591 | below | 0.6443 | 1.0000 | 1.0000 | 0.3557 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 130 |
| AKT3 | ALE | annotated | ALE@chr1@243499786-243504348;243505334-243512324;243512426-243545510;243545597-243552729;243552943-243563720;243563848-243572926;243573048-243613671;243613739-243615096;243615161-243637611;243637742-243645893;243646037-243664772;243664883-243695591@243687725-243695591 | below | 0.6457 | 1.0000 | 1.0000 | 0.3543 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 130 |
| AKT3 | ALE | unannotated | ALE@chr1@243497560-243499737;243512426-243545510;243545597-243552729;243552943-243563720;243563848-243572926;243573048-243613671;243613739-243615096;243615161-243637611;243637742-243645893;243646037-243664772;243664883-243695591@243687725-243695591 | below | 0.6497 | 1.0000 | 1.0000 | 0.3503 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 131 |
| AKT3 | ALE | annotated | ALE@chr1@243658860-243664772;243664883-243695591@243687725-243695591 | below | 0.6809 | 1.0000 | 1.0000 | 0.3191 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 106 |
| PARP2 | FIVE | annotated | FIVE@chr14@20357520-20357638@20357149-20357638 | below | 0.3030 | 0.6205 | 1.0306 | 0.3175 | -5.22 | 0.7743 | 0.8387 | 0.8768 | 0.1025 | 144 |
| AKT3 | ALE | annotated | ALE@chr1@243613034-243613671;243613739-243615096;243615161-243637611;243637742-243645893;243646037-243664772;243664883-243695591@243687725-243695591 | below | 0.6875 | 1.0000 | 1.0000 | 0.3125 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 131 |
| AKT3 | ALE | annotated | ALE@chr1@243660395-243664772;243664883-243695591@243687725-243695591 | below | 0.7030 | 1.0000 | 1.0000 | 0.2970 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 109 |
| CCND3 | MSE | unannotated | MSE@chr6@41941452-42028769;42030009-42030190@41940585-42048501 | below | 0.3911 | 0.6768 | 1.0700 | 0.2858 | -4.96 | 0.8243 | 0.8791 | 0.9226 | 0.0983 | 142 |
| PARP2 | SE | annotated | SE@chr14@20357396-20357520@20357149-20357638 | below | 0.3699 | 0.6537 | 1.0366 | 0.2838 | -5.03 | 0.7973 | 0.8511 | 0.8930 | 0.0957 | 144 |
| MTOR | SE | annotated | SE@chr1@11117004-11117086@11115468-11121246 | below | 0.5648 | 0.8434 | 1.0497 | 0.2787 | -7.43 | 0.9208 | 0.9477 | 0.9723 | 0.0516 | 143 |
| CCND3 | SE | unannotated | SE@chr6@41941452-41992041@41940585-42048501 | below | 0.4890 | 0.7565 | 1.0614 | 0.2675 | -5.57 | 0.8709 | 0.9138 | 0.9471 | 0.0762 | 144 |
| CCND3 | SE | annotated | SE@chr6@41941452-42011067@41940585-42048501 | below | 0.4871 | 0.7544 | 1.0622 | 0.2673 | -5.54 | 0.8698 | 0.9130 | 0.9468 | 0.0769 | 144 |
| CCND3 | SE | unannotated | SE@chr6@41941452-41959286@41940585-42048501 | below | 0.4886 | 0.7544 | 1.0622 | 0.2658 | -5.52 | 0.8698 | 0.9130 | 0.9468 | 0.0769 | 144 |
| CCND3 | SE | annotated | SE@chr6@41941452-42030190@41940585-42048501 | below | 0.4895 | 0.7544 | 1.0622 | 0.2650 | -5.51 | 0.8698 | 0.9132 | 0.9468 | 0.0769 | 144 |
| PIK3R4 | FIVE | unannotated | FIVE@chr3@130708492-130716396@130708492-130716558 | below | 0.7083 | 0.9490 | 1.0306 | 0.2406 | -14.29 | 0.9796 | 1.0000 | 1.0000 | 0.0204 | 143 |
| PARP2 | THREE | annotated | THREE@chr14@20357149-20357396@20357149-20357638 | below | 0.4250 | 0.6649 | 1.0497 | 0.2399 | -4.58 | 0.8092 | 0.8655 | 0.9054 | 0.0962 | 144 |
| PIK3R4 | THREE | unannotated | THREE@chr3@130736002-130744486@130735932-130744486 | below | 0.7857 | 1.0000 | 1.0000 | 0.2143 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 139 |
| BTK | SE | annotated | SE@chrX@101354570-101354694@101353988-101356052 | below | 0.7669 | 0.9720 | 1.0168 | 0.2050 | -20.24 | 0.9888 | 0.9939 | 1.0000 | 0.0112 | 144 |
| RPTOR | SE | unannotated | SE@chr17@80925370-80925480@80923673-80927810 | below | 0.8148 | 1.0000 | 1.0000 | 0.1852 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 94 |
| HDAC7 | FIVE | annotated | FIVE@chr12@47798972-47819767@47798972-47820483 | below | 0.8667 | 1.0000 | 1.0000 | 0.1333 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 34 |
| MS4A1 | SE | annotated | SE@chr11@60461072-60461160@60455945-60462185 | below | 0.7234 | 0.8540 | 0.9844 | 0.1306 | -5.97 | 0.9029 | 0.9182 | 0.9355 | 0.0326 | 144 |
| BRAF | MSE | unannotated | MSE@chr7@141010419-141010660;141012045-141012146@141006535-141014911 | below | 0.8471 | 0.9651 | 1.0209 | 0.1180 | -10.45 | 0.9861 | 0.9928 | 1.0000 | 0.0139 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9689721-9691467;9691571-9710105;9710280-9710424@9689725-9689894;9693571-9710424 | below | 0.7143 | 0.8314 | 1.1012 | 0.1171 | -3.63 | 0.9326 | 0.9589 | 1.0000 | 0.0674 | 98 |
| MDM2 | SE | unannotated | SE@chr12@68721118-68721177@68719654-68721841 | below | 0.8250 | 0.9404 | 1.0212 | 0.1154 | -7.79 | 0.9707 | 0.9824 | 0.9909 | 0.0202 | 144 |
| MAP2K4 | ALE | unannotated | ALE@chr17@12129584-12141147;12125735-12129139;12125371-12125621;12113360-12125294@12113360-12115491 | below | 0.8857 | 1.0000 | 1.0000 | 0.1143 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 129 |
| BTK | SE | annotated | SE@chrX@101354630-101354694@101353988-101356052 | below | 0.8767 | 0.9852 | 1.0089 | 0.1085 | -20.29 | 0.9941 | 0.9968 | 1.0000 | 0.0059 | 144 |
| PIK3CA | SE | unannotated | SE@chr3@179327561-179327631@179325322-179328283 | below | 0.8927 | 1.0000 | 1.0000 | 0.1073 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT2 | AFE | unannotated | AFE@chr19@40347365-40348324;40341890-40343475;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40295341-40322028;40284808-40292593;40265351-40279107@40265351-40266206 | below | 0.8947 | 1.0000 | 1.0000 | 0.1053 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 137 |
| AKT2 | AFE | unannotated | AFE@chr19@40347365-40348324;40341890-40343475;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40295341-40322028;40284808-40292593;40265351-40279107@40265351-40285049 | below | 0.8947 | 1.0000 | 1.0000 | 0.1053 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 137 |
| BRAF | MSE | unannotated | MSE@chr7@141010419-141010660;141014551-141014646@141006535-141014911 | below | 0.8652 | 0.9683 | 1.0190 | 0.1031 | -10.10 | 0.9873 | 0.9935 | 1.0000 | 0.0127 | 144 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9710280-9710424@9693571-9710424 | below | 0.6667 | 0.7691 | 1.1386 | 0.1024 | -3.15 | 0.9076 | 0.9574 | 1.0000 | 0.0924 | 118 |
| BTK | FIVE | annotated | FIVE@chrX@101353988-101354630@101353988-101356052 | below | 0.8842 | 0.9851 | 1.0089 | 0.1009 | -18.85 | 0.9940 | 0.9966 | 1.0000 | 0.0060 | 144 |
| STAT1 | SE | unannotated | SE@chr2@191012908-191013678@191010004-191014018 | below | 0.8571 | 0.9579 | 1.0000 | 0.1007 | -11.59 | 0.9737 | 0.9793 | 0.9842 | 0.0105 | 144 |
| TSC1 | SE | annotated | SE@chr9@132904411-132904454@132903817-132905581 | below | 0.9024 | 1.0000 | 1.0000 | 0.0976 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 137 |
| BRAF | FIVE | unannotated | FIVE@chr7@140749418-140753275@140749418-140754112 | below | 0.9048 | 1.0000 | 1.0000 | 0.0952 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| MS4A1 | MSE | annotated | MSE@chr11@60458049-60458208;60461072-60461160@60455945-60462185 | below | 0.5301 | 0.6250 | 0.9406 | 0.0948 | -3.13 | 0.7433 | 0.7770 | 0.8222 | 0.0789 | 144 |
| PIK3R5 | THREE | unannotated | THREE@chr17@8827294-8828112@8827291-8828112 | below | 0.7895 | 0.8814 | 0.9725 | 0.0920 | -6.07 | 0.9156 | 0.9275 | 0.9383 | 0.0228 | 144 |
| PIK3CA | FIVE | unannotated | FIVE@chr3@179327631-179328283@179325322-179328283 | below | 0.9091 | 1.0000 | 1.0000 | 0.0909 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| MTOR | SE | unannotated | SE@chr1@11082534-11082878@11081238-11087448 | below | 0.8163 | 0.9062 | 1.0419 | 0.0898 | -4.60 | 0.9570 | 0.9725 | 0.9910 | 0.0339 | 144 |
| RAF1 | THREE | annotated | THREE@chr3@12585799-12587591@12585406-12587591 | below | 0.8851 | 0.9746 | 1.0152 | 0.0896 | -10.80 | 0.9898 | 0.9947 | 1.0000 | 0.0102 | 144 |
| HSP90B1 | THREE | annotated | THREE@chr12@103931623-103932279@103931623-103932281 | below | 0.0000 | 0.0894 | 0.7205 | 0.0894 | -2.44 | 0.3261 | 0.3846 | 0.4839 | 0.1578 | 133 |
| FGFR1 | MSE | unannotated | MSE@chr8@38299444-38299590;38302711-38302942;38304587-38304757;38305248-38305445@38295952-38314647 | below | 0.9107 | 1.0000 | 1.0000 | 0.0893 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 119 |
| VEGFA | THREE | annotated | THREE@chr6@43778918-43781956@43778918-43784541 | below | 0.1923 | 0.2809 | 0.6648 | 0.0886 | -2.93 | 0.4249 | 0.4735 | 0.5209 | 0.0960 | 144 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326483-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40265351-40266206 | below | 0.9118 | 1.0000 | 1.0000 | 0.0882 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 140 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326483-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40265351-40285049 | below | 0.9118 | 1.0000 | 1.0000 | 0.0882 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 140 |
| STAT1 | SE | annotated | SE@chr2@191010367-191013678@191010004-191014018 | below | 0.8710 | 0.9587 | 1.0000 | 0.0877 | -10.53 | 0.9742 | 0.9798 | 0.9845 | 0.0103 | 144 |
| PIK3CA | SE | unannotated | SE@chr3@179325042-179325322@179323291-179328283 | below | 0.9149 | 1.0000 | 1.0000 | 0.0851 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 40 |
| AKT3 | ALE | annotated | ALE@chr1@243488450-243499737;243499786-243512324;243512426-243545510;243545597-243552729;243552943-243563720;243563848-243572926;243573048-243613671@243613034-243613671 | below | 0.6500 | 0.7350 | 1.0602 | 0.0850 | -3.05 | 0.8569 | 0.8983 | 0.9382 | 0.0813 | 118 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341786;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40265351-40266206 | below | 0.9155 | 1.0000 | 1.0000 | 0.0845 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 141 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341786;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40265351-40285049 | below | 0.9155 | 1.0000 | 1.0000 | 0.0845 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 141 |
| PIK3CD | SE | unannotated | SE@chr1@9570258-9570358@9567361-9573346 | below | 0.7073 | 0.7884 | 1.0262 | 0.0811 | -3.42 | 0.8776 | 0.9107 | 0.9370 | 0.0594 | 144 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9567361-9573346@9556257-9573346 | below | 0.9231 | 1.0000 | 1.0000 | 0.0769 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 30 |
| TSC1 | THREE | annotated | THREE@chr9@132903817-132904411@132903802-132904411 | below | 0.9231 | 1.0000 | 1.0000 | 0.0769 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 138 |
| MDM2 | AFE | unannotated | AFE@chr12@68611052-68648699@68611104-68611413;68624873-68648699 | below | 0.7568 | 0.8333 | 1.0102 | 0.0766 | -3.72 | 0.8996 | 0.9214 | 0.9438 | 0.0442 | 144 |
| PIK3CA | SE | unannotated | SE@chr3@179224700-179224821@179224187-179225962 | below | 0.9249 | 1.0000 | 1.0000 | 0.0751 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| HSP90AA1 | SE | unannotated | SE@chr14@102083034-102083302@102081821-102083546 | below | 0.9067 | 0.9811 | 1.0114 | 0.0744 | -12.06 | 0.9924 | 0.9980 | 1.0000 | 0.0076 | 144 |
| AKT3 | ALE | unannotated | ALE@chr1@243497560-243499737;243512426-243545510;243545597-243552729;243552943-243563720;243563848-243572926;243573048-243613671@243613034-243613671 | below | 0.6842 | 0.7584 | 1.0660 | 0.0742 | -3.01 | 0.8737 | 0.9155 | 0.9506 | 0.0769 | 127 |
| FGFR1 | MSE | unannotated | MSE@chr8@38299444-38299590;38303316-38304757;38305248-38305445@38295952-38314647 | below | 0.9259 | 1.0000 | 1.0000 | 0.0741 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 127 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9570358-9573346@9567361-9573346 | below | 0.7073 | 0.7810 | 1.0317 | 0.0737 | -3.19 | 0.8750 | 0.9073 | 0.9377 | 0.0627 | 144 |
| FGFR1 | MSE | unannotated | MSE@chr8@38299444-38299590;38302711-38304757;38305248-38305445@38295952-38314647 | below | 0.9273 | 1.0000 | 1.0000 | 0.0727 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 127 |
| FGFR1 | MSE | unannotated | MSE@chr8@38299444-38299590;38304685-38304757;38305248-38305445@38295952-38314647 | below | 0.9273 | 1.0000 | 1.0000 | 0.0727 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 127 |
| MDM2 | AFE | annotated | AFE@chr12@68611052-68648699@68621491-68624671;68624873-68648699 | below | 0.7568 | 0.8291 | 1.0127 | 0.0724 | -3.59 | 0.8980 | 0.9214 | 0.9438 | 0.0459 | 144 |
| VEGFA | FIVE | unannotated | FIVE@chr6@43771312-43774341@43770625-43774341 | below | 0.9286 | 1.0000 | 1.0000 | 0.0714 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CA | THREE | unannotated | THREE@chr3@179224187-179224700@179224187-179225962 | below | 0.9292 | 1.0000 | 1.0000 | 0.0708 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | ALE | unannotated | ALE@chr1@9614925-9622026;9611890-9612986;9610805-9611753;9609911-9610506;9607789-9609840;9602272-9607557;9601454-9602069;9598625-9601105;9597053-9598449;9596010-9596859;9589043-9595890;9581318-9588894;9573412-9579954@9573412-9582299 | below | 0.8885 | 0.9538 | 1.0277 | 0.0653 | -6.04 | 0.9815 | 1.0000 | 1.0000 | 0.0185 | 143 |
| PIK3C3 | MSE | unannotated | MSE@chr18@42040677-42040741;42043275-42043412@42038850-42043733 | below | 0.9355 | 1.0000 | 1.0000 | 0.0645 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT3 | ALE | annotated | ALE@chr1@243488450-243499737;243505334-243512324;243512426-243545510;243545597-243552729;243552943-243563720;243563848-243572926;243573048-243613671@243613034-243613671 | below | 0.6850 | 0.7493 | 1.0737 | 0.0643 | -2.81 | 0.8710 | 0.9132 | 0.9521 | 0.0811 | 125 |
| AKT3 | ALE | annotated | ALE@chr1@243499786-243504388;243505334-243512324;243512426-243545510;243545597-243552729;243552943-243563720;243563848-243572926;243573048-243613671@243613034-243613671 | below | 0.6850 | 0.7493 | 1.0737 | 0.0643 | -2.81 | 0.8710 | 0.9132 | 0.9521 | 0.0811 | 125 |
| AKT3 | ALE | unannotated | ALE@chr1@243497495-243499737;243505334-243512324;243512426-243545510;243545597-243552729;243552943-243563720;243563848-243572926;243573048-243613671@243613034-243613671 | below | 0.6850 | 0.7493 | 1.0737 | 0.0643 | -2.81 | 0.8710 | 0.9132 | 0.9521 | 0.0811 | 125 |
| AKT3 | ALE | annotated | ALE@chr1@243499786-243504348;243505334-243512324;243512426-243545510;243545597-243552729;243552943-243563720;243563848-243572926;243573048-243613671@243613034-243613671 | below | 0.6881 | 0.7493 | 1.0737 | 0.0612 | -2.78 | 0.8710 | 0.9132 | 0.9521 | 0.0811 | 125 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9589043-9595890@9573412-9595890 | below | 0.9394 | 1.0000 | 1.0000 | 0.0606 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 73 |
| JAK2 | FIVE | unannotated | FIVE@chr9@5054884-5055669@5054789-5055669 | below | 0.6182 | 0.6784 | 0.9778 | 0.0602 | -2.83 | 0.7907 | 0.8297 | 0.8655 | 0.0748 | 132 |
| MAP2K2 | THREE | annotated | THREE@chr19@4099414-4101019@4099378-4101019 | below | 0.9187 | 0.9776 | 1.0057 | 0.0589 | -10.44 | 0.9882 | 0.9921 | 0.9952 | 0.0070 | 144 |
| FGFR1 | MSE | unannotated | MSE@chr8@38299444-38299590;38304587-38304757;38305248-38305445@38295952-38314647 | below | 0.9412 | 1.0000 | 1.0000 | 0.0588 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 133 |
| CCND3 | SE | annotated | SE@chr6@41936559-41936695@41936107-41937235 | below | 0.8813 | 0.9399 | 1.0054 | 0.0586 | -5.42 | 0.9644 | 0.9700 | 0.9808 | 0.0164 | 144 |
| JAK2 | FIVE | unannotated | FIVE@chr9@5066789-5069022@5066712-5069022 | below | 0.9167 | 0.9741 | 1.0156 | 0.0574 | -8.04 | 0.9896 | 1.0000 | 1.0000 | 0.0104 | 139 |
| STAT1 | SE | annotated | SE@chr2@190979772-190979866@190979001-190980620 | below | 0.9381 | 0.9940 | 1.0027 | 0.0559 | -27.59 | 0.9973 | 0.9982 | 0.9995 | 0.0022 | 144 |
| TSC1 | SE | annotated | SE@chr9@132925587-132925739@132923492-132928767 | below | 0.9444 | 1.0000 | 1.0000 | 0.0556 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 101 |
| IL6R | FIVE | annotated | FIVE@chr1@154430606-154434519@154430595-154434519 | below | 0.9459 | 1.0000 | 1.0000 | 0.0541 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 77 |
| AKT3 | ALE | annotated | ALE@chr1@243488450-243499737;243499786-243512324;243512426-243545510;243545597-243552729;243552943-243563720;243563848-243572926;243573048-243613671;243613739-243615096;243615161-243637611;243637742-243645893;243646037-243664772@243660395-243664772 | below | 0.7586 | 0.8121 | 1.1127 | 0.0535 | -2.69 | 0.9248 | 0.9607 | 1.0000 | 0.0752 | 128 |
| PIK3CG | FIVE | unannotated | FIVE@chr7@106884266-106886135@106883163-106886135 | below | 0.9478 | 1.0000 | 1.0000 | 0.0522 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 113 |
| PIK3R5 | MSE | unannotated | MSE@chr17@8887537-8887683;8888171-8888891@8887221-8889139 | below | 0.9483 | 1.0000 | 1.0000 | 0.0517 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 139 |
| PIK3CA | MSE | unannotated | MSE@chr3@179324950-179324993;179327561-179327631@179323291-179328283 | below | 0.9492 | 1.0000 | 1.0000 | 0.0508 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 135 |
| PIK3CG | SE | unannotated | SE@chr7@106884155-106884266@106883163-106886135 | below | 0.9494 | 1.0000 | 1.0000 | 0.0506 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 110 |
| BRAF | SE | unannotated | SE@chr7@141010419-141010660@141006535-141014911 | below | 0.9331 | 0.9830 | 1.0102 | 0.0500 | -9.36 | 0.9932 | 0.9967 | 1.0000 | 0.0068 | 144 |
| RAF1 | THREE | annotated | THREE@chr3@12585799-12587591@12585781-12587591 | below | 0.9506 | 1.0000 | 1.0000 | 0.0494 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| HSP90AA1 | MSE | unannotated | MSE@chr14@102082111-102082444;102083034-102083192@102081821-102083546 | below | 0.9378 | 0.9867 | 1.0080 | 0.0489 | -11.45 | 0.9947 | 0.9986 | 1.0000 | 0.0053 | 144 |
| PIK3CD | MSE | unannotated | MSE@chr1@9567284-9567361;9570258-9570358@9556257-9573346 | below | 0.9514 | 1.0000 | 1.0000 | 0.0486 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| MAP2K4 | SE | annotated | SE@chr17@12081356-12081530@12054991-12095575 | below | 0.7959 | 0.8439 | 1.0500 | 0.0480 | -3.00 | 0.9212 | 0.9505 | 0.9727 | 0.0515 | 144 |
| STAT1 | SE | annotated | SE@chr2@190998217-190998308@190998007-190999626 | below | 0.9344 | 0.9821 | 1.0001 | 0.0476 | -12.51 | 0.9888 | 0.9909 | 0.9934 | 0.0045 | 144 |
| TSC1 | SE | annotated | SE@chr9@132927201-132927304@132923492-132928767 | below | 0.9535 | 1.0000 | 1.0000 | 0.0465 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 116 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9724421-9724804@9724405-9724804 | below | 0.9173 | 0.9634 | 1.0085 | 0.0461 | -6.17 | 0.9803 | 0.9867 | 0.9916 | 0.0113 | 144 |
| MAP2K4 | ALE | unannotated | ALE@chr17@12141247-12141577;12139884-12141147;12129287-12139839;12125371-12129139;12113360-12125294@12113360-12115491 | below | 0.9545 | 1.0000 | 1.0000 | 0.0455 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| TSC1 | MSE | annotated | MSE@chr9@132924815-132924906;132925587-132925739;132927201-132927304@132923492-132928767 | below | 0.9545 | 1.0000 | 1.0000 | 0.0455 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 117 |
| TSC1 | MSE | annotated | MSE@chr9@132924815-132924939;132925587-132925739;132927201-132927304@132923492-132928767 | below | 0.9545 | 1.0000 | 1.0000 | 0.0455 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 117 |
| TSC1 | MSE | annotated | MSE@chr9@132924815-132925007;132925587-132925739;132927201-132927304@132923492-132928767 | below | 0.9545 | 1.0000 | 1.0000 | 0.0455 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 117 |
| AKT3 | ALE | annotated | ALE@chr1@243488450-243499737;243505334-243512324;243512426-243545510;243545597-243552729;243552943-243563720;243563848-243572926;243573048-243613671;243613739-243615096;243615161-243637611;243637742-243645893;243646037-243664772@243660395-243664772 | below | 0.7729 | 0.8175 | 1.1095 | 0.0446 | -2.62 | 0.9270 | 0.9645 | 1.0000 | 0.0730 | 130 |
| AKT3 | ALE | unannotated | ALE@chr1@243497495-243499737;243505334-243512324;243512426-243545510;243545597-243552729;243552943-243563720;243563848-243572926;243573048-243613671;243613739-243615096;243615161-243637611;243637742-243645893;243646037-243664772@243660395-243664772 | below | 0.7729 | 0.8175 | 1.1095 | 0.0446 | -2.62 | 0.9270 | 0.9645 | 1.0000 | 0.0730 | 130 |
| AKT3 | ALE | annotated | ALE@chr1@243499786-243504348;243505334-243512324;243512426-243545510;243545597-243552729;243552943-243563720;243563848-243572926;243573048-243613671;243613739-243615096;243615161-243637611;243637742-243645893;243646037-243664772@243660395-243664772 | below | 0.7742 | 0.8175 | 1.1095 | 0.0433 | -2.61 | 0.9270 | 0.9645 | 1.0000 | 0.0730 | 130 |
| VEGFA | SE | annotated | SE@chr6@43781956-43782052@43778918-43784541 | below | 0.1064 | 0.1487 | 0.4742 | 0.0423 | -2.50 | 0.2707 | 0.3102 | 0.3521 | 0.0814 | 144 |
| AKT2 | MSE | annotated | MSE@chr19@40237969-40238091;40238905-40238973@40236385-40241938 | below | 0.9588 | 1.0000 | 1.0000 | 0.0412 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PARP1 | MXE | unannotated | MXE@chr1@226380164@226381068-226381208@226383103-226383183@226385504 | below | 0.4621 | 0.5024 | 0.6623 | 0.0403 | -3.00 | 0.5623 | 0.5819 | 0.6023 | 0.0400 | 144 |
| STAT1 | SE | unannotated | SE@chr2@191013525-191013674@191010004-191014018 | below | 0.9245 | 0.9648 | 1.0028 | 0.0403 | -6.27 | 0.9790 | 0.9841 | 0.9885 | 0.0095 | 144 |
| AKT3 | SE | annotated | SE@chr1@243613671-243613739@243573048-243615096 | below | 0.9600 | 1.0000 | 1.0000 | 0.0400 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 129 |
| PIK3CG | MSE | unannotated | MSE@chr7@106865565-106865776;106867550-106869556@106865426-106872537 | below | 0.9605 | 1.0000 | 1.0000 | 0.0395 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 34 |
| MAP2K1 | SE | annotated | SE@chr15@66484994-66485191@66481879-66487228 | below | 0.9433 | 0.9826 | 1.0104 | 0.0393 | -8.16 | 0.9931 | 1.0000 | 1.0000 | 0.0069 | 144 |
| HDAC7 | MSE | unannotated | MSE@chr12@47802224-47802274;47819767-47819928@47798972-47820483 | below | 0.9620 | 1.0000 | 1.0000 | 0.0380 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 37 |
| ROS1 | FIVE | annotated | FIVE@chr6@117567034-117569572@117567034-117570860 | below | 0.9167 | 0.9541 | 1.0275 | 0.0374 | -4.39 | 0.9816 | 0.9973 | 1.0000 | 0.0184 | 144 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80887195-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9627 | 1.0000 | 1.0000 | 0.0373 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 134 |
| PIK3R5 | MSE | unannotated | MSE@chr17@8887521-8887683;8888171-8888891@8887221-8889139 | below | 0.9627 | 1.0000 | 1.0000 | 0.0373 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80887195-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9628 | 1.0000 | 1.0000 | 0.0372 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 135 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9633 | 1.0000 | 1.0000 | 0.0367 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 135 |
| BTK | SE | annotated | SE@chrX@101354630-101354694@101353988-101356784 | below | 0.9633 | 1.0000 | 1.0000 | 0.0367 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT3 | SE | annotated | SE@chr1@243843125-243843282@243695716-243850040 | below | 0.9636 | 1.0000 | 1.0000 | 0.0364 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 100 |
| PIK3R1 | SE | annotated | SE@chr5@68273939-68274013@68273482-68279602 | below | 0.9638 | 1.0000 | 1.0000 | 0.0362 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 137 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754524-80768222;80774326-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9638 | 1.0000 | 1.0000 | 0.0362 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 134 |
| HSP90AA1 | MSE | unannotated | MSE@chr14@102082111-102082444;102083034-102083302@102081821-102083546 | below | 0.9549 | 0.9907 | 1.0056 | 0.0358 | -11.87 | 0.9963 | 0.9990 | 1.0000 | 0.0037 | 144 |
| WEE1 | THREE | unannotated | THREE@chr11@9576659-9577142@9576659-9577146 | below | 0.9643 | 1.0000 | 1.0000 | 0.0357 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3R1 | FIVE | annotated | FIVE@chr5@68274013-68279602@68273482-68279602 | below | 0.9646 | 1.0000 | 1.0000 | 0.0354 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 137 |
| AKT2 | MSE | annotated | MSE@chr19@40237969-40238091;40238905-40238973;40240045-40240121@40236385-40241938 | below | 0.9647 | 1.0000 | 1.0000 | 0.0353 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT2 | AFE | unannotated | AFE@chr19@40265351-40285181@40282561-40282667;40265351-40279107 | below | 0.9139 | 0.9492 | 1.0117 | 0.0353 | -4.23 | 0.9727 | 0.9801 | 0.9883 | 0.0156 | 144 |
| PIK3CD | MSE | unannotated | MSE@chr1@9579954-9581318;9588878-9589043@9573412-9595890 | below | 0.9647 | 1.0000 | 1.0000 | 0.0353 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| PIK3CD | MSE | unannotated | MSE@chr1@9579954-9581318;9588886-9589043@9573412-9595890 | below | 0.9647 | 1.0000 | 1.0000 | 0.0353 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| PIK3CD | MSE | unannotated | MSE@chr1@9579954-9581318;9588894-9589043@9573412-9595890 | below | 0.9647 | 1.0000 | 1.0000 | 0.0353 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80709114-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80880489-80883419;80883484-80883781;80883972-80885008;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9652 | 1.0000 | 1.0000 | 0.0348 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 135 |
| AKT3 | ALE | unannotated | ALE@chr1@243497560-243499737;243512426-243545510;243545597-243552729;243552943-243563720;243563848-243572926;243573048-243613671;243613739-243615096;243615161-243637611;243637742-243645893;243646037-243664772@243660395-243664772 | below | 0.7756 | 0.8104 | 1.1138 | 0.0347 | -2.48 | 0.9241 | 0.9639 | 1.0000 | 0.0759 | 131 |
| PIK3CD | SE | unannotated | SE@chr1@9579930-9580234@9573412-9582299 | below | 0.9505 | 0.9849 | 1.0091 | 0.0344 | -8.20 | 0.9940 | 1.0000 | 1.0000 | 0.0060 | 143 |
| RPTOR | AFE | unannotated | AFE@chr17@80553530-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9658 | 1.0000 | 1.0000 | 0.0342 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 134 |
| RPTOR | AFE | unannotated | AFE@chr17@80743427-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9659 | 1.0000 | 1.0000 | 0.0341 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 134 |
| RPTOR | AFE | unannotated | AFE@chr17@80790429-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9662 | 1.0000 | 1.0000 | 0.0338 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 134 |
| AKT3 | ALE | annotated | ALE@chr1@243613034-243613671;243613739-243615096;243615161-243637611;243637742-243645893;243646037-243664772@243660395-243664772 | below | 0.7929 | 0.8263 | 1.1042 | 0.0334 | -2.46 | 0.9305 | 0.9635 | 1.0000 | 0.0695 | 129 |
| STAT1 | SE | unannotated | SE@chr2@191001074-191003207@190999704-191007563 | below | 0.9649 | 0.9983 | 1.0010 | 0.0333 | -50.43 | 0.9993 | 1.0000 | 1.0000 | 0.0007 | 144 |
| PIK3CG | AFE | unannotated | AFE@chr7@106865350-106868242;106869556-106872537@106865426-106872537 | below | 0.9667 | 1.0000 | 1.0000 | 0.0333 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 54 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9570358-9573346@9556257-9573346 | below | 0.9667 | 1.0000 | 1.0000 | 0.0333 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| STAT1 | SE | annotated | SE@chr2@191013525-191013678@191010004-191014018 | below | 0.9481 | 0.9812 | 1.0003 | 0.0332 | -8.99 | 0.9884 | 0.9908 | 0.9931 | 0.0048 | 144 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9670 | 1.0000 | 1.0000 | 0.0330 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 134 |
| VEGFA | SE | annotated | SE@chr6@43781956-43782087@43778918-43784541 | below | 0.3000 | 0.3329 | 0.6404 | 0.0329 | -2.50 | 0.4482 | 0.4920 | 0.5251 | 0.0769 | 144 |
| PIK3CD | THREE | unannotated | THREE@chr1@9722356-9722528@9722356-9722557 | below | 0.9540 | 0.9867 | 1.0080 | 0.0327 | -8.64 | 0.9947 | 1.0000 | 1.0000 | 0.0053 | 144 |
| AKT2 | MSE | annotated | MSE@chr19@40237061-40238091;40238905-40238973;40240045-40240110@40236385-40241938 | below | 0.9674 | 1.0000 | 1.0000 | 0.0326 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| MDM2 | AFE | unannotated | AFE@chr12@68611043-68648699@68611104-68611413;68624873-68648699 | below | 0.9091 | 0.9414 | 1.0022 | 0.0323 | -4.20 | 0.9642 | 0.9730 | 0.9794 | 0.0152 | 144 |
| MTOR | SE | unannotated | SE@chr1@11082688-11082878@11081238-11087448 | below | 0.9174 | 0.9494 | 1.0225 | 0.0319 | -3.73 | 0.9768 | 0.9856 | 0.9951 | 0.0183 | 144 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9681 | 1.0000 | 1.0000 | 0.0319 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 134 |
| PIK3CA | MSE | unannotated | MSE@chr3@179324950-179325322;179327561-179327631@179323291-179328283 | below | 0.9684 | 1.0000 | 1.0000 | 0.0316 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CA | MSE | unannotated | MSE@chr3@179325046-179325322;179327561-179327631@179323291-179328283 | below | 0.9688 | 1.0000 | 1.0000 | 0.0312 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| TSC1 | SE | annotated | SE@chr9@132903651-132903817@132902787-132904411 | below | 0.9245 | 0.9558 | 1.0265 | 0.0312 | -4.26 | 0.9823 | 1.0000 | 1.0000 | 0.0177 | 141 |
| MDM2 | AFE | annotated | AFE@chr12@68611043-68648699@68621491-68624671;68624873-68648699 | below | 0.9091 | 0.9397 | 1.0024 | 0.0306 | -4.08 | 0.9632 | 0.9730 | 0.9789 | 0.0157 | 144 |
| PIK3CD | THREE | unannotated | THREE@chr1@9573412-9579954@9573412-9582299 | below | 0.9638 | 0.9937 | 1.0038 | 0.0300 | -14.46 | 0.9975 | 1.0000 | 1.0000 | 0.0025 | 144 |
| PIK3CG | SE | annotated | SE@chr7@106867550-106869556@106865426-106872537 | below | 0.9701 | 1.0000 | 1.0000 | 0.0299 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 62 |
| BTK | MSE | annotated | MSE@chrX@101354630-101354694;101356052-101356349@101353988-101356784 | below | 0.9702 | 1.0000 | 1.0000 | 0.0298 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3C2B | AFE | annotated | AFE@chr1@204489931-204490068;204469886-204489816;204465319-204468870@204465319-204466771 | below | 0.9703 | 1.0000 | 1.0000 | 0.0297 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 106 |
| PIK3CD | SE | unannotated | SE@chr1@9579954-9580234@9573412-9595890 | below | 0.9708 | 1.0000 | 1.0000 | 0.0292 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT2 | AFE | unannotated | AFE@chr19@40347365-40348324;40341890-40343475;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40295341-40322028;40284808-40292593;40265351-40279107@40282561-40282667;40265351-40266011 | below | 0.9714 | 1.0000 | 1.0000 | 0.0286 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 137 |
| AKT2 | AFE | annotated | AFE@chr19@40265351-40285181@40265351-40266206 | below | 0.9718 | 1.0000 | 1.0000 | 0.0282 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT2 | AFE | annotated | AFE@chr19@40265351-40285181@40265351-40285049 | below | 0.9718 | 1.0000 | 1.0000 | 0.0282 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| TSC1 | SE | annotated | SE@chr9@132925587-132927304@132923492-132928767 | below | 0.9718 | 1.0000 | 1.0000 | 0.0282 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 135 |
| STAT3 | FIVE | annotated | FIVE@chr17@42317224-42322282@42317224-42322285 | below | 0.7193 | 0.7469 | 0.8679 | 0.0276 | -2.98 | 0.7923 | 0.8094 | 0.8225 | 0.0302 | 144 |
| PIK3CA | SE | unannotated | SE@chr3@179325042-179327631@179323291-179328283 | below | 0.9726 | 1.0000 | 1.0000 | 0.0274 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BTK | SE | annotated | SE@chrX@101356052-101356268@101353988-101356784 | below | 0.9726 | 1.0000 | 1.0000 | 0.0274 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CA | MSE | unannotated | MSE@chr3@179325042-179325322;179327561-179327631@179323291-179328283 | below | 0.9729 | 1.0000 | 1.0000 | 0.0271 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| MAP2K4 | SE | unannotated | SE@chr17@12069660-12081530@12054991-12095575 | below | 0.7297 | 0.7568 | 1.0720 | 0.0271 | -2.34 | 0.8750 | 0.9143 | 0.9538 | 0.0788 | 143 |
| PIK3CA | THREE | annotated | THREE@chr3@179218334-179219196@179218334-179219571 | below | 0.9259 | 0.9527 | 1.0284 | 0.0268 | -3.92 | 0.9811 | 1.0000 | 1.0000 | 0.0189 | 144 |
| ERBB3 | AFE | unannotated | AFE@chr12@55967934-55968049;55968169-55968778;55968948-55969475;55969576-55971044;55971247-55971521;55974139-55986869;55987123-55989947;55990098-55990682;55990804-55991360;55991453-55992097;56002720-56003618;56005679-56007202;56007734-56011417;56011494-56018126;56018177-56025054@56019415-56024662;56024905-56025054 | below | 0.9733 | 1.0000 | 1.0000 | 0.0267 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BTK | MSE | annotated | MSE@chrX@101354570-101354694;101356052-101356268@101353988-101356784 | below | 0.9733 | 1.0000 | 1.0000 | 0.0267 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT2 | MSE | annotated | MSE@chr19@40237969-40238091;40238905-40240110@40236385-40241938 | below | 0.9737 | 1.0000 | 1.0000 | 0.0263 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RPTOR | AFE | unannotated | AFE@chr17@80892365-80892729;80892869-80893707@80893209-80893707 | below | 0.9738 | 1.0000 | 1.0000 | 0.0262 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 117 |
| RPTOR | AFE | unannotated | AFE@chr17@80857654-80857790;80857900-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9741 | 1.0000 | 1.0000 | 0.0259 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 131 |
| MAP2K1 | SE | annotated | SE@chr15@66484990-66485191@66481879-66487228 | below | 0.9656 | 0.9915 | 1.0051 | 0.0259 | -10.11 | 0.9966 | 1.0000 | 1.0000 | 0.0034 | 144 |
| AKT2 | MSE | annotated | MSE@chr19@40237969-40238091;40238905-40238973;40240045-40240110@40236385-40241938 | below | 0.9742 | 1.0000 | 1.0000 | 0.0258 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3C3 | SE | unannotated | SE@chr18@42040677-42040741@42038850-42043733 | below | 0.9745 | 1.0000 | 1.0000 | 0.0255 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326483-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40273630-40285181;40269530-40270498;40268685-40269423;40265351-40268584 | below | 0.8732 | 0.8986 | 1.0376 | 0.0254 | -2.85 | 0.9507 | 0.9724 | 0.9855 | 0.0347 | 140 |
| BRAF | AFE | unannotated | AFE@chr7@140479185-140479289;140472011-140479160@140472011-140478379 | below | 0.9747 | 1.0000 | 1.0000 | 0.0253 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BRAF | AFE | unannotated | AFE@chr7@140479194-140479277;140472011-140479160@140472011-140478379 | below | 0.9747 | 1.0000 | 1.0000 | 0.0253 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| TSC1 | MSE | annotated | MSE@chr9@132925587-132925739;132927201-132927304@132923492-132928767 | below | 0.9748 | 1.0000 | 1.0000 | 0.0252 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 136 |
| BRAF | THREE | annotated | THREE@chr7@140794467-140800362@140794415-140800362 | below | 0.9375 | 0.9625 | 1.0225 | 0.0250 | -4.17 | 0.9850 | 1.0000 | 1.0000 | 0.0150 | 143 |
| PIK3CA | SE | annotated | SE@chr3@179219196-179219277@179218334-179219571 | below | 0.9292 | 0.9541 | 1.0275 | 0.0249 | -3.86 | 0.9817 | 1.0000 | 1.0000 | 0.0183 | 144 |
| ERBB3 | MSE | unannotated | MSE@chr12@56158902-56158920;56159587-56159730@56158711-56159975 | below | 0.8329 | 0.8577 | 0.9596 | 0.0248 | -2.93 | 0.8959 | 0.9075 | 0.9214 | 0.0255 | 144 |
| RPTOR | AFE | unannotated | AFE@chr17@80879983-80880415;80883484-80883781;80883972-80885008;80892869-80893707@80893209-80893707 | below | 0.9758 | 1.0000 | 1.0000 | 0.0242 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 129 |
| PARP2 | THREE | annotated | THREE@chr14@20354247-20354809@20354247-20354835 | below | 0.7434 | 0.7673 | 1.0105 | 0.0239 | -2.41 | 0.8585 | 0.8898 | 0.9193 | 0.0608 | 144 |
| PIK3CD | SE | unannotated | SE@chr1@9579954-9589043@9573412-9595890 | below | 0.9762 | 1.0000 | 1.0000 | 0.0238 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | SE | unannotated | SE@chr1@9579954-9580234@9573412-9582299 | below | 0.9701 | 0.9938 | 1.0037 | 0.0237 | -12.10 | 0.9975 | 1.0000 | 1.0000 | 0.0025 | 144 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326483-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40282561-40282667;40265351-40266011 | below | 0.9764 | 1.0000 | 1.0000 | 0.0236 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 140 |
| PIK3CA | FIVE | annotated | FIVE@chr3@179219277-179219571@179218334-179219571 | below | 0.9322 | 0.9555 | 1.0267 | 0.0233 | -3.81 | 0.9822 | 1.0000 | 1.0000 | 0.0178 | 144 |
| HSP90AA1 | SE | unannotated | SE@chr14@102082111-102082444@102081821-102083034 | below | 0.9702 | 0.9933 | 1.0010 | 0.0232 | -14.22 | 0.9962 | 0.9974 | 0.9981 | 0.0019 | 144 |
| HDAC7 | FIVE | unannotated | FIVE@chr12@47802274-47819767@47802274-47820483 | below | 0.8750 | 0.8979 | 1.0612 | 0.0229 | -3.06 | 0.9592 | 1.0000 | 1.0000 | 0.0408 | 55 |
| JAK3 | MSE | unannotated | MSE@chr19@17821317-17821575;17823636-17826910@17817059-17830108 | below | 0.7719 | 0.7945 | 1.1233 | 0.0226 | -2.30 | 0.9178 | 0.9608 | 1.0000 | 0.0822 | 142 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341786;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40282561-40282667;40265351-40266011 | below | 0.9774 | 1.0000 | 1.0000 | 0.0226 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 141 |
| PIK3C3 | THREE | unannotated | THREE@chr18@42038850-42040677@42038850-42043733 | below | 0.9775 | 1.0000 | 1.0000 | 0.0225 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341786;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40273630-40285181;40269530-40270498;40268685-40269423;40265351-40268584 | below | 0.8784 | 0.9007 | 1.0374 | 0.0224 | -2.77 | 0.9520 | 0.9730 | 0.9862 | 0.0342 | 141 |
| IL6R | THREE | unannotated | THREE@chr1@154448171-154449911@154448171-154454488 | below | 0.9778 | 1.0000 | 1.0000 | 0.0222 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 65 |
| STAT1 | FIVE | annotated | FIVE@chr2@191010004-191013525@191010004-191014018 | below | 0.9608 | 0.9821 | 1.0015 | 0.0214 | -6.45 | 0.9894 | 0.9920 | 0.9942 | 0.0048 | 144 |
| RPTOR | AFE | unannotated | AFE@chr17@80890133-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9787 | 1.0000 | 1.0000 | 0.0213 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 129 |
| RPTOR | AFE | unannotated | AFE@chr17@80886910-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9789 | 1.0000 | 1.0000 | 0.0211 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 129 |
| JAK3 | SE | unannotated | SE@chr19@17821317-17826910@17817059-17830108 | below | 0.8354 | 0.8563 | 1.0862 | 0.0209 | -2.40 | 0.9425 | 0.9733 | 1.0000 | 0.0575 | 143 |
| RAF1 | MXE | annotated | MXE@chr3@12585253@12585681-12585819@12586275-12586344@12587591 | below | 0.9515 | 0.9723 | 1.0166 | 0.0209 | -3.85 | 0.9889 | 0.9941 | 1.0000 | 0.0111 | 144 |
| RAF1 | FIVE | annotated | FIVE@chr3@12585253-12585681@12585253-12586275 | below | 0.9515 | 0.9723 | 1.0166 | 0.0208 | -3.85 | 0.9889 | 0.9941 | 1.0000 | 0.0111 | 144 |
| JAK3 | ALE | unannotated | ALE@chr19@17802010-17826308;17826910-17830108@17817059-17830108 | below | 0.8344 | 0.8550 | 1.0870 | 0.0206 | -2.42 | 0.9420 | 0.9750 | 1.0000 | 0.0580 | 143 |
| RAF1 | MSE | annotated | MSE@chr3@12586275-12586344;12587591-12587637@12585253-12590798 | below | 0.9795 | 1.0000 | 1.0000 | 0.0205 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT2 | AFE | annotated | AFE@chr19@40265351-40285181@40269085-40279107;40265351-40268584 | below | 0.9517 | 0.9720 | 1.0145 | 0.0203 | -3.87 | 0.9879 | 0.9929 | 0.9986 | 0.0106 | 144 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326483-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40269085-40279107;40265351-40268584 | below | 0.8552 | 0.8751 | 1.0578 | 0.0199 | -2.39 | 0.9436 | 0.9644 | 0.9893 | 0.0457 | 140 |
| STAT1 | AFE | annotated | AFE@chr2@191013678-191014018;191010004-191013525;190977025-191009876@190979866-190980155;190979106-190979772;190977025-190978856 | below | 0.4591 | 0.4790 | 0.6368 | 0.0199 | -2.58 | 0.5382 | 0.5610 | 0.5776 | 0.0394 | 144 |
| ERBB3 | SE | unannotated | SE@chr12@56159595-56159730@56158711-56159975 | below | 0.8801 | 0.8998 | 0.9733 | 0.0197 | -3.02 | 0.9274 | 0.9357 | 0.9457 | 0.0184 | 144 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9580234-9582299@9573412-9582299 | below | 0.9746 | 0.9939 | 1.0037 | 0.0193 | -10.43 | 0.9976 | 1.0000 | 1.0000 | 0.0024 | 144 |
| RAF1 | MXE | annotated | MXE@chr3@12585253@12585681-12585781@12586275-12586344@12587591 | below | 0.9533 | 0.9723 | 1.0166 | 0.0191 | -3.69 | 0.9889 | 0.9941 | 1.0000 | 0.0111 | 144 |
| JAK3 | SE | unannotated | SE@chr19@17823636-17826910@17817059-17830108 | below | 0.8365 | 0.8550 | 1.0870 | 0.0186 | -2.36 | 0.9420 | 0.9733 | 1.0000 | 0.0580 | 143 |
| BTK | MSE | annotated | MSE@chrX@101354630-101354694;101356052-101356268@101353988-101356784 | below | 0.9818 | 1.0000 | 1.0000 | 0.0182 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| STAT1 | FIVE | annotated | FIVE@chr2@190999704-191001074@190999704-191007563 | below | 0.9821 | 0.9991 | 1.0005 | 0.0170 | -51.32 | 0.9997 | 1.0000 | 1.0000 | 0.0003 | 144 |
| BTK | SE | annotated | SE@chrX@101354630-101356268@101353988-101356784 | below | 0.9832 | 1.0000 | 1.0000 | 0.0168 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | MSE | unannotated | MSE@chr1@9579954-9580234;9582299-9589043@9573412-9595890 | below | 0.9834 | 1.0000 | 1.0000 | 0.0166 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RPTOR | ALE | unannotated | ALE@chr17@80928291-80929900;80925480-80928277;80923673-80925370;80922827-80923490;80908929-80922724@80908929-80909554 | below | 0.9836 | 1.0000 | 1.0000 | 0.0164 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 122 |
| RPTOR | AFE | annotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80709114-80730560;80730706-80754010@80743427-80754010 | below | 0.9836 | 1.0000 | 1.0000 | 0.0164 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 131 |
| IL6R | SE | unannotated | SE@chr1@154449911-154449980@154448171-154454488 | below | 0.9837 | 1.0000 | 1.0000 | 0.0163 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 65 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341786;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40273630-40274160;40268685-40269423;40265351-40268584 | below | 0.8667 | 0.8822 | 1.0426 | 0.0155 | -2.49 | 0.9423 | 0.9667 | 0.9824 | 0.0401 | 141 |
| BTK | THREE | annotated | THREE@chrX@101356268-101356784@101353988-101356784 | below | 0.9847 | 1.0000 | 1.0000 | 0.0153 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RPTOR | AFE | annotated | AFE@chr17@80545791-80625691;80625793-80707841;80707999-80730560;80730706-80754010@80743427-80754010 | below | 0.9848 | 1.0000 | 1.0000 | 0.0152 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 132 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9664596;9664758-9691467;9691571-9710105;9710280-9710424;9710596-9715541@9712098-9715541 | below | 0.9849 | 1.0000 | 1.0000 | 0.0151 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 137 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9688131;9688313-9691467;9691571-9710105;9710280-9710424;9710596-9715541@9712098-9715541 | below | 0.9850 | 1.0000 | 1.0000 | 0.0150 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 137 |
| PIK3CD | THREE | unannotated | THREE@chr1@9573412-9579954@9573412-9595890 | below | 0.9852 | 1.0000 | 1.0000 | 0.0148 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RPTOR | AFE | unannotated | AFE@chr17@80553530-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010@80743427-80754010 | below | 0.9853 | 1.0000 | 1.0000 | 0.0147 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 132 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326483-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40273630-40274160;40268685-40269423;40265351-40268584 | below | 0.8611 | 0.8756 | 1.0464 | 0.0145 | -2.44 | 0.9397 | 0.9651 | 0.9824 | 0.0427 | 140 |
| STAT3 | FIVE | annotated | FIVE@chr17@42323143-42323260@42323143-42323287 | below | 0.9196 | 0.9338 | 0.9965 | 0.0142 | -2.91 | 0.9573 | 0.9652 | 0.9730 | 0.0157 | 144 |
| BTK | MSE | annotated | MSE@chrX@101354630-101354694;101356784-101356914@101353988-101357509 | below | 0.9859 | 1.0000 | 1.0000 | 0.0141 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| STAT1 | SE | annotated | SE@chr2@191001074-191001163@190999704-191007563 | below | 0.9851 | 0.9991 | 1.0005 | 0.0140 | -41.72 | 0.9996 | 1.0000 | 1.0000 | 0.0004 | 144 |
| RAF1 | SE | annotated | SE@chr3@12586275-12587637@12585253-12590798 | below | 0.9862 | 1.0000 | 1.0000 | 0.0138 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3C2B | AFE | annotated | AFE@chr1@204469886-204494356;204465319-204468870@204465319-204466771 | below | 0.9865 | 1.0000 | 1.0000 | 0.0135 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 127 |
| HSP90B1 | SE | unannotated | SE@chr12@103932277-103932418@103931623-103932826 | below | 0.9468 | 0.9600 | 1.0240 | 0.0132 | -3.33 | 0.9840 | 1.0000 | 1.0000 | 0.0160 | 144 |
| RPTOR | ALE | unannotated | ALE@chr17@80925480-80925732;80923673-80925370;80922827-80923490;80908929-80922724@80908929-80909554 | below | 0.9868 | 1.0000 | 1.0000 | 0.0132 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 131 |
| RPTOR | ALE | unannotated | ALE@chr17@80925480-80929942;80923673-80925370;80922827-80923490;80908929-80922724@80908929-80909554 | below | 0.9868 | 1.0000 | 1.0000 | 0.0132 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 131 |
| STAT2 | THREE | annotated | THREE@chr12@56349636-56350097@56349509-56350097 | below | 0.9870 | 1.0000 | 1.0000 | 0.0130 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3R5 | FIVE | annotated | FIVE@chr17@8890126-8890738@8890126-8893586 | below | 0.9744 | 0.9873 | 1.0076 | 0.0130 | -5.05 | 0.9949 | 1.0000 | 1.0000 | 0.0051 | 141 |
| PIK3R5 | SE | annotated | SE@chr17@8890738-8890912@8890126-8893586 | below | 0.9729 | 0.9857 | 1.0086 | 0.0129 | -4.75 | 0.9943 | 1.0000 | 1.0000 | 0.0057 | 141 |
| STAT2 | SE | annotated | SE@chr12@56349589-56349636@56349509-56350097 | below | 0.9871 | 1.0000 | 1.0000 | 0.0129 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BRAF | THREE | annotated | THREE@chr7@140800481-140801412@140800462-140801412 | below | 0.9091 | 0.9219 | 1.0469 | 0.0128 | -2.91 | 0.9688 | 1.0000 | 1.0000 | 0.0312 | 137 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9672109;9672722-9687338;9710280-9710424;9710596-9715541@9712098-9715541 | below | 0.9872 | 1.0000 | 1.0000 | 0.0128 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 137 |
| MAP2K4 | SE | unannotated | SE@chr17@12129139-12129584@12125371-12139839 | below | 0.9310 | 0.9438 | 1.0337 | 0.0128 | -3.07 | 0.9775 | 1.0000 | 1.0000 | 0.0225 | 144 |
| STAT2 | FIVE | annotated | FIVE@chr12@56349509-56349589@56349509-56350097 | below | 0.9873 | 1.0000 | 1.0000 | 0.0127 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RAF1 | MSE | annotated | MSE@chr3@12585681-12585819;12587591-12587637@12585253-12590798 | below | 0.9874 | 1.0000 | 1.0000 | 0.0126 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RPTOR | AFE | annotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010@80743427-80754010 | below | 0.9876 | 1.0000 | 1.0000 | 0.0124 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 135 |
| RAF1 | MSE | annotated | MSE@chr3@12585681-12585781;12587591-12587637@12585253-12590798 | below | 0.9877 | 1.0000 | 1.0000 | 0.0123 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| JAK3 | MSE | unannotated | MSE@chr19@17820396-17820490;17821317-17821575;17823636-17826910@17817059-17830108 | below | 0.7174 | 0.7297 | 1.1622 | 0.0123 | -2.13 | 0.8919 | 0.9481 | 1.0000 | 0.1081 | 137 |
| PIK3CD | AFE | unannotated | AFE@chr1@9689721-9691467;9691571-9710105;9710280-9710424;9710596-9715541@9712098-9715541 | below | 0.9878 | 1.0000 | 1.0000 | 0.0122 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 138 |
| RAF1 | MXE | annotated | MXE@chr3@12585253@12585681-12585799@12586275-12586344@12587591 | below | 0.9722 | 0.9843 | 1.0094 | 0.0121 | -3.93 | 0.9937 | 0.9969 | 1.0000 | 0.0063 | 144 |
| RPTOR | ALE | unannotated | ALE@chr17@80966126-80981661;80963057-80964262;80962577-80962928;80960205-80961394;80957730-80960078;80949547-80957624;80947351-80949443;80945781-80947227;80940601-80945667;80925480-80940496;80923673-80925370;80922827-80923490;80908929-80922724@80908929-80909554 | below | 0.9881 | 1.0000 | 1.0000 | 0.0119 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 138 |
| RPTOR | ALE | unannotated | ALE@chr17@80966126-80981661;80963057-80964262;80962577-80962928;80961480-80962461;80960205-80961394;80957730-80960078;80949547-80957624;80947351-80949443;80945781-80947227;80940601-80945667;80925480-80940496;80923673-80925370;80922827-80923490;80908929-80922724@80908929-80909554 | below | 0.9881 | 1.0000 | 1.0000 | 0.0119 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 139 |
| FGFR1 | SE | unannotated | SE@chr8@38338536-38338607@38337467-38347497 | below | 0.9884 | 1.0000 | 1.0000 | 0.0116 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RPTOR | SE | unannotated | SE@chr17@80962461-80962577@80961480-80962928 | below | 0.9885 | 1.0000 | 1.0000 | 0.0115 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| ERBB3 | FIVE | annotated | FIVE@chr12@56159730-56159975@56158711-56159975 | below | 0.9362 | 0.9476 | 0.9868 | 0.0113 | -3.11 | 0.9623 | 0.9668 | 0.9721 | 0.0098 | 144 |
| AKT2 | AFE | unannotated | AFE@chr19@40347365-40348324;40341890-40343475;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40295341-40322028;40284808-40292593;40265351-40279107@40273630-40274160;40268685-40269423;40265351-40268584 | below | 0.8361 | 0.8473 | 1.0565 | 0.0112 | -2.33 | 0.9257 | 0.9577 | 0.9780 | 0.0523 | 137 |
| RPTOR | FIVE | unannotated | FIVE@chr17@80962577-80962928@80961480-80962928 | below | 0.9889 | 1.0000 | 1.0000 | 0.0111 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 142 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341786;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40269085-40279107;40265351-40268584 | below | 0.8609 | 0.8718 | 1.0588 | 0.0109 | -2.23 | 0.9419 | 0.9654 | 0.9887 | 0.0467 | 141 |
| HSP90B1 | MSE | unannotated | MSE@chr12@103931711-103931748;103932277-103932418@103931623-103932826 | below | 0.8625 | 0.8730 | 1.0762 | 0.0105 | -2.71 | 0.9492 | 1.0000 | 1.0000 | 0.0508 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9664596;9664758-9710424;9710596-9715541@9712098-9715541 | below | 0.9900 | 1.0000 | 1.0000 | 0.0100 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 138 |
| HSP90B1 | SE | unannotated | SE@chr12@103932279-103932418@103931623-103932826 | below | 0.9034 | 0.9134 | 1.0520 | 0.0099 | -2.79 | 0.9653 | 1.0000 | 1.0000 | 0.0347 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9663332;9663544-9664596;9664758-9691467;9691571-9710424;9710596-9715541@9712098-9715541 | below | 0.9901 | 1.0000 | 1.0000 | 0.0099 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 138 |
| PIK3CD | AFE | unannotated | AFE@chr1@9689725-9689894;9693571-9710424;9710596-9715541@9712098-9715541 | below | 0.9901 | 1.0000 | 1.0000 | 0.0099 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 138 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9659795;9659893-9664596;9664758-9691467;9691571-9710424;9710596-9715541@9712098-9715541 | below | 0.9902 | 1.0000 | 1.0000 | 0.0098 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 138 |
| FGFR1 | THREE | unannotated | THREE@chr8@38338607-38347497@38337467-38347497 | below | 0.9902 | 1.0000 | 1.0000 | 0.0098 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| TSC2 | SE | annotated | SE@chr16@2048587-2048753@2048065-2050400 | below | 0.9902 | 1.0000 | 1.0000 | 0.0098 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 132 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9710105;9710280-9710424;9710596-9715541@9712098-9715541 | below | 0.9904 | 1.0000 | 1.0000 | 0.0096 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 138 |
| RAF1 | MSE | annotated | MSE@chr3@12585681-12585799;12587591-12587637@12585253-12590798 | below | 0.9905 | 1.0000 | 1.0000 | 0.0095 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| CCND3 | FIVE | unannotated | FIVE@chr6@41940585-41941452@41940585-41959189 | below | 0.9906 | 1.0000 | 1.0000 | 0.0094 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| JAK1 | SE | annotated | SE@chr1@64841556-64841601@64841339-64844064 | below | 0.9906 | 1.0000 | 1.0000 | 0.0094 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| ERBB3 | SE | unannotated | SE@chr12@56143228-56143333@56143148-56143580 | below | 0.9908 | 1.0000 | 1.0000 | 0.0092 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| ERBB3 | FIVE | unannotated | FIVE@chr12@56143333-56143580@56143148-56143580 | below | 0.9909 | 1.0000 | 1.0000 | 0.0091 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| TSC1 | SE | annotated | SE@chr9@132903651-132903802@132902787-132904411 | below | 0.9048 | 0.9138 | 1.0517 | 0.0090 | -2.76 | 0.9655 | 1.0000 | 1.0000 | 0.0345 | 129 |
| MAP2K1 | FIVE | annotated | FIVE@chr15@66489763-66490502@66489276-66490502 | below | 0.9845 | 0.9932 | 1.0041 | 0.0087 | -5.67 | 0.9973 | 1.0000 | 1.0000 | 0.0027 | 144 |
| RAF1 | SE | annotated | SE@chr3@12585681-12587637@12585253-12590798 | below | 0.9916 | 1.0000 | 1.0000 | 0.0084 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| MDM2 | MSE | annotated | MSE@chr12@68813554-68813628;68815628-68815720@68809292-68816812 | below | 0.9626 | 0.9708 | 1.0175 | 0.0082 | -3.20 | 0.9883 | 1.0000 | 1.0000 | 0.0117 | 134 |
| PIK3CA | FIVE | unannotated | FIVE@chr3@179367592-179368036@179365225-179368036 | below | 0.9643 | 0.9724 | 1.0166 | 0.0081 | -2.83 | 0.9890 | 0.9956 | 1.0000 | 0.0110 | 144 |
| HSP90B1 | SE | unannotated | SE@chr12@103932281-103932418@103931623-103932826 | below | 0.9049 | 0.9130 | 1.0522 | 0.0081 | -2.73 | 0.9652 | 1.0000 | 1.0000 | 0.0348 | 144 |
| MAP2K1 | SE | unannotated | SE@chr15@66489215-66489276@66487292-66490502 | below | 0.9921 | 1.0000 | 1.0000 | 0.0079 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9629915-9630138;9630224-9691467;9691571-9710424;9710596-9715541@9712098-9715541 | below | 0.9921 | 1.0000 | 1.0000 | 0.0079 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 138 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9659795;9659893-9691467;9691571-9710424;9710596-9715541@9712098-9715541 | below | 0.9921 | 1.0000 | 1.0000 | 0.0079 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 138 |
| PIK3CD | AFE | unannotated | AFE@chr1@9687673-9688131;9688313-9691467;9691571-9710424;9710596-9715541@9712098-9715541 | below | 0.9921 | 1.0000 | 1.0000 | 0.0079 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 138 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9664596;9664758-9691467;9691571-9710424;9710596-9715541@9712098-9715541 | below | 0.9921 | 1.0000 | 1.0000 | 0.0079 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 138 |
| PIK3CD | AFE | unannotated | AFE@chr1@9629995-9630138;9630224-9691467;9691571-9710424;9710596-9715541@9712098-9715541 | below | 0.9921 | 1.0000 | 1.0000 | 0.0079 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 138 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9688131;9688313-9691467;9691571-9710424;9710596-9715541@9712098-9715541 | below | 0.9921 | 1.0000 | 1.0000 | 0.0079 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 138 |
| MAP2K1 | SE | unannotated | SE@chr15@66489718-66489763@66487292-66490502 | below | 0.9922 | 1.0000 | 1.0000 | 0.0078 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| KRAS | SE | annotated | SE@chr12@25227234-25227412@25225773-25245274 | below | 0.9318 | 0.9396 | 1.0363 | 0.0078 | -2.82 | 0.9758 | 1.0000 | 1.0000 | 0.0242 | 144 |
| TSC1 | FIVE | unannotated | FIVE@chr9@132910689-132911002@132910689-132911453 | below | 0.8000 | 0.8077 | 1.1154 | 0.0077 | -2.60 | 0.9231 | 1.0000 | 1.0000 | 0.0769 | 65 |
| RAF1 | THREE | annotated | THREE@chr3@12599808-12600152@12599806-12600152 | below | 0.9928 | 1.0000 | 1.0000 | 0.0072 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| MDM2 | MSE | annotated | MSE@chr12@68813554-68813628;68814603-68814689@68809292-68816812 | below | 0.9611 | 0.9684 | 1.0190 | 0.0072 | -3.07 | 0.9874 | 1.0000 | 1.0000 | 0.0126 | 134 |
| AKT2 | AFE | unannotated | AFE@chr19@40265351-40285181@40282561-40282667;40265351-40266011 | below | 0.9928 | 1.0000 | 1.0000 | 0.0072 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RAF1 | THREE | annotated | THREE@chr3@12587637-12590798@12585253-12590798 | below | 0.9928 | 1.0000 | 1.0000 | 0.0072 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BTK | SE | annotated | SE@chrX@101356784-101356955@101353988-101357509 | below | 0.9930 | 1.0000 | 1.0000 | 0.0070 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| TSC1 | FIVE | annotated | FIVE@chr9@132900837-132901589@132900837-132901631 | below | 0.8043 | 0.8112 | 1.0526 | 0.0069 | -2.11 | 0.9017 | 0.9314 | 0.9621 | 0.0603 | 142 |
| MDM2 | SE | annotated | SE@chr12@68828771-68828931@68824651-68839274 | below | 0.9931 | 1.0000 | 1.0000 | 0.0069 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 142 |
| MAP2K1 | SE | annotated | SE@chr15@66489718-66489763@66489276-66490502 | below | 0.9856 | 0.9922 | 1.0047 | 0.0066 | -4.60 | 0.9969 | 1.0000 | 1.0000 | 0.0031 | 144 |
| TSC2 | THREE | annotated | THREE@chr16@2054440-2055402@2054440-2055419 | below | 0.9936 | 1.0000 | 1.0000 | 0.0064 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 130 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9710424;9710596-9715541@9712098-9715541 | below | 0.9937 | 1.0000 | 1.0000 | 0.0063 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 139 |
| STAT3 | MSE | annotated | MSE@chr17@42324711-42324825;42324963-42325061@42323625-42326116 | below | 0.9836 | 0.9899 | 1.0061 | 0.0063 | -4.05 | 0.9960 | 1.0000 | 1.0000 | 0.0040 | 144 |
| STAT2 | FIVE | annotated | FIVE@chr12@56283857-56285916@56283857-56286595 | below | 0.9938 | 1.0000 | 1.0000 | 0.0062 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| HSP90B1 | FIVE | unannotated | FIVE@chr12@103932418-103932826@103931623-103932826 | below | 0.9493 | 0.9555 | 1.0267 | 0.0062 | -2.85 | 0.9822 | 1.0000 | 1.0000 | 0.0178 | 144 |
| BTK | MSE | annotated | MSE@chrX@101354630-101354694;101356784-101356955@101353988-101357509 | below | 0.9939 | 1.0000 | 1.0000 | 0.0061 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9689721-9691467;9691571-9710424;9710596-9715541@9712098-9715541 | below | 0.9940 | 1.0000 | 1.0000 | 0.0060 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 139 |
| BTK | MSE | annotated | MSE@chrX@101354630-101354694;101356052-101356349;101356784-101356955@101353988-101357509 | below | 0.9941 | 1.0000 | 1.0000 | 0.0059 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| MDM2 | SE | annotated | SE@chr12@68813554-68813628@68809292-68816812 | below | 0.9855 | 0.9914 | 1.0052 | 0.0059 | -4.21 | 0.9965 | 1.0000 | 1.0000 | 0.0035 | 141 |
| BTK | MSE | annotated | MSE@chrX@101354570-101354694;101356052-101356268;101356784-101356955@101353988-101357509 | below | 0.9945 | 1.0000 | 1.0000 | 0.0055 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| TSC2 | AFE | annotated | AFE@chr16@2048273-2048587;2048753-2050400;2050486-2053342;2053452-2054296;2054440-2055402;2055519-2056196;2056244-2056644;2056769-2057105;2057178-2058747;2058873-2060670;2060813-2061871;2062008-2062497;2062600-2062972;2063053-2064272;2064427-2065519;2065635-2070456;2070578-2071510;2071616-2071784;2071934-2072241;2072363-2072849;2072983-2074200;2074389-2075799;2075892-2076068;2076170-2076491;2076585-2079035;2079196-2079276;2079428-2079557;2079669-2080165;2080377-2081595;2081798-2083695@2082558-2083695 | below | 0.9945 | 1.0000 | 1.0000 | 0.0055 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 139 |
| TSC2 | AFE | annotated | AFE@chr16@2048065-2050400;2050486-2053342;2053452-2054296;2054440-2055402;2055519-2056196;2056244-2056644;2056769-2057105;2057178-2058747;2058873-2060670;2060813-2061871;2062008-2062497;2062600-2062972;2063053-2064272;2064427-2065519;2065635-2070456;2070578-2071510;2071616-2071784;2071934-2072241;2072363-2072849;2072983-2074200;2074389-2075799;2075892-2076068;2076170-2076491;2076585-2079032;2079196-2079276;2079428-2079557;2079669-2080165;2080377-2081595;2081798-2083695@2082558-2083695 | below | 0.9946 | 1.0000 | 1.0000 | 0.0054 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 139 |
| PIK3CD | AFE | unannotated | AFE@chr1@9629667-9630138;9651802-9691467;9691571-9710424;9710596-9715541@9712098-9715541 | below | 0.9947 | 1.0000 | 1.0000 | 0.0053 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 138 |
| HSP90AA1 | THREE | unannotated | THREE@chr14@102083302-102083546@102083192-102083546 | below | 0.9764 | 0.9817 | 1.0110 | 0.0053 | -3.23 | 0.9927 | 1.0000 | 1.0000 | 0.0073 | 144 |
| BTK | MSE | annotated | MSE@chrX@101356052-101356268;101356784-101356955@101353988-101357509 | below | 0.9947 | 1.0000 | 1.0000 | 0.0053 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| MDM2 | MSE | annotated | MSE@chr12@68835829-68835984;68836672-68836749@68824651-68839274 | below | 0.9949 | 1.0000 | 1.0000 | 0.0051 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| TSC2 | AFE | annotated | AFE@chr16@2061437-2061871;2062008-2062497;2062600-2062972;2063053-2064272;2064427-2065519;2065635-2070456;2070578-2071510;2071616-2071784;2071934-2072241;2072363-2072849;2072983-2074200;2074389-2075799;2075892-2076068;2076170-2076491;2076585-2079032;2079196-2079276;2079428-2079557;2079669-2080165;2080377-2081595;2081798-2083695@2082558-2083695 | below | 0.9949 | 1.0000 | 1.0000 | 0.0051 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 142 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9664596;9664758-9691467;9691571-9710105;9710280-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9950 | 1.0000 | 1.0000 | 0.0050 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9688131;9688313-9691467;9691571-9710105;9710280-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9950 | 1.0000 | 1.0000 | 0.0050 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| MDM2 | MSE | annotated | MSE@chr12@68828771-68828931;68835829-68835843;68836672-68836749@68824651-68839274 | below | 0.9952 | 1.0000 | 1.0000 | 0.0048 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9664596;9664758-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9717046;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9952 | 1.0000 | 1.0000 | 0.0048 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| PIK3CD | AFE | unannotated | AFE@chr1@9630224-9664596;9664758-9691467;9691571-9710105;9715769-9715849;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9953 | 1.0000 | 1.0000 | 0.0047 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9663332;9663544-9664596;9664758-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9954 | 1.0000 | 1.0000 | 0.0046 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9659795;9659893-9664596;9664758-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9954 | 1.0000 | 1.0000 | 0.0046 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| PIK3CD | AFE | unannotated | AFE@chr1@9689721-9691467;9691571-9710105;9710280-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9955 | 1.0000 | 1.0000 | 0.0045 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9672109;9672722-9687338;9710280-9710424;9710596-9715541;9715769-9715849;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9955 | 1.0000 | 1.0000 | 0.0045 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| PIK3R5 | SE | annotated | SE@chr17@8889973-8890126@8889222-8890738 | below | 0.9737 | 0.9782 | 1.0131 | 0.0045 | -3.01 | 0.9913 | 1.0000 | 1.0000 | 0.0087 | 140 |
| PIK3R5 | THREE | annotated | THREE@chr17@8890126-8890738@8889222-8890738 | below | 0.9744 | 0.9788 | 1.0127 | 0.0045 | -3.03 | 0.9915 | 1.0000 | 1.0000 | 0.0085 | 141 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9710105;9710280-9710424;9710596-9715541;9715769-9715849;9716241-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9956 | 1.0000 | 1.0000 | 0.0044 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| BTK | MSE | annotated | MSE@chrX@101354630-101354694;101356052-101356268;101356784-101356955@101353988-101357509 | below | 0.9957 | 1.0000 | 1.0000 | 0.0043 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| MAP2K1 | THREE | annotated | THREE@chr15@66489276-66489718@66489276-66490502 | below | 0.9865 | 0.9908 | 1.0055 | 0.0043 | -3.66 | 0.9963 | 1.0000 | 1.0000 | 0.0037 | 144 |
| STAT5B | THREE | annotated | THREE@chr17@42219463-42219712@42219460-42219712 | below | 0.9957 | 1.0000 | 1.0000 | 0.0043 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | annotated | AFE@chr1@9629915-9630138;9630224-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9958 | 1.0000 | 1.0000 | 0.0042 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9659795;9659893-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9958 | 1.0000 | 1.0000 | 0.0042 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9687673-9688131;9688313-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9958 | 1.0000 | 1.0000 | 0.0042 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | annotated | AFE@chr1@9651802-9664596;9664758-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9958 | 1.0000 | 1.0000 | 0.0042 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9629995-9630138;9630224-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9958 | 1.0000 | 1.0000 | 0.0042 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9688131;9688313-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9958 | 1.0000 | 1.0000 | 0.0042 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| MDM2 | AFE | unannotated | AFE@chr12@68611052-68648699;68648781-68650400;68650468-68651995;68652051-68654112;68654252-68656306;68656449-68657101;68657217-68659280;68671774-68688962@68687591-68688962 | below | 0.9958 | 1.0000 | 1.0000 | 0.0042 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9717046;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9959 | 1.0000 | 1.0000 | 0.0041 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| STAT3 | MSE | annotated | MSE@chr17@42324711-42324846;42324963-42325061@42323625-42326116 | below | 0.9894 | 0.9936 | 1.0039 | 0.0041 | -4.10 | 0.9974 | 1.0000 | 1.0000 | 0.0026 | 144 |
| JAK1 | SE | annotated | SE@chr1@64841451-64841601@64841339-64844064 | below | 0.9959 | 1.0000 | 1.0000 | 0.0041 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9664596;9664758-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9959 | 1.0000 | 1.0000 | 0.0041 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | annotated | AFE@chr1@9629915-9630138;9630224-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9959 | 1.0000 | 1.0000 | 0.0041 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9710105;9710280-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9959 | 1.0000 | 1.0000 | 0.0041 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| MAP2K1 | THREE | unannotated | THREE@chr15@66487292-66489215@66487292-66490502 | below | 0.9960 | 1.0000 | 1.0000 | 0.0040 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BTK | MSE | annotated | MSE@chrX@101354630-101356268;101356784-101356955@101353988-101357509 | below | 0.9960 | 1.0000 | 1.0000 | 0.0040 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| MAP2K1 | FIVE | unannotated | FIVE@chr15@66489763-66490502@66487292-66490502 | below | 0.9961 | 1.0000 | 1.0000 | 0.0039 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | annotated | AFE@chr1@9651802-9710424;9710596-9715541;9715769-9715849;9716241-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9961 | 1.0000 | 1.0000 | 0.0039 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PARP1 | AFE | annotated | AFE@chr1@226402379-226407810;226392314-226402214;226390624-226392199;226388755-226390410;226386442-226388656;226385680-226386326;226383183-226385504;226381208-226383036;226380164-226381068;226379641-226379922;226379274-226379573;226377303-226379142;226370517-226377108@226371106-226372856;226370517-226371016 | below | 0.9944 | 0.9982 | 1.0011 | 0.0038 | -7.81 | 0.9993 | 1.0000 | 1.0000 | 0.0007 | 144 |
| MAP2K1 | MSE | unannotated | MSE@chr15@66489215-66489276;66489718-66489763@66487292-66490502 | below | 0.9962 | 1.0000 | 1.0000 | 0.0038 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9629667-9630138;9651802-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9963 | 1.0000 | 1.0000 | 0.0037 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PARP1 | AFE | unannotated | AFE@chr1@226402379-226407810;226392314-226402214;226390624-226392199;226388755-226390410;226386442-226388656;226385680-226386326;226383183-226385504;226381539-226383036;226381208-226381377;226380164-226381068;226379641-226379922;226379274-226379573;226377303-226379142;226374354-226377108;226370517-226374226@226371106-226372856;226370517-226371016 | below | 0.9944 | 0.9982 | 1.0011 | 0.0037 | -7.53 | 0.9993 | 1.0000 | 1.0000 | 0.0007 | 144 |
| PIK3CD | AFE | annotated | AFE@chr1@9689721-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9963 | 1.0000 | 1.0000 | 0.0037 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| MDM2 | MSE | annotated | MSE@chr12@68828771-68828931;68835829-68835984;68836672-68836749@68824651-68839274 | below | 0.9963 | 1.0000 | 1.0000 | 0.0037 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9712098-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9964 | 1.0000 | 1.0000 | 0.0036 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PARP1 | AFE | annotated | AFE@chr1@226402379-226407810;226392980-226402214;226392314-226392917;226390624-226392199;226388755-226390410;226386442-226388656;226385680-226386326;226383183-226385504;226381208-226383036;226380164-226381068;226379641-226379922;226379274-226379573;226377303-226379142;226374354-226377108;226370517-226374226@226371106-226372856;226370517-226371016 | below | 0.9945 | 0.9981 | 1.0011 | 0.0036 | -7.24 | 0.9992 | 1.0000 | 1.0000 | 0.0008 | 144 |
| PARP1 | AFE | unannotated | AFE@chr1@226402379-226407810;226392314-226392917;226390624-226392199;226388755-226390410;226386442-226388656;226385680-226386326;226383183-226385504;226380051-226383174;226379641-226379922;226379274-226379573;226377303-226379142;226374354-226377108;226370517-226374226@226371106-226372856;226370517-226371016 | below | 0.9946 | 0.9981 | 1.0011 | 0.0035 | -7.17 | 0.9992 | 1.0000 | 1.0000 | 0.0008 | 144 |
| PIK3CD | AFE | annotated | AFE@chr1@9651802-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9965 | 1.0000 | 1.0000 | 0.0035 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BTK | FIVE | annotated | FIVE@chrX@101349956-101353194@101349956-101353227 | below | 0.9930 | 0.9966 | 1.0021 | 0.0035 | -5.07 | 0.9986 | 1.0000 | 1.0000 | 0.0014 | 144 |
| PARP1 | AFE | annotated | AFE@chr1@226402379-226407810;226392498-226402214;226390624-226392199;226388755-226390410;226386442-226388656;226385680-226386219;226383183-226385504;226381208-226383036;226380164-226381068;226379641-226379922;226379274-226379573;226377303-226379142;226374354-226377108;226370517-226374226@226371106-226372856;226370517-226371016 | below | 0.9946 | 0.9981 | 1.0012 | 0.0035 | -7.05 | 0.9992 | 1.0000 | 1.0000 | 0.0008 | 144 |
| PARP1 | AFE | annotated | AFE@chr1@226402379-226407810;226392314-226402214;226390624-226392199;226388755-226390410;226386442-226388656;226385680-226386326;226381208-226385609;226380164-226381068;226379641-226379922;226379274-226379573;226377303-226379142;226374354-226377108;226370517-226374226@226371106-226372856;226370517-226371016 | below | 0.9948 | 0.9983 | 1.0010 | 0.0035 | -7.66 | 0.9993 | 1.0000 | 1.0000 | 0.0007 | 144 |
| PARP1 | AFE | unannotated | AFE@chr1@226402379-226407810;226392314-226402214;226390624-226392199;226388755-226390410;226386442-226388656;226385680-226386326;226381208-226385504;226380164-226381068;226379641-226379922;226379274-226379573;226377303-226379142;226374354-226377108;226370517-226374226@226371106-226372856;226370517-226371016 | below | 0.9948 | 0.9983 | 1.0010 | 0.0035 | -7.66 | 0.9993 | 1.0000 | 1.0000 | 0.0007 | 144 |
| PARP1 | AFE | unannotated | AFE@chr1@226402379-226407810;226392314-226402214;226390624-226392199;226388755-226390410;226386442-226388656;226385680-226386326;226383183-226385504;226381208-226381373;226380164-226381068;226379641-226379922;226379274-226379573;226377303-226379142;226374354-226377108;226370517-226374226@226371106-226372856;226370517-226371016 | below | 0.9948 | 0.9983 | 1.0010 | 0.0035 | -7.53 | 0.9993 | 1.0000 | 1.0000 | 0.0007 | 144 |
| PARP1 | AFE | annotated | AFE@chr1@226402379-226407810;226392314-226402214;226390624-226392199;226388755-226390410;226386442-226388656;226385680-226386326;226383183-226385504;226380164-226383103;226379641-226379922;226379274-226379573;226377303-226379142;226374354-226377108;226370517-226374226@226371106-226372856;226370517-226371016 | below | 0.9949 | 0.9983 | 1.0010 | 0.0034 | -7.38 | 0.9993 | 1.0000 | 1.0000 | 0.0007 | 144 |
| PIK3CD | AFE | annotated | AFE@chr1@9651802-9710424;9710596-9715541;9715769-9715849;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9966 | 1.0000 | 1.0000 | 0.0034 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PARP1 | AFE | annotated | AFE@chr1@226402379-226407810;226392314-226402214;226390624-226392199;226388755-226390410;226386442-226388656;226385680-226386326;226383183-226385504;226381208-226383036;226380164-226381068;226379641-226379922;226379274-226379573;226377303-226379142;226374354-226377108;226370517-226374226@226371106-226372856;226370517-226371016 | below | 0.9951 | 0.9984 | 1.0010 | 0.0032 | -7.47 | 0.9993 | 1.0000 | 1.0000 | 0.0007 | 144 |
| PARP1 | AFE | annotated | AFE@chr1@226402379-226407810;226392314-226402214;226390624-226392199;226388755-226390410;226386442-226388656;226383183-226385504;226381208-226383036;226380164-226381068;226379641-226379922;226379274-226379573;226377303-226379142;226374354-226377108;226370517-226374226@226371106-226372856;226370517-226371016 | below | 0.9952 | 0.9984 | 1.0010 | 0.0032 | -7.37 | 0.9994 | 1.0000 | 1.0000 | 0.0006 | 144 |
| PARP1 | AFE | annotated | AFE@chr1@226381208-226381746;226380164-226381068;226379641-226379922;226379274-226379573;226377303-226379142;226374354-226377108;226370517-226374226@226371106-226372856;226370517-226371016 | below | 0.9951 | 0.9982 | 1.0011 | 0.0031 | -6.75 | 0.9993 | 1.0000 | 1.0000 | 0.0007 | 144 |
| PIK3C2A | SE | unannotated | SE@chr11@17101278-17101434@17099969-17102662 | below | 0.7263 | 0.7291 | 1.0725 | 0.0028 | -2.10 | 0.8579 | 0.9062 | 0.9437 | 0.0858 | 140 |
| JAK1 | THREE | annotated | THREE@chr1@64869474-64873370@64869468-64873370 | below | 0.9738 | 0.9765 | 1.0141 | 0.0027 | -2.79 | 0.9906 | 1.0000 | 1.0000 | 0.0094 | 143 |
| HSP90AA1 | SE | annotated | SE@chr14@102085965-102086124@102085431-102086217 | below | 0.9975 | 1.0000 | 1.0000 | 0.0025 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| HSP90AA1 | SE | unannotated | SE@chr14@102086108-102086124@102085431-102086217 | below | 0.9975 | 1.0000 | 1.0000 | 0.0025 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| CCND3 | SE | unannotated | SE@chr6@41941452-42028769@41940585-42030009 | below | 0.9976 | 1.0000 | 1.0000 | 0.0024 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CA | SE | unannotated | SE@chr3@179367439-179367592@179365225-179368036 | below | 0.9714 | 0.9737 | 1.0158 | 0.0023 | -2.31 | 0.9895 | 0.9957 | 1.0000 | 0.0105 | 144 |
| AKT1 | THREE | unannotated | THREE@chr14@104773379-104773455@104773355-104773455 | below | 0.9533 | 0.9555 | 1.0267 | 0.0022 | -2.62 | 0.9822 | 1.0000 | 1.0000 | 0.0178 | 144 |
| CCND3 | MSE | unannotated | MSE@chr6@41940370-41940585;41941452-42028769@41937394-42030009 | below | 0.9979 | 1.0000 | 1.0000 | 0.0021 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| CCND3 | SE | annotated | SE@chr6@41940370-41940585@41937394-42030009 | below | 0.9980 | 1.0000 | 1.0000 | 0.0020 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| STAT1 | ALE | unannotated | ALE@chr2@190969749-190998217@190971240-190972988;190975887-190976840;190977025-190978856;190979001-190980620;190980669-190982383;190982518-190983642;190983740-190984310;190984393-190985619;190985660-190986854;190986947-190987039;190987068-190989615;190989674-190991228;190991320-190995061;190995219-190997856;190998007-190998217 | below | 0.0000 | 0.0020 | 0.0562 | 0.0020 | -2.14 | 0.0223 | 0.0290 | 0.0359 | 0.0136 | 144 |
| STAT3 | AFE | annotated | AFE@chr17@42348517-42388279;42346713-42348389;42345657-42346569;42339409-42345559;42338812-42339314;42337857-42338731;42337586-42337763;42334049-42337435;42333765-42333891;42331531-42333673;42329791-42331472;42329647-42329747;42329457-42329554;42326199-42329410;42325061-42326116;42324846-42324963;42323625-42324711;42323354-42323573;42323143-42323260;42322494-42323004;42317224-42322282@42317224-42319856 | below | 0.9876 | 0.9894 | 1.0063 | 0.0018 | -2.92 | 0.9958 | 1.0000 | 1.0000 | 0.0042 | 144 |
| STAT3 | AFE | annotated | AFE@chr17@42348539-42388279;42346713-42348389;42345657-42346569;42339409-42345559;42338812-42339314;42337857-42338731;42337586-42337763;42334049-42337435;42333765-42333891;42331531-42333673;42329791-42331472;42329647-42329747;42329457-42329554;42326199-42329410;42325061-42326116;42324846-42324963;42323625-42324711;42323354-42323573;42323143-42323260;42322494-42323004;42317224-42322282@42317224-42319856 | below | 0.9877 | 0.9895 | 1.0063 | 0.0018 | -2.92 | 0.9958 | 1.0000 | 1.0000 | 0.0042 | 144 |
| STAT3 | AFE | annotated | AFE@chr17@42348539-42388279;42346713-42348389;42345657-42346569;42339409-42345559;42338812-42339314;42337857-42338731;42337586-42337763;42334049-42337435;42333765-42333891;42331531-42333673;42329791-42331472;42329647-42329747;42329457-42329554;42326199-42329410;42325061-42326116;42324846-42324963;42323625-42324711;42323354-42323573;42323143-42323260;42322494-42323004;42317224-42322285@42317224-42319856 | below | 0.9873 | 0.9891 | 1.0066 | 0.0017 | -2.90 | 0.9956 | 1.0000 | 1.0000 | 0.0044 | 144 |
| STAT3 | AFE | annotated | AFE@chr17@42348539-42388279;42346713-42348389;42345657-42346569;42339409-42345559;42338812-42339314;42337857-42338731;42337586-42337763;42334049-42337435;42333765-42333891;42331531-42333673;42329776-42331472;42329647-42329747;42329457-42329554;42326199-42329410;42325061-42326116;42324846-42324963;42323625-42324711;42323354-42323573;42323143-42323287;42322494-42323004;42317224-42322282@42317224-42319856 | below | 0.9877 | 0.9894 | 1.0064 | 0.0016 | -2.88 | 0.9957 | 1.0000 | 1.0000 | 0.0043 | 144 |
| STAT3 | AFE | annotated | AFE@chr17@42348517-42388279;42346713-42348389;42345657-42346569;42339409-42345559;42338812-42339314;42337857-42338731;42337586-42337763;42334049-42337435;42333765-42333891;42331531-42333673;42329776-42331472;42329647-42329747;42329457-42329554;42325061-42329410;42324846-42324963;42323625-42324711;42323354-42323573;42323143-42323260;42322494-42323004;42317224-42322282@42317224-42319856 | below | 0.9875 | 0.9891 | 1.0066 | 0.0016 | -2.87 | 0.9956 | 1.0000 | 1.0000 | 0.0044 | 144 |
| STAT3 | AFE | annotated | AFE@chr17@42348539-42388279;42346713-42348389;42345657-42346569;42339409-42345559;42338812-42339314;42337857-42338731;42337586-42337763;42334049-42337435;42333765-42333891;42331531-42333673;42329776-42331472;42329647-42329747;42329457-42329554;42325061-42329410;42324846-42324963;42323625-42324711;42323354-42323573;42323143-42323260;42322494-42323004;42317224-42322282@42317224-42319856 | below | 0.9875 | 0.9891 | 1.0065 | 0.0016 | -2.87 | 0.9957 | 1.0000 | 1.0000 | 0.0043 | 144 |
| STAT3 | AFE | annotated | AFE@chr17@42374206-42388279;42348539-42374059;42346713-42348389;42345657-42346569;42339409-42345559;42338812-42339314;42337857-42338731;42337586-42337763;42334049-42337435;42333765-42333891;42331531-42333673;42329776-42331472;42329647-42329747;42329457-42329554;42326199-42329410;42325061-42326116;42324846-42324963;42323625-42324711;42323354-42323573;42323143-42323260;42322494-42323004;42317224-42322282@42317224-42319856 | below | 0.9877 | 0.9892 | 1.0065 | 0.0016 | -2.86 | 0.9957 | 1.0000 | 1.0000 | 0.0043 | 144 |
| STAT3 | AFE | annotated | AFE@chr17@42374206-42388279;42348517-42374059;42346713-42348389;42345657-42346569;42339409-42345559;42338812-42339314;42337857-42338731;42337586-42337763;42334049-42337435;42333765-42333891;42331531-42333673;42329776-42331472;42329647-42329747;42329457-42329554;42326199-42329410;42325061-42326116;42324846-42324963;42323625-42324711;42323354-42323573;42323143-42323260;42322494-42323004;42317224-42322282@42317224-42319856 | below | 0.9877 | 0.9892 | 1.0065 | 0.0016 | -2.86 | 0.9957 | 1.0000 | 1.0000 | 0.0043 | 144 |
| STAT3 | AFE | unannotated | AFE@chr17@42405388-42407603;42370793-42402463;42346713-42348389;42345657-42346569;42339409-42345559;42338812-42339314;42337857-42338731;42337586-42337763;42334049-42337435;42333765-42333891;42331531-42333673;42329776-42331472;42329647-42329747;42329457-42329554;42326199-42329410;42325061-42326116;42324846-42324963;42323625-42324711;42323354-42323573;42323143-42323260;42322494-42323004;42317224-42322282@42317224-42319856 | below | 0.9877 | 0.9892 | 1.0065 | 0.0016 | -2.86 | 0.9957 | 1.0000 | 1.0000 | 0.0043 | 144 |
| STAT3 | AFE | annotated | AFE@chr17@42348539-42388279;42346713-42348389;42345657-42346569;42339409-42345559;42338812-42339314;42337857-42338731;42337586-42337763;42334049-42337435;42333765-42333891;42331531-42333673;42329776-42331472;42329647-42329747;42329457-42329554;42326199-42329410;42325061-42326116;42324846-42324963;42323625-42324711;42323354-42323453;42323143-42323260;42322494-42323004;42317224-42322282@42317224-42319856 | below | 0.9878 | 0.9893 | 1.0064 | 0.0015 | -2.86 | 0.9957 | 1.0000 | 1.0000 | 0.0043 | 144 |
| STAT3 | AFE | annotated | AFE@chr17@42348539-42388279;42346713-42348389;42345657-42346569;42339409-42345559;42338812-42339314;42337857-42338731;42337586-42337763;42334049-42337435;42333765-42333891;42331531-42333673;42329776-42331472;42329647-42329747;42326199-42329410;42325061-42326116;42324846-42324963;42323625-42324711;42323354-42323573;42323143-42323260;42322494-42323004;42317224-42322282@42317224-42319856 | below | 0.9881 | 0.9897 | 1.0062 | 0.0015 | -2.87 | 0.9959 | 1.0000 | 1.0000 | 0.0041 | 144 |
| STAT3 | AFE | annotated | AFE@chr17@42348539-42388279;42346713-42348389;42345657-42346569;42339409-42345559;42338812-42339314;42337857-42338731;42337586-42337763;42334049-42337435;42333765-42333891;42331531-42333673;42329776-42331472;42329647-42329747;42329457-42329554;42326199-42329410;42325061-42326116;42324825-42324963;42323625-42324711;42323354-42323573;42323143-42323260;42322494-42323004;42317224-42322282@42317224-42319856 | below | 0.9877 | 0.9892 | 1.0065 | 0.0015 | -2.85 | 0.9957 | 1.0000 | 1.0000 | 0.0043 | 144 |
| STAT3 | AFE | annotated | AFE@chr17@42348539-42388279;42346713-42348389;42345657-42346569;42339409-42345559;42338812-42339314;42337857-42338731;42337586-42337763;42334049-42337435;42333765-42333891;42331531-42333673;42329776-42331472;42329647-42329747;42329457-42329554;42326199-42329410;42325061-42326116;42324846-42324963;42323625-42324711;42323143-42323260;42322494-42323004;42317224-42322282@42317224-42319856 | below | 0.9883 | 0.9898 | 1.0061 | 0.0015 | -2.86 | 0.9959 | 1.0000 | 1.0000 | 0.0041 | 144 |
| PARP1 | SE | annotated | SE@chr1@226374226-226374354@226370517-226377108 | below | 0.9985 | 1.0000 | 1.0000 | 0.0015 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| STAT3 | AFE | annotated | AFE@chr17@42348517-42388279;42346713-42348389;42345657-42346569;42339409-42345559;42338812-42339314;42337857-42338731;42337586-42337763;42334049-42337435;42333765-42333891;42331531-42333673;42329776-42331472;42329647-42329747;42329457-42329554;42326199-42329410;42325061-42326116;42324846-42324963;42323625-42324711;42323354-42323573;42323143-42323260;42322494-42323004;42317224-42322282@42317224-42319856 | below | 0.9883 | 0.9898 | 1.0061 | 0.0015 | -2.86 | 0.9959 | 1.0000 | 1.0000 | 0.0041 | 144 |
| STAT3 | AFE | annotated | AFE@chr17@42348539-42388279;42346713-42348389;42345657-42346569;42339409-42345559;42338812-42339314;42337857-42338731;42337586-42337763;42334049-42337435;42333765-42333891;42331531-42333673;42329776-42331472;42329647-42329747;42329457-42329554;42326199-42329410;42325061-42326116;42324846-42324963;42323625-42324711;42323354-42323573;42323143-42323260;42322494-42323004;42317224-42322282@42317224-42319856 | below | 0.9884 | 0.9898 | 1.0061 | 0.0015 | -2.86 | 0.9959 | 1.0000 | 1.0000 | 0.0041 | 144 |
| STAT3 | AFE | annotated | AFE@chr17@42348520-42388279;42346713-42348389;42345657-42346569;42339409-42345559;42338812-42339314;42337857-42338731;42337586-42337763;42334049-42337435;42333765-42333891;42331531-42333673;42329776-42331472;42329647-42329747;42329457-42329554;42326199-42329410;42325061-42326116;42324846-42324963;42323625-42324711;42323354-42323453;42323143-42323260;42322494-42323004;42317224-42322285@42317224-42319856 | below | 0.9874 | 0.9888 | 1.0067 | 0.0014 | -2.82 | 0.9955 | 1.0000 | 1.0000 | 0.0045 | 144 |
| STAT3 | AFE | annotated | AFE@chr17@42346713-42388279;42345657-42346569;42339409-42345559;42338812-42339314;42337857-42338731;42337586-42337763;42334049-42337435;42333765-42333891;42331531-42333673;42329776-42331472;42329647-42329747;42329457-42329554;42326199-42329410;42325061-42326116;42324846-42324963;42323625-42324711;42323143-42323260;42322494-42323004;42317224-42322282@42317224-42319856 | below | 0.9883 | 0.9897 | 1.0062 | 0.0014 | -2.85 | 0.9959 | 1.0000 | 1.0000 | 0.0041 | 144 |
| STAT3 | AFE | annotated | AFE@chr17@42348539-42388279;42346713-42348389;42345657-42346569;42339409-42345559;42338812-42339314;42337857-42338731;42337586-42337763;42334049-42337435;42333765-42333891;42331531-42333673;42329776-42331472;42329647-42329747;42329457-42329554;42326199-42329410;42323625-42326116;42323354-42323573;42323143-42323260;42322494-42323004;42317224-42322282@42317224-42319856 | below | 0.9875 | 0.9890 | 1.0066 | 0.0014 | -2.82 | 0.9956 | 1.0000 | 1.0000 | 0.0044 | 144 |
| STAT3 | AFE | annotated | AFE@chr17@42348517-42388279;42346713-42348389;42345657-42346569;42339409-42345559;42338812-42339314;42337857-42338731;42337586-42337763;42334049-42337435;42333765-42333891;42331531-42333673;42329776-42331472;42329647-42329747;42329457-42329554;42326199-42329410;42325061-42326116;42324846-42324963;42323625-42324711;42323354-42323573;42323143-42323260;42322494-42323004;42317224-42322285@42317224-42319856 | below | 0.9880 | 0.9894 | 1.0064 | 0.0014 | -2.84 | 0.9958 | 1.0000 | 1.0000 | 0.0042 | 144 |
| STAT3 | AFE | annotated | AFE@chr17@42348539-42388279;42346713-42348389;42345657-42346569;42339409-42345559;42338812-42339314;42337857-42338731;42337586-42337763;42334049-42337435;42333765-42333891;42331531-42333673;42329776-42331472;42329647-42329747;42329457-42329554;42326199-42329410;42325061-42326116;42324846-42324963;42323625-42324711;42323354-42323573;42323143-42323260;42322494-42323004;42317224-42322285@42317224-42319856 | below | 0.9881 | 0.9895 | 1.0063 | 0.0014 | -2.84 | 0.9958 | 1.0000 | 1.0000 | 0.0042 | 144 |
| STAT3 | AFE | annotated | AFE@chr17@42348520-42388279;42346713-42348389;42345657-42346569;42339409-42345559;42338812-42339314;42337857-42338731;42337586-42337763;42334049-42337435;42333765-42333891;42331531-42333673;42329776-42331472;42329647-42329747;42329457-42329554;42326199-42329410;42325061-42326116;42324846-42324963;42323625-42324711;42323354-42323573;42323143-42323260;42322494-42323004;42317224-42322282@42317224-42319856 | below | 0.9883 | 0.9897 | 1.0062 | 0.0014 | -2.84 | 0.9959 | 1.0000 | 1.0000 | 0.0041 | 144 |
| STAT3 | AFE | annotated | AFE@chr17@42346713-42388279;42345657-42346569;42339409-42345559;42338812-42339314;42337857-42338731;42337586-42337763;42334049-42337435;42333765-42333891;42331531-42333673;42329776-42331472;42329647-42329747;42329457-42329554;42326199-42329410;42325061-42326116;42324846-42324963;42323625-42324711;42323354-42323573;42323143-42323260;42322494-42323004;42317224-42322282@42317224-42319856 | below | 0.9883 | 0.9897 | 1.0062 | 0.0014 | -2.84 | 0.9959 | 1.0000 | 1.0000 | 0.0041 | 144 |
| STAT3 | AFE | annotated | AFE@chr17@42348520-42388279;42346713-42348389;42345657-42346569;42339409-42345559;42338812-42339314;42337857-42338731;42337586-42337763;42334049-42337435;42333765-42333891;42331531-42333673;42329776-42331472;42329647-42329747;42329457-42329554;42326199-42329410;42325061-42326116;42324846-42324963;42323625-42324711;42323354-42323573;42323143-42323260;42322494-42323004;42317224-42322285@42317224-42319856 | below | 0.9880 | 0.9894 | 1.0064 | 0.0014 | -2.82 | 0.9957 | 1.0000 | 1.0000 | 0.0043 | 144 |
| BRAF | ALE | unannotated | ALE@chr7@140798711-140799119;140800481-140801412;140801560-140807960;140808062-140808883;140808995-140834609@140822452-140834609 | below | 0.9537 | 0.9550 | 1.0270 | 0.0013 | -2.57 | 0.9820 | 1.0000 | 1.0000 | 0.0180 | 136 |
| ERBB3 | AFE | unannotated | AFE@chr12@55967934-55968049;55968169-55968778;55968948-55969475;55971247-55971521;55974339-55986869@55974000-55979372;55979474-55986869 | below | 0.9738 | 0.9751 | 1.0102 | 0.0013 | -2.20 | 0.9883 | 0.9932 | 0.9970 | 0.0088 | 144 |
| STAT3 | AFE | annotated | AFE@chr17@42348517-42388279;42346713-42348389;42345657-42346569;42338812-42345559;42337857-42338731;42337586-42337763;42334049-42337435;42333765-42333891;42331531-42333673;42329776-42331472;42329647-42329747;42329457-42329554;42326199-42329410;42325061-42326116;42324846-42324963;42323625-42324711;42323354-42323573;42323143-42323260;42322494-42323004;42317224-42322285@42317224-42319856 | below | 0.9876 | 0.9888 | 1.0067 | 0.0013 | -2.78 | 0.9955 | 1.0000 | 1.0000 | 0.0045 | 144 |
| ERBB3 | AFE | unannotated | AFE@chr12@55967934-55968049;55968169-55968778;55968948-55969475;55969576-55971044;55971247-55986869@55974000-55979372;55979474-55986869 | below | 0.9715 | 0.9728 | 1.0112 | 0.0012 | -2.20 | 0.9872 | 0.9927 | 0.9968 | 0.0096 | 144 |
| CCND3 | FIVE | annotated | FIVE@chr6@41940585-41941452@41940585-42030009 | below | 0.9988 | 1.0000 | 1.0000 | 0.0012 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| MDM2 | SE | annotated | SE@chr12@68836672-68836749@68835984-68839274 | below | 0.9988 | 1.0000 | 1.0000 | 0.0012 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| HSP90AA1 | SE | annotated | SE@chr14@102085758-102086124@102085431-102086217 | below | 0.9989 | 1.0000 | 1.0000 | 0.0011 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| STAT1 | AFE | annotated | AFE@chr2@191013678-191014018;191010004-191013525;190977025-191009876@190979866-190980155;190979001-190979772;190977025-190978856 | below | 0.3493 | 0.3501 | 0.5032 | 0.0008 | -2.01 | 0.4075 | 0.4263 | 0.4458 | 0.0383 | 144 |
| STAT1 | SE | annotated | SE@chr2@190975310-190975388@190974932-190975812 | below | 0.0000 | 0.0008 | 0.0371 | 0.0008 | -2.03 | 0.0144 | 0.0184 | 0.0235 | 0.0091 | 144 |
| STAT1 | THREE | annotated | THREE@chr2@190975388-190975812@190974932-190975812 | below | 0.0000 | 0.0004 | 0.0225 | 0.0004 | -1.99 | 0.0087 | 0.0110 | 0.0143 | 0.0055 | 144 |

### Genes with the most outlier events

``` r
gene_summary <- outliers |>
  group_by(gene = gene_name) |>
  summarise(
    n_outlier_events = n(),
    n_above = sum(outlier_direction == "above"),
    n_below = sum(outlier_direction == "below"),
    max_excess = round(max(excess_psi_points), 4),
    top_event = pos_id[which.max(excess_psi_points)],
    .groups = "drop"
  ) |>
  left_join(
    results |> count(gene = gene_name, name = "n_events_tested"),
    by = "gene"
  ) |>
  relocate(n_events_tested, .after = gene) |>
  arrange(desc(n_outlier_events), desc(max_excess))

write_tsv(gene_summary, out_file("gene_summary.tsv"))

gene_summary
```

| gene | n_events_tested | n_outlier_events | n_above | n_below | max_excess | top_event |
|:---|---:|---:|---:|---:|---:|:---|
| PIK3CD | 276 | 71 | 6 | 65 | 0.1171 | AFE@chr1@9689721-9691467;9691571-9710105;9710280-9710424@9689725-9689894;9693571-9710424 |
| AKT2 | 228 | 35 | 9 | 26 | 0.1053 | AFE@chr19@40347365-40348324;40341890-40343475;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40295341-40322028;40284808-40292593;40265351-40279107@40265351-40266206 |
| RPTOR | 131 | 34 | 7 | 27 | 0.2076 | THREE@chr17@80893865-80900634@80893865-80908811 |
| STAT3 | 73 | 29 | 1 | 28 | 0.0276 | FIVE@chr17@42317224-42322282@42317224-42322285 |
| STAT1 | 88 | 23 | 8 | 15 | 0.1007 | SE@chr2@191012908-191013678@191010004-191014018 |
| AKT3 | 58 | 22 | 0 | 22 | 0.3704 | ALE@chr1@243488450-243499737;243499786-243512324;243512426-243545510;243545597-243552729;243552943-243563720;243563848-243572926;243573048-243613671;243613739-243615096;243615161-243637611;243637742-243645893;243646037-243664772;243664883-243695591@243687725-243695591 |
| PIK3R1 | 167 | 20 | 17 | 3 | 0.4790 | AFE@chr5@68288751-68292259@68290834-68292259 |
| CCND3 | 64 | 20 | 9 | 11 | 0.2858 | MSE@chr6@41941452-42028769;42030009-42030190@41940585-42048501 |
| MDM2 | 202 | 20 | 6 | 14 | 0.1227 | SE@chr12@68808985-68809086@68808491-68809208 |
| BTK | 47 | 19 | 0 | 19 | 0.2050 | SE@chrX@101354570-101354694@101353988-101356052 |
| PIK3CG | 25 | 19 | 14 | 5 | 0.1765 | FIVE@chr7@106905012-106905109@106886292-106905109 |
| RAF1 | 110 | 17 | 3 | 14 | 0.0896 | THREE@chr3@12585799-12587591@12585406-12587591 |
| PARP1 | 61 | 17 | 3 | 14 | 0.0403 | MXE@chr1@226380164@226381068-226381208@226383103-226383183@226385504 |
| TSC1 | 92 | 16 | 3 | 13 | 0.1500 | THREE@chr9@132939276-132944543@132935095-132944543 |
| PIK3CA | 62 | 16 | 1 | 15 | 0.1073 | SE@chr3@179327561-179327631@179325322-179328283 |
| BRAF | 103 | 13 | 4 | 9 | 0.1180 | MSE@chr7@141010419-141010660;141012045-141012146@141006535-141014911 |
| FGFR1 | 99 | 12 | 5 | 7 | 0.0893 | MSE@chr8@38299444-38299590;38302711-38302942;38304587-38304757;38305248-38305445@38295952-38314647 |
| MAP2K4 | 30 | 10 | 5 | 5 | 0.2059 | FIVE@chr17@12125735-12129139@12125371-12129139 |
| HDAC7 | 50 | 10 | 7 | 3 | 0.1333 | AFE@chr12@47798972-47820483@47798972-47819767 |
| MAP2K1 | 31 | 10 | 0 | 10 | 0.0393 | SE@chr15@66484994-66485191@66481879-66487228 |
| JAK1 | 106 | 10 | 7 | 3 | 0.0255 | SE@chr1@64882892-64883063@64879148-64883277 |
| PIK3R5 | 57 | 9 | 2 | 7 | 0.2520 | SE@chr17@8838296-8838406@8837871-8838564 |
| PIK3C3 | 84 | 9 | 6 | 3 | 0.1515 | SE@chr18@42045374-42048544@42043817-42049531 |
| HSP90AA1 | 13 | 9 | 1 | 8 | 0.0744 | SE@chr14@102083034-102083302@102081821-102083546 |
| ERBB3 | 43 | 9 | 1 | 8 | 0.0267 | AFE@chr12@55967934-55968049;55968169-55968778;55968948-55969475;55969576-55971044;55971247-55971521;55974139-55986869;55987123-55989947;55990098-55990682;55990804-55991360;55991453-55992097;56002720-56003618;56005679-56007202;56007734-56011417;56011494-56018126;56018177-56025054@56019415-56024662;56024905-56025054 |
| STAT2 | 48 | 8 | 4 | 4 | 0.0833 | FIVE@chr12@56257361-56257665@56257361-56257828 |
| KRAS | 61 | 7 | 6 | 1 | 0.2005 | SE@chr12@25213114-25213153@25209911-25225614 |
| HSP90B1 | 33 | 7 | 1 | 6 | 0.0894 | THREE@chr12@103931623-103932279@103931623-103932281 |
| JAK3 | 20 | 7 | 2 | 5 | 0.0226 | MSE@chr19@17821317-17821575;17823636-17826910@17817059-17830108 |
| JAK2 | 105 | 6 | 4 | 2 | 0.0602 | FIVE@chr9@5054884-5055669@5054789-5055669 |
| TSC2 | 64 | 6 | 1 | 5 | 0.0098 | SE@chr16@2048587-2048753@2048065-2050400 |
| PARP2 | 7 | 5 | 0 | 5 | 0.3784 | SE@chr14@20356590-20356689@20356434-20357051 |
| PIK3R4 | 11 | 5 | 3 | 2 | 0.2406 | FIVE@chr3@130708492-130716396@130708492-130716558 |
| MS4A1 | 6 | 5 | 3 | 2 | 0.1306 | SE@chr11@60461072-60461160@60455945-60462185 |
| VEGFA | 26 | 5 | 1 | 4 | 0.0886 | THREE@chr6@43778918-43781956@43778918-43784541 |
| IL6R | 28 | 5 | 2 | 3 | 0.0541 | FIVE@chr1@154430606-154434519@154430595-154434519 |
| MTOR | 23 | 3 | 0 | 3 | 0.2787 | SE@chr1@11117004-11117086@11115468-11121246 |
| ROS1 | 5 | 3 | 2 | 1 | 0.0374 | FIVE@chr6@117567034-117569572@117567034-117570860 |
| NTRK1 | 35 | 2 | 1 | 1 | 0.6680 | THREE@chr1@156787174-156791067@156787174-156791665 |
| CCND2 | 16 | 2 | 2 | 0 | 0.1051 | FIVE@chr12@4290449-4299860@4288990-4299860 |
| ARAF | 4 | 2 | 2 | 0 | 0.0490 | FIVE@chrX@47566543-47566639@47565350-47566639 |
| STAT5A | 48 | 2 | 2 | 0 | 0.0404 | THREE@chr17@42301454-42304052@42301454-42304342 |
| PIK3C2B | 4 | 2 | 0 | 2 | 0.0297 | AFE@chr1@204489931-204490068;204469886-204489816;204465319-204468870@204465319-204466771 |
| PIK3R2 | 5 | 1 | 1 | 0 | 0.1187 | THREE@chr19@18163388-18166023@18163388-18166160 |
| MAP2K2 | 84 | 1 | 0 | 1 | 0.0589 | THREE@chr19@4099414-4101019@4099378-4101019 |
| WEE1 | 5 | 1 | 0 | 1 | 0.0357 | THREE@chr11@9576659-9577142@9576659-9577146 |
| FGFR4 | 60 | 1 | 1 | 0 | 0.0095 | SE@chr5@177059241-177059387@177050936-177062058 |
| STAT5B | 25 | 1 | 0 | 1 | 0.0043 | THREE@chr17@42219463-42219712@42219460-42219712 |
| PIK3C2A | 26 | 1 | 0 | 1 | 0.0028 | SE@chr11@17101278-17101434@17099969-17102662 |
| AKT1 | 164 | 1 | 0 | 1 | 0.0022 | THREE@chr14@104773379-104773455@104773355-104773455 |

## Figures

### Where the sample sits in the cohort

``` r
results |>
  ggplot(aes(x = median_psi, y = PSI_sample, color = outlier_direction)) +
  geom_abline(slope = 1, intercept = 0, color = "grey50") +
  geom_point(alpha = 0.6, size = 1.4) +
  scale_color_manual(values = c(above = "#b2182b", below = "#2166ac",
                                within = "grey70")) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(
    title = str_glue("{sample_id} vs. background cohort median"),
    subtitle = str_glue("{nrow(results)} events tested against ",
                        "{length(background_runs)} background samples"),
    x = "Cohort median PSI", y = str_glue("PSI in {sample_id}"),
    color = "Tukey call"
  )
```

<div id="fig-overview">

<img
src="single_sample_outlier_SRR1791062_GTEX_files/figure-commonmark/fig-overview-1.png"
id="fig-overview" />


Figure 1

</div>

### Top outlier events in context

``` r
top_events <- outliers |>
  slice_head(n = top_n_plot) |>
  mutate(event_label = str_glue("{gene_name}\n{str_trunc(pos_id, 42)}") |> as.character())

if (nrow(top_events) > 0) {
  top_background <- background_long |>
    inner_join(top_events |> select(pos_id, event_label, excess_psi_points),
               by = "pos_id") |>
    filter(!is.na(PSI)) |>
    mutate(event_label = fct_reorder(event_label, excess_psi_points))

  top_points <- top_events |>
    mutate(event_label = factor(event_label, levels = levels(top_background$event_label)))

  p <- ggplot(top_background, aes(x = PSI, y = event_label)) +
    geom_boxplot(outlier.shape = NA, color = "grey35", fill = NA, width = 0.6) +
    geom_point(alpha = 0.25, size = 0.8, color = "grey45",
               position = position_jitter(height = 0.15, seed = 1)) +
    geom_segment(data = top_points,
                 aes(x = tukey_low, xend = tukey_high,
                     y = event_label, yend = event_label),
                 color = "grey70", linewidth = 0.4, linetype = "dashed",
                 inherit.aes = FALSE) +
    geom_point(data = top_points,
               aes(x = PSI_sample, y = event_label, color = outlier_direction),
               size = 3, shape = 18, inherit.aes = FALSE) +
    scale_color_manual(values = c(above = "#b2182b", below = "#2166ac")) +
    scale_x_continuous(limits = c(0, 1)) +
    labs(
      title = str_glue("Top {nrow(top_events)} outlier events in {sample_id}"),
      subtitle = "Grey = background cohort (box = quartiles, dashed = Tukey fences); diamond = sample",
      x = "PSI", y = NULL, color = "Tukey call"
    ) +
    theme(axis.text.y = element_text(size = 7))

  print(p)
} else {
  cat("No outlier events to plot.\n")
}
```

<div id="fig-top-events">

<img
src="single_sample_outlier_SRR1791062_GTEX_files/figure-commonmark/fig-top-events-1.png"
id="fig-top-events" />


Figure 2

</div>

## Files written

``` r
tibble(file = c(
  out_file("outlier_events.tsv"),
  out_file("gene_summary.tsv"),
  out_file("all_events.tsv")
), contents = c(
  "events outside the Tukey fences, with fences and distances",
  "one row per gene, counting outlier events",
  "every tested event with its background statistics and sample PSI"
)) |>
  knitr::kable()
```

| file | contents |
|:---|:---|
| results/outlier_SRR1791062_outlier_events.tsv | events outside the Tukey fences, with fences and distances |
| results/outlier_SRR1791062_gene_summary.tsv | one row per gene, counting outlier events |
| results/outlier_SRR1791062_all_events.tsv | every tested event with its background statistics and sample PSI |

## Session info

``` r
sessionInfo()
```

    R version 4.4.2 (2024-10-31)
    Platform: aarch64-apple-darwin20
    Running under: macOS Sonoma 14.5

    Matrix products: default
    BLAS:   /Library/Frameworks/R.framework/Versions/4.4-arm64/Resources/lib/libRblas.0.dylib 
    LAPACK: /Library/Frameworks/R.framework/Versions/4.4-arm64/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.0

    locale:
    [1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8

    time zone: America/Los_Angeles
    tzcode source: internal

    attached base packages:
    [1] stats     graphics  grDevices utils     datasets  methods   base     

    other attached packages:
     [1] lubridate_1.9.5 forcats_1.0.1   stringr_1.6.0   dplyr_1.2.0    
     [5] purrr_1.2.1     readr_2.2.0     tidyr_1.3.2     tibble_3.3.1   
     [9] ggplot2_4.0.2   tidyverse_2.0.0

    loaded via a namespace (and not attached):
     [1] bit_4.6.0          gtable_0.3.6       jsonlite_2.0.0     crayon_1.5.3      
     [5] compiler_4.4.2     tidyselect_1.2.1   parallel_4.4.2     scales_1.4.0      
     [9] yaml_2.3.12        fastmap_1.2.0      R6_2.6.1           labeling_0.4.3    
    [13] generics_0.1.4     knitr_1.51         pillar_1.11.1      RColorBrewer_1.1-3
    [17] tzdb_0.5.0         rlang_1.1.7        stringi_1.8.7      xfun_0.57         
    [21] S7_0.2.1           bit64_4.6.0-1      otel_0.2.0         timechange_0.4.0  
    [25] cli_3.6.5          withr_3.0.2        magrittr_2.0.4     digest_0.6.39     
    [29] grid_4.4.2         vroom_1.7.0        rstudioapi_0.18.0  hms_1.1.4         
    [33] lifecycle_1.0.5    vctrs_0.7.2        evaluate_1.0.5     glue_1.8.0        
    [37] farver_2.1.2       rmarkdown_2.30     tools_4.4.2        pkgconfig_2.0.3   
    [41] htmltools_0.5.9   
