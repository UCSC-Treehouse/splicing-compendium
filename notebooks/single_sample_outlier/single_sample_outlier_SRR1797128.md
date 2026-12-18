# Single-sample splicing outlier analysis

2026-12-17

``` r
library(tidyverse)

knitr::opts_chunk$set(echo = TRUE)
theme_set(theme_bw(base_size = 11))

psi_file <- "~/splicing-compendium/v1_splice_compendium_zenodo/BALL_LCL_gene_panel_psi.tsv"                   # PSI matrix from extract_psi_columns.sh
sample_id <- "SRR1797128"                                   # the single sample to test
cohort_file <- "~/splicing-compendium/v1_splice_compendium_zenodo/GTEx_EBV_Lymphocytes.tsv"            # background cohort: one SRR Run ID per line
tukey_k <- 1.5                                              # Tukey multiplier (1.5 = standard, 3 = far out)
min_cohort_n <- 20                                          # min background samples with a PSI value per event
min_iqr <- 0                                                # drop events whose background IQR is below this
min_excess <- 0                                             # min distance past the fence, in PSI points
direction <- "both"                                         # "above", "below" or "both"
top_n_plot <- 20                                            # events shown in the detail figure
out_prefix <- "outlier"                                     # prefix for the written .tsv files

stopifnot(direction %in% c("above", "below", "both"))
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
| Sample of interest | SRR1797128 |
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

event_stats |>
  filter(n_background >= min_cohort_n) |>
  summarise(
    events = n(),
    `events tested (n >= min_cohort_n)` = sum(n_background >= min_cohort_n),
    `zero IQR` = sum(zero_iqr, na.rm = TRUE),
    `high fence >= 1` = sum(fence_unreachable_high, na.rm = TRUE),
    `low fence <= 0` = sum(fence_unreachable_low, na.rm = TRUE),
  ) |>
  pivot_longer(everything(), names_to = "summary", values_to = "n") |>
  knitr::kable(col.names = c("", "n"))
```

|                                    |    n |
|:-----------------------------------|-----:|
| events                             | 3876 |
| events tested (n \>= min_cohort_n) | 3876 |
| zero IQR                           | 2242 |
| high fence \>= 1                   | 2957 |
| low fence \<= 0                    |  745 |

> [!NOTE]
>
> Events with a background IQR of zero give fences equal to Q1 and Q3,
> so any nonzero difference is called an outlier. Raise `min_iqr` to
> exclude them.

## Outlier calls for SRR1797128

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
| and sample has a PSI value     |   3181 |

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
| above             |    143 |     4.5 |
| below             |    403 |    12.7 |
| within            |   2635 |    82.8 |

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

write_tsv(outlier_table, str_glue("{out_prefix}_{sample_id}_outlier_events.tsv"))
write_tsv(results, str_glue("{out_prefix}_{sample_id}_all_events.tsv"))

outlier_table
```

| gene | event_type | label | pos_id | direction | psi_sample | tukey_low | tukey_high | excess_psi_points | robust_score | cohort_q1 | cohort_median | cohort_q3 | cohort_iqr | n_background |
|:---|:---|:---|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| TSC1 | THREE | unannotated | THREE@chr9@132939276-132944543@132935095-132944543 | above | 0.6957 | 0.0000 | 0.0000 | 0.6957 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 117 |
| TSC1 | SE | unannotated | SE@chr9@132943468-132943706@132935095-132944543 | above | 0.6216 | -0.0455 | 0.0758 | 0.5459 | 20.19 | 0.0000 | 0.0099 | 0.0303 | 0.0303 | 117 |
| PIK3CB | THREE | unannotated | THREE@chr3@138698049-138698907@138694907-138698907 | above | 0.6316 | -0.0518 | 0.0863 | 0.5453 | 18.29 | 0.0000 | 0.0000 | 0.0345 | 0.0345 | 139 |
| KRAS | SE | unannotated | SE@chr12@25213114-25213153@25209911-25225614 | above | 0.5067 | -0.0065 | 0.0108 | 0.4959 | 117.80 | 0.0000 | 0.0000 | 0.0043 | 0.0043 | 144 |
| MAP2K2 | AFE | unannotated | AFE@chr19@4110655-4123784@4110655-4114997 | above | 0.9000 | -0.1496 | 0.4397 | 0.4603 | 5.10 | 0.0714 | 0.1481 | 0.2188 | 0.1473 | 77 |
| KRAS | SE | annotated | SE@chr12@25213114-25213206@25209911-25225614 | above | 0.3084 | -0.0120 | 0.0199 | 0.2885 | 38.69 | 0.0000 | 0.0000 | 0.0080 | 0.0080 | 144 |
| HSP90B1 | THREE | annotated | THREE@chr12@103931623-103932279@103931623-103932281 | above | 1.0000 | 0.0894 | 0.7205 | 0.2795 | 3.90 | 0.3261 | 0.3846 | 0.4839 | 0.1578 | 133 |
| ROS1 | SE | unannotated | SE@chr6@117600096-117600171@117579064-117602004 | above | 0.3548 | -0.0302 | 0.0816 | 0.2732 | 11.78 | 0.0117 | 0.0255 | 0.0397 | 0.0280 | 144 |
| BRAF | THREE | annotated | THREE@chr7@140808316-140808892@140808062-140808892 | above | 0.4474 | -0.0510 | 0.1761 | 0.2713 | 6.78 | 0.0341 | 0.0625 | 0.0909 | 0.0568 | 141 |
| KRAS | SE | annotated | SE@chr12@25213114-25215560@25209911-25225614 | above | 0.3273 | -0.0240 | 0.0708 | 0.2565 | 12.83 | 0.0115 | 0.0230 | 0.0352 | 0.0237 | 144 |
| BRAF | SE | annotated | SE@chr7@140808237-140808316@140808062-140808892 | above | 0.4085 | -0.0372 | 0.1627 | 0.2458 | 6.92 | 0.0377 | 0.0625 | 0.0877 | 0.0500 | 141 |
| PIK3CG | THREE | unannotated | THREE@chr7@106886292-106889422@106886292-106905109 | above | 0.3231 | -0.0467 | 0.0778 | 0.2452 | 10.38 | 0.0000 | 0.0000 | 0.0311 | 0.0311 | 102 |
| KRAS | MSE | unannotated | MSE@chr12@25213114-25213206;25215437-25215560@25209911-25225614 | above | 0.2449 | -0.0155 | 0.0473 | 0.1976 | 14.57 | 0.0081 | 0.0161 | 0.0238 | 0.0157 | 144 |
| KRAS | MSE | unannotated | MSE@chr12@25213114-25213153;25215437-25215560@25209911-25225614 | above | 0.2449 | -0.0164 | 0.0479 | 0.1970 | 14.29 | 0.0077 | 0.0155 | 0.0238 | 0.0161 | 144 |
| BRAF | FIVE | annotated | FIVE@chr7@140808062-140808237@140808062-140808892 | above | 0.3636 | -0.0606 | 0.1818 | 0.1818 | 5.08 | 0.0303 | 0.0556 | 0.0909 | 0.0606 | 141 |
| MAP2K4 | FIVE | unannotated | FIVE@chr17@12125735-12129139@12125371-12129139 | above | 0.2500 | -0.0420 | 0.0699 | 0.1801 | 8.94 | 0.0000 | 0.0000 | 0.0280 | 0.0280 | 144 |
| MDM2 | AFE | unannotated | AFE@chr12@68598635-68624642;68624873-68648699@68611052-68648699 | above | 0.3418 | -0.0102 | 0.1667 | 0.1751 | 5.95 | 0.0562 | 0.0786 | 0.1004 | 0.0442 | 144 |
| PIK3CG | SE | unannotated | SE@chr7@106889422-106905012@106886292-106905109 | above | 0.2166 | -0.0286 | 0.0477 | 0.1689 | 11.35 | 0.0000 | 0.0000 | 0.0191 | 0.0191 | 102 |
| CCND3 | THREE | unannotated | THREE@chr6@41940654-42048501@41940585-42048501 | above | 0.1552 | 0.0000 | 0.0000 | 0.1552 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 54 |
| BRAF | AFE | unannotated | AFE@chr7@141006535-141014911@141010617-141014551;141006535-141010419 | above | 0.1709 | -0.0140 | 0.0233 | 0.1476 | 17.83 | 0.0000 | 0.0048 | 0.0093 | 0.0093 | 144 |
| MAP2K4 | FIVE | unannotated | FIVE@chr17@12129584-12139839@12129287-12139839 | above | 0.2593 | -0.0698 | 0.1163 | 0.1430 | 5.11 | 0.0000 | 0.0217 | 0.0465 | 0.0465 | 144 |
| PIK3R1 | MSE | unannotated | MSE@chr5@68240804-68240854;68242956-68243145@68227009-68273390 | above | 0.1418 | 0.0000 | 0.0000 | 0.1418 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| JAK2 | FIVE | unannotated | FIVE@chr9@5079263-5080229@5078444-5080229 | above | 0.3333 | -0.1184 | 0.1974 | 0.1360 | 3.73 | 0.0000 | 0.0388 | 0.0789 | 0.0789 | 142 |
| JAK1 | SE | annotated | SE@chr1@64882892-64883063@64879148-64883277 | above | 0.1301 | 0.0000 | 0.0000 | 0.1301 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 141 |
| PIK3R1 | MSE | unannotated | MSE@chr5@68240809-68240854;68242956-68243145@68227009-68273390 | above | 0.1237 | 0.0000 | 0.0000 | 0.1237 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| MAP2K4 | SE | unannotated | SE@chr17@12125621-12125735@12125371-12129139 | above | 0.2075 | -0.0361 | 0.0968 | 0.1108 | 5.41 | 0.0137 | 0.0279 | 0.0470 | 0.0332 | 144 |
| PIK3CG | THREE | annotated | THREE@chr7@106882207-106882533@106882207-106883033 | above | 0.1102 | 0.0000 | 0.0000 | 0.1102 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 109 |
| FGFR4 | MSE | unannotated | MSE@chr5@177023160-177023234;177023707-177023774@177022913-177041126 | above | 0.1959 | -0.0332 | 0.0914 | 0.1044 | 5.50 | 0.0135 | 0.0244 | 0.0447 | 0.0312 | 142 |
| FGFR1 | ALE | annotated | ALE@chr8@38263406-38266141@38264949-38266141 | above | 0.6818 | -0.0724 | 0.5844 | 0.0974 | 2.53 | 0.1739 | 0.2667 | 0.3381 | 0.1642 | 103 |
| PIK3R1 | MSE | unannotated | MSE@chr5@68237092-68239937;68240804-68240854;68242956-68243145@68227009-68273390 | above | 0.0957 | 0.0000 | 0.0000 | 0.0957 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| HDAC7 | AFE | annotated | AFE@chr12@47798972-47820554@47798972-47819767 | above | 0.0952 | 0.0000 | 0.0000 | 0.0952 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 34 |
| JAK1 | SE | unannotated | SE@chr1@64872515-64872634@64869474-64873370 | above | 0.1224 | -0.0102 | 0.0278 | 0.0946 | 11.95 | 0.0040 | 0.0089 | 0.0136 | 0.0095 | 143 |
| FGFR1 | ALE | unannotated | ALE@chr8@38263406-38266141@38264267-38264388;38264604-38266141 | above | 0.4918 | -0.0404 | 0.4007 | 0.0911 | 2.76 | 0.1250 | 0.1875 | 0.2353 | 0.1103 | 139 |
| FGFR1 | SE | unannotated | SE@chr8@38291496-38291592@38290677-38295796 | above | 0.0909 | 0.0000 | 0.0000 | 0.0909 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 137 |
| BRAF | AFE | unannotated | AFE@chr7@140459936-140479160@140472010-140479156;140459936-140471883 | above | 0.2276 | -0.0850 | 0.1416 | 0.0861 | 4.02 | 0.0000 | 0.0000 | 0.0566 | 0.0566 | 144 |
| STAT3 | THREE | annotated | THREE@chr17@42348539-42388279@42348520-42388279 | above | 1.0000 | 0.5855 | 0.9151 | 0.0849 | 2.96 | 0.7091 | 0.7559 | 0.7915 | 0.0824 | 141 |
| BRAF | FIVE | annotated | FIVE@chr7@140808995-140823533@140808995-140834609 | above | 0.0811 | 0.0000 | 0.0000 | 0.0811 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 143 |
| FGFR1 | MSE | annotated | MSE@chr8@38429682-38429948;38440306-38440373@38428435-38457356 | above | 0.3185 | 0.0058 | 0.2384 | 0.0802 | 3.41 | 0.0930 | 0.1201 | 0.1512 | 0.0581 | 83 |
| FGFR1 | MSE | annotated | MSE@chr8@38429682-38429948;38443397-38443492@38428435-38457356 | above | 0.3203 | 0.0043 | 0.2409 | 0.0794 | 3.35 | 0.0930 | 0.1220 | 0.1522 | 0.0592 | 83 |
| HDAC4 | MSE | unannotated | MSE@chr2@239186088-239186218;239186522-239187160@239176563-239189833 | above | 0.0769 | 0.0000 | 0.0000 | 0.0769 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 50 |
| FGFR1 | SE | annotated | SE@chr8@38429682-38429948@38428435-38457356 | above | 0.5725 | 0.0629 | 0.4956 | 0.0769 | 2.90 | 0.2251 | 0.2584 | 0.3333 | 0.1082 | 83 |
| JAK3 | ALE | unannotated | ALE@chr19@17817059-17830108@17825641-17826124;17826910-17830108 | above | 0.2206 | -0.0870 | 0.1450 | 0.0756 | 3.34 | 0.0000 | 0.0267 | 0.0580 | 0.0580 | 143 |
| JAK3 | ALE | unannotated | ALE@chr19@17817059-17830108@17826015-17826049;17826910-17830108 | above | 0.2206 | -0.0870 | 0.1450 | 0.0756 | 3.34 | 0.0000 | 0.0267 | 0.0580 | 0.0580 | 143 |
| PIK3R1 | FIVE | annotated | FIVE@chr5@68239937-68273390@68227009-68273390 | above | 0.0750 | 0.0000 | 0.0000 | 0.0750 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| JAK1 | SE | annotated | SE@chr1@64956934-64957017@64886341-64966333 | above | 0.0717 | 0.0000 | 0.0000 | 0.0717 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| MDM2 | AFE | unannotated | AFE@chr12@68611052-68648699;68648781-68650400;68650468-68651995;68652051-68654112;68654252-68656306;68656449-68657101;68657217-68659280;68671774-68688962@68687073-68688962 | above | 0.9728 | 0.6121 | 0.9013 | 0.0715 | 3.06 | 0.7205 | 0.7517 | 0.7929 | 0.0723 | 144 |
| PIK3CD | THREE | unannotated | THREE@chr1@9691571-9691675@9691571-9710105 | above | 0.4634 | -0.1024 | 0.3929 | 0.0706 | 2.67 | 0.0833 | 0.1333 | 0.2071 | 0.1238 | 103 |
| FGFR1 | MSE | unannotated | MSE@chr8@38429682-38429948;38440306-38454305@38428435-38457356 | above | 0.3113 | 0.0043 | 0.2409 | 0.0704 | 3.23 | 0.0930 | 0.1201 | 0.1522 | 0.0592 | 83 |
| PIK3CG | FIVE | unannotated | FIVE@chr7@106905012-106905109@106886292-106905109 | above | 0.0704 | 0.0000 | 0.0000 | 0.0704 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 102 |
| STAT2 | SE | unannotated | SE@chr12@56257519-56257728@56257361-56257828 | above | 0.1642 | -0.0288 | 0.0958 | 0.0684 | 4.26 | 0.0179 | 0.0316 | 0.0491 | 0.0311 | 130 |
| PIK3R3 | SE | unannotated | SE@chr1@46061708-46061827@46055971-46061929 | above | 0.0667 | 0.0000 | 0.0000 | 0.0667 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 129 |
| MAP2K4 | SE | unannotated | SE@chr17@12129494-12129584@12129287-12139839 | above | 0.1489 | -0.0325 | 0.0835 | 0.0654 | 4.30 | 0.0110 | 0.0240 | 0.0400 | 0.0290 | 144 |
| PIK3CG | SE | unannotated | SE@chr7@106882533-106882605@106882207-106883033 | above | 0.0642 | 0.0000 | 0.0000 | 0.0642 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 109 |
| KRAS | ALE | unannotated | ALE@chr12@25208280-25208309;25213206-25225614@25209911-25225614 | above | 0.0633 | 0.0000 | 0.0000 | 0.0633 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| MTOR | FIVE | annotated | FIVE@chr1@11117086-11121095@11117086-11121246 | above | 0.1818 | -0.0458 | 0.1193 | 0.0625 | 3.58 | 0.0161 | 0.0339 | 0.0574 | 0.0413 | 143 |
| PIK3R1 | AFE | unannotated | AFE@chr5@68215874-68215901;68217798-68226290;68227009-68240809;68240854-68242956;68243145-68273390;68273482-68273939;68274013-68279602;68279733-68280528;68280729-68280927;68281006-68292259@68288751-68292259 | above | 1.0000 | 0.1214 | 0.9384 | 0.0616 | 2.24 | 0.4278 | 0.5418 | 0.6320 | 0.2043 | 132 |
| JAK1 | FIVE | unannotated | FIVE@chr1@64869474-64872515@64869474-64873370 | above | 0.0915 | -0.0193 | 0.0321 | 0.0595 | 6.76 | 0.0000 | 0.0048 | 0.0128 | 0.0128 | 143 |
| STAT2 | FIVE | annotated | FIVE@chr12@56257361-56257519@56257361-56257828 | above | 0.2222 | -0.0658 | 0.1645 | 0.0577 | 3.08 | 0.0206 | 0.0445 | 0.0781 | 0.0576 | 130 |
| JAK1 | FIVE | unannotated | FIVE@chr1@64860262-64864160@64860262-64864787 | above | 0.0541 | 0.0000 | 0.0000 | 0.0541 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| FGFR1 | FIVE | unannotated | FIVE@chr8@38266311-38266965@38266311-38267267 | above | 0.0741 | -0.0128 | 0.0213 | 0.0527 | 8.68 | 0.0000 | 0.0000 | 0.0085 | 0.0085 | 144 |
| NTRK1 | THREE | unannotated | THREE@chr1@156787174-156791665@156787174-156791697 | above | 0.0520 | 0.0000 | 0.0000 | 0.0520 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| FGFR1 | FIVE | annotated | FIVE@chr8@38428435-38429682@38428435-38457356 | above | 0.5735 | 0.0632 | 0.5221 | 0.0515 | 2.47 | 0.2353 | 0.2898 | 0.3500 | 0.1147 | 84 |
| PIK3R1 | SE | unannotated | SE@chr5@68242956-68243145@68227009-68273390 | above | 0.0513 | 0.0000 | 0.0000 | 0.0513 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| PIK3CG | SE | unannotated | SE@chr7@106904890-106905012@106886292-106905109 | above | 0.0504 | 0.0000 | 0.0000 | 0.0504 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 102 |
| PIK3CA | THREE | unannotated | THREE@chr3@179219735-179219900@179219735-179219949 | above | 0.0494 | 0.0000 | 0.0000 | 0.0494 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| MDM2 | AFE | unannotated | AFE@chr12@68598635-68624642;68624873-68648699@68611043-68648699 | above | 0.1042 | -0.0022 | 0.0586 | 0.0456 | 5.08 | 0.0206 | 0.0270 | 0.0358 | 0.0152 | 144 |
| PIK3C3 | SE | unannotated | SE@chr18@42045374-42048544@42043817-42049531 | above | 0.0448 | 0.0000 | 0.0000 | 0.0448 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| PIK3C3 | SE | unannotated | SE@chr18@42047588-42048544@42043817-42049531 | above | 0.0448 | 0.0000 | 0.0000 | 0.0448 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| AKT3 | SE | annotated | SE@chr1@243564285-243564387@243563848-243572926 | above | 0.1860 | -0.0704 | 0.1428 | 0.0433 | 2.89 | 0.0095 | 0.0321 | 0.0628 | 0.0533 | 132 |
| PIK3R1 | SE | unannotated | SE@chr5@68240804-68240854@68227009-68273390 | above | 0.0431 | 0.0000 | 0.0000 | 0.0431 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| AKT2 | MSE | unannotated | MSE@chr19@40265222-40265351;40268584-40268685;40269423-40269530;40270498-40273630@40257054-40285181 | above | 0.9602 | 0.5851 | 0.9186 | 0.0415 | 2.51 | 0.7102 | 0.7507 | 0.7935 | 0.0834 | 140 |
| PIK3CG | SE | unannotated | SE@chr7@106889233-106905012@106886292-106905109 | above | 0.0400 | 0.0000 | 0.0000 | 0.0400 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 102 |
| AKT1 | ALE | annotated | ALE@chr14@104769626-104770745@104770420-104770745 | above | 0.0638 | -0.0147 | 0.0245 | 0.0393 | 5.99 | 0.0000 | 0.0052 | 0.0098 | 0.0098 | 144 |
| PIK3R1 | SE | unannotated | SE@chr5@68237092-68239937@68227009-68273390 | above | 0.0390 | 0.0000 | 0.0000 | 0.0390 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| WEE1 | THREE | unannotated | THREE@chr11@9577263-9577834@9577263-9581532 | above | 0.0370 | 0.0000 | 0.0000 | 0.0370 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| PIK3CG | SE | unannotated | SE@chr7@106904761-106905012@106886292-106905109 | above | 0.0365 | 0.0000 | 0.0000 | 0.0365 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 102 |
| PIK3CG | SE | unannotated | SE@chr7@106904980-106905012@106886292-106905109 | above | 0.0365 | 0.0000 | 0.0000 | 0.0365 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 102 |
| AKT2 | MSE | unannotated | MSE@chr19@40265222-40265351;40279107-40279249;40279738-40282444;40282708-40282776@40257054-40285181 | above | 0.9614 | 0.5807 | 0.9316 | 0.0298 | 2.38 | 0.7123 | 0.7522 | 0.8000 | 0.0877 | 140 |
| AKT2 | MSE | unannotated | MSE@chr19@40265222-40265351;40279107-40279252;40279738-40282444;40282708-40282776@40257054-40285181 | above | 0.9614 | 0.5805 | 0.9319 | 0.0295 | 2.37 | 0.7123 | 0.7535 | 0.8001 | 0.0878 | 140 |
| PIK3CG | THREE | unannotated | THREE@chr7@106886292-106904890@106886292-106905109 | above | 0.0294 | 0.0000 | 0.0000 | 0.0294 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 102 |
| RAF1 | SE | annotated | SE@chr3@12603478-12603537@12600415-12604136 | above | 0.0410 | -0.0071 | 0.0118 | 0.0292 | 8.17 | 0.0000 | 0.0024 | 0.0047 | 0.0047 | 144 |
| AKT2 | MSE | unannotated | MSE@chr19@40265222-40265351;40282217-40282444;40282708-40282776@40257054-40285181 | above | 0.9677 | 0.6443 | 0.9389 | 0.0289 | 2.43 | 0.7548 | 0.7889 | 0.8284 | 0.0736 | 143 |
| PIK3CA | THREE | unannotated | THREE@chr3@179148603-179186331@179148603-179198750 | above | 0.0278 | 0.0000 | 0.0000 | 0.0278 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 75 |
| FGFR1 | MSE | annotated | MSE@chr8@38429247-38429390;38429682-38429948@38428435-38457356 | above | 0.3077 | -0.0263 | 0.2811 | 0.0266 | 2.27 | 0.0889 | 0.1333 | 0.1658 | 0.0769 | 83 |
| KRAS | SE | annotated | SE@chr12@25215437-25215560@25209911-25225614 | above | 0.1395 | -0.0410 | 0.1135 | 0.0260 | 2.75 | 0.0169 | 0.0334 | 0.0556 | 0.0386 | 144 |
| MTOR | THREE | annotated | THREE@chr1@11144848-11144968@11144755-11144968 | above | 0.0952 | -0.0417 | 0.0694 | 0.0258 | 3.43 | 0.0000 | 0.0000 | 0.0278 | 0.0278 | 137 |
| CCND3 | THREE | unannotated | THREE@chr6@41940654-41941452@41940585-41941452 | above | 0.0244 | 0.0000 | 0.0000 | 0.0244 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| PIK3R1 | AFE | annotated | AFE@chr5@68215953-68226290;68227009-68273390;68273482-68279602;68279733-68280528;68280729-68280927;68281006-68292259@68288751-68292259 | above | 1.0000 | 0.1859 | 0.9758 | 0.0242 | 2.07 | 0.4821 | 0.5919 | 0.6796 | 0.1975 | 134 |
| AKT2 | MSE | unannotated | MSE@chr19@40265222-40265351;40279107-40279279;40279738-40282776@40257054-40285181 | above | 0.9689 | 0.6414 | 0.9455 | 0.0234 | 2.35 | 0.7554 | 0.7905 | 0.8314 | 0.0760 | 143 |
| AKT2 | SE | annotated | SE@chr19@40265259-40265351@40257054-40285181 | above | 0.9797 | 0.6542 | 0.9565 | 0.0232 | 2.30 | 0.7676 | 0.8060 | 0.8431 | 0.0756 | 143 |
| AKT2 | MSE | unannotated | MSE@chr19@40265222-40265351;40279107-40279252;40279738-40282444@40257054-40285181 | above | 0.9689 | 0.6406 | 0.9468 | 0.0221 | 2.32 | 0.7554 | 0.7911 | 0.8319 | 0.0765 | 143 |
| PIK3R1 | SE | unannotated | SE@chr5@68243572-68254491@68227009-68273390 | above | 0.0177 | 0.0000 | 0.0000 | 0.0177 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| PIK3R1 | SE | unannotated | SE@chr5@68254319-68254491@68227009-68273390 | above | 0.0177 | 0.0000 | 0.0000 | 0.0177 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| PIK3R1 | AFE | annotated | AFE@chr5@68280263-68280528;68280729-68280927;68281006-68292259@68288751-68292259 | above | 1.0000 | 0.1395 | 0.9829 | 0.0171 | 2.04 | 0.4558 | 0.5691 | 0.6667 | 0.2109 | 133 |
| MAP2K4 | SE | unannotated | SE@chr17@12125621-12125730@12125371-12129139 | above | 0.1064 | -0.0403 | 0.0914 | 0.0150 | 2.53 | 0.0091 | 0.0231 | 0.0420 | 0.0329 | 144 |
| PIK3CA | SE | unannotated | SE@chr3@179186331-179186604@179148603-179198750 | above | 0.0141 | 0.0000 | 0.0000 | 0.0141 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 75 |
| PIK3CA | SE | unannotated | SE@chr3@179186331-179186615@179148603-179198750 | above | 0.0141 | 0.0000 | 0.0000 | 0.0141 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 75 |
| PIK3CG | FIVE | unannotated | FIVE@chr7@106882605-106883033@106882207-106883033 | above | 0.0131 | 0.0000 | 0.0000 | 0.0131 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 109 |
| AKT2 | MSE | unannotated | MSE@chr19@40265222-40265351;40276218-40276330@40257054-40285181 | above | 0.9754 | 0.7059 | 0.9639 | 0.0115 | 2.25 | 0.8027 | 0.8304 | 0.8672 | 0.0645 | 144 |
| HDAC7 | FIVE | annotated | FIVE@chr12@47784217-47785233@47784217-47785387 | above | 0.0102 | 0.0000 | 0.0000 | 0.0102 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 135 |
| PIK3R1 | AFE | unannotated | AFE@chr5@68215953-68216064;68217045-68226290;68228199-68273390;68273482-68273939;68274013-68279602;68279733-68280528;68280729-68280927;68281006-68292259@68288751-68292259 | above | 1.0000 | 0.1839 | 0.9901 | 0.0099 | 2.00 | 0.4862 | 0.5976 | 0.6878 | 0.2016 | 134 |
| AKT2 | SE | annotated | SE@chr19@40265222-40265351@40257054-40285181 | above | 0.9908 | 0.8577 | 0.9812 | 0.0096 | 2.34 | 0.9040 | 0.9186 | 0.9349 | 0.0309 | 144 |
| TSC1 | SE | annotated | SE@chr9@132914599-132914687@132912457-132921363 | above | 0.0270 | -0.0106 | 0.0176 | 0.0094 | 3.83 | 0.0000 | 0.0000 | 0.0071 | 0.0071 | 143 |
| PIK3R1 | AFE | unannotated | AFE@chr5@68215953-68226290;68227009-68254319;68254491-68273390;68273482-68273939;68274013-68279602;68279733-68280528;68280729-68280927;68281006-68292259@68288751-68292259 | above | 1.0000 | 0.1840 | 0.9910 | 0.0090 | 1.98 | 0.4866 | 0.6005 | 0.6883 | 0.2017 | 134 |
| PIK3R1 | SE | unannotated | SE@chr5@68240809-68240854@68227009-68273390 | above | 0.0089 | 0.0000 | 0.0000 | 0.0089 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| AURKB | SE | annotated | SE@chr17@8209954-8210055@8207840-8210177 | above | 0.0410 | -0.0059 | 0.0325 | 0.0084 | 2.88 | 0.0085 | 0.0132 | 0.0181 | 0.0096 | 144 |
| STAT1 | ALE | annotated | ALE@chr2@190945657-190974830@190964694-190970498;190970717-190974830 | above | 0.0120 | -0.0022 | 0.0036 | 0.0084 | 8.28 | 0.0000 | 0.0000 | 0.0015 | 0.0015 | 144 |
| STAT1 | ALE | unannotated | ALE@chr2@190945657-190974830@190960067-190970498;190970717-190974830 | above | 0.0120 | -0.0022 | 0.0036 | 0.0084 | 8.26 | 0.0000 | 0.0000 | 0.0015 | 0.0015 | 144 |
| MDM2 | SE | annotated | SE@chr12@68820885-68820910@68820374-68824363 | above | 0.0082 | 0.0000 | 0.0000 | 0.0082 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 141 |
| PIK3CG | THREE | unannotated | THREE@chr7@106886292-106889233@106886292-106905109 | above | 0.0075 | 0.0000 | 0.0000 | 0.0075 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 102 |
| MDM2 | ALE | unannotated | ALE@chr12@68824651-68840870;68824430-68824555;68820374-68824363;68816945-68820325;68813628-68816812@68813628-68839613 | above | 1.0000 | 0.7806 | 0.9927 | 0.0073 | 2.27 | 0.8601 | 0.8798 | 0.9132 | 0.0530 | 141 |
| HDAC7 | MSE | annotated | MSE@chr12@47802224-47802274;47819120-47819142@47798972-47819767 | above | 0.6647 | 0.1025 | 0.6584 | 0.0063 | 2.18 | 0.3110 | 0.3617 | 0.4500 | 0.1390 | 35 |
| MS4A1 | THREE | annotated | THREE@chr11@60466157-60466959@60466157-60466998 | above | 1.0000 | 0.9661 | 0.9942 | 0.0058 | 2.81 | 0.9766 | 0.9802 | 0.9837 | 0.0070 | 144 |
| HDAC7 | FIVE | annotated | FIVE@chr12@47785471-47785711@47785471-47785752 | above | 0.0051 | 0.0000 | 0.0000 | 0.0051 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 140 |
| ARAF | FIVE | unannotated | FIVE@chrX@47566543-47566639@47565350-47566639 | above | 0.0526 | -0.0288 | 0.0481 | 0.0046 | 2.20 | 0.0000 | 0.0103 | 0.0192 | 0.0192 | 144 |
| PIK3CD | THREE | unannotated | THREE@chr1@9710596-9711918@9710596-9715541 | above | 0.0220 | -0.0107 | 0.0178 | 0.0043 | 2.66 | 0.0000 | 0.0031 | 0.0071 | 0.0071 | 143 |
| FGFR1 | THREE | annotated | THREE@chr8@38414034-38414152@38414023-38414152 | above | 0.0041 | 0.0000 | 0.0000 | 0.0041 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 113 |
| HDAC7 | MSE | unannotated | MSE@chr12@47802224-47802274;47806391-47806521@47798972-47819767 | above | 0.6647 | 0.0926 | 0.6607 | 0.0040 | 2.23 | 0.3056 | 0.3478 | 0.4477 | 0.1420 | 35 |
| ERBB3 | THREE | annotated | THREE@chr12@56152631-56153486@56152631-56153852 | above | 0.4444 | -0.1189 | 0.4406 | 0.0039 | 2.08 | 0.0909 | 0.1538 | 0.2308 | 0.1399 | 89 |
| MDM2 | ALE | unannotated | ALE@chr12@68843763-68843833;68836749-68839274;68835984-68836672;68828931-68835829;68824651-68828771;68824430-68824555;68820374-68824363;68813628-68820325@68813628-68839613 | above | 1.0000 | 0.8089 | 0.9962 | 0.0038 | 2.11 | 0.8791 | 0.9010 | 0.9259 | 0.0468 | 144 |
| STAT3 | FIVE | annotated | FIVE@chr17@42323143-42323260@42323143-42323287 | above | 1.0000 | 0.9338 | 0.9965 | 0.0035 | 2.22 | 0.9573 | 0.9652 | 0.9730 | 0.0157 | 144 |
| ERBB3 | SE | unannotated | SE@chr12@56158902-56158920@56158711-56159587 | above | 0.0107 | 0.0004 | 0.0076 | 0.0032 | 3.89 | 0.0031 | 0.0038 | 0.0049 | 0.0018 | 144 |
| MLST8 | SE | annotated | SE@chr16@2208210-2208334@2207345-2208450 | above | 0.9849 | 0.7820 | 0.9821 | 0.0028 | 2.05 | 0.8570 | 0.8822 | 0.9070 | 0.0500 | 144 |
| AKT2 | MSE | unannotated | MSE@chr19@40266011-40270776;40271080-40271172@40265351-40279107 | above | 0.0833 | -0.0484 | 0.0806 | 0.0027 | 2.58 | 0.0000 | 0.0000 | 0.0323 | 0.0323 | 25 |
| PARP1 | SE | annotated | SE@chr1@226392917-226392980@226392314-226402214 | above | 0.0026 | 0.0000 | 0.0000 | 0.0026 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| STAT2 | FIVE | annotated | FIVE@chr12@56323913-56324037@56323913-56324049 | above | 0.3200 | 0.0495 | 0.3175 | 0.0025 | 2.03 | 0.1500 | 0.1838 | 0.2170 | 0.0670 | 144 |
| STAT1 | ALE | annotated | ALE@chr2@190964694-190970498;190970717-190974830;190974932-190975812;190975887-190976840;190977025-190978856;190979001-190979772;190979866-190980620;190980669-190982383;190982518-190983642;190983740-190984310;190984393-190985619;190985660-190986854;190986947-190987039;190987068-190989615;190989674-190991228;190991320-190995061;190995219-190997856;190998007-190998217@190969749-190998217 | above | 1.0000 | 0.9465 | 0.9975 | 0.0025 | 2.21 | 0.9656 | 0.9718 | 0.9784 | 0.0128 | 144 |
| STAT1 | ALE | unannotated | ALE@chr2@190960067-190970498;190970717-190974830;190974932-190975812;190975887-190976840;190977025-190978856;190979001-190979772;190979866-190980620;190980669-190982383;190982518-190983642;190983740-190984310;190984393-190985619;190985660-190986854;190986947-190987039;190987068-190989615;190989674-190991228;190991320-190995061;190995219-190997856;190998007-190998217@190969749-190998217 | above | 1.0000 | 0.9465 | 0.9975 | 0.0025 | 2.21 | 0.9656 | 0.9718 | 0.9784 | 0.0128 | 144 |
| STAT1 | ALE | unannotated | ALE@chr2@190945657-190946502;190970717-190974830;190974932-190975812;190975887-190976840;190977025-190978856;190979001-190979772;190979866-190980620;190980669-190982383;190982518-190983642;190983740-190984310;190984393-190985619;190985660-190986854;190986947-190987039;190987068-190989615;190989674-190991228;190991320-190995061;190995219-190997856;190998007-190998217@190969749-190998217 | above | 1.0000 | 0.9465 | 0.9975 | 0.0025 | 2.21 | 0.9656 | 0.9718 | 0.9784 | 0.0128 | 144 |
| PIK3CD | SE | unannotated | SE@chr1@9691675-9693571@9691571-9710424 | above | 0.0664 | -0.0199 | 0.0640 | 0.0024 | 2.22 | 0.0116 | 0.0199 | 0.0325 | 0.0210 | 138 |
| STAT1 | ALE | unannotated | ALE@chr2@190945657-190946502;190946566-190974830;190974932-190975812;190975887-190976840;190977025-190978856;190979001-190979772;190979866-190980620;190980669-190982383;190982518-190983642;190983740-190984310;190984393-190985619;190985660-190986854;190986947-190987039;190987068-190989615;190989674-190991228;190991320-190995061;190995219-190997856;190998007-190998217@190969749-190998217 | above | 1.0000 | 0.9431 | 0.9977 | 0.0023 | 2.17 | 0.9636 | 0.9704 | 0.9773 | 0.0137 | 144 |
| STAT1 | ALE | annotated | ALE@chr2@190909000-190974830;190974932-190975812;190975887-190976840;190977025-190978856;190979001-190979772;190979866-190980620;190980669-190982383;190982518-190983642;190983740-190984310;190984393-190985619;190985660-190986854;190986947-190987039;190987068-190989615;190989674-190991228;190991320-190995061;190995219-190997856;190998007-190998217@190969749-190998217 | above | 1.0000 | 0.9461 | 0.9979 | 0.0021 | 2.16 | 0.9655 | 0.9720 | 0.9785 | 0.0129 | 144 |
| STAT1 | ALE | annotated | ALE@chr2@190945657-190974830;190974932-190975812;190975887-190976840;190977025-190978856;190979001-190979772;190979866-190980620;190980669-190982383;190982518-190983642;190983740-190984310;190984393-190985619;190985660-190986854;190986947-190987039;190987068-190989615;190989674-190991228;190991320-190995061;190995219-190997856;190998007-190998217@190969749-190998217 | above | 1.0000 | 0.9461 | 0.9979 | 0.0021 | 2.16 | 0.9655 | 0.9720 | 0.9785 | 0.0129 | 144 |
| STAT1 | ALE | annotated | ALE@chr2@190945657-190974830;190974932-190975812;190975887-190976840;190977025-190978856;190979001-190980620;190980669-190982383;190982518-190983642;190983740-190984310;190984393-190985619;190985660-190986854;190986947-190987039;190987068-190989615;190989674-190991228;190991320-190995061;190995219-190997856;190998007-190998217@190969749-190998217 | above | 1.0000 | 0.9432 | 0.9980 | 0.0020 | 2.15 | 0.9637 | 0.9706 | 0.9774 | 0.0137 | 144 |
| AURKB | THREE | annotated | THREE@chr17@8207370-8207571@8207367-8207571 | above | 0.0772 | 0.0136 | 0.0757 | 0.0015 | 2.11 | 0.0369 | 0.0445 | 0.0524 | 0.0155 | 144 |
| MLST8 | THREE | annotated | THREE@chr16@2207345-2208210@2207345-2208450 | above | 0.9860 | 0.7554 | 0.9848 | 0.0011 | 1.97 | 0.8414 | 0.8729 | 0.8988 | 0.0574 | 144 |
| HDAC7 | MSE | unannotated | MSE@chr12@47802224-47802274;47814635-47814794@47798972-47819767 | above | 0.6647 | 0.0941 | 0.6637 | 0.0010 | 2.23 | 0.3077 | 0.3478 | 0.4501 | 0.1424 | 35 |
| MDM2 | ALE | unannotated | ALE@chr12@68841094-68881971;68836749-68839274;68835984-68836672;68828931-68835829;68824651-68828771;68824430-68824555;68820374-68824363;68816945-68820325;68813628-68816812@68813628-68839613 | above | 1.0000 | 0.8172 | 0.9990 | 0.0010 | 2.09 | 0.8854 | 0.9051 | 0.9308 | 0.0455 | 144 |
| MAP2K4 | THREE | unannotated | THREE@chr17@12125371-12125621@12125371-12129139 | above | 0.1600 | -0.0740 | 0.1591 | 0.0009 | 2.07 | 0.0134 | 0.0396 | 0.0717 | 0.0583 | 144 |
| MDM2 | ALE | unannotated | ALE@chr12@68843264-68843741;68840648-68840988;68836749-68839274;68835984-68836672;68828931-68835829;68824651-68828771;68824430-68824555;68820374-68823415;68816945-68820325;68813628-68816812@68813628-68839613 | above | 1.0000 | 0.7767 | 0.9991 | 0.0009 | 2.05 | 0.8601 | 0.8860 | 0.9157 | 0.0556 | 144 |
| HSP90AA1 | AFE | annotated | AFE@chr14@102086378-102139250@102086378-102086986 | above | 0.0008 | 0.0000 | 0.0000 | 0.0008 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| HSP90AA1 | AFE | annotated | AFE@chr14@102102085-102139250;102086378-102101875@102086378-102086986 | above | 0.0029 | -0.0010 | 0.0023 | 0.0005 | 2.76 | 0.0002 | 0.0005 | 0.0011 | 0.0008 | 144 |
| STAT5B | THREE | annotated | THREE@chr17@42193101-42193317@42193027-42193317 | above | 0.1852 | -0.0415 | 0.1849 | 0.0003 | 1.92 | 0.0434 | 0.0764 | 0.1000 | 0.0566 | 144 |
| PTCH1 | THREE | unannotated | THREE@chr9@95467425-95468751@95467259-95468751 | below | 0.1282 | 0.9419 | 1.0349 | 0.8137 | -37.49 | 0.9767 | 1.0000 | 1.0000 | 0.0233 | 111 |
| PARP2 | SE | unannotated | SE@chr14@20356590-20356689@20356434-20357051 | below | 0.3516 | 0.9498 | 1.0301 | 0.5982 | -31.95 | 0.9799 | 0.9928 | 1.0000 | 0.0201 | 144 |
| FGFR1 | FIVE | unannotated | FIVE@chr8@38299590-38304587@38299590-38304685 | below | 0.2143 | 0.8019 | 1.1188 | 0.5876 | -9.44 | 0.9208 | 0.9626 | 1.0000 | 0.0792 | 134 |
| TSC1 | SE | annotated | SE@chr9@132903651-132903802@132902787-132904411 | below | 0.3750 | 0.9138 | 1.0517 | 0.5388 | -18.13 | 0.9655 | 1.0000 | 1.0000 | 0.0345 | 129 |
| PARP2 | SE | annotated | SE@chr14@20357396-20357520@20357149-20357638 | below | 0.1585 | 0.6537 | 1.0366 | 0.4952 | -7.24 | 0.7973 | 0.8511 | 0.8930 | 0.0957 | 144 |
| PARP2 | FIVE | annotated | FIVE@chr14@20357520-20357638@20357149-20357638 | below | 0.1310 | 0.6205 | 1.0306 | 0.4895 | -6.90 | 0.7743 | 0.8387 | 0.8768 | 0.1025 | 144 |
| PTCH1 | THREE | unannotated | THREE@chr9@95469931-95476034@95469153-95476034 | below | 0.5139 | 1.0000 | 1.0000 | 0.4861 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 93 |
| TSC1 | SE | annotated | SE@chr9@132903651-132903817@132902787-132904411 | below | 0.4737 | 0.9558 | 1.0265 | 0.4821 | -29.74 | 0.9823 | 1.0000 | 1.0000 | 0.0177 | 141 |
| PARP2 | THREE | annotated | THREE@chr14@20357149-20357396@20357149-20357638 | below | 0.1844 | 0.6649 | 1.0497 | 0.4805 | -7.08 | 0.8092 | 0.8655 | 0.9054 | 0.0962 | 144 |
| STAT3 | MSE | annotated | MSE@chr17@42348389-42348517;42374059-42374206@42346713-42388279 | below | 0.4848 | 0.9511 | 1.0293 | 0.4663 | -25.88 | 0.9805 | 0.9907 | 1.0000 | 0.0195 | 141 |
| STAT3 | AFE | unannotated | AFE@chr17@42405388-42407603;42370793-42402463;42346713-42348389@42346713-42388279 | below | 0.4848 | 0.9510 | 1.0294 | 0.4661 | -25.80 | 0.9804 | 0.9907 | 1.0000 | 0.0196 | 141 |
| STAT3 | MSE | annotated | MSE@chr17@42348389-42348539;42374059-42374206@42346713-42388279 | below | 0.4848 | 0.9510 | 1.0294 | 0.4661 | -25.80 | 0.9804 | 0.9907 | 1.0000 | 0.0196 | 141 |
| TSC1 | SE | annotated | SE@chr9@132925587-132925739@132923492-132928767 | below | 0.5882 | 1.0000 | 1.0000 | 0.4118 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 101 |
| STAT3 | SE | annotated | SE@chr17@42348389-42348520@42346713-42388279 | below | 0.5854 | 0.9716 | 1.0171 | 0.3862 | -35.99 | 0.9886 | 0.9948 | 1.0000 | 0.0114 | 143 |
| CCNE1 | THREE | annotated | THREE@chr19@29821817-29821996@29821817-29822240 | below | 0.2931 | 0.6791 | 1.0295 | 0.3860 | -6.41 | 0.8105 | 0.8548 | 0.8981 | 0.0876 | 143 |
| TSC1 | MSE | annotated | MSE@chr9@132924815-132924906;132925587-132925739;132927201-132927304@132923492-132928767 | below | 0.6216 | 1.0000 | 1.0000 | 0.3784 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 117 |
| TSC1 | MSE | annotated | MSE@chr9@132924815-132924939;132925587-132925739;132927201-132927304@132923492-132928767 | below | 0.6216 | 1.0000 | 1.0000 | 0.3784 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 117 |
| TSC1 | MSE | annotated | MSE@chr9@132924815-132925007;132925587-132925739;132927201-132927304@132923492-132928767 | below | 0.6216 | 1.0000 | 1.0000 | 0.3784 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 117 |
| PTCH1 | SE | unannotated | SE@chr9@95469813-95469931@95469153-95476034 | below | 0.6296 | 1.0000 | 1.0000 | 0.3704 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 97 |
| CCNE1 | SE | annotated | SE@chr19@29821996-29822130@29821817-29822240 | below | 0.3492 | 0.7058 | 1.0419 | 0.3566 | -6.26 | 0.8319 | 0.8750 | 0.9159 | 0.0840 | 143 |
| MDM2 | MSE | annotated | MSE@chr12@68814603-68814689;68816812-68816945@68813628-68820325 | below | 0.3427 | 0.6878 | 1.0792 | 0.3451 | -5.47 | 0.8346 | 0.8781 | 0.9324 | 0.0979 | 134 |
| NTRK1 | THREE | unannotated | THREE@chr1@156787174-156791067@156787174-156791665 | below | 0.6111 | 0.9537 | 1.0278 | 0.3426 | -21.00 | 0.9815 | 1.0000 | 1.0000 | 0.0185 | 71 |
| MDM2 | MSE | annotated | MSE@chr12@68815628-68815720;68816812-68816945@68813628-68820325 | below | 0.3676 | 0.7054 | 1.0741 | 0.3378 | -5.62 | 0.8436 | 0.8852 | 0.9358 | 0.0922 | 135 |
| FGFR1 | MSE | unannotated | MSE@chr8@38299444-38299590;38302711-38304757;38305248-38305445@38295952-38314647 | below | 0.6667 | 1.0000 | 1.0000 | 0.3333 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 127 |
| FGFR1 | MSE | unannotated | MSE@chr8@38299444-38299590;38303316-38304757;38305248-38305445@38295952-38314647 | below | 0.6667 | 1.0000 | 1.0000 | 0.3333 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 127 |
| FGFR1 | MSE | unannotated | MSE@chr8@38304587-38304757;38305248-38305445@38295952-38314647 | below | 0.6667 | 1.0000 | 1.0000 | 0.3333 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 126 |
| FGFR1 | MSE | unannotated | MSE@chr8@38304685-38304757;38305248-38305445@38295952-38314647 | below | 0.6667 | 1.0000 | 1.0000 | 0.3333 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 123 |
| FGFR1 | MSE | unannotated | MSE@chr8@38299444-38299590;38304587-38304757;38305248-38305445@38295952-38314647 | below | 0.6800 | 1.0000 | 1.0000 | 0.3200 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 133 |
| TSC1 | SE | annotated | SE@chr9@132927201-132927304@132923492-132928767 | below | 0.6818 | 1.0000 | 1.0000 | 0.3182 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 116 |
| CCNE1 | SE | unannotated | SE@chr19@29822056-29822130@29821817-29822240 | below | 0.2477 | 0.5653 | 1.0221 | 0.3176 | -4.81 | 0.7366 | 0.7968 | 0.8508 | 0.1142 | 140 |
| CCNE1 | SE | unannotated | SE@chr19@29812689-29812776@29812578-29812978 | below | 0.6957 | 1.0000 | 1.0000 | 0.3043 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 96 |
| STAT3 | SE | annotated | SE@chr17@42348389-42348517@42346713-42388279 | below | 0.6699 | 0.9737 | 1.0158 | 0.3038 | -30.97 | 0.9895 | 0.9952 | 1.0000 | 0.0105 | 144 |
| PIK3R3 | AFE | unannotated | AFE@chr1@46130461-46131847;46080750-46130396;46077613-46080642;46067091-46077515;46066179-46066911;46062071-46066054;46055971-46061929@46055971-46056905 | below | 0.7000 | 1.0000 | 1.0000 | 0.3000 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 120 |
| STAT3 | SE | annotated | SE@chr17@42348389-42348539@42346713-42388279 | below | 0.6762 | 0.9757 | 1.0146 | 0.2995 | -32.81 | 0.9903 | 0.9956 | 1.0000 | 0.0097 | 143 |
| FGFR1 | MSE | unannotated | MSE@chr8@38299444-38299590;38304685-38304757;38305248-38305445@38295952-38314647 | below | 0.7108 | 1.0000 | 1.0000 | 0.2892 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 127 |
| PIK3R3 | AFE | unannotated | AFE@chr1@46077613-46131847;46067091-46077515;46066179-46066911;46062071-46066054;46055971-46061929@46055971-46056905 | below | 0.7143 | 1.0000 | 1.0000 | 0.2857 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 126 |
| AKT3 | SE | annotated | SE@chr1@243613671-243613739@243573048-243615096 | below | 0.7143 | 1.0000 | 1.0000 | 0.2857 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 129 |
| PIK3C2A | SE | unannotated | SE@chr11@17101278-17101434@17099969-17102662 | below | 0.4483 | 0.7291 | 1.0725 | 0.2809 | -5.33 | 0.8579 | 0.9062 | 0.9437 | 0.0858 | 140 |
| PIK3R3 | AFE | unannotated | AFE@chr1@46131956-46132699;46080750-46131847;46077613-46080642;46067091-46077515;46066179-46066911;46062071-46066054;46055971-46061929@46055971-46056905 | below | 0.7237 | 1.0000 | 1.0000 | 0.2763 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 124 |
| PIK3C2A | SE | unannotated | SE@chr11@17148667-17148787@17147628-17150498 | below | 0.7241 | 1.0000 | 1.0000 | 0.2759 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 131 |
| PIK3R3 | AFE | unannotated | AFE@chr1@46080750-46131711;46077613-46080642;46067091-46077515;46066179-46066911;46062071-46066054;46055971-46061929@46055971-46056905 | below | 0.7313 | 1.0000 | 1.0000 | 0.2687 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 124 |
| PIK3R3 | AFE | unannotated | AFE@chr1@46080750-46132784;46077613-46080642;46067091-46077515;46066179-46066911;46062071-46066054;46055971-46061929@46055971-46056905 | below | 0.7313 | 1.0000 | 1.0000 | 0.2687 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 124 |
| PIK3R3 | AFE | unannotated | AFE@chr1@46080750-46159876;46077613-46080642;46067091-46077515;46066179-46066911;46062071-46066054;46055971-46061929@46055971-46056905 | below | 0.7313 | 1.0000 | 1.0000 | 0.2687 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 124 |
| PIK3R3 | AFE | unannotated | AFE@chr1@46080750-46174837;46077613-46080642;46067091-46077515;46066179-46066911;46062071-46066054;46055971-46061929@46055971-46056905 | below | 0.7313 | 1.0000 | 1.0000 | 0.2687 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 124 |
| PIK3R3 | AFE | unannotated | AFE@chr1@46131956-46132784;46080750-46131847;46077613-46080642;46067091-46077515;46066179-46066911;46062071-46066054;46055971-46061929@46055971-46056905 | below | 0.7375 | 1.0000 | 1.0000 | 0.2625 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 125 |
| PTCH1 | THREE | unannotated | THREE@chr9@95449940-95453478@95449323-95453478 | below | 0.6207 | 0.8684 | 1.0789 | 0.2477 | -7.21 | 0.9474 | 1.0000 | 1.0000 | 0.0526 | 117 |
| KRAS | SE | annotated | SE@chr12@25225614-25225773@25209911-25245274 | below | 0.7551 | 1.0000 | 1.0000 | 0.2449 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 141 |
| ERBB3 | MSE | unannotated | MSE@chr12@56158902-56158920;56159587-56159730@56158711-56159975 | below | 0.6144 | 0.8577 | 0.9596 | 0.2432 | -11.50 | 0.8959 | 0.9075 | 0.9214 | 0.0255 | 144 |
| TSC1 | MSE | annotated | MSE@chr9@132925587-132925739;132927201-132927304@132923492-132928767 | below | 0.7586 | 1.0000 | 1.0000 | 0.2414 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 136 |
| TSC1 | SE | annotated | SE@chr9@132925587-132927304@132923492-132928767 | below | 0.7586 | 1.0000 | 1.0000 | 0.2414 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 135 |
| PIK3CG | SE | unannotated | SE@chr7@106868242-106869556@106865350-106872537 | below | 0.6623 | 0.9029 | 1.0583 | 0.2405 | -8.69 | 0.9612 | 1.0000 | 1.0000 | 0.0388 | 54 |
| TSC1 | ALE | unannotated | ALE@chr9@132892722-132893123;132896754-132897184;132897345-132897423;132897610-132900715;132900837-132901589;132901699-132902605;132902787-132903651;132903817-132904411;132904454-132905581;132906139-132906731;132906835-132907301;132907370-132910571;132910692-132911002;132911113-132911453;132911568-132912282;132912457-132921363;132921436-132921819;132921973-132923348;132923492-132925587;132925739-132927201;132927304-132928767;132928952-132935033;132935095-132944547@132939276-132944547 | below | 0.7645 | 1.0000 | 1.0000 | 0.2355 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 140 |
| PIK3CG | SE | unannotated | SE@chr7@106867550-106869556@106865350-106872537 | below | 0.7000 | 0.9342 | 1.0395 | 0.2342 | -11.40 | 0.9737 | 1.0000 | 1.0000 | 0.0263 | 58 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9672109;9672722-9687338;9710280-9710424@9689725-9689894;9693571-9710424 | below | 0.5345 | 0.7652 | 1.1064 | 0.2308 | -4.70 | 0.8932 | 0.9357 | 0.9785 | 0.0853 | 60 |
| AKT3 | ALE | annotated | ALE@chr1@243488450-243499737;243499786-243512324;243512426-243545510;243545597-243552729;243552943-243563720;243563848-243572926;243573048-243613671;243613739-243615096;243615161-243637611;243637742-243645893;243646037-243664772;243664883-243695591@243687725-243695591 | below | 0.7767 | 1.0000 | 1.0000 | 0.2233 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 128 |
| FGFR4 | SE | unannotated | SE@chr5@177041778-177041870@177041229-177044389 | below | 0.7778 | 1.0000 | 1.0000 | 0.2222 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PTCH1 | SE | unannotated | SE@chr9@95449841-95449940@95449323-95453478 | below | 0.6207 | 0.8424 | 1.0946 | 0.2217 | -6.02 | 0.9369 | 1.0000 | 1.0000 | 0.0631 | 112 |
| MDM2 | MSE | annotated | MSE@chr12@68816812-68816945;68819953-68819997@68813628-68820325 | below | 0.4481 | 0.6662 | 1.0583 | 0.2181 | -4.12 | 0.8132 | 0.8521 | 0.9113 | 0.0980 | 132 |
| PTCH1 | FIVE | unannotated | FIVE@chr9@95449323-95449841@95449323-95453478 | below | 0.6207 | 0.8387 | 1.0968 | 0.2180 | -5.88 | 0.9355 | 1.0000 | 1.0000 | 0.0645 | 96 |
| MAP2K4 | AFE | unannotated | AFE@chr17@12020997-12054886;12054991-12081356@12021001-12022518;12032298-12034276;12069849-12081356 | below | 0.7674 | 0.9820 | 1.0108 | 0.2145 | -32.23 | 0.9928 | 1.0000 | 1.0000 | 0.0072 | 131 |
| AKT3 | ALE | unannotated | ALE@chr1@243497560-243499737;243512426-243545510;243545597-243552729;243552943-243563720;243563848-243572926;243573048-243613671;243613739-243615096;243615161-243637611;243637742-243645893;243646037-243664772;243664883-243695591@243687725-243695591 | below | 0.7885 | 1.0000 | 1.0000 | 0.2115 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 131 |
| AKT3 | ALE | annotated | ALE@chr1@243488450-243499737;243505334-243512324;243512426-243545510;243545597-243552729;243552943-243563720;243563848-243572926;243573048-243613671;243613739-243615096;243615161-243637611;243637742-243645893;243646037-243664772;243664883-243695591@243687725-243695591 | below | 0.7885 | 1.0000 | 1.0000 | 0.2115 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 130 |
| AKT3 | ALE | annotated | ALE@chr1@243499786-243504348;243505334-243512324;243512426-243545510;243545597-243552729;243552943-243563720;243563848-243572926;243573048-243613671;243613739-243615096;243615161-243637611;243637742-243645893;243646037-243664772;243664883-243695591@243687725-243695591 | below | 0.7885 | 1.0000 | 1.0000 | 0.2115 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 130 |
| AKT3 | ALE | unannotated | ALE@chr1@243497495-243499737;243505334-243512324;243512426-243545510;243545597-243552729;243552943-243563720;243563848-243572926;243573048-243613671;243613739-243615096;243615161-243637611;243637742-243645893;243646037-243664772;243664883-243695591@243687725-243695591 | below | 0.7885 | 1.0000 | 1.0000 | 0.2115 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 130 |
| MDM2 | SE | annotated | SE@chr12@68816812-68816945@68813628-68820325 | below | 0.6667 | 0.8728 | 1.0370 | 0.2061 | -6.90 | 0.9344 | 0.9500 | 0.9755 | 0.0411 | 142 |
| AKT1 | FIVE | annotated | FIVE@chr14@104792722-104793127@104792722-104795484 | below | 0.3463 | 0.5489 | 1.0444 | 0.2025 | -3.66 | 0.7347 | 0.8000 | 0.8586 | 0.1239 | 143 |
| BRAF | MSE | unannotated | MSE@chr7@141010419-141010660;141012045-141012146@141006535-141014911 | below | 0.7639 | 0.9651 | 1.0209 | 0.2012 | -16.41 | 0.9861 | 0.9928 | 1.0000 | 0.0139 | 144 |
| ERBB3 | SE | unannotated | SE@chr12@56159595-56159730@56158711-56159975 | below | 0.7001 | 0.8998 | 0.9733 | 0.1997 | -12.82 | 0.9274 | 0.9357 | 0.9457 | 0.0184 | 144 |
| STAT3 | THREE | annotated | THREE@chr17@42348520-42388279@42348517-42388279 | below | 0.0000 | 0.1977 | 0.4898 | 0.1977 | -4.74 | 0.3072 | 0.3463 | 0.3802 | 0.0730 | 140 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9688131;9688313-9691467;9691571-9710105;9710280-9710424@9689725-9689894;9693571-9710424 | below | 0.6250 | 0.8206 | 1.1076 | 0.1956 | -4.63 | 0.9282 | 0.9574 | 1.0000 | 0.0718 | 92 |
| BRAF | MSE | unannotated | MSE@chr7@141010419-141010660;141014551-141014646@141006535-141014911 | below | 0.7768 | 0.9683 | 1.0190 | 0.1914 | -17.06 | 0.9873 | 0.9935 | 1.0000 | 0.0127 | 144 |
| STAT3 | FIVE | annotated | FIVE@chr17@42317224-42322282@42317224-42322285 | below | 0.5556 | 0.7469 | 0.8679 | 0.1913 | -8.39 | 0.7923 | 0.8094 | 0.8225 | 0.0302 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9710105;9710280-9710424@9689725-9689894;9693571-9710424 | below | 0.6471 | 0.8373 | 1.0976 | 0.1902 | -4.81 | 0.9349 | 0.9600 | 1.0000 | 0.0651 | 95 |
| FGFR1 | SE | annotated | SE@chr8@38424509-38424699@38421941-38427921 | below | 0.8113 | 1.0000 | 1.0000 | 0.1887 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 73 |
| FGFR4 | FIVE | unannotated | FIVE@chr5@177041870-177044389@177041229-177044389 | below | 0.8171 | 1.0000 | 1.0000 | 0.1829 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| HRAS | SE | unannotated | SE@chr11@534212-534375@533944-535416 | below | 0.7301 | 0.9094 | 1.0544 | 0.1794 | -7.02 | 0.9638 | 0.9844 | 1.0000 | 0.0362 | 143 |
| MDM2 | AFE | unannotated | AFE@chr12@68611052-68648699@68611104-68611413;68624873-68648699 | below | 0.6582 | 0.8333 | 1.0102 | 0.1751 | -5.95 | 0.8996 | 0.9214 | 0.9438 | 0.0442 | 144 |
| PIK3CD | SE | unannotated | SE@chr1@9570258-9570358@9567361-9573346 | below | 0.6157 | 0.7884 | 1.0262 | 0.1727 | -4.96 | 0.8776 | 0.9107 | 0.9370 | 0.0594 | 144 |
| MDM2 | AFE | annotated | AFE@chr12@68611052-68648699@68621491-68624671;68624873-68648699 | below | 0.6582 | 0.8291 | 1.0127 | 0.1709 | -5.73 | 0.8980 | 0.9214 | 0.9438 | 0.0459 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9689721-9691467;9691571-9710105;9710280-9710424@9689725-9689894;9693571-9710424 | below | 0.6625 | 0.8314 | 1.1012 | 0.1689 | -4.40 | 0.9326 | 0.9589 | 1.0000 | 0.0674 | 98 |
| HSP90AA1 | SE | unannotated | SE@chr14@102083034-102083302@102081821-102083546 | below | 0.8207 | 0.9811 | 1.0114 | 0.1604 | -23.42 | 0.9924 | 0.9980 | 1.0000 | 0.0076 | 144 |
| PIK3CD | MSE | unannotated | MSE@chr1@9556182-9556257;9567284-9567361;9573346-9573412@9553805-9579954 | below | 0.8439 | 1.0000 | 1.0000 | 0.1561 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 137 |
| BRAF | ALE | unannotated | ALE@chr7@140798711-140799119;140800481-140801412;140801560-140807960;140808062-140808883;140808995-140834609@140822452-140834609 | below | 0.7990 | 0.9550 | 1.0270 | 0.1560 | -11.16 | 0.9820 | 1.0000 | 1.0000 | 0.0180 | 136 |
| PIK3CD | SE | annotated | SE@chr1@9721444-9721491@9721248-9721761 | below | 0.7081 | 0.8569 | 1.0512 | 0.1488 | -5.15 | 0.9297 | 0.9581 | 0.9783 | 0.0486 | 144 |
| JAK1 | MSE | unannotated | MSE@chr1@64864787-64864954;64866866-64867208@64860262-64869311 | below | 0.8553 | 1.0000 | 1.0000 | 0.1447 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 140 |
| PIK3CD | SE | unannotated | SE@chr1@9723969-9724092@9723292-9724276 | below | 0.8033 | 0.9464 | 1.0181 | 0.1431 | -9.98 | 0.9733 | 0.9822 | 0.9912 | 0.0179 | 144 |
| PIK3CG | MSE | unannotated | MSE@chr7@106865565-106865776;106867550-106869556@106865426-106872537 | below | 0.8571 | 1.0000 | 1.0000 | 0.1429 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 34 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9570358-9573346@9567361-9573346 | below | 0.6415 | 0.7810 | 1.0317 | 0.1395 | -4.24 | 0.8750 | 0.9073 | 0.9377 | 0.0627 | 144 |
| KRAS | FIVE | annotated | FIVE@chr12@25209911-25225614@25209911-25245274 | below | 0.8605 | 1.0000 | 1.0000 | 0.1395 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9710280-9710424@9693571-9710424 | below | 0.6327 | 0.7691 | 1.1386 | 0.1364 | -3.52 | 0.9076 | 0.9574 | 1.0000 | 0.0924 | 118 |
| BRAF | ALE | unannotated | ALE@chr7@140726516-140739812;140739946-140749287;140749418-140753275;140753393-140754187;140754233-140776912;140777088-140777991;140778075-140781576;140781693-140783021;140783157-140800362;140800481-140801412;140801560-140807960;140808062-140808237;140808316-140808892;140808995-140834609@140822452-140834609 | below | 0.8245 | 0.9606 | 1.0236 | 0.1362 | -11.15 | 0.9843 | 1.0000 | 1.0000 | 0.0157 | 143 |
| KRAS | MSE | annotated | MSE@chr12@25225614-25225773;25227234-25227412;25228775-25228891@25209911-25245274 | below | 0.8652 | 1.0000 | 1.0000 | 0.1348 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 141 |
| KRAS | MSE | annotated | MSE@chr12@25225614-25225773;25227234-25227412;25230483-25230621@25209911-25245274 | below | 0.8652 | 1.0000 | 1.0000 | 0.1348 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 141 |
| MTOR | SE | unannotated | SE@chr1@11082534-11082878@11081238-11087448 | below | 0.7722 | 0.9062 | 1.0419 | 0.1340 | -5.91 | 0.9570 | 0.9725 | 0.9910 | 0.0339 | 144 |
| PIK3CA | SE | unannotated | SE@chr3@179327561-179327631@179325322-179328283 | below | 0.8670 | 1.0000 | 1.0000 | 0.1330 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | MSE | unannotated | MSE@chr1@9556182-9556257;9567284-9567361;9570258-9570358;9573346-9573412@9553805-9579954 | below | 0.8677 | 1.0000 | 1.0000 | 0.1323 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BRAF | ALE | unannotated | ALE@chr7@140726516-140739812;140739946-140749287;140749418-140753275;140753393-140754187;140754233-140776912;140777088-140777991;140778075-140781576;140781693-140783021;140783157-140787548;140787584-140800362;140800481-140801412;140801560-140807960;140808062-140808892;140808995-140834609@140822452-140834609 | below | 0.8386 | 0.9660 | 1.0204 | 0.1273 | -11.85 | 0.9864 | 1.0000 | 1.0000 | 0.0136 | 143 |
| ERBB3 | FIVE | annotated | FIVE@chr12@56159730-56159975@56158711-56159975 | below | 0.8236 | 0.9476 | 0.9868 | 0.1240 | -14.60 | 0.9623 | 0.9668 | 0.9721 | 0.0098 | 144 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9724092-9724276@9723292-9724276 | below | 0.8283 | 0.9522 | 1.0167 | 0.1239 | -9.68 | 0.9764 | 0.9843 | 0.9925 | 0.0161 | 144 |
| PIK3CA | FIVE | unannotated | FIVE@chr3@179327631-179328283@179325322-179328283 | below | 0.8777 | 1.0000 | 1.0000 | 0.1223 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT1 | SE | annotated | SE@chr14@104793127-104793210@104792722-104795484 | below | 0.2254 | 0.3464 | 1.0059 | 0.1210 | -2.79 | 0.5938 | 0.6852 | 0.7586 | 0.1649 | 134 |
| HDAC7 | FIVE | annotated | FIVE@chr12@47802274-47819767@47802274-47820554 | below | 0.8800 | 1.0000 | 1.0000 | 0.1200 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 55 |
| CCND3 | SE | annotated | SE@chr6@41936559-41936695@41936107-41937235 | below | 0.8230 | 0.9399 | 1.0054 | 0.1169 | -8.99 | 0.9644 | 0.9700 | 0.9808 | 0.0164 | 144 |
| PIK3CG | AFE | unannotated | AFE@chr7@106865350-106868242;106869556-106872537@106865426-106872537 | below | 0.8844 | 1.0000 | 1.0000 | 0.1156 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 54 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9664596;9664758-9691467;9691571-9710105;9710280-9710424@9689725-9689894;9693571-9710424 | below | 0.6949 | 0.8095 | 1.1143 | 0.1146 | -3.41 | 0.9238 | 0.9551 | 1.0000 | 0.0762 | 97 |
| AKT1 | SE | annotated | SE@chr14@104793127-104793304@104792722-104795484 | below | 0.2141 | 0.3287 | 1.0356 | 0.1146 | -2.67 | 0.5938 | 0.6854 | 0.7705 | 0.1767 | 136 |
| PIK3CD | SE | unannotated | SE@chr1@9573346-9573412@9553805-9579954 | below | 0.8887 | 1.0000 | 1.0000 | 0.1113 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT2 | AFE | unannotated | AFE@chr19@40347365-40348324;40341890-40343475;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40295341-40322028;40284808-40292593;40265351-40279107@40265351-40266206 | below | 0.8889 | 1.0000 | 1.0000 | 0.1111 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 137 |
| FGFR1 | MSE | annotated | MSE@chr8@38423025-38423175;38424509-38424699;38426122-38426245@38421941-38427921 | below | 0.8892 | 1.0000 | 1.0000 | 0.1108 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 78 |
| KRAS | MSE | unannotated | MSE@chr12@25213114-25213153;25225614-25225773;25227234-25243398@25209911-25245274 | below | 0.8894 | 1.0000 | 1.0000 | 0.1106 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 66 |
| MAP2K1 | SE | annotated | SE@chr15@66484994-66485191@66481879-66487228 | below | 0.8727 | 0.9826 | 1.0104 | 0.1099 | -18.32 | 0.9931 | 1.0000 | 1.0000 | 0.0069 | 144 |
| KRAS | MSE | unannotated | MSE@chr12@25213114-25213206;25215437-25215560;25225614-25225773;25227234-25227412@25209911-25245274 | below | 0.8901 | 1.0000 | 1.0000 | 0.1099 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 126 |
| HSP90AA1 | MSE | unannotated | MSE@chr14@102082111-102082444;102083034-102083192@102081821-102083546 | below | 0.8782 | 0.9867 | 1.0080 | 0.1085 | -22.70 | 0.9947 | 0.9986 | 1.0000 | 0.0053 | 144 |
| AKT1 | SE | unannotated | SE@chr14@104793127-104793292@104792722-104795484 | below | 0.2094 | 0.3176 | 1.0190 | 0.1082 | -2.65 | 0.5806 | 0.6744 | 0.7560 | 0.1753 | 132 |
| AKT1 | SE | unannotated | SE@chr14@104793127-104794716@104792722-104795484 | below | 0.2094 | 0.3176 | 1.0190 | 0.1082 | -2.65 | 0.5806 | 0.6744 | 0.7560 | 0.1753 | 132 |
| PIK3CD | MSE | unannotated | MSE@chr1@9560971-9570358;9573346-9573412@9553805-9579954 | below | 0.8919 | 1.0000 | 1.0000 | 0.1081 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| ERBB3 | SE | annotated | SE@chr12@56142285-56142425@56139013-56142578 | below | 0.8028 | 0.9100 | 1.0131 | 0.1072 | -6.30 | 0.9487 | 0.9650 | 0.9744 | 0.0258 | 144 |
| PIK3CA | FIVE | unannotated | FIVE@chr3@179201540-179203544@179201418-179203544 | below | 0.8936 | 1.0000 | 1.0000 | 0.1064 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 140 |
| BRAF | MSE | unannotated | MSE@chr7@140471883-140472011;140473775-140473827;140474381-140474489@140459936-140479160 | below | 0.6291 | 0.7344 | 1.1594 | 0.1053 | -3.49 | 0.8938 | 1.0000 | 1.0000 | 0.1062 | 144 |
| BRAF | MSE | unannotated | MSE@chr7@140471883-140472011;140473775-140473824;140474381-140474489@140459936-140479160 | below | 0.6291 | 0.7342 | 1.1595 | 0.1051 | -3.49 | 0.8937 | 1.0000 | 1.0000 | 0.1063 | 144 |
| JAK1 | MSE | unannotated | MSE@chr1@64864160-64864972;64866866-64867208@64860262-64869311 | below | 0.8952 | 1.0000 | 1.0000 | 0.1048 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 140 |
| KRAS | MSE | annotated | MSE@chr12@25225614-25225773;25227234-25227337@25209911-25245274 | below | 0.8953 | 1.0000 | 1.0000 | 0.1047 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 142 |
| KRAS | MSE | unannotated | MSE@chr12@25225614-25225773;25227234-25240639@25209911-25245274 | below | 0.8953 | 1.0000 | 1.0000 | 0.1047 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 142 |
| BRAF | MSE | unannotated | MSE@chr7@140471883-140472011;140474381-140474489@140459936-140479160 | below | 0.6934 | 0.7981 | 1.1212 | 0.1046 | -3.80 | 0.9192 | 1.0000 | 1.0000 | 0.0808 | 144 |
| PIK3CG | MSE | unannotated | MSE@chr7@106867550-106868255;106868289-106869556@106865776-106872537 | below | 0.8955 | 1.0000 | 1.0000 | 0.1045 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 34 |
| BRAF | MSE | unannotated | MSE@chr7@140471883-140472011;140472203-140472405;140474381-140474489@140459936-140479160 | below | 0.6291 | 0.7324 | 1.1606 | 0.1032 | -3.46 | 0.8929 | 1.0000 | 1.0000 | 0.1071 | 144 |
| JAK1 | MSE | unannotated | MSE@chr1@64864787-64864972;64866866-64867076@64860262-64869311 | below | 0.8981 | 1.0000 | 1.0000 | 0.1019 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 142 |
| JAK1 | MSE | unannotated | MSE@chr1@64864787-64864972;64866866-64867079@64860262-64869311 | below | 0.8981 | 1.0000 | 1.0000 | 0.1019 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| BRAF | MSE | unannotated | MSE@chr7@140471883-140472011;140475218-140475335@140459936-140479160 | below | 0.6934 | 0.7951 | 1.1229 | 0.1017 | -3.74 | 0.9180 | 1.0000 | 1.0000 | 0.0820 | 144 |
| KRAS | MSE | annotated | MSE@chr12@25215437-25215560;25225614-25225773;25227234-25227412@25209911-25245274 | below | 0.9012 | 1.0000 | 1.0000 | 0.0988 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 135 |
| PIK3CD | SE | unannotated | SE@chr1@9567284-9567361@9553805-9579954 | below | 0.9024 | 1.0000 | 1.0000 | 0.0976 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3R3 | SE | unannotated | SE@chr1@46080642-46080750@46077613-46131847 | below | 0.9024 | 1.0000 | 1.0000 | 0.0976 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 125 |
| PIK3CD | THREE | annotated | THREE@chr1@9721248-9721444@9721248-9721761 | below | 0.8291 | 0.9255 | 1.0270 | 0.0964 | -5.89 | 0.9636 | 0.9786 | 0.9889 | 0.0254 | 144 |
| RAF1 | MSE | annotated | MSE@chr3@12586275-12586344;12587591-12587637@12585253-12590798 | below | 0.9043 | 1.0000 | 1.0000 | 0.0957 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| HSP90B1 | MSE | unannotated | MSE@chr12@103931711-103931748;103932277-103932418@103931623-103932826 | below | 0.7774 | 0.8730 | 1.0762 | 0.0956 | -4.38 | 0.9492 | 1.0000 | 1.0000 | 0.0508 | 144 |
| HDAC7 | FIVE | annotated | FIVE@chr12@47798972-47819767@47798972-47820554 | below | 0.9048 | 1.0000 | 1.0000 | 0.0952 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 34 |
| PIK3R2 | SE | annotated | SE@chr19@18161054-18161185@18160969-18161966 | below | 0.9062 | 1.0000 | 1.0000 | 0.0938 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 67 |
| PIK3CG | SE | annotated | SE@chr7@106867550-106869556@106865426-106872537 | below | 0.9083 | 1.0000 | 1.0000 | 0.0917 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 62 |
| KRAS | MSE | annotated | MSE@chr12@25213114-25213206;25225614-25225773;25227234-25227412@25209911-25245274 | below | 0.9091 | 1.0000 | 1.0000 | 0.0909 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 132 |
| AKT1 | SE | annotated | SE@chr14@104793127-104794261@104792722-104795484 | below | 0.2254 | 0.3161 | 1.0215 | 0.0907 | -2.55 | 0.5806 | 0.6744 | 0.7570 | 0.1764 | 132 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326483-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40265351-40266206 | below | 0.9095 | 1.0000 | 1.0000 | 0.0905 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 140 |
| KRAS | MSE | annotated | MSE@chr12@25213114-25215560;25225614-25225773;25227234-25227412@25209911-25245274 | below | 0.9101 | 1.0000 | 1.0000 | 0.0899 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 133 |
| AKT1 | THREE | unannotated | THREE@chr14@104792722-104795484@104792720-104795484 | below | 0.9116 | 1.0000 | 1.0000 | 0.0884 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 70 |
| TSC2 | AFE | annotated | AFE@chr16@2061437-2061871;2062008-2062497;2062600-2062972;2063053-2064272;2064427-2065519;2065635-2070456;2070578-2071510;2071616-2071784;2071934-2072241;2072363-2072849;2072983-2074200;2074389-2075799;2075892-2076068;2076170-2076491;2076585-2079032;2079196-2079276;2079428-2079557;2079669-2080165;2080377-2081595;2081798-2083695@2083254-2083695 | below | 0.9136 | 1.0000 | 1.0000 | 0.0864 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 142 |
| BRAF | SE | unannotated | SE@chr7@140471883-140474489@140459936-140479160 | below | 0.7724 | 0.8586 | 1.0848 | 0.0862 | -4.02 | 0.9434 | 1.0000 | 1.0000 | 0.0566 | 144 |
| FGFR1 | MSE | annotated | MSE@chr8@38424317-38424699;38426122-38426245@38421941-38427921 | below | 0.9138 | 1.0000 | 1.0000 | 0.0862 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 89 |
| BRAF | AFE | unannotated | AFE@chr7@140475278-140480322;140459936-140471883@140459936-140479160 | below | 0.7724 | 0.8584 | 1.0850 | 0.0861 | -4.02 | 0.9434 | 1.0000 | 1.0000 | 0.0566 | 144 |
| BRAF | AFE | unannotated | AFE@chr7@140475278-140504720;140459936-140471883@140459936-140479160 | below | 0.7724 | 0.8584 | 1.0850 | 0.0861 | -4.02 | 0.9434 | 1.0000 | 1.0000 | 0.0566 | 144 |
| BRAF | AFE | unannotated | AFE@chr7@140475278-140699094;140459936-140471883@140459936-140479160 | below | 0.7724 | 0.8584 | 1.0850 | 0.0861 | -4.02 | 0.9434 | 1.0000 | 1.0000 | 0.0566 | 144 |
| TSC2 | AFE | annotated | AFE@chr16@2048273-2048587;2048753-2050400;2050486-2053342;2053452-2054296;2054440-2055402;2055519-2056196;2056244-2056644;2056769-2057105;2057178-2058747;2058873-2060670;2060813-2061871;2062008-2062497;2062600-2062972;2063053-2064272;2064427-2065519;2065635-2070456;2070578-2071510;2071616-2071784;2071934-2072241;2072363-2072849;2072983-2074200;2074389-2075799;2075892-2076068;2076170-2076491;2076585-2079035;2079196-2079276;2079428-2079557;2079669-2080165;2080377-2081595;2081798-2083695@2083254-2083695 | below | 0.9142 | 1.0000 | 1.0000 | 0.0858 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 139 |
| AKT2 | AFE | unannotated | AFE@chr19@40347365-40348324;40341890-40343475;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40295341-40322028;40284808-40292593;40265351-40279107@40265351-40280782 | below | 0.9143 | 1.0000 | 1.0000 | 0.0857 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 137 |
| TSC2 | AFE | annotated | AFE@chr16@2048065-2050400;2050486-2053342;2053452-2054296;2054440-2055402;2055519-2056196;2056244-2056644;2056769-2057105;2057178-2058747;2058873-2060670;2060813-2061871;2062008-2062497;2062600-2062972;2063053-2064272;2064427-2065519;2065635-2070456;2070578-2071510;2071616-2071784;2071934-2072241;2072363-2072849;2072983-2074200;2074389-2075799;2075892-2076068;2076170-2076491;2076585-2079032;2079196-2079276;2079428-2079557;2079669-2080165;2080377-2081595;2081798-2083695@2083254-2083695 | below | 0.9148 | 1.0000 | 1.0000 | 0.0852 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 139 |
| PIK3R1 | FIVE | annotated | FIVE@chr5@68274013-68279602@68273482-68279602 | below | 0.9155 | 1.0000 | 1.0000 | 0.0845 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 137 |
| PIK3CD | SE | annotated | SE@chr1@9721444-9721587@9721248-9721761 | below | 0.8494 | 0.9327 | 1.0231 | 0.0832 | -5.73 | 0.9666 | 0.9790 | 0.9892 | 0.0226 | 144 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341786;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40265351-40266206 | below | 0.9174 | 1.0000 | 1.0000 | 0.0826 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 141 |
| PIK3R1 | SE | annotated | SE@chr5@68273939-68274013@68273482-68279602 | below | 0.9184 | 1.0000 | 1.0000 | 0.0816 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 137 |
| JAK3 | MSE | unannotated | MSE@chr19@17821317-17821575;17823636-17826910@17817059-17830108 | below | 0.7134 | 0.7945 | 1.1233 | 0.0811 | -3.01 | 0.9178 | 0.9608 | 1.0000 | 0.0822 | 142 |
| MTOR | SE | unannotated | SE@chr1@11082688-11082878@11081238-11087448 | below | 0.8686 | 0.9494 | 1.0225 | 0.0808 | -6.40 | 0.9768 | 0.9856 | 0.9951 | 0.0183 | 144 |
| HSP90AA1 | MSE | unannotated | MSE@chr14@102082111-102082444;102083034-102083302@102081821-102083546 | below | 0.9102 | 0.9907 | 1.0056 | 0.0805 | -23.92 | 0.9963 | 0.9990 | 1.0000 | 0.0037 | 144 |
| JAK1 | MSE | unannotated | MSE@chr1@64864787-64864972;64866866-64867208@64860262-64869311 | below | 0.9203 | 1.0000 | 1.0000 | 0.0797 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BRAF | SE | unannotated | SE@chr7@141010419-141010660@141006535-141014911 | below | 0.9034 | 0.9830 | 1.0102 | 0.0796 | -13.72 | 0.9932 | 0.9967 | 1.0000 | 0.0068 | 144 |
| JAK3 | MSE | unannotated | MSE@chr19@17820396-17820490;17821317-17821575;17823636-17826910@17817059-17830108 | below | 0.6512 | 0.7297 | 1.1622 | 0.0786 | -2.75 | 0.8919 | 0.9481 | 1.0000 | 0.1081 | 137 |
| KRAS | MSE | unannotated | MSE@chr12@25213114-25213153;25225614-25225773;25227234-25227412@25209911-25245274 | below | 0.9218 | 1.0000 | 1.0000 | 0.0782 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 133 |
| STAT2 | THREE | annotated | THREE@chr12@56355803-56356132@56355791-56356132 | below | 0.6316 | 0.7096 | 0.8981 | 0.0781 | -3.83 | 0.7803 | 0.8118 | 0.8274 | 0.0471 | 143 |
| JAK3 | SE | unannotated | SE@chr19@17821317-17826910@17817059-17830108 | below | 0.7794 | 0.8563 | 1.0862 | 0.0769 | -3.37 | 0.9425 | 0.9733 | 1.0000 | 0.0575 | 143 |
| JAK3 | ALE | unannotated | ALE@chr19@17802010-17826308;17826910-17830108@17817059-17830108 | below | 0.7794 | 0.8550 | 1.0870 | 0.0756 | -3.37 | 0.9420 | 0.9750 | 1.0000 | 0.0580 | 143 |
| JAK3 | SE | unannotated | SE@chr19@17823636-17826910@17817059-17830108 | below | 0.7794 | 0.8550 | 1.0870 | 0.0756 | -3.34 | 0.9420 | 0.9733 | 1.0000 | 0.0580 | 143 |
| HSP90B1 | SE | unannotated | SE@chr12@103932281-103932418@103931623-103932826 | below | 0.8388 | 0.9130 | 1.0522 | 0.0742 | -4.63 | 0.9652 | 1.0000 | 1.0000 | 0.0348 | 144 |
| PIK3CD | MSE | unannotated | MSE@chr1@9567284-9567361;9570258-9570358;9573346-9573412@9553805-9579954 | below | 0.9258 | 1.0000 | 1.0000 | 0.0742 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RAF1 | THREE | annotated | THREE@chr3@12600279-12600388@12600267-12600388 | below | 0.8449 | 0.9190 | 1.0486 | 0.0740 | -4.06 | 0.9676 | 0.9767 | 1.0000 | 0.0324 | 144 |
| HSP90B1 | SE | unannotated | SE@chr12@103932279-103932418@103931623-103932826 | below | 0.8408 | 0.9134 | 1.0520 | 0.0725 | -4.59 | 0.9653 | 1.0000 | 1.0000 | 0.0347 | 144 |
| CCND3 | THREE | annotated | THREE@chr6@41909522-41916785@41907287-41916785 | below | 0.6667 | 0.7391 | 1.0539 | 0.0724 | -2.94 | 0.8571 | 0.8980 | 0.9358 | 0.0787 | 143 |
| PIK3CG | SE | unannotated | SE@chr7@106867550-106869556@106865776-106872537 | below | 0.9278 | 1.0000 | 1.0000 | 0.0722 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 61 |
| PIK3CD | MSE | unannotated | MSE@chr1@9567284-9567361;9573346-9573412@9553805-9579954 | below | 0.9282 | 1.0000 | 1.0000 | 0.0718 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | FIVE | annotated | FIVE@chr1@9721587-9721761@9721248-9721761 | below | 0.8655 | 0.9363 | 1.0222 | 0.0708 | -5.34 | 0.9685 | 0.9800 | 0.9900 | 0.0215 | 144 |
| FGFR1 | MSE | annotated | MSE@chr8@38424509-38424699;38426122-38426245@38421941-38427921 | below | 0.9301 | 1.0000 | 1.0000 | 0.0699 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 105 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326483-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40265351-40280782 | below | 0.9306 | 1.0000 | 1.0000 | 0.0694 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 140 |
| KRAS | MSE | annotated | MSE@chr12@25225614-25225773;25227234-25227412@25209911-25245274 | below | 0.9313 | 1.0000 | 1.0000 | 0.0687 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| STAT1 | MSE | annotated | MSE@chr2@191010367-191010449;191013525-191013678@191010004-191014018 | below | 0.8723 | 0.9408 | 0.9992 | 0.0684 | -6.73 | 0.9627 | 0.9706 | 0.9773 | 0.0146 | 144 |
| VEGFA | FIVE | annotated | FIVE@chr6@43780803-43781956@43778918-43781956 | below | 0.0000 | 0.0676 | 0.3958 | 0.0676 | -2.80 | 0.1907 | 0.2295 | 0.2727 | 0.0821 | 144 |
| BRAF | THREE | annotated | THREE@chr7@140794467-140800362@140794415-140800362 | below | 0.8955 | 0.9625 | 1.0225 | 0.0670 | -6.97 | 0.9850 | 1.0000 | 1.0000 | 0.0150 | 143 |
| AURKB | SE | annotated | SE@chr17@8210177-8210225@8207840-8210530 | below | 0.5656 | 0.6325 | 0.8900 | 0.0669 | -3.06 | 0.7291 | 0.7623 | 0.7935 | 0.0644 | 144 |
| STAT1 | MSE | unannotated | MSE@chr2@191010367-191010449;191012908-191013678@191010004-191014018 | below | 0.8723 | 0.9390 | 0.9997 | 0.0666 | -6.43 | 0.9617 | 0.9700 | 0.9769 | 0.0152 | 144 |
| MAP2K1 | SE | annotated | SE@chr15@66484990-66485191@66481879-66487228 | below | 0.9255 | 0.9915 | 1.0051 | 0.0660 | -21.88 | 0.9966 | 1.0000 | 1.0000 | 0.0034 | 144 |
| RAF1 | SE | annotated | SE@chr3@12586275-12587637@12585253-12590798 | below | 0.9341 | 1.0000 | 1.0000 | 0.0659 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT3 | THREE | annotated | THREE@chr1@243505334-243512324@243499786-243512324 | below | 0.8333 | 0.8990 | 1.0606 | 0.0656 | -4.12 | 0.9596 | 1.0000 | 1.0000 | 0.0404 | 128 |
| MTOR | SE | annotated | SE@chr1@11247625-11247733@11243300-11247819 | below | 0.7333 | 0.7989 | 1.1207 | 0.0655 | -2.94 | 0.9195 | 0.9697 | 1.0000 | 0.0805 | 128 |
| PIK3CA | ALE | unannotated | ALE@chr3@179392104-179394889;179390138-179391981;179386629-179390004;179385721-179386433;179378814-179385569;179378443-179378585;179377448-179378341;179377168-179377344;179375341-179377042;179368103-179375220;179367592-179368036;179365225-179367439;179364405-179365118;179362482-179364297;179359002-179362358;179352035-179358840;179348963-179351900;179336443-179348845@179341586-179345352;179336443-179341489 | below | 0.9355 | 1.0000 | 1.0000 | 0.0645 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| CCND3 | SE | annotated | SE@chr6@41909345-41909522@41907287-41916785 | below | 0.5000 | 0.5637 | 1.0707 | 0.0637 | -2.54 | 0.7538 | 0.8214 | 0.8806 | 0.1267 | 132 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341786;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40265351-40280782 | below | 0.9368 | 1.0000 | 1.0000 | 0.0632 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 141 |
| PIK3R3 | SE | unannotated | SE@chr1@46066911-46067091@46066179-46077515 | below | 0.9375 | 1.0000 | 1.0000 | 0.0625 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 131 |
| PIK3CA | ALE | unannotated | ALE@chr3@179392104-179412767;179390138-179391981;179386629-179390004;179385721-179386433;179378814-179385569;179377448-179378341;179377168-179377344;179367592-179368036;179365225-179367439;179364405-179365118;179362482-179364297;179359002-179362358;179352035-179358840;179348963-179351900;179336443-179348845@179341586-179345352;179336443-179341489 | below | 0.9379 | 1.0000 | 1.0000 | 0.0621 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| TSC1 | SE | annotated | SE@chr9@132925587-132925739@132923492-132927201 | below | 0.7778 | 0.8387 | 1.0968 | 0.0609 | -2.93 | 0.9355 | 0.9669 | 1.0000 | 0.0645 | 136 |
| MAP2K2 | THREE | annotated | THREE@chr19@4099414-4101019@4099378-4101019 | below | 0.9169 | 0.9776 | 1.0057 | 0.0607 | -10.69 | 0.9882 | 0.9921 | 0.9952 | 0.0070 | 144 |
| PIK3CD | MSE | unannotated | MSE@chr1@9556182-9556257;9567284-9567361;9570258-9570358@9553805-9573346 | below | 0.9394 | 1.0000 | 1.0000 | 0.0606 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9573412-9579954@9553805-9579954 | below | 0.9401 | 1.0000 | 1.0000 | 0.0599 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| VEGFA | SE | annotated | SE@chr6@43780732-43780803@43778918-43781956 | below | 0.0000 | 0.0598 | 0.3326 | 0.0598 | -2.82 | 0.1621 | 0.1922 | 0.2303 | 0.0682 | 144 |
| STAT2 | SE | annotated | SE@chr12@56349163-56349261@56349059-56349426 | below | 0.9007 | 0.9593 | 1.0178 | 0.0586 | -5.99 | 0.9813 | 0.9884 | 0.9959 | 0.0146 | 144 |
| PIK3R2 | MSE | annotated | MSE@chr19@18161054-18161185;18161279-18161495@18160969-18161966 | below | 0.9419 | 1.0000 | 1.0000 | 0.0581 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 40 |
| PIK3CD | SE | unannotated | SE@chr1@9560971-9570358@9553805-9573346 | below | 0.9427 | 1.0000 | 1.0000 | 0.0573 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 141 |
| JAK3 | SE | annotated | SE@chr19@17839180-17839293@17838390-17839477 | below | 0.0000 | 0.0565 | 0.3504 | 0.0565 | -2.76 | 0.1667 | 0.2027 | 0.2401 | 0.0735 | 141 |
| MDM2 | SE | unannotated | SE@chr12@68721118-68721177@68719654-68721841 | below | 0.8846 | 0.9404 | 1.0212 | 0.0558 | -4.84 | 0.9707 | 0.9824 | 0.9909 | 0.0202 | 144 |
| HSP90B1 | SE | unannotated | SE@chr12@103932277-103932418@103931623-103932826 | below | 0.9048 | 0.9600 | 1.0240 | 0.0553 | -5.96 | 0.9840 | 1.0000 | 1.0000 | 0.0160 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9540037-9553626;9553805-9556182;9556257-9567284;9567361-9573346;9573412-9579954@9576590-9579954 | below | 0.9471 | 1.0000 | 1.0000 | 0.0529 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 132 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9567361-9573346@9553805-9573346 | below | 0.9484 | 1.0000 | 1.0000 | 0.0516 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 30 |
| JAK3 | FIVE | annotated | FIVE@chr19@17838390-17839180@17838390-17839477 | below | 0.0000 | 0.0516 | 0.3989 | 0.0516 | -2.52 | 0.1818 | 0.2185 | 0.2687 | 0.0868 | 141 |
| HDAC7 | ALE | unannotated | ALE@chr12@47782837-47782867;47783886-47784079@47783317-47784079 | below | 0.9489 | 1.0000 | 1.0000 | 0.0511 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 123 |
| STAT5A | MSE | annotated | MSE@chr17@42309047-42309098;42309377-42309484@42308333-42310507 | below | 0.8657 | 0.9164 | 1.0029 | 0.0507 | -4.41 | 0.9488 | 0.9611 | 0.9704 | 0.0216 | 144 |
| STAT5B | THREE | annotated | THREE@chr17@42207728-42210171@42207688-42210171 | below | 0.9495 | 1.0000 | 1.0000 | 0.0505 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RAF1 | MSE | annotated | MSE@chr3@12585681-12585781;12587591-12587637@12585253-12590798 | below | 0.9513 | 1.0000 | 1.0000 | 0.0487 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RAF1 | MSE | annotated | MSE@chr3@12585681-12585819;12587591-12587637@12585253-12590798 | below | 0.9513 | 1.0000 | 1.0000 | 0.0487 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| TSC1 | MSE | annotated | MSE@chr9@132914599-132914687;132921363-132921436@132912457-132921819 | below | 0.6842 | 0.7321 | 1.1607 | 0.0479 | -2.46 | 0.8929 | 0.9474 | 1.0000 | 0.1071 | 99 |
| STAT1 | SE | annotated | SE@chr2@191010367-191013678@191010004-191014018 | below | 0.9111 | 0.9587 | 1.0000 | 0.0475 | -6.64 | 0.9742 | 0.9798 | 0.9845 | 0.0103 | 144 |
| STAT1 | SE | unannotated | SE@chr2@191012908-191013678@191010004-191014018 | below | 0.9111 | 0.9579 | 1.0000 | 0.0468 | -6.47 | 0.9737 | 0.9793 | 0.9842 | 0.0105 | 144 |
| MDM2 | AFE | unannotated | AFE@chr12@68611043-68648699@68611104-68611413;68624873-68648699 | below | 0.8958 | 0.9414 | 1.0022 | 0.0456 | -5.08 | 0.9642 | 0.9730 | 0.9794 | 0.0152 | 144 |
| STAT1 | SE | unannotated | SE@chr2@191013525-191013674@191010004-191014018 | below | 0.9200 | 0.9648 | 1.0028 | 0.0448 | -6.75 | 0.9790 | 0.9841 | 0.9885 | 0.0095 | 144 |
| CDK4 | THREE | annotated | THREE@chr12@57751736-57752175@57751342-57752175 | below | 0.8904 | 0.9348 | 1.0181 | 0.0444 | -4.17 | 0.9660 | 0.9771 | 0.9868 | 0.0208 | 144 |
| PIK3C3 | MSE | unannotated | MSE@chr18@42040677-42040741;42043275-42043412@42038850-42043733 | below | 0.9559 | 1.0000 | 1.0000 | 0.0441 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| TSC1 | FIVE | annotated | FIVE@chr9@132923492-132925587@132923492-132927201 | below | 0.7692 | 0.8132 | 1.1121 | 0.0440 | -2.57 | 0.9253 | 0.9615 | 1.0000 | 0.0747 | 139 |
| MDM2 | AFE | annotated | AFE@chr12@68611043-68648699@68621491-68624671;68624873-68648699 | below | 0.8958 | 0.9397 | 1.0024 | 0.0439 | -4.93 | 0.9632 | 0.9730 | 0.9789 | 0.0157 | 144 |
| HSP90B1 | FIVE | unannotated | FIVE@chr12@103932418-103932826@103931623-103932826 | below | 0.9123 | 0.9555 | 1.0267 | 0.0431 | -4.92 | 0.9822 | 1.0000 | 1.0000 | 0.0178 | 144 |
| STAT5B | THREE | annotated | THREE@chr17@42207728-42210171@42207665-42210171 | below | 0.9400 | 0.9827 | 1.0104 | 0.0427 | -8.65 | 0.9931 | 1.0000 | 1.0000 | 0.0069 | 144 |
| AKT2 | FIVE | annotated | FIVE@chr19@40233951-40234449@40233951-40235101 | below | 0.4783 | 0.5183 | 1.1659 | 0.0401 | -2.30 | 0.7612 | 0.8504 | 0.9231 | 0.1619 | 66 |
| PIK3CA | MSE | unannotated | MSE@chr3@179324950-179324993;179327561-179327631@179323291-179328283 | below | 0.9604 | 1.0000 | 1.0000 | 0.0396 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 135 |
| CDK4 | SE | annotated | SE@chr12@57751500-57751659@57751342-57752175 | below | 0.8682 | 0.9071 | 1.0250 | 0.0390 | -3.35 | 0.9514 | 0.9668 | 0.9808 | 0.0295 | 144 |
| CDK4 | SE | annotated | SE@chr12@57751500-57751696@57751342-57752175 | below | 0.8682 | 0.9070 | 1.0252 | 0.0388 | -3.34 | 0.9513 | 0.9668 | 0.9808 | 0.0295 | 144 |
| CDK4 | SE | annotated | SE@chr12@57751500-57751752@57751342-57752175 | below | 0.8688 | 0.9075 | 1.0249 | 0.0387 | -3.34 | 0.9515 | 0.9668 | 0.9809 | 0.0294 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9540037-9553626;9553805-9560971;9570358-9573346;9573412-9579954@9576590-9579954 | below | 0.9625 | 1.0000 | 1.0000 | 0.0375 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| ROS1 | FIVE | annotated | FIVE@chr6@117567034-117569572@117567034-117570860 | below | 0.9167 | 0.9541 | 1.0275 | 0.0374 | -4.39 | 0.9816 | 0.9973 | 1.0000 | 0.0184 | 144 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9724421-9724804@9724405-9724804 | below | 0.9260 | 0.9634 | 1.0085 | 0.0374 | -5.39 | 0.9803 | 0.9867 | 0.9916 | 0.0113 | 144 |
| MAP2K2 | MSE | unannotated | MSE@chr19@4117419-4117629;4120130-4120249@4110655-4123784 | below | 0.9068 | 0.9434 | 1.0211 | 0.0366 | -3.94 | 0.9725 | 0.9833 | 0.9919 | 0.0194 | 144 |
| RAF1 | THREE | annotated | THREE@chr3@12587637-12590798@12585253-12590798 | below | 0.9651 | 1.0000 | 1.0000 | 0.0349 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RAF1 | MSE | annotated | MSE@chr3@12585681-12585799;12587591-12587637@12585253-12590798 | below | 0.9665 | 1.0000 | 1.0000 | 0.0335 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RAF1 | SE | annotated | SE@chr3@12585681-12587637@12585253-12590798 | below | 0.9670 | 1.0000 | 1.0000 | 0.0330 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| ERBB3 | SE | unannotated | SE@chr12@56143228-56143333@56143148-56143580 | below | 0.9672 | 1.0000 | 1.0000 | 0.0328 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CA | SE | unannotated | SE@chr3@179325042-179325322@179323291-179328283 | below | 0.9674 | 1.0000 | 1.0000 | 0.0326 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 40 |
| HDAC7 | SE | annotated | SE@chr12@47802224-47802274@47798972-47820554 | below | 0.9683 | 1.0000 | 1.0000 | 0.0317 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 30 |
| AKT1 | MSE | unannotated | MSE@chr14@104793127-104793210;104794119-104794716@104792722-104795484 | below | 0.1501 | 0.1816 | 0.9780 | 0.0315 | -2.18 | 0.4803 | 0.5846 | 0.6794 | 0.1991 | 119 |
| AKT1 | MSE | annotated | MSE@chr14@104793127-104793210;104794119-104794261@104792722-104795484 | below | 0.1625 | 0.1930 | 0.9751 | 0.0305 | -2.16 | 0.4863 | 0.5844 | 0.6818 | 0.1955 | 120 |
| FGFR1 | SE | annotated | SE@chr8@38426122-38426245@38424699-38427921 | below | 0.9695 | 1.0000 | 1.0000 | 0.0305 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 105 |
| PIK3CD | AFE | unannotated | AFE@chr1@9539747-9550187;9550246-9553626;9553805-9567284;9567361-9573346;9573412-9579954@9576590-9579954 | below | 0.9698 | 1.0000 | 1.0000 | 0.0302 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9539747-9550187;9550247-9553626;9553805-9567284;9567361-9573346;9573412-9579954@9576590-9579954 | below | 0.9698 | 1.0000 | 1.0000 | 0.0302 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| CDK4 | SE | annotated | SE@chr12@57751500-57751736@57751342-57752175 | below | 0.9141 | 0.9443 | 1.0152 | 0.0301 | -3.74 | 0.9709 | 0.9804 | 0.9886 | 0.0177 | 144 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9570358-9573346@9553805-9573346 | below | 0.9705 | 1.0000 | 1.0000 | 0.0295 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BRAF | SE | unannotated | SE@chr7@140471883-140472011@140459936-140479160 | below | 0.8739 | 0.9028 | 1.0583 | 0.0289 | -3.24 | 0.9611 | 1.0000 | 1.0000 | 0.0389 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9539747-9550187;9550247-9553626;9553805-9567284;9567361-9570258;9570358-9573346;9573412-9579954@9576590-9579954 | below | 0.9718 | 1.0000 | 1.0000 | 0.0282 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| HSP90AA1 | SE | unannotated | SE@chr14@102082111-102082444@102081821-102083034 | below | 0.9661 | 0.9933 | 1.0010 | 0.0272 | -16.35 | 0.9962 | 0.9974 | 0.9981 | 0.0019 | 144 |
| ERBB3 | FIVE | unannotated | FIVE@chr12@56143333-56143580@56143148-56143580 | below | 0.9737 | 1.0000 | 1.0000 | 0.0263 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| STAT1 | SE | annotated | SE@chr2@191013525-191013678@191010004-191014018 | below | 0.9560 | 0.9812 | 1.0003 | 0.0252 | -7.31 | 0.9884 | 0.9908 | 0.9931 | 0.0048 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9540392-9553626;9553805-9567284;9567361-9573346;9573412-9579954@9576590-9579954 | below | 0.9757 | 1.0000 | 1.0000 | 0.0243 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9540550-9553626;9553805-9567284;9567361-9573346;9573412-9579954@9576590-9579954 | below | 0.9757 | 1.0000 | 1.0000 | 0.0243 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| FGFR1 | AFE | annotated | AFE@chr8@38457534-38467981@38457534-38466542 | below | 0.9758 | 1.0000 | 1.0000 | 0.0242 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 64 |
| BRAF | SE | unannotated | SE@chr7@140850111-140850212@140834872-140924566 | below | 0.9758 | 1.0000 | 1.0000 | 0.0242 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 139 |
| MTOR | SE | unannotated | SE@chr1@11256933-11257165@11256192-11258485 | below | 0.8049 | 0.8290 | 1.1026 | 0.0241 | -2.56 | 0.9316 | 0.9799 | 1.0000 | 0.0684 | 126 |
| BTK | SE | annotated | SE@chrX@101356052-101356268@101353988-101356784 | below | 0.9759 | 1.0000 | 1.0000 | 0.0241 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9539632-9539706;9539747-9553626;9553805-9567284;9567361-9570258;9570358-9573346;9573412-9579954@9576590-9579954 | below | 0.9759 | 1.0000 | 1.0000 | 0.0241 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9539659-9539684;9539747-9553626;9553805-9567284;9567361-9570258;9570358-9573346;9573412-9579954@9576590-9579954 | below | 0.9759 | 1.0000 | 1.0000 | 0.0241 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CA | MSE | unannotated | MSE@chr3@179325046-179325322;179327561-179327631@179323291-179328283 | below | 0.9762 | 1.0000 | 1.0000 | 0.0238 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| STAT1 | FIVE | annotated | FIVE@chr2@191010004-191013525@191010004-191014018 | below | 0.9583 | 0.9821 | 1.0015 | 0.0238 | -6.96 | 0.9894 | 0.9920 | 0.9942 | 0.0048 | 144 |
| PIK3CA | MSE | unannotated | MSE@chr3@179324950-179325322;179327561-179327631@179323291-179328283 | below | 0.9763 | 1.0000 | 1.0000 | 0.0237 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| WEE1 | THREE | annotated | THREE@chr11@9585527-9586449@9585527-9586498 | below | 0.8889 | 0.9125 | 1.0188 | 0.0237 | -3.02 | 0.9524 | 0.9690 | 0.9789 | 0.0266 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9540037-9553626;9553805-9567284;9567361-9570258;9570358-9573346;9573412-9579954@9576590-9579954 | below | 0.9764 | 1.0000 | 1.0000 | 0.0236 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9540219-9553626;9553805-9567284;9567361-9570258;9570358-9573346;9573412-9579954@9576590-9579954 | below | 0.9764 | 1.0000 | 1.0000 | 0.0236 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9540332-9553626;9553805-9567284;9567361-9570258;9570358-9573346;9573412-9579954@9576590-9579954 | below | 0.9764 | 1.0000 | 1.0000 | 0.0236 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9540392-9553626;9553805-9567284;9567361-9570258;9570358-9573346;9573412-9579954@9576590-9579954 | below | 0.9764 | 1.0000 | 1.0000 | 0.0236 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9540550-9553626;9553805-9567284;9567361-9570258;9570358-9573346;9573412-9579954@9576590-9579954 | below | 0.9764 | 1.0000 | 1.0000 | 0.0236 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | MSE | unannotated | MSE@chr1@9567284-9567361;9570258-9570358@9553805-9573346 | below | 0.9764 | 1.0000 | 1.0000 | 0.0236 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BTK | SE | annotated | SE@chrX@101354570-101354694@101353988-101356052 | below | 0.9484 | 0.9720 | 1.0168 | 0.0236 | -4.06 | 0.9888 | 0.9939 | 1.0000 | 0.0112 | 144 |
| PIK3CD | SE | unannotated | SE@chr1@9567284-9567361@9553805-9573346 | below | 0.9766 | 1.0000 | 1.0000 | 0.0234 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BTK | SE | annotated | SE@chrX@101354630-101354694@101353988-101356784 | below | 0.9774 | 1.0000 | 1.0000 | 0.0226 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| TSC1 | FIVE | annotated | FIVE@chr9@132900837-132901589@132900837-132901631 | below | 0.7895 | 0.8112 | 1.0526 | 0.0218 | -2.35 | 0.9017 | 0.9314 | 0.9621 | 0.0603 | 142 |
| BTK | ALE | unannotated | ALE@chrX@101325760-101345994;101346660-101348533@101344441-101347375;101348401-101348533 | below | 0.8065 | 0.8279 | 1.0220 | 0.0214 | -2.48 | 0.9007 | 0.9269 | 0.9492 | 0.0485 | 144 |
| FGFR1 | AFE | unannotated | AFE@chr8@38463150-38507776;38428435-38457356@38457534-38467981;38428435-38429682 | below | 0.2384 | 0.2592 | 0.6805 | 0.0208 | -2.39 | 0.4172 | 0.4902 | 0.5225 | 0.1053 | 63 |
| STAT1 | SE | annotated | SE@chr2@190979772-190979866@190979001-190980620 | below | 0.9735 | 0.9940 | 1.0027 | 0.0205 | -11.35 | 0.9973 | 0.9982 | 0.9995 | 0.0022 | 144 |
| AKT2 | AFE | annotated | AFE@chr19@40265351-40285181@40265351-40266206 | below | 0.9797 | 1.0000 | 1.0000 | 0.0203 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3C3 | SE | unannotated | SE@chr18@42040677-42040741@42038850-42043733 | below | 0.9804 | 1.0000 | 1.0000 | 0.0196 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| MAP2K2 | MSE | unannotated | MSE@chr19@4097279-4097343;4099134-4099414;4099574-4099851;4099990-4100648@4095449-4101019 | below | 0.8534 | 0.8728 | 1.0104 | 0.0194 | -2.60 | 0.9244 | 0.9429 | 0.9588 | 0.0344 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9688131;9688313-9691467;9691571-9710105;9710280-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9806 | 1.0000 | 1.0000 | 0.0194 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| PIK3CD | AFE | unannotated | AFE@chr1@9630224-9664596;9664758-9691467;9691571-9710105;9715769-9715849;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9807 | 1.0000 | 1.0000 | 0.0193 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| STAT3 | MSE | annotated | MSE@chr17@42324711-42324825;42324963-42325061@42323625-42326116 | below | 0.9706 | 0.9899 | 1.0061 | 0.0193 | -7.26 | 0.9960 | 1.0000 | 1.0000 | 0.0040 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9664596;9664758-9691467;9691571-9710105;9710280-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9808 | 1.0000 | 1.0000 | 0.0192 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9664596;9664758-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9717046;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9810 | 1.0000 | 1.0000 | 0.0190 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9672109;9672722-9687338;9710280-9710424;9710596-9715541;9715769-9715849;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9815 | 1.0000 | 1.0000 | 0.0185 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9710105;9710280-9710424;9710596-9715541;9715769-9715849;9716241-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9816 | 1.0000 | 1.0000 | 0.0184 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| AKT2 | SE | annotated | SE@chr19@40236238-40236385@40236104-40237969 | below | 0.9286 | 0.9468 | 1.0134 | 0.0182 | -3.04 | 0.9718 | 0.9792 | 0.9884 | 0.0167 | 144 |
| TSC1 | SE | annotated | SE@chr9@132921363-132921436@132912457-132921819 | below | 0.8992 | 0.9172 | 1.0497 | 0.0181 | -3.05 | 0.9669 | 1.0000 | 1.0000 | 0.0331 | 142 |
| ERBB3 | SE | unannotated | SE@chr12@56106990-56107095@56106716-56107187 | below | 0.9819 | 1.0000 | 1.0000 | 0.0181 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| STAT1 | AFE | annotated | AFE@chr2@191013678-191014018;191010004-191013525;190977025-191009876@190979866-190980155;190979001-190979772;190977025-190978856 | below | 0.3321 | 0.3501 | 0.5032 | 0.0180 | -2.46 | 0.4075 | 0.4263 | 0.4458 | 0.0383 | 144 |
| BRAF | SE | unannotated | SE@chr7@141014551-141014646@141010660-141014911 | below | 0.0392 | 0.0571 | 0.1843 | 0.0178 | -2.54 | 0.1048 | 0.1198 | 0.1366 | 0.0318 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9659795;9659893-9664596;9664758-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9822 | 1.0000 | 1.0000 | 0.0178 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9663332;9663544-9664596;9664758-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9822 | 1.0000 | 1.0000 | 0.0178 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| KRAS | ALE | unannotated | ALE@chr12@25209911-25225614;25225773-25245274@25229878-25230551;25231221-25232749;25239617-25245274 | below | 0.9823 | 1.0000 | 1.0000 | 0.0177 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 141 |
| PIK3CD | AFE | unannotated | AFE@chr1@9689721-9691467;9691571-9710105;9710280-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9824 | 1.0000 | 1.0000 | 0.0176 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| CDK2 | MSE | annotated | MSE@chr12@55969475-55969576;55970598-55970741@55968948-55971044 | below | 0.8154 | 0.8328 | 1.0090 | 0.0174 | -2.39 | 0.8989 | 0.9209 | 0.9429 | 0.0441 | 144 |
| PIK3CA | MSE | unannotated | MSE@chr3@179325042-179325322;179327561-179327631@179323291-179328283 | below | 0.9828 | 1.0000 | 1.0000 | 0.0172 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT1 | MSE | unannotated | MSE@chr14@104793127-104793304;104793682-104794716@104792722-104795484 | below | 0.1501 | 0.1670 | 0.9828 | 0.0169 | -2.14 | 0.4730 | 0.5862 | 0.6769 | 0.2040 | 117 |
| PIK3CA | SE | unannotated | SE@chr3@179325042-179327631@179323291-179328283 | below | 0.9832 | 1.0000 | 1.0000 | 0.0168 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | annotated | AFE@chr1@9629915-9630138;9630224-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9832 | 1.0000 | 1.0000 | 0.0168 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BTK | MSE | annotated | MSE@chrX@101354570-101354694;101356052-101356268@101353988-101356784 | below | 0.9833 | 1.0000 | 1.0000 | 0.0167 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9717046;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9834 | 1.0000 | 1.0000 | 0.0166 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| AKT2 | AFE | unannotated | AFE@chr19@40257054-40285181@40271172-40279107;40270776-40271080;40257054-40265222 | below | 0.0243 | 0.0406 | 0.2947 | 0.0163 | -2.30 | 0.1359 | 0.1701 | 0.1994 | 0.0635 | 144 |
| PIK3CD | AFE | annotated | AFE@chr1@9629915-9630138;9630224-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9838 | 1.0000 | 1.0000 | 0.0162 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9629995-9630138;9630224-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9838 | 1.0000 | 1.0000 | 0.0162 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9687673-9688131;9688313-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9838 | 1.0000 | 1.0000 | 0.0162 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9688131;9688313-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9838 | 1.0000 | 1.0000 | 0.0162 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9659795;9659893-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9838 | 1.0000 | 1.0000 | 0.0162 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | annotated | AFE@chr1@9651802-9710424;9710596-9715541;9715769-9715849;9716241-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9839 | 1.0000 | 1.0000 | 0.0161 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | annotated | AFE@chr1@9651802-9664596;9664758-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9839 | 1.0000 | 1.0000 | 0.0161 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BTK | MSE | annotated | MSE@chrX@101354630-101354694;101356052-101356349@101353988-101356784 | below | 0.9840 | 1.0000 | 1.0000 | 0.0160 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9664596;9664758-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9841 | 1.0000 | 1.0000 | 0.0159 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9710105;9710280-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9842 | 1.0000 | 1.0000 | 0.0158 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BRAF | SE | unannotated | SE@chr7@140455857-140455900@140455233-140456652 | below | 0.9668 | 0.9824 | 1.0106 | 0.0156 | -4.71 | 0.9930 | 1.0000 | 1.0000 | 0.0070 | 144 |
| AKT2 | AFE | annotated | AFE@chr19@40265351-40285181@40265351-40280782 | below | 0.9847 | 1.0000 | 1.0000 | 0.0153 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3C3 | THREE | unannotated | THREE@chr18@42038850-42040677@42038850-42043733 | below | 0.9848 | 1.0000 | 1.0000 | 0.0152 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BTK | FIVE | annotated | FIVE@chrX@101353988-101354630@101353988-101356052 | below | 0.9700 | 0.9851 | 1.0089 | 0.0151 | -4.45 | 0.9940 | 0.9966 | 1.0000 | 0.0060 | 144 |
| BTK | MSE | annotated | MSE@chrX@101358617-101358696;101359293-101359347@101358437-101360088 | below | 0.9850 | 1.0000 | 1.0000 | 0.0150 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT1 | MSE | unannotated | MSE@chr14@104793127-104793304;104794144-104794261@104792722-104795484 | below | 0.1625 | 0.1773 | 0.9845 | 0.0148 | -2.07 | 0.4800 | 0.5806 | 0.6818 | 0.2018 | 117 |
| BRAF | SE | annotated | SE@chr7@140734617-140734770@140726516-140739812 | below | 0.5050 | 0.5197 | 0.9950 | 0.0147 | -2.13 | 0.6979 | 0.7582 | 0.8168 | 0.1188 | 143 |
| STAT2 | FIVE | annotated | FIVE@chr12@56283857-56285916@56283857-56286595 | below | 0.9853 | 1.0000 | 1.0000 | 0.0147 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | annotated | AFE@chr1@9689721-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9855 | 1.0000 | 1.0000 | 0.0145 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| MAP2K2 | MSE | annotated | MSE@chr19@4097279-4097343;4098390-4099414@4095449-4101019 | below | 0.9423 | 0.9566 | 1.0030 | 0.0143 | -3.26 | 0.9740 | 0.9801 | 0.9856 | 0.0116 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9629667-9630138;9651802-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9857 | 1.0000 | 1.0000 | 0.0143 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| MAP2K2 | MSE | unannotated | MSE@chr19@4097279-4097343;4099134-4099414@4095449-4101019 | below | 0.9423 | 0.9565 | 1.0031 | 0.0142 | -3.25 | 0.9740 | 0.9802 | 0.9856 | 0.0116 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9712098-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9860 | 1.0000 | 1.0000 | 0.0140 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | annotated | AFE@chr1@9651802-9710424;9710596-9715541;9715769-9715849;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9861 | 1.0000 | 1.0000 | 0.0139 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT1 | THREE | unannotated | THREE@chr14@104792722-104793127@104792720-104793127 | below | 0.9861 | 1.0000 | 1.0000 | 0.0139 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| STAT1 | SE | annotated | SE@chr2@190998217-190998308@190998007-190999626 | below | 0.9683 | 0.9821 | 1.0001 | 0.0138 | -5.02 | 0.9888 | 0.9909 | 0.9934 | 0.0045 | 144 |
| PIK3CD | AFE | annotated | AFE@chr1@9651802-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9862 | 1.0000 | 1.0000 | 0.0138 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BTK | SE | annotated | SE@chrX@101354630-101354694@101353988-101356052 | below | 0.9719 | 0.9852 | 1.0089 | 0.0133 | -4.21 | 0.9941 | 0.9968 | 1.0000 | 0.0059 | 144 |
| MAP2K2 | SE | unannotated | SE@chr19@4117419-4117629@4110655-4123784 | below | 0.9641 | 0.9769 | 1.0089 | 0.0129 | -3.67 | 0.9889 | 0.9934 | 0.9969 | 0.0080 | 144 |
| AKT1 | MSE | unannotated | MSE@chr14@104793127-104793210;104793682-104794261@104792722-104795484 | below | 0.1625 | 0.1752 | 0.9822 | 0.0127 | -2.09 | 0.4778 | 0.5834 | 0.6795 | 0.2017 | 118 |
| BTK | THREE | annotated | THREE@chrX@101356268-101356784@101353988-101356784 | below | 0.9874 | 1.0000 | 1.0000 | 0.0126 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| HDAC7 | THREE | annotated | THREE@chr12@47797499-47798108@47797427-47798108 | below | 0.9023 | 0.9145 | 1.0513 | 0.0121 | -2.51 | 0.9658 | 0.9881 | 1.0000 | 0.0342 | 131 |
| BTK | SE | annotated | SE@chrX@101354630-101356268@101353988-101356784 | below | 0.9880 | 1.0000 | 1.0000 | 0.0120 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| VEGFA | SE | annotated | SE@chr6@43780732-43780854@43778918-43781956 | below | 0.0000 | 0.0119 | 0.1577 | 0.0119 | -2.31 | 0.0666 | 0.0842 | 0.1030 | 0.0365 | 144 |
| BTK | MSE | annotated | MSE@chrX@101354630-101354694;101356052-101356268@101353988-101356784 | below | 0.9887 | 1.0000 | 1.0000 | 0.0113 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| STAT1 | AFE | annotated | AFE@chr2@191013678-191014018;191010004-191013525;190977025-191009876@190979866-190980155;190979106-190979772;190977025-190978856 | below | 0.4677 | 0.4790 | 0.6368 | 0.0112 | -2.36 | 0.5382 | 0.5610 | 0.5776 | 0.0394 | 144 |
| AKT1 | MSE | unannotated | MSE@chr14@104793127-104793304;104794119-104794261@104792722-104795484 | below | 0.1711 | 0.1821 | 0.9764 | 0.0110 | -2.09 | 0.4800 | 0.5862 | 0.6786 | 0.1986 | 121 |
| PIK3CD | THREE | unannotated | THREE@chr1@9722356-9722528@9722356-9722557 | below | 0.9759 | 0.9867 | 1.0080 | 0.0108 | -4.52 | 0.9947 | 1.0000 | 1.0000 | 0.0053 | 144 |
| BRAF | THREE | annotated | THREE@chr7@140834872-140850111@140834703-140850111 | below | 0.9899 | 1.0000 | 1.0000 | 0.0101 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| AKT2 | THREE | annotated | THREE@chr19@40236385-40237969@40236104-40237969 | below | 0.9630 | 0.9729 | 1.0069 | 0.0100 | -3.12 | 0.9857 | 0.9895 | 0.9942 | 0.0085 | 144 |
| STAT3 | MSE | annotated | MSE@chr17@42324711-42324846;42324963-42325061@42323625-42326116 | below | 0.9837 | 0.9936 | 1.0039 | 0.0099 | -6.32 | 0.9974 | 1.0000 | 1.0000 | 0.0026 | 144 |
| MAP2K2 | SE | annotated | SE@chr19@4097279-4097343@4095449-4101019 | below | 0.9362 | 0.9460 | 1.0050 | 0.0098 | -2.71 | 0.9681 | 0.9761 | 0.9829 | 0.0147 | 144 |
| BRAF | THREE | unannotated | THREE@chr7@140455900-140456652@140455233-140456652 | below | 0.9814 | 0.9910 | 1.0054 | 0.0096 | -5.17 | 0.9964 | 1.0000 | 1.0000 | 0.0036 | 144 |
| MAP2K2 | MSE | unannotated | MSE@chr19@4097279-4097343;4099134-4099378@4095449-4101019 | below | 0.9115 | 0.9207 | 1.0072 | 0.0092 | -2.46 | 0.9532 | 0.9646 | 0.9748 | 0.0216 | 144 |
| MAP2K2 | MSE | annotated | MSE@chr19@4097279-4097343;4098390-4099378@4095449-4101019 | below | 0.9114 | 0.9204 | 1.0072 | 0.0089 | -2.45 | 0.9529 | 0.9646 | 0.9746 | 0.0217 | 144 |
| CDK4 | MSE | annotated | MSE@chr12@57750442-57750563;57750923-57751090;57751207-57751342;57751500-57751736@57749504-57752175 | below | 0.9912 | 1.0000 | 1.0000 | 0.0088 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| KRAS | ALE | unannotated | ALE@chr12@25209911-25225614;25225773-25227234;25227412-25228775;25228891-25245274@25229878-25230551;25231221-25232749;25239617-25245274 | below | 0.9914 | 1.0000 | 1.0000 | 0.0086 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 141 |
| KRAS | ALE | unannotated | ALE@chr12@25209911-25225614;25225773-25227234;25227412-25230483;25230621-25245274@25229878-25230551;25231221-25232749;25239617-25245274 | below | 0.9914 | 1.0000 | 1.0000 | 0.0086 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 141 |
| CDK2 | SE | annotated | SE@chr12@55969475-55969576@55968948-55971044 | below | 0.9306 | 0.9390 | 1.0053 | 0.0084 | -2.56 | 0.9639 | 0.9731 | 0.9804 | 0.0166 | 144 |
| STAT1 | SE | unannotated | SE@chr2@190946502-190970717@190945657-190974830 | below | 0.9880 | 0.9964 | 1.0022 | 0.0084 | -8.26 | 0.9985 | 1.0000 | 1.0000 | 0.0015 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9688131;9688313-9691467;9691571-9710424@9689725-9689894;9693571-9710424 | below | 0.9082 | 0.9157 | 1.0506 | 0.0076 | -2.29 | 0.9663 | 0.9852 | 1.0000 | 0.0337 | 135 |
| AKT1 | MSE | unannotated | MSE@chr14@104793127-104793210;104794144-104794261@104792722-104795484 | below | 0.1625 | 0.1699 | 0.9889 | 0.0074 | -2.04 | 0.4771 | 0.5806 | 0.6818 | 0.2048 | 117 |
| BRAF | SE | unannotated | SE@chr7@140455790-140455900@140455233-140456652 | below | 0.9832 | 0.9900 | 1.0060 | 0.0069 | -4.23 | 0.9960 | 1.0000 | 1.0000 | 0.0040 | 144 |
| KRAS | ALE | unannotated | ALE@chr12@25209911-25213114;25213153-25225614;25225773-25227234;25243398-25245274@25229878-25230551;25231221-25232749;25239617-25245274 | below | 0.9931 | 1.0000 | 1.0000 | 0.0069 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 66 |
| VEGFA | SE | annotated | SE@chr6@43780732-43780785@43778918-43781956 | below | 0.0000 | 0.0068 | 0.2045 | 0.0068 | -2.11 | 0.0810 | 0.1044 | 0.1304 | 0.0494 | 144 |
| KRAS | ALE | unannotated | ALE@chr12@25209911-25213114;25213206-25215437;25215560-25225614;25225773-25227234;25227412-25245274@25229878-25230551;25231221-25232749;25239617-25245274 | below | 0.9932 | 1.0000 | 1.0000 | 0.0068 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 126 |
| KRAS | ALE | unannotated | ALE@chr12@25209911-25225614;25225773-25227234;25227337-25245274@25229878-25230551;25231221-25232749;25239617-25245274 | below | 0.9935 | 1.0000 | 1.0000 | 0.0065 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 142 |
| KRAS | ALE | unannotated | ALE@chr12@25209911-25225614;25225773-25227234;25240639-25245274@25229878-25230551;25231221-25232749;25239617-25245274 | below | 0.9935 | 1.0000 | 1.0000 | 0.0065 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 142 |
| CDK4 | MSE | annotated | MSE@chr12@57750656-57750671;57751297-57751342;57751500-57751736@57749504-57752175 | below | 0.9937 | 1.0000 | 1.0000 | 0.0063 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| KRAS | ALE | unannotated | ALE@chr12@25209911-25215437;25215560-25225614;25225773-25227234;25227412-25245274@25229878-25230551;25231221-25232749;25239617-25245274 | below | 0.9939 | 1.0000 | 1.0000 | 0.0061 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 135 |
| BTK | MSE | annotated | MSE@chrX@101354630-101354694;101356784-101356914@101353988-101357509 | below | 0.9942 | 1.0000 | 1.0000 | 0.0058 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| KRAS | ALE | unannotated | ALE@chr12@25209911-25213114;25213206-25225614;25225773-25227234;25227412-25245274@25229878-25230551;25231221-25232749;25239617-25245274 | below | 0.9945 | 1.0000 | 1.0000 | 0.0055 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 132 |
| MAP2K2 | MSE | annotated | MSE@chr19@4097279-4097343;4099201-4099414@4095449-4101019 | below | 0.9634 | 0.9687 | 1.0021 | 0.0053 | -2.71 | 0.9812 | 0.9860 | 0.9896 | 0.0084 | 144 |
| FGFR1 | SE | unannotated | SE@chr8@38338536-38338607@38337467-38347497 | below | 0.9947 | 1.0000 | 1.0000 | 0.0053 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| CDK4 | MSE | annotated | MSE@chr12@57750656-57750765;57750923-57751090;57751500-57751736@57749504-57752175 | below | 0.9947 | 1.0000 | 1.0000 | 0.0053 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9629995-9630138;9630224-9691467;9691571-9710424@9689725-9689894;9693571-9710424 | below | 0.9059 | 0.9109 | 1.0534 | 0.0050 | -2.20 | 0.9644 | 0.9844 | 1.0000 | 0.0356 | 135 |
| KRAS | ALE | unannotated | ALE@chr12@25209911-25213114;25213153-25225614;25225773-25227234;25227412-25245274@25229878-25230551;25231221-25232749;25239617-25245274 | below | 0.9953 | 1.0000 | 1.0000 | 0.0047 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 133 |
| HSP90AA1 | SE | annotated | SE@chr14@102085965-102086124@102085431-102086217 | below | 0.9954 | 1.0000 | 1.0000 | 0.0046 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| HSP90AA1 | SE | unannotated | SE@chr14@102086108-102086124@102085431-102086217 | below | 0.9954 | 1.0000 | 1.0000 | 0.0046 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| CDK4 | MSE | annotated | MSE@chr12@57750656-57750765;57750923-57751090;57751207-57751342;57751500-57751659@57749504-57752175 | below | 0.9954 | 1.0000 | 1.0000 | 0.0046 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BRAF | FIVE | annotated | FIVE@chr7@140455233-140455790@140455233-140455857 | below | 0.9209 | 0.9253 | 1.0180 | 0.0045 | -2.28 | 0.9601 | 0.9738 | 0.9833 | 0.0232 | 144 |
| CDK4 | MSE | annotated | MSE@chr12@57750656-57750765;57750923-57751090;57751207-57751342@57749504-57752175 | below | 0.9957 | 1.0000 | 1.0000 | 0.0043 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT2 | SE | annotated | SE@chr19@40236257-40236385@40236104-40237969 | below | 0.9679 | 0.9722 | 1.0071 | 0.0043 | -2.42 | 0.9853 | 0.9890 | 0.9940 | 0.0087 | 144 |
| FGFR1 | THREE | unannotated | THREE@chr8@38338607-38347497@38337467-38347497 | below | 0.9958 | 1.0000 | 1.0000 | 0.0042 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| CDK4 | MSE | annotated | MSE@chr12@57750656-57750765;57750923-57751090;57751207-57751342;57751500-57751736@57749504-57752175 | below | 0.9959 | 1.0000 | 1.0000 | 0.0041 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| KRAS | ALE | unannotated | ALE@chr12@25209911-25225614;25225773-25227234;25227412-25245274@25229878-25230551;25231221-25232749;25239617-25245274 | below | 0.9959 | 1.0000 | 1.0000 | 0.0041 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | AFE | unannotated | AFE@chr1@9629915-9630138;9630224-9691467;9691571-9710424@9689725-9689894;9693571-9710424 | below | 0.9059 | 0.9091 | 1.0546 | 0.0031 | -2.15 | 0.9636 | 0.9841 | 1.0000 | 0.0364 | 135 |
| AURKB | SE | annotated | SE@chr17@8206750-8206934@8206639-8207318 | below | 0.9331 | 0.9361 | 1.0190 | 0.0030 | -2.13 | 0.9672 | 0.9773 | 0.9879 | 0.0207 | 144 |
| BTK | SE | annotated | SE@chrX@101356784-101356955@101353988-101357509 | below | 0.9971 | 1.0000 | 1.0000 | 0.0029 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| MS4A1 | THREE | annotated | THREE@chr11@60455945-60462185@60455945-60462359 | below | 0.0000 | 0.0029 | 0.1149 | 0.0029 | -2.13 | 0.0449 | 0.0597 | 0.0729 | 0.0280 | 144 |
| HSP90AA1 | FIVE | unannotated | FIVE@chr14@102085431-102085758@102085431-102086108 | below | 0.9974 | 1.0000 | 1.0000 | 0.0026 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BTK | MSE | annotated | MSE@chrX@101356052-101356268;101356784-101356955@101353988-101357509 | below | 0.9974 | 1.0000 | 1.0000 | 0.0026 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BTK | MSE | annotated | MSE@chrX@101354630-101354694;101356784-101356955@101353988-101357509 | below | 0.9975 | 1.0000 | 1.0000 | 0.0025 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BTK | MSE | annotated | MSE@chrX@101354570-101354694;101356052-101356268;101356784-101356955@101353988-101357509 | below | 0.9977 | 1.0000 | 1.0000 | 0.0023 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BTK | MSE | annotated | MSE@chrX@101354630-101354694;101356052-101356349;101356784-101356955@101353988-101357509 | below | 0.9978 | 1.0000 | 1.0000 | 0.0022 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| HSP90AA1 | SE | annotated | SE@chr14@102085758-102086124@102085431-102086217 | below | 0.9979 | 1.0000 | 1.0000 | 0.0021 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| STAT1 | ALE | unannotated | ALE@chr2@190969749-190998217@190971240-190972988;190975887-190976840;190977025-190978856;190979001-190980620;190980669-190982383;190982518-190983642;190983740-190984310;190984393-190985619;190985660-190986854;190986947-190987039;190987068-190989615;190989674-190991228;190991320-190995061;190995219-190997856;190998007-190998217 | below | 0.0000 | 0.0020 | 0.0562 | 0.0020 | -2.14 | 0.0223 | 0.0290 | 0.0359 | 0.0136 | 144 |
| MAP2K2 | MSE | unannotated | MSE@chr19@4097279-4097343;4099201-4099783@4095449-4101019 | below | 0.9516 | 0.9535 | 1.0038 | 0.0019 | -2.20 | 0.9724 | 0.9793 | 0.9849 | 0.0126 | 144 |
| BTK | MSE | annotated | MSE@chrX@101354630-101356268;101356784-101356955@101353988-101357509 | below | 0.9982 | 1.0000 | 1.0000 | 0.0018 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BTK | MSE | annotated | MSE@chrX@101354630-101354694;101356052-101356268;101356784-101356955@101353988-101357509 | below | 0.9982 | 1.0000 | 1.0000 | 0.0018 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| MAP2K2 | MSE | unannotated | MSE@chr19@4097279-4097343;4099201-4099851;4099990-4100648@4095449-4101019 | below | 0.9365 | 0.9381 | 1.0054 | 0.0016 | -2.15 | 0.9633 | 0.9728 | 0.9801 | 0.0168 | 144 |
| MAP2K2 | MSE | unannotated | MSE@chr19@4097279-4097343;4099201-4099414;4100551-4100648@4095449-4101019 | below | 0.9365 | 0.9380 | 1.0052 | 0.0015 | -2.15 | 0.9632 | 0.9726 | 0.9800 | 0.0168 | 144 |
| MAP2K2 | MSE | unannotated | MSE@chr19@4097279-4097343;4099201-4099414;4099574-4100648@4095449-4101019 | below | 0.9365 | 0.9380 | 1.0052 | 0.0015 | -2.15 | 0.9632 | 0.9726 | 0.9800 | 0.0168 | 144 |
| MAP2K2 | MSE | unannotated | MSE@chr19@4097279-4097343;4099201-4099414;4099574-4099851;4099990-4100648@4095449-4101019 | below | 0.9219 | 0.9234 | 1.0065 | 0.0015 | -2.13 | 0.9546 | 0.9662 | 0.9753 | 0.0208 | 144 |
| MAP2K2 | MSE | unannotated | MSE@chr19@4097279-4097343;4099201-4100648@4095449-4101019 | below | 0.9516 | 0.9530 | 1.0041 | 0.0014 | -2.17 | 0.9722 | 0.9793 | 0.9849 | 0.0128 | 144 |
| MAP2K2 | MSE | unannotated | MSE@chr19@4097279-4097343;4099201-4099399@4095449-4101019 | below | 0.9516 | 0.9530 | 1.0041 | 0.0014 | -2.17 | 0.9722 | 0.9793 | 0.9849 | 0.0128 | 144 |
| MLST8 | SE | annotated | SE@chr16@2207035-2207110@2206659-2207193 | below | 0.9533 | 0.9544 | 1.0273 | 0.0012 | -2.21 | 0.9818 | 0.9936 | 1.0000 | 0.0182 | 144 |
| STAT2 | AFE | unannotated | AFE@chr12@56312678-56313727;56311054-56311211;56310595-56310958;56291306-56310498@56298691-56299828;56291793-56298609;56291306-56291631 | below | 0.9792 | 0.9801 | 1.0073 | 0.0009 | -2.15 | 0.9903 | 0.9938 | 0.9971 | 0.0068 | 144 |
| STAT1 | SE | annotated | SE@chr2@190975310-190975388@190974932-190975812 | below | 0.0000 | 0.0008 | 0.0371 | 0.0008 | -2.03 | 0.0144 | 0.0184 | 0.0235 | 0.0091 | 144 |
| STAT1 | THREE | annotated | THREE@chr2@190975388-190975812@190974932-190975812 | below | 0.0000 | 0.0004 | 0.0225 | 0.0004 | -1.99 | 0.0087 | 0.0110 | 0.0143 | 0.0055 | 144 |
| ERBB3 | THREE | unannotated | THREE@chr12@56158711-56159587@56158711-56159595 | below | 0.9997 | 1.0000 | 1.0000 | 0.0003 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| MAP2K2 | MSE | annotated | MSE@chr19@4097279-4097343;4099201-4099378@4095449-4101019 | below | 0.9530 | 0.9532 | 1.0040 | 0.0002 | -2.07 | 0.9722 | 0.9793 | 0.9850 | 0.0127 | 144 |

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

write_tsv(gene_summary, str_glue("{out_prefix}_{sample_id}_gene_summary.tsv"))

gene_summary
```

| gene | n_events_tested | n_outlier_events | n_above | n_below | max_excess | top_event |
|:---|---:|---:|---:|---:|---:|:---|
| PIK3CD | 283 | 75 | 3 | 72 | 0.2308 | AFE@chr1@9651802-9672109;9672722-9687338;9710280-9710424@9689725-9689894;9693571-9710424 |
| KRAS | 63 | 31 | 7 | 24 | 0.4959 | SE@chr12@25213114-25213153@25209911-25225614 |
| BRAF | 104 | 31 | 6 | 25 | 0.2713 | THREE@chr7@140808316-140808892@140808062-140808892 |
| FGFR1 | 106 | 27 | 11 | 16 | 0.5876 | FIVE@chr8@38299590-38304587@38299590-38304685 |
| STAT1 | 92 | 24 | 9 | 15 | 0.0684 | MSE@chr2@191010367-191010449;191013525-191013678@191010004-191014018 |
| AKT2 | 226 | 23 | 10 | 13 | 0.1111 | AFE@chr19@40347365-40348324;40341890-40343475;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40295341-40322028;40284808-40292593;40265351-40279107@40265351-40266206 |
| BTK | 47 | 20 | 0 | 20 | 0.0241 | SE@chrX@101356052-101356268@101353988-101356784 |
| MAP2K2 | 85 | 19 | 1 | 18 | 0.4603 | AFE@chr19@4110655-4123784@4110655-4114997 |
| PIK3CG | 25 | 19 | 12 | 7 | 0.2452 | THREE@chr7@106886292-106889422@106886292-106905109 |
| TSC1 | 73 | 18 | 3 | 15 | 0.6957 | THREE@chr9@132939276-132944543@132935095-132944543 |
| MDM2 | 203 | 17 | 8 | 9 | 0.3451 | MSE@chr12@68814603-68814689;68816812-68816945@68813628-68820325 |
| PIK3R1 | 165 | 17 | 15 | 2 | 0.1418 | MSE@chr5@68240804-68240854;68242956-68243145@68227009-68273390 |
| AKT1 | 164 | 16 | 1 | 15 | 0.2025 | FIVE@chr14@104792722-104793127@104792722-104795484 |
| PIK3CA | 68 | 15 | 4 | 11 | 0.1330 | SE@chr3@179327561-179327631@179325322-179328283 |
| STAT3 | 73 | 12 | 2 | 10 | 0.4663 | MSE@chr17@42348389-42348517;42374059-42374206@42346713-42388279 |
| PIK3R3 | 35 | 11 | 1 | 10 | 0.3000 | AFE@chr1@46130461-46131847;46080750-46130396;46077613-46080642;46067091-46077515;46066179-46066911;46062071-46066054;46055971-46061929@46055971-46056905 |
| HDAC7 | 50 | 11 | 6 | 5 | 0.1200 | FIVE@chr12@47802274-47819767@47802274-47820554 |
| CDK4 | 19 | 11 | 0 | 11 | 0.0444 | THREE@chr12@57751736-57752175@57751342-57752175 |
| ERBB3 | 44 | 10 | 2 | 8 | 0.2432 | MSE@chr12@56158902-56158920;56159587-56159730@56158711-56159975 |
| HSP90AA1 | 13 | 10 | 2 | 8 | 0.1604 | SE@chr14@102083034-102083302@102081821-102083546 |
| JAK1 | 106 | 10 | 5 | 5 | 0.1447 | MSE@chr1@64864787-64864954;64866866-64867208@64860262-64869311 |
| RAF1 | 110 | 9 | 1 | 8 | 0.0957 | MSE@chr3@12586275-12586344;12587591-12587637@12585253-12590798 |
| JAK3 | 20 | 9 | 2 | 7 | 0.0811 | MSE@chr19@17821317-17821575;17823636-17826910@17817059-17830108 |
| AKT3 | 35 | 8 | 1 | 7 | 0.2857 | SE@chr1@243613671-243613739@243573048-243615096 |
| MAP2K4 | 28 | 7 | 6 | 1 | 0.2145 | AFE@chr17@12020997-12054886;12054991-12081356@12021001-12022518;12032298-12034276;12069849-12081356 |
| STAT2 | 47 | 7 | 3 | 4 | 0.0781 | THREE@chr12@56355803-56356132@56355791-56356132 |
| PTCH1 | 32 | 6 | 0 | 6 | 0.8137 | THREE@chr9@95467425-95468751@95467259-95468751 |
| HSP90B1 | 33 | 6 | 1 | 5 | 0.2795 | THREE@chr12@103931623-103932279@103931623-103932281 |
| MTOR | 25 | 6 | 2 | 4 | 0.1340 | SE@chr1@11082534-11082878@11081238-11087448 |
| CCND3 | 64 | 5 | 2 | 3 | 0.1552 | THREE@chr6@41940654-42048501@41940585-42048501 |
| PIK3C3 | 76 | 5 | 2 | 3 | 0.0448 | SE@chr18@42045374-42048544@42043817-42049531 |
| PARP2 | 7 | 4 | 0 | 4 | 0.5982 | SE@chr14@20356590-20356689@20356434-20357051 |
| CCNE1 | 16 | 4 | 0 | 4 | 0.3860 | THREE@chr19@29821817-29821996@29821817-29822240 |
| VEGFA | 17 | 4 | 0 | 4 | 0.0676 | FIVE@chr6@43780803-43781956@43778918-43781956 |
| AURKB | 9 | 4 | 2 | 2 | 0.0669 | SE@chr17@8210177-8210225@8207840-8210530 |
| FGFR4 | 60 | 3 | 1 | 2 | 0.2222 | SE@chr5@177041778-177041870@177041229-177044389 |
| TSC2 | 64 | 3 | 0 | 3 | 0.0864 | AFE@chr16@2061437-2061871;2062008-2062497;2062600-2062972;2063053-2064272;2064427-2065519;2065635-2070456;2070578-2071510;2071616-2071784;2071934-2072241;2072363-2072849;2072983-2074200;2074389-2075799;2075892-2076068;2076170-2076491;2076585-2079032;2079196-2079276;2079428-2079557;2079669-2080165;2080377-2081595;2081798-2083695@2083254-2083695 |
| STAT5B | 24 | 3 | 1 | 2 | 0.0505 | THREE@chr17@42207728-42210171@42207688-42210171 |
| MLST8 | 15 | 3 | 2 | 1 | 0.0028 | SE@chr16@2208210-2208334@2207345-2208450 |
| NTRK1 | 35 | 2 | 1 | 1 | 0.3426 | THREE@chr1@156787174-156791067@156787174-156791665 |
| PIK3C2A | 12 | 2 | 0 | 2 | 0.2809 | SE@chr11@17101278-17101434@17099969-17102662 |
| ROS1 | 5 | 2 | 1 | 1 | 0.2732 | SE@chr6@117600096-117600171@117579064-117602004 |
| MAP2K1 | 31 | 2 | 0 | 2 | 0.1099 | SE@chr15@66484994-66485191@66481879-66487228 |
| PIK3R2 | 5 | 2 | 0 | 2 | 0.0938 | SE@chr19@18161054-18161185@18160969-18161966 |
| WEE1 | 6 | 2 | 1 | 1 | 0.0370 | THREE@chr11@9577263-9577834@9577263-9581532 |
| CDK2 | 7 | 2 | 0 | 2 | 0.0174 | MSE@chr12@55969475-55969576;55970598-55970741@55968948-55971044 |
| MS4A1 | 3 | 2 | 1 | 1 | 0.0058 | THREE@chr11@60466157-60466959@60466157-60466998 |
| PIK3CB | 12 | 1 | 1 | 0 | 0.5453 | THREE@chr3@138698049-138698907@138694907-138698907 |
| HRAS | 10 | 1 | 0 | 1 | 0.1794 | SE@chr11@534212-534375@533944-535416 |
| JAK2 | 41 | 1 | 1 | 0 | 0.1360 | FIVE@chr9@5079263-5080229@5078444-5080229 |
| HDAC4 | 21 | 1 | 1 | 0 | 0.0769 | MSE@chr2@239186088-239186218;239186522-239187160@239176563-239189833 |
| STAT5A | 19 | 1 | 0 | 1 | 0.0507 | MSE@chr17@42309047-42309098;42309377-42309484@42308333-42310507 |
| ARAF | 4 | 1 | 1 | 0 | 0.0046 | FIVE@chrX@47566543-47566639@47565350-47566639 |
| PARP1 | 61 | 1 | 1 | 0 | 0.0026 | SE@chr1@226392917-226392980@226392314-226402214 |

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
src="single_sample_outlier_SRR1797128_files/figure-commonmark/fig-overview-1.png"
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
src="single_sample_outlier_SRR1797128_files/figure-commonmark/fig-top-events-1.png"
id="fig-top-events" />


Figure 2

</div>

## Files written

``` r
tibble(file = c(
  str_glue("{out_prefix}_{sample_id}_outlier_events.tsv"),
  str_glue("{out_prefix}_{sample_id}_gene_summary.tsv"),
  str_glue("{out_prefix}_{sample_id}_all_events.tsv")
), contents = c(
  "events outside the Tukey fences, with fences and distances",
  "one row per gene, counting outlier events",
  "every tested event with its background statistics and sample PSI"
)) |>
  knitr::kable()
```

| file | contents |
|:---|:---|
| outlier_SRR1797128_outlier_events.tsv | events outside the Tukey fences, with fences and distances |
| outlier_SRR1797128_gene_summary.tsv | one row per gene, counting outlier events |
| outlier_SRR1797128_all_events.tsv | every tested event with its background statistics and sample PSI |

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
