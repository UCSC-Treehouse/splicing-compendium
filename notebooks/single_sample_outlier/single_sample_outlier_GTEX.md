# Single-sample splicing outlier analysis

2026-12-18

``` r
library(tidyverse)

knitr::opts_chunk$set(echo = TRUE)
theme_set(theme_bw(base_size = 11))

psi_file <- "~/splicing-compendium/v1_splice_compendium_zenodo/BALL_LCL_gene_panel_psi.tsv"                   # PSI matrix from extract_psi_columns.sh
sample_id <- "SRR1790984"                                   # the single sample to test
cohort_file <- "~/splicing-compendium/v1_splice_compendium_zenodo/GTEx_EBV_Lymphocytes.tsv"            # background cohort: one SRR Run ID per line
tukey_k <- 1.5                                              # Tukey multiplier (1.5 = standard, 3 = far out)
min_cohort_n <- 20                                          # min background samples with a PSI value per event
min_iqr <- 0                                                # drop events whose background IQR is below this
min_excess <- 0                                             # min distance past the fence, in PSI points
direction <- "both"                                         # "above", "below" or "both"
top_n_plot <- 20                                            # events shown in the detail figure
out_prefix <- "outlier_GTEX"                                     # prefix for the written .tsv files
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
| Sample of interest | SRR1790984 |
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

## Outlier calls for SRR1790984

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
| and sample has a PSI value     |   3246 |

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
| above             |    224 |     6.9 |
| below             |    501 |    15.4 |
| within            |   2521 |    77.7 |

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
| TSC1 | THREE | unannotated | THREE@chr9@132939276-132944543@132935095-132944543 | above | 0.8000 | 0.0000 | 0.0000 | 0.8000 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 117 |
| TSC1 | SE | unannotated | SE@chr9@132943468-132943706@132935095-132944543 | above | 0.7436 | -0.0455 | 0.0758 | 0.6678 | 24.21 | 0.0000 | 0.0099 | 0.0303 | 0.0303 | 117 |
| PIK3CD | AFE | unannotated | AFE@chr1@9629995-9630138;9630224-9691467@9687673-9688131;9688313-9691467 | above | 1.0000 | 0.1489 | 0.4960 | 0.5040 | 7.92 | 0.2791 | 0.3125 | 0.3659 | 0.0868 | 25 |
| RPTOR | THREE | unannotated | THREE@chr17@80925480-80929939@80925480-80940496 | above | 0.4872 | 0.0000 | 0.0000 | 0.4872 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| PIK3CG | FIVE | unannotated | FIVE@chr7@106905012-106905109@106886292-106905109 | above | 0.3620 | 0.0000 | 0.0000 | 0.3620 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 102 |
| JAK2 | FIVE | unannotated | FIVE@chr9@5079263-5080229@5078444-5080229 | above | 0.5536 | -0.1184 | 0.1974 | 0.3562 | 6.52 | 0.0000 | 0.0388 | 0.0789 | 0.0789 | 142 |
| ROS1 | SE | unannotated | SE@chr6@117600096-117600171@117579064-117602004 | above | 0.4359 | -0.0302 | 0.0816 | 0.3543 | 14.67 | 0.0117 | 0.0255 | 0.0397 | 0.0280 | 144 |
| BRAF | FIVE | annotated | FIVE@chr7@140808062-140808237@140808062-140808892 | above | 0.5294 | -0.0606 | 0.1818 | 0.3476 | 7.82 | 0.0303 | 0.0556 | 0.0909 | 0.0606 | 141 |
| RPTOR | SE | unannotated | SE@chr17@80929939-80940191@80925480-80940496 | above | 0.3220 | 0.0000 | 0.0000 | 0.3220 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| PIK3CD | AFE | unannotated | AFE@chr1@9629995-9630138;9630224-9691467@9651802-9688131;9688313-9691467 | above | 0.9091 | 0.1224 | 0.5932 | 0.3159 | 4.89 | 0.2990 | 0.3333 | 0.4167 | 0.1177 | 24 |
| PIK3C3 | SE | unannotated | SE@chr18@42045374-42048544@42043817-42049531 | above | 0.3125 | 0.0000 | 0.0000 | 0.3125 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| BRAF | SE | annotated | SE@chr7@140808237-140808316@140808062-140808892 | above | 0.4667 | -0.0372 | 0.1627 | 0.3040 | 8.09 | 0.0377 | 0.0625 | 0.0877 | 0.0500 | 141 |
| PIK3CG | THREE | annotated | THREE@chr7@106882207-106882533@106882207-106883033 | above | 0.2941 | 0.0000 | 0.0000 | 0.2941 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 109 |
| PIK3CG | SE | unannotated | SE@chr7@106889422-106905012@106886292-106905109 | above | 0.3302 | -0.0286 | 0.0477 | 0.2824 | 17.29 | 0.0000 | 0.0000 | 0.0191 | 0.0191 | 102 |
| PIK3R1 | MSE | unannotated | MSE@chr5@68240804-68240854;68242956-68243145@68227009-68273390 | above | 0.2821 | 0.0000 | 0.0000 | 0.2821 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| KRAS | SE | annotated | SE@chr12@25213114-25213206@25209911-25225614 | above | 0.2818 | -0.0120 | 0.0199 | 0.2619 | 35.35 | 0.0000 | 0.0000 | 0.0080 | 0.0080 | 144 |
| PIK3CG | SE | unannotated | SE@chr7@106889233-106905012@106886292-106905109 | above | 0.2579 | 0.0000 | 0.0000 | 0.2579 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 102 |
| NTRK1 | THREE | unannotated | THREE@chr1@156787174-156791665@156787174-156791697 | above | 0.2577 | 0.0000 | 0.0000 | 0.2577 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| PIK3C3 | SE | unannotated | SE@chr18@42047588-42048544@42043817-42049531 | above | 0.2542 | 0.0000 | 0.0000 | 0.2542 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| PIK3CG | SE | unannotated | SE@chr7@106904890-106905012@106886292-106905109 | above | 0.2460 | 0.0000 | 0.0000 | 0.2460 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 102 |
| PIK3R1 | MSE | unannotated | MSE@chr5@68240809-68240854;68242956-68243145@68227009-68273390 | above | 0.2425 | 0.0000 | 0.0000 | 0.2425 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| PIK3R5 | SE | unannotated | SE@chr17@8912744-8916847@8911507-8965596 | above | 0.2414 | 0.0000 | 0.0000 | 0.2414 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 136 |
| KRAS | SE | unannotated | SE@chr12@25213114-25213153@25209911-25225614 | above | 0.2476 | -0.0065 | 0.0108 | 0.2369 | 57.57 | 0.0000 | 0.0000 | 0.0043 | 0.0043 | 144 |
| PIK3CG | SE | unannotated | SE@chr7@106904761-106905012@106886292-106905109 | above | 0.2295 | 0.0000 | 0.0000 | 0.2295 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 102 |
| PIK3CA | SE | unannotated | SE@chr3@179186331-179186615@179148603-179198750 | above | 0.2281 | 0.0000 | 0.0000 | 0.2281 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 75 |
| PIK3CG | SE | unannotated | SE@chr7@106882533-106882605@106882207-106883033 | above | 0.2229 | 0.0000 | 0.0000 | 0.2229 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 109 |
| PIK3CG | SE | unannotated | SE@chr7@106904980-106905012@106886292-106905109 | above | 0.2210 | 0.0000 | 0.0000 | 0.2210 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 102 |
| PIK3R1 | MSE | unannotated | MSE@chr5@68237092-68239937;68240804-68240854;68242956-68243145@68227009-68273390 | above | 0.2201 | 0.0000 | 0.0000 | 0.2201 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| PIK3CG | THREE | unannotated | THREE@chr7@106886292-106889422@106886292-106905109 | above | 0.2950 | -0.0467 | 0.0778 | 0.2172 | 9.47 | 0.0000 | 0.0000 | 0.0311 | 0.0311 | 102 |
| BRAF | THREE | annotated | THREE@chr7@140808316-140808892@140808062-140808892 | above | 0.3846 | -0.0510 | 0.1761 | 0.2086 | 5.67 | 0.0341 | 0.0625 | 0.0909 | 0.0568 | 141 |
| RPTOR | SE | unannotated | SE@chr17@80927810-80937799@80925480-80940496 | above | 0.2000 | 0.0000 | 0.0000 | 0.2000 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| TSC1 | FIVE | annotated | FIVE@chr9@132928952-132931209@132928952-132935033 | above | 0.2308 | -0.0272 | 0.0453 | 0.1855 | 12.74 | 0.0000 | 0.0000 | 0.0181 | 0.0181 | 132 |
| PIK3CA | SE | unannotated | SE@chr3@179185400-179186615@179148603-179198750 | above | 0.1852 | 0.0000 | 0.0000 | 0.1852 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 75 |
| AURKB | SE | annotated | SE@chr17@8209954-8210055@8207840-8210177 | above | 0.2143 | -0.0059 | 0.0325 | 0.1817 | 20.91 | 0.0085 | 0.0132 | 0.0181 | 0.0096 | 144 |
| PIK3R1 | SE | unannotated | SE@chr5@68254319-68254491@68227009-68273390 | above | 0.1634 | 0.0000 | 0.0000 | 0.1634 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| STAT2 | SE | unannotated | SE@chr12@56291220-56291306@56286645-56291631 | above | 0.3725 | -0.1290 | 0.2149 | 0.1576 | 3.83 | 0.0000 | 0.0435 | 0.0860 | 0.0860 | 27 |
| FGFR1 | SE | unannotated | SE@chr8@38440306-38454305@38429948-38457356 | above | 0.2000 | -0.0271 | 0.0451 | 0.1549 | 11.07 | 0.0000 | 0.0000 | 0.0181 | 0.0181 | 40 |
| KRAS | SE | annotated | SE@chr12@25213114-25215560@25209911-25225614 | above | 0.2255 | -0.0240 | 0.0708 | 0.1547 | 8.54 | 0.0115 | 0.0230 | 0.0352 | 0.0237 | 144 |
| PIK3CD | THREE | unannotated | THREE@chr1@9691571-9693057@9691571-9710105 | above | 0.1500 | 0.0000 | 0.0000 | 0.1500 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 103 |
| CCND2 | FIVE | unannotated | FIVE@chr12@4290449-4299860@4288990-4299860 | above | 0.1528 | -0.0075 | 0.0126 | 0.1402 | 29.92 | 0.0000 | 0.0025 | 0.0050 | 0.0050 | 144 |
| PIK3CG | FIVE | unannotated | FIVE@chr7@106882605-106883033@106882207-106883033 | above | 0.1356 | 0.0000 | 0.0000 | 0.1356 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 109 |
| BRAF | AFE | unannotated | AFE@chr7@141006535-141014911@141010617-141014551;141006535-141010419 | above | 0.1579 | -0.0140 | 0.0233 | 0.1346 | 16.44 | 0.0000 | 0.0048 | 0.0093 | 0.0093 | 144 |
| ARAF | FIVE | unannotated | FIVE@chrX@47566543-47566639@47565350-47566639 | above | 0.1802 | -0.0288 | 0.0481 | 0.1321 | 8.83 | 0.0000 | 0.0103 | 0.0192 | 0.0192 | 144 |
| PIK3R1 | SE | unannotated | SE@chr5@68242956-68243145@68227009-68273390 | above | 0.1297 | 0.0000 | 0.0000 | 0.1297 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| MDM2 | AFE | unannotated | AFE@chr12@68598635-68624642;68624873-68648699@68611043-68648699 | above | 0.1868 | -0.0022 | 0.0586 | 0.1282 | 10.51 | 0.0206 | 0.0270 | 0.0358 | 0.0152 | 144 |
| PIK3R1 | SE | unannotated | SE@chr5@68243572-68254491@68227009-68273390 | above | 0.1259 | 0.0000 | 0.0000 | 0.1259 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| PIK3R1 | SE | unannotated | SE@chr5@68240804-68240854@68227009-68273390 | above | 0.1234 | 0.0000 | 0.0000 | 0.1234 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| PIK3CA | THREE | unannotated | THREE@chr3@179148603-179186331@179148603-179198750 | above | 0.1200 | 0.0000 | 0.0000 | 0.1200 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 75 |
| KRAS | MSE | unannotated | MSE@chr12@25213114-25213206;25215437-25215560@25209911-25225614 | above | 0.1655 | -0.0155 | 0.0473 | 0.1182 | 9.51 | 0.0081 | 0.0161 | 0.0238 | 0.0157 | 144 |
| HDAC7 | MSE | unannotated | MSE@chr12@47802224-47802274;47806391-47806521@47798972-47819767 | above | 0.7784 | 0.0926 | 0.6607 | 0.1177 | 3.03 | 0.3056 | 0.3478 | 0.4477 | 0.1420 | 35 |
| RPTOR | MSE | unannotated | MSE@chr17@80933963-80937799;80940147-80940191@80925480-80940496 | above | 0.1176 | 0.0000 | 0.0000 | 0.1176 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| PIK3R4 | THREE | unannotated | THREE@chr3@130736827-130744486@130736002-130744486 | above | 0.1176 | 0.0000 | 0.0000 | 0.1176 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 139 |
| HDAC7 | MSE | annotated | MSE@chr12@47802224-47802274;47819120-47819142@47798972-47819767 | above | 0.7759 | 0.1025 | 0.6584 | 0.1174 | 2.98 | 0.3110 | 0.3617 | 0.4500 | 0.1390 | 35 |
| KRAS | ALE | unannotated | ALE@chr12@25208280-25208309;25213206-25225614@25209911-25225614 | above | 0.1173 | 0.0000 | 0.0000 | 0.1173 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| WEE1 | FIVE | annotated | FIVE@chr11@9575375-9575888@9574509-9575888 | above | 0.2647 | -0.0520 | 0.1484 | 0.1164 | 4.37 | 0.0231 | 0.0460 | 0.0732 | 0.0501 | 144 |
| HDAC7 | MSE | unannotated | MSE@chr12@47802224-47802274;47814635-47814794@47798972-47819767 | above | 0.7797 | 0.0941 | 0.6637 | 0.1160 | 3.03 | 0.3077 | 0.3478 | 0.4501 | 0.1424 | 35 |
| KRAS | MSE | unannotated | MSE@chr12@25213114-25213153;25215437-25215560@25209911-25225614 | above | 0.1625 | -0.0164 | 0.0479 | 0.1147 | 9.16 | 0.0077 | 0.0155 | 0.0238 | 0.0161 | 144 |
| PIK3CG | THREE | unannotated | THREE@chr7@106886292-106889233@106886292-106905109 | above | 0.1132 | 0.0000 | 0.0000 | 0.1132 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 102 |
| PIK3CA | SE | unannotated | SE@chr3@179186331-179186462@179148603-179198750 | above | 0.2143 | -0.0626 | 0.1043 | 0.1099 | 5.13 | 0.0000 | 0.0000 | 0.0417 | 0.0417 | 75 |
| TSC1 | SE | annotated | SE@chr9@132931209-132931304@132928952-132935033 | above | 0.1304 | -0.0137 | 0.0228 | 0.1076 | 14.27 | 0.0000 | 0.0000 | 0.0091 | 0.0091 | 132 |
| KRAS | THREE | unannotated | THREE@chr12@25240639-25245274@25227412-25245274 | above | 0.1059 | 0.0000 | 0.0000 | 0.1059 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 143 |
| JAK1 | SE | annotated | SE@chr1@64882892-64883063@64879148-64883277 | above | 0.1034 | 0.0000 | 0.0000 | 0.1034 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 141 |
| PIK3R1 | SE | unannotated | SE@chr5@68242956-68252258@68227009-68273390 | above | 0.1012 | 0.0000 | 0.0000 | 0.1012 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| MDM2 | AFE | unannotated | AFE@chr12@68598635-68624642;68624873-68648699@68611052-68648699 | above | 0.2615 | -0.0102 | 0.1667 | 0.0949 | 4.14 | 0.0562 | 0.0786 | 0.1004 | 0.0442 | 144 |
| NTRK1 | THREE | unannotated | THREE@chr1@156791162-156791665@156791162-156791697 | above | 0.0833 | 0.0000 | 0.0000 | 0.0833 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 32 |
| CCND3 | THREE | unannotated | THREE@chr6@41940654-41941452@41940585-41941452 | above | 0.0827 | 0.0000 | 0.0000 | 0.0827 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| ARAF | SE | unannotated | SE@chrX@47566441-47566543@47565350-47566639 | above | 0.1122 | -0.0178 | 0.0296 | 0.0826 | 8.88 | 0.0000 | 0.0071 | 0.0118 | 0.0118 | 144 |
| PIK3CG | THREE | unannotated | THREE@chr7@106886292-106904890@106886292-106905109 | above | 0.0784 | 0.0000 | 0.0000 | 0.0784 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 102 |
| NTRK1 | THREE | unannotated | THREE@chr1@156787174-156787531@156787174-156791067 | above | 0.0769 | 0.0000 | 0.0000 | 0.0769 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 71 |
| PIK3R2 | THREE | annotated | THREE@chr19@18163388-18166023@18163388-18166160 | above | 0.1176 | -0.0248 | 0.0413 | 0.0763 | 7.12 | 0.0000 | 0.0000 | 0.0165 | 0.0165 | 142 |
| AKT2 | THREE | annotated | THREE@chr19@40235467-40235890@40235350-40235890 | above | 0.0993 | -0.0086 | 0.0253 | 0.0740 | 10.88 | 0.0041 | 0.0073 | 0.0126 | 0.0085 | 144 |
| PIK3CA | SE | unannotated | SE@chr3@179185400-179186462@179148603-179198750 | above | 0.1698 | -0.0600 | 0.1000 | 0.0698 | 4.25 | 0.0000 | 0.0000 | 0.0400 | 0.0400 | 75 |
| RPTOR | SE | unannotated | SE@chr17@80933963-80937799@80925480-80940496 | above | 0.0698 | 0.0000 | 0.0000 | 0.0698 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| RPTOR | SE | unannotated | SE@chr17@80934172-80940191@80925480-80940496 | above | 0.0698 | 0.0000 | 0.0000 | 0.0698 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| CCND2 | SE | unannotated | SE@chr12@4289105-4290449@4288990-4299860 | above | 0.0950 | -0.0088 | 0.0256 | 0.0693 | 10.13 | 0.0041 | 0.0078 | 0.0127 | 0.0086 | 144 |
| RAF1 | FIVE | annotated | FIVE@chr3@12608923-12609165@12608923-12609233 | above | 0.0840 | -0.0093 | 0.0155 | 0.0685 | 13.55 | 0.0000 | 0.0000 | 0.0062 | 0.0062 | 144 |
| VEGFA | MXE | annotated | MXE@chr6@43777665@43778460-43778536@43782011-43782087@43784541 | above | 0.7692 | 0.3801 | 0.7015 | 0.0677 | 2.82 | 0.5006 | 0.5425 | 0.5810 | 0.0804 | 144 |
| JAK2 | SE | unannotated | SE@chr9@5060649-5060785@5055788-5064883 | above | 0.0676 | 0.0000 | 0.0000 | 0.0676 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 138 |
| PIK3R1 | SE | unannotated | SE@chr5@68254319-68257342@68227009-68273390 | above | 0.0665 | 0.0000 | 0.0000 | 0.0665 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| TSC1 | MSE | annotated | MSE@chr9@132931209-132931427;132934466-132934540@132928952-132935033 | above | 0.0909 | -0.0147 | 0.0245 | 0.0665 | 9.29 | 0.0000 | 0.0000 | 0.0098 | 0.0098 | 132 |
| PIK3CA | SE | unannotated | SE@chr3@179186331-179186604@179148603-179198750 | above | 0.0638 | 0.0000 | 0.0000 | 0.0638 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 75 |
| STAT1 | FIVE | annotated | FIVE@chr2@191010004-191010367@191010004-191013525 | above | 0.1017 | -0.0052 | 0.0422 | 0.0595 | 7.14 | 0.0125 | 0.0171 | 0.0244 | 0.0118 | 144 |
| STAT2 | MSE | unannotated | MSE@chr12@56291220-56291306;56291631-56291793;56298609-56298691@56286645-56299828 | above | 0.3443 | -0.0263 | 0.2862 | 0.0581 | 3.11 | 0.0909 | 0.1010 | 0.1690 | 0.0781 | 22 |
| FGFR1 | FIVE | unannotated | FIVE@chr8@38266311-38266965@38266311-38267267 | above | 0.0784 | -0.0128 | 0.0213 | 0.0571 | 9.19 | 0.0000 | 0.0000 | 0.0085 | 0.0085 | 144 |
| JAK1 | FIVE | unannotated | FIVE@chr1@64860262-64864160@64860262-64864787 | above | 0.0565 | 0.0000 | 0.0000 | 0.0565 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| PIK3R1 | AFE | unannotated | AFE@chr5@68215874-68215901;68217798-68226290;68227009-68240809;68240854-68242956;68243145-68273390;68273482-68273939;68274013-68279602;68279733-68280528;68280729-68280927;68281006-68292259@68288751-68292259 | above | 0.9929 | 0.1214 | 0.9384 | 0.0545 | 2.21 | 0.4278 | 0.5418 | 0.6320 | 0.2043 | 132 |
| CCND3 | THREE | unannotated | THREE@chr6@41940654-42048501@41940585-42048501 | above | 0.0539 | 0.0000 | 0.0000 | 0.0539 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 54 |
| PIK3CA | THREE | unannotated | THREE@chr3@179219735-179219900@179219735-179219949 | above | 0.0534 | 0.0000 | 0.0000 | 0.0534 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| AKT1 | ALE | annotated | ALE@chr14@104769626-104770745@104770420-104770745 | above | 0.0771 | -0.0147 | 0.0245 | 0.0527 | 7.35 | 0.0000 | 0.0052 | 0.0098 | 0.0098 | 144 |
| CCND3 | SE | annotated | SE@chr6@42030009-42030190@41937394-42048501 | above | 0.0504 | 0.0000 | 0.0000 | 0.0504 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 37 |
| AKT2 | FIVE | annotated | FIVE@chr19@40265351-40279107@40265351-40285181 | above | 0.1455 | -0.0220 | 0.0983 | 0.0472 | 3.54 | 0.0231 | 0.0391 | 0.0532 | 0.0301 | 144 |
| STAT2 | SE | unannotated | SE@chr12@56257519-56257728@56257361-56257828 | above | 0.1429 | -0.0288 | 0.0958 | 0.0471 | 3.57 | 0.0179 | 0.0316 | 0.0491 | 0.0311 | 130 |
| PIK3CA | THREE | unannotated | THREE@chr3@179347810-179348845@179347810-179348848 | above | 1.0000 | 0.8160 | 0.9535 | 0.0465 | 3.33 | 0.8676 | 0.8854 | 0.9019 | 0.0344 | 144 |
| PIK3R5 | FIVE | annotated | FIVE@chr17@8837871-8838296@8837871-8838564 | above | 0.5714 | 0.1264 | 0.5276 | 0.0438 | 2.45 | 0.2768 | 0.3259 | 0.3771 | 0.1003 | 144 |
| FGFR1 | SE | unannotated | SE@chr8@38291496-38291592@38290677-38295796 | above | 0.0435 | 0.0000 | 0.0000 | 0.0435 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 137 |
| RAF1 | THREE | annotated | THREE@chr3@12591851-12599691@12591792-12599691 | above | 0.0610 | -0.0121 | 0.0202 | 0.0407 | 7.05 | 0.0000 | 0.0039 | 0.0081 | 0.0081 | 144 |
| NTRK1 | SE | unannotated | SE@chr1@156787531-156787551@156787174-156791067 | above | 0.0400 | 0.0000 | 0.0000 | 0.0400 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 71 |
| JAK2 | AFE | annotated | AFE@chr9@4985173-4985940@4985630-4985940 | above | 0.0385 | 0.0000 | 0.0000 | 0.0385 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 107 |
| JAK2 | AFE | unannotated | AFE@chr9@4985469-4985940@4985630-4985940 | above | 0.0385 | 0.0000 | 0.0000 | 0.0385 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 107 |
| PIK3R1 | FIVE | annotated | FIVE@chr5@68239937-68273390@68227009-68273390 | above | 0.0382 | 0.0000 | 0.0000 | 0.0382 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| JAK2 | SE | unannotated | SE@chr9@5125083-5125165@5123121-5126333 | above | 0.0375 | 0.0000 | 0.0000 | 0.0375 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 143 |
| CCND3 | SE | unannotated | SE@chr6@41959189-41959286@41940585-42048501 | above | 0.0374 | 0.0000 | 0.0000 | 0.0374 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 54 |
| PIK3CD | THREE | unannotated | THREE@chr1@9597053-9597875@9597053-9598449 | above | 0.0373 | 0.0000 | 0.0000 | 0.0373 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 134 |
| IL6R | SE | unannotated | SE@chr1@154448706-154448808@154448171-154449911 | above | 0.0370 | 0.0000 | 0.0000 | 0.0370 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 65 |
| JAK1 | THREE | annotated | THREE@chr1@64876473-64879025@64873523-64879025 | above | 0.0882 | -0.0194 | 0.0517 | 0.0366 | 4.04 | 0.0072 | 0.0164 | 0.0250 | 0.0178 | 141 |
| RPTOR | SE | unannotated | SE@chr17@80917653-80919608@80908929-80922724 | above | 0.0365 | 0.0000 | 0.0000 | 0.0365 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 137 |
| PARP1 | SE | annotated | SE@chr1@226392917-226392980@226392314-226402214 | above | 0.0363 | 0.0000 | 0.0000 | 0.0363 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| NTRK1 | THREE | annotated | THREE@chr1@156787174-156791067@156787174-156791697 | above | 0.1655 | -0.0061 | 0.1300 | 0.0355 | 3.12 | 0.0449 | 0.0593 | 0.0790 | 0.0340 | 144 |
| PARP1 | FIVE | annotated | FIVE@chr1@226392314-226392917@226392314-226402214 | above | 0.0337 | 0.0000 | 0.0000 | 0.0337 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| IL6R | THREE | unannotated | THREE@chr1@154449980-154454073@154449980-154454488 | above | 0.0333 | 0.0000 | 0.0000 | 0.0333 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 66 |
| PIK3CB | THREE | unannotated | THREE@chr3@138698049-138698907@138694907-138698907 | above | 0.1176 | -0.0518 | 0.0863 | 0.0313 | 3.41 | 0.0000 | 0.0000 | 0.0345 | 0.0345 | 139 |
| STAT5A | THREE | unannotated | THREE@chr17@42301454-42304052@42301454-42304342 | above | 0.0308 | 0.0000 | 0.0000 | 0.0308 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| MTOR | FIVE | annotated | FIVE@chr1@11117086-11121095@11117086-11121246 | above | 0.1500 | -0.0458 | 0.1193 | 0.0307 | 2.81 | 0.0161 | 0.0339 | 0.0574 | 0.0413 | 143 |
| STAT2 | FIVE | annotated | FIVE@chr12@56257361-56257519@56257361-56257828 | above | 0.1951 | -0.0658 | 0.1645 | 0.0306 | 2.61 | 0.0206 | 0.0445 | 0.0781 | 0.0576 | 130 |
| PIK3R1 | SE | unannotated | SE@chr5@68237092-68239937@68227009-68273390 | above | 0.0305 | 0.0000 | 0.0000 | 0.0305 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| PIK3R1 | SE | unannotated | SE@chr5@68240809-68240854@68227009-68273390 | above | 0.0305 | 0.0000 | 0.0000 | 0.0305 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| HDAC7 | SE | unannotated | SE@chr12@47814635-47814794@47802274-47819767 | above | 0.0303 | 0.0000 | 0.0000 | 0.0303 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 55 |
| PIK3C3 | SE | unannotated | SE@chr18@42077638-42077806@42067513-42081123 | above | 0.0476 | -0.0108 | 0.0180 | 0.0297 | 6.63 | 0.0000 | 0.0000 | 0.0072 | 0.0072 | 144 |
| CCND3 | FIVE | annotated | FIVE@chr6@41937394-42030009@41937394-42048501 | above | 0.0294 | 0.0000 | 0.0000 | 0.0294 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 37 |
| PIK3R4 | SE | unannotated | SE@chr3@130742213-130742272@130736002-130744486 | above | 0.0323 | -0.0026 | 0.0043 | 0.0280 | 18.97 | 0.0000 | 0.0000 | 0.0017 | 0.0017 | 139 |
| PIK3CG | THREE | unannotated | THREE@chr7@106886292-106904761@106886292-106905109 | above | 0.0276 | 0.0000 | 0.0000 | 0.0276 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 102 |
| PIK3R5 | THREE | unannotated | THREE@chr17@8827294-8828112@8827291-8828112 | above | 1.0000 | 0.8814 | 0.9725 | 0.0275 | 3.19 | 0.9156 | 0.9275 | 0.9383 | 0.0228 | 144 |
| STAT2 | MSE | unannotated | MSE@chr12@56291220-56291306;56291631-56291793@56286645-56300160 | above | 0.0421 | -0.0042 | 0.0154 | 0.0267 | 7.51 | 0.0032 | 0.0053 | 0.0081 | 0.0049 | 144 |
| JAK2 | SE | unannotated | SE@chr9@4856212-4856272@4849550-4860125 | above | 0.0267 | 0.0000 | 0.0000 | 0.0267 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| ERBB3 | SE | annotated | SE@chr12@56162563-56162639@56162331-56162855 | above | 0.1489 | -0.0738 | 0.1230 | 0.0260 | 3.03 | 0.0000 | 0.0000 | 0.0492 | 0.0492 | 93 |
| STAT1 | SE | annotated | SE@chr2@191010367-191010449@191010004-191013525 | above | 0.0702 | -0.0056 | 0.0445 | 0.0257 | 4.15 | 0.0132 | 0.0181 | 0.0257 | 0.0125 | 144 |
| AKT2 | AFE | unannotated | AFE@chr19@40284808-40294207;40265351-40279107@40265351-40285181 | above | 0.0784 | -0.0130 | 0.0528 | 0.0257 | 3.56 | 0.0117 | 0.0199 | 0.0281 | 0.0164 | 144 |
| KRAS | THREE | unannotated | THREE@chr12@25243398-25245274@25227412-25245274 | above | 0.0256 | 0.0000 | 0.0000 | 0.0256 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 143 |
| IL6R | FIVE | unannotated | FIVE@chr1@154448808-154449911@154448171-154449911 | above | 0.0250 | 0.0000 | 0.0000 | 0.0250 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 65 |
| JAK1 | AFE | unannotated | AFE@chr1@65058667-65066628;64992243-64994132;64989494-64991298;64979868-64989435;64886341-64974518@64886341-64966333 | above | 0.0248 | 0.0000 | 0.0000 | 0.0248 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| PIK3C3 | SE | unannotated | SE@chr18@42010180-42010991@42004541-42013442 | above | 0.0244 | 0.0000 | 0.0000 | 0.0244 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| PIK3C3 | THREE | unannotated | THREE@chr18@42004541-42010180@42004541-42013442 | above | 0.0244 | 0.0000 | 0.0000 | 0.0244 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| AKT2 | MSE | unannotated | MSE@chr19@40265222-40265351;40268584-40268685;40269423-40269530;40270498-40273630@40257054-40285181 | above | 0.9428 | 0.5851 | 0.9186 | 0.0242 | 2.30 | 0.7102 | 0.7507 | 0.7935 | 0.0834 | 140 |
| JAK1 | AFE | unannotated | AFE@chr1@64991414-65044480;64989494-64991298;64886341-64989435@64886341-64966333 | above | 0.0237 | 0.0000 | 0.0000 | 0.0237 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| AKT2 | MSE | unannotated | MSE@chr19@40279107-40279252;40279738-40282444@40265351-40285181 | above | 0.0600 | -0.0077 | 0.0369 | 0.0231 | 4.08 | 0.0090 | 0.0144 | 0.0202 | 0.0112 | 144 |
| NTRK1 | SE | unannotated | SE@chr1@156791067-156791133@156787174-156791697 | above | 0.1070 | -0.0034 | 0.0841 | 0.0229 | 3.21 | 0.0294 | 0.0369 | 0.0513 | 0.0219 | 144 |
| PIK3CD | FIVE | annotated | FIVE@chr1@9716241-9716440@9716078-9716440 | above | 0.0508 | -0.0168 | 0.0279 | 0.0229 | 4.14 | 0.0000 | 0.0046 | 0.0112 | 0.0112 | 141 |
| STAT5A | THREE | unannotated | THREE@chr17@42306447-42307238@42306447-42307402 | above | 0.0225 | 0.0000 | 0.0000 | 0.0225 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| NTRK1 | SE | unannotated | SE@chr1@156791067-156791368@156787174-156791697 | above | 0.0902 | -0.0008 | 0.0686 | 0.0216 | 3.28 | 0.0252 | 0.0333 | 0.0426 | 0.0174 | 144 |
| JAK1 | AFE | unannotated | AFE@chr1@64995088-65002409;64993581-64994987;64989494-64991298;64979868-64989435;64974715-64979563;64886341-64974575@64886341-64966333 | above | 0.0208 | 0.0000 | 0.0000 | 0.0208 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| HDAC7 | SE | unannotated | SE@chr12@47806391-47806521@47802274-47819767 | above | 0.0204 | 0.0000 | 0.0000 | 0.0204 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 55 |
| RAF1 | THREE | annotated | THREE@chr3@12585819-12587591@12585799-12587591 | above | 0.0202 | 0.0000 | 0.0000 | 0.0202 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| RAF1 | SE | annotated | SE@chr3@12606201-12606299@12604289-12608766 | above | 0.9393 | 0.7609 | 0.9192 | 0.0200 | 2.60 | 0.8203 | 0.8365 | 0.8598 | 0.0396 | 144 |
| PIK3CD | THREE | unannotated | THREE@chr1@9610805-9611674@9610805-9611753 | above | 0.0200 | 0.0000 | 0.0000 | 0.0200 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 137 |
| HDAC7 | FIVE | annotated | FIVE@chr12@47784217-47784695@47784217-47785387 | above | 0.0197 | 0.0000 | 0.0000 | 0.0197 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 135 |
| PIK3CD | SE | unannotated | SE@chr1@9597875-9598176@9597053-9598449 | above | 0.0190 | 0.0000 | 0.0000 | 0.0190 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 134 |
| AKT2 | MSE | unannotated | MSE@chr19@40279107-40279279;40279738-40282776@40265351-40285181 | above | 0.0537 | -0.0070 | 0.0347 | 0.0190 | 3.85 | 0.0087 | 0.0136 | 0.0191 | 0.0104 | 144 |
| PIK3CG | FIVE | unannotated | FIVE@chr7@106874807-106879519@106874803-106879519 | above | 0.0190 | 0.0000 | 0.0000 | 0.0190 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 93 |
| JAK1 | THREE | unannotated | THREE@chr1@64848510-64850804@64847675-64850804 | above | 0.0189 | 0.0000 | 0.0000 | 0.0189 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| PIK3R1 | AFE | annotated | AFE@chr5@68215953-68226290;68227009-68273390;68273482-68279602;68279733-68280528;68280729-68280927;68281006-68292259@68288751-68292259 | above | 0.9943 | 0.1859 | 0.9758 | 0.0185 | 2.04 | 0.4821 | 0.5919 | 0.6796 | 0.1975 | 134 |
| PIK3CA | SE | unannotated | SE@chr3@179359141-179361234@179359002-179362358 | above | 0.0619 | -0.0116 | 0.0438 | 0.0182 | 3.35 | 0.0091 | 0.0155 | 0.0230 | 0.0138 | 144 |
| JAK1 | AFE | annotated | AFE@chr1@64995088-65002329;64993581-64994987;64992889-64993472;64991441-64992749;64989494-64991298;64979868-64989435;64886341-64979563@64886341-64966333 | above | 0.0179 | 0.0000 | 0.0000 | 0.0179 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| JAK1 | AFE | annotated | AFE@chr1@64995088-65067604;64991441-64994987;64989494-64991298;64886341-64989435@64886341-64966333 | above | 0.0179 | 0.0000 | 0.0000 | 0.0179 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| JAK1 | AFE | annotated | AFE@chr1@64995088-65067604;64991444-64994987;64989494-64991298;64886341-64989435@64886341-64966333 | above | 0.0179 | 0.0000 | 0.0000 | 0.0179 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| JAK1 | AFE | unannotated | AFE@chr1@64995088-65044480;64991441-64994987;64989494-64991298;64886341-64989435@64886341-64966333 | above | 0.0179 | 0.0000 | 0.0000 | 0.0179 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| JAK1 | AFE | unannotated | AFE@chr1@65001965-65002329;64979868-64989435;64886341-64974575@64886341-64966333 | above | 0.0179 | 0.0000 | 0.0000 | 0.0179 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| JAK1 | SE | annotated | SE@chr1@64956934-64957017@64886341-64966333 | above | 0.0179 | 0.0000 | 0.0000 | 0.0179 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| PIK3C3 | SE | unannotated | SE@chr18@41993621-41993830@41993341-41995890 | above | 0.0175 | 0.0000 | 0.0000 | 0.0175 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| STAT1 | ALE | unannotated | ALE@chr2@190945657-190946502;190946566-190974830@190960067-190970498;190970717-190974830 | above | 0.0196 | -0.0016 | 0.0027 | 0.0169 | 17.90 | 0.0000 | 0.0000 | 0.0011 | 0.0011 | 144 |
| STAT1 | ALE | unannotated | ALE@chr2@190945657-190946502;190946566-190974830@190964694-190970498;190970717-190974830 | above | 0.0194 | -0.0016 | 0.0027 | 0.0167 | 17.84 | 0.0000 | 0.0000 | 0.0011 | 0.0011 | 144 |
| NTRK1 | SE | annotated | SE@chr1@156791067-156791162@156787174-156791697 | above | 0.1264 | -0.0006 | 0.1099 | 0.0165 | 2.76 | 0.0408 | 0.0501 | 0.0685 | 0.0276 | 144 |
| NTRK1 | THREE | unannotated | THREE@chr1@156787174-156787531@156787174-156791697 | above | 0.0163 | 0.0000 | 0.0000 | 0.0163 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| RAF1 | SE | annotated | SE@chr3@12661337-12663060@12618747-12663813 | above | 0.0237 | -0.0046 | 0.0077 | 0.0160 | 7.66 | 0.0000 | 0.0000 | 0.0031 | 0.0031 | 144 |
| RAF1 | SE | annotated | SE@chr3@12603478-12603537@12600415-12604136 | above | 0.0278 | -0.0071 | 0.0118 | 0.0160 | 5.38 | 0.0000 | 0.0024 | 0.0047 | 0.0047 | 144 |
| JAK1 | AFE | annotated | AFE@chr1@65003254-65067604;64995088-65003121;64993581-64994987;64991441-64993472;64989494-64991298;64979868-64989435;64979732-64979811;64886341-64979563@64886341-64966333 | above | 0.0157 | 0.0000 | 0.0000 | 0.0157 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 133 |
| PIK3CG | THREE | unannotated | THREE@chr7@106869556-106872431@106869556-106872537 | above | 0.0149 | 0.0000 | 0.0000 | 0.0149 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 88 |
| HDAC7 | FIVE | annotated | FIVE@chr12@47785471-47785711@47785471-47785752 | above | 0.0144 | 0.0000 | 0.0000 | 0.0144 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 140 |
| ERBB3 | THREE | annotated | THREE@chr12@56152631-56153486@56152631-56153852 | above | 0.4545 | -0.1189 | 0.4406 | 0.0140 | 2.15 | 0.0909 | 0.1538 | 0.2308 | 0.1399 | 89 |
| JAK1 | SE | unannotated | SE@chr1@64872515-64872634@64869474-64873370 | above | 0.0417 | -0.0102 | 0.0278 | 0.0139 | 3.45 | 0.0040 | 0.0089 | 0.0136 | 0.0095 | 143 |
| MDM2 | SE | annotated | SE@chr12@68820885-68820910@68820374-68824363 | above | 0.0138 | 0.0000 | 0.0000 | 0.0138 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 141 |
| AKT2 | MSE | unannotated | MSE@chr19@40265222-40265351;40282217-40282444;40282708-40282776@40257054-40285181 | above | 0.9524 | 0.6443 | 0.9389 | 0.0135 | 2.22 | 0.7548 | 0.7889 | 0.8284 | 0.0736 | 143 |
| STAT3 | THREE | annotated | THREE@chr17@42348539-42388279@42348520-42388279 | above | 0.9286 | 0.5855 | 0.9151 | 0.0134 | 2.10 | 0.7091 | 0.7559 | 0.7915 | 0.0824 | 141 |
| AKT2 | MSE | unannotated | MSE@chr19@40279107-40279252;40279738-40282444;40282708-40282776@40265351-40285181 | above | 0.0489 | -0.0059 | 0.0356 | 0.0133 | 3.37 | 0.0097 | 0.0140 | 0.0201 | 0.0104 | 144 |
| PIK3R5 | SE | unannotated | SE@chr17@8832017-8832201@8829792-8832889 | above | 0.0909 | -0.0012 | 0.0779 | 0.0130 | 2.65 | 0.0284 | 0.0385 | 0.0482 | 0.0198 | 144 |
| PIK3CA | THREE | unannotated | THREE@chr3@179359002-179359141@179359002-179362358 | above | 0.0862 | -0.0235 | 0.0735 | 0.0127 | 2.58 | 0.0129 | 0.0235 | 0.0371 | 0.0243 | 144 |
| AKT2 | MSE | unannotated | MSE@chr19@40265222-40265351;40279107-40279252;40279738-40282444;40282708-40282776@40257054-40285181 | above | 0.9443 | 0.5805 | 0.9319 | 0.0124 | 2.17 | 0.7123 | 0.7535 | 0.8001 | 0.0878 | 140 |
| AKT2 | MSE | unannotated | MSE@chr19@40265222-40265351;40279107-40279249;40279738-40282444;40282708-40282776@40257054-40285181 | above | 0.9439 | 0.5807 | 0.9316 | 0.0124 | 2.19 | 0.7123 | 0.7522 | 0.8000 | 0.0877 | 140 |
| PIK3R1 | AFE | annotated | AFE@chr5@68280263-68280528;68280729-68280927;68281006-68292259@68288751-68292259 | above | 0.9950 | 0.1395 | 0.9829 | 0.0120 | 2.02 | 0.4558 | 0.5691 | 0.6667 | 0.2109 | 133 |
| STAT1 | THREE | annotated | THREE@chr2@190979106-190979772@190979001-190979772 | above | 0.0164 | -0.0027 | 0.0045 | 0.0119 | 8.60 | 0.0000 | 0.0011 | 0.0018 | 0.0018 | 144 |
| AKT2 | MSE | unannotated | MSE@chr19@40279107-40279249;40279738-40282444;40282708-40282776@40265351-40285181 | above | 0.0441 | -0.0063 | 0.0336 | 0.0104 | 3.05 | 0.0087 | 0.0136 | 0.0187 | 0.0100 | 144 |
| MDM2 | THREE | annotated | THREE@chr12@68820374-68823415@68820374-68824363 | above | 0.0104 | 0.0000 | 0.0000 | 0.0104 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 141 |
| TSC2 | FIVE | annotated | FIVE@chr16@2077726-2079032@2076585-2079032 | above | 0.0102 | 0.0000 | 0.0000 | 0.0102 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 135 |
| HDAC7 | SE | annotated | SE@chr12@47784695-47784801@47784217-47785387 | above | 0.0100 | 0.0000 | 0.0000 | 0.0100 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 135 |
| NTRK1 | SE | unannotated | SE@chr1@156776730-156776876@156768239-156782282 | above | 0.0096 | 0.0000 | 0.0000 | 0.0096 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| STAT1 | THREE | unannotated | THREE@chr2@191003207-191007563@191001163-191007563 | above | 0.0096 | 0.0000 | 0.0000 | 0.0096 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| AKT2 | MSE | unannotated | MSE@chr19@40265222-40265351;40279107-40279279;40279738-40282776@40257054-40285181 | above | 0.9544 | 0.6414 | 0.9455 | 0.0090 | 2.16 | 0.7554 | 0.7905 | 0.8314 | 0.0760 | 143 |
| PIK3CD | THREE | unannotated | THREE@chr1@9553805-9556182@9553805-9567284 | above | 0.0389 | -0.0181 | 0.0302 | 0.0087 | 3.22 | 0.0000 | 0.0000 | 0.0121 | 0.0121 | 144 |
| NTRK1 | SE | unannotated | SE@chr1@156787531-156787551@156787174-156791697 | above | 0.0082 | 0.0000 | 0.0000 | 0.0082 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| PIK3CB | SE | unannotated | SE@chr3@138697932-138698049@138694907-138698907 | above | 0.0625 | -0.0326 | 0.0544 | 0.0081 | 2.87 | 0.0000 | 0.0000 | 0.0217 | 0.0217 | 139 |
| AKT2 | MSE | unannotated | MSE@chr19@40265222-40265351;40279107-40279252;40279738-40282444@40257054-40285181 | above | 0.9548 | 0.6406 | 0.9468 | 0.0080 | 2.14 | 0.7554 | 0.7911 | 0.8319 | 0.0765 | 143 |
| AKT2 | FIVE | annotated | FIVE@chr19@40265351-40279738@40265351-40285181 | above | 0.0070 | 0.0000 | 0.0000 | 0.0070 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| PIK3CG | FIVE | unannotated | FIVE@chr7@106889344-106905109@106886292-106905109 | above | 0.0070 | 0.0000 | 0.0000 | 0.0070 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 102 |
| AKT2 | MSE | unannotated | MSE@chr19@40268584-40268685;40269423-40269530;40270498-40273630@40265351-40285181 | above | 0.0293 | -0.0088 | 0.0223 | 0.0070 | 2.94 | 0.0028 | 0.0064 | 0.0106 | 0.0078 | 144 |
| MDM2 | SE | annotated | SE@chr12@68823415-68823514@68820374-68824363 | above | 0.0069 | 0.0000 | 0.0000 | 0.0069 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 141 |
| ERBB3 | SE | unannotated | SE@chr12@56158902-56158920@56158711-56159587 | above | 0.0141 | 0.0004 | 0.0076 | 0.0066 | 5.79 | 0.0031 | 0.0038 | 0.0049 | 0.0018 | 144 |
| PIK3CD | THREE | unannotated | THREE@chr1@9710596-9711918@9710596-9715541 | above | 0.0238 | -0.0107 | 0.0178 | 0.0060 | 2.91 | 0.0000 | 0.0031 | 0.0071 | 0.0071 | 143 |
| JAK1 | SE | unannotated | SE@chr1@64848186-64848510@64847675-64850804 | above | 0.0095 | -0.0027 | 0.0044 | 0.0051 | 5.36 | 0.0000 | 0.0000 | 0.0018 | 0.0018 | 144 |
| MDM2 | AFE | unannotated | AFE@chr12@68611052-68648699;68648781-68650400;68650468-68651995;68652051-68654112;68654252-68656306;68656449-68657101;68657217-68659280;68671774-68688962@68687073-68688962 | above | 0.9064 | 0.6121 | 0.9013 | 0.0050 | 2.14 | 0.7205 | 0.7517 | 0.7929 | 0.0723 | 144 |
| RAF1 | SE | annotated | SE@chr3@12599113-12599225@12591792-12599691 | above | 0.0253 | -0.0089 | 0.0205 | 0.0049 | 2.82 | 0.0021 | 0.0046 | 0.0094 | 0.0073 | 144 |
| AKT2 | SE | unannotated | SE@chr19@40279738-40282444@40265351-40285181 | above | 0.0035 | 0.0000 | 0.0000 | 0.0035 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| PIK3R1 | AFE | unannotated | AFE@chr5@68215953-68216064;68217045-68226290;68228199-68273390;68273482-68273939;68274013-68279602;68279733-68280528;68280729-68280927;68281006-68292259@68288751-68292259 | above | 0.9936 | 0.1839 | 0.9901 | 0.0035 | 1.96 | 0.4862 | 0.5976 | 0.6878 | 0.2016 | 134 |
| STAT5A | SE | unannotated | SE@chr17@42288930-42288997@42288598-42289402 | above | 0.0390 | -0.0214 | 0.0357 | 0.0032 | 2.73 | 0.0000 | 0.0000 | 0.0143 | 0.0143 | 140 |
| PIK3R1 | AFE | unannotated | AFE@chr5@68215953-68226290;68227009-68254319;68254491-68273390;68273482-68273939;68274013-68279602;68279733-68280528;68280729-68280927;68281006-68292259@68288751-68292259 | above | 0.9939 | 0.1840 | 0.9910 | 0.0030 | 1.95 | 0.4866 | 0.6005 | 0.6883 | 0.2017 | 134 |
| HDAC7 | FIVE | unannotated | FIVE@chr12@47784217-47785152@47784217-47785387 | above | 0.0025 | 0.0000 | 0.0000 | 0.0025 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 135 |
| STAT1 | ALE | annotated | ALE@chr2@190964694-190970498;190970717-190974830;190974932-190975812;190975887-190976840;190977025-190978856;190979001-190979772;190979866-190980620;190980669-190982383;190982518-190983642;190983740-190984310;190984393-190985619;190985660-190986854;190986947-190987039;190987068-190989615;190989674-190991228;190991320-190995061;190995219-190997856;190998007-190998217@190969749-190998217 | above | 1.0000 | 0.9465 | 0.9975 | 0.0025 | 2.21 | 0.9656 | 0.9718 | 0.9784 | 0.0128 | 144 |
| STAT1 | ALE | unannotated | ALE@chr2@190960067-190970498;190970717-190974830;190974932-190975812;190975887-190976840;190977025-190978856;190979001-190979772;190979866-190980620;190980669-190982383;190982518-190983642;190983740-190984310;190984393-190985619;190985660-190986854;190986947-190987039;190987068-190989615;190989674-190991228;190991320-190995061;190995219-190997856;190998007-190998217@190969749-190998217 | above | 1.0000 | 0.9465 | 0.9975 | 0.0025 | 2.21 | 0.9656 | 0.9718 | 0.9784 | 0.0128 | 144 |
| STAT1 | ALE | unannotated | ALE@chr2@190945657-190946502;190970717-190974830;190974932-190975812;190975887-190976840;190977025-190978856;190979001-190979772;190979866-190980620;190980669-190982383;190982518-190983642;190983740-190984310;190984393-190985619;190985660-190986854;190986947-190987039;190987068-190989615;190989674-190991228;190991320-190995061;190995219-190997856;190998007-190998217@190969749-190998217 | above | 1.0000 | 0.9465 | 0.9975 | 0.0025 | 2.21 | 0.9656 | 0.9718 | 0.9784 | 0.0128 | 144 |
| STAT5A | SE | unannotated | SE@chr17@42288930-42289034@42288598-42289402 | above | 0.0390 | -0.0219 | 0.0365 | 0.0025 | 2.67 | 0.0000 | 0.0000 | 0.0146 | 0.0146 | 140 |
| BTK | FIVE | annotated | FIVE@chrX@101371701-101374430@101371701-101374536 | above | 0.0082 | -0.0035 | 0.0058 | 0.0024 | 3.53 | 0.0000 | 0.0000 | 0.0023 | 0.0023 | 144 |
| STAT1 | ALE | unannotated | ALE@chr2@190945657-190946502;190946566-190974830;190974932-190975812;190975887-190976840;190977025-190978856;190979001-190979772;190979866-190980620;190980669-190982383;190982518-190983642;190983740-190984310;190984393-190985619;190985660-190986854;190986947-190987039;190987068-190989615;190989674-190991228;190991320-190995061;190995219-190997856;190998007-190998217@190969749-190998217 | above | 1.0000 | 0.9431 | 0.9977 | 0.0023 | 2.17 | 0.9636 | 0.9704 | 0.9773 | 0.0137 | 144 |
| MS4A1 | SE | annotated | SE@chr11@60458049-60458208@60455945-60461072 | above | 0.0159 | -0.0020 | 0.0137 | 0.0021 | 2.57 | 0.0039 | 0.0058 | 0.0078 | 0.0039 | 144 |
| STAT1 | ALE | annotated | ALE@chr2@190909000-190974830;190974932-190975812;190975887-190976840;190977025-190978856;190979001-190979772;190979866-190980620;190980669-190982383;190982518-190983642;190983740-190984310;190984393-190985619;190985660-190986854;190986947-190987039;190987068-190989615;190989674-190991228;190991320-190995061;190995219-190997856;190998007-190998217@190969749-190998217 | above | 1.0000 | 0.9461 | 0.9979 | 0.0021 | 2.16 | 0.9655 | 0.9720 | 0.9785 | 0.0129 | 144 |
| STAT1 | ALE | annotated | ALE@chr2@190945657-190974830;190974932-190975812;190975887-190976840;190977025-190978856;190979001-190979772;190979866-190980620;190980669-190982383;190982518-190983642;190983740-190984310;190984393-190985619;190985660-190986854;190986947-190987039;190987068-190989615;190989674-190991228;190991320-190995061;190995219-190997856;190998007-190998217@190969749-190998217 | above | 1.0000 | 0.9461 | 0.9979 | 0.0021 | 2.16 | 0.9655 | 0.9720 | 0.9785 | 0.0129 | 144 |
| STAT1 | ALE | annotated | ALE@chr2@190945657-190974830;190974932-190975812;190975887-190976840;190977025-190978856;190979001-190980620;190980669-190982383;190982518-190983642;190983740-190984310;190984393-190985619;190985660-190986854;190986947-190987039;190987068-190989615;190989674-190991228;190991320-190995061;190995219-190997856;190998007-190998217@190969749-190998217 | above | 1.0000 | 0.9432 | 0.9980 | 0.0020 | 2.15 | 0.9637 | 0.9706 | 0.9774 | 0.0137 | 144 |
| PIK3CD | SE | unannotated | SE@chr1@9550187-9550246@9539747-9553626 | above | 0.0018 | 0.0000 | 0.0000 | 0.0018 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 140 |
| PIK3CD | SE | unannotated | SE@chr1@9550187-9550247@9539747-9553626 | above | 0.0018 | 0.0000 | 0.0000 | 0.0018 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 140 |
| PARP1 | FIVE | annotated | FIVE@chr1@226385680-226386219@226385680-226386326 | above | 0.0017 | 0.0000 | 0.0000 | 0.0017 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| CCND3 | FIVE | unannotated | FIVE@chr6@41937394-41937594@41937394-41940370 | above | 0.0016 | 0.0000 | 0.0000 | 0.0016 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| JAK1 | FIVE | unannotated | FIVE@chr1@64869474-64872515@64869474-64873370 | above | 0.0336 | -0.0193 | 0.0321 | 0.0015 | 2.24 | 0.0000 | 0.0048 | 0.0128 | 0.0128 | 143 |
| HSP90AA1 | AFE | annotated | AFE@chr14@102102085-102139250;102086378-102101875@102086378-102086986 | above | 0.0035 | -0.0010 | 0.0023 | 0.0012 | 3.58 | 0.0002 | 0.0005 | 0.0011 | 0.0008 | 144 |
| CCND3 | SE | unannotated | SE@chr6@41937594-41937784@41937394-41940370 | above | 0.0008 | 0.0000 | 0.0000 | 0.0008 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| HSP90AA1 | AFE | annotated | AFE@chr14@102086378-102139250@102086378-102086986 | above | 0.0005 | 0.0000 | 0.0000 | 0.0005 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 144 |
| AKT2 | SE | annotated | SE@chr19@40265222-40265351@40257054-40285181 | above | 0.9817 | 0.8577 | 0.9812 | 0.0005 | 2.04 | 0.9040 | 0.9186 | 0.9349 | 0.0309 | 144 |
| MS4A1 | THREE | annotated | THREE@chr11@60463121-60463762@60463121-60464288 | above | 0.0115 | -0.0004 | 0.0112 | 0.0003 | 2.04 | 0.0039 | 0.0056 | 0.0068 | 0.0029 | 144 |
| PIK3R4 | FIVE | unannotated | FIVE@chr3@130708492-130716396@130708492-130716558 | below | 0.1364 | 0.9490 | 1.0306 | 0.8126 | -42.32 | 0.9796 | 1.0000 | 1.0000 | 0.0204 | 143 |
| PARP2 | SE | unannotated | SE@chr14@20356590-20356689@20356434-20357051 | below | 0.2033 | 0.9498 | 1.0301 | 0.7465 | -39.34 | 0.9799 | 0.9928 | 1.0000 | 0.0201 | 144 |
| PARP2 | THREE | annotated | THREE@chr14@20357149-20357396@20357149-20357638 | below | 0.0451 | 0.6649 | 1.0497 | 0.6198 | -8.53 | 0.8092 | 0.8655 | 0.9054 | 0.0962 | 144 |
| PARP2 | SE | annotated | SE@chr14@20357396-20357520@20357149-20357638 | below | 0.0415 | 0.6537 | 1.0366 | 0.6122 | -8.46 | 0.7973 | 0.8511 | 0.8930 | 0.0957 | 144 |
| NTRK1 | THREE | unannotated | THREE@chr1@156787174-156791067@156787174-156791665 | below | 0.3636 | 0.9537 | 1.0278 | 0.5901 | -34.36 | 0.9815 | 1.0000 | 1.0000 | 0.0185 | 71 |
| PARP2 | FIVE | annotated | FIVE@chr14@20357520-20357638@20357149-20357638 | below | 0.0379 | 0.6205 | 1.0306 | 0.5826 | -7.81 | 0.7743 | 0.8387 | 0.8768 | 0.1025 | 144 |
| TSC1 | SE | unannotated | SE@chr9@132911002-132911113@132910689-132911453 | below | 0.3714 | 0.9111 | 1.0533 | 0.5397 | -17.68 | 0.9644 | 1.0000 | 1.0000 | 0.0356 | 138 |
| MTOR | SE | unannotated | SE@chr1@11082534-11082878@11081238-11087448 | below | 0.3778 | 0.9062 | 1.0419 | 0.5284 | -17.53 | 0.9570 | 0.9725 | 0.9910 | 0.0339 | 144 |
| MTOR | SE | annotated | SE@chr1@11117004-11117086@11115468-11121246 | below | 0.3916 | 0.8434 | 1.0497 | 0.4518 | -10.78 | 0.9208 | 0.9477 | 0.9723 | 0.0516 | 143 |
| JAK2 | FIVE | unannotated | FIVE@chr9@5066789-5069022@5066712-5069022 | below | 0.5342 | 0.9741 | 1.0156 | 0.4398 | -44.91 | 0.9896 | 1.0000 | 1.0000 | 0.0104 | 139 |
| PIK3R1 | AFE | annotated | AFE@chr5@68288751-68292259@68290834-68292259 | below | 0.0800 | 0.4790 | 1.0840 | 0.3990 | -4.50 | 0.7059 | 0.7600 | 0.8571 | 0.1513 | 109 |
| MTOR | SE | unannotated | SE@chr1@11082688-11082878@11081238-11087448 | below | 0.5529 | 0.9494 | 1.0225 | 0.3965 | -23.67 | 0.9768 | 0.9856 | 0.9951 | 0.0183 | 144 |
| IL6R | SE | unannotated | SE@chr1@154435969-154436062@154435156-154448125 | below | 0.2609 | 0.6552 | 1.1558 | 0.3944 | -5.21 | 0.8429 | 0.9130 | 0.9681 | 0.1251 | 32 |
| TSC1 | FIVE | unannotated | FIVE@chr9@132910689-132911002@132910689-132911453 | below | 0.4211 | 0.8077 | 1.1154 | 0.3866 | -7.53 | 0.9231 | 1.0000 | 1.0000 | 0.0769 | 65 |
| ERBB3 | MSE | unannotated | MSE@chr12@56158902-56158920;56159587-56159730@56158711-56159975 | below | 0.4736 | 0.8577 | 0.9596 | 0.3840 | -17.03 | 0.8959 | 0.9075 | 0.9214 | 0.0255 | 144 |
| TSC1 | MSE | annotated | MSE@chr9@132924815-132924939;132925587-132925739;132927201-132927304@132923492-132928767 | below | 0.6308 | 1.0000 | 1.0000 | 0.3692 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 117 |
| TSC1 | MSE | annotated | MSE@chr9@132924815-132925007;132925587-132925739;132927201-132927304@132923492-132928767 | below | 0.6308 | 1.0000 | 1.0000 | 0.3692 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 117 |
| TSC1 | MSE | annotated | MSE@chr9@132924815-132924906;132925587-132925739;132927201-132927304@132923492-132928767 | below | 0.6364 | 1.0000 | 1.0000 | 0.3636 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 117 |
| ERBB3 | SE | unannotated | SE@chr12@56159595-56159730@56158711-56159975 | below | 0.5638 | 0.8998 | 0.9733 | 0.3360 | -20.25 | 0.9274 | 0.9357 | 0.9457 | 0.0184 | 144 |
| PIK3C2A | SE | unannotated | SE@chr11@17148667-17148787@17147628-17150498 | below | 0.6667 | 1.0000 | 1.0000 | 0.3333 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 131 |
| TSC1 | SE | annotated | SE@chr9@132925587-132925739@132923492-132928767 | below | 0.6757 | 1.0000 | 1.0000 | 0.3243 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 101 |
| TSC1 | SE | annotated | SE@chr9@132927201-132927304@132923492-132928767 | below | 0.7000 | 1.0000 | 1.0000 | 0.3000 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 116 |
| PIK3CD | SE | annotated | SE@chr1@9721444-9721491@9721248-9721761 | below | 0.5581 | 0.8569 | 1.0512 | 0.2987 | -8.23 | 0.9297 | 0.9581 | 0.9783 | 0.0486 | 144 |
| IL6R | SE | annotated | SE@chr1@154435969-154436110@154435156-154448125 | below | 0.4286 | 0.7265 | 1.1198 | 0.2980 | -5.08 | 0.8740 | 0.9285 | 0.9723 | 0.0983 | 74 |
| SMO | SE | annotated | SE@chr7@129209289-129209397@129208851-129210363 | below | 0.6000 | 0.8823 | 1.0706 | 0.2823 | -8.28 | 0.9529 | 0.9897 | 1.0000 | 0.0471 | 98 |
| FGFR4 | SE | unannotated | SE@chr5@177041778-177041870@177041229-177044389 | below | 0.7222 | 1.0000 | 1.0000 | 0.2778 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| CCNE1 | THREE | annotated | THREE@chr19@29821817-29821996@29821817-29822240 | below | 0.4054 | 0.6791 | 1.0295 | 0.2737 | -5.13 | 0.8105 | 0.8548 | 0.8981 | 0.0876 | 143 |
| MAP2K1 | SE | annotated | SE@chr15@66484994-66485191@66481879-66487228 | below | 0.7175 | 0.9826 | 1.0104 | 0.2651 | -40.65 | 0.9931 | 1.0000 | 1.0000 | 0.0069 | 144 |
| PIK3CD | SE | unannotated | SE@chr1@9570258-9570358@9567361-9573346 | below | 0.5245 | 0.7884 | 1.0262 | 0.2638 | -6.50 | 0.8776 | 0.9107 | 0.9370 | 0.0594 | 144 |
| CCNE1 | SE | annotated | SE@chr19@29821996-29822130@29821817-29822240 | below | 0.4430 | 0.7058 | 1.0419 | 0.2628 | -5.14 | 0.8319 | 0.8750 | 0.9159 | 0.0840 | 143 |
| PIK3C2A | SE | unannotated | SE@chr11@17119220-17119313@17118739-17119786 | below | 0.7447 | 1.0000 | 1.0000 | 0.2553 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 136 |
| CCNE1 | SE | unannotated | SE@chr19@29822056-29822130@29821817-29822240 | below | 0.3125 | 0.5653 | 1.0221 | 0.2528 | -4.24 | 0.7366 | 0.7968 | 0.8508 | 0.1142 | 140 |
| MDM2 | SE | unannotated | SE@chr12@68721118-68721177@68719654-68721841 | below | 0.6939 | 0.9404 | 1.0212 | 0.2465 | -14.29 | 0.9707 | 0.9824 | 0.9909 | 0.0202 | 144 |
| PIK3CA | FIVE | unannotated | FIVE@chr3@179201540-179203544@179201418-179203544 | below | 0.7538 | 1.0000 | 1.0000 | 0.2462 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 140 |
| PIK3CD | ALE | unannotated | ALE@chr1@9614925-9622026;9611890-9612986;9610805-9611753;9609911-9610506;9607789-9609840;9602272-9607557;9601454-9602069;9598625-9601105;9597053-9598449;9596010-9596859;9589043-9595890;9581318-9588894;9573412-9579954@9573412-9582299 | below | 0.7155 | 0.9538 | 1.0277 | 0.2383 | -15.41 | 0.9815 | 1.0000 | 1.0000 | 0.0185 | 143 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9570358-9573346@9567361-9573346 | below | 0.5496 | 0.7810 | 1.0317 | 0.2314 | -5.71 | 0.8750 | 0.9073 | 0.9377 | 0.0627 | 144 |
| VEGFA | SE | annotated | SE@chr6@43781956-43782087@43778918-43784541 | below | 0.1034 | 0.3329 | 0.6404 | 0.2295 | -5.06 | 0.4482 | 0.4920 | 0.5251 | 0.0769 | 144 |
| FGFR4 | FIVE | unannotated | FIVE@chr5@177041870-177044389@177041229-177044389 | below | 0.7727 | 1.0000 | 1.0000 | 0.2273 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| HSP90B1 | MSE | unannotated | MSE@chr12@103931711-103931748;103932277-103932418@103931623-103932826 | below | 0.6459 | 0.8730 | 1.0762 | 0.2271 | -6.97 | 0.9492 | 1.0000 | 1.0000 | 0.0508 | 144 |
| ERBB3 | FIVE | annotated | FIVE@chr12@56159730-56159975@56158711-56159975 | below | 0.7210 | 0.9476 | 0.9868 | 0.2266 | -25.06 | 0.9623 | 0.9668 | 0.9721 | 0.0098 | 144 |
| FGFR1 | THREE | unannotated | THREE@chr8@38268461-38268882@38268404-38268882 | below | 0.6471 | 0.8731 | 1.0761 | 0.2261 | -6.44 | 0.9492 | 0.9741 | 1.0000 | 0.0508 | 144 |
| TSC1 | MSE | annotated | MSE@chr9@132925587-132925739;132927201-132927304@132923492-132928767 | below | 0.7831 | 1.0000 | 1.0000 | 0.2169 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 136 |
| TSC1 | SE | annotated | SE@chr9@132925587-132927304@132923492-132928767 | below | 0.7857 | 1.0000 | 1.0000 | 0.2143 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 135 |
| PIK3CD | THREE | annotated | THREE@chr1@9721248-9721444@9721248-9721761 | below | 0.7121 | 0.9255 | 1.0270 | 0.2133 | -10.49 | 0.9636 | 0.9786 | 0.9889 | 0.0254 | 144 |
| VEGFA | THREE | annotated | THREE@chr6@43778918-43781956@43778918-43784541 | below | 0.0714 | 0.2809 | 0.6648 | 0.2095 | -4.19 | 0.4249 | 0.4735 | 0.5209 | 0.0960 | 144 |
| PIK3CD | SE | annotated | SE@chr1@9721444-9721587@9721248-9721761 | below | 0.7260 | 0.9327 | 1.0231 | 0.2067 | -11.19 | 0.9666 | 0.9790 | 0.9892 | 0.0226 | 144 |
| PIK3CD | FIVE | annotated | FIVE@chr1@9721587-9721761@9721248-9721761 | below | 0.7385 | 0.9363 | 1.0222 | 0.1978 | -11.25 | 0.9685 | 0.9800 | 0.9900 | 0.0215 | 144 |
| CCND3 | SE | annotated | SE@chr6@41909269-41909522@41907287-41916785 | below | 0.5263 | 0.7207 | 1.0439 | 0.1944 | -4.37 | 0.8419 | 0.8795 | 0.9227 | 0.0808 | 142 |
| STAT3 | FIVE | annotated | FIVE@chr17@42317224-42322282@42317224-42322285 | below | 0.5534 | 0.7469 | 0.8679 | 0.1935 | -8.46 | 0.7923 | 0.8094 | 0.8225 | 0.0302 | 144 |
| PIK3C2B | AFE | annotated | AFE@chr1@204489931-204490068;204469886-204489816;204465319-204468870@204465319-204466771 | below | 0.8144 | 1.0000 | 1.0000 | 0.1856 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 106 |
| BRAF | MSE | unannotated | MSE@chr7@141010419-141010660;141012045-141012146@141006535-141014911 | below | 0.7805 | 0.9651 | 1.0209 | 0.1846 | -15.22 | 0.9861 | 0.9928 | 1.0000 | 0.0139 | 144 |
| PIK3CA | SE | unannotated | SE@chr3@179327561-179327631@179325322-179328283 | below | 0.8163 | 1.0000 | 1.0000 | 0.1837 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| HSP90B1 | SE | unannotated | SE@chr12@103932281-103932418@103931623-103932826 | below | 0.7323 | 0.9130 | 1.0522 | 0.1807 | -7.69 | 0.9652 | 1.0000 | 1.0000 | 0.0348 | 144 |
| PIK3CD | SE | unannotated | SE@chr1@9723969-9724092@9723292-9724276 | below | 0.7657 | 0.9464 | 1.0181 | 0.1807 | -12.07 | 0.9733 | 0.9822 | 0.9912 | 0.0179 | 144 |
| HSP90B1 | SE | unannotated | SE@chr12@103932279-103932418@103931623-103932826 | below | 0.7348 | 0.9134 | 1.0520 | 0.1786 | -7.65 | 0.9653 | 1.0000 | 1.0000 | 0.0347 | 144 |
| BRAF | MSE | unannotated | MSE@chr7@141010419-141010660;141014551-141014646@141006535-141014911 | below | 0.7907 | 0.9683 | 1.0190 | 0.1776 | -15.97 | 0.9873 | 0.9935 | 1.0000 | 0.0127 | 144 |
| STAT1 | SE | unannotated | SE@chr2@191001074-191003207@190999704-191007563 | below | 0.8273 | 0.9983 | 1.0010 | 0.1709 | -248.18 | 0.9993 | 1.0000 | 1.0000 | 0.0007 | 144 |
| HSP90AA1 | SE | unannotated | SE@chr14@102083034-102083302@102081821-102083546 | below | 0.8108 | 0.9811 | 1.0114 | 0.1703 | -24.73 | 0.9924 | 0.9980 | 1.0000 | 0.0076 | 144 |
| PIK3C2A | SE | unannotated | SE@chr11@17101278-17101434@17099969-17102662 | below | 0.5610 | 0.7291 | 1.0725 | 0.1682 | -4.02 | 0.8579 | 0.9062 | 0.9437 | 0.0858 | 140 |
| BRAF | THREE | annotated | THREE@chr7@140794467-140800362@140794415-140800362 | below | 0.7949 | 0.9625 | 1.0225 | 0.1677 | -13.69 | 0.9850 | 1.0000 | 1.0000 | 0.0150 | 143 |
| PIK3CA | FIVE | unannotated | FIVE@chr3@179327631-179328283@179325322-179328283 | below | 0.8354 | 1.0000 | 1.0000 | 0.1646 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| MAP2K1 | SE | annotated | SE@chr15@66484990-66485191@66481879-66487228 | below | 0.8276 | 0.9915 | 1.0051 | 0.1639 | -50.66 | 0.9966 | 1.0000 | 1.0000 | 0.0034 | 144 |
| FGFR1 | MSE | unannotated | MSE@chr8@38299444-38299590;38303316-38304757;38305248-38305445@38295952-38314647 | below | 0.8367 | 1.0000 | 1.0000 | 0.1633 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 127 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9724092-9724276@9723292-9724276 | below | 0.7913 | 0.9522 | 1.0167 | 0.1609 | -11.98 | 0.9764 | 0.9843 | 0.9925 | 0.0161 | 144 |
| FGFR1 | MSE | unannotated | MSE@chr8@38299444-38299590;38302711-38304757;38305248-38305445@38295952-38314647 | below | 0.8400 | 1.0000 | 1.0000 | 0.1600 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 127 |
| PIK3CA | THREE | unannotated | THREE@chr3@179224187-179224700@179224187-179225962 | below | 0.8444 | 1.0000 | 1.0000 | 0.1556 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT1 | FIVE | annotated | FIVE@chr14@104792722-104793127@104792722-104795484 | below | 0.3939 | 0.5489 | 1.0444 | 0.1549 | -3.28 | 0.7347 | 0.8000 | 0.8586 | 0.1239 | 143 |
| BTK | SE | annotated | SE@chrX@101354570-101354694@101353988-101356052 | below | 0.8175 | 0.9720 | 1.0168 | 0.1544 | -15.73 | 0.9888 | 0.9939 | 1.0000 | 0.0112 | 144 |
| WEE1 | AFE | unannotated | AFE@chr11@9574147-9574192;9574509-9575888@9575375-9575888 | below | 0.5814 | 0.7356 | 1.0851 | 0.1542 | -3.80 | 0.8666 | 0.9130 | 0.9540 | 0.0874 | 135 |
| PIK3CA | SE | unannotated | SE@chr3@179224700-179224821@179224187-179225962 | below | 0.8462 | 1.0000 | 1.0000 | 0.1538 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| FGFR1 | MSE | unannotated | MSE@chr8@38299444-38299590;38304685-38304757;38305248-38305445@38295952-38314647 | below | 0.8491 | 1.0000 | 1.0000 | 0.1509 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 127 |
| CDK4 | THREE | annotated | THREE@chr12@57751736-57752175@57751342-57752175 | below | 0.7854 | 0.9348 | 1.0181 | 0.1494 | -9.21 | 0.9660 | 0.9771 | 0.9868 | 0.0208 | 144 |
| CCND3 | SE | annotated | SE@chr6@41936559-41936695@41936107-41937235 | below | 0.7908 | 0.9399 | 1.0054 | 0.1491 | -10.95 | 0.9644 | 0.9700 | 0.9808 | 0.0164 | 144 |
| HSP90AA1 | MSE | unannotated | MSE@chr14@102082111-102082444;102083034-102083192@102081821-102083546 | below | 0.8399 | 0.9867 | 1.0080 | 0.1468 | -29.92 | 0.9947 | 0.9986 | 1.0000 | 0.0053 | 144 |
| VEGFA | MSE | annotated | MSE@chr6@43780732-43780803;43781956-43782087@43778918-43784541 | below | 0.0488 | 0.1941 | 0.4621 | 0.1454 | -4.16 | 0.2946 | 0.3272 | 0.3616 | 0.0670 | 144 |
| FGFR1 | THREE | annotated | THREE@chr8@38268461-38268882@38267960-38268882 | below | 0.6471 | 0.7914 | 1.0704 | 0.1444 | -4.12 | 0.8960 | 0.9344 | 0.9658 | 0.0698 | 144 |
| STAT1 | MSE | unannotated | MSE@chr2@191010367-191010449;191012908-191013678@191010004-191014018 | below | 0.7955 | 0.9390 | 0.9997 | 0.1435 | -11.49 | 0.9617 | 0.9700 | 0.9769 | 0.0152 | 144 |
| STAT1 | SE | annotated | SE@chr2@190979772-190979866@190979001-190980620 | below | 0.8519 | 0.9940 | 1.0027 | 0.1422 | -67.22 | 0.9973 | 0.9982 | 0.9995 | 0.0022 | 144 |
| STAT1 | MSE | annotated | MSE@chr2@191010367-191010449;191013525-191013678@191010004-191014018 | below | 0.8043 | 0.9408 | 0.9992 | 0.1364 | -11.38 | 0.9627 | 0.9706 | 0.9773 | 0.0146 | 144 |
| FGFR1 | MSE | unannotated | MSE@chr8@38299444-38299590;38304587-38304757;38305248-38305445@38295952-38314647 | below | 0.8644 | 1.0000 | 1.0000 | 0.1356 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 133 |
| HSP90B1 | SE | unannotated | SE@chr12@103932277-103932418@103931623-103932826 | below | 0.8260 | 0.9600 | 1.0240 | 0.1340 | -10.88 | 0.9840 | 1.0000 | 1.0000 | 0.0160 | 144 |
| CDK4 | SE | annotated | SE@chr12@57751500-57751752@57751342-57752175 | below | 0.7749 | 0.9075 | 1.0249 | 0.1325 | -6.54 | 0.9515 | 0.9668 | 0.9809 | 0.0294 | 144 |
| CDK4 | SE | annotated | SE@chr12@57751500-57751659@57751342-57752175 | below | 0.7749 | 0.9071 | 1.0250 | 0.1322 | -6.51 | 0.9514 | 0.9668 | 0.9808 | 0.0295 | 144 |
| CDK4 | SE | annotated | SE@chr12@57751500-57751696@57751342-57752175 | below | 0.7749 | 0.9070 | 1.0252 | 0.1320 | -6.49 | 0.9513 | 0.9668 | 0.9808 | 0.0295 | 144 |
| MDM2 | AFE | annotated | AFE@chr12@68611043-68648699@68621491-68624671;68624873-68648699 | below | 0.8087 | 0.9397 | 1.0024 | 0.1309 | -10.47 | 0.9632 | 0.9730 | 0.9789 | 0.0157 | 144 |
| PIK3CD | SE | unannotated | SE@chr1@9579930-9580234@9573412-9582299 | below | 0.8545 | 0.9849 | 1.0091 | 0.1304 | -24.11 | 0.9940 | 1.0000 | 1.0000 | 0.0060 | 143 |
| RAF1 | MSE | annotated | MSE@chr3@12586275-12586344;12587591-12587637@12585253-12590798 | below | 0.8706 | 1.0000 | 1.0000 | 0.1294 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| STAT1 | SE | unannotated | SE@chr2@191012908-191013678@191010004-191014018 | below | 0.8286 | 0.9579 | 1.0000 | 0.1293 | -14.30 | 0.9737 | 0.9793 | 0.9842 | 0.0105 | 144 |
| MDM2 | AFE | unannotated | AFE@chr12@68611043-68648699@68611104-68611413;68624873-68648699 | below | 0.8132 | 0.9414 | 1.0022 | 0.1282 | -10.51 | 0.9642 | 0.9730 | 0.9794 | 0.0152 | 144 |
| PIK3CA | THREE | unannotated | THREE@chr3@179368103-179375220@179368103-179377042 | below | 0.8718 | 1.0000 | 1.0000 | 0.1282 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| ERBB3 | SE | annotated | SE@chr12@56142285-56142425@56139013-56142578 | below | 0.7848 | 0.9100 | 1.0131 | 0.1252 | -6.99 | 0.9487 | 0.9650 | 0.9744 | 0.0258 | 144 |
| BRAF | FIVE | unannotated | FIVE@chr7@140749418-140753275@140749418-140754112 | below | 0.8750 | 1.0000 | 1.0000 | 0.1250 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| PIK3CA | SE | unannotated | SE@chr3@179375220-179375341@179368103-179377042 | below | 0.8750 | 1.0000 | 1.0000 | 0.1250 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| STAT5A | SE | unannotated | SE@chr17@42289866-42290022@42289539-42295619 | below | 0.8793 | 1.0000 | 1.0000 | 0.1207 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 140 |
| MDM2 | THREE | annotated | THREE@chr12@68692112-68696819@68692112-68696851 | below | 0.8030 | 0.9221 | 1.0467 | 0.1191 | -5.88 | 0.9689 | 0.9860 | 1.0000 | 0.0311 | 144 |
| STAT5A | SE | unannotated | SE@chr17@42289803-42292061@42289539-42295619 | below | 0.8814 | 1.0000 | 1.0000 | 0.1186 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 142 |
| STAT5A | SE | unannotated | SE@chr17@42291972-42292061@42289539-42295619 | below | 0.8824 | 1.0000 | 1.0000 | 0.1176 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 142 |
| PIK3R4 | THREE | unannotated | THREE@chr3@130736002-130744486@130735932-130744486 | below | 0.8824 | 1.0000 | 1.0000 | 0.1176 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 139 |
| CCND3 | THREE | annotated | THREE@chr6@41909522-41916785@41907287-41916785 | below | 0.6250 | 0.7391 | 1.0539 | 0.1141 | -3.47 | 0.8571 | 0.8980 | 0.9358 | 0.0787 | 143 |
| HSP90B1 | FIVE | unannotated | FIVE@chr12@103932418-103932826@103931623-103932826 | below | 0.8430 | 0.9555 | 1.0267 | 0.1124 | -8.81 | 0.9822 | 1.0000 | 1.0000 | 0.0178 | 144 |
| VEGFA | SE | annotated | SE@chr6@43781956-43782052@43778918-43784541 | below | 0.0370 | 0.1487 | 0.4742 | 0.1116 | -3.36 | 0.2707 | 0.3102 | 0.3521 | 0.0814 | 144 |
| PIK3CD | MSE | unannotated | MSE@chr1@9556182-9556257;9567284-9567361;9570258-9570358@9553805-9573346 | below | 0.8947 | 1.0000 | 1.0000 | 0.1053 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| STAT1 | SE | annotated | SE@chr2@191010367-191013678@191010004-191014018 | below | 0.8537 | 0.9587 | 1.0000 | 0.1050 | -12.20 | 0.9742 | 0.9798 | 0.9845 | 0.0103 | 144 |
| VEGFA | MSE | annotated | MSE@chr6@43780732-43780785;43781956-43782087@43778918-43784541 | below | 0.0488 | 0.1528 | 0.4269 | 0.1040 | -3.58 | 0.2556 | 0.2938 | 0.3241 | 0.0685 | 144 |
| CDK4 | SE | annotated | SE@chr12@57751500-57751736@57751342-57752175 | below | 0.8406 | 0.9443 | 1.0152 | 0.1037 | -7.89 | 0.9709 | 0.9804 | 0.9886 | 0.0177 | 144 |
| PIK3R1 | SE | annotated | SE@chr5@68273939-68274013@68273482-68279602 | below | 0.8965 | 1.0000 | 1.0000 | 0.1035 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 137 |
| PIK3CG | FIVE | unannotated | FIVE@chr7@106884266-106886135@106883163-106886135 | below | 0.8971 | 1.0000 | 1.0000 | 0.1029 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 113 |
| VEGFA | MSE | annotated | MSE@chr6@43780732-43780854;43781956-43782087@43778918-43784541 | below | 0.0488 | 0.1514 | 0.4104 | 0.1026 | -3.66 | 0.2485 | 0.2856 | 0.3133 | 0.0648 | 144 |
| PIK3C2B | AFE | annotated | AFE@chr1@204469886-204494356;204465319-204468870@204465319-204466771 | below | 0.8974 | 1.0000 | 1.0000 | 0.1026 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 127 |
| HSP90AA1 | MSE | unannotated | MSE@chr14@102082111-102082444;102083034-102083302@102081821-102083546 | below | 0.8888 | 0.9907 | 1.0056 | 0.1020 | -29.69 | 0.9963 | 0.9990 | 1.0000 | 0.0037 | 144 |
| PIK3CD | SE | unannotated | SE@chr1@9560971-9570358@9553805-9573346 | below | 0.8986 | 1.0000 | 1.0000 | 0.1014 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 141 |
| STAT1 | SE | annotated | SE@chr2@190998217-190998308@190998007-190999626 | below | 0.8810 | 0.9821 | 1.0001 | 0.1011 | -24.34 | 0.9888 | 0.9909 | 0.9934 | 0.0045 | 144 |
| TSC1 | SE | annotated | SE@chr9@132925587-132925739@132923492-132927201 | below | 0.7377 | 0.8387 | 1.0968 | 0.1010 | -3.55 | 0.9355 | 0.9669 | 1.0000 | 0.0645 | 136 |
| PIK3CA | SE | unannotated | SE@chr3@179325042-179325322@179323291-179328283 | below | 0.8994 | 1.0000 | 1.0000 | 0.1006 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 40 |
| PIK3R1 | FIVE | annotated | FIVE@chr5@68274013-68279602@68273482-68279602 | below | 0.9002 | 1.0000 | 1.0000 | 0.0998 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 137 |
| STAT1 | SE | annotated | SE@chr2@191001074-191001163@190999704-191007563 | below | 0.9004 | 0.9991 | 1.0005 | 0.0987 | -278.36 | 0.9996 | 1.0000 | 1.0000 | 0.0004 | 144 |
| BTK | FIVE | annotated | FIVE@chrX@101353988-101354630@101353988-101356052 | below | 0.8870 | 0.9851 | 1.0089 | 0.0981 | -18.39 | 0.9940 | 0.9966 | 1.0000 | 0.0060 | 144 |
| AKT1 | MSE | unannotated | MSE@chr14@104793127-104793304;104794119-104794261@104792722-104795011 | below | 0.7123 | 0.8100 | 1.1140 | 0.0977 | -3.79 | 0.9240 | 1.0000 | 1.0000 | 0.0760 | 114 |
| AKT1 | MSE | unannotated | MSE@chr14@104793127-104793304;104794119-104794716@104792722-104795011 | below | 0.7123 | 0.8100 | 1.1140 | 0.0977 | -3.79 | 0.9240 | 1.0000 | 1.0000 | 0.0760 | 114 |
| PIK3CG | SE | unannotated | SE@chr7@106884155-106884266@106883163-106886135 | below | 0.9026 | 1.0000 | 1.0000 | 0.0974 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 110 |
| MDM2 | AFE | annotated | AFE@chr12@68611052-68648699@68621491-68624671;68624873-68648699 | below | 0.7328 | 0.8291 | 1.0127 | 0.0963 | -4.11 | 0.8980 | 0.9214 | 0.9438 | 0.0459 | 144 |
| MDM2 | AFE | unannotated | AFE@chr12@68611052-68648699@68611104-68611413;68624873-68648699 | below | 0.7385 | 0.8333 | 1.0102 | 0.0949 | -4.14 | 0.8996 | 0.9214 | 0.9438 | 0.0442 | 144 |
| STAT1 | FIVE | annotated | FIVE@chr2@190999704-191001074@190999704-191007563 | below | 0.9048 | 0.9991 | 1.0005 | 0.0944 | -273.69 | 0.9997 | 1.0000 | 1.0000 | 0.0003 | 144 |
| IL6R | THREE | unannotated | THREE@chr1@154448171-154449911@154448171-154454488 | below | 0.9070 | 1.0000 | 1.0000 | 0.0930 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 65 |
| BTK | SE | annotated | SE@chrX@101354630-101354694@101353988-101356052 | below | 0.8937 | 0.9852 | 1.0089 | 0.0915 | -17.42 | 0.9941 | 0.9968 | 1.0000 | 0.0059 | 144 |
| PIK3C3 | MSE | unannotated | MSE@chr18@42057883-42058051;42059795-42064830@42049605-42067388 | below | 0.9091 | 1.0000 | 1.0000 | 0.0909 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CA | MSE | unannotated | MSE@chr3@179324950-179324993;179327561-179327631@179323291-179328283 | below | 0.9094 | 1.0000 | 1.0000 | 0.0906 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 135 |
| STAT5A | MSE | unannotated | MSE@chr17@42289866-42289918;42289964-42290022;42291972-42292061@42289539-42295619 | below | 0.9097 | 1.0000 | 1.0000 | 0.0903 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 142 |
| TSC1 | SE | annotated | SE@chr9@132903651-132903802@132902787-132904411 | below | 0.8235 | 0.9138 | 1.0517 | 0.0903 | -5.12 | 0.9655 | 1.0000 | 1.0000 | 0.0345 | 129 |
| RAF1 | SE | annotated | SE@chr3@12586275-12587637@12585253-12590798 | below | 0.9098 | 1.0000 | 1.0000 | 0.0902 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RPTOR | MSE | unannotated | MSE@chr17@80917653-80919608;80922724-80922827@80908929-80923490 | below | 0.9118 | 1.0000 | 1.0000 | 0.0882 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 79 |
| FGFR1 | FIVE | unannotated | FIVE@chr8@38299590-38304587@38299590-38304685 | below | 0.7143 | 0.8019 | 1.1188 | 0.0876 | -3.13 | 0.9208 | 0.9626 | 1.0000 | 0.0792 | 134 |
| AKT1 | SE | annotated | SE@chr14@104793127-104793210@104792722-104795484 | below | 0.2593 | 0.3464 | 1.0059 | 0.0872 | -2.58 | 0.5938 | 0.6852 | 0.7586 | 0.1649 | 134 |
| STAT2 | SE | annotated | SE@chr12@56351292-56351450@56351190-56354466 | below | 0.8442 | 0.9299 | 1.0294 | 0.0857 | -5.43 | 0.9672 | 0.9794 | 0.9921 | 0.0249 | 144 |
| PIK3R6 | FIVE | annotated | FIVE@chr17@8836923-8837803@8836923-8837819 | below | 0.8750 | 0.9605 | 1.0063 | 0.0855 | -9.53 | 0.9777 | 0.9841 | 0.9891 | 0.0114 | 144 |
| PIK3CG | MSE | unannotated | MSE@chr7@106867550-106868255;106868289-106869556@106865776-106872537 | below | 0.9148 | 1.0000 | 1.0000 | 0.0852 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 34 |
| AKT1 | MSE | unannotated | MSE@chr14@104793127-104793304;104794144-104794716@104792722-104795011 | below | 0.7123 | 0.7973 | 1.1216 | 0.0850 | -3.55 | 0.9189 | 1.0000 | 1.0000 | 0.0811 | 109 |
| PIK3C3 | ALE | unannotated | ALE@chr18@42077806-42081123;42067513-42077638;42064830-42067388;42058051-42064740;42049605-42057883;42048544-42049531;42043817-42045374;42040741-42043733;42038850-42040677;42037820-42038781;42033957-42037692;42029441-42033826;42027548-42029325;42020705-42027443;42015566-42020638;42013596-42015476;42004541-42013442;41996730-42004356;41995994-41996638;41993341-41995890;41990554-41993270;41987898-41990459;41985107-41987812;41970456-41984880;41962632-41970327@41962632-41967069 | below | 0.9151 | 1.0000 | 1.0000 | 0.0849 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3C3 | ALE | unannotated | ALE@chr18@42049605-42049868;42043817-42049531;42040741-42043733;42038850-42040677;42037820-42038781;42033957-42037692;42029441-42033826;42027548-42029325;42020705-42027443;42015566-42020638;42013596-42015476;42004541-42013442;41997087-42004356;41996730-41997007;41995994-41996638;41993830-41995890;41993341-41993621;41990554-41993270;41987898-41990459;41970456-41987812;41962632-41970327@41962632-41967069 | below | 0.9155 | 1.0000 | 1.0000 | 0.0845 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3C3 | ALE | unannotated | ALE@chr18@42077806-42081123;42067513-42077638;42064830-42067388;42058051-42064740;42049605-42057883;42048544-42049531;42043817-42045374;42038850-42043733;42037820-42038781;42033957-42037692;42029441-42033826;42027548-42029325;42020705-42027443;42015566-42020638;42013596-42015476;42004541-42013442;41996730-42004356;41995994-41996638;41993341-41995890;41990554-41993270;41987898-41990459;41970456-41987812;41962632-41970327@41962632-41967069 | below | 0.9183 | 1.0000 | 1.0000 | 0.0817 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3C3 | SE | unannotated | SE@chr18@42064740-42064830@42049605-42067388 | below | 0.9184 | 1.0000 | 1.0000 | 0.0816 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3C3 | ALE | unannotated | ALE@chr18@42077806-42081123;42067513-42077638;42064830-42067388;42058051-42064740;42049605-42057883;42043817-42049531;42043412-42043733;42040741-42043275;42038850-42040677;42037820-42038781;42033957-42037692;42029441-42033826;42027548-42029325;42020705-42027443;42015566-42020638;42013596-42015476;42004541-42013442;41996730-42004356;41995994-41996638;41993341-41995890;41990554-41993270;41987898-41990459;41970456-41987812;41962632-41970327@41962632-41967069 | below | 0.9189 | 1.0000 | 1.0000 | 0.0811 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BTK | SE | annotated | SE@chrX@101354630-101354694@101353988-101356784 | below | 0.9189 | 1.0000 | 1.0000 | 0.0811 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| TSC1 | SE | annotated | SE@chr9@132903651-132903817@132902787-132904411 | below | 0.8750 | 0.9558 | 1.0265 | 0.0808 | -7.06 | 0.9823 | 1.0000 | 1.0000 | 0.0177 | 141 |
| PIK3C3 | ALE | unannotated | ALE@chr18@42067513-42087964;42064830-42067388;42058051-42064740;42049605-42057883;42048544-42049531;42040741-42040881;42038850-42040677;42037820-42038781;42029441-42037692;42027548-42029325;42020705-42027443;42015566-42020638;42013596-42015476;42004541-42013442;41996730-42004356;41995994-41996638;41993341-41995890;41990554-41993270;41987898-41990459;41970456-41987812;41962632-41970327@41962632-41967069 | below | 0.9193 | 1.0000 | 1.0000 | 0.0807 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RAF1 | MSE | annotated | MSE@chr3@12585681-12585781;12587591-12587637@12585253-12590798 | below | 0.9195 | 1.0000 | 1.0000 | 0.0805 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RAF1 | MSE | annotated | MSE@chr3@12585681-12585819;12587591-12587637@12585253-12590798 | below | 0.9199 | 1.0000 | 1.0000 | 0.0801 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| IL6R | SE | unannotated | SE@chr1@154449911-154449980@154448171-154465134 | below | 0.9200 | 1.0000 | 1.0000 | 0.0800 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 21 |
| PIK3CG | MSE | unannotated | MSE@chr7@106865565-106865776;106867550-106869556@106865426-106872537 | below | 0.9226 | 1.0000 | 1.0000 | 0.0774 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 34 |
| AKT1 | MSE | unannotated | MSE@chr14@104793127-104793304;104793682-104794716@104792722-104795011 | below | 0.7200 | 0.7973 | 1.1216 | 0.0773 | -3.45 | 0.9189 | 1.0000 | 1.0000 | 0.0811 | 109 |
| TSC1 | MSE | annotated | MSE@chr9@132910571-132910689;132911002-132911113@132907370-132911453 | below | 0.9231 | 1.0000 | 1.0000 | 0.0769 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 137 |
| PIK3R4 | SE | unannotated | SE@chr3@130728463-130728684@130723587-130730308 | below | 0.9231 | 1.0000 | 1.0000 | 0.0769 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 142 |
| JAK2 | AFE | unannotated | AFE@chr9@4985788-4985940;4987522-5021963;5022213-5029783@5028047-5029783 | below | 0.9237 | 1.0000 | 1.0000 | 0.0763 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 89 |
| IL6R | SE | unannotated | SE@chr1@154449911-154449980@154448171-154454488 | below | 0.9238 | 1.0000 | 1.0000 | 0.0762 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 65 |
| BRAF | SE | unannotated | SE@chr7@141010419-141010660@141006535-141014911 | below | 0.9073 | 0.9830 | 1.0102 | 0.0757 | -13.15 | 0.9932 | 0.9967 | 1.0000 | 0.0068 | 144 |
| JAK2 | AFE | unannotated | AFE@chr9@4985173-4985940;4986148-5021963;5022213-5029783@5028047-5029783 | below | 0.9244 | 1.0000 | 1.0000 | 0.0756 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 89 |
| ERBB3 | FIVE | unannotated | FIVE@chr12@56143333-56143580@56143148-56143580 | below | 0.9245 | 1.0000 | 1.0000 | 0.0755 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3C3 | ALE | unannotated | ALE@chr18@42077806-42081123;42067513-42077638;42064830-42067388;42058051-42064740;42049605-42057883;42043817-42049531;42040741-42043733;42038850-42040677;42037820-42038781;42033957-42037692;42029441-42033826;42027548-42029325;42020705-42027443;42015566-42020638;42013596-42015476;42004541-42013442;41996730-42004356;41995994-41996638;41993341-41995890;41990554-41993270;41987898-41990459;41970456-41987812;41962632-41970327@41962632-41967069 | below | 0.9245 | 1.0000 | 1.0000 | 0.0755 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3C3 | ALE | unannotated | ALE@chr18@42036090-42037692;42033957-42035977;42029441-42033826;42027548-42029325;42020705-42027443;42015566-42020638;42013596-42015476;42004541-42013442;41996730-42004356;41995994-41996638;41993341-41995890;41990554-41993270;41987898-41990459;41970456-41987812;41962632-41970327@41962632-41967069 | below | 0.9250 | 1.0000 | 1.0000 | 0.0750 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9724421-9724804@9724405-9724804 | below | 0.8889 | 0.9634 | 1.0085 | 0.0745 | -8.69 | 0.9803 | 0.9867 | 0.9916 | 0.0113 | 144 |
| PIK3CD | THREE | unannotated | THREE@chr1@9573412-9579954@9573412-9582299 | below | 0.9196 | 0.9937 | 1.0038 | 0.0741 | -32.09 | 0.9975 | 1.0000 | 1.0000 | 0.0025 | 144 |
| PIK3CD | SE | unannotated | SE@chr1@9579954-9580234@9573412-9582299 | below | 0.9206 | 0.9938 | 1.0037 | 0.0733 | -32.19 | 0.9975 | 1.0000 | 1.0000 | 0.0025 | 144 |
| PIK3C3 | ALE | unannotated | ALE@chr18@42085921-42085966;42067513-42081123;42064830-42067388;42058051-42064740;42049605-42057883;42043817-42049531;42040741-42043733;42038850-42040677;42037820-42038781;42033957-42037692;42029441-42033826;42027548-42029325;42020705-42027443;42015566-42020638;42013596-42015476;42004541-42013442;41996730-42004356;41995994-41996638;41993341-41995890;41990554-41993270;41987898-41990459;41970456-41987812;41962632-41970327@41962632-41967069 | below | 0.9274 | 1.0000 | 1.0000 | 0.0726 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT1 | MSE | unannotated | MSE@chr14@104793127-104793210;104794119-104794261@104792722-104795011 | below | 0.7308 | 0.8032 | 1.1181 | 0.0725 | -3.42 | 0.9213 | 1.0000 | 1.0000 | 0.0787 | 112 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9580234-9582299@9573412-9582299 | below | 0.9215 | 0.9939 | 1.0037 | 0.0724 | -32.25 | 0.9976 | 1.0000 | 1.0000 | 0.0024 | 144 |
| AKT1 | SE | unannotated | SE@chr14@104793127-104793292@104792722-104795484 | below | 0.2453 | 0.3176 | 1.0190 | 0.0724 | -2.45 | 0.5806 | 0.6744 | 0.7560 | 0.1753 | 132 |
| AKT1 | SE | unannotated | SE@chr14@104793127-104794716@104792722-104795484 | below | 0.2453 | 0.3176 | 1.0190 | 0.0724 | -2.45 | 0.5806 | 0.6744 | 0.7560 | 0.1753 | 132 |
| ERBB3 | SE | unannotated | SE@chr12@56143228-56143333@56143148-56143580 | below | 0.9280 | 1.0000 | 1.0000 | 0.0720 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3C3 | MSE | unannotated | MSE@chr18@42040677-42040741;42043275-42043412@42038850-42043733 | below | 0.9286 | 1.0000 | 1.0000 | 0.0714 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| TSC1 | SE | annotated | SE@chr9@132904411-132904454@132903817-132905581 | below | 0.9286 | 1.0000 | 1.0000 | 0.0714 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 137 |
| IL6R | SE | unannotated | SE@chr1@154454488-154454581@154448171-154465134 | below | 0.9286 | 1.0000 | 1.0000 | 0.0714 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 30 |
| AKT1 | MSE | unannotated | MSE@chr14@104793127-104793210;104794119-104794716@104792722-104795011 | below | 0.7308 | 0.8013 | 1.1192 | 0.0705 | -3.39 | 0.9205 | 1.0000 | 1.0000 | 0.0795 | 112 |
| FGFR1 | SE | annotated | SE@chr8@38268371-38268461@38267960-38268882 | below | 0.7551 | 0.8256 | 1.0571 | 0.0705 | -3.22 | 0.9124 | 0.9418 | 0.9703 | 0.0579 | 144 |
| PIK3C3 | ALE | unannotated | ALE@chr18@42049605-42081123;42043817-42049531;42040741-42043733;42038850-42040677;42037820-42038781;42033957-42037692;42029441-42033826;42027548-42029325;42020705-42027443;42015566-42020638;42013596-42015476;42004541-42013442;41996730-42004356;41995994-41996638;41993341-41995890;41990554-41993270;41987898-41990459;41970456-41987812;41962632-41970327@41962632-41967069 | below | 0.9296 | 1.0000 | 1.0000 | 0.0704 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT1 | SE | annotated | SE@chr14@104793127-104793304@104792722-104795484 | below | 0.2593 | 0.3287 | 1.0356 | 0.0694 | -2.41 | 0.5938 | 0.6854 | 0.7705 | 0.1767 | 136 |
| STAT5A | MSE | unannotated | MSE@chr17@42289866-42290022;42291972-42292061@42289539-42295619 | below | 0.9307 | 1.0000 | 1.0000 | 0.0693 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 142 |
| MAP2K2 | THREE | annotated | THREE@chr19@4099414-4101019@4099378-4101019 | below | 0.9084 | 0.9776 | 1.0057 | 0.0692 | -11.91 | 0.9882 | 0.9921 | 0.9952 | 0.0070 | 144 |
| PIK3C3 | ALE | unannotated | ALE@chr18@42013463-42087603;42004541-42013442;41996730-42004356;41995994-41996638;41993341-41995890;41990554-41993270;41987898-41990459;41970456-41987812;41962632-41970327@41962632-41967069 | below | 0.9309 | 1.0000 | 1.0000 | 0.0691 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3C3 | SE | unannotated | SE@chr18@42021202-42027548@42020705-42029325 | below | 0.9310 | 1.0000 | 1.0000 | 0.0690 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| TSC1 | FIVE | annotated | FIVE@chr9@132900837-132901589@132900837-132901631 | below | 0.7429 | 0.8112 | 1.0526 | 0.0684 | -3.13 | 0.9017 | 0.9314 | 0.9621 | 0.0603 | 142 |
| IL6R | MSE | unannotated | MSE@chr1@154448706-154448808;154449911-154449980;154454488-154454581@154448171-154465134 | below | 0.9316 | 1.0000 | 1.0000 | 0.0684 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 21 |
| AKT1 | SE | annotated | SE@chr14@104793127-104794261@104792722-104795484 | below | 0.2488 | 0.3161 | 1.0215 | 0.0673 | -2.41 | 0.5806 | 0.6744 | 0.7570 | 0.1764 | 132 |
| STAT1 | SE | unannotated | SE@chr2@191013525-191013674@191010004-191014018 | below | 0.8983 | 0.9648 | 1.0028 | 0.0665 | -9.04 | 0.9790 | 0.9841 | 0.9885 | 0.0095 | 144 |
| PIK3R5 | MSE | unannotated | MSE@chr17@8887537-8887683;8888171-8888891@8887221-8889139 | below | 0.9338 | 1.0000 | 1.0000 | 0.0662 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 139 |
| RAF1 | MSE | annotated | MSE@chr3@12585681-12585799;12587591-12587637@12585253-12590798 | below | 0.9349 | 1.0000 | 1.0000 | 0.0651 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT1 | AFE | unannotated | AFE@chr14@104793292-104795484;104792722-104793127@104792722-104795011 | below | 0.7879 | 0.8529 | 1.0882 | 0.0651 | -3.61 | 0.9412 | 1.0000 | 1.0000 | 0.0588 | 130 |
| AKT1 | SE | unannotated | SE@chr14@104793127-104793304@104792722-104795011 | below | 0.7879 | 0.8529 | 1.0882 | 0.0651 | -3.61 | 0.9412 | 1.0000 | 1.0000 | 0.0588 | 130 |
| AKT1 | SE | unannotated | SE@chr14@104793127-104794261@104792722-104795011 | below | 0.7879 | 0.8529 | 1.0882 | 0.0651 | -3.61 | 0.9412 | 1.0000 | 1.0000 | 0.0588 | 130 |
| AKT1 | SE | unannotated | SE@chr14@104793127-104794716@104792722-104795011 | below | 0.7879 | 0.8529 | 1.0882 | 0.0651 | -3.61 | 0.9412 | 1.0000 | 1.0000 | 0.0588 | 131 |
| IL6R | MSE | unannotated | MSE@chr1@154449911-154449980;154454410-154454581@154448171-154465134 | below | 0.9355 | 1.0000 | 1.0000 | 0.0645 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 37 |
| IL6R | MSE | unannotated | MSE@chr1@154449911-154454171;154454488-154454581@154448171-154465134 | below | 0.9355 | 1.0000 | 1.0000 | 0.0645 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 38 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9567361-9573346@9553805-9573346 | below | 0.9356 | 1.0000 | 1.0000 | 0.0644 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 30 |
| PIK3CG | AFE | unannotated | AFE@chr7@106865350-106868242;106869556-106872537@106865426-106872537 | below | 0.9362 | 1.0000 | 1.0000 | 0.0638 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 54 |
| TSC1 | MSE | annotated | MSE@chr9@132910571-132910692;132911002-132911113@132907370-132911453 | below | 0.9362 | 1.0000 | 1.0000 | 0.0638 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 139 |
| PIK3C3 | MSE | unannotated | MSE@chr18@42057883-42058051;42064740-42064830@42049605-42067388 | below | 0.9362 | 1.0000 | 1.0000 | 0.0638 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| TSC1 | FIVE | annotated | FIVE@chr9@132923492-132925587@132923492-132927201 | below | 0.7500 | 0.8132 | 1.1121 | 0.0632 | -2.83 | 0.9253 | 0.9615 | 1.0000 | 0.0747 | 139 |
| IL6R | MSE | unannotated | MSE@chr1@154449911-154449980;154454073-154454581@154448171-154465134 | below | 0.9368 | 1.0000 | 1.0000 | 0.0632 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 37 |
| JAK2 | AFE | unannotated | AFE@chr9@4985630-4985940;4986022-5014189;5022213-5029783@5028047-5029783 | below | 0.9371 | 1.0000 | 1.0000 | 0.0629 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 118 |
| JAK2 | AFE | unannotated | AFE@chr9@4985630-4985940;5014281-5021963;5022213-5029783@5028047-5029783 | below | 0.9371 | 1.0000 | 1.0000 | 0.0629 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 118 |
| PIK3CD | THREE | unannotated | THREE@chr1@9722356-9722528@9722356-9722557 | below | 0.9241 | 0.9867 | 1.0080 | 0.0626 | -14.26 | 0.9947 | 1.0000 | 1.0000 | 0.0053 | 144 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326483-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40282561-40282667;40265351-40279107 | below | 0.6871 | 0.7489 | 1.0693 | 0.0618 | -2.82 | 0.8691 | 0.9127 | 0.9492 | 0.0801 | 140 |
| AURKB | SE | annotated | SE@chr17@8206750-8206934@8206639-8207318 | below | 0.8769 | 0.9361 | 1.0190 | 0.0592 | -4.84 | 0.9672 | 0.9773 | 0.9879 | 0.0207 | 144 |
| AKT1 | SE | unannotated | SE@chr14@104793127-104793210@104792722-104795011 | below | 0.7941 | 0.8529 | 1.0882 | 0.0588 | -3.50 | 0.9412 | 1.0000 | 1.0000 | 0.0588 | 130 |
| PIK3CG | SE | unannotated | SE@chr7@106867550-106869556@106865776-106872537 | below | 0.9415 | 1.0000 | 1.0000 | 0.0585 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 61 |
| BTK | MSE | annotated | MSE@chrX@101354630-101354694;101356052-101356349@101353988-101356784 | below | 0.9418 | 1.0000 | 1.0000 | 0.0582 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RPTOR | FIVE | unannotated | FIVE@chr17@80962577-80962928@80961480-80962928 | below | 0.9434 | 1.0000 | 1.0000 | 0.0566 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 142 |
| BTK | SE | annotated | SE@chrX@101356052-101356268@101353988-101356784 | below | 0.9439 | 1.0000 | 1.0000 | 0.0561 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CB | ALE | unannotated | ALE@chr3@138679458-138681967;138684803-138688875;138688974-138691000;138691143-138694786;138698049-138698907;138699095-138704443;138704493-138707159;138707289-138712208;138712304-138714468;138714719-138733361@138732692-138733361 | below | 0.9441 | 1.0000 | 1.0000 | 0.0559 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 137 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326483-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40282444-40285181;40279252-40279738;40265351-40279107 | below | 0.7530 | 0.8089 | 1.0591 | 0.0558 | -2.95 | 0.9027 | 0.9373 | 0.9652 | 0.0625 | 140 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9589043-9595890@9580234-9595890 | below | 0.9444 | 1.0000 | 1.0000 | 0.0556 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 73 |
| TSC1 | SE | unannotated | SE@chr9@132910571-132910689@132907370-132911453 | below | 0.9444 | 1.0000 | 1.0000 | 0.0556 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 120 |
| TSC2 | THREE | annotated | THREE@chr16@2086379-2086732@2086379-2086767 | below | 0.9446 | 1.0000 | 1.0000 | 0.0554 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RAF1 | SE | annotated | SE@chr3@12585681-12587637@12585253-12590798 | below | 0.9449 | 1.0000 | 1.0000 | 0.0551 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | THREE | annotated | THREE@chr1@9607789-9609840@9607789-9610506 | below | 0.6818 | 0.7368 | 1.1579 | 0.0550 | -2.49 | 0.8947 | 0.9444 | 1.0000 | 0.1053 | 139 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326483-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40273630-40274160;40268685-40269423;40265351-40268584 | below | 0.8206 | 0.8756 | 1.0464 | 0.0550 | -3.39 | 0.9397 | 0.9651 | 0.9824 | 0.0427 | 140 |
| PIK3CD | MSE | unannotated | MSE@chr1@9556182-9556257;9567284-9567361;9573346-9573412@9553805-9579954 | below | 0.9454 | 1.0000 | 1.0000 | 0.0546 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 137 |
| MTOR | SE | annotated | SE@chr1@11150126-11150226@11146791-11157152 | below | 0.9455 | 1.0000 | 1.0000 | 0.0545 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 135 |
| PIK3CA | MSE | unannotated | MSE@chr3@179324950-179325322;179327561-179327631@179323291-179328283 | below | 0.9459 | 1.0000 | 1.0000 | 0.0541 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CG | SE | annotated | SE@chr7@106867550-106869556@106865426-106872537 | below | 0.9461 | 1.0000 | 1.0000 | 0.0539 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 62 |
| PIK3CA | MSE | unannotated | MSE@chr3@179325046-179325322;179327561-179327631@179323291-179328283 | below | 0.9462 | 1.0000 | 1.0000 | 0.0538 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9570358-9573346@9553805-9573346 | below | 0.9466 | 1.0000 | 1.0000 | 0.0534 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RPTOR | SE | unannotated | SE@chr17@80962461-80962577@80961480-80962928 | below | 0.9469 | 1.0000 | 1.0000 | 0.0531 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| JAK2 | AFE | unannotated | AFE@chr9@4984765-5021963;5022213-5029783@5028047-5029783 | below | 0.9478 | 1.0000 | 1.0000 | 0.0522 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 123 |
| JAK2 | AFE | unannotated | AFE@chr9@4985630-5021963;5022213-5029783@5028047-5029783 | below | 0.9478 | 1.0000 | 1.0000 | 0.0522 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 124 |
| JAK2 | AFE | unannotated | AFE@chr9@5001477-5021963;5022213-5029783@5028047-5029783 | below | 0.9478 | 1.0000 | 1.0000 | 0.0522 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 122 |
| JAK2 | AFE | unannotated | AFE@chr9@4985788-4985940;4986022-5021963;5022213-5029783@5028047-5029783 | below | 0.9483 | 1.0000 | 1.0000 | 0.0517 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 129 |
| JAK1 | MSE | unannotated | MSE@chr1@64864787-64864954;64866866-64867208@64860262-64869311 | below | 0.9483 | 1.0000 | 1.0000 | 0.0517 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 140 |
| JAK2 | AFE | unannotated | AFE@chr9@4985173-4985940;4986022-5021963;5022213-5029783@5028047-5029783 | below | 0.9486 | 1.0000 | 1.0000 | 0.0514 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 129 |
| JAK2 | AFE | unannotated | AFE@chr9@4985469-4985940;4986022-5021963;5022213-5029783@5028047-5029783 | below | 0.9486 | 1.0000 | 1.0000 | 0.0514 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 129 |
| JAK2 | AFE | unannotated | AFE@chr9@4985572-4985940;4986022-5021963;5022213-5029783@5028047-5029783 | below | 0.9489 | 1.0000 | 1.0000 | 0.0511 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 130 |
| JAK2 | AFE | unannotated | AFE@chr9@4984765-4985940;4986022-5021963;5022213-5029783@5028047-5029783 | below | 0.9492 | 1.0000 | 1.0000 | 0.0508 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 129 |
| BTK | MSE | annotated | MSE@chrX@101354570-101354694;101356052-101356268@101353988-101356784 | below | 0.9497 | 1.0000 | 1.0000 | 0.0503 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BRAF | SE | unannotated | SE@chr7@140455857-140455900@140455233-140456652 | below | 0.9324 | 0.9824 | 1.0106 | 0.0500 | -9.59 | 0.9930 | 1.0000 | 1.0000 | 0.0070 | 144 |
| PIK3CD | MSE | unannotated | MSE@chr1@9556182-9556257;9567284-9567361;9570258-9570358;9573346-9573412@9553805-9579954 | below | 0.9503 | 1.0000 | 1.0000 | 0.0497 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CB | ALE | unannotated | ALE@chr3@138640542-138644239;138650836-138654782;138655526-138656142;138656274-138657690;138657835-138663906;138664029-138665036;138665203-138681967;138682045-138683678;138683787-138684625;138684803-138688875;138688974-138691000;138691143-138694786;138694907-138698907;138699095-138704443;138704493-138707159;138707289-138712208;138712304-138714468;138714719-138733361@138732692-138733361 | below | 0.9504 | 1.0000 | 1.0000 | 0.0496 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| STAT1 | SE | annotated | SE@chr2@191013525-191013678@191010004-191014018 | below | 0.9318 | 0.9812 | 1.0003 | 0.0494 | -12.40 | 0.9884 | 0.9908 | 0.9931 | 0.0048 | 144 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326483-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40269085-40279107;40265351-40267387 | below | 0.8728 | 0.9213 | 1.0472 | 0.0485 | -4.04 | 0.9685 | 1.0000 | 1.0000 | 0.0315 | 140 |
| JAK1 | MSE | unannotated | MSE@chr1@64864160-64864972;64866866-64867208@64860262-64869311 | below | 0.9518 | 1.0000 | 1.0000 | 0.0482 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 140 |
| RAF1 | THREE | annotated | THREE@chr3@12587637-12590798@12585253-12590798 | below | 0.9520 | 1.0000 | 1.0000 | 0.0480 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3R5 | MSE | unannotated | MSE@chr17@8887521-8887683;8888171-8888891@8887221-8889139 | below | 0.9524 | 1.0000 | 1.0000 | 0.0476 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | MSE | unannotated | MSE@chr1@9567284-9567361;9570258-9570358@9553805-9573346 | below | 0.9524 | 1.0000 | 1.0000 | 0.0476 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CB | ALE | unannotated | ALE@chr3@138620059-138654782;138655526-138656142;138656274-138657690;138657835-138663906;138664029-138665036;138665203-138681967;138682045-138683678;138683787-138684625;138684803-138688875;138688974-138691000;138691143-138694786;138694907-138698907;138699095-138704443;138704493-138707159;138707289-138712208;138712304-138714468;138714719-138733361@138732692-138733361 | below | 0.9530 | 1.0000 | 1.0000 | 0.0470 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| JAK1 | MSE | unannotated | MSE@chr1@64864787-64864972;64866866-64867079@64860262-64869311 | below | 0.9531 | 1.0000 | 1.0000 | 0.0469 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| JAK1 | MSE | unannotated | MSE@chr1@64864787-64864972;64866866-64867076@64860262-64869311 | below | 0.9535 | 1.0000 | 1.0000 | 0.0465 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 142 |
| RPTOR | THREE | unannotated | THREE@chr17@80883972-80885008@80883972-80891720 | below | 0.9535 | 1.0000 | 1.0000 | 0.0465 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 132 |
| PIK3CA | SE | unannotated | SE@chr3@179325042-179327631@179323291-179328283 | below | 0.9544 | 1.0000 | 1.0000 | 0.0456 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341786;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40273630-40274160;40268685-40269423;40265351-40268584 | below | 0.8369 | 0.8822 | 1.0426 | 0.0453 | -3.24 | 0.9423 | 0.9667 | 0.9824 | 0.0401 | 141 |
| MTOR | SE | unannotated | SE@chr1@11256933-11257165@11256192-11258485 | below | 0.7838 | 0.8290 | 1.1026 | 0.0452 | -2.87 | 0.9316 | 0.9799 | 1.0000 | 0.0684 | 126 |
| JAK2 | AFE | unannotated | AFE@chr9@4985630-4985940;4986022-5021963;5022213-5029783@5028047-5029783 | below | 0.9548 | 1.0000 | 1.0000 | 0.0452 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 133 |
| PIK3CD | SE | unannotated | SE@chr1@9567284-9567361@9553805-9573346 | below | 0.9551 | 1.0000 | 1.0000 | 0.0449 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| NRAS | SE | unannotated | SE@chr1@114716050-114716177@114713978-114716658 | below | 0.9551 | 1.0000 | 1.0000 | 0.0449 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341786;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40282561-40282667;40265351-40279107 | below | 0.7112 | 0.7557 | 1.0710 | 0.0446 | -2.57 | 0.8739 | 0.9141 | 0.9528 | 0.0788 | 141 |
| PIK3CA | MSE | unannotated | MSE@chr3@179325042-179325322;179327561-179327631@179323291-179328283 | below | 0.9554 | 1.0000 | 1.0000 | 0.0446 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3R5 | FIVE | annotated | FIVE@chr17@8890126-8890738@8890126-8893586 | below | 0.9429 | 0.9873 | 1.0076 | 0.0445 | -11.26 | 0.9949 | 1.0000 | 1.0000 | 0.0051 | 141 |
| IL6R | SE | unannotated | SE@chr1@154449911-154454581@154448171-154465134 | below | 0.9560 | 1.0000 | 1.0000 | 0.0440 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 71 |
| STAT2 | SE | annotated | SE@chr12@56349163-56349261@56348851-56349426 | below | 0.8596 | 0.9033 | 1.0319 | 0.0436 | -3.39 | 0.9515 | 0.9686 | 0.9837 | 0.0322 | 144 |
| PIK3CD | SE | unannotated | SE@chr1@9567284-9567361@9553805-9579954 | below | 0.9564 | 1.0000 | 1.0000 | 0.0436 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT1 | FIVE | unannotated | FIVE@chr14@104792722-104793127@104792722-104795011 | below | 0.8814 | 0.9248 | 1.0451 | 0.0435 | -3.94 | 0.9699 | 1.0000 | 1.0000 | 0.0301 | 143 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341786;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40282444-40285181;40279252-40279738;40265351-40279107 | below | 0.7737 | 0.8171 | 1.0562 | 0.0434 | -2.74 | 0.9068 | 0.9373 | 0.9665 | 0.0598 | 141 |
| AKT2 | AFE | unannotated | AFE@chr19@40347365-40348324;40341890-40343475;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40295341-40322028;40284808-40292593;40265351-40279107@40273630-40274160;40268685-40269423;40265351-40268584 | below | 0.8043 | 0.8473 | 1.0565 | 0.0429 | -2.93 | 0.9257 | 0.9577 | 0.9780 | 0.0523 | 137 |
| PIK3CD | SE | unannotated | SE@chr1@9609840-9609911@9607789-9610560 | below | 0.9574 | 1.0000 | 1.0000 | 0.0426 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 98 |
| RPTOR | SE | unannotated | SE@chr17@80885008-80885148@80883972-80891720 | below | 0.9574 | 1.0000 | 1.0000 | 0.0426 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 133 |
| PIK3R1 | MSE | unannotated | MSE@chr5@68254319-68257342;68273390-68273482@68227009-68273939 | below | 0.9577 | 1.0000 | 1.0000 | 0.0423 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 111 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326483-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40269085-40279107;40265351-40268584 | below | 0.8331 | 0.8751 | 1.0578 | 0.0420 | -2.88 | 0.9436 | 0.9644 | 0.9893 | 0.0457 | 140 |
| TSC1 | FIVE | annotated | FIVE@chr9@132907370-132910571@132907370-132911453 | below | 0.9583 | 1.0000 | 1.0000 | 0.0417 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 133 |
| PIK3CD | SE | unannotated | SE@chr1@9573346-9573412@9553805-9579954 | below | 0.9584 | 1.0000 | 1.0000 | 0.0416 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| HDAC7 | ALE | unannotated | ALE@chr12@47782837-47782867;47783886-47784079@47783317-47784079 | below | 0.9592 | 1.0000 | 1.0000 | 0.0408 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 123 |
| PIK3CB | SE | annotated | SE@chr3@138707159-138707289@138704493-138712208 | below | 0.9592 | 1.0000 | 1.0000 | 0.0408 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 139 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326483-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40284808-40294207;40265351-40279107 | below | 0.6958 | 0.7366 | 1.0767 | 0.0408 | -2.57 | 0.8641 | 0.9141 | 0.9492 | 0.0850 | 140 |
| PIK3R1 | MSE | unannotated | MSE@chr5@68237092-68239937;68240804-68240854;68242956-68243145;68273390-68273482@68227009-68273939 | below | 0.9592 | 1.0000 | 1.0000 | 0.0408 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 59 |
| PIK3CD | MSE | unannotated | MSE@chr1@9560971-9570358;9573346-9573412@9553805-9579954 | below | 0.9596 | 1.0000 | 1.0000 | 0.0404 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| MAP2K1 | SE | unannotated | SE@chr15@66489215-66489276@66487292-66490502 | below | 0.9597 | 1.0000 | 1.0000 | 0.0403 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT2 | FIVE | annotated | FIVE@chr19@40265351-40279107@40265351-40279738 | below | 0.9600 | 1.0000 | 1.0000 | 0.0400 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 25 |
| IL6R | MSE | unannotated | MSE@chr1@154449911-154449980;154454488-154454581@154448171-154465134 | below | 0.9603 | 1.0000 | 1.0000 | 0.0397 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 70 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326483-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40282776-40285181;40279279-40279738;40265351-40279107 | below | 0.7743 | 0.8140 | 1.0560 | 0.0397 | -2.73 | 0.9047 | 0.9394 | 0.9652 | 0.0605 | 140 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341786;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40269085-40279107;40265351-40267387 | below | 0.8850 | 0.9242 | 1.0455 | 0.0393 | -3.80 | 0.9697 | 1.0000 | 1.0000 | 0.0303 | 141 |
| HDAC7 | SE | annotated | SE@chr12@47795906-47796016@47795767-47796207 | below | 0.3563 | 0.3953 | 1.0105 | 0.0390 | -2.29 | 0.6260 | 0.7092 | 0.7798 | 0.1538 | 113 |
| AKT2 | AFE | unannotated | AFE@chr19@40347365-40348324;40341890-40343475;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40295341-40322028;40284808-40292593;40265351-40279107@40265351-40279738 | below | 0.9610 | 1.0000 | 1.0000 | 0.0390 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 137 |
| AKT2 | SE | annotated | SE@chr19@40240045-40240121@40238973-40241938 | below | 0.9400 | 0.9785 | 1.0129 | 0.0385 | -6.97 | 0.9914 | 1.0000 | 1.0000 | 0.0086 | 144 |
| PIK3R1 | MSE | unannotated | MSE@chr5@68240804-68240854;68273390-68273482@68227009-68273939 | below | 0.9615 | 1.0000 | 1.0000 | 0.0385 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 111 |
| PIK3R1 | MSE | unannotated | MSE@chr5@68243572-68254491;68273390-68273482@68227009-68273939 | below | 0.9617 | 1.0000 | 1.0000 | 0.0383 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 111 |
| PIK3R1 | MSE | unannotated | MSE@chr5@68242956-68243145;68273390-68273482@68227009-68273939 | below | 0.9619 | 1.0000 | 1.0000 | 0.0381 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 111 |
| FGFR1 | FIVE | annotated | FIVE@chr8@38267960-38268371@38267960-38268882 | below | 0.8125 | 0.8504 | 1.0461 | 0.0379 | -2.80 | 0.9238 | 0.9494 | 0.9727 | 0.0489 | 144 |
| ROS1 | FIVE | annotated | FIVE@chr6@117567034-117569572@117567034-117570860 | below | 0.9167 | 0.9541 | 1.0275 | 0.0374 | -4.39 | 0.9816 | 0.9973 | 1.0000 | 0.0184 | 144 |
| BTK | MSE | annotated | MSE@chrX@101354630-101354694;101356052-101356268@101353988-101356784 | below | 0.9636 | 1.0000 | 1.0000 | 0.0364 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BTK | SE | annotated | SE@chrX@101354630-101356268@101353988-101356784 | below | 0.9639 | 1.0000 | 1.0000 | 0.0361 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3R1 | MSE | unannotated | MSE@chr5@68254319-68254491;68273390-68273482@68227009-68273939 | below | 0.9641 | 1.0000 | 1.0000 | 0.0359 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 111 |
| PIK3C3 | FIVE | unannotated | FIVE@chr18@42027548-42029325@42020705-42029325 | below | 0.9643 | 1.0000 | 1.0000 | 0.0357 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| FGFR1 | MSE | annotated | MSE@chr8@38421797-38421941;38423025-38423175@38419735-38424509 | below | 0.9643 | 1.0000 | 1.0000 | 0.0357 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 53 |
| STAT1 | FIVE | annotated | FIVE@chr2@191010004-191013525@191010004-191014018 | below | 0.9464 | 0.9821 | 1.0015 | 0.0357 | -9.42 | 0.9894 | 0.9920 | 0.9942 | 0.0048 | 144 |
| PIK3R1 | MSE | unannotated | MSE@chr5@68240809-68240854;68242956-68243145;68273390-68273482@68227009-68273939 | below | 0.9647 | 1.0000 | 1.0000 | 0.0353 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 85 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326483-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40265351-40279738 | below | 0.9648 | 1.0000 | 1.0000 | 0.0352 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 140 |
| HSP90AA1 | SE | unannotated | SE@chr14@102082111-102082444@102081821-102083034 | below | 0.9590 | 0.9933 | 1.0010 | 0.0343 | -20.05 | 0.9962 | 0.9974 | 0.9981 | 0.0019 | 144 |
| TSC1 | ALE | unannotated | ALE@chr9@132892722-132893123;132896754-132897184;132897345-132897423;132897610-132900715;132900837-132901589;132901699-132902605;132902787-132903651;132903817-132904411;132904454-132905581;132906139-132906731;132906835-132907301;132907370-132910571;132910692-132911002;132911113-132911453;132911568-132912282;132912457-132921363;132921436-132921819;132921973-132923348;132923492-132925587;132925739-132927201;132927304-132928767;132928952-132935033;132935095-132944547@132939276-132944547 | below | 0.9659 | 1.0000 | 1.0000 | 0.0341 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 140 |
| PIK3R5 | SE | annotated | SE@chr17@8890738-8890912@8890126-8893586 | below | 0.9518 | 0.9857 | 1.0086 | 0.0339 | -8.43 | 0.9943 | 1.0000 | 1.0000 | 0.0057 | 141 |
| JAK1 | MSE | unannotated | MSE@chr1@64864787-64864972;64866866-64867208@64860262-64869311 | below | 0.9666 | 1.0000 | 1.0000 | 0.0334 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| JAK2 | SE | unannotated | SE@chr9@4985940-4986022@4966194-5021963 | below | 0.9667 | 1.0000 | 1.0000 | 0.0333 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 106 |
| JAK2 | AFE | unannotated | AFE@chr9@4793227-4799159;4799273-4823548;4823619-4826858;4827033-4833154;4833228-4834141;4834265-4841232;4841357-4844525;4844681-4849447;4849550-4860125;4860901-4966107;4966194-4985940;4986022-5021963;5022213-5029783@5028047-5029783 | below | 0.9667 | 1.0000 | 1.0000 | 0.0333 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RAF1 | THREE | annotated | THREE@chr3@12585799-12587591@12585406-12587591 | below | 0.9417 | 0.9746 | 1.0152 | 0.0329 | -5.22 | 0.9898 | 0.9947 | 1.0000 | 0.0102 | 144 |
| PIK3C3 | SE | unannotated | SE@chr18@42027443-42027548@42020705-42029325 | below | 0.9672 | 1.0000 | 1.0000 | 0.0328 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326483-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40273630-40285181;40269530-40270498;40268685-40269423;40265351-40268584 | below | 0.8659 | 0.8986 | 1.0376 | 0.0327 | -3.06 | 0.9507 | 0.9724 | 0.9855 | 0.0347 | 140 |
| JAK2 | AFE | unannotated | AFE@chr9@4793227-4799159;4799273-4823548;4823619-4826858;4827033-4833154;4833228-4834141;4834265-4841232;4841357-4844525;4844681-4849447;4849550-4860125;4860901-4966107;4966194-5021963;5022213-5029783@5028047-5029783 | below | 0.9676 | 1.0000 | 1.0000 | 0.0324 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3R1 | MSE | unannotated | MSE@chr5@68240804-68240854;68242956-68243145;68273390-68273482@68227009-68273939 | below | 0.9678 | 1.0000 | 1.0000 | 0.0322 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 85 |
| STAT2 | SE | annotated | SE@chr12@56349163-56349261@56349059-56349426 | below | 0.9273 | 0.9593 | 1.0178 | 0.0320 | -4.17 | 0.9813 | 0.9884 | 0.9959 | 0.0146 | 144 |
| RPTOR | SE | unannotated | SE@chr17@80922724-80922827@80908929-80923490 | below | 0.9685 | 1.0000 | 1.0000 | 0.0315 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 136 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341786;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40265351-40279738 | below | 0.9685 | 1.0000 | 1.0000 | 0.0315 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 141 |
| BTK | THREE | annotated | THREE@chrX@101356268-101356784@101353988-101356784 | below | 0.9685 | 1.0000 | 1.0000 | 0.0315 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT2 | AFE | unannotated | AFE@chr19@40265351-40285181@40282561-40282667;40265351-40279107 | below | 0.9186 | 0.9492 | 1.0117 | 0.0307 | -3.94 | 0.9727 | 0.9801 | 0.9883 | 0.0156 | 144 |
| MAP2K1 | SE | unannotated | SE@chr15@66489718-66489763@66487292-66490502 | below | 0.9698 | 1.0000 | 1.0000 | 0.0302 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | MSE | unannotated | MSE@chr1@9567284-9567361;9570258-9570358@9556257-9573346 | below | 0.9705 | 1.0000 | 1.0000 | 0.0295 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | ALE | unannotated | ALE@chr1@9614665-9614689;9611890-9612986@9611890-9613072 | below | 0.9706 | 1.0000 | 1.0000 | 0.0294 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 48 |
| PIK3CD | ALE | unannotated | ALE@chr1@9614704-9614770;9611890-9612986@9611890-9613072 | below | 0.9706 | 1.0000 | 1.0000 | 0.0294 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 48 |
| PIK3CD | ALE | unannotated | ALE@chr1@9614865-9621641;9611890-9612986@9611890-9613072 | below | 0.9706 | 1.0000 | 1.0000 | 0.0294 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 48 |
| PIK3CD | ALE | unannotated | ALE@chr1@9614925-9618832;9611890-9612986@9611890-9613072 | below | 0.9706 | 1.0000 | 1.0000 | 0.0294 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 48 |
| JAK2 | AFE | unannotated | AFE@chr9@4793227-4823548;4823619-4826858;4827033-4833154;4833228-4834141;4834265-4841232;4841357-4844525;4844681-4849447;4849550-4860125;4860901-4884488;4884713-4966107;4966194-5021963;5022213-5029783@5028047-5029783 | below | 0.9707 | 1.0000 | 1.0000 | 0.0293 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | MSE | unannotated | MSE@chr1@9567284-9567361;9570258-9570358;9573346-9573412@9553805-9579954 | below | 0.9712 | 1.0000 | 1.0000 | 0.0288 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BRAF | SE | unannotated | SE@chr7@140455790-140455900@140455233-140456652 | below | 0.9613 | 0.9900 | 1.0060 | 0.0287 | -9.71 | 0.9960 | 1.0000 | 1.0000 | 0.0040 | 144 |
| BTK | MSE | annotated | MSE@chrX@101354630-101354694;101356784-101356914@101353988-101357509 | below | 0.9714 | 1.0000 | 1.0000 | 0.0286 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3C3 | SE | unannotated | SE@chr18@42040677-42040741@42038850-42043733 | below | 0.9714 | 1.0000 | 1.0000 | 0.0286 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| STAT2 | MSE | unannotated | MSE@chr12@56300160-56308446;56309966-56310029@56286645-56310498 | below | 0.9717 | 1.0000 | 1.0000 | 0.0283 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| JAK2 | AFE | unannotated | AFE@chr9@4793227-4823548;4823619-4826858;4827033-4833154;4833228-4834141;4834265-4841232;4841357-4844525;4844681-4849447;4849550-4860125;4860901-4966107;4966194-4985940;4986022-5021963;5022213-5029783@5028047-5029783 | below | 0.9719 | 1.0000 | 1.0000 | 0.0281 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BTK | ALE | unannotated | ALE@chrX@101325760-101345994;101346660-101348533@101344441-101347375;101348401-101348533 | below | 0.8000 | 0.8279 | 1.0220 | 0.0279 | -2.61 | 0.9007 | 0.9269 | 0.9492 | 0.0485 | 144 |
| PIK3CD | ALE | unannotated | ALE@chr1@9614925-9622026;9611890-9612986@9611890-9613072 | below | 0.9726 | 1.0000 | 1.0000 | 0.0274 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 48 |
| RPTOR | ALE | unannotated | ALE@chr17@80966126-80981661;80963057-80964262;80962577-80962928;80960205-80961394;80957730-80960078;80949547-80957624;80947351-80949443;80945781-80947227;80940601-80945667;80925480-80940496@80925480-80929942 | below | 0.9729 | 1.0000 | 1.0000 | 0.0271 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 139 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341786;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40282776-40285181;40279279-40279738;40265351-40279107 | below | 0.7937 | 0.8207 | 1.0545 | 0.0270 | -2.52 | 0.9084 | 0.9407 | 0.9669 | 0.0585 | 141 |
| JAK2 | AFE | unannotated | AFE@chr9@4793227-4823548;4823619-4826858;4827033-4833154;4833228-4834141;4834265-4841232;4841357-4844525;4844681-4849447;4849550-4860125;4860901-4966107;4966194-5021963;5022213-5029783@5028047-5029783 | below | 0.9730 | 1.0000 | 1.0000 | 0.0270 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | MSE | unannotated | MSE@chr1@9567284-9567361;9573346-9573412@9553805-9579954 | below | 0.9731 | 1.0000 | 1.0000 | 0.0269 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BRAF | THREE | unannotated | THREE@chr7@140455900-140456652@140455233-140456652 | below | 0.9645 | 0.9910 | 1.0054 | 0.0265 | -9.86 | 0.9964 | 1.0000 | 1.0000 | 0.0036 | 144 |
| FGFR4 | MXE | annotated | MXE@chr5@177041229@177041778-177041870@177044392-177044533@177050751 | below | 0.4500 | 0.4759 | 0.7247 | 0.0259 | -2.36 | 0.5692 | 0.5968 | 0.6314 | 0.0622 | 142 |
| RPTOR | ALE | unannotated | ALE@chr17@80966126-80981661;80963057-80964262;80962577-80962928;80961480-80962461;80960205-80961394;80957730-80960078;80949547-80957624;80947351-80949443;80945781-80947227;80940601-80945667;80925480-80940496@80925480-80929942 | below | 0.9742 | 1.0000 | 1.0000 | 0.0258 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 140 |
| AKT2 | MSE | annotated | MSE@chr19@40237969-40238091;40238905-40238973@40236385-40241938 | below | 0.9742 | 1.0000 | 1.0000 | 0.0258 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| STAT2 | SE | unannotated | SE@chr12@56300160-56308446@56286645-56309966 | below | 0.9744 | 1.0000 | 1.0000 | 0.0256 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| CCNE1 | THREE | unannotated | THREE@chr19@29817541-29820702@29817541-29820807 | below | 0.9744 | 1.0000 | 1.0000 | 0.0256 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 142 |
| HDAC7 | THREE | annotated | THREE@chr12@47797499-47798108@47797427-47798108 | below | 0.8889 | 0.9145 | 1.0513 | 0.0256 | -2.90 | 0.9658 | 0.9881 | 1.0000 | 0.0342 | 131 |
| PIK3C3 | THREE | unannotated | THREE@chr18@42038850-42040677@42038850-42043733 | below | 0.9750 | 1.0000 | 1.0000 | 0.0250 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT2 | THREE | annotated | THREE@chr19@40240110-40241938@40238973-40241938 | below | 0.9645 | 0.9895 | 1.0063 | 0.0250 | -8.41 | 0.9958 | 1.0000 | 1.0000 | 0.0042 | 144 |
| FGFR1 | SE | annotated | SE@chr8@38421797-38423175@38419735-38424509 | below | 0.9759 | 1.0000 | 1.0000 | 0.0241 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 72 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341786;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40284808-40294207;40265351-40279107 | below | 0.7195 | 0.7434 | 1.0784 | 0.0239 | -2.32 | 0.8690 | 0.9141 | 0.9528 | 0.0837 | 141 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341786;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40269085-40279107;40265351-40268584 | below | 0.8484 | 0.8718 | 1.0588 | 0.0234 | -2.50 | 0.9419 | 0.9654 | 0.9887 | 0.0467 | 141 |
| PARP1 | MXE | unannotated | MXE@chr1@226380164@226381068-226381208@226383103-226383183@226385504 | below | 0.4790 | 0.5024 | 0.6623 | 0.0234 | -2.57 | 0.5623 | 0.5819 | 0.6023 | 0.0400 | 144 |
| STAT5B | SE | annotated | SE@chr17@42216014-42216106@42212190-42217160 | below | 0.9572 | 0.9800 | 1.0120 | 0.0228 | -5.12 | 0.9920 | 0.9982 | 1.0000 | 0.0080 | 144 |
| AKT2 | MSE | annotated | MSE@chr19@40237061-40238091;40238905-40238973;40240045-40240110@40236385-40241938 | below | 0.9773 | 1.0000 | 1.0000 | 0.0227 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT2 | SE | annotated | SE@chr19@40240045-40240110@40238973-40241938 | below | 0.9669 | 0.9895 | 1.0063 | 0.0225 | -7.85 | 0.9958 | 1.0000 | 1.0000 | 0.0042 | 144 |
| AKT2 | MSE | annotated | MSE@chr19@40237969-40238091;40238905-40238973;40240045-40240121@40236385-40241938 | below | 0.9775 | 1.0000 | 1.0000 | 0.0225 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9567361-9573346@9556257-9573346 | below | 0.9776 | 1.0000 | 1.0000 | 0.0224 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 30 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326483-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40273630-40276218;40270776-40271318;40269540-40270498;40268685-40269423;40265351-40268584 | below | 0.8784 | 0.9007 | 1.0367 | 0.0223 | -2.73 | 0.9517 | 0.9712 | 0.9857 | 0.0340 | 140 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754524-80768222;80774326-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9778 | 1.0000 | 1.0000 | 0.0222 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 134 |
| FGFR1 | SE | annotated | SE@chr8@38426122-38426245@38424699-38427921 | below | 0.9779 | 1.0000 | 1.0000 | 0.0221 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 105 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341786;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40273630-40285181;40269530-40270498;40268685-40269423;40265351-40268584 | below | 0.8787 | 0.9007 | 1.0374 | 0.0221 | -2.76 | 0.9520 | 0.9730 | 0.9862 | 0.0342 | 141 |
| RPTOR | AFE | unannotated | AFE@chr17@80743427-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9780 | 1.0000 | 1.0000 | 0.0220 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 134 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9573412-9579954@9553805-9579954 | below | 0.9781 | 1.0000 | 1.0000 | 0.0219 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | THREE | unannotated | THREE@chr1@9607789-9609840@9607789-9610560 | below | 0.9783 | 1.0000 | 1.0000 | 0.0217 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 139 |
| RPTOR | AFE | unannotated | AFE@chr17@80790429-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9784 | 1.0000 | 1.0000 | 0.0216 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 134 |
| RPTOR | AFE | unannotated | AFE@chr17@80553530-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9785 | 1.0000 | 1.0000 | 0.0215 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 134 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80887195-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9787 | 1.0000 | 1.0000 | 0.0213 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 134 |
| ERBB3 | SE | unannotated | SE@chr12@56106990-56107095@56106716-56107187 | below | 0.9788 | 1.0000 | 1.0000 | 0.0212 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80709114-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80880489-80883419;80883484-80883781;80883972-80885008;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9788 | 1.0000 | 1.0000 | 0.0212 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 135 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80887195-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9788 | 1.0000 | 1.0000 | 0.0212 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 135 |
| MAP2K1 | THREE | unannotated | THREE@chr15@66487292-66489215@66487292-66490502 | below | 0.9789 | 1.0000 | 1.0000 | 0.0211 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BRAF | SE | unannotated | SE@chr7@141014551-141014646@141010660-141014911 | below | 0.0360 | 0.0571 | 0.1843 | 0.0211 | -2.64 | 0.1048 | 0.1198 | 0.1366 | 0.0318 | 144 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9793 | 1.0000 | 1.0000 | 0.0207 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 135 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9795 | 1.0000 | 1.0000 | 0.0205 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 134 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9799 | 1.0000 | 1.0000 | 0.0201 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 134 |
| AKT2 | AFE | unannotated | AFE@chr19@40347365-40348324;40341890-40343475;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40295341-40322028;40284808-40292593;40265351-40279107@40282561-40282667;40265351-40266011 | below | 0.9801 | 1.0000 | 1.0000 | 0.0199 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 137 |
| AURKB | THREE | annotated | THREE@chr17@8210249-8210530@8210225-8210530 | below | 0.9394 | 0.9591 | 1.0127 | 0.0197 | -3.47 | 0.9792 | 0.9858 | 0.9926 | 0.0134 | 144 |
| CCND3 | SE | unannotated | SE@chr6@41921005-41936107@41916939-41937235 | below | 0.9804 | 1.0000 | 1.0000 | 0.0196 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 134 |
| PIK3R1 | THREE | annotated | THREE@chr5@68227009-68273390@68227009-68273939 | below | 0.9805 | 1.0000 | 1.0000 | 0.0195 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 133 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9570358-9573346@9556257-9573346 | below | 0.9815 | 1.0000 | 1.0000 | 0.0185 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326483-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40282561-40282667;40265351-40266011 | below | 0.9821 | 1.0000 | 1.0000 | 0.0179 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 140 |
| HSP90B1 | THREE | annotated | THREE@chr12@103931623-103932277@103931623-103932279 | below | 0.9605 | 0.9783 | 0.9986 | 0.0179 | -5.50 | 0.9859 | 0.9883 | 0.9910 | 0.0051 | 144 |
| VEGFA | SE | annotated | SE@chr6@43780732-43780803@43778918-43784541 | below | 0.0000 | 0.0179 | 0.1390 | 0.0179 | -2.64 | 0.0633 | 0.0801 | 0.0936 | 0.0303 | 144 |
| RPTOR | AFE | unannotated | AFE@chr17@80857654-80857790;80857900-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9822 | 1.0000 | 1.0000 | 0.0178 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 131 |
| AKT2 | MSE | annotated | MSE@chr19@40237969-40238091;40238905-40240110@40236385-40241938 | below | 0.9822 | 1.0000 | 1.0000 | 0.0178 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3R1 | SE | annotated | SE@chr5@68273390-68273482@68227009-68273939 | below | 0.9823 | 1.0000 | 1.0000 | 0.0177 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 136 |
| RPTOR | AFE | unannotated | AFE@chr17@80879983-80880415;80883484-80883781;80883972-80885008;80892869-80893707@80893209-80893707 | below | 0.9825 | 1.0000 | 1.0000 | 0.0175 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 129 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326483-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40282776-40285181;40282444-40282708;40279252-40279738;40265351-40279107 | below | 0.7910 | 0.8084 | 1.0617 | 0.0173 | -2.34 | 0.9034 | 0.9394 | 0.9667 | 0.0633 | 140 |
| AKT2 | MSE | annotated | MSE@chr19@40237969-40238091;40238905-40238973;40240045-40240110@40236385-40241938 | below | 0.9828 | 1.0000 | 1.0000 | 0.0172 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| ERBB3 | AFE | unannotated | AFE@chr12@55967934-55968049;55968169-55968778;55968948-55969475;55969576-55971044;55971247-55971521;55974139-55986869;55987123-55989947;55990098-55990682;55990804-55991360;55991453-55992097;56002720-56003618;56005679-56007202;56007734-56011417;56011494-56018126;56018177-56025054@56019415-56024662;56024905-56025054 | below | 0.9831 | 1.0000 | 1.0000 | 0.0169 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| MAP2K1 | MSE | unannotated | MSE@chr15@66489215-66489276;66489718-66489763@66487292-66490502 | below | 0.9833 | 1.0000 | 1.0000 | 0.0167 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| CCNE1 | SE | unannotated | SE@chr19@29822446-29822603@29822351-29823655 | below | 0.9835 | 1.0000 | 1.0000 | 0.0165 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 142 |
| RAF1 | THREE | annotated | THREE@chr3@12600279-12600388@12600267-12600388 | below | 0.9025 | 0.9190 | 1.0486 | 0.0165 | -2.29 | 0.9676 | 0.9767 | 1.0000 | 0.0324 | 144 |
| RAF1 | MSE | annotated | MSE@chr3@12603478-12603537;12604136-12604289;12606201-12606299@12600415-12608766 | below | 0.9836 | 1.0000 | 1.0000 | 0.0164 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341786;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40282561-40282667;40265351-40266011 | below | 0.9840 | 1.0000 | 1.0000 | 0.0160 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 141 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341786;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40273630-40276218;40270776-40271318;40269540-40270498;40268685-40269423;40265351-40268584 | below | 0.8901 | 0.9056 | 1.0349 | 0.0155 | -2.55 | 0.9541 | 0.9726 | 0.9864 | 0.0323 | 141 |
| MAP2K1 | FIVE | unannotated | FIVE@chr15@66489763-66490502@66487292-66490502 | below | 0.9845 | 1.0000 | 1.0000 | 0.0155 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BRAF | ALE | unannotated | ALE@chr7@140798711-140799119;140800481-140801412;140801560-140807960;140808062-140808883;140808995-140834609@140822452-140834609 | below | 0.9398 | 0.9550 | 1.0270 | 0.0152 | -3.35 | 0.9820 | 1.0000 | 1.0000 | 0.0180 | 136 |
| RPTOR | AFE | unannotated | AFE@chr17@80892365-80892729;80892869-80893707@80893209-80893707 | below | 0.9855 | 1.0000 | 1.0000 | 0.0145 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 117 |
| JAK3 | SE | annotated | SE@chr19@17843777-17843900@17843491-17844234 | below | 0.9121 | 0.9263 | 1.0442 | 0.0142 | -2.61 | 0.9705 | 0.9891 | 1.0000 | 0.0295 | 136 |
| MAP2K1 | THREE | unannotated | THREE@chr15@66487292-66489215@66487292-66489718 | below | 0.9858 | 1.0000 | 1.0000 | 0.0142 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| MAP2K1 | FIVE | annotated | FIVE@chr15@66489763-66490502@66489276-66490502 | below | 0.9795 | 0.9932 | 1.0041 | 0.0137 | -7.51 | 0.9973 | 1.0000 | 1.0000 | 0.0027 | 144 |
| BTK | SE | annotated | SE@chrX@101356784-101356955@101353988-101357509 | below | 0.9865 | 1.0000 | 1.0000 | 0.0135 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RAF1 | SE | annotated | SE@chr3@12604136-12604289@12600415-12608766 | below | 0.9866 | 1.0000 | 1.0000 | 0.0134 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BRAF | ALE | unannotated | ALE@chr7@140726516-140739812;140739946-140749287;140749418-140753275;140753393-140754187;140754233-140776912;140777088-140777991;140778075-140781576;140781693-140783021;140783157-140787548;140787584-140800362;140800481-140801412;140801560-140807960;140808062-140808892;140808995-140834609@140822452-140834609 | below | 0.9527 | 0.9660 | 1.0204 | 0.0133 | -3.47 | 0.9864 | 1.0000 | 1.0000 | 0.0136 | 143 |
| STAT2 | FIVE | unannotated | FIVE@chr12@56286645-56300160@56286645-56309966 | below | 0.9870 | 1.0000 | 1.0000 | 0.0130 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| CCNE1 | FIVE | unannotated | FIVE@chr19@29822603-29823655@29822351-29823655 | below | 0.9870 | 1.0000 | 1.0000 | 0.0130 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 143 |
| RPTOR | AFE | unannotated | AFE@chr17@80890133-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9878 | 1.0000 | 1.0000 | 0.0122 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 129 |
| MAP2K1 | SE | annotated | SE@chr15@66489718-66489763@66489276-66490502 | below | 0.9799 | 0.9922 | 1.0047 | 0.0122 | -6.40 | 0.9969 | 1.0000 | 1.0000 | 0.0031 | 144 |
| BTK | MSE | annotated | MSE@chrX@101354630-101354694;101356784-101356955@101353988-101357509 | below | 0.9878 | 1.0000 | 1.0000 | 0.0122 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| STAT1 | THREE | annotated | THREE@chr2@191009107-191009876@191009046-191009876 | below | 0.9868 | 0.9990 | 1.0006 | 0.0122 | -32.85 | 0.9996 | 1.0000 | 1.0000 | 0.0004 | 144 |
| AKT2 | AFE | unannotated | AFE@chr19@40265351-40285181@40269085-40279107;40265351-40267387 | below | 0.9724 | 0.9846 | 1.0093 | 0.0121 | -4.46 | 0.9938 | 1.0000 | 1.0000 | 0.0062 | 144 |
| FGFR1 | SE | annotated | SE@chr8@38421797-38421941@38419735-38424509 | below | 0.9879 | 1.0000 | 1.0000 | 0.0121 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 95 |
| RPTOR | AFE | unannotated | AFE@chr17@80886910-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9879 | 1.0000 | 1.0000 | 0.0121 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 129 |
| STAT5B | THREE | annotated | THREE@chr17@42212190-42216014@42212185-42216014 | below | 0.9882 | 1.0000 | 1.0000 | 0.0118 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| HDAC7 | MSE | annotated | MSE@chr12@47795906-47796016;47796207-47796298;47797017-47797142@47795767-47797384 | below | 0.9883 | 1.0000 | 1.0000 | 0.0117 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 120 |
| MAP2K1 | SE | unannotated | SE@chr15@66489215-66489276@66487292-66489718 | below | 0.9883 | 1.0000 | 1.0000 | 0.0117 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| STAT5B | THREE | annotated | THREE@chr17@42207728-42210171@42207665-42210171 | below | 0.9710 | 0.9827 | 1.0104 | 0.0117 | -4.18 | 0.9931 | 1.0000 | 1.0000 | 0.0069 | 144 |
| PIK3CD | SE | unannotated | SE@chr1@9582299-9589043@9580234-9595890 | below | 0.9883 | 1.0000 | 1.0000 | 0.0117 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| JAK2 | AFE | unannotated | AFE@chr9@4793227-4799159;4799273-4823548;4823619-4826858;4827033-4833154;4833228-4834141;4834265-4841232;4841357-4844525;4844681-4849447;4849550-4860125;4860901-4966107;4966194-4985940@4985173-4985940 | below | 0.9888 | 1.0000 | 1.0000 | 0.0112 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| JAK2 | AFE | unannotated | AFE@chr9@4793227-4799159;4799273-4823548;4823619-4826858;4827033-4833154;4833228-4834141;4834265-4841232;4841357-4844525;4844681-4849447;4849550-4860125;4860901-4966107;4966194-4985940@4985469-4985940 | below | 0.9888 | 1.0000 | 1.0000 | 0.0112 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BTK | MSE | annotated | MSE@chrX@101354630-101354694;101356052-101356349;101356784-101356955@101353988-101357509 | below | 0.9890 | 1.0000 | 1.0000 | 0.0110 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BRAF | ALE | unannotated | ALE@chr7@140726516-140739812;140739946-140749287;140749418-140753275;140753393-140754187;140754233-140776912;140777088-140777991;140778075-140781576;140781693-140783021;140783157-140800362;140800481-140801412;140801560-140807960;140808062-140808237;140808316-140808892;140808995-140834609@140822452-140834609 | below | 0.9498 | 0.9606 | 1.0236 | 0.0108 | -3.19 | 0.9843 | 1.0000 | 1.0000 | 0.0157 | 143 |
| STAT1 | SE | annotated | SE@chr2@190989615-190989674@190987068-190991228 | below | 0.9868 | 0.9974 | 1.0015 | 0.0107 | -12.93 | 0.9990 | 1.0000 | 1.0000 | 0.0010 | 144 |
| HDAC7 | MSE | annotated | MSE@chr12@47796215-47796298;47797017-47797142@47795767-47797384 | below | 0.9894 | 1.0000 | 1.0000 | 0.0106 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 119 |
| MAP2K1 | THREE | annotated | THREE@chr15@66489276-66489718@66489276-66490502 | below | 0.9804 | 0.9908 | 1.0055 | 0.0104 | -5.34 | 0.9963 | 1.0000 | 1.0000 | 0.0037 | 144 |
| TSC2 | MSE | annotated | MSE@chr16@2053342-2053452;2054296-2054440;2055402-2055519@2050486-2055980 | below | 0.9896 | 1.0000 | 1.0000 | 0.0104 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 129 |
| CCND3 | THREE | unannotated | THREE@chr6@41936107-41937235@41916939-41937235 | below | 0.9898 | 1.0000 | 1.0000 | 0.0102 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 35 |
| BTK | MSE | annotated | MSE@chrX@101356052-101356268;101356784-101356955@101353988-101357509 | below | 0.9899 | 1.0000 | 1.0000 | 0.0101 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BTK | MSE | annotated | MSE@chrX@101354570-101354694;101356052-101356268;101356784-101356955@101353988-101357509 | below | 0.9900 | 1.0000 | 1.0000 | 0.0100 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| MAP2K1 | FIVE | unannotated | FIVE@chr15@66489276-66489718@66487292-66489718 | below | 0.9901 | 1.0000 | 1.0000 | 0.0099 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| STAT2 | FIVE | unannotated | FIVE@chr12@56286645-56300160@56286645-56310498 | below | 0.9902 | 1.0000 | 1.0000 | 0.0098 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT2 | AFE | annotated | AFE@chr19@40265351-40285181@40269085-40279107;40265351-40268584 | below | 0.9625 | 0.9720 | 1.0145 | 0.0095 | -2.86 | 0.9879 | 0.9929 | 0.9986 | 0.0106 | 144 |
| FGFR1 | SE | unannotated | SE@chr8@38268371-38268404@38267960-38268882 | below | 0.7273 | 0.7367 | 1.0735 | 0.0094 | -2.11 | 0.8630 | 0.9048 | 0.9472 | 0.0842 | 143 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326483-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40282776-40285181;40282444-40282708;40279249-40279738;40265351-40279107 | below | 0.8085 | 0.8178 | 1.0596 | 0.0093 | -2.20 | 0.9085 | 0.9414 | 0.9689 | 0.0604 | 140 |
| JAK2 | AFE | unannotated | AFE@chr9@4793227-4823548;4823619-4826858;4827033-4833154;4833228-4834141;4834265-4841232;4841357-4844525;4844681-4849447;4849550-4860125;4860901-4966107;4966194-4985940@4985173-4985940 | below | 0.9908 | 1.0000 | 1.0000 | 0.0092 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| JAK2 | AFE | unannotated | AFE@chr9@4793227-4823548;4823619-4826858;4827033-4833154;4833228-4834141;4834265-4841232;4841357-4844525;4844681-4849447;4849550-4860125;4860901-4966107;4966194-4985940@4985469-4985940 | below | 0.9908 | 1.0000 | 1.0000 | 0.0092 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| HSP90B1 | AFE | annotated | AFE@chr12@103930564-103931521@103930622-103931521 | below | 0.9831 | 0.9921 | 1.0028 | 0.0091 | -5.42 | 0.9961 | 0.9975 | 0.9988 | 0.0027 | 144 |
| HDAC7 | MSE | annotated | MSE@chr12@47796207-47796298;47797017-47797142@47795767-47797384 | below | 0.9911 | 1.0000 | 1.0000 | 0.0089 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 121 |
| TSC2 | SE | annotated | SE@chr16@2048587-2048753@2048065-2050400 | below | 0.9912 | 1.0000 | 1.0000 | 0.0088 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 132 |
| STAT1 | THREE | unannotated | THREE@chr2@190970717-190974830@190946566-190974830 | below | 0.9901 | 0.9987 | 1.0008 | 0.0086 | -18.62 | 0.9995 | 1.0000 | 1.0000 | 0.0005 | 144 |
| PIK3R5 | THREE | annotated | THREE@chr17@8890126-8890738@8889222-8890738 | below | 0.9706 | 0.9788 | 1.0127 | 0.0082 | -3.47 | 0.9915 | 1.0000 | 1.0000 | 0.0085 | 141 |
| MDM2 | AFE | annotated | AFE@chr12@68611043-68648699@68611052-68648699 | below | 0.6066 | 0.6146 | 0.8730 | 0.0080 | -2.19 | 0.7115 | 0.7480 | 0.7761 | 0.0646 | 144 |
| RAF1 | MSE | annotated | MSE@chr3@12604136-12604289;12606201-12606299@12600415-12608766 | below | 0.9920 | 1.0000 | 1.0000 | 0.0080 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BTK | MSE | annotated | MSE@chrX@101354630-101354694;101356052-101356268;101356784-101356955@101353988-101357509 | below | 0.9920 | 1.0000 | 1.0000 | 0.0080 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BTK | MSE | annotated | MSE@chrX@101354630-101356268;101356784-101356955@101353988-101357509 | below | 0.9922 | 1.0000 | 1.0000 | 0.0078 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| STAT1 | AFE | annotated | AFE@chr2@191013678-191014018;191010004-191013525;190977025-191009876@190979866-190980155;190979106-190979772;190977025-190978856 | below | 0.4713 | 0.4790 | 0.6368 | 0.0077 | -2.27 | 0.5382 | 0.5610 | 0.5776 | 0.0394 | 144 |
| HDAC7 | MSE | annotated | MSE@chr12@47798785-47798972;47802224-47802274;47819120-47819142@47798652-47819767 | below | 0.9925 | 1.0000 | 1.0000 | 0.0075 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 67 |
| HDAC7 | MSE | unannotated | MSE@chr12@47798785-47798972;47802224-47802274;47806391-47806521@47798652-47819767 | below | 0.9925 | 1.0000 | 1.0000 | 0.0075 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 65 |
| HDAC7 | MSE | unannotated | MSE@chr12@47798785-47798972;47802224-47802274;47814635-47814794@47798652-47819767 | below | 0.9926 | 1.0000 | 1.0000 | 0.0074 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 65 |
| STAT5B | THREE | annotated | THREE@chr17@42207728-42210171@42207688-42210171 | below | 0.9926 | 1.0000 | 1.0000 | 0.0074 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT2 | AFE | annotated | AFE@chr19@40265351-40285181@40265351-40279738 | below | 0.9930 | 1.0000 | 1.0000 | 0.0070 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| CCND3 | FIVE | unannotated | FIVE@chr6@41940585-41941452@41940585-41959189 | below | 0.9932 | 1.0000 | 1.0000 | 0.0068 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3CD | THREE | unannotated | THREE@chr1@9580234-9582299@9580234-9595890 | below | 0.9935 | 1.0000 | 1.0000 | 0.0065 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RAF1 | THREE | annotated | THREE@chr3@12591792-12599691@12591789-12599691 | below | 0.9935 | 1.0000 | 1.0000 | 0.0065 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RAF1 | AFE | annotated | AFE@chr3@12626419-12663813;12618747-12626327;12609335-12618515;12608923-12609233;12606299-12608766@12606622-12607918;12606299-12606508 | below | 0.9945 | 1.0000 | 1.0000 | 0.0055 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PARP1 | AFE | unannotated | AFE@chr1@226402379-226407810;226392314-226402214;226390624-226392199;226388755-226390410;226386442-226388656;226385680-226386326;226383183-226385504;226381539-226383036;226381208-226381377;226380164-226381068;226379641-226379922;226379274-226379573;226377303-226379142;226374354-226377108;226370517-226374226@226371106-226372856;226370517-226371016 | below | 0.9927 | 0.9982 | 1.0011 | 0.0055 | -9.90 | 0.9993 | 1.0000 | 1.0000 | 0.0007 | 144 |
| PARP1 | AFE | annotated | AFE@chr1@226402379-226407810;226392314-226402214;226390624-226392199;226388755-226390410;226386442-226388656;226385680-226386326;226383183-226385504;226381208-226383036;226380164-226381068;226379641-226379922;226379274-226379573;226377303-226379142;226370517-226377108@226371106-226372856;226370517-226371016 | below | 0.9928 | 0.9982 | 1.0011 | 0.0054 | -10.02 | 0.9993 | 1.0000 | 1.0000 | 0.0007 | 144 |
| PARP1 | AFE | unannotated | AFE@chr1@226402379-226407810;226392314-226392917;226390624-226392199;226388755-226390410;226386442-226388656;226385680-226386326;226383183-226385504;226380051-226383174;226379641-226379922;226379274-226379573;226377303-226379142;226374354-226377108;226370517-226374226@226371106-226372856;226370517-226371016 | below | 0.9927 | 0.9981 | 1.0011 | 0.0054 | -9.56 | 0.9992 | 1.0000 | 1.0000 | 0.0008 | 144 |
| PARP1 | AFE | annotated | AFE@chr1@226402379-226407810;226392980-226402214;226392314-226392917;226390624-226392199;226388755-226390410;226386442-226388656;226385680-226386326;226383183-226385504;226381208-226383036;226380164-226381068;226379641-226379922;226379274-226379573;226377303-226379142;226374354-226377108;226370517-226374226@226371106-226372856;226370517-226371016 | below | 0.9928 | 0.9981 | 1.0011 | 0.0053 | -9.50 | 0.9992 | 1.0000 | 1.0000 | 0.0008 | 144 |
| PARP1 | AFE | annotated | AFE@chr1@226402379-226407810;226392498-226402214;226390624-226392199;226388755-226390410;226386442-226388656;226385680-226386219;226383183-226385504;226381208-226383036;226380164-226381068;226379641-226379922;226379274-226379573;226377303-226379142;226374354-226377108;226370517-226374226@226371106-226372856;226370517-226371016 | below | 0.9928 | 0.9981 | 1.0012 | 0.0053 | -9.36 | 0.9992 | 1.0000 | 1.0000 | 0.0008 | 144 |
| PARP1 | AFE | annotated | AFE@chr1@226402379-226407810;226392314-226402214;226390624-226392199;226388755-226390410;226386442-226388656;226385680-226386326;226381208-226385609;226380164-226381068;226379641-226379922;226379274-226379573;226377303-226379142;226374354-226377108;226370517-226374226@226371106-226372856;226370517-226371016 | below | 0.9931 | 0.9983 | 1.0010 | 0.0052 | -10.14 | 0.9993 | 1.0000 | 1.0000 | 0.0007 | 144 |
| PARP1 | AFE | unannotated | AFE@chr1@226402379-226407810;226392314-226402214;226390624-226392199;226388755-226390410;226386442-226388656;226385680-226386326;226381208-226385504;226380164-226381068;226379641-226379922;226379274-226379573;226377303-226379142;226374354-226377108;226370517-226374226@226371106-226372856;226370517-226371016 | below | 0.9931 | 0.9983 | 1.0010 | 0.0052 | -10.13 | 0.9993 | 1.0000 | 1.0000 | 0.0007 | 144 |
| HDAC7 | MSE | annotated | MSE@chr12@47798785-47798972;47802224-47802274@47798652-47819767 | below | 0.9948 | 1.0000 | 1.0000 | 0.0052 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 99 |
| STAT1 | THREE | annotated | THREE@chr2@190986947-190987039@190986941-190987039 | below | 0.9868 | 0.9920 | 1.0022 | 0.0051 | -4.05 | 0.9958 | 0.9972 | 0.9984 | 0.0026 | 144 |
| PARP1 | AFE | unannotated | AFE@chr1@226402379-226407810;226392314-226402214;226390624-226392199;226388755-226390410;226386442-226388656;226385680-226386326;226383183-226385504;226381208-226381373;226380164-226381068;226379641-226379922;226379274-226379573;226377303-226379142;226374354-226377108;226370517-226374226@226371106-226372856;226370517-226371016 | below | 0.9932 | 0.9983 | 1.0010 | 0.0051 | -9.90 | 0.9993 | 1.0000 | 1.0000 | 0.0007 | 144 |
| PARP1 | AFE | annotated | AFE@chr1@226402379-226407810;226392314-226402214;226390624-226392199;226388755-226390410;226386442-226388656;226385680-226386326;226383183-226385504;226380164-226383103;226379641-226379922;226379274-226379573;226377303-226379142;226374354-226377108;226370517-226374226@226371106-226372856;226370517-226371016 | below | 0.9932 | 0.9983 | 1.0010 | 0.0051 | -9.80 | 0.9993 | 1.0000 | 1.0000 | 0.0007 | 144 |
| PARP1 | AFE | annotated | AFE@chr1@226381208-226381746;226380164-226381068;226379641-226379922;226379274-226379573;226377303-226379142;226374354-226377108;226370517-226374226@226371106-226372856;226370517-226371016 | below | 0.9933 | 0.9982 | 1.0011 | 0.0049 | -9.18 | 0.9993 | 1.0000 | 1.0000 | 0.0007 | 144 |
| HDAC7 | SE | annotated | SE@chr12@47798785-47798972@47798652-47819767 | below | 0.9951 | 1.0000 | 1.0000 | 0.0049 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 102 |
| PARP1 | AFE | annotated | AFE@chr1@226402379-226407810;226392314-226402214;226390624-226392199;226388755-226390410;226386442-226388656;226385680-226386326;226383183-226385504;226381208-226383036;226380164-226381068;226379641-226379922;226379274-226379573;226377303-226379142;226374354-226377108;226370517-226374226@226371106-226372856;226370517-226371016 | below | 0.9936 | 0.9984 | 1.0010 | 0.0048 | -9.80 | 0.9993 | 1.0000 | 1.0000 | 0.0007 | 144 |
| PARP1 | AFE | annotated | AFE@chr1@226402379-226407810;226392314-226402214;226390624-226392199;226388755-226390410;226386442-226388656;226383183-226385504;226381208-226383036;226380164-226381068;226379641-226379922;226379274-226379573;226377303-226379142;226374354-226377108;226370517-226374226@226371106-226372856;226370517-226371016 | below | 0.9937 | 0.9984 | 1.0010 | 0.0047 | -9.73 | 0.9994 | 1.0000 | 1.0000 | 0.0006 | 144 |
| BCL2 | AFE | annotated | AFE@chr18@63318952-63319174;63128759-63318082@63128759-63317530 | below | 0.9649 | 0.9694 | 1.0184 | 0.0045 | -2.50 | 0.9877 | 0.9956 | 1.0000 | 0.0123 | 144 |
| PARP1 | MSE | unannotated | MSE@chr1@226381377-226381539;226383036-226383183@226381208-226385504 | below | 0.9957 | 1.0000 | 1.0000 | 0.0043 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| CCND3 | MSE | unannotated | MSE@chr6@41933182-41936107;41936559-41936695@41916939-41937235 | below | 0.9959 | 1.0000 | 1.0000 | 0.0041 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| CCND3 | MSE | unannotated | MSE@chr6@41921005-41936107;41936559-41936695@41916939-41937235 | below | 0.9959 | 1.0000 | 1.0000 | 0.0041 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT2 | AFE | unannotated | AFE@chr19@40257054-40285181@40271172-40279107;40270776-40271080;40257054-40265222 | below | 0.0366 | 0.0406 | 0.2947 | 0.0040 | -2.10 | 0.1359 | 0.1701 | 0.1994 | 0.0635 | 144 |
| AKT2 | AFE | unannotated | AFE@chr19@40265351-40285181@40282561-40282667;40265351-40266011 | below | 0.9965 | 1.0000 | 1.0000 | 0.0035 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| MDM2 | AFE | unannotated | AFE@chr12@68611052-68648699;68648781-68650400;68650468-68651995;68652051-68654112;68654252-68656306;68656449-68657101;68657217-68659280;68671774-68688962@68687591-68688962 | below | 0.9965 | 1.0000 | 1.0000 | 0.0035 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RAF1 | AFE | annotated | AFE@chr3@12618747-12663813;12609335-12618515;12608923-12609233;12606299-12608766@12606622-12607918;12606299-12606508 | below | 0.9966 | 1.0000 | 1.0000 | 0.0034 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| BTK | FIVE | annotated | FIVE@chrX@101349956-101353194@101349956-101353227 | below | 0.9933 | 0.9966 | 1.0021 | 0.0032 | -4.86 | 0.9986 | 1.0000 | 1.0000 | 0.0014 | 144 |
| CCND3 | SE | annotated | SE@chr6@41940370-41940585@41937394-42030009 | below | 0.9968 | 1.0000 | 1.0000 | 0.0032 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341786;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40282776-40285181;40282444-40282708;40279252-40279738;40265351-40279107 | below | 0.8093 | 0.8125 | 1.0599 | 0.0031 | -2.11 | 0.9053 | 0.9398 | 0.9671 | 0.0619 | 141 |
| PIK3CD | FIVE | annotated | FIVE@chr1@9721587-9721761@9721491-9721761 | below | 0.9817 | 0.9848 | 1.0091 | 0.0030 | -2.71 | 0.9939 | 0.9982 | 1.0000 | 0.0061 | 144 |
| CCND3 | MSE | unannotated | MSE@chr6@41940370-41940585;41941452-42028769@41937394-42030009 | below | 0.9970 | 1.0000 | 1.0000 | 0.0030 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RAF1 | AFE | annotated | AFE@chr3@12618747-12663813;12612098-12618515;12609335-12611950;12608923-12609233;12606299-12608766@12606622-12607918;12606299-12606508 | below | 0.9970 | 1.0000 | 1.0000 | 0.0030 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RAF1 | AFE | annotated | AFE@chr3@12612062-12663813;12609335-12611950;12608923-12609233;12606299-12608766@12606622-12607918;12606299-12606508 | below | 0.9971 | 1.0000 | 1.0000 | 0.0029 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PARP1 | SE | unannotated | SE@chr1@226381373-226383183@226381208-226385504 | below | 0.9971 | 1.0000 | 1.0000 | 0.0029 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RAF1 | AFE | annotated | AFE@chr3@12618747-12663813;12612062-12618515;12609335-12611950;12608923-12609165;12606299-12608766@12606622-12607918;12606299-12606508 | below | 0.9971 | 1.0000 | 1.0000 | 0.0029 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RAF1 | AFE | annotated | AFE@chr3@12618747-12629622;12612062-12618515;12609335-12611950;12608923-12609233;12606299-12608766@12606622-12607918;12606299-12606508 | below | 0.9973 | 1.0000 | 1.0000 | 0.0027 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RAF1 | AFE | annotated | AFE@chr3@12618747-12663098;12612062-12618515;12609335-12611950;12608923-12609233;12606299-12608766@12606622-12607918;12606299-12606508 | below | 0.9973 | 1.0000 | 1.0000 | 0.0027 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RAF1 | AFE | annotated | AFE@chr3@12618747-12663369;12612062-12618515;12609335-12611950;12608923-12609233;12606299-12608766@12606622-12607918;12606299-12606508 | below | 0.9973 | 1.0000 | 1.0000 | 0.0027 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RAF1 | AFE | annotated | AFE@chr3@12618747-12661337;12612062-12618515;12609335-12611950;12608923-12609233;12606299-12608766@12606622-12607918;12606299-12606508 | below | 0.9973 | 1.0000 | 1.0000 | 0.0027 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| MDM2 | SE | annotated | SE@chr12@68836672-68836749@68835984-68839274 | below | 0.9974 | 1.0000 | 1.0000 | 0.0026 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3R5 | SE | annotated | SE@chr17@8889973-8890126@8889222-8890738 | below | 0.9756 | 0.9782 | 1.0131 | 0.0026 | -2.79 | 0.9913 | 1.0000 | 1.0000 | 0.0087 | 140 |
| MAP2K2 | AFE | unannotated | AFE@chr19@4110655-4123784;4102453-4110509;4101280-4102376;4101143-4101229;4095449-4101019@4095449-4097069 | below | 0.9712 | 0.9737 | 1.0103 | 0.0025 | -2.31 | 0.9874 | 0.9923 | 0.9965 | 0.0091 | 144 |
| RAF1 | AFE | annotated | AFE@chr3@12618747-12663813;12612062-12618515;12609335-12611950;12606299-12608766@12606622-12607918;12606299-12606508 | below | 0.9977 | 1.0000 | 1.0000 | 0.0023 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| RAF1 | AFE | annotated | AFE@chr3@12618747-12663813;12612062-12618515;12609335-12611950;12608923-12609233;12606299-12608766@12606622-12607918;12606299-12606508 | below | 0.9977 | 1.0000 | 1.0000 | 0.0023 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| STAT2 | AFE | unannotated | AFE@chr12@56312584-56313507;56311054-56311211;56310595-56310958;56286645-56310498@56298691-56299926;56291793-56298609;56286645-56291631 | below | 0.9527 | 0.9549 | 1.0063 | 0.0022 | -2.15 | 0.9742 | 0.9804 | 0.9870 | 0.0129 | 144 |
| STAT1 | ALE | unannotated | ALE@chr2@190969749-190998217@190971240-190972988;190975887-190976840;190977025-190978856;190979001-190980620;190980669-190982383;190982518-190983642;190983740-190984310;190984393-190985619;190985660-190986854;190986947-190987039;190987068-190989615;190989674-190991228;190991320-190995061;190995219-190997856;190998007-190998217 | below | 0.0000 | 0.0020 | 0.0562 | 0.0020 | -2.14 | 0.0223 | 0.0290 | 0.0359 | 0.0136 | 144 |
| PARP1 | SE | unannotated | SE@chr1@226383036-226383183@226381208-226385504 | below | 0.9985 | 1.0000 | 1.0000 | 0.0015 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| AKT1 | MSE | unannotated | MSE@chr14@104793127-104793304;104794119-104794261@104792722-104795484 | below | 0.1809 | 0.1821 | 0.9764 | 0.0013 | -2.04 | 0.4800 | 0.5862 | 0.6786 | 0.1986 | 121 |
| PARP1 | AFE | annotated | AFE@chr1@226402379-226407810;226392314-226402214@226392314-226392640 | below | 0.9957 | 0.9967 | 1.0020 | 0.0011 | -3.30 | 0.9987 | 1.0000 | 1.0000 | 0.0013 | 144 |
| PARP1 | AFE | annotated | AFE@chr1@226402379-226407810;226392314-226392917@226392314-226392640 | below | 0.9899 | 0.9907 | 1.0056 | 0.0008 | -2.72 | 0.9963 | 1.0000 | 1.0000 | 0.0037 | 144 |
| STAT1 | SE | annotated | SE@chr2@190975310-190975388@190974932-190975812 | below | 0.0000 | 0.0008 | 0.0371 | 0.0008 | -2.03 | 0.0144 | 0.0184 | 0.0235 | 0.0091 | 144 |
| MAP2K1 | SE | annotated | SE@chr15@66436746-66436892@66435237-66443280 | below | 0.9934 | 0.9941 | 1.0035 | 0.0007 | -2.78 | 0.9976 | 1.0000 | 1.0000 | 0.0024 | 144 |
| HSP90AA1 | SE | annotated | SE@chr14@102085965-102086124@102085431-102086217 | below | 0.9995 | 1.0000 | 1.0000 | 0.0005 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| HSP90AA1 | SE | unannotated | SE@chr14@102086108-102086124@102085431-102086217 | below | 0.9995 | 1.0000 | 1.0000 | 0.0005 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| STAT1 | THREE | annotated | THREE@chr2@190975388-190975812@190974932-190975812 | below | 0.0000 | 0.0004 | 0.0225 | 0.0004 | -1.99 | 0.0087 | 0.0110 | 0.0143 | 0.0055 | 144 |
| PARP1 | AFE | annotated | AFE@chr1@226402379-226407810;226392980-226402214;226392314-226392917@226392314-226392640 | below | 0.9857 | 0.9861 | 1.0084 | 0.0004 | -2.57 | 0.9944 | 1.0000 | 1.0000 | 0.0056 | 144 |
| STAT5A | THREE | unannotated | THREE@chr17@42292061-42295619@42292061-42295624 | below | 0.9811 | 0.9814 | 1.0112 | 0.0003 | -2.11 | 0.9926 | 0.9968 | 1.0000 | 0.0074 | 143 |
| STAT5B | THREE | annotated | THREE@chr17@42227685-42232000@42227657-42232000 | below | 0.9296 | 0.9298 | 1.0421 | 0.0002 | -1.92 | 0.9719 | 0.9833 | 1.0000 | 0.0281 | 143 |
| HSP90AA1 | SE | annotated | SE@chr14@102085758-102086124@102085431-102086217 | below | 0.9998 | 1.0000 | 1.0000 | 0.0002 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| ERBB3 | THREE | unannotated | THREE@chr12@56158711-56159587@56158711-56159595 | below | 0.9999 | 1.0000 | 1.0000 | 0.0001 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |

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
| AKT2 | 225 | 60 | 17 | 43 | 0.0740 | THREE@chr19@40235467-40235890@40235350-40235890 |
| PIK3CD | 278 | 55 | 11 | 44 | 0.5040 | AFE@chr1@9629995-9630138;9630224-9691467@9687673-9688131;9688313-9691467 |
| STAT1 | 90 | 33 | 13 | 20 | 0.1709 | SE@chr2@191001074-191003207@190999704-191007563 |
| RAF1 | 110 | 31 | 7 | 24 | 0.1294 | MSE@chr3@12586275-12586344;12587591-12587637@12585253-12590798 |
| RPTOR | 131 | 30 | 7 | 23 | 0.4872 | THREE@chr17@80925480-80929939@80925480-80940496 |
| JAK2 | 105 | 30 | 6 | 24 | 0.4398 | FIVE@chr9@5066789-5069022@5066712-5069022 |
| PIK3R1 | 167 | 30 | 17 | 13 | 0.3990 | AFE@chr5@68288751-68292259@68290834-68292259 |
| TSC1 | 83 | 25 | 5 | 20 | 0.8000 | THREE@chr9@132939276-132944543@132935095-132944543 |
| PIK3C3 | 81 | 25 | 6 | 19 | 0.3125 | SE@chr18@42045374-42048544@42043817-42049531 |
| PIK3CG | 25 | 23 | 16 | 7 | 0.3620 | FIVE@chr7@106905012-106905109@106886292-106905109 |
| PIK3CA | 71 | 23 | 10 | 13 | 0.2462 | FIVE@chr3@179201540-179203544@179201418-179203544 |
| JAK1 | 106 | 22 | 17 | 5 | 0.1034 | SE@chr1@64882892-64883063@64879148-64883277 |
| PARP1 | 61 | 22 | 3 | 19 | 0.0363 | SE@chr1@226392917-226392980@226392314-226402214 |
| BTK | 47 | 21 | 1 | 20 | 0.1544 | SE@chrX@101354570-101354694@101353988-101356052 |
| AKT1 | 164 | 20 | 1 | 19 | 0.1549 | FIVE@chr14@104792722-104793127@104792722-104795484 |
| HDAC7 | 50 | 20 | 9 | 11 | 0.1177 | MSE@chr12@47802224-47802274;47806391-47806521@47798972-47819767 |
| FGFR1 | 104 | 17 | 3 | 14 | 0.2261 | THREE@chr8@38268461-38268882@38268404-38268882 |
| CCND3 | 63 | 17 | 7 | 10 | 0.1944 | SE@chr6@41909269-41909522@41907287-41916785 |
| BRAF | 103 | 16 | 4 | 12 | 0.3476 | FIVE@chr7@140808062-140808237@140808062-140808892 |
| IL6R | 28 | 15 | 3 | 12 | 0.3944 | SE@chr1@154435969-154436062@154435156-154448125 |
| MDM2 | 205 | 15 | 6 | 9 | 0.2465 | SE@chr12@68721118-68721177@68719654-68721841 |
| MAP2K1 | 31 | 14 | 0 | 14 | 0.2651 | SE@chr15@66484994-66485191@66481879-66487228 |
| STAT2 | 53 | 13 | 5 | 8 | 0.1576 | SE@chr12@56291220-56291306@56286645-56291631 |
| NTRK1 | 35 | 12 | 11 | 1 | 0.5901 | THREE@chr1@156787174-156791067@156787174-156791665 |
| ERBB3 | 43 | 12 | 3 | 9 | 0.3840 | MSE@chr12@56158902-56158920;56159587-56159730@56158711-56159975 |
| PIK3R5 | 56 | 10 | 4 | 6 | 0.2414 | SE@chr17@8912744-8916847@8911507-8965596 |
| STAT5A | 48 | 10 | 4 | 6 | 0.1207 | SE@chr17@42289866-42290022@42289539-42295619 |
| HSP90AA1 | 13 | 9 | 2 | 7 | 0.1703 | SE@chr14@102083034-102083302@102081821-102083546 |
| KRAS | 63 | 8 | 8 | 0 | 0.2619 | SE@chr12@25213114-25213206@25209911-25225614 |
| VEGFA | 18 | 8 | 1 | 7 | 0.2295 | SE@chr6@43781956-43782087@43778918-43784541 |
| HSP90B1 | 33 | 7 | 0 | 7 | 0.2271 | MSE@chr12@103931711-103931748;103932277-103932418@103931623-103932826 |
| MTOR | 25 | 6 | 1 | 5 | 0.5284 | SE@chr1@11082534-11082878@11081238-11087448 |
| CCNE1 | 15 | 6 | 0 | 6 | 0.2737 | THREE@chr19@29821817-29821996@29821817-29822240 |
| PIK3CB | 12 | 6 | 2 | 4 | 0.0559 | ALE@chr3@138679458-138681967;138684803-138688875;138688974-138691000;138691143-138694786;138698049-138698907;138699095-138704443;138704493-138707159;138707289-138712208;138712304-138714468;138714719-138733361@138732692-138733361 |
| PIK3R4 | 8 | 5 | 2 | 3 | 0.8126 | FIVE@chr3@130708492-130716396@130708492-130716558 |
| CDK4 | 19 | 5 | 0 | 5 | 0.1494 | THREE@chr12@57751736-57752175@57751342-57752175 |
| STAT5B | 25 | 5 | 0 | 5 | 0.0228 | SE@chr17@42216014-42216106@42212190-42217160 |
| PARP2 | 7 | 4 | 0 | 4 | 0.7465 | SE@chr14@20356590-20356689@20356434-20357051 |
| TSC2 | 64 | 4 | 1 | 3 | 0.0554 | THREE@chr16@2086379-2086732@2086379-2086767 |
| PIK3C2A | 24 | 3 | 0 | 3 | 0.3333 | SE@chr11@17148667-17148787@17147628-17150498 |
| FGFR4 | 60 | 3 | 0 | 3 | 0.2778 | SE@chr5@177041778-177041870@177041229-177044389 |
| AURKB | 6 | 3 | 1 | 2 | 0.1817 | SE@chr17@8209954-8210055@8207840-8210177 |
| ROS1 | 5 | 2 | 1 | 1 | 0.3543 | SE@chr6@117600096-117600171@117579064-117602004 |
| STAT3 | 70 | 2 | 1 | 1 | 0.1935 | FIVE@chr17@42317224-42322282@42317224-42322285 |
| PIK3C2B | 4 | 2 | 0 | 2 | 0.1856 | AFE@chr1@204489931-204490068;204469886-204489816;204465319-204468870@204465319-204466771 |
| WEE1 | 6 | 2 | 1 | 1 | 0.1542 | AFE@chr11@9574147-9574192;9574509-9575888@9575375-9575888 |
| CCND2 | 16 | 2 | 2 | 0 | 0.1402 | FIVE@chr12@4290449-4299860@4288990-4299860 |
| ARAF | 4 | 2 | 2 | 0 | 0.1321 | FIVE@chrX@47566543-47566639@47565350-47566639 |
| MAP2K2 | 84 | 2 | 0 | 2 | 0.0692 | THREE@chr19@4099414-4101019@4099378-4101019 |
| MS4A1 | 5 | 2 | 2 | 0 | 0.0021 | SE@chr11@60458049-60458208@60455945-60461072 |
| SMO | 2 | 1 | 0 | 1 | 0.2823 | SE@chr7@129209289-129209397@129208851-129210363 |
| PIK3R6 | 2 | 1 | 0 | 1 | 0.0855 | FIVE@chr17@8836923-8837803@8836923-8837819 |
| PIK3R2 | 5 | 1 | 1 | 0 | 0.0763 | THREE@chr19@18163388-18166023@18163388-18166160 |
| NRAS | 1 | 1 | 0 | 1 | 0.0449 | SE@chr1@114716050-114716177@114713978-114716658 |
| JAK3 | 20 | 1 | 0 | 1 | 0.0142 | SE@chr19@17843777-17843900@17843491-17844234 |
| BCL2 | 3 | 1 | 0 | 1 | 0.0045 | AFE@chr18@63318952-63319174;63128759-63318082@63128759-63317530 |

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
src="single_sample_outlier_GTEX_files/figure-commonmark/fig-overview-1.png"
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
src="single_sample_outlier_GTEX_files/figure-commonmark/fig-top-events-1.png"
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
| results/outlier_GTEX_SRR1790984_outlier_events.tsv | events outside the Tukey fences, with fences and distances |
| results/outlier_GTEX_SRR1790984_gene_summary.tsv | one row per gene, counting outlier events |
| results/outlier_GTEX_SRR1790984_all_events.tsv | every tested event with its background statistics and sample PSI |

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
