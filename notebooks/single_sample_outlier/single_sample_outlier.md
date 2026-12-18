# Single-sample splicing outlier analysis

2026-12-18

``` r
library(tidyverse)

knitr::opts_chunk$set(echo = TRUE)
theme_set(theme_bw(base_size = 11))

psi_file <- "~/splicing-compendium/v1_splice_compendium_zenodo/BALL_LCL_gene_panel_psi.tsv"                   # PSI matrix from extract_psi_columns.sh
sample_id <- "SRR1790984"                                   # the single sample to test
cohort_file <- "~/splicing-compendium/v1_splice_compendium_zenodo/B-ALL_CD22_concordance_runs.txt"            # background cohort: one SRR Run ID per line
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
| Sample of interest | SRR1790984 |
| Cohort IDs listed | 261 |
| Cohort IDs found in matrix | 261 |
| Background samples used | 260 |
| Sample was in cohort list | yes - excluded from background |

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
| tested: above or below | 36 | 0 | 0.5 |
| tested: above only (low fence \<= 0) | 917 | 284 | 12.9 |
| tested: below only (high fence \>= 1) | 3269 | 1857 | 45.8 |
| tested: no call possible (both fences outside 0-1) | 108 | 0 | 1.5 |
| not tested: background n \< 20 | 1309 | 805 | 18.4 |
| not tested: no background data | 1494 | 0 | 20.9 |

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
| background n \>= min_cohort_n  |   4330 |
| and background IQR \>= min_iqr |   4330 |
| and sample has a PSI value     |   3555 |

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
| above             |     68 |     1.9 |
| below             |    132 |     3.7 |
| within            |   3355 |    94.4 |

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
| ERBB3 | SE | annotated | SE@chr12@56162563-56162639@56162331-56162855 | above | 0.1489 | 0.0000 | 0.0000 | 0.1489 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 112 |
| MDM2 | THREE | unannotated | THREE@chr12@68808491-68808985@68808491-68809016 | above | 0.1176 | 0.0000 | 0.0000 | 0.1176 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 37 |
| JAK2 | AFE | annotated | AFE@chr9@4984765-4985940@4985630-4985940 | above | 0.1071 | 0.0000 | 0.0000 | 0.1071 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 192 |
| NTRK1 | THREE | unannotated | THREE@chr1@156787174-156787531@156787174-156791067 | above | 0.0769 | 0.0000 | 0.0000 | 0.0769 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 169 |
| PIK3R1 | SE | unannotated | SE@chr5@68240804-68240854@68227009-68273390 | above | 0.1234 | -0.0296 | 0.0493 | 0.0741 | 5.93 | 0.0000 | 0.0065 | 0.0197 | 0.0197 | 259 |
| KRAS | THREE | unannotated | THREE@chr12@25240639-25245274@25227412-25245274 | above | 0.1059 | -0.0206 | 0.0344 | 0.0715 | 7.70 | 0.0000 | 0.0000 | 0.0137 | 0.0137 | 244 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9556257-9573346@9553805-9573346 | above | 0.2500 | -0.1071 | 0.1786 | 0.0714 | 3.50 | 0.0000 | 0.0000 | 0.0714 | 0.0714 | 37 |
| PIK3R1 | THREE | unannotated | THREE@chr5@68227009-68243572@68227009-68254319 | above | 0.1220 | -0.0363 | 0.0605 | 0.0614 | 5.04 | 0.0000 | 0.0000 | 0.0242 | 0.0242 | 58 |
| PIK3C3 | SE | unannotated | SE@chr18@42047588-42048544@42043817-42049531 | above | 0.2542 | -0.1005 | 0.2087 | 0.0455 | 2.65 | 0.0154 | 0.0492 | 0.0927 | 0.0773 | 246 |
| NTRK1 | THREE | unannotated | THREE@chr1@156787174-156787531@156787174-156791665 | above | 0.0455 | 0.0000 | 0.0000 | 0.0455 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 177 |
| PIK3R1 | MSE | unannotated | MSE@chr5@68240804-68240854;68242956-68243145@68227009-68273390 | above | 0.2821 | -0.1183 | 0.2394 | 0.0427 | 2.70 | 0.0158 | 0.0409 | 0.1053 | 0.0894 | 259 |
| PIK3R1 | FIVE | unannotated | FIVE@chr5@68252258-68273390@68243145-68273390 | above | 0.0417 | 0.0000 | 0.0000 | 0.0417 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 43 |
| BRAF | FIVE | annotated | FIVE@chr7@140808062-140808883@140808062-140808892 | above | 0.0400 | 0.0000 | 0.0000 | 0.0400 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 230 |
| NTRK1 | SE | unannotated | SE@chr1@156787531-156787551@156787174-156791067 | above | 0.0400 | 0.0000 | 0.0000 | 0.0400 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 169 |
| JAK2 | AFE | annotated | AFE@chr9@4985173-4985940@4985630-4985940 | above | 0.0385 | 0.0000 | 0.0000 | 0.0385 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 192 |
| JAK2 | AFE | unannotated | AFE@chr9@4985469-4985940@4985630-4985940 | above | 0.0385 | 0.0000 | 0.0000 | 0.0385 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 192 |
| PIK3CG | THREE | unannotated | THREE@chr7@106905012-106905087@106905012-106905109 | above | 0.0361 | 0.0000 | 0.0000 | 0.0361 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 166 |
| IL6R | THREE | unannotated | THREE@chr1@154449980-154454073@154449980-154454488 | above | 0.0333 | 0.0000 | 0.0000 | 0.0333 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 121 |
| PIK3R5 | SE | unannotated | SE@chr17@8912744-8916847@8911507-8965596 | above | 0.2414 | -0.1250 | 0.2083 | 0.0330 | 2.59 | 0.0000 | 0.0256 | 0.0833 | 0.0833 | 205 |
| FGFR1 | FIVE | annotated | FIVE@chr8@38348215-38381590@38348215-38381799 | above | 0.0316 | 0.0000 | 0.0000 | 0.0316 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 259 |
| PIK3C3 | FIVE | unannotated | FIVE@chr18@42021402-42027443@42020705-42027443 | above | 0.0303 | 0.0000 | 0.0000 | 0.0303 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 232 |
| IGF1R | SE | unannotated | SE@chr15@98900692-98900763@98899621-98908685 | above | 0.0286 | 0.0000 | 0.0000 | 0.0286 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 169 |
| PIK3CG | THREE | unannotated | THREE@chr7@106886292-106904761@106886292-106905109 | above | 0.0276 | 0.0000 | 0.0000 | 0.0276 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 254 |
| AURKB | SE | annotated | SE@chr17@8209954-8210055@8207840-8210177 | above | 0.2143 | -0.0467 | 0.1873 | 0.0270 | 2.44 | 0.0410 | 0.0714 | 0.0995 | 0.0585 | 191 |
| KRAS | THREE | unannotated | THREE@chr12@25243398-25245274@25227412-25245274 | above | 0.0256 | 0.0000 | 0.0000 | 0.0256 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 244 |
| PIK3C3 | THREE | unannotated | THREE@chr18@42004541-42010180@42004541-42013442 | above | 0.0244 | 0.0000 | 0.0000 | 0.0244 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 244 |
| JAK1 | AFE | unannotated | AFE@chr1@64991414-65044480;64989494-64991298;64886341-64989435@64886341-64966333 | above | 0.0237 | 0.0000 | 0.0000 | 0.0237 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 260 |
| JAK1 | AFE | unannotated | AFE@chr1@65058667-65066628;64992243-64994132;64989494-64991298;64979868-64989435;64886341-64974518@64886341-64966333 | above | 0.0248 | -0.0010 | 0.0016 | 0.0232 | 39.04 | 0.0000 | 0.0000 | 0.0006 | 0.0006 | 260 |
| PIK3C3 | SE | unannotated | SE@chr18@42045374-42048544@42043817-42049531 | above | 0.3125 | -0.1273 | 0.2895 | 0.0230 | 2.31 | 0.0290 | 0.0714 | 0.1332 | 0.1042 | 246 |
| JAK1 | THREE | annotated | THREE@chr1@64876473-64879025@64873523-64879025 | above | 0.0882 | -0.0202 | 0.0661 | 0.0221 | 3.16 | 0.0122 | 0.0200 | 0.0337 | 0.0216 | 259 |
| JAK1 | AFE | unannotated | AFE@chr1@64995088-65002409;64993581-64994987;64989494-64991298;64979868-64989435;64974715-64979563;64886341-64974575@64886341-64966333 | above | 0.0208 | 0.0000 | 0.0000 | 0.0208 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 260 |
| PIK3CD | THREE | unannotated | THREE@chr1@9610805-9611674@9610805-9611753 | above | 0.0200 | 0.0000 | 0.0000 | 0.0200 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 231 |
| JAK1 | AFE | annotated | AFE@chr1@64995088-65002329;64993581-64994987;64992889-64993472;64991441-64992749;64989494-64991298;64979868-64989435;64886341-64979563@64886341-64966333 | above | 0.0179 | 0.0000 | 0.0000 | 0.0179 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 260 |
| JAK1 | AFE | annotated | AFE@chr1@64995088-65067604;64991441-64994987;64989494-64991298;64886341-64989435@64886341-64966333 | above | 0.0179 | 0.0000 | 0.0000 | 0.0179 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 260 |
| JAK1 | AFE | annotated | AFE@chr1@64995088-65067604;64991444-64994987;64989494-64991298;64886341-64989435@64886341-64966333 | above | 0.0179 | 0.0000 | 0.0000 | 0.0179 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 260 |
| JAK1 | AFE | unannotated | AFE@chr1@64995088-65044480;64991441-64994987;64989494-64991298;64886341-64989435@64886341-64966333 | above | 0.0179 | 0.0000 | 0.0000 | 0.0179 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 260 |
| JAK1 | AFE | unannotated | AFE@chr1@65001965-65002329;64979868-64989435;64886341-64974575@64886341-64966333 | above | 0.0179 | 0.0000 | 0.0000 | 0.0179 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 260 |
| PIK3R1 | MSE | unannotated | MSE@chr5@68240809-68240854;68242956-68243145@68227009-68273390 | above | 0.2425 | -0.1129 | 0.2246 | 0.0178 | 2.44 | 0.0137 | 0.0363 | 0.0981 | 0.0844 | 259 |
| PIK3C3 | SE | unannotated | SE@chr18@41993621-41993830@41993341-41995890 | above | 0.0175 | 0.0000 | 0.0000 | 0.0175 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 248 |
| PIK3R1 | MSE | unannotated | MSE@chr5@68237092-68239937;68240804-68240854;68242956-68243145@68227009-68273390 | above | 0.2201 | -0.1024 | 0.2029 | 0.0173 | 2.46 | 0.0120 | 0.0326 | 0.0884 | 0.0763 | 259 |
| NTRK1 | THREE | unannotated | THREE@chr1@156787174-156787531@156787174-156791697 | above | 0.0163 | 0.0000 | 0.0000 | 0.0163 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 257 |
| STAT5A | SE | unannotated | SE@chr17@42288930-42289034@42288598-42289402 | above | 0.0390 | -0.0139 | 0.0232 | 0.0158 | 4.21 | 0.0000 | 0.0000 | 0.0093 | 0.0093 | 239 |
| STAT5A | SE | unannotated | SE@chr17@42288930-42288997@42288598-42289402 | above | 0.0390 | -0.0142 | 0.0236 | 0.0154 | 4.13 | 0.0000 | 0.0000 | 0.0094 | 0.0094 | 239 |
| PIK3R1 | SE | unannotated | SE@chr5@68240809-68240854@68227009-68273390 | above | 0.0305 | -0.0092 | 0.0153 | 0.0152 | 4.97 | 0.0000 | 0.0000 | 0.0061 | 0.0061 | 259 |
| JAK1 | AFE | annotated | AFE@chr1@65003254-65067604;64995088-65003121;64993581-64994987;64991441-64993472;64989494-64991298;64979868-64989435;64979732-64979811;64886341-64979563@64886341-64966333 | above | 0.0157 | -0.0009 | 0.0015 | 0.0142 | 26.48 | 0.0000 | 0.0000 | 0.0006 | 0.0006 | 260 |
| MDM2 | SE | annotated | SE@chr12@68820885-68820910@68820374-68824363 | above | 0.0138 | 0.0000 | 0.0000 | 0.0138 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 258 |
| STAT2 | FIVE | annotated | FIVE@chr12@56286645-56299828@56286645-56300160 | above | 0.0319 | -0.0109 | 0.0182 | 0.0138 | 4.40 | 0.0000 | 0.0000 | 0.0073 | 0.0073 | 259 |
| RAF1 | SE | annotated | SE@chr3@12661337-12663060@12618747-12663813 | above | 0.0237 | -0.0061 | 0.0102 | 0.0135 | 5.80 | 0.0000 | 0.0000 | 0.0041 | 0.0041 | 259 |
| PIK3CG | THREE | unannotated | THREE@chr7@106886292-106904890@106886292-106905109 | above | 0.0784 | -0.0395 | 0.0658 | 0.0126 | 2.73 | 0.0000 | 0.0065 | 0.0263 | 0.0263 | 254 |
| CCND3 | FIVE | annotated | FIVE@chr6@41937394-42030009@41937394-42048501 | above | 0.0294 | -0.0101 | 0.0169 | 0.0125 | 4.36 | 0.0000 | 0.0000 | 0.0067 | 0.0067 | 251 |
| JAK2 | SE | unannotated | SE@chr9@5125083-5125165@5123121-5126333 | above | 0.0375 | -0.0156 | 0.0260 | 0.0115 | 3.60 | 0.0000 | 0.0000 | 0.0104 | 0.0104 | 214 |
| STAT2 | FIVE | annotated | FIVE@chr12@56286645-56299926@56286645-56300160 | above | 0.0130 | -0.0017 | 0.0028 | 0.0102 | 11.53 | 0.0000 | 0.0000 | 0.0011 | 0.0011 | 259 |
| TSC2 | FIVE | annotated | FIVE@chr16@2077726-2079032@2076585-2079032 | above | 0.0102 | 0.0000 | 0.0000 | 0.0102 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 250 |
| STAT1 | THREE | unannotated | THREE@chr2@191003207-191007563@191001163-191007563 | above | 0.0096 | 0.0000 | 0.0000 | 0.0096 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 251 |
| RPTOR | SE | unannotated | SE@chr17@80933963-80937799@80925480-80940496 | above | 0.0698 | -0.0366 | 0.0610 | 0.0088 | 2.86 | 0.0000 | 0.0000 | 0.0244 | 0.0244 | 201 |
| JAK2 | SE | unannotated | SE@chr9@4856212-4856272@4849550-4860125 | above | 0.0267 | -0.0111 | 0.0184 | 0.0082 | 3.62 | 0.0000 | 0.0000 | 0.0074 | 0.0074 | 221 |
| NTRK1 | SE | unannotated | SE@chr1@156787531-156787551@156787174-156791697 | above | 0.0082 | 0.0000 | 0.0000 | 0.0082 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 257 |
| PIK3R1 | SE | unannotated | SE@chr5@68243572-68254491@68227009-68273390 | above | 0.1259 | -0.0560 | 0.1184 | 0.0076 | 2.23 | 0.0094 | 0.0288 | 0.0530 | 0.0436 | 259 |
| HDAC7 | FIVE | annotated | FIVE@chr12@47784217-47784695@47784217-47785387 | above | 0.0197 | -0.0076 | 0.0127 | 0.0070 | 3.89 | 0.0000 | 0.0000 | 0.0051 | 0.0051 | 260 |
| AKT2 | FIVE | annotated | FIVE@chr19@40265351-40279738@40265351-40285181 | above | 0.0070 | 0.0000 | 0.0000 | 0.0070 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 259 |
| PIK3CG | FIVE | unannotated | FIVE@chr7@106889344-106905109@106886292-106905109 | above | 0.0070 | 0.0000 | 0.0000 | 0.0070 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 254 |
| STAT3 | THREE | annotated | THREE@chr17@42329791-42331472@42329776-42331472 | above | 0.0172 | -0.0071 | 0.0119 | 0.0054 | 3.63 | 0.0000 | 0.0000 | 0.0047 | 0.0047 | 254 |
| RAF1 | SE | annotated | SE@chr3@12603478-12603537@12600415-12604136 | above | 0.0278 | -0.0102 | 0.0226 | 0.0052 | 2.71 | 0.0021 | 0.0056 | 0.0103 | 0.0082 | 259 |
| AKT2 | SE | unannotated | SE@chr19@40279738-40282444@40265351-40285181 | above | 0.0035 | 0.0000 | 0.0000 | 0.0035 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 259 |
| STAT1 | THREE | annotated | THREE@chr2@190979106-190979772@190979001-190979772 | above | 0.0164 | -0.0082 | 0.0136 | 0.0028 | 3.02 | 0.0000 | 0.0000 | 0.0054 | 0.0054 | 246 |
| HDAC7 | FIVE | unannotated | FIVE@chr12@47784217-47785152@47784217-47785387 | above | 0.0025 | 0.0000 | 0.0000 | 0.0025 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 260 |
| HDAC7 | SE | annotated | SE@chr12@47784695-47784801@47784217-47785387 | above | 0.0100 | -0.0047 | 0.0078 | 0.0022 | 3.20 | 0.0000 | 0.0000 | 0.0031 | 0.0031 | 260 |
| PARP1 | FIVE | annotated | FIVE@chr1@226385680-226386219@226385680-226386326 | above | 0.0017 | 0.0000 | 0.0000 | 0.0017 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 255 |
| FGFR1 | THREE | unannotated | THREE@chr8@38268461-38268882@38268404-38268882 | below | 0.6471 | 0.7727 | 1.1364 | 0.1257 | -3.59 | 0.9091 | 0.9737 | 1.0000 | 0.0909 | 137 |
| CCNE1 | SE | unannotated | SE@chr19@29820838-29820848@29817541-29821722 | below | 0.8788 | 1.0000 | 1.0000 | 0.1212 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 83 |
| CCNE1 | SE | unannotated | SE@chr19@29820807-29820848@29817541-29821722 | below | 0.8824 | 1.0000 | 1.0000 | 0.1176 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 86 |
| JAK2 | FIVE | annotated | FIVE@chr9@4985630-4985940@4984765-4985940 | below | 0.8929 | 1.0000 | 1.0000 | 0.1071 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 192 |
| RAF1 | THREE | annotated | THREE@chr3@12591851-12599691@12591789-12599691 | below | 0.9091 | 1.0000 | 1.0000 | 0.0909 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 50 |
| RPTOR | MSE | unannotated | MSE@chr17@80917653-80919608;80922724-80922827@80908929-80923490 | below | 0.9118 | 1.0000 | 1.0000 | 0.0882 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 144 |
| PIK3R6 | FIVE | annotated | FIVE@chr17@8836923-8837803@8836923-8837819 | below | 0.8750 | 0.9621 | 1.0227 | 0.0871 | -8.25 | 0.9848 | 1.0000 | 1.0000 | 0.0152 | 113 |
| AKT2 | AFE | unannotated | AFE@chr19@40284808-40294207;40265351-40279107@40265351-40279738 | below | 0.9231 | 1.0000 | 1.0000 | 0.0769 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 56 |
| TSC1 | MSE | annotated | MSE@chr9@132910571-132910689;132911002-132911113@132907370-132911453 | below | 0.9231 | 1.0000 | 1.0000 | 0.0769 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 221 |
| AKT2 | SE | unannotated | SE@chr19@40279107-40279249@40265351-40279738 | below | 0.9231 | 1.0000 | 1.0000 | 0.0769 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 57 |
| AKT2 | SE | unannotated | SE@chr19@40279107-40279279@40265351-40279738 | below | 0.9231 | 1.0000 | 1.0000 | 0.0769 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 58 |
| AKT2 | AFE | unannotated | AFE@chr19@40282561-40282667;40265351-40279107@40265351-40279738 | below | 0.9259 | 1.0000 | 1.0000 | 0.0741 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 87 |
| AKT2 | SE | unannotated | SE@chr19@40279107-40279252@40265351-40279738 | below | 0.9310 | 1.0000 | 1.0000 | 0.0690 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 60 |
| PIK3C3 | MSE | unannotated | MSE@chr18@42033826-42033957;42035977-42036090@42029441-42037692 | below | 0.9348 | 1.0000 | 1.0000 | 0.0652 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 201 |
| TSC1 | MSE | annotated | MSE@chr9@132910571-132910692;132911002-132911113@132907370-132911453 | below | 0.9362 | 1.0000 | 1.0000 | 0.0638 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 222 |
| CCNE1 | SE | unannotated | SE@chr19@29820702-29820848@29817541-29821722 | below | 0.9437 | 1.0000 | 1.0000 | 0.0563 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 141 |
| PIK3CB | ALE | unannotated | ALE@chr3@138679458-138681967;138684803-138688875;138688974-138691000;138691143-138694786;138698049-138698907;138699095-138704443;138704493-138707159;138707289-138712208;138712304-138714468;138714719-138733361@138732692-138733361 | below | 0.9441 | 1.0000 | 1.0000 | 0.0559 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 106 |
| TSC1 | SE | unannotated | SE@chr9@132910571-132910689@132907370-132911453 | below | 0.9444 | 1.0000 | 1.0000 | 0.0556 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 190 |
| FGFR1 | AFE | unannotated | AFE@chr8@38457534-38467981;38429948-38457356;38428435-38429682;38428093-38428352;38426245-38427921;38424699-38426122;38421941-38424509;38419735-38421797;38418373-38419533;38417991-38418228;38417416-38417870;38416060-38417306;38414901-38415870;38414629-38414779;38414289-38414559;38414023-38414152;38413804-38413918;38348215-38410894@38348215-38381590 | below | 0.9485 | 1.0000 | 1.0000 | 0.0515 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 193 |
| TSC1 | SE | annotated | SE@chr9@132927201-132927304@132923492-132928767 | below | 0.7000 | 0.7500 | 1.1500 | 0.0500 | -2.76 | 0.9000 | 0.9762 | 1.0000 | 0.1000 | 229 |
| PIK3CB | ALE | unannotated | ALE@chr3@138640542-138644239;138650836-138654782;138655526-138656142;138656274-138657690;138657835-138663906;138664029-138665036;138665203-138681967;138682045-138683678;138683787-138684625;138684803-138688875;138688974-138691000;138691143-138694786;138694907-138698907;138699095-138704443;138704493-138707159;138707289-138712208;138712304-138714468;138714719-138733361@138732692-138733361 | below | 0.9504 | 1.0000 | 1.0000 | 0.0496 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 147 |
| PIK3CB | ALE | unannotated | ALE@chr3@138620059-138654782;138655526-138656142;138656274-138657690;138657835-138663906;138664029-138665036;138665203-138681967;138682045-138683678;138683787-138684625;138684803-138688875;138688974-138691000;138691143-138694786;138694907-138698907;138699095-138704443;138704493-138707159;138707289-138712208;138712304-138714468;138714719-138733361@138732692-138733361 | below | 0.9530 | 1.0000 | 1.0000 | 0.0470 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 155 |
| PIK3CD | THREE | unannotated | THREE@chr1@9607789-9610506@9607789-9610560 | below | 0.9545 | 1.0000 | 1.0000 | 0.0455 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 117 |
| BCL6 | MSE | unannotated | MSE@chr3@187731709-187731868;187733533-187733703@187730021-187734869 | below | 0.9569 | 1.0000 | 1.0000 | 0.0431 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 246 |
| PIK3CD | SE | unannotated | SE@chr1@9609840-9609911@9607789-9610560 | below | 0.9574 | 1.0000 | 1.0000 | 0.0426 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 150 |
| TSC1 | FIVE | annotated | FIVE@chr9@132907370-132910571@132907370-132911453 | below | 0.9583 | 1.0000 | 1.0000 | 0.0417 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 221 |
| PIK3CD | SE | unannotated | SE@chr1@9567284-9567361@9556257-9573346 | below | 0.9583 | 1.0000 | 1.0000 | 0.0417 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 200 |
| AKT2 | FIVE | annotated | FIVE@chr19@40265351-40279107@40265351-40279738 | below | 0.9600 | 1.0000 | 1.0000 | 0.0400 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 142 |
| AKT2 | AFE | unannotated | AFE@chr19@40347365-40348324;40341890-40343475;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40295341-40322028;40284808-40292593;40265351-40279107@40265351-40279738 | below | 0.9610 | 1.0000 | 1.0000 | 0.0390 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 197 |
| BCL6 | SE | unannotated | SE@chr3@187731709-187733921@187730021-187734869 | below | 0.9627 | 1.0000 | 1.0000 | 0.0373 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 248 |
| BCL6 | SE | unannotated | SE@chr3@187731709-187731930@187730021-187734869 | below | 0.9645 | 1.0000 | 1.0000 | 0.0355 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 248 |
| TSC1 | SE | annotated | SE@chr9@132925587-132927304@132923492-132928767 | below | 0.7857 | 0.8209 | 1.1075 | 0.0352 | -2.80 | 0.9284 | 0.9866 | 1.0000 | 0.0716 | 250 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326483-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40265351-40279738 | below | 0.9648 | 1.0000 | 1.0000 | 0.0352 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 219 |
| TSC1 | ALE | unannotated | ALE@chr9@132892722-132893123;132896754-132897184;132897345-132897423;132897610-132900715;132900837-132901589;132901699-132902605;132902787-132903651;132903817-132904411;132904454-132905581;132906139-132906731;132906835-132907301;132907370-132910571;132910692-132911002;132911113-132911453;132911568-132912282;132912457-132921363;132921436-132921819;132921973-132923348;132923492-132925587;132925739-132927201;132927304-132928767;132928952-132935033;132935095-132944547@132939276-132944547 | below | 0.9659 | 1.0000 | 1.0000 | 0.0341 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 246 |
| JAK2 | SE | unannotated | SE@chr9@4985940-4986022@4966194-5021963 | below | 0.9667 | 1.0000 | 1.0000 | 0.0333 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 153 |
| JAK2 | AFE | unannotated | AFE@chr9@4793227-4799159;4799273-4823548;4823619-4826858;4827033-4833154;4833228-4834141;4834265-4841232;4841357-4844525;4844681-4849447;4849550-4860125;4860901-4966107;4966194-4985940@4984765-4985940 | below | 0.9670 | 1.0000 | 1.0000 | 0.0330 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 217 |
| RPTOR | SE | unannotated | SE@chr17@80922724-80922827@80908929-80923490 | below | 0.9685 | 1.0000 | 1.0000 | 0.0315 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 242 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341786;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40265351-40279738 | below | 0.9685 | 1.0000 | 1.0000 | 0.0315 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 223 |
| BCL6 | MSE | unannotated | MSE@chr3@187731709-187731930;187733533-187733703@187730021-187734869 | below | 0.9693 | 1.0000 | 1.0000 | 0.0307 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 256 |
| PIK3CD | MSE | unannotated | MSE@chr1@9567284-9567361;9570258-9570358@9556257-9573346 | below | 0.9705 | 1.0000 | 1.0000 | 0.0295 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 252 |
| PIK3CD | ALE | unannotated | ALE@chr1@9614665-9614689;9611890-9612986@9611890-9613072 | below | 0.9706 | 1.0000 | 1.0000 | 0.0294 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 191 |
| PIK3CD | ALE | unannotated | ALE@chr1@9614704-9614770;9611890-9612986@9611890-9613072 | below | 0.9706 | 1.0000 | 1.0000 | 0.0294 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 191 |
| PIK3CD | ALE | unannotated | ALE@chr1@9614865-9621641;9611890-9612986@9611890-9613072 | below | 0.9706 | 1.0000 | 1.0000 | 0.0294 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 191 |
| PIK3CD | ALE | unannotated | ALE@chr1@9614925-9618832;9611890-9612986@9611890-9613072 | below | 0.9706 | 1.0000 | 1.0000 | 0.0294 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 191 |
| STAT2 | MSE | unannotated | MSE@chr12@56300160-56308446;56309966-56310029@56286645-56310498 | below | 0.9717 | 1.0000 | 1.0000 | 0.0283 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 258 |
| PIK3CD | ALE | unannotated | ALE@chr1@9614925-9622026;9611890-9612986@9611890-9613072 | below | 0.9726 | 1.0000 | 1.0000 | 0.0274 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 197 |
| RPTOR | ALE | unannotated | ALE@chr17@80966126-80981661;80963057-80964262;80962577-80962928;80960205-80961394;80957730-80960078;80949547-80957624;80947351-80949443;80945781-80947227;80940601-80945667;80925480-80940496@80925480-80929942 | below | 0.9729 | 1.0000 | 1.0000 | 0.0271 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 239 |
| JAK2 | AFE | unannotated | AFE@chr9@4793227-4823548;4823619-4826858;4827033-4833154;4833228-4834141;4834265-4841232;4841357-4844525;4844681-4849447;4849550-4860125;4860901-4966107;4966194-4985940@4984765-4985940 | below | 0.9730 | 1.0000 | 1.0000 | 0.0270 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 234 |
| CCND2 | SE | unannotated | SE@chr12@4349819-4349896@4337160-4351267 | below | 0.9732 | 1.0000 | 1.0000 | 0.0268 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 224 |
| RPTOR | ALE | unannotated | ALE@chr17@80966126-80981661;80963057-80964262;80962577-80962928;80961480-80962461;80960205-80961394;80957730-80960078;80949547-80957624;80947351-80949443;80945781-80947227;80940601-80945667;80925480-80940496@80925480-80929942 | below | 0.9742 | 1.0000 | 1.0000 | 0.0258 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 239 |
| RPTOR | AFE | unannotated | AFE@chr17@80743427-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729@80892365-80892729 | below | 0.9743 | 1.0000 | 1.0000 | 0.0257 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 246 |
| CCNE1 | THREE | unannotated | THREE@chr19@29817541-29820702@29817541-29820807 | below | 0.9744 | 1.0000 | 1.0000 | 0.0256 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 136 |
| RPTOR | AFE | unannotated | AFE@chr17@80790429-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729@80892365-80892729 | below | 0.9747 | 1.0000 | 1.0000 | 0.0253 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 246 |
| SMO | SE | annotated | SE@chr7@129209289-129209397@129208851-129210363 | below | 0.6000 | 0.6250 | 1.2250 | 0.0250 | -2.15 | 0.8500 | 0.9231 | 1.0000 | 0.1500 | 105 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754524-80768222;80774326-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729@80892365-80892729 | below | 0.9752 | 1.0000 | 1.0000 | 0.0248 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 250 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80887195-80891720;80891837-80892729@80892365-80892729 | below | 0.9758 | 1.0000 | 1.0000 | 0.0242 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 254 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80887195-80891720;80891837-80892729@80892365-80892729 | below | 0.9758 | 1.0000 | 1.0000 | 0.0242 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 254 |
| RPTOR | AFE | unannotated | AFE@chr17@80553530-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729@80892365-80892729 | below | 0.9759 | 1.0000 | 1.0000 | 0.0241 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 251 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80709114-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80880489-80883419;80883484-80883781;80883972-80885008;80891837-80892729@80892365-80892729 | below | 0.9760 | 1.0000 | 1.0000 | 0.0240 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 253 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80891720;80891837-80892729@80892365-80892729 | below | 0.9762 | 1.0000 | 1.0000 | 0.0238 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 254 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729@80892365-80892729 | below | 0.9773 | 1.0000 | 1.0000 | 0.0227 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 254 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729@80892365-80892729 | below | 0.9775 | 1.0000 | 1.0000 | 0.0225 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 256 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9567361-9573346@9556257-9573346 | below | 0.9776 | 1.0000 | 1.0000 | 0.0224 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 235 |
| RPTOR | AFE | unannotated | AFE@chr17@80857654-80857790;80857900-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729@80892365-80892729 | below | 0.9777 | 1.0000 | 1.0000 | 0.0223 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 248 |
| PIK3C3 | SE | unannotated | SE@chr18@42033826-42033957@42029441-42037692 | below | 0.9778 | 1.0000 | 1.0000 | 0.0222 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 248 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754524-80768222;80774326-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9778 | 1.0000 | 1.0000 | 0.0222 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 250 |
| RPTOR | AFE | unannotated | AFE@chr17@80743427-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9780 | 1.0000 | 1.0000 | 0.0220 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 247 |
| PIK3CD | THREE | unannotated | THREE@chr1@9607789-9609840@9607789-9610560 | below | 0.9783 | 1.0000 | 1.0000 | 0.0217 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 190 |
| RPTOR | AFE | unannotated | AFE@chr17@80790429-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9784 | 1.0000 | 1.0000 | 0.0216 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 247 |
| RPTOR | AFE | unannotated | AFE@chr17@80553530-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9785 | 1.0000 | 1.0000 | 0.0215 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 251 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80887195-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9787 | 1.0000 | 1.0000 | 0.0213 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 254 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80709114-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80880489-80883419;80883484-80883781;80883972-80885008;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9788 | 1.0000 | 1.0000 | 0.0212 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 254 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80887195-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9788 | 1.0000 | 1.0000 | 0.0212 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 255 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9793 | 1.0000 | 1.0000 | 0.0207 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 255 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9795 | 1.0000 | 1.0000 | 0.0205 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 256 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9799 | 1.0000 | 1.0000 | 0.0201 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 256 |
| BCL6 | FIVE | unannotated | FIVE@chr3@187730021-187731709@187730021-187734869 | below | 0.9810 | 1.0000 | 1.0000 | 0.0190 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| PIK3CG | THREE | unannotated | THREE@chr7@106886292-106889422@106886292-106904761 | below | 0.9365 | 0.9554 | 1.0268 | 0.0188 | -3.56 | 0.9821 | 1.0000 | 1.0000 | 0.0179 | 169 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9570358-9573346@9556257-9573346 | below | 0.9815 | 1.0000 | 1.0000 | 0.0185 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 256 |
| RPTOR | AFE | unannotated | AFE@chr17@80890133-80891720;80891837-80892729@80892365-80892729 | below | 0.9817 | 1.0000 | 1.0000 | 0.0183 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 234 |
| RPTOR | AFE | unannotated | AFE@chr17@80886910-80891720;80891837-80892729@80892365-80892729 | below | 0.9821 | 1.0000 | 1.0000 | 0.0179 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 234 |
| RPTOR | AFE | unannotated | AFE@chr17@80857654-80857790;80857900-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9822 | 1.0000 | 1.0000 | 0.0178 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 248 |
| RPTOR | AFE | unannotated | AFE@chr17@80879983-80880415;80883484-80883781;80883972-80885008;80892869-80893707@80893209-80893707 | below | 0.9825 | 1.0000 | 1.0000 | 0.0175 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 246 |
| TSC1 | MSE | annotated | MSE@chr9@132925587-132925739;132927201-132927304@132923492-132928767 | below | 0.7831 | 0.8003 | 1.1198 | 0.0172 | -2.53 | 0.9201 | 0.9850 | 1.0000 | 0.0799 | 248 |
| CCNE1 | SE | unannotated | SE@chr19@29822446-29822603@29822351-29823655 | below | 0.9835 | 1.0000 | 1.0000 | 0.0165 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 171 |
| RAF1 | MSE | annotated | MSE@chr3@12603478-12603537;12604136-12604289;12606201-12606299@12600415-12608766 | below | 0.9836 | 1.0000 | 1.0000 | 0.0164 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| STAT2 | SE | unannotated | SE@chr12@56300160-56308446@56286645-56309966 | below | 0.9744 | 0.9893 | 1.0064 | 0.0150 | -6.00 | 0.9957 | 1.0000 | 1.0000 | 0.0043 | 259 |
| RPTOR | AFE | unannotated | AFE@chr17@80892365-80892729;80892869-80893707@80893209-80893707 | below | 0.9855 | 1.0000 | 1.0000 | 0.0145 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 238 |
| STAT2 | AFE | unannotated | AFE@chr12@56312714-56314216;56311054-56311211;56310595-56310958;56286645-56300160@56286645-56299926 | below | 0.9806 | 0.9950 | 1.0030 | 0.0143 | -9.64 | 0.9980 | 1.0000 | 1.0000 | 0.0020 | 259 |
| MAP2K1 | THREE | unannotated | THREE@chr15@66487292-66489215@66487292-66489718 | below | 0.9858 | 1.0000 | 1.0000 | 0.0142 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| RAF1 | SE | annotated | SE@chr3@12604136-12604289@12600415-12608766 | below | 0.9866 | 1.0000 | 1.0000 | 0.0134 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| STAT1 | SE | annotated | SE@chr2@190989615-190989674@190987068-190991228 | below | 0.9868 | 1.0000 | 1.0000 | 0.0132 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 247 |
| STAT1 | THREE | annotated | THREE@chr2@190986947-190987039@190986941-190987039 | below | 0.9868 | 1.0000 | 1.0000 | 0.0132 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 246 |
| STAT1 | THREE | annotated | THREE@chr2@191009107-191009876@191009046-191009876 | below | 0.9868 | 1.0000 | 1.0000 | 0.0132 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 252 |
| CCNE1 | FIVE | unannotated | FIVE@chr19@29822603-29823655@29822351-29823655 | below | 0.9870 | 1.0000 | 1.0000 | 0.0130 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 173 |
| PIK3CG | FIVE | unannotated | FIVE@chr7@106905012-106905109@106889344-106905109 | below | 0.9877 | 1.0000 | 1.0000 | 0.0123 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 166 |
| RPTOR | AFE | unannotated | AFE@chr17@80890133-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9878 | 1.0000 | 1.0000 | 0.0122 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 246 |
| STAT2 | AFE | unannotated | AFE@chr12@56312714-56314216;56311054-56311211;56310595-56310958;56286645-56300160@56286645-56299828 | below | 0.9529 | 0.9651 | 1.0210 | 0.0121 | -3.37 | 0.9860 | 1.0000 | 1.0000 | 0.0140 | 259 |
| RPTOR | AFE | unannotated | AFE@chr17@80886910-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9879 | 1.0000 | 1.0000 | 0.0121 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 246 |
| STAT5B | THREE | annotated | THREE@chr17@42212190-42216014@42212185-42216014 | below | 0.9882 | 1.0000 | 1.0000 | 0.0118 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 254 |
| MAP2K1 | SE | unannotated | SE@chr15@66489215-66489276@66487292-66489718 | below | 0.9883 | 1.0000 | 1.0000 | 0.0117 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| JAK2 | AFE | unannotated | AFE@chr9@4793227-4799159;4799273-4823548;4823619-4826858;4827033-4833154;4833228-4834141;4834265-4841232;4841357-4844525;4844681-4849447;4849550-4860125;4860901-4966107;4966194-4985940@4985173-4985940 | below | 0.9888 | 1.0000 | 1.0000 | 0.0112 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 217 |
| JAK2 | AFE | unannotated | AFE@chr9@4793227-4799159;4799273-4823548;4823619-4826858;4827033-4833154;4833228-4834141;4834265-4841232;4841357-4844525;4844681-4849447;4849550-4860125;4860901-4966107;4966194-4985940@4985469-4985940 | below | 0.9888 | 1.0000 | 1.0000 | 0.0112 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 217 |
| PIK3CA | MSE | annotated | MSE@chr3@179378341-179378443;179378585-179378814@179377448-179385569 | below | 0.9890 | 1.0000 | 1.0000 | 0.0110 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 241 |
| MAP2K1 | FIVE | unannotated | FIVE@chr15@66489276-66489718@66487292-66489718 | below | 0.9901 | 1.0000 | 1.0000 | 0.0099 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 257 |
| STAT1 | THREE | unannotated | THREE@chr2@190970717-190974830@190946566-190974830 | below | 0.9901 | 1.0000 | 1.0000 | 0.0099 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 251 |
| STAT2 | FIVE | unannotated | FIVE@chr12@56286645-56300160@56286645-56310498 | below | 0.9902 | 1.0000 | 1.0000 | 0.0098 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| JAK2 | AFE | unannotated | AFE@chr9@4793227-4823548;4823619-4826858;4827033-4833154;4833228-4834141;4834265-4841232;4841357-4844525;4844681-4849447;4849550-4860125;4860901-4966107;4966194-4985940@4985173-4985940 | below | 0.9908 | 1.0000 | 1.0000 | 0.0092 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 234 |
| JAK2 | AFE | unannotated | AFE@chr9@4793227-4823548;4823619-4826858;4827033-4833154;4833228-4834141;4834265-4841232;4841357-4844525;4844681-4849447;4849550-4860125;4860901-4966107;4966194-4985940@4985469-4985940 | below | 0.9908 | 1.0000 | 1.0000 | 0.0092 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 234 |
| PARP2 | MSE | annotated | MSE@chr14@20350526-20350622;20351047-20351122@20346913-20352245 | below | 0.9909 | 1.0000 | 1.0000 | 0.0091 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 242 |
| STAT5B | THREE | annotated | THREE@chr17@42207728-42210171@42207665-42210171 | below | 0.9710 | 0.9796 | 1.0122 | 0.0086 | -3.55 | 0.9918 | 1.0000 | 1.0000 | 0.0082 | 260 |
| PIK3CA | THREE | unannotated | THREE@chr3@179224187-179224700@179224187-179225962 | below | 0.8444 | 0.8529 | 1.0882 | 0.0085 | -2.38 | 0.9412 | 0.9844 | 1.0000 | 0.0588 | 251 |
| RAF1 | MSE | annotated | MSE@chr3@12604136-12604289;12606201-12606299@12600415-12608766 | below | 0.9920 | 1.0000 | 1.0000 | 0.0080 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| AKT2 | AFE | unannotated | AFE@chr19@40265351-40285181@40269085-40279107;40265351-40267387 | below | 0.9724 | 0.9802 | 1.0119 | 0.0077 | -3.48 | 0.9921 | 1.0000 | 1.0000 | 0.0079 | 259 |
| STAT2 | FIVE | unannotated | FIVE@chr12@56286645-56300160@56286645-56309966 | below | 0.9870 | 0.9946 | 1.0032 | 0.0076 | -6.02 | 0.9978 | 1.0000 | 1.0000 | 0.0022 | 259 |
| AKT2 | AFE | annotated | AFE@chr19@40265351-40285181@40265351-40279738 | below | 0.9930 | 1.0000 | 1.0000 | 0.0070 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| MAP2K1 | SE | annotated | SE@chr15@66436746-66436892@66435237-66443280 | below | 0.9934 | 1.0000 | 1.0000 | 0.0066 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 258 |
| RAF1 | THREE | annotated | THREE@chr3@12591792-12599691@12591789-12599691 | below | 0.9935 | 1.0000 | 1.0000 | 0.0065 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326483-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40269085-40279107;40265351-40267387 | below | 0.8728 | 0.8790 | 1.0726 | 0.0062 | -2.63 | 0.9516 | 1.0000 | 1.0000 | 0.0484 | 219 |
| CCND3 | MSE | unannotated | MSE@chr6@41917514-41917916;41933182-41936107@41916939-41937235 | below | 0.9700 | 0.9755 | 1.0147 | 0.0055 | -3.07 | 0.9902 | 1.0000 | 1.0000 | 0.0098 | 250 |
| TSC1 | FIVE | annotated | FIVE@chr9@132897345-132897423@132897345-132897428 | below | 0.9615 | 0.9663 | 1.0202 | 0.0048 | -2.85 | 0.9865 | 1.0000 | 1.0000 | 0.0135 | 242 |
| MDM2 | AFE | unannotated | AFE@chr12@68611052-68648699;68648781-68650400;68650468-68651995;68652051-68654112;68654252-68656306;68656449-68657101;68657217-68659280;68671774-68688962@68687591-68688962 | below | 0.9965 | 1.0000 | 1.0000 | 0.0035 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| BCL2 | AFE | annotated | AFE@chr18@63318952-63319174;63128759-63318082@63128759-63317530 | below | 0.9649 | 0.9683 | 1.0190 | 0.0034 | -2.77 | 0.9873 | 1.0000 | 1.0000 | 0.0127 | 247 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341786;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40269085-40279107;40265351-40267387 | below | 0.8850 | 0.8877 | 1.0674 | 0.0027 | -2.56 | 0.9551 | 1.0000 | 1.0000 | 0.0449 | 223 |
| CCND3 | SE | unannotated | SE@chr6@41921005-41936107@41916939-41937235 | below | 0.9804 | 0.9830 | 1.0102 | 0.0026 | -2.88 | 0.9932 | 1.0000 | 1.0000 | 0.0068 | 259 |
| CCND3 | SE | unannotated | SE@chr6@41933182-41936107@41916939-41937235 | below | 0.9798 | 0.9822 | 1.0107 | 0.0024 | -2.84 | 0.9929 | 1.0000 | 1.0000 | 0.0071 | 258 |
| PIK3C3 | ALE | unannotated | ALE@chr18@42077806-42081123;42067513-42077638;42064830-42067388;42058051-42064740;42049605-42057883;42043817-42049531;42040741-42043733;42038850-42040677;42037820-42038781;42033957-42037692;42029441-42033826;42027548-42029325;42020705-42027443;42015566-42020638;42013596-42015476;42004541-42013442;41996730-42004356;41995994-41996638;41993341-41995890;41990554-41993270;41987898-41990459;41970456-41987812;41962632-41970327@41962632-41967069 | below | 0.9245 | 0.9262 | 1.0443 | 0.0017 | -2.56 | 0.9705 | 1.0000 | 1.0000 | 0.0295 | 245 |
| CCND3 | THREE | unannotated | THREE@chr6@41936107-41937235@41916939-41937235 | below | 0.9898 | 0.9912 | 1.0053 | 0.0014 | -2.90 | 0.9965 | 1.0000 | 1.0000 | 0.0035 | 259 |
| CCND3 | SE | annotated | SE@chr6@41940370-41940585@41937394-42030009 | below | 0.9968 | 0.9978 | 1.0013 | 0.0010 | -3.60 | 0.9991 | 1.0000 | 1.0000 | 0.0009 | 260 |
| CCND3 | MSE | unannotated | MSE@chr6@41940370-41940585;41941452-42028769@41937394-42030009 | below | 0.9970 | 0.9978 | 1.0013 | 0.0009 | -3.48 | 0.9991 | 1.0000 | 1.0000 | 0.0009 | 260 |
| CCND3 | MSE | unannotated | MSE@chr6@41921005-41936107;41936559-41936695@41916939-41937235 | below | 0.9959 | 0.9967 | 1.0020 | 0.0007 | -3.06 | 0.9987 | 1.0000 | 1.0000 | 0.0013 | 260 |
| CCND3 | MSE | unannotated | MSE@chr6@41933182-41936107;41936559-41936695@41916939-41937235 | below | 0.9959 | 0.9967 | 1.0020 | 0.0007 | -3.05 | 0.9987 | 1.0000 | 1.0000 | 0.0013 | 260 |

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
| RPTOR | 136 | 33 | 1 | 32 | 0.0882 | MSE@chr17@80917653-80919608;80922724-80922827@80908929-80923490 |
| AKT2 | 248 | 15 | 2 | 13 | 0.0769 | AFE@chr19@40284808-40294207;40265351-40279107@40265351-40279738 |
| PIK3CD | 318 | 14 | 2 | 12 | 0.0714 | FIVE@chr1@9556257-9573346@9553805-9573346 |
| JAK2 | 105 | 13 | 5 | 8 | 0.1071 | AFE@chr9@4984765-4985940@4985630-4985940 |
| JAK1 | 107 | 10 | 10 | 0 | 0.0237 | AFE@chr1@64991414-65044480;64989494-64991298;64886341-64989435@64886341-64966333 |
| TSC1 | 90 | 9 | 0 | 9 | 0.0769 | MSE@chr9@132910571-132910689;132911002-132911113@132907370-132911453 |
| CCND3 | 76 | 9 | 1 | 8 | 0.0125 | FIVE@chr6@41937394-42030009@41937394-42048501 |
| PIK3R1 | 182 | 8 | 8 | 0 | 0.0741 | SE@chr5@68240804-68240854@68227009-68273390 |
| PIK3C3 | 81 | 8 | 5 | 3 | 0.0652 | MSE@chr18@42033826-42033957;42035977-42036090@42029441-42037692 |
| STAT2 | 50 | 8 | 2 | 6 | 0.0283 | MSE@chr12@56300160-56308446;56309966-56310029@56286645-56310498 |
| RAF1 | 111 | 7 | 2 | 5 | 0.0909 | THREE@chr3@12591851-12599691@12591789-12599691 |
| CCNE1 | 15 | 6 | 0 | 6 | 0.1212 | SE@chr19@29820838-29820848@29817541-29821722 |
| PIK3CG | 43 | 6 | 4 | 2 | 0.0361 | THREE@chr7@106905012-106905087@106905012-106905109 |
| STAT1 | 90 | 6 | 2 | 4 | 0.0132 | SE@chr2@190989615-190989674@190987068-190991228 |
| NTRK1 | 41 | 5 | 5 | 0 | 0.0769 | THREE@chr1@156787174-156787531@156787174-156791067 |
| BCL6 | 18 | 5 | 0 | 5 | 0.0431 | MSE@chr3@187731709-187731868;187733533-187733703@187730021-187734869 |
| MAP2K1 | 31 | 4 | 0 | 4 | 0.0142 | THREE@chr15@66487292-66489215@66487292-66489718 |
| FGFR1 | 108 | 3 | 1 | 2 | 0.1257 | THREE@chr8@38268461-38268882@38268404-38268882 |
| MDM2 | 211 | 3 | 2 | 1 | 0.1176 | THREE@chr12@68808491-68808985@68808491-68809016 |
| PIK3CB | 12 | 3 | 0 | 3 | 0.0559 | ALE@chr3@138679458-138681967;138684803-138688875;138688974-138691000;138691143-138694786;138698049-138698907;138699095-138704443;138704493-138707159;138707289-138712208;138712304-138714468;138714719-138733361@138732692-138733361 |
| HDAC7 | 57 | 3 | 3 | 0 | 0.0070 | FIVE@chr12@47784217-47784695@47784217-47785387 |
| KRAS | 77 | 2 | 2 | 0 | 0.0715 | THREE@chr12@25240639-25245274@25227412-25245274 |
| STAT5A | 48 | 2 | 2 | 0 | 0.0158 | SE@chr17@42288930-42289034@42288598-42289402 |
| STAT5B | 25 | 2 | 0 | 2 | 0.0118 | THREE@chr17@42212190-42216014@42212185-42216014 |
| PIK3CA | 78 | 2 | 0 | 2 | 0.0110 | MSE@chr3@179378341-179378443;179378585-179378814@179377448-179385569 |
| ERBB3 | 44 | 1 | 1 | 0 | 0.1489 | SE@chr12@56162563-56162639@56162331-56162855 |
| PIK3R6 | 2 | 1 | 0 | 1 | 0.0871 | FIVE@chr17@8836923-8837803@8836923-8837819 |
| BRAF | 103 | 1 | 1 | 0 | 0.0400 | FIVE@chr7@140808062-140808883@140808062-140808892 |
| IL6R | 42 | 1 | 1 | 0 | 0.0333 | THREE@chr1@154449980-154454073@154449980-154454488 |
| PIK3R5 | 56 | 1 | 1 | 0 | 0.0330 | SE@chr17@8912744-8916847@8911507-8965596 |
| IGF1R | 7 | 1 | 1 | 0 | 0.0286 | SE@chr15@98900692-98900763@98899621-98908685 |
| AURKB | 6 | 1 | 1 | 0 | 0.0270 | SE@chr17@8209954-8210055@8207840-8210177 |
| CCND2 | 16 | 1 | 0 | 1 | 0.0268 | SE@chr12@4349819-4349896@4337160-4351267 |
| SMO | 2 | 1 | 0 | 1 | 0.0250 | SE@chr7@129209289-129209397@129208851-129210363 |
| TSC2 | 64 | 1 | 1 | 0 | 0.0102 | FIVE@chr16@2077726-2079032@2076585-2079032 |
| PARP2 | 7 | 1 | 0 | 1 | 0.0091 | MSE@chr14@20350526-20350622;20351047-20351122@20346913-20352245 |
| STAT3 | 70 | 1 | 1 | 0 | 0.0054 | THREE@chr17@42329791-42331472@42329776-42331472 |
| BCL2 | 3 | 1 | 0 | 1 | 0.0034 | AFE@chr18@63318952-63319174;63128759-63318082@63128759-63317530 |
| PARP1 | 61 | 1 | 1 | 0 | 0.0017 | FIVE@chr1@226385680-226386219@226385680-226386326 |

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
src="single_sample_outlier_files/figure-commonmark/fig-overview-1.png"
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
src="single_sample_outlier_files/figure-commonmark/fig-top-events-1.png"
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
| results/outlier_SRR1790984_outlier_events.tsv | events outside the Tukey fences, with fences and distances |
| results/outlier_SRR1790984_gene_summary.tsv | one row per gene, counting outlier events |
| results/outlier_SRR1790984_all_events.tsv | every tested event with its background statistics and sample PSI |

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
