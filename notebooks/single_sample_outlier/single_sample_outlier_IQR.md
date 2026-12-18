# Single-sample splicing outlier analysis

2026-12-17

``` r
library(tidyverse)

knitr::opts_chunk$set(echo = TRUE)
theme_set(theme_bw(base_size = 11))

psi_file <- "~/splicing-compendium/v1_splice_compendium_zenodo/BALL_LCL_gene_panel_psi.tsv"                   # PSI matrix from extract_psi_columns.sh
sample_id <- "SRR1790984"                                   # the single sample to test
cohort_file <- "~/splicing-compendium/v1_splice_compendium_zenodo/B-ALL_CD22_concordance_runs.txt"            # background cohort: one SRR Run ID per line
tukey_k <- 1.5                                              # Tukey multiplier (1.5 = standard, 3 = far out)
min_cohort_n <- 20                                          # min background samples with a PSI value per event
min_iqr <- 0.01                                                # drop events whose background IQR is below this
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
| events                             | 4330 |
| events tested (n \>= min_cohort_n) | 4330 |
| zero IQR                           | 2141 |
| high fence \>= 1                   | 3377 |
| low fence \<= 0                    | 1025 |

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
| and background IQR \>= min_iqr |   1973 |
| and sample has a PSI value     |   1588 |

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
| above             |     16 |     1.0 |
| below             |     14 |     0.9 |
| within            |   1558 |    98.1 |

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
| PIK3R1 | SE | unannotated | SE@chr5@68240804-68240854@68227009-68273390 | above | 0.1234 | -0.0296 | 0.0493 | 0.0741 | 5.93 | 0.0000 | 0.0065 | 0.0197 | 0.0197 | 259 |
| KRAS | THREE | unannotated | THREE@chr12@25240639-25245274@25227412-25245274 | above | 0.1059 | -0.0206 | 0.0344 | 0.0715 | 7.70 | 0.0000 | 0.0000 | 0.0137 | 0.0137 | 244 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9556257-9573346@9553805-9573346 | above | 0.2500 | -0.1071 | 0.1786 | 0.0714 | 3.50 | 0.0000 | 0.0000 | 0.0714 | 0.0714 | 37 |
| PIK3R1 | THREE | unannotated | THREE@chr5@68227009-68243572@68227009-68254319 | above | 0.1220 | -0.0363 | 0.0605 | 0.0614 | 5.04 | 0.0000 | 0.0000 | 0.0242 | 0.0242 | 58 |
| PIK3C3 | SE | unannotated | SE@chr18@42047588-42048544@42043817-42049531 | above | 0.2542 | -0.1005 | 0.2087 | 0.0455 | 2.65 | 0.0154 | 0.0492 | 0.0927 | 0.0773 | 246 |
| PIK3R1 | MSE | unannotated | MSE@chr5@68240804-68240854;68242956-68243145@68227009-68273390 | above | 0.2821 | -0.1183 | 0.2394 | 0.0427 | 2.70 | 0.0158 | 0.0409 | 0.1053 | 0.0894 | 259 |
| PIK3R5 | SE | unannotated | SE@chr17@8912744-8916847@8911507-8965596 | above | 0.2414 | -0.1250 | 0.2083 | 0.0330 | 2.59 | 0.0000 | 0.0256 | 0.0833 | 0.0833 | 205 |
| AURKB | SE | annotated | SE@chr17@8209954-8210055@8207840-8210177 | above | 0.2143 | -0.0467 | 0.1873 | 0.0270 | 2.44 | 0.0410 | 0.0714 | 0.0995 | 0.0585 | 191 |
| PIK3C3 | SE | unannotated | SE@chr18@42045374-42048544@42043817-42049531 | above | 0.3125 | -0.1273 | 0.2895 | 0.0230 | 2.31 | 0.0290 | 0.0714 | 0.1332 | 0.1042 | 246 |
| JAK1 | THREE | annotated | THREE@chr1@64876473-64879025@64873523-64879025 | above | 0.0882 | -0.0202 | 0.0661 | 0.0221 | 3.16 | 0.0122 | 0.0200 | 0.0337 | 0.0216 | 259 |
| PIK3R1 | MSE | unannotated | MSE@chr5@68240809-68240854;68242956-68243145@68227009-68273390 | above | 0.2425 | -0.1129 | 0.2246 | 0.0178 | 2.44 | 0.0137 | 0.0363 | 0.0981 | 0.0844 | 259 |
| PIK3R1 | MSE | unannotated | MSE@chr5@68237092-68239937;68240804-68240854;68242956-68243145@68227009-68273390 | above | 0.2201 | -0.1024 | 0.2029 | 0.0173 | 2.46 | 0.0120 | 0.0326 | 0.0884 | 0.0763 | 259 |
| PIK3CG | THREE | unannotated | THREE@chr7@106886292-106904890@106886292-106905109 | above | 0.0784 | -0.0395 | 0.0658 | 0.0126 | 2.73 | 0.0000 | 0.0065 | 0.0263 | 0.0263 | 254 |
| JAK2 | SE | unannotated | SE@chr9@5125083-5125165@5123121-5126333 | above | 0.0375 | -0.0156 | 0.0260 | 0.0115 | 3.60 | 0.0000 | 0.0000 | 0.0104 | 0.0104 | 214 |
| RPTOR | SE | unannotated | SE@chr17@80933963-80937799@80925480-80940496 | above | 0.0698 | -0.0366 | 0.0610 | 0.0088 | 2.86 | 0.0000 | 0.0000 | 0.0244 | 0.0244 | 201 |
| PIK3R1 | SE | unannotated | SE@chr5@68243572-68254491@68227009-68273390 | above | 0.1259 | -0.0560 | 0.1184 | 0.0076 | 2.23 | 0.0094 | 0.0288 | 0.0530 | 0.0436 | 259 |
| FGFR1 | THREE | unannotated | THREE@chr8@38268461-38268882@38268404-38268882 | below | 0.6471 | 0.7727 | 1.1364 | 0.1257 | -3.59 | 0.9091 | 0.9737 | 1.0000 | 0.0909 | 137 |
| PIK3R6 | FIVE | annotated | FIVE@chr17@8836923-8837803@8836923-8837819 | below | 0.8750 | 0.9621 | 1.0227 | 0.0871 | -8.25 | 0.9848 | 1.0000 | 1.0000 | 0.0152 | 113 |
| TSC1 | SE | annotated | SE@chr9@132927201-132927304@132923492-132928767 | below | 0.7000 | 0.7500 | 1.1500 | 0.0500 | -2.76 | 0.9000 | 0.9762 | 1.0000 | 0.1000 | 229 |
| TSC1 | SE | annotated | SE@chr9@132925587-132927304@132923492-132928767 | below | 0.7857 | 0.8209 | 1.1075 | 0.0352 | -2.80 | 0.9284 | 0.9866 | 1.0000 | 0.0716 | 250 |
| SMO | SE | annotated | SE@chr7@129209289-129209397@129208851-129210363 | below | 0.6000 | 0.6250 | 1.2250 | 0.0250 | -2.15 | 0.8500 | 0.9231 | 1.0000 | 0.1500 | 105 |
| PIK3CG | THREE | unannotated | THREE@chr7@106886292-106889422@106886292-106904761 | below | 0.9365 | 0.9554 | 1.0268 | 0.0188 | -3.56 | 0.9821 | 1.0000 | 1.0000 | 0.0179 | 169 |
| TSC1 | MSE | annotated | MSE@chr9@132925587-132925739;132927201-132927304@132923492-132928767 | below | 0.7831 | 0.8003 | 1.1198 | 0.0172 | -2.53 | 0.9201 | 0.9850 | 1.0000 | 0.0799 | 248 |
| STAT2 | AFE | unannotated | AFE@chr12@56312714-56314216;56311054-56311211;56310595-56310958;56286645-56300160@56286645-56299828 | below | 0.9529 | 0.9651 | 1.0210 | 0.0121 | -3.37 | 0.9860 | 1.0000 | 1.0000 | 0.0140 | 259 |
| PIK3CA | THREE | unannotated | THREE@chr3@179224187-179224700@179224187-179225962 | below | 0.8444 | 0.8529 | 1.0882 | 0.0085 | -2.38 | 0.9412 | 0.9844 | 1.0000 | 0.0588 | 251 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326483-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40269085-40279107;40265351-40267387 | below | 0.8728 | 0.8790 | 1.0726 | 0.0062 | -2.63 | 0.9516 | 1.0000 | 1.0000 | 0.0484 | 219 |
| TSC1 | FIVE | annotated | FIVE@chr9@132897345-132897423@132897345-132897428 | below | 0.9615 | 0.9663 | 1.0202 | 0.0048 | -2.85 | 0.9865 | 1.0000 | 1.0000 | 0.0135 | 242 |
| BCL2 | AFE | annotated | AFE@chr18@63318952-63319174;63128759-63318082@63128759-63317530 | below | 0.9649 | 0.9683 | 1.0190 | 0.0034 | -2.77 | 0.9873 | 1.0000 | 1.0000 | 0.0127 | 247 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341786;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40269085-40279107;40265351-40267387 | below | 0.8850 | 0.8877 | 1.0674 | 0.0027 | -2.56 | 0.9551 | 1.0000 | 1.0000 | 0.0449 | 223 |
| PIK3C3 | ALE | unannotated | ALE@chr18@42077806-42081123;42067513-42077638;42064830-42067388;42058051-42064740;42049605-42057883;42043817-42049531;42040741-42043733;42038850-42040677;42037820-42038781;42033957-42037692;42029441-42033826;42027548-42029325;42020705-42027443;42015566-42020638;42013596-42015476;42004541-42013442;41996730-42004356;41995994-41996638;41993341-41995890;41990554-41993270;41987898-41990459;41970456-41987812;41962632-41970327@41962632-41967069 | below | 0.9245 | 0.9262 | 1.0443 | 0.0017 | -2.56 | 0.9705 | 1.0000 | 1.0000 | 0.0295 | 245 |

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
| PIK3R1 | 55 | 6 | 6 | 0 | 0.0741 | SE@chr5@68240804-68240854@68227009-68273390 |
| TSC1 | 37 | 4 | 0 | 4 | 0.0500 | SE@chr9@132927201-132927304@132923492-132928767 |
| PIK3C3 | 49 | 3 | 2 | 1 | 0.0455 | SE@chr18@42047588-42048544@42043817-42049531 |
| PIK3CG | 37 | 2 | 1 | 1 | 0.0188 | THREE@chr7@106886292-106889422@106886292-106904761 |
| AKT2 | 132 | 2 | 0 | 2 | 0.0062 | AFE@chr19@40341890-40348324;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326483-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40269085-40279107;40265351-40267387 |
| FGFR1 | 62 | 1 | 0 | 1 | 0.1257 | THREE@chr8@38268461-38268882@38268404-38268882 |
| PIK3R6 | 1 | 1 | 0 | 1 | 0.0871 | FIVE@chr17@8836923-8837803@8836923-8837819 |
| KRAS | 41 | 1 | 1 | 0 | 0.0715 | THREE@chr12@25240639-25245274@25227412-25245274 |
| PIK3CD | 130 | 1 | 1 | 0 | 0.0714 | FIVE@chr1@9556257-9573346@9553805-9573346 |
| PIK3R5 | 25 | 1 | 1 | 0 | 0.0330 | SE@chr17@8912744-8916847@8911507-8965596 |
| AURKB | 6 | 1 | 1 | 0 | 0.0270 | SE@chr17@8209954-8210055@8207840-8210177 |
| SMO | 1 | 1 | 0 | 1 | 0.0250 | SE@chr7@129209289-129209397@129208851-129210363 |
| JAK1 | 19 | 1 | 1 | 0 | 0.0221 | THREE@chr1@64876473-64879025@64873523-64879025 |
| STAT2 | 28 | 1 | 0 | 1 | 0.0121 | AFE@chr12@56312714-56314216;56311054-56311211;56310595-56310958;56286645-56300160@56286645-56299828 |
| JAK2 | 40 | 1 | 1 | 0 | 0.0115 | SE@chr9@5125083-5125165@5123121-5126333 |
| RPTOR | 45 | 1 | 1 | 0 | 0.0088 | SE@chr17@80933963-80937799@80925480-80940496 |
| PIK3CA | 40 | 1 | 0 | 1 | 0.0085 | THREE@chr3@179224187-179224700@179224187-179225962 |
| BCL2 | 1 | 1 | 0 | 1 | 0.0034 | AFE@chr18@63318952-63319174;63128759-63318082@63128759-63317530 |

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
src="single_sample_outlier_IQR_files/figure-commonmark/fig-overview-1.png"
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
src="single_sample_outlier_IQR_files/figure-commonmark/fig-top-events-1.png"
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
| outlier_SRR1790984_outlier_events.tsv | events outside the Tukey fences, with fences and distances |
| outlier_SRR1790984_gene_summary.tsv | one row per gene, counting outlier events |
| outlier_SRR1790984_all_events.tsv | every tested event with its background statistics and sample PSI |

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
