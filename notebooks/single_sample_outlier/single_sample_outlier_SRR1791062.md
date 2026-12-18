# Single-sample splicing outlier analysis

2026-12-18

``` r
library(tidyverse)

knitr::opts_chunk$set(echo = TRUE)
theme_set(theme_bw(base_size = 11))

psi_file <- "~/splicing-compendium/v1_splice_compendium_zenodo/BALL_LCL_gene_panel_psi.tsv"                   # PSI matrix from extract_psi_columns.sh
sample_id <- "SRR1791062"                                   # the single sample to test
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
| Sample of interest | SRR1791062 |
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
| tested: below only (high fence \>= 1) | 3270 | 1859 | 45.8 |
| tested: no call possible (both fences outside 0-1) | 107 | 0 | 1.5 |
| not tested: background n \< 20 | 1309 | 806 | 18.4 |
| not tested: no background data | 1494 | 0 | 20.9 |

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
| background n \>= min_cohort_n  |   4330 |
| and background IQR \>= min_iqr |   4330 |
| and sample has a PSI value     |   3585 |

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
| above             |     28 |     0.8 |
| below             |    150 |     4.2 |
| within            |   3407 |    95.0 |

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
| VEGFA | AFE | unannotated | AFE@chr6@43770625-43774341@43771312-43774341 | above | 0.0714 | 0.0000 | 0.0000 | 0.0714 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 123 |
| IL6R | SE | unannotated | SE@chr1@154445950-154446042@154436110-154448125 | above | 0.0476 | 0.0000 | 0.0000 | 0.0476 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 110 |
| TSC1 | THREE | annotated | THREE@chr9@132906989-132907301@132906835-132907301 | above | 0.0455 | 0.0000 | 0.0000 | 0.0455 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 225 |
| FGFR1 | FIVE | annotated | FIVE@chr8@38348215-38381590@38348215-38381799 | above | 0.0429 | 0.0000 | 0.0000 | 0.0429 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 259 |
| IL6R | SE | unannotated | SE@chr1@154445047-154445094@154435156-154448125 | above | 0.2308 | -0.1154 | 0.1923 | 0.0385 | 2.53 | 0.0000 | 0.0361 | 0.0769 | 0.0769 | 42 |
| HDAC7 | AFE | annotated | AFE@chr12@47798972-47812930@47802274-47802436;47798972-47802224 | above | 0.0351 | 0.0000 | 0.0000 | 0.0351 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 245 |
| IGF1R | FIVE | unannotated | FIVE@chr15@98926105-98929558@98924684-98929558 | above | 0.0345 | 0.0000 | 0.0000 | 0.0345 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 117 |
| BRAF | THREE | annotated | THREE@chr7@140460243-140471883@140459936-140471883 | above | 0.0254 | 0.0000 | 0.0000 | 0.0254 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 259 |
| JAK3 | THREE | unannotated | THREE@chr19@17833158-17834571@17832929-17834571 | above | 0.0608 | -0.0234 | 0.0391 | 0.0217 | 3.89 | 0.0000 | 0.0000 | 0.0156 | 0.0156 | 256 |
| JAK1 | AFE | annotated | AFE@chr1@65066802-65067604;65066176-65066628;64886341-65066121@64886341-64966333 | above | 0.0207 | 0.0000 | 0.0000 | 0.0207 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 260 |
| FGFR1 | THREE | annotated | THREE@chr8@38429390-38457356@38428435-38457356 | above | 0.0175 | 0.0000 | 0.0000 | 0.0175 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 185 |
| MS4A1 | SE | annotated | SE@chr11@60458049-60458208@60455945-60461072 | above | 0.0370 | -0.0130 | 0.0217 | 0.0153 | 4.26 | 0.0000 | 0.0000 | 0.0087 | 0.0087 | 165 |
| STAT2 | FIVE | unannotated | FIVE@chr12@56257361-56257665@56257361-56257828 | above | 0.0833 | -0.0415 | 0.0692 | 0.0141 | 3.01 | 0.0000 | 0.0000 | 0.0277 | 0.0277 | 240 |
| IL6R | THREE | unannotated | THREE@chr1@154449980-154454073@154449980-154454488 | above | 0.0128 | 0.0000 | 0.0000 | 0.0128 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 121 |
| RPTOR | THREE | unannotated | THREE@chr17@80949547-80955015@80949547-80957624 | above | 0.0123 | 0.0000 | 0.0000 | 0.0123 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 227 |
| ROS1 | FIVE | unannotated | FIVE@chr6@117569736-117570853@117569736-117570860 | above | 0.0114 | 0.0000 | 0.0000 | 0.0114 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 211 |
| PIK3C3 | THREE | annotated | THREE@chr18@42058051-42059795@42058051-42064740 | above | 0.0079 | 0.0000 | 0.0000 | 0.0079 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 239 |
| RAF1 | SE | annotated | SE@chr3@12662725-12663060@12618747-12663813 | above | 0.0066 | 0.0000 | 0.0000 | 0.0066 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 259 |
| TSC1 | SE | annotated | SE@chr9@132914599-132914687@132912457-132921363 | above | 0.0149 | -0.0059 | 0.0098 | 0.0051 | 3.79 | 0.0000 | 0.0000 | 0.0039 | 0.0039 | 252 |
| PIK3C3 | SE | unannotated | SE@chr18@41993621-41993830@41993341-41995890 | above | 0.0050 | 0.0000 | 0.0000 | 0.0050 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 248 |
| FGFR1 | SE | annotated | SE@chr8@38440306-38440373@38429948-38457356 | above | 0.0435 | -0.0239 | 0.0398 | 0.0036 | 2.73 | 0.0000 | 0.0000 | 0.0159 | 0.0159 | 139 |
| FGFR1 | THREE | annotated | THREE@chr8@38414034-38414152@38414023-38414152 | above | 0.0174 | -0.0085 | 0.0141 | 0.0034 | 3.10 | 0.0000 | 0.0000 | 0.0056 | 0.0056 | 205 |
| PIK3CA | THREE | annotated | THREE@chr3@179323291-179324950@179323291-179325042 | above | 0.0303 | -0.0169 | 0.0282 | 0.0021 | 2.68 | 0.0000 | 0.0000 | 0.0113 | 0.0113 | 255 |
| JAK1 | AFE | unannotated | AFE@chr1@65058667-65066628;64992243-64994132;64989494-64991298;64979868-64989435;64886341-64974518@64886341-64966333 | above | 0.0032 | -0.0010 | 0.0016 | 0.0016 | 4.98 | 0.0000 | 0.0000 | 0.0006 | 0.0006 | 260 |
| BTK | SE | annotated | SE@chrX@101377859-101378023@101375314-101386062 | above | 0.0015 | 0.0000 | 0.0000 | 0.0015 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 253 |
| PIK3CD | SE | unannotated | SE@chr1@9550187-9550246@9539747-9553626 | above | 0.0055 | -0.0029 | 0.0048 | 0.0007 | 2.88 | 0.0000 | 0.0000 | 0.0019 | 0.0019 | 257 |
| HDAC7 | SE | annotated | SE@chr12@47788835-47788951@47788164-47789261 | above | 0.0019 | -0.0009 | 0.0014 | 0.0005 | 3.31 | 0.0000 | 0.0000 | 0.0006 | 0.0006 | 259 |
| HSP90AB1 | AFE | annotated | AFE@chr6@44246344-44248630@44247195-44248630 | above | 0.0004 | 0.0000 | 0.0000 | 0.0004 | NA | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 259 |
| AKT3 | ALE | annotated | ALE@chr1@243488450-243499737;243499786-243512324;243512426-243545510;243545597-243552729;243552943-243563720;243563848-243572926;243573048-243613671@243613034-243613671 | below | 0.6500 | 0.8232 | 1.1061 | 0.1732 | -4.95 | 0.9293 | 1.0000 | 1.0000 | 0.0707 | 49 |
| AKT3 | ALE | annotated | ALE@chr1@243488450-243499737;243505334-243512324;243512426-243545510;243545597-243552729;243552943-243563720;243563848-243572926;243573048-243613671@243613034-243613671 | below | 0.6850 | 0.8284 | 1.1030 | 0.1434 | -4.59 | 0.9314 | 1.0000 | 1.0000 | 0.0686 | 55 |
| AKT3 | ALE | annotated | ALE@chr1@243499786-243504388;243505334-243512324;243512426-243545510;243545597-243552729;243552943-243563720;243563848-243572926;243573048-243613671@243613034-243613671 | below | 0.6850 | 0.8267 | 1.1040 | 0.1417 | -4.54 | 0.9307 | 1.0000 | 1.0000 | 0.0693 | 55 |
| AKT3 | ALE | unannotated | ALE@chr1@243497495-243499737;243505334-243512324;243512426-243545510;243545597-243552729;243552943-243563720;243563848-243572926;243573048-243613671@243613034-243613671 | below | 0.6850 | 0.8267 | 1.1040 | 0.1417 | -4.54 | 0.9307 | 1.0000 | 1.0000 | 0.0693 | 55 |
| AKT3 | ALE | annotated | ALE@chr1@243499786-243504348;243505334-243512324;243512426-243545510;243545597-243552729;243552943-243563720;243563848-243572926;243573048-243613671@243613034-243613671 | below | 0.6881 | 0.8267 | 1.1040 | 0.1385 | -4.50 | 0.9307 | 1.0000 | 1.0000 | 0.0693 | 55 |
| PIK3CD | SE | unannotated | SE@chr1@9567284-9567361@9556257-9573346 | below | 0.8636 | 1.0000 | 1.0000 | 0.1364 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 200 |
| HDAC7 | AFE | annotated | AFE@chr12@47798972-47819767@47798972-47812930 | below | 0.8667 | 1.0000 | 1.0000 | 0.1333 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 207 |
| AKT3 | ALE | unannotated | ALE@chr1@243497560-243499737;243512426-243545510;243545597-243552729;243552943-243563720;243563848-243572926;243573048-243613671@243613034-243613671 | below | 0.6842 | 0.7909 | 1.1255 | 0.1067 | -3.78 | 0.9164 | 1.0000 | 1.0000 | 0.0836 | 58 |
| AKT2 | AFE | unannotated | AFE@chr19@40347365-40348324;40341890-40343475;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40295341-40322028;40284808-40292593;40265351-40279107@40265351-40266206 | below | 0.8947 | 1.0000 | 1.0000 | 0.1053 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 197 |
| AKT2 | AFE | unannotated | AFE@chr19@40347365-40348324;40341890-40343475;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40295341-40322028;40284808-40292593;40265351-40279107@40265351-40285049 | below | 0.8947 | 1.0000 | 1.0000 | 0.1053 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 197 |
| PIK3CD | SE | unannotated | SE@chr1@9582299-9589043@9573412-9595890 | below | 0.9000 | 1.0000 | 1.0000 | 0.1000 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 201 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326483-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40265351-40266206 | below | 0.9118 | 1.0000 | 1.0000 | 0.0882 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 219 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326483-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40265351-40285049 | below | 0.9118 | 1.0000 | 1.0000 | 0.0882 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 219 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341786;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40265351-40266206 | below | 0.9155 | 1.0000 | 1.0000 | 0.0845 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 223 |
| AKT2 | AFE | unannotated | AFE@chr19@40341890-40348324;40336407-40341786;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40265351-40322028@40265351-40285049 | below | 0.9155 | 1.0000 | 1.0000 | 0.0845 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 223 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9567361-9573346@9556257-9573346 | below | 0.9231 | 1.0000 | 1.0000 | 0.0769 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 235 |
| VEGFA | FIVE | unannotated | FIVE@chr6@43771312-43774341@43770625-43774341 | below | 0.9286 | 1.0000 | 1.0000 | 0.0714 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 123 |
| FGFR1 | AFE | unannotated | AFE@chr8@38457534-38467981;38429948-38457356;38428435-38429682;38428093-38428352;38426245-38427921;38424699-38426122;38421941-38424509;38419735-38421797;38418373-38419533;38417991-38418228;38417416-38417870;38416060-38417306;38414901-38415870;38414629-38414779;38414289-38414559;38414023-38414152;38413804-38413918;38348215-38410894@38348215-38381590 | below | 0.9376 | 1.0000 | 1.0000 | 0.0624 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 193 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9589043-9595890@9573412-9595890 | below | 0.9394 | 1.0000 | 1.0000 | 0.0606 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 226 |
| HDAC7 | AFE | annotated | AFE@chr12@47819142-47819767;47802274-47819120;47798972-47802224@47798972-47812930 | below | 0.9483 | 1.0000 | 1.0000 | 0.0517 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 231 |
| HDAC7 | AFE | unannotated | AFE@chr12@47806521-47819767;47802274-47806391;47798972-47802224@47798972-47812930 | below | 0.9483 | 1.0000 | 1.0000 | 0.0517 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 233 |
| HDAC7 | AFE | unannotated | AFE@chr12@47814794-47819767;47802274-47814635;47798972-47802224@47798972-47812930 | below | 0.9504 | 1.0000 | 1.0000 | 0.0496 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 232 |
| RAF1 | THREE | annotated | THREE@chr3@12585799-12587591@12585781-12587591 | below | 0.9506 | 1.0000 | 1.0000 | 0.0494 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 258 |
| PIK3CD | MSE | unannotated | MSE@chr1@9567284-9567361;9570258-9570358@9556257-9573346 | below | 0.9514 | 1.0000 | 1.0000 | 0.0486 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 252 |
| AKT1 | THREE | unannotated | THREE@chr14@104773379-104773455@104773355-104773455 | below | 0.9533 | 1.0000 | 1.0000 | 0.0467 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 258 |
| MAP2K4 | ALE | unannotated | ALE@chr17@12141247-12141577;12139884-12141147;12129287-12139839;12125371-12129139;12113360-12125294@12113360-12115491 | below | 0.9545 | 1.0000 | 1.0000 | 0.0455 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 205 |
| HDAC7 | AFE | unannotated | AFE@chr12@47819928-47820483;47802274-47819767;47798972-47802224@47798972-47812930 | below | 0.9620 | 1.0000 | 1.0000 | 0.0380 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 244 |
| MAP2K4 | MSE | unannotated | MSE@chr17@12125621-12125730;12129139-12129287@12125371-12139839 | below | 0.9625 | 1.0000 | 1.0000 | 0.0375 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 153 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80887195-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9627 | 1.0000 | 1.0000 | 0.0373 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 254 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80887195-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9628 | 1.0000 | 1.0000 | 0.0372 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 255 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9633 | 1.0000 | 1.0000 | 0.0367 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 255 |
| AKT3 | SE | annotated | SE@chr1@243695591-243695716@243664883-243843125 | below | 0.9636 | 1.0000 | 1.0000 | 0.0364 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 117 |
| AKT3 | SE | annotated | SE@chr1@243843125-243843282@243695716-243850040 | below | 0.9636 | 1.0000 | 1.0000 | 0.0364 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 86 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754524-80768222;80774326-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9638 | 1.0000 | 1.0000 | 0.0362 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 250 |
| MAP2K4 | MSE | unannotated | MSE@chr17@12125621-12125735;12129139-12129287@12125371-12139839 | below | 0.9643 | 1.0000 | 1.0000 | 0.0357 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 157 |
| WEE1 | THREE | unannotated | THREE@chr11@9576659-9577142@9576659-9577146 | below | 0.9643 | 1.0000 | 1.0000 | 0.0357 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 233 |
| PIK3CD | MSE | unannotated | MSE@chr1@9579954-9581318;9588878-9589043@9573412-9595890 | below | 0.9647 | 1.0000 | 1.0000 | 0.0353 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 256 |
| PIK3CD | MSE | unannotated | MSE@chr1@9579954-9581318;9588886-9589043@9573412-9595890 | below | 0.9647 | 1.0000 | 1.0000 | 0.0353 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 256 |
| PIK3CD | MSE | unannotated | MSE@chr1@9579954-9581318;9588894-9589043@9573412-9595890 | below | 0.9647 | 1.0000 | 1.0000 | 0.0353 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 256 |
| HDAC7 | AFE | annotated | AFE@chr12@47802274-47813373;47798972-47802224@47798972-47812930 | below | 0.9649 | 1.0000 | 1.0000 | 0.0351 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 245 |
| HDAC7 | AFE | annotated | AFE@chr12@47802274-47820554;47798972-47802224@47798972-47812930 | below | 0.9649 | 1.0000 | 1.0000 | 0.0351 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 246 |
| HDAC7 | AFE | annotated | AFE@chr12@47802274-47833046;47798972-47802224@47798972-47812930 | below | 0.9649 | 1.0000 | 1.0000 | 0.0351 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 245 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80709114-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80880489-80883419;80883484-80883781;80883972-80885008;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9652 | 1.0000 | 1.0000 | 0.0348 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 254 |
| RPTOR | AFE | unannotated | AFE@chr17@80553530-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9658 | 1.0000 | 1.0000 | 0.0342 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 251 |
| RPTOR | AFE | unannotated | AFE@chr17@80743427-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9659 | 1.0000 | 1.0000 | 0.0341 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 247 |
| RPTOR | AFE | unannotated | AFE@chr17@80790429-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9662 | 1.0000 | 1.0000 | 0.0338 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 247 |
| HDAC7 | AFE | unannotated | AFE@chr12@47802274-47820483;47798972-47802224@47798972-47812930 | below | 0.9667 | 1.0000 | 1.0000 | 0.0333 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 245 |
| PIK3CD | FIVE | unannotated | FIVE@chr1@9570358-9573346@9556257-9573346 | below | 0.9667 | 1.0000 | 1.0000 | 0.0333 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 256 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9670 | 1.0000 | 1.0000 | 0.0330 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 256 |
| RPTOR | AFE | unannotated | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9681 | 1.0000 | 1.0000 | 0.0319 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 256 |
| PIK3CD | SE | unannotated | SE@chr1@9579954-9580234@9573412-9595890 | below | 0.9708 | 1.0000 | 1.0000 | 0.0292 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 253 |
| AKT2 | AFE | annotated | AFE@chr19@40265351-40285181@40265351-40266206 | below | 0.9718 | 1.0000 | 1.0000 | 0.0282 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| AKT2 | AFE | annotated | AFE@chr19@40265351-40285181@40265351-40285049 | below | 0.9718 | 1.0000 | 1.0000 | 0.0282 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| MAP2K4 | SE | unannotated | SE@chr17@12125621-12129287@12125371-12139839 | below | 0.9733 | 1.0000 | 1.0000 | 0.0267 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 188 |
| RPTOR | AFE | unannotated | AFE@chr17@80892365-80892729;80892869-80893707@80893209-80893707 | below | 0.9738 | 1.0000 | 1.0000 | 0.0262 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 238 |
| RPTOR | AFE | unannotated | AFE@chr17@80857654-80857790;80857900-80880415;80880489-80883419;80883484-80883781;80883972-80885008;80885148-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9741 | 1.0000 | 1.0000 | 0.0259 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 248 |
| BRAF | AFE | unannotated | AFE@chr7@140479185-140479289;140472011-140479160@140472011-140478379 | below | 0.9747 | 1.0000 | 1.0000 | 0.0253 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 257 |
| BRAF | AFE | unannotated | AFE@chr7@140479194-140479277;140472011-140479160@140472011-140478379 | below | 0.9747 | 1.0000 | 1.0000 | 0.0253 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 257 |
| RPTOR | AFE | unannotated | AFE@chr17@80879983-80880415;80883484-80883781;80883972-80885008;80892869-80893707@80893209-80893707 | below | 0.9758 | 1.0000 | 1.0000 | 0.0242 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 246 |
| PIK3CD | SE | unannotated | SE@chr1@9579954-9589043@9573412-9595890 | below | 0.9762 | 1.0000 | 1.0000 | 0.0238 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 258 |
| HSP90AA1 | THREE | unannotated | THREE@chr14@102083302-102083546@102083192-102083546 | below | 0.9764 | 1.0000 | 1.0000 | 0.0236 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| MAP2K4 | SE | annotated | SE@chr17@12129139-12129287@12125371-12139839 | below | 0.9767 | 1.0000 | 1.0000 | 0.0233 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 198 |
| IL6R | FIVE | annotated | FIVE@chr1@154430606-154434519@154430595-154434519 | below | 0.9459 | 0.9683 | 1.0190 | 0.0224 | -4.26 | 0.9873 | 1.0000 | 1.0000 | 0.0127 | 118 |
| RPTOR | AFE | unannotated | AFE@chr17@80890133-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9787 | 1.0000 | 1.0000 | 0.0213 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 246 |
| RPTOR | AFE | unannotated | AFE@chr17@80886910-80891720;80891837-80892729;80892869-80893707@80893209-80893707 | below | 0.9789 | 1.0000 | 1.0000 | 0.0211 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 246 |
| TSC1 | THREE | annotated | THREE@chr9@132903817-132904411@132903802-132904411 | below | 0.9231 | 0.9419 | 1.0349 | 0.0188 | -3.31 | 0.9767 | 1.0000 | 1.0000 | 0.0233 | 211 |
| PIK3CD | MSE | unannotated | MSE@chr1@9579954-9580234;9582299-9589043@9573412-9595890 | below | 0.9834 | 1.0000 | 1.0000 | 0.0166 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| RPTOR | ALE | unannotated | ALE@chr17@80928291-80929900;80925480-80928277;80923673-80925370;80922827-80923490;80908929-80922724@80908929-80909554 | below | 0.9836 | 1.0000 | 1.0000 | 0.0164 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 215 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9664596;9664758-9691467;9691571-9710105;9710280-9710424;9710596-9715541@9712098-9715541 | below | 0.9849 | 1.0000 | 1.0000 | 0.0151 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 256 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9688131;9688313-9691467;9691571-9710105;9710280-9710424;9710596-9715541@9712098-9715541 | below | 0.9850 | 1.0000 | 1.0000 | 0.0150 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 255 |
| PIK3CD | THREE | unannotated | THREE@chr1@9573412-9579954@9573412-9595890 | below | 0.9852 | 1.0000 | 1.0000 | 0.0148 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| RPTOR | ALE | unannotated | ALE@chr17@80925480-80925732;80923673-80925370;80922827-80923490;80908929-80922724@80908929-80909554 | below | 0.9868 | 1.0000 | 1.0000 | 0.0132 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 234 |
| RPTOR | ALE | unannotated | ALE@chr17@80925480-80929942;80923673-80925370;80922827-80923490;80908929-80922724@80908929-80909554 | below | 0.9868 | 1.0000 | 1.0000 | 0.0132 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 233 |
| PIK3CA | MSE | annotated | MSE@chr3@179378341-179378443;179378585-179378814@179377448-179385569 | below | 0.9870 | 1.0000 | 1.0000 | 0.0130 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 241 |
| STAT2 | THREE | annotated | THREE@chr12@56349636-56350097@56349509-56350097 | below | 0.9870 | 1.0000 | 1.0000 | 0.0130 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 252 |
| STAT2 | SE | annotated | SE@chr12@56349589-56349636@56349509-56350097 | below | 0.9871 | 1.0000 | 1.0000 | 0.0129 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 252 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9672109;9672722-9687338;9710280-9710424;9710596-9715541@9712098-9715541 | below | 0.9872 | 1.0000 | 1.0000 | 0.0128 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 256 |
| STAT2 | FIVE | annotated | FIVE@chr12@56349509-56349589@56349509-56350097 | below | 0.9873 | 1.0000 | 1.0000 | 0.0127 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 251 |
| FGFR1 | SE | annotated | SE@chr8@38429682-38429948@38429390-38457356 | below | 0.9333 | 0.9459 | 1.0325 | 0.0126 | -3.08 | 0.9784 | 1.0000 | 1.0000 | 0.0216 | 103 |
| BCL6 | THREE | annotated | THREE@chr3@187731930-187733533@187731868-187733533 | below | 0.8947 | 0.9072 | 1.0557 | 0.0124 | -2.39 | 0.9629 | 0.9836 | 1.0000 | 0.0371 | 252 |
| PIK3CD | AFE | unannotated | AFE@chr1@9689721-9691467;9691571-9710105;9710280-9710424;9710596-9715541@9712098-9715541 | below | 0.9878 | 1.0000 | 1.0000 | 0.0122 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| RPTOR | ALE | unannotated | ALE@chr17@80966126-80981661;80963057-80964262;80962577-80962928;80960205-80961394;80957730-80960078;80949547-80957624;80947351-80949443;80945781-80947227;80940601-80945667;80925480-80940496;80923673-80925370;80922827-80923490;80908929-80922724@80908929-80909554 | below | 0.9881 | 1.0000 | 1.0000 | 0.0119 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 240 |
| RPTOR | ALE | unannotated | ALE@chr17@80966126-80981661;80963057-80964262;80962577-80962928;80961480-80962461;80960205-80961394;80957730-80960078;80949547-80957624;80947351-80949443;80945781-80947227;80940601-80945667;80925480-80940496;80923673-80925370;80922827-80923490;80908929-80922724@80908929-80909554 | below | 0.9881 | 1.0000 | 1.0000 | 0.0119 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 241 |
| BCL2 | AFE | annotated | AFE@chr18@63318952-63319174;63128759-63318082@63128759-63158073 | below | 0.9885 | 1.0000 | 1.0000 | 0.0115 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 247 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9664596;9664758-9710424;9710596-9715541@9712098-9715541 | below | 0.9900 | 1.0000 | 1.0000 | 0.0100 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 258 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9663332;9663544-9664596;9664758-9691467;9691571-9710424;9710596-9715541@9712098-9715541 | below | 0.9901 | 1.0000 | 1.0000 | 0.0099 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 258 |
| PIK3CD | AFE | unannotated | AFE@chr1@9689725-9689894;9693571-9710424;9710596-9715541@9712098-9715541 | below | 0.9901 | 1.0000 | 1.0000 | 0.0099 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 258 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9659795;9659893-9664596;9664758-9691467;9691571-9710424;9710596-9715541@9712098-9715541 | below | 0.9902 | 1.0000 | 1.0000 | 0.0098 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 258 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9710105;9710280-9710424;9710596-9715541@9712098-9715541 | below | 0.9904 | 1.0000 | 1.0000 | 0.0096 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 260 |
| MAP2K2 | AFE | unannotated | AFE@chr19@4120249-4123784;4117629-4120130;4110655-4117419@4110655-4114997 | below | 0.9912 | 1.0000 | 1.0000 | 0.0088 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 258 |
| PIK3CD | AFE | unannotated | AFE@chr1@9629915-9630138;9630224-9691467;9691571-9710424;9710596-9715541@9712098-9715541 | below | 0.9921 | 1.0000 | 1.0000 | 0.0079 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9659795;9659893-9691467;9691571-9710424;9710596-9715541@9712098-9715541 | below | 0.9921 | 1.0000 | 1.0000 | 0.0079 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| PIK3CD | AFE | unannotated | AFE@chr1@9687673-9688131;9688313-9691467;9691571-9710424;9710596-9715541@9712098-9715541 | below | 0.9921 | 1.0000 | 1.0000 | 0.0079 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9664596;9664758-9691467;9691571-9710424;9710596-9715541@9712098-9715541 | below | 0.9921 | 1.0000 | 1.0000 | 0.0079 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| PIK3CD | AFE | unannotated | AFE@chr1@9629995-9630138;9630224-9691467;9691571-9710424;9710596-9715541@9712098-9715541 | below | 0.9921 | 1.0000 | 1.0000 | 0.0079 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9688131;9688313-9691467;9691571-9710424;9710596-9715541@9712098-9715541 | below | 0.9921 | 1.0000 | 1.0000 | 0.0079 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| RAF1 | THREE | annotated | THREE@chr3@12599808-12600152@12599806-12600152 | below | 0.9928 | 1.0000 | 1.0000 | 0.0072 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| MDM2 | SE | annotated | SE@chr12@68828771-68828931@68824651-68839274 | below | 0.9931 | 1.0000 | 1.0000 | 0.0069 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 254 |
| MAP2K1 | SE | annotated | SE@chr15@66487228-66487292@66485191-66489215 | below | 0.9917 | 0.9985 | 1.0009 | 0.0068 | -14.10 | 0.9994 | 1.0000 | 1.0000 | 0.0006 | 260 |
| TSC2 | THREE | annotated | THREE@chr16@2054440-2055402@2054440-2055419 | below | 0.9936 | 1.0000 | 1.0000 | 0.0064 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 252 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9710424;9710596-9715541@9712098-9715541 | below | 0.9937 | 1.0000 | 1.0000 | 0.0063 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| PIK3CD | AFE | unannotated | AFE@chr1@9689721-9691467;9691571-9710424;9710596-9715541@9712098-9715541 | below | 0.9940 | 1.0000 | 1.0000 | 0.0060 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| MAP2K2 | AFE | unannotated | AFE@chr19@4117573-4124076;4110655-4117419@4110655-4114997 | below | 0.9941 | 1.0000 | 1.0000 | 0.0059 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| MAP2K2 | AFE | unannotated | AFE@chr19@4117629-4123770;4110655-4117419@4110655-4114997 | below | 0.9941 | 1.0000 | 1.0000 | 0.0059 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| TSC2 | AFE | annotated | AFE@chr16@2048273-2048587;2048753-2050400;2050486-2053342;2053452-2054296;2054440-2055402;2055519-2056196;2056244-2056644;2056769-2057105;2057178-2058747;2058873-2060670;2060813-2061871;2062008-2062497;2062600-2062972;2063053-2064272;2064427-2065519;2065635-2070456;2070578-2071510;2071616-2071784;2071934-2072241;2072363-2072849;2072983-2074200;2074389-2075799;2075892-2076068;2076170-2076491;2076585-2079035;2079196-2079276;2079428-2079557;2079669-2080165;2080377-2081595;2081798-2083695@2082558-2083695 | below | 0.9945 | 1.0000 | 1.0000 | 0.0055 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 257 |
| MAP2K1 | THREE | annotated | THREE@chr15@66485191-66487228@66485191-66489215 | below | 0.9915 | 0.9969 | 1.0019 | 0.0054 | -6.89 | 0.9988 | 1.0000 | 1.0000 | 0.0012 | 259 |
| TSC2 | AFE | annotated | AFE@chr16@2048065-2050400;2050486-2053342;2053452-2054296;2054440-2055402;2055519-2056196;2056244-2056644;2056769-2057105;2057178-2058747;2058873-2060670;2060813-2061871;2062008-2062497;2062600-2062972;2063053-2064272;2064427-2065519;2065635-2070456;2070578-2071510;2071616-2071784;2071934-2072241;2072363-2072849;2072983-2074200;2074389-2075799;2075892-2076068;2076170-2076491;2076585-2079032;2079196-2079276;2079428-2079557;2079669-2080165;2080377-2081595;2081798-2083695@2082558-2083695 | below | 0.9946 | 1.0000 | 1.0000 | 0.0054 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 257 |
| PIK3CD | AFE | unannotated | AFE@chr1@9629667-9630138;9651802-9691467;9691571-9710424;9710596-9715541@9712098-9715541 | below | 0.9947 | 1.0000 | 1.0000 | 0.0053 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| MDM2 | MSE | annotated | MSE@chr12@68835829-68835984;68836672-68836749@68824651-68839274 | below | 0.9949 | 1.0000 | 1.0000 | 0.0051 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 256 |
| TSC2 | AFE | annotated | AFE@chr16@2061437-2061871;2062008-2062497;2062600-2062972;2063053-2064272;2064427-2065519;2065635-2070456;2070578-2071510;2071616-2071784;2071934-2072241;2072363-2072849;2072983-2074200;2074389-2075799;2075892-2076068;2076170-2076491;2076585-2079032;2079196-2079276;2079428-2079557;2079669-2080165;2080377-2081595;2081798-2083695@2082558-2083695 | below | 0.9949 | 1.0000 | 1.0000 | 0.0051 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 257 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9664596;9664758-9691467;9691571-9710105;9710280-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9950 | 1.0000 | 1.0000 | 0.0050 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 260 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9688131;9688313-9691467;9691571-9710105;9710280-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9950 | 1.0000 | 1.0000 | 0.0050 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 260 |
| MAP2K2 | AFE | unannotated | AFE@chr19@4123888-4123983;4117629-4123784;4110655-4117419@4110655-4114997 | below | 0.9950 | 1.0000 | 1.0000 | 0.0050 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| MAP2K2 | AFE | unannotated | AFE@chr19@4123891-4124044;4117629-4123784;4110655-4117419@4110655-4114997 | below | 0.9950 | 1.0000 | 1.0000 | 0.0050 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| MAP2K2 | AFE | unannotated | AFE@chr19@4123982-4124043;4117629-4123784;4110655-4117419@4110655-4114997 | below | 0.9950 | 1.0000 | 1.0000 | 0.0050 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| MAP2K2 | AFE | unannotated | AFE@chr19@4123983-4124042;4117629-4123784;4110655-4117419@4110655-4114997 | below | 0.9950 | 1.0000 | 1.0000 | 0.0050 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| MDM2 | MSE | annotated | MSE@chr12@68828771-68828931;68835829-68835843;68836672-68836749@68824651-68839274 | below | 0.9952 | 1.0000 | 1.0000 | 0.0048 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 257 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9664596;9664758-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9717046;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9952 | 1.0000 | 1.0000 | 0.0048 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 260 |
| PIK3CD | AFE | unannotated | AFE@chr1@9630224-9664596;9664758-9691467;9691571-9710105;9715769-9715849;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9953 | 1.0000 | 1.0000 | 0.0047 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 260 |
| STAT5B | FIVE | annotated | FIVE@chr17@42207728-42210171@42207728-42210345 | below | 0.9954 | 1.0000 | 1.0000 | 0.0046 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 260 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9663332;9663544-9664596;9664758-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9954 | 1.0000 | 1.0000 | 0.0046 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 260 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9659795;9659893-9664596;9664758-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9954 | 1.0000 | 1.0000 | 0.0046 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 260 |
| PIK3CD | AFE | unannotated | AFE@chr1@9689721-9691467;9691571-9710105;9710280-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9955 | 1.0000 | 1.0000 | 0.0045 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 260 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9672109;9672722-9687338;9710280-9710424;9710596-9715541;9715769-9715849;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9955 | 1.0000 | 1.0000 | 0.0045 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 260 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9710105;9710280-9710424;9710596-9715541;9715769-9715849;9716241-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9956 | 1.0000 | 1.0000 | 0.0044 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 260 |
| STAT5B | THREE | annotated | THREE@chr17@42219463-42219712@42219460-42219712 | below | 0.9957 | 1.0000 | 1.0000 | 0.0043 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| PIK3CD | AFE | annotated | AFE@chr1@9629915-9630138;9630224-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9958 | 1.0000 | 1.0000 | 0.0042 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 260 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9659795;9659893-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9958 | 1.0000 | 1.0000 | 0.0042 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 260 |
| PIK3CD | AFE | unannotated | AFE@chr1@9687673-9688131;9688313-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9958 | 1.0000 | 1.0000 | 0.0042 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 260 |
| PIK3CD | AFE | annotated | AFE@chr1@9651802-9664596;9664758-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9958 | 1.0000 | 1.0000 | 0.0042 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 260 |
| PIK3CD | AFE | unannotated | AFE@chr1@9629995-9630138;9630224-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9958 | 1.0000 | 1.0000 | 0.0042 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 260 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9688131;9688313-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9958 | 1.0000 | 1.0000 | 0.0042 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 260 |
| MDM2 | AFE | unannotated | AFE@chr12@68611052-68648699;68648781-68650400;68650468-68651995;68652051-68654112;68654252-68656306;68656449-68657101;68657217-68659280;68671774-68688962@68687591-68688962 | below | 0.9958 | 1.0000 | 1.0000 | 0.0042 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 259 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9717046;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9959 | 1.0000 | 1.0000 | 0.0041 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 260 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9664596;9664758-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9959 | 1.0000 | 1.0000 | 0.0041 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 260 |
| PIK3CD | AFE | annotated | AFE@chr1@9629915-9630138;9630224-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9959 | 1.0000 | 1.0000 | 0.0041 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 260 |
| PIK3CD | AFE | unannotated | AFE@chr1@9651802-9710105;9710280-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9959 | 1.0000 | 1.0000 | 0.0041 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 260 |
| PIK3CD | AFE | annotated | AFE@chr1@9651802-9710424;9710596-9715541;9715769-9715849;9716241-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9961 | 1.0000 | 1.0000 | 0.0039 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 260 |
| PIK3CD | AFE | unannotated | AFE@chr1@9629667-9630138;9651802-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9963 | 1.0000 | 1.0000 | 0.0037 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 260 |
| PIK3CD | AFE | annotated | AFE@chr1@9689721-9691467;9691571-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9963 | 1.0000 | 1.0000 | 0.0037 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 260 |
| MDM2 | MSE | annotated | MSE@chr12@68828771-68828931;68835829-68835984;68836672-68836749@68824651-68839274 | below | 0.9963 | 1.0000 | 1.0000 | 0.0037 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 258 |
| PIK3CD | AFE | unannotated | AFE@chr1@9712098-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9964 | 1.0000 | 1.0000 | 0.0036 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 260 |
| PIK3CD | AFE | annotated | AFE@chr1@9651802-9710424;9710596-9715541;9715769-9715849;9716078-9716440;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9965 | 1.0000 | 1.0000 | 0.0035 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 260 |
| PIK3CD | AFE | annotated | AFE@chr1@9651802-9710424;9710596-9715541;9715769-9715849;9716619-9716959;9717108-9717537;9717626-9718694@9718158-9718694 | below | 0.9966 | 1.0000 | 1.0000 | 0.0034 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 260 |
| STAT2 | FIVE | annotated | FIVE@chr12@56283857-56285916@56283857-56286595 | below | 0.9938 | 0.9969 | 1.0019 | 0.0031 | -5.03 | 0.9988 | 1.0000 | 1.0000 | 0.0012 | 259 |
| AKT2 | MSE | annotated | MSE@chr19@40237969-40238091;40238905-40238973;40240045-40240110@40236385-40241938 | below | 0.9742 | 0.9763 | 1.0142 | 0.0022 | -2.73 | 0.9905 | 1.0000 | 1.0000 | 0.0095 | 260 |
| AKT2 | MSE | annotated | MSE@chr19@40237969-40238091;40238905-40238973;40240045-40240121@40236385-40241938 | below | 0.9647 | 0.9667 | 1.0200 | 0.0020 | -2.65 | 0.9867 | 1.0000 | 1.0000 | 0.0133 | 259 |
| AKT2 | MSE | annotated | MSE@chr19@40237061-40238091;40238905-40238973;40240045-40240110@40236385-40241938 | below | 0.9674 | 0.9690 | 1.0186 | 0.0016 | -2.63 | 0.9876 | 1.0000 | 1.0000 | 0.0124 | 260 |
| PARP1 | SE | annotated | SE@chr1@226374226-226374354@226370517-226377108 | below | 0.9985 | 1.0000 | 1.0000 | 0.0015 | NA | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 258 |
| AKT2 | MSE | annotated | MSE@chr19@40237969-40238091;40238905-40240110@40236385-40241938 | below | 0.9737 | 0.9750 | 1.0150 | 0.0013 | -2.63 | 0.9900 | 1.0000 | 1.0000 | 0.0100 | 260 |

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
| PIK3CD | 304 | 57 | 1 | 56 | 0.1364 | SE@chr1@9567284-9567361@9556257-9573346 |
| RPTOR | 135 | 21 | 1 | 20 | 0.0373 | AFE@chr17@80545791-80625691;80625793-80643728;80643810-80707841;80707999-80730560;80730706-80754010;80754185-80791450;80791509-80822201;80822301-80823079;80823223-80837922;80837997-80846473;80846574-80855464;80855547-80857790;80857900-80880415;80880489-80883419;80887195-80891720;80891837-80892729;80892869-80893707@80893209-80893707 |
| AKT2 | 228 | 12 | 0 | 12 | 0.1053 | AFE@chr19@40347365-40348324;40341890-40343475;40336407-40341839;40336224-40336320;40333929-40336110;40328550-40333851;40326486-40328413;40324076-40326334;40322376-40324006;40295341-40322028;40284808-40292593;40265351-40279107@40265351-40266206 |
| HDAC7 | 57 | 11 | 2 | 9 | 0.1333 | AFE@chr12@47798972-47819767@47798972-47812930 |
| AKT3 | 57 | 8 | 0 | 8 | 0.1732 | ALE@chr1@243488450-243499737;243499786-243512324;243512426-243545510;243545597-243552729;243552943-243563720;243563848-243572926;243573048-243613671@243613034-243613671 |
| MAP2K2 | 89 | 7 | 0 | 7 | 0.0088 | AFE@chr19@4120249-4123784;4117629-4120130;4110655-4117419@4110655-4114997 |
| FGFR1 | 104 | 6 | 4 | 2 | 0.0624 | AFE@chr8@38457534-38467981;38429948-38457356;38428435-38429682;38428093-38428352;38426245-38427921;38424699-38426122;38421941-38424509;38419735-38421797;38418373-38419533;38417991-38418228;38417416-38417870;38416060-38417306;38414901-38415870;38414629-38414779;38414289-38414559;38414023-38414152;38413804-38413918;38348215-38410894@38348215-38381590 |
| MAP2K4 | 30 | 5 | 0 | 5 | 0.0455 | ALE@chr17@12141247-12141577;12139884-12141147;12129287-12139839;12125371-12129139;12113360-12125294@12113360-12115491 |
| STAT2 | 48 | 5 | 1 | 4 | 0.0141 | FIVE@chr12@56257361-56257665@56257361-56257828 |
| MDM2 | 205 | 5 | 0 | 5 | 0.0069 | SE@chr12@68828771-68828931@68824651-68839274 |
| IL6R | 42 | 4 | 3 | 1 | 0.0476 | SE@chr1@154445950-154446042@154436110-154448125 |
| TSC2 | 66 | 4 | 0 | 4 | 0.0064 | THREE@chr16@2054440-2055402@2054440-2055419 |
| RAF1 | 110 | 3 | 1 | 2 | 0.0494 | THREE@chr3@12585799-12587591@12585781-12587591 |
| TSC1 | 92 | 3 | 2 | 1 | 0.0455 | THREE@chr9@132906989-132907301@132906835-132907301 |
| BRAF | 103 | 3 | 1 | 2 | 0.0254 | THREE@chr7@140460243-140471883@140459936-140471883 |
| VEGFA | 26 | 2 | 1 | 1 | 0.0714 | AFE@chr6@43770625-43774341@43771312-43774341 |
| JAK1 | 106 | 2 | 2 | 0 | 0.0207 | AFE@chr1@65066802-65067604;65066176-65066628;64886341-65066121@64886341-64966333 |
| PIK3CA | 62 | 2 | 1 | 1 | 0.0130 | MSE@chr3@179378341-179378443;179378585-179378814@179377448-179385569 |
| PIK3C3 | 84 | 2 | 2 | 0 | 0.0079 | THREE@chr18@42058051-42059795@42058051-42064740 |
| MAP2K1 | 31 | 2 | 0 | 2 | 0.0068 | SE@chr15@66487228-66487292@66485191-66489215 |
| STAT5B | 25 | 2 | 0 | 2 | 0.0046 | FIVE@chr17@42207728-42210171@42207728-42210345 |
| AKT1 | 164 | 1 | 0 | 1 | 0.0467 | THREE@chr14@104773379-104773455@104773355-104773455 |
| WEE1 | 5 | 1 | 0 | 1 | 0.0357 | THREE@chr11@9576659-9577142@9576659-9577146 |
| IGF1R | 40 | 1 | 1 | 0 | 0.0345 | FIVE@chr15@98926105-98929558@98924684-98929558 |
| HSP90AA1 | 13 | 1 | 0 | 1 | 0.0236 | THREE@chr14@102083302-102083546@102083192-102083546 |
| JAK3 | 20 | 1 | 1 | 0 | 0.0217 | THREE@chr19@17833158-17834571@17832929-17834571 |
| MS4A1 | 6 | 1 | 1 | 0 | 0.0153 | SE@chr11@60458049-60458208@60455945-60461072 |
| BCL6 | 17 | 1 | 0 | 1 | 0.0124 | THREE@chr3@187731930-187733533@187731868-187733533 |
| BCL2 | 4 | 1 | 0 | 1 | 0.0115 | AFE@chr18@63318952-63319174;63128759-63318082@63128759-63158073 |
| ROS1 | 5 | 1 | 1 | 0 | 0.0114 | FIVE@chr6@117569736-117570853@117569736-117570860 |
| BTK | 48 | 1 | 1 | 0 | 0.0015 | SE@chrX@101377859-101378023@101375314-101386062 |
| PARP1 | 61 | 1 | 0 | 1 | 0.0015 | SE@chr1@226374226-226374354@226370517-226377108 |
| HSP90AB1 | 3 | 1 | 1 | 0 | 0.0004 | AFE@chr6@44246344-44248630@44247195-44248630 |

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
src="single_sample_outlier_SRR1791062_files/figure-commonmark/fig-overview-1.png"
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
src="single_sample_outlier_SRR1791062_files/figure-commonmark/fig-top-events-1.png"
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
