# groupstats

Group comparisons for long-format, sample-level data (e.g. cell population
percentages per patient). Every function takes a data frame with one row per
observation and returns one row per comparison, with raw and multiple-testing
corrected p-values (`p`, `p.adj`, `p.adj.signif`). The tests only compute statistics;
the `plot_*` functions draw their results and run no tests themselves.

Used by the Nierkens lab's
[flow cytometry analysis workflow](https://github.com/noeldtz/Nierkens_Flowcytometry_Analysis_WorkFlow)
and the CAR T-cell PhD analysis pipeline.

## Install

```r
install.packages("remotes")
remotes::install_github("noeldtz/groupstats@v0.3.0")   # a fixed release: reproducible results
```

Install a tagged release (`@v0.3.0`), not the latest commit, so an analysis keeps
using the same version of the tests. `packageVersion("groupstats")` and
`packageDescription("groupstats")$RemoteSha` show which version is installed.

## Which test to use

|                          | independent groups                   | same subjects (paired / repeated)          |
|--------------------------|--------------------------------------|--------------------------------------------|
| 2 groups, continuous     | `uni_wilcox`, `calc_ttest`           | `uni_wilcox` / `calc_ttest` (`paired = TRUE`) |
| ≥3 groups, continuous    | `calc_kruskal`, `calc_anova`         | `calc_friedman`, `calc_lmm`                |
| ordered groups (trend)   | `calc_jonckheere` (continuous), `calc_prop_trend` (binary) |                      |
| categorical              | `uni_binary_cat` (Fisher, 2 groups), `calc_fisher` (any table), `calc_chisq` | `calc_mcnemar` (binary, 2 levels) |
| counts, repeated         |                                      | `calc_glmm`                                |
| correlation              | `calc_correlation`, `calc_cor_matrix` |                                           |
| time to event            | see [Survival](#survival)            |                                            |

`?groupstats` describes the arguments shared by the `calc_*` functions
(`x_col`, `y_col`, `grouping_cols`, `baseline`, `p.adj.method`, `p.adj.scope`);
each function has its own help page. The `uni_*` functions correct their p-values over all rows,
or with `p.adj.by` (e.g. `"target_day"`, one of the `var_col` columns) within each timepoint.

```r
library(groupstats)
calc_ttest(pop_stats, x_col = "group", y_col = "percentage", grouping_cols = "population")
calc_lmm(pop_stats, x_col = "timepoint", y_col = "percentage", id_col = "patient_id",
         grouping_cols = "population", baseline = "pre-CART")
uni_wilcox(cytokine_long, var_col = "variable", val_col = "value",
           group_col = "response", group_levels = c("NR", "CR"))
```

## Plots

```r
res <- calc_lmm(pop_stats, x_col = "timepoint", y_col = "percentage", id_col = "patient_id",
                grouping_cols = "population")
plot_group_boxplot(pop_stats, x_col = "timepoint", y_col = "percentage", facet_col = "population",
                   stats = res, id_col = "patient_id", hide_ns = TRUE, file = "populations.png")
```

| Plot | Function |
|---|---|
| boxplots with significance brackets | `plot_group_boxplot` |
| estimates with confidence intervals | `plot_forest` |
| one value per variable | `plot_lollipop` |
| effect size against p-value | `plot_volcano` |
| scatter plot with the correlation of two variables | `plot_correlation` |
| mean composition per group (stacked bars) | `plot_composition` |
| outcomes per group (stacked bars) | `plot_contingency_barplot` |
| heatmap of long data, with significance stars | `plot_heatmap_long_df` (needs ComplexHeatmap) |
| heatmap of correlations | `plot_correlation_heatmap` (needs ComplexHeatmap) |

`save_plot()` saves any other ggplot in the size it needs (mm), from the number of categories and
panels and the size of the labels and legend; the plots above use it too.
With `rds = TRUE`, or `options(groupstats.save_rds = TRUE)` for every plot of the package
(including the Kaplan-Meier and cumulative incidence curves, not the heatmaps), it also saves the
plot object next to the image (`figure.png` and `figure.rds`), to combine plots into one figure
later with `combine_saved_plots()` (needs patchwork): panel letters, and each column and row as
wide and tall as its largest panel was saved. The `.rds` contains the data behind the plot, so store
it like that data; it may not load in another ggplot2 version. The saved object keeps the size of
the image in mm in its attribute `groupstats_size` (`c(width = , height = )`), so a figure builder
can give each panel the room it was saved with.

All plots use `theme_minimal()` (the survival curves the survminer theme), or the project theme
in `options(groupstats.theme = <a ggplot2 theme>)`; `plot_theme()` returns it.

For other plots, `add_bracket_positions()` adds the bracket positions
(`xmin`, `xmax`, `y.position`, `label`) for a plot of the same data, ready for
`ggpubr::stat_pvalue_manual()`. Each bracket starts just above the data between its own
two groups, and brackets are only stacked where they overlap.

```r
res <- calc_kruskal(pop_stats, x_col = "timepoint", y_col = "percentage",
                    grouping_cols = "population")
pos <- add_bracket_positions(res, pop_stats, x_col = "timepoint", y_col = "percentage",
                             facet_cols = "population", hide_ns = TRUE)
ggplot(pop_stats, aes(timepoint, percentage)) + geom_boxplot() + facet_wrap(~population) +
  ggpubr::stat_pvalue_manual(pos, label = "label", tip.length = 0.01)
```

Comparisons between dodged groups within each x level (e.g. responders vs non-responders
per time point, `aes(fill = response)` with `position_dodge(0.8)`): test with
`grouping_cols = "timepoint"` and use `fill_col = "response"`. For `scale_y_log10()`
use `y_trans = "log10"`; for `facet_wrap(scales = "free_x")` use `free_x = TRUE`.

## Time courses

Summaries of measurements over time, in any time unit (days after infusion, hours of an
Incucyte run). They describe the data and run no tests; compare their results between groups
with the `calc_*` functions.

```r
intervals <- calc_interval_auc(incucyte, time_col = "hours", value_col = "confluence",
                               group_cols = c("well", "condition"))
auc <- filter_auc_window(intervals, t_start = 0, t_end = 72)   # AUC, time_avg_AUC, Cmax, Tmax
curves <- loess_curve(incucyte, x = "hours", y = "confluence", id_col = "well",
                      group_cols = "condition", grid_step = 2, min_ids = 3)
```

`filter_auc_window()` clips the window to the observed range, or with
`allow_extrapolation = TRUE` extends the first and last segment to the window edges
(`max_extrapolated` limits how far). `loess_curve()` resamples whole subjects (`id_col`)
for its bootstrap interval, so repeated measurements per subject are accounted for.

## Survival

Univariable survival tests for many variables at once, on long data (one row per subject
and variable), with FDR-adjusted p-values. Competing risks use a status factor with the
censoring level first; `event_of_interest` is a level name or its position among the events.

| Predictor | Function |
|---|---|
| numeric (Cox; HR per SD or per unit) | `uni_cph_num` |
| categorical (Cox; vs a reference, one vs rest, or vs the average) | `uni_cph_cat` |
| categorical (log-rank) | `uni_logr_cat` |
| categorical, competing risks (Gray's test) | `uni_gray_cat` (needs tidycmprsk) |
| confounding check of one variable | `covariate_effect_cph` |

`uni_cph_num()` and `uni_cph_cat()` test with likelihood-ratio tests, switch to Firth's
penalised Cox for unstable fits (needs coxphf) and, for competing risks, fit cause-specific
Cox and Fine-Gray (the other model as `fg_*` / `cs_*` columns). `calc_followup_metrics()`
reports follow-up (reverse Kaplan-Meier median, person-time, Clark's completeness) and the
cumulative incidence at chosen times.

```r
cox <- uni_cph_num(cytokine_long, var_col = "variable", val_col = "value",
                   time_col = "time", status_col = "status",
                   competing_method = "cause_specific", event_of_interest = "relapse")
plot_cuminc_model(patients, time_col = "time", status_col = "status", group_col = "response",
                  event_of_interest = "relapse", save_path = "relapse.png")
```

`plot_km_model()` (needs survminer) and `plot_cuminc_model()` (needs tidycmprsk, ggsurvfit,
ggsci and survminer) draw Kaplan-Meier and cumulative incidence curves with the log-rank or
Gray's test p-value and a risk table. `palette` sets the colours of the groups: named by group
(every group needs a colour, so one project palette can colour all curves) or unnamed in group
order; without it the curves use the "jco" palette.

## Changing the functions

1. Clone this repository, open `groupstats.Rproj` and install the development packages
   once: `remotes::install_deps(dependencies = TRUE)` (adds ggplot2, ggpubr and testthat).
2. Edit the files in `R/`; use `devtools::load_all()` to try the change in a session.
3. `devtools::document()` (help pages and NAMESPACE), `devtools::test()`, `devtools::check()`.
4. Raise `Version` in `DESCRIPTION`, add a line to `NEWS.md`, commit, and tag the release
   (`git tag v0.1.1 && git push --tags`).
5. In each project that uses it: install the new tag and record it (e.g. `renv.lock`).

Results of an analysis only change when a project installs a new version.
