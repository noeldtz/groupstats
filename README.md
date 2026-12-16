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
| categorical              | `uni_binary_cat` (Fisher, 2 groups), `calc_chisq` | `calc_mcnemar` (binary, 2 levels) |
| counts, repeated         |                                      | `calc_glmm`                                |
| correlation              | `calc_correlation`, `calc_cor_matrix` |                                           |

`?groupstats` describes the arguments shared by the `calc_*` functions
(`x_col`, `y_col`, `grouping_cols`, `baseline`, `p.adj.method`, `p.adj.scope`);
each function has its own help page.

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

## Changing the functions

1. Clone this repository, open `groupstats.Rproj` and install the development packages
   once: `remotes::install_deps(dependencies = TRUE)` (adds ggplot2, ggpubr and testthat).
2. Edit the files in `R/`; use `devtools::load_all()` to try the change in a session.
3. `devtools::document()` (help pages and NAMESPACE), `devtools::test()`, `devtools::check()`.
4. Raise `Version` in `DESCRIPTION`, add a line to `NEWS.md`, commit, and tag the release
   (`git tag v0.1.1 && git push --tags`).
5. In each project that uses it: install the new tag and record it (e.g. `renv.lock`).

Results of an analysis only change when a project installs a new version.
