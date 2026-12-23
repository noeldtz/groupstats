# groupstats 0.16.0

* The `uni_*` functions (`uni_wilcox()`, `uni_binary_cat()`, `uni_cph_num()`, `uni_cph_cat()`,
  `uni_logr_cat()`, `uni_gray_cat()`) have a new argument `p.adj.by`: one or more of the `var_col`
  columns (e.g. `"target_day"`) to correct the p-values within, so each timepoint is corrected on
  its own. The default (NULL) keeps one correction over all rows.
* `uni_wilcox()` now also corrects the odds-ratio p-values: new columns
  `p_adjusted_fdr (odds ratio)` and `p_fdr_symbol (odds ratio)` (named after `p.adj.method`).
* `adjust_p_values()` takes the names of the raw and corrected p-value columns (`p_col`, `adj_col`)
  and keeps the class of its input (data.frame, tibble or data.table). Existing calls are unchanged.
* `calc_correlation()` has a new argument `min_obs` (default 3): a group with fewer complete pairs is
  kept in the result with its n, but not tested. The result has a new column `n`, and `cor` is no
  longer rounded to 2 decimals. It no longer uses rstatix::cor_test(); the columns are otherwise the
  same.
* `uni_logr_cat()` and `uni_gray_cat()` have a new argument `min_events`: variables with fewer events
  of interest among their patients are not tested (with a message). The default (NULL) keeps all.
* `uni_binary_cat()` no longer skips a variable silently when its Fisher test fails: the Monte Carlo
  p-value is used only when the exact test does not fit in memory (now with a fixed seed), and any
  other error stops the function, as in `calc_fisher()`.
* New `combine_saved_plots()` (moved from the CART analysis pipeline; needs patchwork): combines
  plots saved with `save_plot(rds = TRUE)` into one figure with panel letters, each column and row
  as wide and tall as its largest panel was saved.

# groupstats 0.15.0

* New `calc_fisher()`: Fisher's exact test between two categorical columns for tables of any size
  (e.g. cluster by sample type), optionally per group, with corrected p-values and, for a 2 x 2
  table, the odds ratio and its confidence interval. The exact p-value is used whenever it can be
  computed; only when the exact test does not fit in `workspace` is the p-value simulated, with a
  fixed `seed` (the session's random state is restored), so results are the same on every run.
  The `test` column says which was used. It stops when a column has fewer than 2 levels.

# groupstats 0.14.0

* New option `groupstats.theme`: a complete ggplot2 theme (e.g.
  `options(groupstats.theme = ggplot2::theme_bw())`) that all plots of the package use instead of
  `theme_minimal()`, so a project can give them its own theme. `plot_theme()` returns it (or the
  default `theme_minimal()`) and stops when the option is not a ggplot2 theme. The Kaplan-Meier
  and cumulative incidence curves (and their risk tables) use it too, instead of the survminer
  theme. Nothing changes without the option.

# groupstats 0.13.0

* `plot_km_model()` and `plot_cuminc_model()` have a new argument `palette` for the colours of
  the groups: a vector named by group (every group needs a colour; a numeric `group_col` gives
  "High"/"Low" with the median split and "high"/"low" with the optimum split, combined small
  groups give "Other") or unnamed colours in the order of the groups. It stops when a group has
  no colour, and when `palette` is given without `group_col`. The default (NULL) keeps the
  "jco" palette, so nothing changes without it.

# groupstats 0.12.0

* The plot object that `save_plot()` saves as `.rds` (with `rds = TRUE` or the option
  `groupstats.save_rds`) now keeps the size the image was saved at, in mm, in its attribute
  `groupstats_size` (`c(width = , height = )`). The same holds for the Kaplan-Meier and
  cumulative incidence curves. A figure builder can use it to give each panel the room it
  needs. The plot itself is unchanged; `.rds` files saved by 0.11.0 have no size.

# groupstats 0.11.0

* `save_plot()` has a new argument `rds`: TRUE also saves the ggplot object next to the image,
  with the extension `.rds` (`figure.png` and `figure.rds`), so plots can be combined into one
  figure later. The default is the option `groupstats.save_rds` (FALSE when not set), so
  `options(groupstats.save_rds = TRUE)` turns it on for every plot the package saves, including
  the Kaplan-Meier and cumulative incidence curves of `plot_km_model()` and
  `plot_cuminc_model()`. The heatmaps (ComplexHeatmap) are not saved as `.rds`. Nothing changes
  without the option.
* The example of `plot_correlation()` no longer prints the plot, which failed in `R CMD check`
  on Windows (the pdf device cannot draw the Greek rho).

# groupstats 0.10.1

* `filter_auc_window()` no longer fails with "Column types must be consistent for each group"
  when the time column is an integer and a trajectory has no measurements inside the window.
  The returned numeric columns are now always doubles.
* `plot_volcano()` has a new argument `direction_labels = c(negative side, positive side)`, drawn
  with an arrow in the bottom corners of the panel (e.g. "← Higher at day 0", "Higher at day 14 →")
  so the plot says which side means higher in which group. The default (NULL) leaves the plot unchanged.

# groupstats 0.10.0

* New survival functions, moved from the CAR T-cell PhD analysis pipeline:
  * Univariable tests for many variables in long format, FDR-adjusted: `uni_cph_num()` and
    `uni_cph_cat()` (Cox; likelihood-ratio p-values, Firth's penalised Cox for unstable fits,
    cause-specific Cox or Fine-Gray for competing risks), `uni_logr_cat()` (log-rank) and
    `uni_gray_cat()` (Gray's test).
  * `covariate_effect_cph()`: change in the hazard ratio of one variable after adjustment for
    each covariate (confounding check).
  * `calc_followup_metrics()`: reverse Kaplan-Meier median follow-up, observed times,
    person-time, Clark's completeness and cumulative incidence at chosen times.
  * `plot_km_model()` and `plot_cuminc_model()`: Kaplan-Meier and cumulative incidence curves
    with log-rank / Gray's test p-value and risk table.
  * Helpers: `resolve_event_of_interest()`, `event_indicator()`, `unscaled_hr()` and
    `drop_empty_event_levels()`.
* Changes compared with the pipeline versions: the event of interest is `event_of_interest`
  in every function (`outcome` in `uni_gray_cat()` and `plot_cuminc_model()` before);
  `calc_followup_metrics()` has `censored_level = "censored"` as default (pass the censoring
  level(s) of your data); `plot_km_model()` no longer fails when the data has other columns
  named `time`, `status` or `group`. Results are otherwise unchanged.
* survival is a new import; coxphf, ggsci, ggsurvfit, survminer and tidycmprsk are suggested
  (the functions that need them stop with a message when they are missing).
* No changes to the existing statistics or plots.

# groupstats 0.9.0

* New time-course functions, moved from the CAR T-cell PhD analysis pipeline, for any time unit
  (days after infusion, hours of an Incucyte run, ...):
  * `calc_interval_auc()`: trapezoid area per interval between consecutive measurements.
  * `filter_auc_window()`: AUC, time-averaged AUC and Cmax/Tmax within a time window, with optional
    extrapolation of the edges. The grouping columns are taken from the output of
    `calc_interval_auc()`.
  * `loess_curve()`: LOESS curves per group with a subject-bootstrap, analytic or no interval.
* Generic names compared with the pipeline versions: `time_col` and `group_cols` (and `x` and
  `id_col` of `loess_curve()`) have no default; `max_extrapolated_days` is `max_extrapolated`,
  output columns `duration_days` and `extrapolated_days` are `duration` and `extrapolated_time`;
  `loess_curve()` arguments `weight_per_patient` and `min_patients` are `weight_per_id` and
  `min_ids`, output column `n_patients` is `n_ids`. Results are otherwise unchanged.
* No changes to the statistics or plots.

# groupstats 0.8.0

* `plot_group_boxplot()` and `add_bracket_positions()`: new `p_label = "p"` shows the p-value on the
  brackets ("p = 0.032", "p < 0.001") instead of the symbol. The adjusted p-value by default (as for
  the symbols); `p_col` chooses another column. The default, `p_label = "symbol"`, gives the same
  plots as before. With `hide_ns = TRUE`, comparisons with symbol "ns" are still left out.
* No changes to the statistics.

# groupstats 0.7.0

* New `plot_correlation()`: scatter plot with a linear fit line and, per panel, the correlation,
  p-value and n from `calc_correlation()`. Replaces `geom_smooth()` + `ggpubr::stat_cor()`, which runs
  its own test and shows p-values without the multiple-testing correction.
* No changes to the statistics.

# groupstats 0.6.0

* New `save_plot()` and `plot_size()`: save any ggplot in the size it needs. The size follows from the
  categories on the axes, the panels, the labels and the legend. Was internal, and now also works out
  the size of the panels.
* Plots with a legend beside the panels are higher when the legend would run into the title.

# groupstats 0.5.0

* All plots calculate the size of their file (mm) when no width or height is given, from the number
  of groups, panels and brackets and the size of the labels and legend. Before, several plots had a
  fixed default size. A width or height that is given is used as before.
* `plot_correlation_heatmap()`: row names no longer run into the legend, and column names are no longer
  cut off on the left.

# groupstats 0.4.0

* New `plot_group_boxplot()`: boxplots with significance brackets from a test result, for groups,
  repeated measurements (`id_col`) and groups within each x level (`fill_col`). Moved from the CAR
  T-cell PhD analysis pipeline.
* More plots from that pipeline and from the flow cytometry workflow: `plot_forest()`,
  `plot_lollipop()`, `plot_volcano()`, `plot_contingency_barplot()`, `plot_heatmap_long_df()` and
  `plot_correlation_heatmap()`. New: `plot_composition()` (stacked bars).
* ggplot2, ggpubr and ggrepel are now dependencies. The heatmaps also need ComplexHeatmap
  (Bioconductor), which is not installed automatically.
* No changes to the statistics.

# groupstats 0.3.0

* `uni_binary_cat()`: `baseline_group = "one_vs_rest"` gives an odds ratio for each category
  vs. all other categories combined, also for variables with more than 2 categories.

# groupstats 0.2.1

* pbkrtest is now a dependency (was suggested), so `calc_lmm()` always uses
  Kenward-Roger degrees of freedom. Before, the degrees of freedom (and p-values)
  depended on whether pbkrtest happened to be installed.

# groupstats 0.2.0

* New `add_bracket_positions()`: x and y positions of significance brackets for the
  output of any pairwise test, for plotting with e.g. `ggpubr::stat_pvalue_manual()`.
  Brackets start just above the data between their own groups and are only stacked
  where they overlap; supports facets (also free x scales), dodged groups
  (`fill_col`), `hide_ns` and log10 axes.

# groupstats 0.1.0

* First release: the group-comparison functions from `R/statistics.R` of the
  Nierkens_Flowcytometry_Analysis_WorkFlow repository (commit 3a30646), as a package.
  Results are identical to that file.
