#' groupstats: group comparisons for sample-level data
#'
#' Every calc_* function takes a long-format data frame with one row per observation
#' (typically one row per sample x population) and returns one row per comparison (columns
#' group1, group2, p, p.adj, p.adj.signif). These functions only compute statistics;
#' the plot_* functions draw their results.
#'
#' @section Which test to use:
#' \preformatted{
#'                          independent groups               same subjects (paired / repeated)
#'   2 groups, continuous   uni_wilcox, calc_ttest           uni_wilcox / calc_ttest (paired = TRUE)
#'   >=3 groups, continuous calc_kruskal, calc_anova         calc_friedman, calc_lmm
#'   ordered groups (trend) calc_jonckheere (continuous),
#'                          calc_prop_trend (binary)
#'   categorical            uni_binary_cat (Fisher, 2 groups), calc_mcnemar (binary, 2 levels)
#'                          calc_fisher (any table), calc_chisq
#'   correlation            calc_correlation, calc_cor_matrix
#'
#'   calc_ttest       two or more groups, pairwise t-tests (Welch; paired possible)
#'   uni_wilcox       two groups, many variables, non-parametric (Wilcoxon rank-sum or paired
#'                    signed-rank): results table with fold change, medians, odds ratio.
#'                    Own argument names (var_col / val_col / group_col); see its documentation
#'   uni_binary_cat   two groups, many categorical variables: Fisher's exact test with odds
#'                    ratio (same arguments as uni_wilcox); better than calc_chisq for small groups
#'   calc_anova       one-way ANOVA (classic, or Welch's with var.equal = FALSE) plus pairwise
#'                    comparisons
#'   calc_kruskal     non-parametric alternative to calc_anova: Kruskal-Wallis per group plus
#'                    pairwise Dunn's tests
#'   calc_friedman    the same subjects at >=3 levels (e.g. time points), non-parametric:
#'                    Friedman test plus pairwise Wilcoxon signed-rank tests
#'   calc_jonckheere  trend of a continuous outcome over ordered groups (Jonckheere-Terpstra)
#'   calc_prop_trend  trend of a proportion over ordered groups (Cochran-Armitage)
#'   calc_lmm         linear mixed model, for repeated measures per subject (random intercept)
#'   calc_glmm        generalised mixed model (e.g. counts with poisson())
#'   calc_mcnemar     a binary outcome in the same subjects at two levels (McNemar)
#'   calc_correlation correlation between two numeric columns
#'   calc_cor_matrix  correlation matrix (every pair of variables) as a table with p-values
#'   calc_chisq       chi-square test between two categorical columns (independent rows only!)
#'   calc_fisher      Fisher's exact test between two categorical columns, any table size
#'                    (independent rows only); seeded Monte Carlo p only when the exact test
#'                    does not fit in memory
#' }
#'
#' @section Arguments shared by most calc_* functions:
#' \describe{
#'   \item{data}{data frame in long format.}
#'   \item{x_col}{name of the grouping column to compare (e.g. "group", "timepoint").}
#'   \item{y_col}{name of the numeric outcome column (e.g. "percentage").}
#'   \item{grouping_cols}{column(s) to run the test separately for, e.g. "population".
#'     Default NULL (one test over all rows).}
#'   \item{baseline}{level of x_col to compare every other level against. NULL = all pairs.}
#'   \item{p.adj.method}{any method of p.adjust(): "fdr" (default), "holm", "bonferroni",
#'     "none", ...}
#'   \item{p.adj.scope}{"all" (default): correct over every comparison in the result (all
#'     populations x all comparisons). "group": correct within each grouping_cols combination
#'     only. See \code{\link{adjust_p_values}}.}
#'   \item{p.adj.by}{(uni_* functions) NULL (default): one correction over all rows; or one or
#'     more var_col columns (e.g. "target_day") to correct within each of their values.}
#' }
#'
#' @section Output:
#' Common output columns: group1, group2, p (raw), p.adj, p.adj.signif, and where available
#' statistic, df, estimate, and normality_ok / homogeneity_ok assumption flags.
#' Column names with spaces (e.g. "ALL status before LD") work in all calc_* functions except
#' calc_lmm / calc_glmm, which need syntactic names.
#'
#' @section Time courses:
#' calc_interval_auc and filter_auc_window give the area under the curve, time-averaged AUC
#' and peak (Cmax / Tmax) per trajectory within a time window; loess_curve gives LOESS
#' curves per group with a subject-bootstrap interval. Any time unit works (days, hours).
#' These summarise measurements; they run no tests.
#'
#' @section Survival:
#' Univariable tests for many variables in long format (one row per subject and variable),
#' FDR-adjusted: uni_cph_num (numeric, Cox), uni_cph_cat (categorical, Cox), uni_logr_cat
#' (log-rank), uni_gray_cat (Gray's test, competing risks); covariate_effect_cph checks
#' confounding of one variable. Competing risks: a status factor with the censoring level
#' first and event_of_interest (level name or position among the events); Cox models are
#' cause-specific or Fine-Gray. calc_followup_metrics reports follow-up; plot_km_model and
#' plot_cuminc_model draw Kaplan-Meier and cumulative incidence curves. Firth's regression,
#' Gray's test and the curves need the suggested packages coxphf, tidycmprsk, ggsurvfit,
#' ggsci and survminer.
#'
#' @keywords internal
"_PACKAGE"

#' @importFrom dplyr %>% group_by across all_of mutate ungroup select arrange rename
#' @importFrom dplyr left_join bind_rows bind_cols group_modify n_distinct distinct if_all
#' @importFrom ggplot2 ggplot aes geom_boxplot geom_line geom_point position_dodge position_jitter
#' @importFrom ggplot2 position_jitterdodge scale_y_continuous scale_fill_manual scale_colour_manual
#' @importFrom ggplot2 expansion labs theme theme_minimal element_text element_blank facet_wrap ggsave
#' @importFrom ggplot2 geom_vline geom_hline geom_errorbar geom_segment geom_text geom_col position_stack
#' @importFrom ggplot2 scale_x_log10 scale_x_continuous scale_colour_viridis_c coord_cartesian geom_smooth
#' @importFrom ggplot2 annotate
#' @importFrom rlang .data
#' @importFrom tibble tibble
#' @importFrom rstatix levene_test t_test wilcox_test kruskal_test dunn_test
#' @importFrom rstatix chisq_test doo add_significance
#' @importFrom lme4 lmer glmer
#' @importFrom pbkrtest KRmodcomp
#' @importFrom stats p.adjust shapiro.test wilcox.test median sd IQR qnorm lm residuals
#' @importFrom stats as.formula gaussian
#' @importFrom utils txtProgressBar setTxtProgressBar capture.output
#' @importFrom dplyr count pull if_else desc slice any_of
#' @importFrom tidyr drop_na
#' @importFrom survival Surv coxph finegray survdiff survfit
#' @importFrom stats coef vcov pchisq pnorm contr.sum
#' @importFrom utils tail
#' @importFrom grDevices png pdf dev.off
#' @importFrom rlang .env
NULL

#' Arguments shared by the calc_* functions
#'
#' @param data          data frame in long format (one row per observation).
#' @param x_col         name of the grouping column to compare (e.g. "group", "timepoint").
#' @param y_col         name of the outcome column (e.g. "percentage").
#' @param grouping_cols column(s) to run the test separately for, e.g. "population".
#'                      NULL (default) = one test over all rows.
#' @param p.adj.method  any method of p.adjust(): "fdr" (default), "holm", "bonferroni",
#'                      "none", ...
#' @param p.adj.scope   "all" (default): correct over every comparison in the result (all
#'                      groups x all comparisons). "group": correct within each grouping_cols
#'                      combination only. See \code{\link{adjust_p_values}}.
#' @name shared_params
#' @keywords internal
NULL

# Column names used inside dplyr / rstatix / data.table code (non-standard evaluation)
utils::globalVariables(c(
  ".", ".complete", ".group", ".n_levels_total", ".value", "df", "dummy_var", "group",
  "group1", "group2", "homogeneity_ok", "n", "normality_ok", "p", "p-value", "statistic",
  "value", "var1", "var2", "variable",
  ".N", ":=", "AUC", "Cmax", "dt", "duration", "n_obs_in_window", "seg_auc", "t_end", "t_start",
  "time_avg_AUC", "y_end", "y_start",
  "fgwt", "group_n", "status", "time"
))
