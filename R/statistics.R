# =============================================================================================
# R/statistics.R - group comparisons for sample-level data (e.g. population % per patient)
# =============================================================================================
# Which test to use, the arguments shared by the calc_* functions and the common output
# columns are described in R/groupstats-package.R (?groupstats).
# =============================================================================================


#' Give the group and value columns fixed internal names (.group, .value) for the tests
#'
#' rstatix builds its output from the formula text, which fails for column names with spaces
#' (e.g. "ALL status before LD"). The calc_* functions therefore test `.value ~ .group` and put
#' the original y_col name back in the `.y.` output column.
#'
#' @param data  data frame.
#' @param x_col,y_col grouping and outcome column names.
#' @return data (ungrouped) with x_col renamed to .group and y_col to .value.
#' @noRd
rename_for_tests <- function(data, x_col, y_col) {
  data <- dplyr::ungroup(data)
  taken <- intersect(c(".group", ".value"), setdiff(names(data), c(x_col, y_col)))
  if (length(taken) > 0) stop("data already has column(s) ", paste(taken, collapse = ", "), "; rename them first.")
  dplyr::rename(data, .group = dplyr::all_of(x_col), .value = dplyr::all_of(y_col))
}

#' Put the original column names back in a test result (counterpart of rename_for_tests())
#'
#' @param stat_data test result.
#' @param x_name,y_name original grouping and outcome column names.
#' @return stat_data with `.y.` = y_name and `term` = x_name where these columns exist.
#' @noRd
restore_test_names <- function(stat_data, x_name, y_name) {
  if (".y." %in% names(stat_data)) stat_data$.y. <- y_name
  if ("term" %in% names(stat_data)) stat_data$term <- x_name
  stat_data
}

#' Multiple-testing correction shared by all test functions
#'
#' Corrects the raw p-values in column \code{p_col} (default \code{p}, as in the calc_* functions)
#' and writes them to \code{adj_col} (default \code{p.adj}), over every row or within groups of
#' rows. Missing p-values are left out of the correction. The class of stat_data (data.frame,
#' tibble, data.table) is kept.
#'
#' @param stat_data     test results with a column \code{p_col}.
#' @param p.adj.method  method passed to p.adjust().
#' @param p.adj.scope   "all": correct over every row of stat_data, i.e. all populations x all
#'                      comparisons (controls the error rate for the analysis as a whole).
#'                      "group": correct separately within each combination of grouping_cols.
#' @param grouping_cols columns defining the groups for p.adj.scope = "group".
#' @param p_col,adj_col columns with the raw and the corrected p-values.
#' @return stat_data, ungrouped, with column adj_col.
#' @examples
#' res <- data.frame(day = rep(c(0, 7), each = 3), p = c(0.01, 0.02, 0.5, 0.03, 0.2, 0.9))
#' adjust_p_values(res, "fdr", "group", "day")
#' @export
adjust_p_values <- function(stat_data, p.adj.method, p.adj.scope = c("all", "group"), grouping_cols = NULL,
                            p_col = "p", adj_col = "p.adj") {
  p.adj.scope <- match.arg(p.adj.scope)
  stat_data <- dplyr::ungroup(stat_data)
  by <- if (p.adj.scope == "group") grouping_cols else NULL
  missing_cols <- setdiff(c(p_col, by), names(stat_data))
  if (length(missing_cols) > 0) {
    stop("adjust_p_values: column(s) not found in the results: ", paste(missing_cols, collapse = ", "), call. = FALSE)
  }
  key <- if (length(by) > 0) {
    do.call(paste, c(lapply(by, function(g) as.character(stat_data[[g]])), sep = "\r"))
  } else {
    rep("all", nrow(stat_data))
  }
  adjusted <- stats::ave(as.numeric(stat_data[[p_col]]), key, FUN = function(p) stats::p.adjust(p, method = p.adj.method))
  dplyr::mutate(stat_data, !!adj_col := adjusted)
}

#' Shapiro-Wilk p-value that never errors
#'
#' @param v numeric vector.
#' @return the Shapiro-Wilk p-value, or NA when the test cannot be run (fewer than 3 or more
#'         than 5000 non-missing values, or all values identical).
#' @noRd
safe_shapiro_p <- function(v) {
  v <- v[!is.na(v)]
  if (length(v) < 3 || length(v) > 5000 || length(unique(v)) < 2) return(NA_real_)
  shapiro.test(v)$p.value
}

#' Normality check per pairwise comparison (used by calc_ttest)
#'
#' Tests what the t-test actually assumes, not the pooled raw values:
#'   unpaired: the residuals (each value minus the mean of its own level) of the two levels compared;
#'   paired:   the within-subject differences between the two levels.
#'
#' @param clean_data data, grouped by grouping_cols (if any).
#' @param x_col,y_col grouping and outcome column names.
#' @param id_col     subject ID column; required when paired = TRUE.
#' @param paired     whether the comparison is paired.
#' @return one row per comparison (in both group1/group2 orders, so it joins to any test output)
#'         with shapiro_p and normality_ok (TRUE when p >= 0.05, NA when the test could not run).
#' @noRd
pairwise_normality_check <- function(clean_data, x_col, y_col, id_col = NULL, paired = FALSE) {
  res <- clean_data %>%
    group_modify(~ {
      df <- as.data.frame(.x)
      lvls <- sort(unique(as.character(df[[x_col]])))
      if (length(lvls) < 2) return(tibble())
      bind_rows(lapply(utils::combn(lvls, 2, simplify = FALSE), function(p) {
        a <- df[as.character(df[[x_col]]) == p[1], , drop = FALSE]
        b <- df[as.character(df[[x_col]]) == p[2], , drop = FALSE]
        if (paired) {
          m <- merge(a[, c(id_col, y_col)], b[, c(id_col, y_col)], by = id_col, suffixes = c(".a", ".b"))
          v <- m[[paste0(y_col, ".a")]] - m[[paste0(y_col, ".b")]]
        } else {
          v <- c(a[[y_col]] - mean(a[[y_col]]), b[[y_col]] - mean(b[[y_col]]))
        }
        sp <- safe_shapiro_p(v)
        tibble(group1 = p[1], group2 = p[2], shapiro_p = sp, normality_ok = sp >= 0.05)
      }))
    }) %>%
    ungroup()
  bind_rows(res, res %>% dplyr::rename(group1 = group2, group2 = group1))
}

#' Prepare data for a paired test (used by calc_ttest / uni_wilcox)
#'
#' rstatix pairs observations by row order within each level of x_col, not by subject. This
#' function makes that pairing correct: it keeps only subjects measured at every level of x_col
#' (within each group, with a warning listing the excluded subjects), stops if a subject has two
#' values for the same level, and sorts rows by subject so that row i of every level belongs to
#' the same subject.
#'
#' @param data          data frame (may be grouped).
#' @param x_col         column with the paired conditions (e.g. "timepoint").
#' @param id_col        subject ID column. Required.
#' @param grouping_cols columns the test is run separately for (e.g. "population").
#' @return data, filtered and sorted, grouped by grouping_cols.
#' @noRd
prepare_paired_data <- function(data, x_col, id_col, grouping_cols) {
  if (is.null(id_col)) {
    stop("paired = TRUE requires id_col: rstatix pairs observations by row order, ",
         "so the subject ID is needed to align the pairs.")
  }

  dups <- data %>%
    ungroup() %>%
    dplyr::count(across(all_of(c(grouping_cols, id_col, x_col)))) %>%
    dplyr::filter(n > 1)
  if (nrow(dups) > 0) {
    stop("paired = TRUE: some subjects have more than one value for the same level of ", x_col,
         ":\n", paste(capture.output(print(dups)), collapse = "\n"))
  }

  data <- data %>%
    ungroup() %>%
    group_by(across(all_of(grouping_cols))) %>%
    mutate(.n_levels_total = n_distinct(.data[[x_col]])) %>%
    group_by(across(all_of(c(grouping_cols, id_col)))) %>%
    mutate(.complete = n_distinct(.data[[x_col]]) == .n_levels_total) %>%
    ungroup()

  dropped <- data %>%
    dplyr::filter(!.complete) %>%
    distinct(across(all_of(c(grouping_cols, id_col))))
  if (nrow(dropped) > 0) {
    warning("paired = TRUE: ", nrow(dropped), " subject(s) not measured at every level of ", x_col,
            " were excluded:\n", paste(capture.output(print(dropped, n = Inf)), collapse = "\n"))
  }

  data %>%
    dplyr::filter(.complete) %>%
    select(-.n_levels_total, -.complete) %>%
    arrange(across(all_of(c(grouping_cols, x_col, id_col)))) %>%
    group_by(across(all_of(grouping_cols)))
}

#' Pairwise t-tests between the levels of x_col
#'
#' Welch t-tests (unequal variances) for every pair of levels of x_col, separately per
#' grouping_cols combination. Shared arguments are described in \link{groupstats}.
#'
#' Assumption checks (warnings, plus flag columns in the output):
#'   normality_ok   Shapiro-Wilk on residuals (unpaired) or on paired differences (paired),
#'                  per comparison.
#'   homogeneity_ok Levene's test (unpaired only). Informative only: Welch's t-test does not
#'                  assume equal variances.
#'
#' @param paired TRUE for paired tests (e.g. the same patients at two time points).
#' @param id_col subject ID column; required when paired = TRUE, so pairs are matched by subject.
#' @return one row per comparison: group1, group2, n1, n2, statistic, df, p, p.adj,
#'         p.adj.signif, normality_ok (and homogeneity_ok).
#' @examples
#' \dontrun{
#'   calc_ttest(pop_stats, x_col = "group", y_col = "percentage", grouping_cols = "population")
#'   calc_ttest(pop_stats, x_col = "timepoint", y_col = "percentage", grouping_cols = "population",
#'              paired = TRUE, id_col = "patient_id")
#' }
#' @inheritParams shared_params
#' @export
calc_ttest <- function(data,
                       x_col,
                       y_col,
                       grouping_cols = NULL,
                       paired = FALSE,
                       p.adj.method = "fdr",
                       id_col = NULL,       # subject ID; required when paired = TRUE
                       p.adj.scope = "all") { # "all" or "group", see adjust_p_values()

  x_name <- x_col; y_name <- y_col          # original names, restored in the output
  data <- rename_for_tests(data, x_col, y_col)
  x_col <- ".group"; y_col <- ".value"
  f_str <- .value ~ .group

  clean_data <- data %>%
    dplyr::filter(!is.na(.data[[y_col]]),
                  !is.na(.data[[x_col]])) %>%
    group_by(across(all_of(grouping_cols)))

  if (paired) {
    clean_data <- prepare_paired_data(clean_data, x_col, id_col, grouping_cols)
  }

  # Assumption Check 1: Normality per comparison (residuals if unpaired, within-subject differences if paired)
  norm_check <- pairwise_normality_check(clean_data, x_col, y_col, id_col = id_col, paired = paired)

  if (any(!norm_check$normality_ok, na.rm = TRUE)) {
    failed_groups <- norm_check %>%
      dplyr::filter(!normality_ok, group1 < group2)   # each comparison once
    warning(
      "t-test assumption violation: Normality test (Shapiro-Wilk) on ",
      if (paired) "paired differences" else "residuals", " failed (p < 0.05) for:\n",
      paste(capture.output(print(failed_groups, n = Inf)), collapse = "\n"),
      "\nConsider using uni_wilcox() instead."
    )
  }
  
  # Assumption Check 2: Homogeneity of Variance (Unpaired only)
  if (!paired) {
    var_check <- clean_data %>%
      levene_test(formula = f_str) %>%
      mutate(homogeneity_ok = p >= 0.05)
    
    if (any(!var_check$homogeneity_ok, na.rm = TRUE)) {
      warning("t-test assumption violation: Homogeneity of variance (Levene's test) failed (p < 0.05).")
    }
  }
  
  stat_data <- clean_data %>%
    t_test(formula = f_str, paired = paired) %>%
    adjust_p_values(p.adj.method, p.adj.scope, grouping_cols) %>%
    add_significance("p.adj")
  
  # Attach the per-comparison normality flag
  stat_data <- stat_data %>%
    left_join(
      norm_check %>% select(all_of(c(grouping_cols, "group1", "group2")), normality_ok),
      by = c(grouping_cols, "group1", "group2")
    )

  # Safely attach diagnostic boolean flags via left_join
  if (!is.null(grouping_cols)) {
    if (!paired) {
      stat_data <- stat_data %>%
        left_join(
          var_check %>% select(all_of(grouping_cols), homogeneity_ok), 
          by = grouping_cols
        )
    }
  }
  
  restore_test_names(stat_data, x_name, y_name)
}

#' Wilcoxon tests between two groups, for many variables (results table with effect sizes)
#'
#' Non-parametric counterpart of calc_ttest: no normality assumption. Per variable a
#' Wilcoxon rank-sum (Mann-Whitney) test between the two groups of group_col, or with
#' paired = TRUE a Wilcoxon signed-rank test with the pairs matched by subject (id_col, see
#' prepare_paired_data()). Unlike the calc_* functions it returns a results table (fold
#' change, medians, IQR, optional odds ratio), not bracket positions for a plot, and it
#' uses its own argument names (var_col / val_col / group_col).
#'
#' Example, association with MRD-negative CR at 1 month (odds ratio of CR):
#'   uni_wilcox(cytokine_long, var_col = "variable", val_col = "value",
#'              group_col = "response", group_levels = c("NR", "CR"))
#' Example, the same patients at two time points:
#'   uni_wilcox(cell_long, var_col = "variable", val_col = "value", group_col = "timepoint",
#'              group_levels = c("pre-LD", "pre-CART"), paired = TRUE, id_col = "patient_id")
#'
#' @param data         long data.frame (one row per sample and variable)
#' @param var_col      column(s) identifying the variable; several columns are combined
#'                     (one test per combination, e.g. c("variable", "timepoint"))
#' @param val_col      column with the numeric value
#' @param group_col    column with the two groups (factor order, or alphabetical order for
#'                     character, defines group 1 and 2)
#' @param group_levels optional c(group 1, group 2): the two values of group_col to compare, in
#'                     this order; rows with other values are dropped. NULL = all values
#'                     (variables with more than 2 groups are skipped)
#' @param paired       TRUE = Wilcoxon signed-rank test on subjects measured in both groups
#' @param id_col       subject ID column; required when paired = TRUE (pairs are matched by
#'                     subject; subjects without a value in both groups are left out with a
#'                     warning, two values for the same subject and group stop the function)
#' @param odds_ratio   TRUE = add a logistic regression of group 2 vs group 1 on the value
#'                     (not for paired data)
#' @param scale_vals   TRUE = odds ratio per SD of the value, FALSE = per unit
#' @param min_obs      minimum number of observations per group (checked as total >= 2 x min_obs)
#' @param p.adj.method method passed to p.adjust() over all variables (default "fdr")
#' @param p.adj.by column(s) of var_col (e.g. "target_day") to correct the p-values within: each
#'   value (e.g. each timepoint) is corrected on its own. NULL = over all rows.
#' @param filename     optional .xlsx path to save the results
#' @return data.frame, one row per variable: group1, group2 (the two groups compared, as in
#'         the calc_* functions), log2_fc (log2 of median group 2 / median group 1;
#'         positive = higher in group 2), W or V statistic, signed z (from the p-value, same
#'         sign as log2_fc), p-value, n_total, overall mean/median/sd/cv, per group n, median
#'         and IQR; paired: also n_pairs and median_diff (median of group 2 - group 1 per
#'         subject); with odds_ratio: coef, se(coef), Wald test statistic (z), odds ratio
#'         (exp(coef)) of group 2, ci_lower, ci_upper, p-value (odds ratio) and fit_warning;
#'         then the adjusted p (p_adjusted_fdr for "fdr", otherwise p_adjusted_<method>) and
#'         significance symbols; sorted by p-value. Empty data.frame if no test ran.
#' @export
uni_wilcox <- function(data,
                       var_col,
                       val_col,
                       group_col,
                       group_levels = NULL,
                       paired = FALSE,
                       id_col = NULL,
                       odds_ratio = TRUE,
                       scale_vals = TRUE,
                       min_obs = 3,
                       p.adj.method = "fdr",
                       p.adj.by = NULL,
                       filename = NA) {
  if (!all(p.adj.by %in% var_col)) stop("p.adj.by must be one or more of the var_col columns.", call. = FALSE)

  df <- as.data.frame(data)

  # var_col: a single column, or several columns combined into one test per combination
  if (length(var_col) > 1) {
    unique_var_df <- unique(df[, var_col])
    unique_var_df$dummy_var <- seq_len(nrow(unique_var_df))
    df <- df %>%
      merge(unique_var_df) %>%
      dplyr::select(-all_of(var_col)) %>%
      dplyr::rename(variable = dummy_var)
  } else {
    df$variable <- df[[var_col]]
  }

  # internal names value / group; other columns that already carry these names are dropped
  rename_args <- c("value" = val_col, "group" = group_col)
  rename_args <- rename_args[rename_args != names(rename_args)]
  clashing_cols <- setdiff(intersect(names(rename_args), names(df)), rename_args)
  df <- df[, !names(df) %in% clashing_cols, drop = FALSE]
  df <- df %>% dplyr::rename(all_of(rename_args))

  # keep only the two groups to compare, in the given order
  if (!is.null(group_levels)) {
    if (length(group_levels) != 2) stop("`group_levels` must contain exactly 2 values: c(group 1, group 2).")
    other_groups <- !is.na(df$group) & !as.character(df$group) %in% group_levels
    if (any(other_groups)) {
      message(sum(other_groups), " row(s) with `", group_col, "` = ",
              paste(unique(as.character(df$group[other_groups])), collapse = ", "), " excluded.")
    }
    df <- df[!other_groups, , drop = FALSE]
    df$group <- factor(as.character(df$group), levels = group_levels)
  }
  df <- tidyr::drop_na(df, value, group)

  if (paired) {
    if (odds_ratio) {
      message("Odds ratios are not computed for paired data.")
      odds_ratio <- FALSE
    }
    # subjects measured in both groups, sorted by subject within each group
    df <- prepare_paired_data(df, x_col = "group", id_col = id_col, grouping_cols = "variable") %>%
      dplyr::ungroup() %>%
      as.data.frame()
  }

  unique_vars <- unique(df$variable)
  message("Running Wilcoxon tests for ", length(unique_vars), " variables...")
  results_list <- list()
  pb <- txtProgressBar(min = 0, max = max(1, length(unique_vars)), style = 3)

  for (i in seq_along(unique_vars)) {
    var <- unique_vars[i]
    data_subset <- df[df$variable == var, , drop = FALSE]
    groups <- unique(data_subset$group)
    if (nrow(data_subset) < (min_obs * 2) || length(groups) != 2) {
      setTxtProgressBar(pb, i)
      next
    }

    # factor without unused levels, so the first two levels are the groups present
    data_subset$group <- droplevels(factor(data_subset$group))
    g1 <- levels(data_subset$group)[1]
    g2 <- levels(data_subset$group)[2]
    in_g1 <- data_subset$group == g1
    in_g2 <- data_subset$group == g2
    g1_vals <- data_subset$value[in_g1]
    g2_vals <- data_subset$value[in_g2]
    if (paired && !identical(as.character(data_subset[[id_col]][in_g1]),
                             as.character(data_subset[[id_col]][in_g2]))) {
      stop("Paired test for ", var, ": subjects are not aligned between the groups.")
    }

    wilcox_res <- tryCatch(wilcox.test(g1_vals, g2_vals, paired = paired, exact = FALSE),
                           error = function(e) NULL)
    if (!is.null(wilcox_res)) {
      vals <- data_subset$value
      med1 <- median(g1_vals); med2 <- median(g2_vals)
      log2_fc <- if (!is.na(med1) && !is.na(med2) && med1 != 0 && med2 != 0) log2(med2 / med1) else NA_real_
      p_val_safe <- pmax(wilcox_res$p.value, 1e-300)

      res_row <- data.frame(
        "variable"         = var,
        "group1"           = g1,
        "group2"           = g2,
        "log2_fc"          = log2_fc,
        "statistic"        = unname(wilcox_res$statistic),
        "wald_z_statistic" = sign(log2_fc) * abs(qnorm(p_val_safe / 2)),
        "p-value"          = wilcox_res$p.value,
        "n_total"          = nrow(data_subset),
        "mean"             = mean(vals),
        "median"           = median(vals),
        "sd"               = sd(vals),
        "cv"               = sd(vals) / mean(vals) * 100,
        check.names = FALSE, stringsAsFactors = FALSE)
      res_row[[paste0("n_", g1)]]      <- length(g1_vals)
      res_row[[paste0("median_", g1)]] <- med1
      res_row[[paste0("iqr_", g1)]]    <- IQR(g1_vals)
      res_row[[paste0("n_", g2)]]      <- length(g2_vals)
      res_row[[paste0("median_", g2)]] <- med2
      res_row[[paste0("iqr_", g2)]]    <- IQR(g2_vals)
      if (paired) {
        res_row[["n_pairs"]]     <- length(g1_vals)
        res_row[["median_diff"]] <- median(g2_vals - g1_vals)
      }

      # optional logistic regression: odds of group 2 per SD (or unit) of the value;
      # warnings (e.g. separation) are recorded, not printed
      if (odds_ratio) {
        y <- as.integer(data_subset$group == g2)
        x <- if (scale_vals) as.vector(scale(vals)) else vals
        fit_warning <- NA_character_
        fit <- withCallingHandlers(
          tryCatch(stats::glm(y ~ x, family = stats::binomial), error = function(e) NULL),
          warning = function(w) {
            fit_warning <<- conditionMessage(w)
            invokeRestart("muffleWarning")
          })
        b <- se <- z <- p_or <- NA_real_
        if (!is.null(fit) && "x" %in% rownames(summary(fit)$coefficients)) {
          cf <- summary(fit)$coefficients["x", ]
          b <- cf[["Estimate"]]; se <- cf[["Std. Error"]]; z <- cf[["z value"]]; p_or <- cf[["Pr(>|z|)"]]
        }
        res_row[["coef"]]                    <- b
        res_row[["se(coef)"]]                <- se
        res_row[["Wald test statistic (z)"]] <- z
        res_row[["odds ratio (exp(coef))"]]  <- exp(b)
        res_row[["ci_lower"]]                <- exp(b - 1.96 * se)
        res_row[["ci_upper"]]                <- exp(b + 1.96 * se)
        res_row[["p-value (odds ratio)"]]    <- p_or
        res_row[["fit_warning"]]             <- fit_warning
      }
      results_list[[length(results_list) + 1]] <- res_row
    }
    setTxtProgressBar(pb, i)
  }
  close(pb)

  if (length(results_list) == 0) {
    message("No Wilcoxon tests successfully ran.")
    return(data.frame())
  }

  results_df <- data.table::rbindlist(results_list, use.names = TRUE, fill = TRUE)
  if (length(var_col) > 1) {
    results_df <- results_df %>%
      dplyr::rename(dummy_var = variable) %>%
      merge(unique_var_df, ., by = "dummy_var") %>%
      dplyr::select(-dummy_var)
  }

  adj_col <- if (p.adj.method == "fdr") "p_adjusted_fdr" else paste0("p_adjusted_", p.adj.method)
  sym_col <- if (p.adj.method == "fdr") "p_fdr_symbol" else paste0("p_", p.adj.method, "_symbol")
  scope <- if (is.null(p.adj.by)) "all" else "group"
  results_df <- adjust_p_values(results_df, p.adj.method, scope, p.adj.by, p_col = "p-value", adj_col = adj_col)
  if ("p-value (odds ratio)" %in% names(results_df)) {
    results_df <- adjust_p_values(results_df, p.adj.method, scope, p.adj.by, p_col = "p-value (odds ratio)",
                                  adj_col = paste(adj_col, "(odds ratio)")) %>%
      add_significance(p.col = paste(adj_col, "(odds ratio)"), output.col = paste(sym_col, "(odds ratio)"))
  }
  results_df <- results_df %>%
    add_significance(p.col = "p-value", output.col = "p_symbol") %>%
    add_significance(p.col = adj_col, output.col = sym_col) %>%
    dplyr::arrange(`p-value`) %>%
    as.data.frame()
  # order the variables by p-value (when there is one variable column)
  if ("variable" %in% names(results_df)) {
    results_df$variable <- factor(results_df$variable, levels = unique(results_df$variable))
  }

  if (!is.na(filename)) openxlsx::write.xlsx(results_df, filename)
  results_df
}

#' Fisher's exact tests between two groups for many categorical variables (long format)
#'
#' Categorical counterpart of uni_wilcox(), with the same group arguments. Per
#' variable: Fisher's exact test of category x group (Monte Carlo p-value with 1e5
#' replicates and a fixed seed only if the table is too large for the exact test; any other
#' error of the test stops the function), the number in group 2
#' per category, and for 2 categories the odds ratio of being in group 2 for
#' `category` vs. `baseline_group` (conditional MLE with 95\% CI). Every value is
#' treated as a category (also numbers, e.g. 0/1 coding). Small categories can be merged or
#' removed (min_within_group_obs). Variables need exactly 2 groups, at least 2 categories and
#' `min_obs` rows in each group. P-values are FDR-adjusted across all rows.
#'
#' With baseline_group = "one_vs_rest" each category is compared with all other categories
#' combined (one 2x2 Fisher's exact test and odds ratio per category), also for variables
#' with more than 2 categories. These tests overlap; use the default for one overall test
#' per variable.
#'
#' Example, association with MRD-negative CR at 1 month (odds ratio of CR):
#'   uni_binary_cat(clin_cat_long, var_col = "variable", val_col = "value",
#'                  group_col = "stringent response 1M", group_levels = c("NR", "CR"))
#' Example, the same per category vs. all other categories:
#'   uni_binary_cat(clin_cat_long, var_col = "variable", val_col = "value",
#'                  group_col = "stringent response 1M", group_levels = c("NR", "CR"),
#'                  baseline_group = "one_vs_rest")
#'
#' @param data long data.frame (one row per sample and variable)
#' @param var_col column(s) identifying the variable; several columns are combined
#'   (one test per unique combination)
#' @param val_col column with the category of the sample for that variable
#' @param group_col column with the two groups (factor order, or alphabetical
#'   order for character, defines group 1 and 2)
#' @param group_levels optional c(group 1, group 2): the two values of
#'   `group_col` to compare, in this order; rows with other values (e.g.
#'   "stop FU") are dropped. NULL = all values (variables with more than 2 groups
#'   are skipped)
#' @param baseline_group reference category for the odds ratio of a 2-category
#'   variable (default: the largest category), or "one_vs_rest": each category vs. all
#'   other categories combined
#' @param min_within_group_obs optional minimum number of rows per category;
#'   smaller categories are handled according to `small_group_action`
#' @param small_group_action "combine" = merge small categories into "Other"
#'   (dropped if still too small), "remove" = drop them
#' @param min_obs minimum number of observations in each group
#' @param p.adj.by column(s) of var_col (e.g. "target_day") to correct the p-values within: each
#'   value (e.g. each timepoint) is corrected on its own. NULL = over all rows.
#' @param filename optional .xlsx path to save the results
#' @return data.frame, one row per variable ("one_vs_rest": per variable and category, with
#'   baseline_group "All Other Groups"): variable (or the `var_col` columns), group1, group2,
#'   test, p-value, n_total, n_<group> for both groups, <group 2>_per_category
#'   (e.g. "yes: 12/20 (60\%); no: ..."), category and baseline_group, coef (log
#'   odds ratio), odds ratio (exp(coef)) of group 2, ci_lower, ci_upper (odds
#'   ratio only for 2 categories), p_adjusted_fdr, p_symbol and p_fdr_symbol;
#'   sorted by p-value. Empty data.frame if no test ran.
#' @export
uni_binary_cat <- function(data,
                           var_col,
                           val_col,
                           group_col,
                           group_levels = NULL,
                           baseline_group = NULL,
                           min_within_group_obs = NULL,
                           small_group_action = c("combine", "remove"),
                           min_obs = 3,
                           p.adj.by = NULL,
                           filename = NA) {
  if (!all(p.adj.by %in% var_col)) stop("p.adj.by must be one or more of the var_col columns.", call. = FALSE)

  small_group_action <- match.arg(small_group_action)
  one_vs_rest <- identical(baseline_group, "one_vs_rest")
  df <- as.data.frame(data)
  missing_cols <- setdiff(c(var_col, val_col, group_col), names(df))
  if (length(missing_cols) > 0) stop("Missing column(s): ", paste(missing_cols, collapse = ", "))

  # Handle var_col: can be a single column name or a vector of column names
  if (length(var_col) > 1) {
    unique_var_df <- unique(df[, var_col, drop = FALSE])
    unique_var_df$dummy_var <- seq_len(nrow(unique_var_df))
    df <- merge(df, unique_var_df)
    df$.variable <- df$dummy_var
  } else {
    df$.variable <- df[[var_col]]
  }
  df$.value <- df[[val_col]]
  df$.group <- df[[group_col]]

  # Keep only the two groups to compare, in the given order (as in uni_wilcox())
  if (!is.null(group_levels)) {
    if (length(group_levels) != 2) stop("`group_levels` must contain exactly 2 values: c(group 1, group 2).")
    other_groups <- !is.na(df$.group) & !as.character(df$.group) %in% group_levels
    if (any(other_groups)) {
      message(sum(other_groups), " row(s) with `", group_col, "` = ",
              paste(unique(as.character(df$.group[other_groups])), collapse = ", "), " excluded.")
    }
    df <- df[!other_groups, , drop = FALSE]
    df$.group <- factor(as.character(df$.group), levels = group_levels)
  }

  unique_vars <- unique(df$.variable)
  message("Running Fisher's exact tests for ", length(unique_vars), " variables...")
  results_list <- list()
  pb <- txtProgressBar(min = 0, max = max(1, length(unique_vars)), style = 3)

  for (i in seq_along(unique_vars)) {
    var <- unique_vars[i]
    data_subset <- df[df$.variable == var & !is.na(df$.value) & !is.na(df$.group), , drop = FALSE]
    data_subset$.value <- as.character(data_subset$.value)

    # Groups: factor without unused levels, so the first two levels are the groups present
    data_subset$.group <- droplevels(factor(data_subset$.group))
    lv_group <- levels(data_subset$.group)
    if (length(lv_group) != 2) {
      setTxtProgressBar(pb, i); next
    }
    g1 <- lv_group[1]
    g2 <- lv_group[2]

    # Handle small groups based on min_within_group_obs and small_group_action
    if (!is.null(min_within_group_obs)) {
      counts <- table(data_subset$.value)
      small_cats <- names(counts)[counts < min_within_group_obs]
      if (length(small_cats) > 0) {
        if (small_group_action == "combine") {
          data_subset$.value[data_subset$.value %in% small_cats] <- "Other"
          if (sum(data_subset$.value == "Other") < min_within_group_obs) {
            data_subset <- data_subset[data_subset$.value != "Other", , drop = FALSE]
          }
        } else {
          data_subset <- data_subset[!data_subset$.value %in% small_cats, , drop = FALSE]
        }
      }
    }

    in_g2 <- data_subset$.group == g2
    counts <- sort(table(data_subset$.value), decreasing = TRUE)
    if (length(counts) < 2 || sum(in_g2) < min_obs || sum(!in_g2) < min_obs) {
      setTxtProgressBar(pb, i); next
    }

    # Baseline group: all other categories, specified, or otherwise the largest category
    ref_level <- if (one_vs_rest) {
      "All Other Groups"
    } else if (!is.null(baseline_group) && baseline_group %in% names(counts)) {
      baseline_group
    } else {
      if (!is.null(baseline_group)) {
        warning("Specified baseline_group '", baseline_group, "' not available for variable '", var,
                "'. Defaulting baseline to: '", names(counts)[1], "'")
      }
      names(counts)[1]
    }

    # One test per variable, or with one_vs_rest one test per category
    for (target_cat in if (one_vs_rest) names(counts) else NA) {
      lv <- c(if (one_vs_rest) target_cat else setdiff(names(counts), ref_level),
              ref_level)  # baseline last: OR = category vs baseline
      values <- data_subset$.value
      if (one_vs_rest) values[values != target_cat] <- ref_level
      tab <- table(factor(values, levels = lv), factor(in_g2, levels = c(TRUE, FALSE)))

      fisher <- fisher_exact_or_simulated(tab, workspace = 2e7, B = 1e5, seed = 1)
      ft <- fisher$test
      test_name <- fisher$name

      two_cat <- length(lv) == 2
      or <- if (two_cat) unname(ft$estimate) else NA_real_

      res_row <- data.frame(
        "variable" = var,
        "group1"   = g1,
        "group2"   = g2,
        "test"     = test_name,
        "p-value"  = ft$p.value,
        "n_total"  = sum(tab),
        check.names = FALSE, stringsAsFactors = FALSE)
      res_row[[paste0("n_", g1)]] <- sum(tab[, "FALSE"])
      res_row[[paste0("n_", g2)]] <- sum(tab[, "TRUE"])
      res_row[[paste0(g2, "_per_category")]] <- paste0(lv, ": ", tab[, "TRUE"], "/", rowSums(tab), " (",
                                                       round(100 * tab[, "TRUE"] / rowSums(tab)), "%)", collapse = "; ")
      res_row <- cbind(res_row, data.frame(
        "category"               = if (two_cat) lv[1] else NA_character_,
        "baseline_group"         = ref_level,
        "coef"                   = log(or),
        "odds ratio (exp(coef))" = or,
        "ci_lower"               = if (two_cat) ft$conf.int[1] else NA_real_,
        "ci_upper"               = if (two_cat) ft$conf.int[2] else NA_real_,
        check.names = FALSE, stringsAsFactors = FALSE))

      results_list[[length(results_list) + 1]] <- res_row
    }
    setTxtProgressBar(pb, i)
  }
  close(pb)

  if (length(results_list) == 0) {
    message("No Fisher's exact tests successfully ran.")
    return(data.frame())
  }

  results_df <- data.table::rbindlist(results_list, use.names = TRUE, fill = TRUE)
  if (length(var_col) > 1) {
    results_df <- results_df %>%
      rename(dummy_var = variable)
    results_df <- merge(unique_var_df, results_df, by = "dummy_var")
    results_df <- results_df %>%
      select(-dummy_var)
  }

  results_df <- as.data.frame(results_df) %>%
    adjust_p_values("fdr", if (is.null(p.adj.by)) "all" else "group", p.adj.by,
                    p_col = "p-value", adj_col = "p_adjusted_fdr") %>%
    add_significance(p.col = "p-value", output.col = "p_symbol") %>%
    add_significance(p.col = "p_adjusted_fdr", output.col = "p_fdr_symbol") %>%
    arrange(`p-value`)
  if ("variable" %in% names(results_df)) {
    results_df <- results_df %>%
      mutate(variable = factor(variable, levels = unique(variable)))
  }

  if (!is.na(filename)) {
    openxlsx::write.xlsx(results_df, filename)
  }

  return(results_df)
}

#' One-way ANOVA with pairwise comparisons (classic or Welch)
#'
#' Per grouping_cols combination: an omnibus test over all levels of x_col (does any level
#' differ?) and pairwise comparisons (which levels differ?). Shared arguments are described in
#' \link{groupstats}.
#'   var.equal = TRUE  (default) classic one-way ANOVA (F-test); pairwise emmeans contrasts with
#'                     the pooled residual variance (the statistic of Tukey HSD / Dunnett).
#'   var.equal = FALSE Welch's ANOVA (no equal-variance assumption); pairwise Welch t-tests.
#' The pairwise p-values are corrected with p.adj.method / p.adj.scope (use "holm" for a strict
#' family-wise correction close to Tukey); the omnibus p-value (anova_p) is reported uncorrected
#' next to every pairwise row of its group.
#'
#' Assumption checks (warnings, plus flag columns in the output):
#'   homogeneity_ok Levene's test per group (only assumed when var.equal = TRUE).
#'   normality_ok   Shapiro-Wilk on the ANOVA model residuals per group.
#'
#' @param baseline  level of x_col to compare all others against (Dunnett-style); NULL = all
#'                  pairs. Only for var.equal = TRUE.
#' @param var.equal TRUE = classic ANOVA, FALSE = Welch's ANOVA (unequal variances).
#' @return one row per pairwise comparison: group1, group2, estimate, statistic, df, p, p.adj,
#'         p.adj.signif (classic: also se, conf.low, conf.high), and per group anova_F,
#'         anova_df1, anova_df2, anova_p, anova_method, plus the assumption flags.
#' @inheritParams shared_params
#' @export
calc_anova <- function(data,
                       x_col,
                       y_col,
                       grouping_cols = NULL,
                       p.adj.method = "fdr",
                       baseline = NULL,
                       var.equal = TRUE,
                       p.adj.scope = "all") { # "all" or "group", see adjust_p_values()

  x_name <- x_col; y_name <- y_col          # original names, restored in the output
  data <- rename_for_tests(data, x_col, y_col)
  x_col <- ".group"; y_col <- ".value"
  f_str <- .value ~ .group

  clean_data <- data %>%
    dplyr::filter(!is.na(.data[[y_col]]),
                  !is.na(.data[[x_col]])) %>%
    group_by(across(all_of(grouping_cols)))

  # Assumption Check 1: Levene's Test for Homogeneity of Variance (assumed by the classic ANOVA)
  var_check <- clean_data %>%
    levene_test(formula = f_str) %>%
    mutate(homogeneity_ok = p >= 0.05)

  if (var.equal && any(!var_check$homogeneity_ok, na.rm = TRUE)) {
    failed_groups <- var_check %>% dplyr::filter(!homogeneity_ok)
    warning(
      "ANOVA assumption violation: Equal variance test (Levene's) failed (p < 0.05) in groups:\n",
      paste(capture.output(print(failed_groups)), collapse = "\n"),
      "\nConsider calc_anova(var.equal = FALSE) (Welch's ANOVA) or calc_kruskal()."
    )
  }

  # Assumption Check 2: Normality of the ANOVA model residuals (y ~ x), per group
  norm_check <- clean_data %>%
    group_modify(~ {
      sp <- tryCatch(safe_shapiro_p(residuals(lm(f_str, data = .x))), error = function(e) NA_real_)
      tibble(shapiro_p = sp, normality_ok = sp >= 0.05)
    }) %>%
    ungroup()

  if (any(!norm_check$normality_ok, na.rm = TRUE)) {
    failed_groups <- norm_check %>% dplyr::filter(!normality_ok)
    warning(
      "ANOVA assumption violation: Residual normality test (Shapiro-Wilk) failed (p < 0.05) in groups:\n",
      paste(capture.output(print(failed_groups)), collapse = "\n")
    )
  }

  # omnibus test per group: classic F-test or Welch's ANOVA
  omnibus <- clean_data %>%
    group_modify(~ {
      ot <- tryCatch(stats::oneway.test(.value ~ .group, data = .x, var.equal = var.equal),
                     error = function(e) NULL)
      if (is.null(ot)) return(tibble(anova_F = NA_real_, anova_df1 = NA_real_, anova_df2 = NA_real_, anova_p = NA_real_))
      tibble(anova_F = unname(ot$statistic), anova_df1 = unname(ot$parameter[1]),
             anova_df2 = unname(ot$parameter[2]), anova_p = ot$p.value)
    }) %>%
    ungroup() %>%
    mutate(anova_method = if (var.equal) "one-way ANOVA" else "Welch's ANOVA")

  if (var.equal) {
    # contrasts from the one-way ANOVA model per group (pooled residual variance, as in
    # Tukey/Dunnett), all-pairwise or vs baseline; raw p-values corrected below
    stat_data <- fit_emmeans_contrasts(clean_data,
                                       fit_fun = function(df_sub) lm(f_str, data = df_sub),
                                       x_col = x_col,
                                       y_col = y_col,
                                       baseline = baseline)
  } else {
    if (!is.null(baseline)) stop("baseline is only supported for var.equal = TRUE.")
    stat_data <- clean_data %>%
      t_test(formula = f_str, var.equal = FALSE, p.adjust.method = "none", detailed = TRUE)
  }
  stat_data <- stat_data %>%
    adjust_p_values(p.adj.method, p.adj.scope, grouping_cols) %>%
    add_significance("p.adj")

  stat_data <- if (length(grouping_cols) > 0) {
    stat_data %>%
      left_join(omnibus, by = grouping_cols) %>%
      left_join(norm_check %>% select(all_of(grouping_cols), normality_ok), by = grouping_cols) %>%
      left_join(var_check %>% select(all_of(grouping_cols), homogeneity_ok), by = grouping_cols)
  } else {
    dplyr::bind_cols(stat_data, omnibus[rep(1, nrow(stat_data)), , drop = FALSE])
  }

  restore_test_names(stat_data, x_name, y_name)
}

#' Kruskal-Wallis test with Dunn's post-hoc comparisons (non-parametric alternative to calc_anova)
#'
#' Per grouping_cols combination: a Kruskal-Wallis test over all levels of x_col (does any level
#' differ?) and pairwise Dunn's tests on ranks (which levels differ?). The pairwise p-values are
#' corrected with p.adj.method / p.adj.scope; the Kruskal-Wallis p-value is reported uncorrected
#' (kw_p) next to every pairwise row of its group. Shared arguments are described in
#' \link{groupstats}.
#'
#' @param baseline level of x_col to compare all others against; NULL = all pairs.
#' @return one row per pairwise comparison: group1, group2, n1, n2, statistic, p, p.adj,
#'         p.adj.signif, and per group kw_statistic, kw_df, kw_p (Kruskal-Wallis).
#' @inheritParams shared_params
#' @export
calc_kruskal <- function(data,
                         x_col,
                         y_col,
                         grouping_cols = NULL,
                         p.adj.method = "fdr",
                         baseline = NULL,
                         p.adj.scope = "all") { # "all" or "group", see adjust_p_values()

  x_name <- x_col; y_name <- y_col          # original names, restored in the output
  data <- rename_for_tests(data, x_col, y_col)
  x_col <- ".group"; y_col <- ".value"
  f_str <- .value ~ .group

  clean_data <- data %>%
    dplyr::filter(!is.na(.data[[y_col]]),
                  !is.na(.data[[x_col]])) %>%
    group_by(across(all_of(grouping_cols)))

  # omnibus test per group
  kw <- clean_data %>%
    kruskal_test(formula = f_str) %>%
    dplyr::select(all_of(grouping_cols), kw_statistic = statistic, kw_df = df, kw_p = p)

  # pairwise Dunn's tests (all pairs, or every level vs baseline)
  stat_data <- clean_data %>%
    dunn_test(
      formula = f_str,
      ref.group = baseline,
      p.adjust.method = "none"       # correction is done below by the shared adjust_p_values()
    ) %>%
    adjust_p_values(p.adj.method, p.adj.scope, grouping_cols) %>%
    add_significance("p.adj")

  stat_data <- if (length(grouping_cols) > 0) {
    dplyr::left_join(stat_data, kw, by = grouping_cols)
  } else {
    dplyr::bind_cols(stat_data, kw[rep(1, nrow(stat_data)), , drop = FALSE])
  }
  restore_test_names(stat_data, x_name, y_name)
}

#' Friedman test with paired post-hoc comparisons (the same subjects at three or more levels)
#'
#' Non-parametric counterpart of a repeated-measures ANOVA, e.g. the same patients at several
#' time points. Per grouping_cols combination: the Friedman test over all levels of x_col and
#' pairwise Wilcoxon signed-rank tests. Only subjects measured at every level of x_col are used
#' (prepare_paired_data(): the others are left out with a warning; two values of a subject for
#' the same level stop the function). The pairwise p-values are corrected with
#' p.adj.method / p.adj.scope; the Friedman p-value (fr_p) is reported uncorrected next to every
#' pairwise row of its group. For unequal numbers of measurements per subject use calc_lmm().
#' Shared arguments are described in \link{groupstats}.
#'
#' @param id_col subject ID column (the blocks of the Friedman test).
#' @return one row per pairwise comparison: group1, group2, n1, n2, statistic, p, p.adj,
#'         p.adj.signif, and per group n_subjects, fr_statistic, fr_df, fr_p.
#' @examples
#' \dontrun{
#'   calc_friedman(cell_long, x_col = "timepoint", y_col = "value", id_col = "PMCID",
#'                 grouping_cols = "variable")
#' }
#' @inheritParams shared_params
#' @export
calc_friedman <- function(data,
                          x_col,
                          y_col,
                          id_col,
                          grouping_cols = NULL,
                          p.adj.method = "fdr",
                          p.adj.scope = "all") { # "all" or "group", see adjust_p_values()

  x_name <- x_col; y_name <- y_col          # original names, restored in the output
  data <- rename_for_tests(data, x_col, y_col)

  clean_data <- data %>%
    dplyr::filter(!is.na(.value), !is.na(.group), !is.na(.data[[id_col]])) %>%
    group_by(across(all_of(grouping_cols)))
  # subjects measured at every level, sorted by subject within each level (pairs by row order)
  clean_data <- prepare_paired_data(clean_data, x_col = ".group", id_col = id_col, grouping_cols = grouping_cols)

  # omnibus Friedman test per group
  friedman <- clean_data %>%
    group_modify(~ {
      ft <- tryCatch(stats::friedman.test(y = .x$.value, groups = factor(.x$.group),
                                          blocks = factor(.x[[id_col]])),
                     error = function(e) NULL)
      tibble(n_subjects   = length(unique(.x[[id_col]])),
             fr_statistic = if (is.null(ft)) NA_real_ else unname(ft$statistic),
             fr_df        = if (is.null(ft)) NA_real_ else unname(ft$parameter),
             fr_p         = if (is.null(ft)) NA_real_ else ft$p.value)
    }) %>%
    ungroup()

  # pairwise Wilcoxon signed-rank tests (rows are aligned by subject)
  stat_data <- clean_data %>%
    wilcox_test(formula = .value ~ .group, paired = TRUE, p.adjust.method = "none") %>%
    adjust_p_values(p.adj.method, p.adj.scope, grouping_cols) %>%
    add_significance("p.adj")

  stat_data <- if (length(grouping_cols) > 0) {
    dplyr::left_join(stat_data, friedman, by = grouping_cols)
  } else {
    dplyr::bind_cols(stat_data, friedman[rep(1, nrow(stat_data)), , drop = FALSE])
  }
  restore_test_names(stat_data, x_name, y_name)
}

#' Order the levels of x_col for a trend test
#'
#' @param x      vector of group labels.
#' @param x_order the levels in their natural order (e.g. lowest to highest disease load);
#'               NULL = the factor levels of x (an error for character x: the order must be given).
#' @return x as a factor with the levels in this order (other values become NA).
#' @noRd
order_levels <- function(x, x_order = NULL) {
  if (is.null(x_order)) {
    if (!is.factor(x)) stop("x_col is not a factor: give the order of its levels in x_order.")
    x_order <- levels(x)
  }
  missing <- setdiff(unique(as.character(x[!is.na(x)])), x_order)
  if (length(missing) > 0) stop("Values of x_col not in x_order: ", paste(missing, collapse = ", "))
  factor(as.character(x), levels = x_order)
}

#' Jonckheere-Terpstra trend test (continuous outcome over ordered groups)
#'
#' Tests whether y_col rises or falls with the order of the levels of x_col (e.g. disease load
#' 0 -> 0-5 -> 5-25 -> >=25 pct), as one test instead of all pairwise comparisons; more powerful
#' than calc_kruskal() when the question is about a trend. Uses
#' DescTools::JonckheereTerpstraTest() (normal approximation). Shared arguments are described
#' in \link{groupstats}.
#'
#' @param x_order     levels of x_col in their natural order (required unless x_col is a factor
#'                    with the levels in that order).
#' @param alternative "two.sided" (default), "increasing" or "decreasing".
#' @return one row per group: n, levels (the order used), statistic (JT), trend (direction of
#'         the observed association: Spearman rho of y with the level rank), p, p.adj,
#'         p.adj.signif.
#' @inheritParams shared_params
#' @export
calc_jonckheere <- function(data,
                            x_col,
                            y_col,
                            x_order = NULL,
                            grouping_cols = NULL,
                            alternative = c("two.sided", "increasing", "decreasing"),
                            p.adj.method = "fdr",
                            p.adj.scope = "all") { # "all" or "group", see adjust_p_values()

  alternative <- match.arg(alternative)
  y_name <- y_col
  data <- rename_for_tests(data, x_col, y_col)
  data$.group <- order_levels(data$.group, x_order)
  data %>%
    dplyr::filter(!is.na(.value), !is.na(.group)) %>%
    group_by(across(all_of(grouping_cols))) %>%
    group_modify(~ {
      g <- droplevels(.x$.group)
      jt <- if (nlevels(g) < 2) NULL else
        tryCatch(suppressWarnings(DescTools::JonckheereTerpstraTest(.x$.value, g, alternative = alternative)),
                 error = function(e) NULL)
      rho <- suppressWarnings(stats::cor(.x$.value, as.integer(g), method = "spearman"))
      tibble(.y. = y_name, n = nrow(.x), levels = paste(levels(g), collapse = " < "),
             statistic = if (is.null(jt)) NA_real_ else unname(jt$statistic),
             trend = if (is.na(rho)) NA_character_ else if (rho > 0) "increasing" else "decreasing",
             p = if (is.null(jt)) NA_real_ else jt$p.value)
    }) %>%
    ungroup() %>%
    adjust_p_values(p.adj.method, p.adj.scope, grouping_cols) %>%
    add_significance("p.adj")
}

#' Cochran-Armitage trend test (binary outcome over ordered groups)
#'
#' Tests whether the proportion of y_col == event rises or falls with the order of the levels of
#' x_col (stats::prop.trend.test, scores 1, 2, 3, ...). Categorical counterpart of
#' calc_jonckheere(); each row must be an independent observation (e.g. one row per patient).
#' Shared arguments are described in \link{groupstats}.
#'
#' @param event   value of y_col that counts as the event (e.g. "pos", "CR", TRUE).
#' @param x_order levels of x_col in their natural order (required unless x_col is a factor
#'                with the levels in that order).
#' @return one row per group: n, levels, proportion_per_level (e.g. "0 pct: 3/10 (30\%); ..."),
#'         trend (direction of the observed proportions), statistic (chi-square), df, p, p.adj,
#'         p.adj.signif.
#' @inheritParams shared_params
#' @export
calc_prop_trend <- function(data,
                            x_col,
                            y_col,
                            event,
                            x_order = NULL,
                            grouping_cols = NULL,
                            p.adj.method = "fdr",
                            p.adj.scope = "all") { # "all" or "group", see adjust_p_values()

  y_name <- y_col
  data <- rename_for_tests(data, x_col, y_col)
  data$.group <- order_levels(data$.group, x_order)
  data %>%
    dplyr::filter(!is.na(.value), !is.na(.group)) %>%
    group_by(across(all_of(grouping_cols))) %>%
    group_modify(~ {
      g <- droplevels(.x$.group)
      events <- tapply(.x$.value == event, g, sum)
      totals <- tapply(.x$.value, g, length)
      pt <- if (nlevels(g) < 2) NULL else
        tryCatch(suppressWarnings(stats::prop.trend.test(events, totals, score = seq_along(events))),
                 error = function(e) NULL)
      rho <- suppressWarnings(stats::cor(events / totals, seq_along(events), method = "spearman"))
      tibble(.y. = y_name, n = sum(totals), levels = paste(levels(g), collapse = " < "),
             proportion_per_level = paste0(names(events), ": ", events, "/", totals, " (",
                                           round(100 * events / totals), "%)", collapse = "; "),
             trend = if (is.na(rho)) NA_character_ else if (rho > 0) "increasing" else "decreasing",
             statistic = if (is.null(pt)) NA_real_ else unname(pt$statistic),
             df = if (is.null(pt)) NA_real_ else unname(pt$parameter),
             p = if (is.null(pt)) NA_real_ else pt$p.value)
    }) %>%
    ungroup() %>%
    adjust_p_values(p.adj.method, p.adj.scope, grouping_cols) %>%
    add_significance("p.adj")
}

#' McNemar's test: a binary outcome in the same subjects at two levels of x_col
#'
#' E.g. a marker positive/negative in the same patient at diagnosis and at relapse. Only
#' subjects with a value at both levels are used (prepare_paired_data()). Tests whether changes
#' in one direction (b: y1 = level A, y2 = level B) are more frequent than in the other
#' (c: y1 = B, y2 = A). exact = TRUE (default) uses the exact binomial test on the discordant
#' pairs, appropriate for small numbers; FALSE the chi-square version (mcnemar.test).
#' Shared arguments are described in \link{groupstats}.
#'
#' @param id_col  subject ID column.
#' @param x_order the two levels of x_col in order (first, second); NULL = factor levels or
#'                alphabetical order.
#' @param exact   TRUE = exact binomial test, FALSE = chi-square McNemar test.
#' @return one row per group: group1, group2 (the two levels of x_col), n_pairs, the 2x2 counts
#'         as text (e.g. "pos->pos: 10; pos->neg: 4; neg->pos: 1; neg->neg: 5"), n_discordant,
#'         p, p.adj, p.adj.signif.
#' @inheritParams shared_params
#' @export
calc_mcnemar <- function(data,
                         x_col,
                         y_col,
                         id_col,
                         x_order = NULL,
                         grouping_cols = NULL,
                         exact = TRUE,
                         p.adj.method = "fdr",
                         p.adj.scope = "all") { # "all" or "group", see adjust_p_values()

  y_name <- y_col
  data <- rename_for_tests(data, x_col, y_col)
  if (!is.null(x_order)) {
    data <- dplyr::filter(data, .group %in% x_order)
    data$.group <- factor(as.character(data$.group), levels = x_order)
  }
  data <- dplyr::filter(data, !is.na(.value), !is.na(.group), !is.na(.data[[id_col]]))
  x_levels <- if (is.factor(data$.group)) levels(droplevels(data$.group)) else sort(unique(as.character(data$.group)))
  if (length(x_levels) != 2) stop("x_col must have exactly two levels (use x_order to choose them).")
  y_levels <- sort(unique(as.character(data$.value)))
  if (length(y_levels) != 2) stop("y_col must have exactly two values (e.g. pos / neg).")

  paired <- prepare_paired_data(group_by(data, across(all_of(grouping_cols))),
                                x_col = ".group", id_col = id_col, grouping_cols = grouping_cols)
  paired %>%
    group_modify(~ {
      first  <- .x[as.character(.x$.group) == x_levels[1], , drop = FALSE]
      second <- .x[as.character(.x$.group) == x_levels[2], , drop = FALSE]
      second <- second[match(first[[id_col]], second[[id_col]]), , drop = FALSE]
      tab <- table(factor(as.character(first$.value), levels = y_levels),
                   factor(as.character(second$.value), levels = y_levels))
      b <- tab[1, 2]; c <- tab[2, 1]
      p <- if (b + c == 0) 1 else if (exact) stats::binom.test(b, b + c)$p.value else
        suppressWarnings(stats::mcnemar.test(tab)$p.value)
      tibble(.y. = y_name, group1 = x_levels[1], group2 = x_levels[2], n_pairs = nrow(first),
             counts = paste0(c(outer(y_levels, y_levels, paste, sep = "->")), ": ", c(tab),
                             collapse = "; "),
             n_discordant = b + c,
             test = if (exact) "McNemar (exact binomial)" else "McNemar (chi-square)",
             p = p)
    }) %>%
    ungroup() %>%
    adjust_p_values(p.adj.method, p.adj.scope, grouping_cols) %>%
    add_significance("p.adj")
}

#' Fit one model per group and compare the levels of x_col (used by calc_anova/lmm/glmm)
#'
#' Fits a model (lm / lmer / glmer, via fit_fun) separately for every group of clean_data and
#' compares the levels of x_col with emmeans contrasts on that group's own model. emmeans is
#' called directly rather than through rstatix::emmeans_test, which fails on glmer models.
#' A group whose model fails is skipped with a warning instead of stopping the whole run.
#'
#' @param clean_data data without missing values, grouped by grouping_cols (if any).
#' @param fit_fun    function(df) returning a fitted model for one group.
#' @param x_col      grouping column whose levels are compared.
#' @param y_col      outcome column (only stored in the .y. output column).
#' @param baseline   level compared against all others (becomes group1); NULL = all pairs.
#' @return one row per comparison with estimate = group1 - group2 (on the link scale for GLMMs,
#'         e.g. a log ratio for poisson()), se, conf.low, conf.high, df (Inf for GLMMs: z-tests),
#'         statistic and the raw p. Correct p with adjust_p_values().
#' @noRd
fit_emmeans_contrasts <- function(clean_data, fit_fun, x_col, y_col, baseline) {
  fit_and_test <- function(df_sub, group_key = NULL) {
    tryCatch({
      fit <- fit_fun(df_sub)
      emm <- emmeans::emmeans(fit, specs = x_col)
      lvls <- as.character(emm@levels[[x_col]])

      if (is.null(baseline)) {
        pairs_idx <- utils::combn(seq_along(lvls), 2, simplify = FALSE)
      } else {
        if (!baseline %in% lvls) stop("baseline '", baseline, "' is not a level of ", x_col)
        ref_i <- match(baseline, lvls)
        pairs_idx <- lapply(setdiff(seq_along(lvls), ref_i), function(j) c(ref_i, j))
      }

      # Explicit contrast vectors, so group1/group2 never have to be parsed from contrast labels
      contrast_list <- lapply(pairs_idx, function(p) { v <- numeric(length(lvls)); v[p[1]] <- 1; v[p[2]] <- -1; v })
      names(contrast_list) <- paste0("c", seq_along(contrast_list))

      s <- as.data.frame(summary(emmeans::contrast(emm, method = contrast_list),
                                 infer = c(TRUE, TRUE), adjust = "none"))
      ci_low  <- intersect(c("lower.CL", "asymp.LCL"), names(s))[1]
      ci_high <- intersect(c("upper.CL", "asymp.UCL"), names(s))[1]
      stat    <- intersect(c("t.ratio", "z.ratio"), names(s))[1]

      tibble(
        term      = x_col,
        .y.       = y_col,
        group1    = lvls[vapply(pairs_idx, `[`, integer(1), 1)],
        group2    = lvls[vapply(pairs_idx, `[`, integer(1), 2)],
        estimate  = s$estimate,
        se        = s$SE,
        conf.low  = s[[ci_low]],
        conf.high = s[[ci_high]],
        df        = s$df,
        statistic = s[[stat]],
        p         = s$p.value
      )
    }, error = function(e) {
      label <- if (is.null(group_key) || ncol(group_key) == 0) "all data" else
        paste(names(group_key), unlist(group_key), sep = " = ", collapse = ", ")
      warning("Model failed for ", label, ": ", conditionMessage(e), ". Group skipped.")
      NULL
    })
  }

  if (dplyr::is_grouped_df(clean_data)) {
    clean_data %>%
      group_modify(~ { res <- fit_and_test(.x, .y); if (is.null(res)) tibble() else res }) %>%
      ungroup()
  } else {
    fit_and_test(clean_data)
  }
}

#' Linear mixed model comparison (repeated measures per subject)
#'
#' Fits y_col ~ x_col + confounders + (1 | id_col) separately per grouping_cols combination and
#' compares the levels of x_col with emmeans (Kenward-Roger degrees of freedom, via pbkrtest,
#' a dependency of this package). Use this when subjects contribute several observations per population, e.g.
#' multiple time points per patient. With one observation per subject use calc_anova/calc_ttest.
#' Shared arguments are described in \link{groupstats}.
#'
#' Assumption check: Shapiro-Wilk on the model residuals per group (warning + normality_ok).
#' Consider transforming proportions first (lgt_transform() or CLR_transform()).
#'
#' @param id_col      subject ID column (random intercept).
#' @param confounders optional vector of column names added as fixed effects.
#' @param baseline    level of x_col to compare all others against; NULL = all pairs.
#' @return one row per comparison: group1, group2, estimate (group1 - group2), se, conf.low,
#'         conf.high, df, statistic, p, p.adj, p.adj.signif, normality_ok.
#' @inheritParams shared_params
#' @export
calc_lmm <- function(data,
                     x_col,
                     y_col,
                     id_col,
                     grouping_cols = NULL,
                     confounders = NULL,    # vector of column names added as fixed effects
                     baseline = NULL,       # level compared against all others
                     p.adj.method = "fdr",
                     p.adj.scope = "all") { # "all" or "group", see adjust_p_values()

  # Dynamically build fixed effects formula including any confounders
  fixed_vars <- paste(c(x_col, confounders), collapse = " + ")
  lmer_f     <- as.formula(paste0(y_col, " ~ ", fixed_vars, " + (1 | ", id_col, ")"))

  # Ensure all required variables (including confounders) are free of NAs
  required_vars <- unique(c(y_col, x_col, id_col, grouping_cols, confounders))
  
  clean_data <- data %>%
    dplyr::filter(if_all(all_of(required_vars), ~ !is.na(.x))) %>% # Fixed across() to if_all()
    group_by(across(all_of(grouping_cols))) %>%
    dplyr::filter(n_distinct(.data[[x_col]]) >= 2)
  
  # Diagnostic: Model Residual Normality
  norm_violations <- clean_data %>%
    group_modify(~ {
      df_sub <- .x
      tryCatch({
        fit <- lmer(lmer_f, data = df_sub)
        resids <- residuals(fit)
        shapiro_p <- shapiro.test(resids)$p.value
        tibble(shapiro_p = shapiro_p, normality_ok = shapiro_p >= 0.05)
      }, error = function(e) {
        tibble(shapiro_p = NA_real_, normality_ok = NA)
      })
    }) %>%
    ungroup()
  
  if (any(!norm_violations$normality_ok, na.rm = TRUE)) {
    failed_groups <- norm_violations %>% dplyr::filter(!normality_ok)
    warning(
      "LMM assumption violation: Model residuals deviate significantly from normal distribution (p < 0.05) in groups:\n",
      paste(capture.output(print(failed_groups)), collapse = "\n"),
      "\nConsider using log or CLR transformation on continuous y values."
    )
  }
  
  # Fit a separate model per group (e.g. per population) and test within it.
  stat_data <- fit_emmeans_contrasts(clean_data,
                                     fit_fun = function(df_sub) lmer(lmer_f, data = df_sub),
                                     x_col = x_col,
                                     y_col = y_col,
                                     baseline = baseline) %>%
    adjust_p_values(p.adj.method, p.adj.scope, grouping_cols) %>%
    add_significance("p.adj")
  
  # Safely attach diagnostic boolean flags via left_join
  if (!is.null(grouping_cols)) {
    stat_data <- stat_data %>%
      left_join(
        norm_violations %>% select(all_of(grouping_cols), normality_ok), 
        by = grouping_cols
      )
  }
  
  return(stat_data)
}

#' Generalised linear mixed model comparison (e.g. cell counts)
#'
#' As calc_lmm, but fits glmer() with the given family, e.g. poisson() for counts. Estimates
#' are on the link scale (log ratio for poisson) and tests are z-tests (df = Inf).
#' binomial() needs counts (cbind(pos, neg)) or proportions plus weights, which this function
#' does not support; use calc_lmm on logit-transformed proportions instead.
#' Shared arguments are described in \link{groupstats}.
#'
#' @param id_col      subject ID column (random intercept).
#' @param confounders optional vector of column names added as fixed effects.
#' @param baseline    level of x_col to compare all others against; NULL = all pairs.
#' @param family      model family, e.g. poisson(link = "log"), Gamma(link = "log").
#' @return one row per comparison: group1, group2, estimate, se, conf.low, conf.high, df,
#'         statistic, p, p.adj, p.adj.signif.
#' @inheritParams shared_params
#' @export
calc_glmm <- function(data,
                      x_col,
                      y_col,
                      id_col,
                      grouping_cols = NULL,
                      confounders = NULL,
                      baseline = NULL,
                      family = gaussian(),   # e.g., poisson(link="log"), Gamma(link="log"), binomial()
                      p.adj.method = "fdr",
                      p.adj.scope = "all") { # "all" or "group", see adjust_p_values()

  # Dynamically build fixed effects formula including any confounders
  fixed_vars <- paste(c(x_col, confounders), collapse = " + ")
  glmer_f   <- as.formula(paste0(y_col, " ~ ", fixed_vars, " + (1 | ", id_col, ")"))

  # Ensure all required variables are free of NAs
  required_vars <- unique(c(y_col, x_col, id_col, grouping_cols, confounders))
  
  clean_data <- data %>%
    dplyr::filter(if_all(all_of(required_vars), ~ !is.na(.x))) %>%
    group_by(across(all_of(grouping_cols))) %>%
    dplyr::filter(n_distinct(.data[[x_col]]) >= 2)
  
  # Fit a separate GLMM per group (e.g. per population) and test within it.
  stat_data <- fit_emmeans_contrasts(clean_data,
                                     fit_fun = function(df_sub) glmer(glmer_f, data = df_sub, family = family),
                                     x_col = x_col,
                                     y_col = y_col,
                                     baseline = baseline) %>%
    adjust_p_values(p.adj.method, p.adj.scope, grouping_cols) %>%
    add_significance("p.adj")
  
  return(stat_data)
}

#' Correlation between two numeric columns
#'
#' Correlation test between x_col and y_col (both numeric here), separately per grouping_cols
#' combination, on the rows where both values are present. A group with fewer than \code{min_obs}
#' complete pairs is not tested but kept in the result with its n (cor and p NA), so the table
#' lists every group; its p-value is left out of the correction. Shared arguments are described
#' in \link{groupstats}.
#'
#' @param method  "spearman" (default, rank-based) or "pearson".
#' @param min_obs minimum number of complete pairs to test (at least 3).
#' @seealso \code{\link{plot_correlation}} to plot the data with these results.
#' @return one row per group: var1, var2, n, cor (not rounded), statistic, p, method, for Pearson
#'         also conf.low and conf.high (95\% CI), then p.adj and p.adj.signif.
#' @examples
#' d <- data.frame(pop = rep(c("A", "B"), each = 8), x = 1:16, y = c(1:8, 8:1) + rnorm(16, sd = 0.1))
#' calc_correlation(d, x_col = "x", y_col = "y", grouping_cols = "pop")
#' @inheritParams shared_params
#' @export
calc_correlation <- function(data,
                             x_col,
                             y_col,
                             grouping_cols = NULL,
                             method = "spearman", # "pearson" or "spearman"
                             min_obs = 3,
                             p.adj.method = "fdr",
                             p.adj.scope = "all") { # "all" or "group", see adjust_p_values()
  method <- match.arg(method, c("spearman", "pearson"))
  if (min_obs < 3) stop("calc_correlation: min_obs must be at least 3.", call. = FALSE)
  missing_cols <- setdiff(c(x_col, y_col, grouping_cols), names(data))
  if (length(missing_cols) > 0) stop("data has no column(s): ", paste(missing_cols, collapse = ", "), call. = FALSE)
  data <- as.data.frame(data)
  data <- data[!is.na(data[[x_col]]) & !is.na(data[[y_col]]), , drop = FALSE]
  if (nrow(data) == 0) stop("No rows with a value for both ", x_col, " and ", y_col, ".", call. = FALSE)

  groups <- if (length(grouping_cols) > 0) split(data, data[grouping_cols], drop = TRUE, sep = "\r") else list(data)
  stat_data <- dplyr::bind_rows(lapply(groups, function(d) {
    row <- data.frame(var1 = x_col, var2 = y_col, n = nrow(d), cor = NA_real_, statistic = NA_real_,
                      p = NA_real_, method = if (method == "spearman") "Spearman" else "Pearson")
    if (method == "pearson") row[c("conf.low", "conf.high")] <- NA_real_
    if (nrow(d) >= min_obs) {
      ct <- stats::cor.test(d[[x_col]], d[[y_col]], method = method)
      row$cor <- unname(ct$estimate)
      row$statistic <- unname(ct$statistic)
      row$p <- ct$p.value
      if (method == "pearson" && !is.null(ct$conf.int)) row[c("conf.low", "conf.high")] <- as.list(ct$conf.int)
    }
    if (length(grouping_cols) > 0) row <- cbind(d[1, grouping_cols, drop = FALSE], row, row.names = NULL)
    row
  }))

  tibble::as_tibble(stat_data) %>%
    adjust_p_values(p.adj.method, p.adj.scope, grouping_cols) %>%
    add_significance("p.adj")
}

#' Correlation matrix as a table: every pair of variables, with p-values
#'
#' Correlates every column of x with every other column of x (y = NULL: a square matrix, each
#' pair tested once) or every column of x with every column of y (e.g. pathways x cell types).
#' Each pair uses the rows where both values are present. The p-values are corrected over all
#' pairs tested. Use plot_correlation_heatmap() or any other plot on
#' the result.
#'
#' @param x            data frame or matrix with numeric columns (one row per sample/patient).
#' @param y            optional second data frame or matrix with the same rows as x.
#' @param method       "spearman" (default) or "pearson".
#' @param p.adj.method method passed to p.adjust() over all pairs (default "fdr").
#' @param min_obs      minimum number of complete pairs to test.
#' @return data.frame, one row per pair: var1, var2, r, n, p, p.adj, p.adj.signif. For a square
#'         matrix (y = NULL) both orders (a, b) and (b, a) are returned, with the same values, so
#'         the table can be pivoted to a full matrix; the diagonal is left out.
#' @export
calc_cor_matrix <- function(x, y = NULL, method = "spearman", p.adj.method = "fdr", min_obs = 4) {
  x <- as.data.frame(x)
  square <- is.null(y)
  y <- if (square) x else as.data.frame(y)
  if (nrow(x) != nrow(y)) stop("x and y must have the same rows.")

  pairs <- expand.grid(var1 = names(x), var2 = names(y), stringsAsFactors = FALSE)
  if (square) pairs <- pairs[match(pairs$var1, names(x)) < match(pairs$var2, names(x)), ]   # each pair once

  res <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) {
    a <- x[[pairs$var1[i]]]; b <- y[[pairs$var2[i]]]
    ok <- !is.na(a) & !is.na(b)
    ct <- if (sum(ok) >= min_obs) {
      tryCatch(suppressWarnings(stats::cor.test(a[ok], b[ok], method = method, exact = FALSE)),
               error = function(e) NULL)
    }
    data.frame(var1 = pairs$var1[i], var2 = pairs$var2[i], n = sum(ok),
               r = if (is.null(ct)) NA_real_ else unname(ct$estimate),
               p = if (is.null(ct)) NA_real_ else ct$p.value)
  }))
  res$p.adj <- p.adjust(res$p, method = p.adj.method)
  res <- add_significance(res, p.col = "p.adj", output.col = "p.adj.signif")
  if (square) {
    res <- rbind(res, transform(res, var1 = var2, var2 = var1))
  }
  as.data.frame(res)[, c("var1", "var2", "r", "n", "p", "p.adj", "p.adj.signif")]
}

#' Chi-square test of independence between two categorical columns
#'
#' Each row of `data` must be an independent observation, e.g. one row per patient.
#' Do NOT use it on single cells (e.g. cell state High/Low vs patient group): cells from the same
#' patient are not independent, so with thousands of cells per sample almost any difference
#' becomes "significant" (pseudoreplication). For per-cell states, summarise per sample first
#' (count or proportion of High cells per patient) and compare samples, e.g. with uni_wilcox()
#' on the proportions, or calc_ttest()/calc_lmm() on logit-transformed proportions
#' (lgt_transform()).
#'
#' @param data             data frame with one row per independent observation.
#' @param x_col,y_col      the two categorical columns.
#' @param grouping_cols    optional columns to run the test separately for.
#' @param simulate.p.value TRUE for a Monte Carlo p-value (small expected counts).
#' @param p.adj.method,p.adj.scope multiple-testing correction, see \link{groupstats}.
#' @return one row per group: n, statistic, df, p, p.adj, p.adj.signif.
#' @export
calc_chisq <- function(data,
                       x_col, 
                       y_col,        # Categorical outcome column (e.g., cell state: High vs Low)
                       grouping_cols = NULL,
                       simulate.p.value = FALSE,
                       p.adj.method = "fdr",
                       p.adj.scope = "all") { # "all" or "group", see adjust_p_values()
  
  if (!is.null(grouping_cols)) {
    stat_data <- data %>%
      group_by(across(all_of(grouping_cols))) %>%
      doo(~ chisq_test(.x, vars = c(x_col, y_col), simulate.p.value = simulate.p.value)) %>%
      ungroup()
  } else {
    stat_data <- data %>%
      chisq_test(vars = c(x_col, y_col), simulate.p.value = simulate.p.value)
  }
  
  stat_data <- stat_data %>%
    adjust_p_values(p.adj.method, p.adj.scope, grouping_cols) %>%
    add_significance("p.adj")
  
  return(stat_data)
}

#' Fisher's exact test between two categorical columns, for tables of any size
#'
#' Per grouping_cols combination: Fisher's exact test of x_col by y_col (e.g. cluster by sample
#' type). Each row of `data` must be an independent observation, e.g. one row per patient or
#' sample (see \code{\link{calc_chisq}} on pseudoreplication). Rows with a missing x_col or y_col
#' are left out. Better than \code{calc_chisq} for small counts.
#'
#' The exact p-value is used whenever it can be computed. Only for a large table whose exact test
#' does not fit in \code{workspace} (stats::fisher.test reports a FEXACT / LDKEY / LDSTP error) is
#' the p-value simulated (Monte Carlo, \code{B} tables), with \code{seed}, so it is the same on every
#' run; the random number state of the session is restored afterwards. The \code{test} column says
#' which one was used. Any other error stops the function.
#'
#' @param data          data frame with one row per independent observation.
#' @param x_col,y_col   the two categorical columns.
#' @param grouping_cols optional columns to run the test separately for.
#' @param workspace     workspace of the exact test (stats::fisher.test).
#' @param B             number of simulated tables when the exact test does not fit in workspace.
#' @param seed          random seed of the simulated p-value.
#' @param p.adj.method,p.adj.scope multiple-testing correction, see \link{groupstats}.
#' @return one row per group: n, n_x_levels, n_y_levels, test ("Fisher's exact" or
#'         "Fisher's exact (Monte Carlo p)"), p, and for a 2 x 2 table the odds ratio with its 95\%
#'         confidence interval (odds_ratio, conf.low, conf.high: the odds of the first level of y_col
#'         in the first level of x_col relative to the second level of x_col, as stats::fisher.test
#'         reports them for table(x_col, y_col); NA for larger tables), p.adj and p.adj.signif.
#'         Stops when x_col or y_col has fewer than 2 levels in a group.
#' @examples
#' d <- data.frame(cluster = rep(c("1", "2", "3"), each = 10),
#'                 sample_type = rep(c("PB", "BM", "BM", "PB", "BM"), 6))
#' calc_fisher(d, x_col = "cluster", y_col = "sample_type")
#' @export
calc_fisher <- function(data,
                        x_col,
                        y_col,
                        grouping_cols = NULL,
                        workspace = 2e7,
                        B = 1e5,
                        seed = 1,
                        p.adj.method = "fdr",
                        p.adj.scope = "all") { # "all" or "group", see adjust_p_values()
  missing_cols <- setdiff(c(x_col, y_col, grouping_cols), names(data))
  if (length(missing_cols) > 0) stop("data has no column(s): ", paste(missing_cols, collapse = ", "), call. = FALSE)
  data <- as.data.frame(data)
  data <- data[!is.na(data[[x_col]]) & !is.na(data[[y_col]]), , drop = FALSE]
  if (nrow(data) == 0) stop("No rows with a value for both ", x_col, " and ", y_col, ".", call. = FALSE)

  groups <- if (length(grouping_cols) > 0) split(data, data[grouping_cols], drop = TRUE, sep = "\r") else list(data)
  stat_data <- dplyr::bind_rows(lapply(groups, function(d) {
    tab <- table(droplevels(as.factor(d[[x_col]])), droplevels(as.factor(d[[y_col]])))
    where <- if (length(grouping_cols) > 0) paste0(" in group ", paste(d[1, grouping_cols], collapse = " / ")) else ""
    if (nrow(tab) < 2 || ncol(tab) < 2) {
      stop("calc_fisher: ", x_col, " and ", y_col, " need at least 2 levels each", where, ".", call. = FALSE)
    }
    fisher <- fisher_exact_or_simulated(tab, workspace = workspace, B = B, seed = seed)
    ft <- fisher$test
    test <- fisher$name
    two_by_two <- all(dim(tab) == 2)
    row <- data.frame(n = sum(tab), n_x_levels = nrow(tab), n_y_levels = ncol(tab), test = test, p = ft$p.value,
                      odds_ratio = if (two_by_two) unname(ft$estimate) else NA_real_,
                      conf.low = if (two_by_two) ft$conf.int[1] else NA_real_,
                      conf.high = if (two_by_two) ft$conf.int[2] else NA_real_)
    if (length(grouping_cols) > 0) row <- cbind(d[1, grouping_cols, drop = FALSE], row, row.names = NULL)
    row
  }))

  tibble::as_tibble(stat_data) %>%
    adjust_p_values(p.adj.method, p.adj.scope, grouping_cols) %>%
    add_significance("p.adj")
}

#' Fisher's exact test, simulated only when the exact test does not fit in workspace
#'
#' The exact test first; only a FEXACT / LDKEY / LDSTP error (the table is too large for
#' workspace) gives a Monte Carlo p-value with B tables and a fixed seed. Any other error stops.
#' @return list(test = the htest object, name = "Fisher's exact" or "Fisher's exact (Monte Carlo p)")
#' @noRd
fisher_exact_or_simulated <- function(tab, workspace, B, seed) {
  ft <- tryCatch(stats::fisher.test(tab, workspace = workspace), error = function(e) {
    if (!grepl("FEXACT|LDKEY|LDSTP", conditionMessage(e))) stop(e)
    NULL
  })
  if (!is.null(ft)) return(list(test = ft, name = "Fisher's exact"))
  list(test = with_seed(seed, stats::fisher.test(tab, simulate.p.value = TRUE, B = B)),
       name = "Fisher's exact (Monte Carlo p)")
}

#' Evaluate an expression with a fixed random seed and restore the session's random state
#' @noRd
with_seed <- function(seed, expr) {
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (had_seed) assign(".Random.seed", old_seed, envir = globalenv())
          else rm(".Random.seed", envir = globalenv()))
  set.seed(seed)
  expr
}
