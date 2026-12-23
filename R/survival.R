# Survival analysis: univariable Cox regression, log-rank and Gray's tests for many
# variables in long format (competing risks: cause-specific Cox or Fine-Gray), a
# confounding check and follow-up metrics. Moved from the CAR T-cell PhD analysis
# pipeline (groupstats 0.10.0). The Kaplan-Meier and cumulative incidence plots are in
# survival_plots.R.

#' Stop when a suggested package is not installed
#'
#' @param pkgs package name(s)
#' @param what what needs them (for the message)
#' @noRd
check_suggested <- function(pkgs, what) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    stop(what, " needs the package(s) ", paste(missing, collapse = ", "),
         "; install them with install.packages().", call. = FALSE)
  }
}

#' Translate event_of_interest into a value comparable with the status column
#'
#' For a factor (or character) status the first level is censoring, and
#' event_of_interest is either a level name or the position among the event levels
#' (1 = first level after censoring). For a numeric status it is the event code
#' and is returned unchanged. Stops if the event is not an event level.
#'
#' @param status competing-risk status column (factor/character, censoring first,
#'   or numeric event codes)
#' @param event_of_interest event level name (e.g. "relapse") or position
#'   among the event levels (1 = first event level)
#' @return the event level name (or the numeric code for a numeric status)
#' @export
resolve_event_of_interest <- function(status, event_of_interest) {
  if (!(is.factor(status) || is.character(status))) {
    return(event_of_interest)
  }
  # levels(status) keeps unused levels, so positions match the factor definition
  event_levels <- (if (is.factor(status)) levels(status) else levels(factor(status)))[-1]
  event_level <- if (is.character(event_of_interest)) {
    event_of_interest
  } else {
    event_levels[event_of_interest]
  }
  if (length(event_level) != 1 || is.na(event_level) || !event_level %in% event_levels) {
    stop("event_of_interest '", event_of_interest, "' is not an event level of the status column (",
         paste(event_levels, collapse = ", "), ")")
  }
  event_level
}

#' Hazard ratio per unit of the variable, from a model on scaled values
#'
#' A model on value / sd has coefficient coef = sd * (coefficient per unit), so the
#' unscaled result follows exactly from the scaled one (same p-value, no refit).
#' "Unit" = the values as stored: log-transformed variables stay log-transformed.
#'
#' @param coef coefficient (log hazard ratio) of the scaled variable
#' @param ci_lower,ci_upper 95\% CI of its hazard ratio
#' @param sd what the values were divided by (1 = not scaled)
#' @return data.frame: coef_unscaled, HR_unscaled, ci_lower_unscaled, ci_upper_unscaled
#' @export
unscaled_hr <- function(coef, ci_lower, ci_upper, sd) {
  data.frame(coef_unscaled     = coef / sd,
             HR_unscaled       = exp(coef / sd),
             ci_lower_unscaled = exp(log(ci_lower) / sd),
             ci_upper_unscaled = exp(log(ci_upper) / sd))
}

#' Add the results of the other competing-risk model as extra columns
#'
#' Cause-specific Cox (other events censored) answers "is the variable related to the
#' event rate" (the recommended model for association / biology questions, Austin &
#' Fine); Fine-Gray (subdistribution hazard) "how does the variable change the
#' cumulative incidence" (prediction of absolute risk). With add_other_competing_model,
#' uni_cph_num() / uni_cph_cat() add the results of the other model as fg_* / cs_* columns
#' (sensitivity analysis).
#'
#' @param main,other results of the same call with the two competing methods
#' @param keys columns identifying a row (e.g. "variable", or c("variable", "category", "baseline_group"))
#' @param prefix prefix of the added columns: "fg_" (other = Fine-Gray) or "cs_"
#' @return `main` with <prefix>coef, <prefix>hazard ratio (exp(coef)), <prefix>ci_lower,
#'   <prefix>ci_upper, <prefix>p-value, <prefix>p_adjusted_fdr (FDR within `other`) and
#'   <prefix>unstable_fit
#' @noRd
add_competing_model_columns <- function(main, other, keys, prefix) {
  main <- as.data.frame(main)
  if (nrow(main) == 0 || nrow(other) == 0) return(main)
  stat_cols <- c("coef", "hazard ratio (exp(coef))", "ci_lower", "ci_upper", "p-value", "p_adjusted_fdr",
                 "unstable_fit")
  other <- as.data.frame(other)[, c(keys, intersect(stat_cols, names(other))), drop = FALSE]
  names(other)[-seq_along(keys)] <- paste0(prefix, names(other)[-seq_along(keys)])
  # join on text (factor levels differ between the two runs), then restore the types of main
  key_types <- lapply(main[keys], function(x) x)
  for (k in keys) {
    main[[k]]  <- as.character(main[[k]])
    other[[k]] <- as.character(other[[k]])
  }
  other <- other[!duplicated(other[keys]), , drop = FALSE]   # one row per key, so main keeps its rows
  out <- dplyr::left_join(main, other, by = keys)
  for (k in keys) out[[k]] <- key_types[[k]]
  out
}

#' Run uni_cph_num() / uni_cph_cat() with both competing-risk models
#'
#' Helper for the two functions: runs `fun` with `args` for the requested method and
#' for the other one, and adds the other as fg_* / cs_* columns.
#'
#' @param fun uni_cph_num or uni_cph_cat
#' @param args the call's arguments (list)
#' @param keys see add_competing_model_columns()
#' @return the combined results; written to args$filename if given
#' @noRd
run_both_competing_models <- function(fun, args, keys) {
  filename <- args$filename
  args$add_other_competing_model <- FALSE
  args$filename <- NA
  main <- do.call(fun, args)
  main_method <- args$competing_method
  args$competing_method <- if (main_method == "cause_specific") "finegray" else "cause_specific"
  other <- do.call(fun, args)
  out <- add_competing_model_columns(main, other, keys = keys,
                                     prefix = if (main_method == "cause_specific") "fg_" else "cs_")
  attr(out, "skipped") <- attr(main, "skipped")
  if (!is.na(filename) && nrow(out) > 0) openxlsx::write.xlsx(out, filename)
  out
}

#' Is a Cox fit unstable (sparse data, e.g. complete separation)?
#'
#' Near-infinite coefficients or standard errors (|coef| > 10 or se > 10). Shared by
#' fit_cox_terms() and covariate_effect_cph().
#'
#' @param fit coxph fit
#' @return TRUE / FALSE
#' @noRd
cox_fit_unstable <- function(fit) {
  b <- coef(fit)
  se <- sqrt(diag(vcov(fit)))
  any(abs(b) > 10 | se > 10, na.rm = TRUE)
}

#' Event-of-interest indicator for a Cox model
#'
#' @param status 0/1 status (competing_method "none") or competing-risk status
#' @param competing_method "none", "cause_specific" or "finegray"
#' @param event_level event of interest (resolve_event_of_interest()); unused for "none"
#' @return integer 0/1 vector: 1 = event of interest
#' @export
event_indicator <- function(status, competing_method, event_level = NULL) {
  if (competing_method == "none") as.integer(status == 1) else as.integer(status == event_level)
}

#' Fit one Cox model and test each of its predictor terms
#'
#' Used by uni_cph_num() and uni_cph_cat(). Terms are numeric columns (a numeric
#' variable, or 0/1 / contrast columns for a categorical one); covariates are added to
#' the model but not reported.
#' - Standard / cause-specific Cox: p-value from a likelihood-ratio test of each term
#'   (model with vs without the term, same patients), which stays valid in small
#'   samples, unlike the Wald test (kept as `p_wald`). When the fit is unstable
#'   (cox_fit_unstable() or a non-convergence warning, e.g. complete separation) the
#'   term is estimated with Firth's penalised Cox regression (coxphf; profile-likelihood
#'   CI and penalised likelihood-ratio p-value), so it gets a finite hazard ratio.
#' - Fine-Gray: Wald test (likelihood-ratio tests are not valid for the weighted
#'   model, and Firth does not take weights); unstable fits get p-value NA.
#' Warnings of the fit are not hidden: they are returned in `fit_warning`.
#'
#' @param data data.frame with columns time, status, the `terms` and `covar_names`;
#'   complete cases only
#' @param terms names of the term columns to test
#' @param covar_names covariate columns
#' @param competing_method "none", "cause_specific" or "finegray"
#' @param event_level event of interest (competing methods)
#' @return data.frame, one row per term: term, coef, hazard ratio (exp(coef)),
#'   se(coef), Wald test statistic (z), ci_lower, ci_upper, p-value, p_wald, p_method
#'   ("LRT", "Firth LRT", "Wald"), estimation ("Cox", "Firth", "Fine-Gray"),
#'   unstable_fit, fit_warning
#' @noRd
fit_cox_terms <- function(data, terms, covar_names = character(0), competing_method, event_level = NULL) {
  warnings_seen <- character(0)
  quietly <- function(expr) withCallingHandlers(expr, warning = function(w) {
    warnings_seen <<- c(warnings_seen, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  rhs <- function(vars) if (length(vars) == 0) "1" else paste(vars, collapse = " + ")
  wald_rows <- function(fit) {
    s <- summary(fit)
    data.frame(term = terms,
               coef = s$coefficients[terms, "coef"],
               "hazard ratio (exp(coef))" = s$coefficients[terms, "exp(coef)"],
               "se(coef)" = s$coefficients[terms, "se(coef)"],
               "Wald test statistic (z)" = s$coefficients[terms, "z"],
               ci_lower = s$conf.int[terms, "lower .95"],
               ci_upper = s$conf.int[terms, "upper .95"],
               p_wald = s$coefficients[terms, "Pr(>|z|)"],
               check.names = FALSE, stringsAsFactors = FALSE)
  }

  if (competing_method == "finegray") {
    fg_input <- data[, c("time", "status", terms, covar_names), drop = FALSE]
    names(fg_input)[1:2] <- c("fg_time", "fg_status")
    fg_data <- finegray(Surv(fg_time, fg_status) ~ ., data = fg_input, etype = event_level)
    fit <- quietly(coxph(as.formula(paste("Surv(fgstart, fgstop, fgstatus) ~", rhs(c(terms, covar_names)))),
                         data = fg_data, weights = fgwt))
    unstable <- cox_fit_unstable(fit) || any(grepl("infinite|converge", warnings_seen))
    out <- wald_rows(fit)
    out$`p-value` <- if (unstable) NA_real_ else out$p_wald
    out$p_method <- "Wald"
    out$estimation <- "Fine-Gray"
  } else {
    data$event <- event_indicator(data$status, competing_method, event_level)
    full_formula <- as.formula(paste("Surv(time, event) ~", rhs(c(terms, covar_names))))
    fit <- quietly(coxph(full_formula, data = data))
    unstable <- cox_fit_unstable(fit) || any(grepl("infinite|converge", warnings_seen))
    if (!unstable) {
      out <- wald_rows(fit)
      ll_full <- tail(fit$loglik, 1)
      out$`p-value` <- vapply(terms, function(tm) {
        reduced <- quietly(coxph(as.formula(paste("Surv(time, event) ~", rhs(c(setdiff(terms, tm), covar_names)))),
                                 data = data))
        pchisq(2 * (ll_full - tail(reduced$loglik, 1)), df = 1, lower.tail = FALSE)
      }, numeric(1))
      out$p_method <- "LRT"
      out$estimation <- "Cox"
    } else {
      check_suggested("coxphf", "Firth's penalised Cox regression (unstable fits)")
      firth <- quietly(coxphf::coxphf(full_formula, data = data, pl = TRUE))
      b <- firth$coefficients[terms]
      se <- sqrt(diag(firth$var))[terms]
      out <- data.frame(term = terms, coef = b, "hazard ratio (exp(coef))" = exp(b), "se(coef)" = se,
                        "Wald test statistic (z)" = b / se,
                        ci_lower = firth$ci.lower[terms], ci_upper = firth$ci.upper[terms],
                        p_wald = 2 * pnorm(-abs(b / se)), "p-value" = firth$prob[terms],
                        p_method = "Firth LRT", estimation = "Firth",
                        check.names = FALSE, stringsAsFactors = FALSE)
    }
  }
  out$unstable_fit <- unstable
  out$fit_warning <- if (length(warnings_seen)) paste(unique(warnings_seen), collapse = "; ") else NA_character_
  rownames(out) <- NULL
  out
}

#' Univariate Cox regression for many numeric variables (long format)
#'
#' Fits one Cox model per variable (Surv(time, status) ~ value [+ covariates]) on
#' long data, e.g. one row per patient and cytokine. Supports competing risks via
#' cause-specific Cox or Fine-Gray (survival::finegray). Models are fitted and tested
#' by fit_cox_terms(): likelihood-ratio p-values, Firth's penalised Cox for unstable
#' fits (e.g. complete separation), Wald for Fine-Gray. Variables with fewer than
#' `min_obs` complete rows, fewer than `min_events` events of interest or a single
#' distinct value are skipped, with the reason in a message and in
#' attr(result, "skipped"). P-values are FDR-adjusted across variables.
#'
#' @param data long data.frame (one row per patient and variable)
#' @param var_col column(s) identifying the variable; several columns are combined
#'   (one model per unique combination)
#' @param val_col column with the numeric value of the variable
#' @param time_col survival time column
#' @param status_col status column: 0/1 for competing_method = "none", otherwise a
#'   competing-risk factor with the censoring level first
#' @param order_by currently unused
#' @param scale_vals TRUE = standardise the value per variable (HR per SD)
#' @param covars optional character vector of covariate column names added to
#'   every model
#' @param min_obs minimum number of complete rows to fit a model
#' @param min_events minimum number of events of interest to fit a model
#' @param competing_method "none" (standard Cox), "cause_specific" (Cox with other
#'   events censored) or "finegray" (subdistribution hazard)
#' @param event_of_interest event level name or position for the competing methods
#'   (see resolve_event_of_interest())
#' @param cv_percentile_cutoff currently unused
#' @param p.adj.by column(s) of var_col (e.g. "target_day") to correct the p-values within: each
#'   value (e.g. each timepoint) is corrected on its own. NULL = over all rows.
#' @param filename optional .xlsx path to save the results
#' @param add_other_competing_model with a competing method: also fit the other one and
#'   add it as fg_* (Fine-Gray) or cs_* (cause-specific) columns (add_competing_model_columns())
#' @param unit only with scale_vals = FALSE: HR per this many units (10 = HR per 10\%
#'   for a percentage)
#' @return data.frame, one row per variable: coef, HR, se, z, 95\% CI (also on log
#'   scale), the same per 1 unit of the stored values (*_unscaled, see unscaled_hr()),
#'   p-value (see p_method), p_wald, FDR-adjusted p, significance symbols, p_method,
#'   estimation, unstable_fit, fit_warning, n, n_events and the mean, median, sd and
#'   cv (\%) of the unscaled values; sorted by coef (descending). Empty data.frame if
#'   no model ran. attr(result, "skipped"): variables not fitted, with the reason.
#' @export
uni_cph_num <- function(data,
                        var_col, 
                        val_col, 
                        time_col, 
                        status_col, 
                        order_by = NULL,
                        scale_vals = TRUE,
                        covars = NULL, 
                        min_obs = 6,
                        min_events = 5,
                        competing_method = c("none", "cause_specific", "finegray"),
                        event_of_interest = 1,
                        cv_percentile_cutoff = NA,
                        p.adj.by = NULL,
                        filename = NA,
                        unit = 1,
                        add_other_competing_model = TRUE) {
  if (!all(p.adj.by %in% var_col)) stop("p.adj.by must be one or more of the var_col columns.", call. = FALSE)

  competing_method <- match.arg(competing_method)

  # competing risks: also fit the other model (fg_* or cs_* columns)
  if (competing_method != "none" && isTRUE(add_other_competing_model)) {
    return(run_both_competing_models(uni_cph_num, mget(names(formals(sys.function())), envir = environment()),
                                     keys = if (length(var_col) > 1) var_col else "variable"))
  }
  
  # Ensure input is a standard data.frame without modifying original
  df <- as.data.frame(data)
  
  # Handle var_col: can be a single column name or a vector of column names
  if (length(var_col) > 1) {
    unique_var_df <- unique(df[,var_col])
    unique_var_df$dummy_var <- 1:nrow(unique_var_df)
    df <- df %>%
      merge(unique_var_df) %>%
      dplyr::select(-all_of(var_col)) %>%
      rename(variable = dummy_var)
      
  } else {
    df$variable <- df[[var_col]]
  }
  
  # Handle covariates naming
  if (!is.null(covars) && length(covars) > 0 && !all(is.na(covars))) {
    covar_names <- paste0("covar_", seq_along(covars))
    rename_args <- covars
    names(rename_args) <- covar_names
  } else {
    covar_names <- character(0)
    rename_args <- c()
  }
  
  # Add standard internal renames (excluding var_col since variable is created above)
  rename_args <- c(
    rename_args,
    "value"    = val_col,
    "time"     = time_col,
    "status"   = status_col
  )
  
  rename_args <- rename_args[rename_args != names(rename_args)]
  # Drop other columns that already carry an internal name (e.g. a column called
  # "value" when val_col is another column); they would make the rename fail
  clashing_cols <- setdiff(intersect(names(rename_args), names(df)), rename_args)
  df <- df[, !names(df) %in% clashing_cols, drop = FALSE]
  
  if (length(rename_args) > 0) {
    df <- df %>%
      rename(all_of(rename_args))
  }
  
  unique_vars <- unique(df$variable)

  if (competing_method != "none") {
    event_level <- resolve_event_of_interest(df$status, event_of_interest)
  }

  message("Running Cox models (method: ", competing_method, ") for ", length(unique_vars), " unique variable combinations...")
  
  results_list <- list()
  skipped <- list()
  pb <- txtProgressBar(min = 0, max = length(unique_vars), style = 3)

  for (i in seq_along(unique_vars)) {
    var <- unique_vars[i]

    # 1. Filter subset and handle NAs across standardized required columns + original var_col(s)
    required_cols <- c("value", "variable", "time", "status", covar_names, var_col)

    data_subset <- df %>%
      dplyr::filter(variable == .env$var) %>%
      drop_na(any_of(required_cols))

    vals <- data_subset$value
    n_events <- sum(event_indicator(data_subset$status, competing_method,
                                    if (competing_method != "none") event_level))

    # Quality filter check (reason recorded, see attr(result, "skipped"))
    reason <- if (nrow(data_subset) < min_obs) {
      paste0("fewer than ", min_obs, " patients (", nrow(data_subset), ")")
    } else if (n_events < min_events) {
      paste0("fewer than ", min_events, " events (", n_events, ")")
    } else if (length(unique(vals)) < 2) {
      "no variation in the values"
    }
    if (!is.null(reason)) {
      skipped[[length(skipped) + 1]] <- data.frame(variable = var, reason = reason)
      setTxtProgressBar(pb, i)
      next
    }

    mean_val <- mean(vals)
    median_val <- median(vals)
    sd_val <- sd(vals)
    cv_val <- sd_val/mean_val*100

    if (scale_vals) {
      data_subset$value <- as.vector(scale(data_subset$value))
    } else {
      data_subset$value <- data_subset$value / unit
    }

    # 2. Fit and test (likelihood-ratio / Firth / Wald, see fit_cox_terms())
    fit_res <- fit_cox_terms(data_subset, terms = "value", covar_names = covar_names,
                             competing_method = competing_method,
                             event_level = if (competing_method != "none") event_level)
    stat_df <- data.frame(
      "variable"     = var,
      "abs_coef"     = abs(fit_res$coef),
      fit_res[, c("coef", "hazard ratio (exp(coef))", "se(coef)", "Wald test statistic (z)",
                  "ci_lower", "ci_upper")],
      unscaled_hr(fit_res$coef, fit_res$ci_lower, fit_res$ci_upper, sd = if (scale_vals) sd_val else unit),
      "log_ci_lower" = log(fit_res$ci_lower),
      "log_ci_upper" = log(fit_res$ci_upper),
      fit_res[, c("p-value", "p_wald", "p_method", "estimation", "unstable_fit", "fit_warning")],
      "n"            = nrow(data_subset),
      "n_events"     = n_events,
      "mean"         = mean_val,
      "median"       = median_val,
      "sd"           = sd_val,
      "cv"           = cv_val,
      check.names    = FALSE,
      stringsAsFactors = FALSE
    )
    results_list[[length(results_list) + 1]] <- stat_df

    setTxtProgressBar(pb, i)
  }

  close(pb)

  # skipped variables, with their original names
  skipped <- do.call(rbind, skipped)
  if (!is.null(skipped) && length(var_col) > 1) {
    skipped <- merge(unique_var_df, rename(skipped, dummy_var = variable), by = "dummy_var") %>%
      dplyr::select(-dummy_var)
  }
  if (!is.null(skipped)) {
    message("uni_cph_num: ", nrow(skipped), " of ", length(unique_vars), " variable(s) not fitted (",
            paste(names(table(sub(" \\(.*", "", skipped$reason))), collapse = "; "),
            "); see attr(result, \"skipped\").")
  }

  # 3. Combine and post-process results
  if (length(results_list) > 0) {
    results_df <- data.table::rbindlist(results_list, use.names = TRUE)

    if(length(var_col)>1){
      results_df <- results_df %>%
        rename(dummy_var = variable)

      results_df <- merge(unique_var_df,results_df, by = "dummy_var")
      results_df <- results_df %>%
        select(-dummy_var)
    }

    results_df <- results_df %>%
      adjust_p_values("fdr", if (is.null(p.adj.by)) "all" else "group", p.adj.by,
                      p_col = "p-value", adj_col = "p_adjusted_fdr") %>%
      add_significance(p.col = "p-value", output.col = "p_symbol") %>%
      add_significance(p.col = "p_adjusted_fdr", output.col = "p_fdr_symbol") %>%
      arrange(-coef)
    if (any(results_df$unstable_fit)) {
      message("uni_cph_num: ", sum(results_df$unstable_fit), " unstable fit(s) (e.g. complete separation): ",
              if (competing_method == "finegray") "p-value NA (Fine-Gray)" else "estimated with Firth's penalised Cox",
              "; see unstable_fit / estimation.")
    }
    attr(results_df, "skipped") <- skipped

    if(!is.na(filename)){
      openxlsx::write.xlsx(results_df, filename)
    }

    return(results_df)
  } else {
    message("No models were fitted.")
    out <- data.frame()
    attr(out, "skipped") <- skipped
    return(out)
  }
}

#' Log-rank tests for many categorical variables (long format)
#'
#' Per variable: Kaplan-Meier log-rank test (survival::survdiff) comparing the
#' categories in `val_col`. Small categories can be combined into "Other" or
#' removed; variables need at least 2 categories with >= 2 patients each.
#' P-values are FDR-adjusted across variables.
#'
#' @param data long data.frame (one row per patient and variable)
#' @param var_col column(s) identifying the variable; several columns are combined
#' @param val_col column with the category of the patient for that variable
#' @param time_col survival time column
#' @param status_col 0/1 status column
#' @param baseline_group reference category (only sets the factor order; the
#'   log-rank test itself is global). Default: the largest category
#' @param min_within_group_obs optional minimum number of patients per category;
#'   smaller categories are handled according to `small_group_action`
#' @param small_group_action "combine" = merge small categories into "Other"
#'   (dropped if still too small), "remove" = drop them
#' @param min_events optional minimum number of events (status 1) among the patients of a
#'   variable (rows with a known category, time and status); variables with fewer are not
#'   tested (with a message). NULL = no minimum.
#' @param p.adj.by column(s) of var_col (e.g. "target_day") to correct the p-values within: each
#'   value (e.g. each timepoint) is corrected on its own. NULL = over all rows.
#' @param filename optional .xlsx path to save the results
#' @return data.frame, one row per variable: baseline group, Chi-square, df,
#'   p-value, FDR-adjusted p, significance symbols and n; sorted by p-value.
#'   Empty data.frame if no test ran.
#' @export
uni_logr_cat <- function(data,
                         var_col, 
                         val_col, 
                         time_col, 
                         status_col, 
                         baseline_group = NULL,
                         min_within_group_obs = NULL,
                         small_group_action = c("combine", "remove"),
                         min_events = NULL,
                         p.adj.by = NULL,
                         filename = NA) {
  if (!all(p.adj.by %in% var_col)) stop("p.adj.by must be one or more of the var_col columns.", call. = FALSE)
  
  small_group_action <- match.arg(small_group_action)
  
  # Ensure input is a standard data.frame without modifying original
  df <- as.data.frame(data)
  
  # Handle var_col: can be a single column name or a vector of column names
  if (length(var_col) > 1) {
    unique_var_df <- unique(df[,var_col])
    unique_var_df$dummy_var <- 1:nrow(unique_var_df)
    df <- df %>%
      merge(unique_var_df) %>%
      dplyr::select(-all_of(var_col)) %>%
      rename(variable = dummy_var)
    
  } else {
    df$variable <- df[[var_col]]
  }
  
  # Standardize internal column names
  rename_args <- c(
    "value"    = val_col,
    "time"     = time_col,
    "status"   = status_col
  )
  
  rename_args <- rename_args[rename_args != names(rename_args)]
  # Drop other columns that already carry an internal name (e.g. a column called
  # "value" when val_col is another column); they would make the rename fail
  clashing_cols <- setdiff(intersect(names(rename_args), names(df)), rename_args)
  df <- df[, !names(df) %in% clashing_cols, drop = FALSE]
  
  df <- df %>%
    rename(all_of(rename_args))
  
  unique_vars <- unique(df$variable)
  message("Running Categorical Log-rank tests for ", length(unique_vars), " variables...")
  
  results_list <- list()
  n_few_events <- 0
  pb <- txtProgressBar(min = 0, max = length(unique_vars), style = 3)
  
  for (i in seq_along(unique_vars)) {
    var <- unique_vars[i]
    
    # 1. Filter subset and handle NAs across standardized required columns
    required_cols <- c("value", "variable", "time", "status")
    
    data_subset <- df %>%
      dplyr::filter(variable == .env$var) %>%
      drop_na(any_of(required_cols)) %>%
      mutate(value = as.character(value))
    
    if (nrow(data_subset) == 0) {
      setTxtProgressBar(pb, i)
      next
    }
    # too few events of interest among the patients of this variable: not tested
    if (!is.null(min_events) && sum(as.numeric(data_subset$status) == 1) < min_events) {
      n_few_events <- n_few_events + 1
      setTxtProgressBar(pb, i)
      next
    }
    
    # 2. Handle small groups based on min_within_group_obs and small_group_action
    if (!is.null(min_within_group_obs)) {
      group_counts <- data_subset %>%
        count(value, name = "group_n")
      
      small_cats <- group_counts %>%
        dplyr::filter(group_n < min_within_group_obs) %>%
        pull(value)
      
      if (length(small_cats) > 0) {
        if (small_group_action == "combine") {
          data_subset <- data_subset %>%
            mutate(value = if_else(value %in% small_cats, "Other", value))
          
          # Re-check if "Other" itself ends up smaller than threshold
          other_count <- sum(data_subset$value == "Other")
          if (other_count > 0 && other_count < min_within_group_obs) {
            data_subset <- data_subset %>%
              dplyr::filter(value != "Other")
          }
        } else if (small_group_action == "remove") {
          data_subset <- data_subset %>%
            dplyr::filter(!value %in% small_cats)
        }
      }
    }
    
    # 3. Check if we have at least 2 distinct groups remaining with at least 2 observations each
    final_counts <- data_subset %>%
      count(value, name = "group_n")
    
    if (nrow(final_counts) < 2 || any(final_counts$group_n < 2)) {
      setTxtProgressBar(pb, i)
      next
    }
    
    # 4. Set baseline group order dynamically
    available_levels <- final_counts$value
    
    if (!is.null(baseline_group) && baseline_group %in% available_levels) {
      ref_level <- baseline_group
    } else {
      ref_level <- final_counts %>%
        arrange(desc(group_n)) %>%
        slice(1) %>%
        pull(value)
      
      if (!is.null(baseline_group)) {
        warning("Specified baseline_group '", baseline_group, 
                "' not available or dropped for variable '", var, 
                "'. Defaulting baseline to: '", ref_level, "'")
      }
    }
    
    other_levels <- setdiff(available_levels, ref_level)
    data_subset <- data_subset %>%
      mutate(value_to_use = factor(value, levels = c(ref_level, other_levels)))
    
    # 5. Construct formula and fit Log-rank test (survdiff)
    surv_formula <- as.formula("Surv(time, status) ~ value_to_use")
    
    survdiff_res <- tryCatch({
      survdiff(surv_formula, data = data_subset)
    }, error = function(e) NULL)
    
    if (is.null(survdiff_res)) {
      setTxtProgressBar(pb, i)
      next
    }
    
    # Extract global statistics from survdiff object
    chisq_val <- survdiff_res$chisq
    df_val <- length(survdiff_res$n) - 1
    p_val <- 1 - pchisq(chisq_val, df = df_val)
    
    results_list[[length(results_list) + 1]] <- data.frame(
      "variable"       = var,
      "baseline_group" = ref_level,
      "Chi-Square"     = chisq_val,
      "df"             = df_val,
      "p-value"        = p_val,
      "n_total"        = nrow(data_subset),
      check.names      = FALSE,
      stringsAsFactors = FALSE
    )
    
    setTxtProgressBar(pb, i)
  }
  
  close(pb)
  if (n_few_events > 0) {
    message("uni_logr_cat: ", n_few_events, " of ", length(unique_vars), " variable(s) not tested: fewer than ",
            min_events, " events.")
  }
  
  # 6. Combine all results and compute FDR correction
  if (length(results_list) > 0) {
    results_df <- data.table::rbindlist(results_list, use.names = TRUE, fill = TRUE)
    
    if(length(var_col)>1){
      results_df <- results_df %>%
        rename(dummy_var = variable)
      
      results_df <- merge(unique_var_df,results_df, by = "dummy_var")
      results_df <- results_df %>%
        select(-dummy_var)
    }
    
    results_df <- results_df %>%
      adjust_p_values("fdr", if (is.null(p.adj.by)) "all" else "group", p.adj.by,
                      p_col = "p-value", adj_col = "p_adjusted_fdr") %>%
      add_significance(p.col = "p-value", output.col = "p_symbol") %>%
      add_significance(p.col = "p_adjusted_fdr", output.col = "p_fdr_symbol") %>%
      arrange(`p-value`)
    # order the variables by p-value (only when there is a column called variable;
    # with several var_col columns, e.g. method + cell_type, there may be none)
    if ("variable" %in% names(results_df)) {
      results_df <- results_df %>% mutate(variable = factor(variable, levels = unique(variable)))
    }
    
    if(!is.na(filename)){
      openxlsx::write.xlsx(results_df, filename)
    }
    
    return(results_df)
  } else {
    message("No categorical log-rank tests successfully ran.")
    return(data.frame())
  }
}

#' Gray's tests (competing risks) for many categorical variables (long format)
#'
#' Per variable: cumulative incidence (tidycmprsk::cuminc) per category and Gray's
#' test for the event of interest. Small-category handling as in uni_logr_cat().
#' P-values are FDR-adjusted across variables.
#'
#' @param data long data.frame (one row per patient and variable)
#' @param var_col column(s) identifying the variable; several columns are combined
#' @param val_col column with the category of the patient for that variable
#' @param time_col survival time column
#' @param status_col competing-risk status factor (censoring level first)
#' @param event_of_interest event of interest: level name or position among the event
#'   levels (1 = first event). NULL = the first outcome reported by cuminc
#' @param baseline_group reference category (only sets the factor order).
#'   Default: the largest category
#' @param min_within_group_obs optional minimum number of patients per category;
#'   smaller categories are handled according to `small_group_action`
#' @param small_group_action "combine" = merge small categories into "Other",
#'   "remove" = drop them
#' @param min_events optional minimum number of events of interest among the patients of a
#'   variable (rows with a known category, time and status); variables with fewer are not
#'   tested (with a message). NULL = no minimum; needs event_of_interest.
#' @param p.adj.by column(s) of var_col (e.g. "target_day") to correct the p-values within: each
#'   value (e.g. each timepoint) is corrected on its own. NULL = over all rows.
#' @param filename optional .xlsx path to save the results
#' @return data.frame, one row per variable: baseline group, Chi-square, df,
#'   p-value, FDR-adjusted p, significance symbols and n; sorted by p-value.
#'   Empty data.frame if no test ran.
#' @export
uni_gray_cat <- function(data,
                         var_col, 
                         val_col, 
                         time_col, 
                         status_col, 
                         event_of_interest = 1,
                         baseline_group = NULL,
                         min_within_group_obs = NULL,
                         small_group_action = c("combine", "remove"),
                         min_events = NULL,
                         p.adj.by = NULL,
                         filename = NA) {
  if (!all(p.adj.by %in% var_col)) stop("p.adj.by must be one or more of the var_col columns.", call. = FALSE)
  
  small_group_action <- match.arg(small_group_action)
  
  # Ensure input is a standard data.frame without modifying original
  df <- as.data.frame(data)
  
  # Handle var_col: can be a single column name or a vector of column names
  if (length(var_col) > 1) {
    unique_var_df <- unique(df[,var_col])
    unique_var_df$dummy_var <- 1:nrow(unique_var_df)
    df <- df %>%
      merge(unique_var_df) %>%
      dplyr::select(-all_of(var_col)) %>%
      rename(variable = dummy_var)
    
  } else {
    df$variable <- df[[var_col]]
  }
  
  # Standardize internal column names
  rename_args <- c(
    "value"    = val_col,
    "time"     = time_col,
    "status"   = status_col
  )
  
  rename_args <- rename_args[rename_args != names(rename_args)]
  # Drop other columns that already carry an internal name (e.g. a column called
  # "value" when val_col is another column); they would make the rename fail
  clashing_cols <- setdiff(intersect(names(rename_args), names(df)), rename_args)
  df <- df[, !names(df) %in% clashing_cols, drop = FALSE]
  
  df <- df %>%
    rename(all_of(rename_args))

  # event_of_interest may be a level name or a position after the censoring level (1 =
  # first event); glance() reports outcomes by name, so translate it to the level name
  if (!is.null(event_of_interest)) {
    event_of_interest <- resolve_event_of_interest(df$status, event_of_interest)
  }
  if (!is.null(min_events) && is.null(event_of_interest)) {
    stop("uni_gray_cat: min_events needs event_of_interest.", call. = FALSE)
  }

  unique_vars <- unique(df$variable)
  check_suggested("tidycmprsk", "uni_gray_cat()")
  message("Running Categorical Gray's tests (Competing Risks) for ", length(unique_vars), " variables...")
  
  results_list <- list()
  n_few_events <- 0
  pb <- txtProgressBar(min = 0, max = length(unique_vars), style = 3)
  
  for (i in seq_along(unique_vars)) {
    var <- unique_vars[i]
    
    # 1. Filter subset and handle NAs across standardized required columns
    required_cols <- c("value", "variable", "time", "status")
    
    data_subset <- df %>%
      dplyr::filter(variable == .env$var) %>%
      drop_na(any_of(required_cols)) %>%
      mutate(value = as.character(value))
    
    if (nrow(data_subset) == 0) {
      setTxtProgressBar(pb, i)
      next
    }
    # too few events of interest among the patients of this variable: not tested
    if (!is.null(min_events) && sum(as.character(data_subset$status) == as.character(event_of_interest)) < min_events) {
      n_few_events <- n_few_events + 1
      setTxtProgressBar(pb, i)
      next
    }
    
    # 2. Handle small groups based on min_within_group_obs and small_group_action
    if (!is.null(min_within_group_obs)) {
      group_counts <- data_subset %>%
        count(value, name = "group_n")
      
      small_cats <- group_counts %>%
        dplyr::filter(group_n < min_within_group_obs) %>%
        pull(value)
      
      if (length(small_cats) > 0) {
        if (small_group_action == "combine") {
          data_subset <- data_subset %>%
            mutate(value = if_else(value %in% small_cats, "Other", value))
          
          # Re-check if "Other" itself ends up smaller than threshold
          other_count <- sum(data_subset$value == "Other")
          if (other_count > 0 && other_count < min_within_group_obs) {
            data_subset <- data_subset %>%
              dplyr::filter(value != "Other")
          }
        } else if (small_group_action == "remove") {
          data_subset <- data_subset %>%
            dplyr::filter(!value %in% small_cats)
        }
      }
    }
    
    # 3. Check if we have at least 2 distinct groups remaining with at least 2 observations each
    final_counts <- data_subset %>%
      count(value, name = "group_n")
    
    if (nrow(final_counts) < 2 || any(final_counts$group_n < min_within_group_obs)) {
      setTxtProgressBar(pb, i)
      next
    }
    
    # 4. Set baseline group order dynamically
    available_levels <- final_counts$value
    
    if (!is.null(baseline_group) && baseline_group %in% available_levels) {
      ref_level <- baseline_group
    } else {
      ref_level <- final_counts %>%
        arrange(desc(group_n)) %>%
        slice(1) %>%
        pull(value)
      
      if (!is.null(baseline_group)) {
        warning("Specified baseline_group '", baseline_group, 
                "' not available or dropped for variable '", var, 
                "'. Defaulting baseline to: '", ref_level, "'")
      }
    }
    
    other_levels <- setdiff(available_levels, ref_level)
    data_subset <- data_subset %>%
      mutate(value_to_use = factor(value, levels = c(ref_level, other_levels)))
    
    # 5. Construct formula and fit Gray's test using tidycmprsk::cuminc
    cuminc_formula <- as.formula("survival::Surv(time, status) ~ value_to_use")
    
    data_subset$status <- drop_empty_event_levels(data_subset$status)
    fit <- tryCatch({
      tidycmprsk::cuminc(cuminc_formula, data = data_subset)
    }, error = function(e) NULL)
    
    if (is.null(fit)) {
      setTxtProgressBar(pb, i)
      next
    }
    
    # Extract statistics via broom::glance
    glance_df <- tryCatch({
      tidycmprsk::glance(fit)
    }, error = function(e) NULL)
    
    if (is.null(glance_df) || nrow(glance_df) == 0) {
      setTxtProgressBar(pb, i)
      next
    }
    
    # Match target outcome for competing risks
    target_outcome <- event_of_interest
    if (is.null(target_outcome)) {
      target_outcome <- glance_df$outcome_1
    }
    
    p_val <- NA
    chisq_val <- NA
    df_val <- NA
    
    outcome_cols <- grep("^outcome_", names(glance_df), value = TRUE)
    for (col in outcome_cols) {
      if (!is.na(glance_df[[col]]) && glance_df[[col]] == target_outcome) {
        idx <- sub("outcome_", "", col)
        p_val <- glance_df[[paste0("p.value_", idx)]]
        chisq_val <- glance_df[[paste0("statistic_", idx)]]
        df_val <- glance_df[[paste0("df_", idx)]]
        break
      }
    }
    
    if (is.na(p_val)) {
      setTxtProgressBar(pb, i)
      next
    }
    
    results_list[[length(results_list) + 1]] <- data.frame(
      "variable"       = var,
      "baseline_group" = ref_level,
      "Chi-Square"     = ifelse(!is.null(chisq_val), chisq_val, NA),
      "df"             = ifelse(!is.null(df_val), df_val, length(available_levels) - 1),
      "p-value"        = p_val,
      "n_total"        = nrow(data_subset),
      check.names      = FALSE,
      stringsAsFactors = FALSE
    )
    
    setTxtProgressBar(pb, i)
  }
  
  close(pb)
  if (n_few_events > 0) {
    message("uni_gray_cat: ", n_few_events, " of ", length(unique_vars), " variable(s) not tested: fewer than ",
            min_events, " events.")
  }
  
  # 6. Combine all results and compute FDR correction
  if (length(results_list) > 0) {
    results_df <- data.table::rbindlist(results_list, use.names = TRUE, fill = TRUE)
    
    if(length(var_col)>1){
      results_df <- results_df %>%
        rename(dummy_var = variable)
      
      results_df <- merge(unique_var_df,results_df, by = "dummy_var")
      results_df <- results_df %>%
        select(-dummy_var)
    }
    
    results_df <- results_df %>%
      adjust_p_values("fdr", if (is.null(p.adj.by)) "all" else "group", p.adj.by,
                      p_col = "p-value", adj_col = "p_adjusted_fdr") %>%
      add_significance(p.col = "p-value", output.col = "p_symbol") %>%
      add_significance(p.col = "p_adjusted_fdr", output.col = "p_fdr_symbol") %>%
      arrange(`p-value`) %>%
      mutate(variable = factor(variable, levels = unique(variable)))
    
    if(!is.na(filename)){
      openxlsx::write.xlsx(results_df, filename)
    }
    
    return(results_df)
  } else {
    message("No categorical Gray's tests successfully ran.")
    return(data.frame())
  }
}

#' Univariate Cox regression for many categorical variables (long format)
#'
#' Per variable a Cox model with the category as factor (optionally adjusted for
#' covariates; cause-specific or Fine-Gray for competing risks). Three comparison
#' modes, chosen with `baseline_group`:
#' - a category name (or NULL = largest category): each category vs. that reference;
#' - "one_vs_rest" / "ovr" / "rest" / "all_others": each category vs. all other
#'   categories combined (one model per category);
#' - "overall" / "overall_average" / "grand_mean" / "mean": each category vs. the
#'   unweighted average of all categories (sum contrasts).
#' Each category is a 0/1 (or sum-contrast) term, fitted and tested by fit_cox_terms():
#' likelihood-ratio p-values, Firth's penalised Cox for unstable fits (e.g. a category
#' without events), Wald for Fine-Gray. Variables with fewer than 2 categories, a
#' category with fewer than 2 patients or fewer than `min_events` events of interest
#' are skipped, with the reason in a message and in attr(result, "skipped").
#' P-values are FDR-adjusted across all rows.
#'
#' @param data long data.frame (one row per patient and variable)
#' @param var_col column(s) identifying the variable; several columns are combined
#' @param val_col column with the category of the patient for that variable
#' @param time_col survival time column
#' @param status_col 0/1 status, or competing-risk factor for the competing methods
#' @param covars optional character vector of covariate column names
#' @param baseline_group reference category or comparison mode (see above)
#' @param min_within_group_obs optional minimum number of patients per category;
#'   smaller categories are handled according to `small_group_action`
#' @param small_group_action "combine" = merge small categories into "Other",
#'   "remove" = drop them
#' @param min_events minimum number of events of interest to fit a model
#' @param competing_method "none", "cause_specific" or "finegray"
#' @param event_of_interest event level name or position for the competing methods
#' @param p.adj.by column(s) of var_col (e.g. "target_day") to correct the p-values within: each
#'   value (e.g. each timepoint) is corrected on its own. NULL = over all rows.
#' @param filename optional .xlsx path to save the results
#' @param add_other_competing_model with a competing method: also fit the other one and
#'   add it as fg_* (Fine-Gray) or cs_* (cause-specific) columns (add_competing_model_columns())
#' @return data.frame, one row per variable and category: baseline group, coef,
#'   HR, se, z, 95\% CI, p-value (see p_method), p_wald, FDR-adjusted p, significance
#'   symbols, p_method, estimation, unstable_fit, fit_warning, n_total, n_events,
#'   n_category and n_events_category. Empty data.frame if no model ran.
#'   attr(result, "skipped"): variables not fitted, with the reason.
#' @export
uni_cph_cat <- function(data,
                        var_col, 
                        val_col, 
                        time_col, 
                        status_col, 
                        covars = NULL, 
                        baseline_group = NULL,
                        min_within_group_obs = NULL,
                        small_group_action = c("combine", "remove"),
                        min_events = 5,
                        competing_method = c("none", "cause_specific", "finegray"),
                        event_of_interest = 1,
                        p.adj.by = NULL,
                        filename = NA,
                        add_other_competing_model = TRUE) {
  if (!all(p.adj.by %in% var_col)) stop("p.adj.by must be one or more of the var_col columns.", call. = FALSE)

  competing_method <- match.arg(competing_method)
  small_group_action <- match.arg(small_group_action)

  # competing risks: also fit the other model (fg_* or cs_* columns)
  if (competing_method != "none" && isTRUE(add_other_competing_model)) {
    return(run_both_competing_models(uni_cph_cat, mget(names(formals(sys.function())), envir = environment()),
                                     keys = c(if (length(var_col) > 1) var_col else "variable",
                                              "category", "baseline_group")))
  }
  df <- as.data.frame(data)
  
  # Handle var_col: single column name or vector of column names
  if (length(var_col) > 1) {
    unique_var_df <- unique(df[, var_col])
    unique_var_df$dummy_var <- 1:nrow(unique_var_df)
    df <- df %>%
      merge(unique_var_df) %>%
      dplyr::select(-all_of(var_col)) %>%
      rename(variable = dummy_var)
  } else {
    df$variable <- df[[var_col]]
  }
  
  # Handle covariates naming
  if (!is.null(covars) && length(covars) > 0 && !all(is.na(covars))) {
    covar_names <- paste0("covar_", seq_along(covars))
    rename_args <- covars
    names(rename_args) <- covar_names
  } else {
    covar_names <- character(0)
    rename_args <- c()
  }
  
  rename_args <- c(
    rename_args,
    "value"  = val_col,
    "time"   = time_col,
    "status" = status_col
  )
  rename_args <- rename_args[rename_args != names(rename_args)]
  # Drop other columns that already carry an internal name (e.g. a column called
  # "value" when val_col is another column); they would make the rename fail
  clashing_cols <- setdiff(intersect(names(rename_args), names(df)), rename_args)
  df <- df[, !names(df) %in% clashing_cols, drop = FALSE]
  
  df <- df %>%
    rename(all_of(rename_args))
  
  unique_vars <- unique(df$variable)

  if (competing_method != "none") {
    event_level <- resolve_event_of_interest(df$status, event_of_interest)
  }
  message("Running Categorical Cox models (method: ", competing_method, ") for ", length(unique_vars), " variables...")
  if (competing_method == "none") event_level <- NULL

  results_list <- list()
  skipped <- list()
  pb <- txtProgressBar(min = 0, max = length(unique_vars), style = 3)

  # One row per tested category: fit_cox_terms() on numeric term columns (0/1 or
  # contrast columns), so the likelihood-ratio test of a term compares that category
  # with the baseline (merging it into the baseline in the reduced model)
  category_rows <- function(sub_df, term_cols, categories, baseline, is_event) {
    sub_df[names(term_cols)] <- term_cols
    res <- fit_cox_terms(sub_df, terms = names(term_cols), covar_names = covar_names,
                         competing_method = competing_method, event_level = event_level)
    in_cat <- lapply(categories, function(cat) sub_df$value == cat)
    data.frame(variable = var, category = categories, baseline_group = baseline,
               res[, setdiff(names(res), "term")],
               n_total = nrow(sub_df), n_events = sum(is_event),
               n_category = vapply(in_cat, sum, numeric(1)),
               n_events_category = vapply(in_cat, function(x) sum(is_event[x]), numeric(1)),
               check.names = FALSE, stringsAsFactors = FALSE)
  }

  for (i in seq_along(unique_vars)) {
    var <- unique_vars[i]
    required_cols <- c("value", "variable", "time", "status", covar_names)

    data_subset <- df %>%
      dplyr::filter(variable == .env$var) %>%
      drop_na(any_of(required_cols)) %>%
      mutate(value = as.character(value))

    # Handle small groups
    if (!is.null(min_within_group_obs) && nrow(data_subset) > 0) {
      group_counts <- data_subset %>% count(value, name = "group_n")
      small_cats <- group_counts %>% dplyr::filter(group_n < min_within_group_obs) %>% pull(value)

      if (length(small_cats) > 0) {
        if (small_group_action == "combine") {
          data_subset <- data_subset %>%
            mutate(value = if_else(value %in% small_cats, "Other", value))

          other_count <- sum(data_subset$value == "Other")
          if (other_count > 0 && other_count < min_within_group_obs) {
            data_subset <- data_subset %>% dplyr::filter(value != "Other")
          }
        } else if (small_group_action == "remove") {
          data_subset <- data_subset %>% dplyr::filter(!value %in% small_cats)
        }
      }
    }

    updated_counts <- data_subset %>% count(value, name = "group_n")
    is_event <- event_indicator(data_subset$status, competing_method, event_level)

    # Quality filter check (reason recorded, see attr(result, "skipped"))
    reason <- if (nrow(updated_counts) < 2) {
      "fewer than 2 categories"
    } else if (any(updated_counts$group_n < 2)) {
      "a category with fewer than 2 patients"
    } else if (sum(is_event) < min_events) {
      paste0("fewer than ", min_events, " events (", sum(is_event), ")")
    }
    if (!is.null(reason)) {
      skipped[[length(skipped) + 1]] <- data.frame(variable = var, reason = reason)
      setTxtProgressBar(pb, i)
      next
    }

    available_levels <- updated_counts$value

    # Check comparison mode
    mode_flag <- if (!is.null(baseline_group)) tolower(as.character(baseline_group)) else ""
    is_overall <- mode_flag %in% c("overall", "overall_average", "grand_mean", "mean")
    is_ovr     <- mode_flag %in% c("one_vs_rest", "ovr", "rest", "all_others")

    if (is_ovr) {
      # --- Mode 1: One-vs-Rest (Group X vs All Other Groups Combined), one model per category ---
      rows <- lapply(available_levels, function(target_cat) {
        category_rows(data_subset, data.frame(cat_term = as.numeric(data_subset$value == target_cat)),
                      target_cat, "All Other Groups", is_event)
      })
      results_list[[length(results_list) + 1]] <- do.call(rbind, rows)

    } else if (!is_overall) {
      # --- Mode 2: Standard Reference Baseline Group, one model with a 0/1 column per category ---
      if (!is.null(baseline_group) && baseline_group %in% available_levels) {
        ref_level <- baseline_group
      } else {
        ref_level <- updated_counts %>% arrange(desc(group_n)) %>% slice(1) %>% pull(value)
        if (!is.null(baseline_group)) {
          warning("Specified baseline_group '", baseline_group, "' not available for '", var, "'. Defaulting to: '", ref_level, "'")
        }
      }

      other_levels <- setdiff(available_levels, ref_level)
      term_cols <- as.data.frame(lapply(other_levels, function(l) as.numeric(data_subset$value == l)))
      names(term_cols) <- paste0("cat_term_", seq_along(other_levels))
      results_list[[length(results_list) + 1]] <- category_rows(data_subset, term_cols, other_levels,
                                                                ref_level, is_event)

    } else {
      # --- Mode 3: Sum Contrasts (each category vs the unweighted average of all categories) ---
      # Per category one model with that category as first level: its sum-contrast
      # column is the deviation of that category from the average
      rows <- lapply(available_levels, function(target_cat) {
        lv <- c(target_cat, setdiff(available_levels, target_cat))
        contr <- contr.sum(length(lv))[match(data_subset$value, lv), , drop = FALSE]
        term_cols <- as.data.frame(contr)
        names(term_cols) <- paste0("cat_term_", seq_len(ncol(contr)))
        res <- category_rows(data_subset, term_cols, c(target_cat, rep(NA, ncol(contr) - 1)),
                             "Overall Average", is_event)
        res[1, , drop = FALSE]
      })
      results_list[[length(results_list) + 1]] <- do.call(rbind, rows)
    }

    setTxtProgressBar(pb, i)
  }

  close(pb)

  # skipped variables, with their original names
  skipped <- do.call(rbind, skipped)
  if (!is.null(skipped) && length(var_col) > 1) {
    skipped <- merge(unique_var_df, rename(skipped, dummy_var = variable), by = "dummy_var") %>%
      dplyr::select(-dummy_var)
  }
  if (!is.null(skipped)) {
    message("uni_cph_cat: ", nrow(skipped), " of ", length(unique_vars), " variable(s) not fitted (",
            paste(unique(sub(" \\(.*", "", skipped$reason)), collapse = "; "),
            "); see attr(result, \"skipped\").")
  }

  if (length(results_list) > 0) {
    results_df <- data.table::rbindlist(results_list, use.names = TRUE, fill = TRUE)

    if (length(var_col) > 1) {
      results_df <- results_df %>%
        rename(dummy_var = variable) %>%
        merge(unique_var_df, ., by = "dummy_var") %>%
        dplyr::select(-dummy_var)
    }

    results_df$category <- as.character(results_df$category)

    results_df <- results_df %>%
      adjust_p_values("fdr", if (is.null(p.adj.by)) "all" else "group", p.adj.by,
                      p_col = "p-value", adj_col = "p_adjusted_fdr") %>%
      add_significance(p.col = "p-value", output.col = "p_symbol") %>%
      add_significance(p.col = "p_adjusted_fdr", output.col = "p_fdr_symbol") %>%
      arrange(`p-value`) %>%
      mutate(variable = factor(variable, levels = unique(variable)))
    if (any(results_df$unstable_fit)) {
      message("uni_cph_cat: ", sum(results_df$unstable_fit), " unstable fit(s) (e.g. a category without events): ",
              if (competing_method == "finegray") "p-value NA (Fine-Gray)" else "estimated with Firth's penalised Cox",
              "; see unstable_fit / estimation.")
    }
    attr(results_df, "skipped") <- skipped

    if (!is.na(filename)) {
      openxlsx::write.xlsx(results_df, filename)
    }

    return(results_df)
  } else {
    message("No categorical Cox models were fitted.")
    out <- data.frame()
    attr(out, "skipped") <- skipped
    return(out)
  }
}

#' Influence of covariates on the Cox model of one variable (confounding check)
#'
#' Models:
#' - Unadjusted:          Surv ~ variable
#' - Adjusted for <cov>:  Surv ~ variable + cov          (each covariate separately)
#' - All covariates:      Surv ~ variable + cov1 + cov2 + ...
#'
#' Patients per model (`complete_case`):
#' - "per_covariate": each model uses all patients with the variable, time,
#'   status and the covariate(s) of THAT model, so a covariate with missing values
#'   does not remove patients from the other models. The unadjusted row uses all
#'   patients with the variable. The \% change in HR of an adjusted model is
#'   computed against an unadjusted model refitted on exactly the same patients
#'   (`HR_unadjusted_same_patients`), so it reflects the adjustment and not a
#'   different patient selection.
#' - "all_models": one complete-case data set (all covariates present) for all models.
#'
#' Per model and per variable term (one row per level for a categorical variable):
#' HR with 95\% CI and p, the \% change in HR vs. the unadjusted model on the same
#' patients (change-in-estimate: |change| >= change_threshold -> potential
#' confounder), the p-value of the covariate(s) and of the variable x covariate
#' interaction (effect modification; single-covariate models only), both
#' likelihood-ratio tests (Wald for Fine-Gray), a flag for unstable fits
#' (near-infinite coefficients from sparse groups) and the events per model
#' parameter (EPV < 10: model possibly overfitted).
#'
#' @param data data.frame, one row per patient (wide format)
#' @param var column name of the variable of interest (numeric or categorical)
#' @param covars character vector of covariate column names
#' @param time_col,status_col survival time and status columns
#' @param complete_case "per_covariate" (default) or "all_models", see above
#' @param scale_vals scale a numeric `var` (HR per SD), as in uni_cph_num(); the
#'   SD is taken over all patients of the unadjusted row, so the HR is per the
#'   same unit in every model (the *_unscaled columns: per 1 unit of the stored
#'   values; pct_change_HR is always based on the scaled HR)
#' @param baseline_group reference level of a categorical `var` (default: largest group)
#' @param competing_method "none" (status 0/1), "cause_specific" or "finegray"
#' @param event_of_interest event level (name or position) for competing methods
#' @param change_threshold \% change in HR flagged as potential confounding
#' @param test_interaction also fit variable x covariate interaction models
#' @param max_missing_frac covariates with a larger fraction missing (among
#'   patients with variable, time and status) are left out of the shared data set:
#'   with "all_models" they are skipped entirely, with "per_covariate" they still
#'   get their own model but are left out of the "All covariates" model.
#'   NULL = never leave out.
#' @param filename optional .xlsx path
#' @return data.frame with one row per model and variable term; an empty
#'   data.frame (with a message) when the variable cannot be analysed (fewer than
#'   2 levels, no variation or no events), so loops over variables continue.
#'   Skipped covariates are listed in attr(result, "skipped_covariates").
#' @export
covariate_effect_cph <- function(data,
                                 var,
                                 covars,
                                 time_col,
                                 status_col,
                                 complete_case = c("per_covariate", "all_models"),
                                 scale_vals = TRUE,
                                 baseline_group = NULL,
                                 competing_method = c("none", "cause_specific", "finegray"),
                                 event_of_interest = 1,
                                 change_threshold = 10,
                                 test_interaction = TRUE,
                                 max_missing_frac = 0.3,
                                 filename = NA) {

  complete_case <- match.arg(complete_case)
  competing_method <- match.arg(competing_method)
  df <- as.data.frame(data)

  covars <- setdiff(covars, var)
  if (length(var) != 1) stop("`var` must be a single column name.")
  if (length(covars) == 0) stop("Provide at least one covariate in `covars`.")
  missing_cols <- setdiff(c(var, covars, time_col, status_col), names(df))
  if (length(missing_cols) > 0) stop("Missing column(s): ", paste(missing_cols, collapse = ", "))

  # Returns an empty result (instead of an error) so loops over variables continue
  skip_var <- function(reason) {
    message("Skipped '", var, "': ", reason)
    data.frame()
  }

  # Internal names (as in the uni_cph_* functions)
  covar_names <- paste0("covar_", seq_along(covars))
  names(covars) <- covar_names
  df <- df[, c(var, covars, time_col, status_col), drop = FALSE]
  names(df) <- c("value", covar_names, "time", "status")

  # Patients with variable, time and status: the basis of every model
  df <- df %>% drop_na(all_of(c("value", "time", "status")))
  if (nrow(df) < 2) return(skip_var("fewer than 2 patients with variable, time and status."))

  # Covariates with many missing values
  skipped_covars <- character(0)
  frac_missing <- vapply(covar_names, function(cn) mean(is.na(df[[cn]])), numeric(1))
  in_shared <- if (is.null(max_missing_frac)) rep(TRUE, length(covar_names)) else frac_missing <= max_missing_frac
  names(in_shared) <- covar_names
  if (any(!in_shared)) {
    msg_cov <- paste0(covars[!in_shared], " (", round(100 * frac_missing[!in_shared]), "%)", collapse = ", ")
    if (complete_case == "all_models") {
      message("Covariate(s) skipped (> ", round(100 * max_missing_frac), "% missing): ", msg_cov)
      skipped_covars <- c(skipped_covars, unname(covars[!in_shared]))
      covars <- covars[in_shared]
      covar_names <- covar_names[in_shared]
      in_shared <- in_shared[in_shared]
    } else {
      message("Covariate(s) with > ", round(100 * max_missing_frac), "% missing left out of the ",
              "'All covariates' model (still adjusted for separately): ", msg_cov)
    }
  }

  if (complete_case == "all_models") {
    n_before <- nrow(df)
    df <- df %>% drop_na(all_of(covar_names))
    if (nrow(df) < n_before) {
      message(n_before - nrow(df), " patient(s) with missing covariates removed; all models use the same ",
              nrow(df), " patients.")
    }
    if (nrow(df) < 2) return(skip_var("fewer than 2 complete patients."))
  }

  # Status for the model
  if (competing_method != "none") {
    event_level <- resolve_event_of_interest(df$status, event_of_interest)
  } else if (is.factor(df$status) || is.character(df$status)) {
    stop("`status_col` is a factor/character: use a 0/1 status or competing_method = ",
         "\"cause_specific\"/\"finegray\" with event_of_interest.")
  }
  if (competing_method == "cause_specific") {
    df$status <- as.integer(df$status == event_level)
  }
  count_events <- function(d) {
    if (competing_method == "finegray") sum(d$status == event_level) else sum(d$status == 1)
  }
  if (count_events(df) == 0) return(skip_var("no events."))

  # Variable: scaled numeric (SD over the unadjusted patients), or factor with the
  # reference level first
  value_sd <- 1
  if (is.numeric(df$value)) {
    if (length(unique(df$value)) < 2) return(skip_var("no variation."))
    if (scale_vals) {
      value_sd <- sd(df$value)
      df$value <- as.vector(scale(df$value))
    }
  } else {
    df$value <- as.character(df$value)
    counts <- sort(table(df$value), decreasing = TRUE)
    if (length(counts) < 2) {
      return(skip_var(paste0(
        "fewer than 2 levels (only '", names(counts)[1], "'). ",
        "If this column holds the parameter name (long format), set `var` to the value column instead.")))
    }
    ref_level <- if (!is.null(baseline_group) && baseline_group %in% names(counts)) {
      baseline_group
    } else {
      if (!is.null(baseline_group)) warning("baseline_group '", baseline_group, "' not available; using '", names(counts)[1], "'.")
      names(counts)[1]
    }
    df$value <- factor(df$value, levels = c(ref_level, setdiff(names(counts), ref_level)))
  }
  for (cn in covar_names) {
    if (is.character(df[[cn]]) || is.logical(df[[cn]])) df[[cn]] <- factor(df[[cn]])
  }

  # Helper to fit standard/cause-specific Cox or Fine-Gray for a right-hand side
  fit_cox_helper <- function(rhs, d) {
    tryCatch({
      if (competing_method == "finegray") {
        fg_input <- d
        names(fg_input)[names(fg_input) == "time"] <- "fg_time"
        names(fg_input)[names(fg_input) == "status"] <- "fg_status"
        fg_data <- finegray(Surv(fg_time, fg_status) ~ ., data = fg_input, etype = event_level)
        coxph(as.formula(paste0("Surv(fgstart, fgstop, fgstatus) ~ ", rhs)), data = fg_data, weights = fgwt)
      } else {
        coxph(as.formula(paste0("Surv(time, status) ~ ", rhs)), data = d)
      }
    }, error = function(e) {
      warning("Model '", rhs, "' failed: ", conditionMessage(e))
      NULL
    })
  }

  # Joint Wald test for a set of coefficients
  wald_p <- function(fit, idx) {
    b <- coef(fit)[idx]
    keep <- !is.na(b)
    if (!any(keep)) return(NA_real_)
    V <- vcov(fit)[names(b)[keep], names(b)[keep], drop = FALSE]
    stat <- tryCatch(as.numeric(t(b[keep]) %*% solve(V) %*% b[keep]), error = function(e) NA_real_)
    stats::pchisq(stat, df = sum(keep), lower.tail = FALSE)
  }
  # Likelihood-ratio test between nested models (fit on the same data). Unlike
  # the Wald test it stays valid with sparse groups (near-infinite coefficients).
  lrt_p <- function(reduced, full) {
    df_diff <- sum(!is.na(coef(full))) - sum(!is.na(coef(reduced)))
    if (df_diff <= 0) return(NA_real_)
    stat <- 2 * (full$loglik[2] - reduced$loglik[2])
    stats::pchisq(max(stat, 0), df = df_diff, lower.tail = FALSE)
  }
  # Fine-Gray (weighted) models: Wald test; otherwise likelihood-ratio test
  nested_p <- function(reduced, full, terms) {
    if (competing_method == "finegray") {
      # Wald p is meaningless with near-infinite coefficients
      if (is_unstable(full)) return(NA_real_)
      wald_p(full, Reduce(`|`, lapply(terms, function(tm) term_idx(full, tm))))
    } else {
      lrt_p(reduced, full)
    }
  }
  # Coefficients belonging to a model term (e.g. "value", "covar_1", "value:covar_1")
  term_idx <- function(fit, term) seq_along(coef(fit)) %in% fit$assign[[term]]
  # Sparse data: near-infinite coefficients / standard errors (same rule as fit_cox_terms())
  is_unstable <- function(fit) {
    cox_fit_unstable(fit)
  }

  models <- c(list(list(label = "Unadjusted", adjusted_for = "none", covs = character(0))),
              lapply(covar_names, function(cn) list(label = paste0("Adjusted for ", covars[[cn]]),
                                                    adjusted_for = covars[[cn]], covs = cn)))
  shared_covs <- covar_names[in_shared[covar_names]]
  if (length(shared_covs) > 1) {
    models[[length(models) + 1]] <- list(label = "All covariates",
                                         adjusted_for = paste(covars[shared_covs], collapse = " + "),
                                         covs = shared_covs)
  }

  message("Running ", length(models), " Cox model sets (method: ", competing_method, ", complete case: ",
          complete_case, ") for '", var, "'...")

  results_list <- list()
  pb <- txtProgressBar(min = 0, max = length(models), style = 3)

  for (i in seq_along(models)) {
    m <- models[[i]]

    # Patients of this model; covariates without variation there cannot be used
    d <- df[stats::complete.cases(df[, m$covs, drop = FALSE]), , drop = FALSE]
    for (cn in m$covs) if (is.factor(d[[cn]])) d[[cn]] <- droplevels(d[[cn]])
    if (is.factor(d$value)) d$value <- droplevels(d$value)
    constant <- m$covs[vapply(m$covs, function(cn) length(unique(d[[cn]])) < 2, logical(1))]
    if (length(constant) > 0) {
      message("'", m$label, "': covariate(s) with only one value in these patients left out: ",
              paste(covars[constant], collapse = ", "))
      skipped_covars <- unique(c(skipped_covars, unname(covars[constant])))
      m$covs <- setdiff(m$covs, constant)
      if (length(m$covs) == 0) {
        setTxtProgressBar(pb, i)
        next
      }
      m$adjusted_for <- paste(covars[m$covs], collapse = " + ")
    }
    n_ev <- count_events(d)
    if (nrow(d) < 2 || n_ev == 0 || length(unique(d$value)) < 2) {
      message("'", m$label, "' skipped: too few patients, events or values of '", var, "' (n = ", nrow(d), ").")
      setTxtProgressBar(pb, i)
      next
    }

    fit <- fit_cox_helper(paste(c("value", m$covs), collapse = " + "), d)
    if (is.null(fit)) {
      setTxtProgressBar(pb, i)
      next
    }
    s <- summary(fit)
    coefs <- s$coefficients
    conf <- s$conf.int
    rows <- rownames(coefs)[term_idx(fit, "value")]
    hr <- coefs[rows, "exp(coef)"]

    # Unadjusted model on the same patients (reference for the % change)
    covar_p <- NA_real_
    hr_crude <- rep(NA_real_, length(rows))
    if (length(m$covs) > 0) {
      fit0 <- fit_cox_helper("value", d)
      if (!is.null(fit0)) {
        hr_crude <- unname(exp(coef(fit0))[rows])
        covar_p <- nested_p(fit0, fit, m$covs)
      }
    }
    pct_change <- (hr / hr_crude - 1) * 100

    interaction_p <- NA_real_
    interaction_unstable <- NA
    if (test_interaction && length(m$covs) == 1) {
      fit_int <- suppressWarnings(fit_cox_helper(paste0("value * ", m$covs), d))
      if (!is.null(fit_int)) {
        interaction_p <- nested_p(fit, fit_int, paste0("value:", m$covs))
        interaction_unstable <- is_unstable(fit_int)
      }
    }

    n_params <- sum(!is.na(coef(fit)))

    results_list[[length(results_list) + 1]] <- data.frame(
      "variable"                    = var,
      "term"                        = if (is.factor(d$value)) sub("^value", "", rows) else var,
      "baseline_group"              = if (is.factor(d$value)) levels(d$value)[1] else NA_character_,
      "model"                       = m$label,
      "adjusted_for"                = m$adjusted_for,
      "coef"                        = coefs[rows, "coef"],
      "hazard ratio (exp(coef))"    = hr,
      "se(coef)"                    = coefs[rows, "se(coef)"],
      "ci_lower"                    = conf[rows, "lower .95"],
      "ci_upper"                    = conf[rows, "upper .95"],
      unscaled_hr(coefs[rows, "coef"], conf[rows, "lower .95"], conf[rows, "upper .95"], sd = value_sd),
      "p-value"                     = coefs[rows, "Pr(>|z|)"],
      "HR_unadjusted_same_patients" = hr_crude,
      "pct_change_HR"               = pct_change,
      "potential_confounder"        = if (length(m$covs) > 0) abs(pct_change) >= change_threshold else NA,
      "covariate_p"                 = covar_p,
      "interaction_p"               = interaction_p,
      "unstable_fit"                = is_unstable(fit),
      "interaction_unstable_fit"    = interaction_unstable,
      "n"                           = nrow(d),
      "n_events"                    = n_ev,
      "n_params"                    = n_params,
      "events_per_param"            = round(n_ev / n_params, 1),
      check.names                   = FALSE,
      stringsAsFactors              = FALSE
    )
    setTxtProgressBar(pb, i)
  }

  close(pb)

  if (length(results_list) == 0) {
    message("No Cox models successfully ran.")
    return(data.frame())
  }

  results_df <- as.data.frame(data.table::rbindlist(results_list, use.names = TRUE)) %>%
    add_significance(p.col = "p-value", output.col = "p_symbol")
  attr(results_df, "skipped_covariates") <- skipped_covars

  if (length(unique(results_df$n)) > 1) {
    message("Note: models use different patients (n = ", paste(unique(results_df$n), collapse = ", "),
            "); pct_change_HR compares with the unadjusted model on the same patients.")
  }
  if (any(results_df$unstable_fit | results_df$interaction_unstable_fit %in% TRUE)) {
    message("Note: some models have near-infinite coefficients (sparse covariate groups); ",
            "see unstable_fit / interaction_unstable_fit.")
  }
  if (any(results_df$events_per_param < 10)) {
    message("Note: some models have < 10 events per parameter; estimates may be unstable.")
  }
  if (any(results_df$potential_confounder %in% TRUE)) {
    message("HR changed >= ", change_threshold, "% after adjustment for: ",
            paste(unique(results_df$adjusted_for[results_df$potential_confounder %in% TRUE]), collapse = ", "))
  }

  if (!is.na(filename)) {
    openxlsx::write.xlsx(results_df, filename)
  }

  return(results_df)
}

#' Follow-up time metrics for reporting (e.g. "median follow-up was ...")
#'
#' One row per subject with a follow-up time column and a status column that is 0/1,
#' logical, or a factor/character with a censoring level (`censored_level`).
#'
#' Reported per group (plus Overall):
#' - median follow-up by reverse Kaplan-Meier (Schemper & Smith) with 95\% CI:
#'   any event censors follow-up, censoring is the "event" (see `competing`)
#' - median (IQR, range) of observed times: all patients, censored patients only,
#'   and patients with an event only (descriptive, conditional on having the
#'   event; restricted to `event_of_interest` if given)
#' - total person-time
#' - cumulative incidence with 95\% CI at chosen `timepoints` (optional)
#' - Clark's completeness index C (optional): total observed / total potential
#'   follow-up, potential = cutoff_date - start date for censored patients and the
#'   observed time for patients with an event
#'
#' @param data data.frame (one row per patient)
#' @param time_col numeric follow-up time column, in `time_unit`
#' @param status_col status column: 0/1, TRUE/FALSE, or factor/character
#' @param censored_level for factor/character status: the level(s) meaning
#'   censored, e.g. c("censored", "Event_free", "Alive"). Exactly one of them must occur
#'   in the status levels.
#' @param event_of_interest optional event level (factor/character status only),
#'   e.g. "relapse". `n_events_of_interest` and `observed_events` are
#'   restricted to that event; other event levels are competing events
#'   (`n_competing`). NULL = all events pooled.
#' @param competing how competing events enter the follow-up metrics (reverse
#'   KM, n_censored, observed_censored, Clark's C) when `event_of_interest` is set:
#'   "end_followup" (default, competing-risk view): a competing event ends
#'   follow-up like an event, so these metrics equal the all-events version;
#'   "censored" (cause-specific view): competing events count as censored, i.e.
#'   censoring in reverse KM and potential follow-up up to `cutoff_date`.
#'   Ignored when `event_of_interest` is NULL. Does not affect the cumulative
#'   incidence, which always treats other events as competing.
#' @param timepoints optional numeric vector of timepoints, in `unit` (e.g.
#'   c(6, 12) with unit = "months"). Adds per timepoint the cumulative incidence
#'   (\%) with 95\% CI and the number at risk: Aalen-Johansen via
#'   tidycmprsk::cuminc() (as in plot_cuminc_model()) for `event_of_interest`
#'   with the other event levels as competing events, or 1 - KM of any event
#'   when `event_of_interest` is NULL. NA beyond the last follow-up time.
#' @param group optional grouping column; patients with a missing group are only
#'   counted in Overall
#' @param time_unit unit of `time_col`
#' @param unit unit used for reporting
#' @param start_date,cutoff_date start date column name (e.g. "date of infusion")
#'   and the administrative cutoff date (a single date). Both needed for Clark's C.
#' @param digits decimals in the reported numbers
#' @param filename optional .xlsx path for the summary table
#' @return data.frame with one row per group (Overall first)
#' @export
calc_followup_metrics <- function(data,
                                  time_col,
                                  status_col,
                                  censored_level = "censored",
                                  event_of_interest = NULL,
                                  competing = c("end_followup", "censored"),
                                  timepoints = NULL,
                                  group = NULL,
                                  time_unit = c("years", "months", "weeks", "days"),
                                  unit = c("years", "months", "weeks", "days"),
                                  start_date = NULL,
                                  cutoff_date = NULL,
                                  digits = 1,
                                  filename = NA) {
  time_unit <- match.arg(time_unit)
  unit <- match.arg(unit)
  competing <- match.arg(competing)
  days_per <- c(days = 1, weeks = 7, months = 365.25 / 12, years = 365.25)

  df <- as.data.frame(data)
  missing_cols <- setdiff(c(time_col, status_col, group, start_date), names(df))
  if (length(missing_cols) > 0) {
    stop("Missing column(s): ", paste(missing_cols, collapse = ", "))
  }
  if (!is.numeric(df[[time_col]])) {
    stop("`time_col` must be numeric (in `time_unit`).")
  }

  # --- Follow-up time in the reporting unit ---
  df$.fu_time <- df[[time_col]] * days_per[[time_unit]] / days_per[[unit]]
  if (any(df$.fu_time < 0, na.rm = TRUE)) {
    warning("Negative follow-up times in `", time_col, "`; check the input data.")
  }

  # --- Status as 0 = censored, 1 = any event ---
  status <- df[[status_col]]
  if (is.factor(status) || is.character(status)) {
    lvls <- if (is.factor(status)) levels(status) else unique(stats::na.omit(status))
    cens <- intersect(censored_level, lvls)
    if (length(cens) != 1) {
      stop("Status `", status_col, "` (levels: ", paste(lvls, collapse = ", "),
           "): `censored_level` must match exactly one level.")
    }
    df$.event <- ifelse(is.na(status), NA_integer_, as.integer(as.character(status) != cens))
    if (!is.null(event_of_interest)) {
      if (length(event_of_interest) != 1 || !event_of_interest %in% setdiff(lvls, cens)) {
        stop("`event_of_interest` must be one event level of `", status_col, "`: ",
             paste(setdiff(lvls, cens), collapse = ", "))
      }
      df$.event_interest <- as.integer(as.character(status) %in% event_of_interest)
    } else {
      df$.event_interest <- df$.event
    }
  } else if (is.logical(status) || all(status %in% c(0, 1, NA))) {
    if (!is.null(event_of_interest)) stop("`event_of_interest` needs a factor/character status.")
    df$.event <- as.integer(status)
    df$.event_interest <- df$.event
  } else {
    stop("Numeric status `", status_col, "` must be 0/1 (0 = censored).")
  }

  # --- Which events end follow-up (reverse KM, censored counts, Clark's C) ---
  # end_followup: any event (incl. competing) ends follow-up
  # censored:     only the event of interest ends follow-up; competing = censored
  df$.fu_event <- if (competing == "censored") df$.event_interest else df$.event

  # --- Status for cumulative incidence (censoring level first) ---
  # With event_of_interest: all event levels kept, so other events are competing
  # (Aalen-Johansen). Without: all events pooled into "event" (= 1 - KM).
  if (!is.null(event_of_interest)) {
    cif_target <- event_of_interest
    df$.cif_status <- factor(as.character(status), levels = c(cens, setdiff(lvls, cens)))
  } else {
    cif_target <- "event"
    df$.cif_status <- factor(ifelse(df$.event == 1, "event", "censored"),
                             levels = c("censored", "event"))
  }
  if (!is.null(timepoints)) {
    check_suggested("tidycmprsk", "calc_followup_metrics(timepoints = ...)")
    if (!is.numeric(timepoints) || any(is.na(timepoints)) || any(timepoints <= 0)) {
      stop("`timepoints` must be positive numbers (in `unit`).")
    }
    timepoints <- sort(unique(timepoints))
  }

  # --- Potential follow-up for Clark's C ---
  calc_completeness <- !is.null(cutoff_date)
  if (calc_completeness) {
    if (is.null(start_date)) stop("`cutoff_date` needs `start_date` (e.g. \"date of infusion\").")
    if (length(cutoff_date) != 1) stop("`cutoff_date` must be a single date.")
    potential_cens <- as.numeric(as.Date(cutoff_date) - as.Date(df[[start_date]])) / days_per[[unit]]
    if (any(df$.fu_event == 0 & df$.fu_time > potential_cens + 1e-8, na.rm = TRUE)) {
      warning("Some censored follow-up extends past `cutoff_date`; capped at the cutoff for Clark's C. ",
              "Use the cutoff date of the follow-up data.")
    }
    df$.potential_time <- ifelse(df$.fu_event == 1, df$.fu_time, potential_cens)
  } else {
    df$.potential_time <- NA_real_
  }

  fmt <- function(x) formatC(x, format = "f", digits = digits)
  fmt_iqr_range <- function(x) {
    if (length(x) == 0) return(NA_character_)
    q <- stats::quantile(x, c(0.25, 0.5, 0.75), names = FALSE)
    sprintf("%s (IQR %s-%s; range %s-%s)", fmt(q[2]), fmt(q[1]), fmt(q[3]), fmt(min(x)), fmt(max(x)))
  }

  summarize_subset <- function(sub, label) {
    ok <- !is.na(sub$.fu_time) & !is.na(sub$.event)
    n_excluded <- sum(!ok)
    sub <- sub[ok, , drop = FALSE]
    x <- sub$.fu_time
    n <- nrow(sub)

    rkm_med <- rkm_lcl <- rkm_ucl <- NA_real_
    if (n > 0 && any(sub$.fu_event == 0)) {
      # Reverse Kaplan-Meier: censoring is the event, events censor follow-up
      rkm <- summary(survival::survfit(survival::Surv(x, 1 - sub$.fu_event) ~ 1))$table
      rkm_med <- unname(rkm["median"])
      rkm_lcl <- unname(rkm["0.95LCL"])
      rkm_ucl <- unname(rkm["0.95UCL"])
    }

    clark <- NA_real_
    if (calc_completeness && n > 0) {
      pot <- sub$.potential_time
      obs <- pmin(x, pot)
      keep <- !is.na(pot) & !is.na(obs)
      if (sum(pot[keep]) > 0) clark <- sum(obs[keep]) / sum(pot[keep])
    }

    q <- if (n > 0) stats::quantile(x, c(0.25, 0.5, 0.75), names = FALSE) else rep(NA_real_, 3)
    person_time <- sum(x)

    # Cumulative incidence of the event of interest at each timepoint (95% CI),
    # same estimator as plot_cuminc_model(); NA beyond the last follow-up time
    cif_cols <- list()
    if (!is.null(timepoints)) {
      est <- lcl <- ucl <- nrisk <- rep(NA_real_, length(timepoints))
      if (n > 0 && any(sub$.cif_status %in% cif_target)) {
        st <- sub$.cif_status
        lv <- levels(st)
        st <- factor(st, levels = c(lv[1], lv[-1][lv[-1] %in% as.character(st)]))  # cuminc fails on empty levels
        fit <- tidycmprsk::cuminc(survival::Surv(time, status) ~ 1,
                                  data = data.frame(time = x, status = st), conf.level = 0.95)
        tb <- tidycmprsk::tidy(fit, times = timepoints)
        tb <- tb[tb$outcome == cif_target, ]
        idx <- match(timepoints, tb$time)
        est <- tb$estimate[idx]; lcl <- tb$conf.low[idx]; ucl <- tb$conf.high[idx]
        nrisk <- tb$n.risk[idx]
      } else if (n > 0) {
        # no events of interest: incidence 0 up to the last follow-up, CI not estimable
        est <- ifelse(timepoints <= max(x), 0, NA_real_)
        nrisk <- vapply(timepoints, function(t) sum(x >= t), numeric(1))
      }
      for (i in seq_along(timepoints)) {
        nm <- paste0("cuminc_", format(timepoints[i], trim = TRUE), unit)
        cif_cols[[paste0(nm, "_pct")]] <- round(100 * est[i], 1)
        cif_cols[[paste0(nm, "_lcl")]] <- round(100 * lcl[i], 1)
        cif_cols[[paste0(nm, "_ucl")]] <- round(100 * ucl[i], 1)
        cif_cols[[paste0(nm, "_n_at_risk")]] <- nrisk[i]
        cif_cols[[paste0(nm, "_text")]] <- if (is.na(est[i])) NA_character_ else if (is.na(lcl[i])) {
          sprintf("%.1f%%", 100 * est[i])
        } else {
          sprintf("%.1f%% (95%% CI %.1f-%.1f%%)", 100 * est[i], 100 * lcl[i], 100 * ucl[i])
        }
      }
    }

    text <- if (!is.na(rkm_med)) {
      sprintf("Median follow-up %s %s (95%% CI %s-%s; reverse Kaplan-Meier); total %s person-%s",
              fmt(rkm_med), unit, fmt(rkm_lcl), ifelse(is.na(rkm_ucl), "NR", fmt(rkm_ucl)),
              fmt(person_time), sub("s$", "", unit))
    } else {
      NA_character_
    }

    out <- data.frame(
      group = label,
      n = n,
      event_of_interest = if (is.null(event_of_interest)) "any" else event_of_interest,
      competing = if (is.null(event_of_interest)) NA_character_ else competing,
      n_events = sum(sub$.event == 1),
      n_events_of_interest = sum(sub$.event_interest == 1),
      n_competing = sum(sub$.event == 1 & sub$.event_interest == 0),
      n_censored = sum(sub$.fu_event == 0),
      n_excluded_missing = n_excluded,
      reverse_km_median = round(rkm_med, digits),
      reverse_km_lcl = round(rkm_lcl, digits),
      reverse_km_ucl = round(rkm_ucl, digits),
      observed_median = round(q[2], digits),
      observed_q25 = round(q[1], digits),
      observed_q75 = round(q[3], digits),
      observed_min = if (n > 0) round(min(x), digits) else NA_real_,
      observed_max = if (n > 0) round(max(x), digits) else NA_real_,
      observed_all = fmt_iqr_range(x),
      observed_censored = fmt_iqr_range(x[sub$.fu_event == 0]),
      observed_events = fmt_iqr_range(x[sub$.event_interest == 1]),
      total_person_time = round(person_time, digits),
      clark_completeness_pct = round(clark * 100, 1),
      unit = unit,
      manuscript_text = text,
      stringsAsFactors = FALSE
    )
    if (length(cif_cols) > 0) out <- cbind(out, as.data.frame(cif_cols, check.names = FALSE))
    out
  }

  rows <- list(summarize_subset(df, "Overall"))
  if (!is.null(group)) {
    grp <- df[[group]]
    if (any(is.na(grp))) {
      message(sum(is.na(grp)), " patient(s) with missing `", group, "` are only counted in Overall.")
    }
    grp_levels <- if (is.factor(grp)) levels(droplevels(grp)) else sort(unique(stats::na.omit(grp)))
    rows <- c(rows, lapply(grp_levels, function(g) {
      summarize_subset(df[!is.na(grp) & grp == g, , drop = FALSE], as.character(g))
    }))
  }
  summary_tbl <- do.call(rbind, rows)
  rownames(summary_tbl) <- NULL

  if (!is.na(filename)) {
    openxlsx::write.xlsx(summary_tbl, filename)
  }

  return(summary_tbl)
}

#' Drop event levels without patients from a competing-risk status factor
#'
#' Always keeps the first (censoring) level. Needed because tidycmprsk::cuminc()
#' fails on an empty event level (e.g. "Deceased" when no patient died first).
#'
#' @param status competing-risk status (factor with the censoring level first);
#'   non-factors are returned unchanged
#' @return `status` with unused event levels removed
#' @export
drop_empty_event_levels <- function(status) {
  if (!is.factor(status)) return(status)
  lv <- levels(status)
  present <- lv[-1][lv[-1] %in% as.character(status)]
  factor(status, levels = c(lv[1], present))
}
