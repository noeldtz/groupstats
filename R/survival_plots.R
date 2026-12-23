# Kaplan-Meier and cumulative incidence (competing risks) plots with log-rank / Gray's
# test p-values and risk tables. Moved from the CAR T-cell PhD analysis pipeline
# (groupstats 0.10.0). Need the suggested packages survminer (Kaplan-Meier) and
# tidycmprsk, ggsurvfit and ggsci (cumulative incidence).

#' Save a survival curve with risk table (.pdf, .png or .jpg; otherwise .pdf is appended)
#'
#' @param p ggsurvplot or ggsurvfit object
#' @param file file path
#' @param width,height size in mm
#' @param rds TRUE = also save the plot object next to the file as .rds (as in save_plot();
#'   default: the option groupstats.save_rds), with the size in the attribute groupstats_size
#' @noRd
save_curve <- function(p, file, width, height, rds = getOption("groupstats.save_rds", FALSE)) {
  if (!(isTRUE(rds) || isFALSE(rds))) stop("`rds` must be TRUE or FALSE.")
  ext <- tolower(tools::file_ext(file))
  if (ext %in% c("png", "jpg", "jpeg")) {
    png(file, width = width, height = height, res = 300, units = "mm")
  } else {
    file <- if (ext == "pdf") file else paste0(file, ".pdf")
    pdf(file, width = width / 25.4, height = height / 25.4)
  }
  on.exit(dev.off())
  print(p)
  if (rds) {
    attr(p, "groupstats_size") <- c(width = width, height = height)
    saveRDS(p, paste0(tools::file_path_sans_ext(file), ".rds"))
  }
}

#' Theme of the survival curves: the option groupstats.theme (plot_theme()), otherwise the
#' survminer theme
#' @noRd
curve_theme <- function() {
  if (is.null(getOption("groupstats.theme"))) survminer::theme_survminer() else plot_theme()
}

#' Colours of the curves, one per group, from a named or unnamed `palette`
#'
#' A named palette needs a colour for every group; an unnamed one is used in the order of
#' the groups and needs at least as many colours as groups. Stops otherwise.
#' @noRd
curve_colours <- function(palette, groups) {
  if (is.null(names(palette))) {
    if (length(palette) < length(groups)) {
      stop("`palette` has ", length(palette), " colour(s) for ", length(groups), " groups.")
    }
    return(stats::setNames(palette[seq_along(groups)], groups))
  }
  missing <- setdiff(groups, names(palette))
  if (length(missing) > 0) stop("`palette` has no colour for the group(s): ", paste(missing, collapse = ", "))
  palette[groups]
}

#' Kaplan-Meier plot, optionally stratified, with log-rank p-value
#'
#' A numeric `group_col` is split into High/Low at the median or at the optimal
#' cutpoint (survminer::surv_cutpoint); a categorical one can have small groups
#' combined into "Other" or removed. Rows with missing time/status/group are
#' dropped and the numbers missing/removed are shown in the subtitle.
#'
#' @param data data.frame, one row per subject
#' @param time_col survival time column
#' @param status_col 0/1 status column
#' @param group_col optional grouping column (NULL = one curve)
#' @param method split of a numeric `group_col`: "median" or "optimum"
#' @param min_group_obs optional minimum number of patients per category
#' @param small_group_action "combine" = merge small categories into "Other",
#'   "remove" = drop them
#' @param save_path optional file path (.pdf, .png, .jpg; otherwise .pdf is appended)
#' @param time_max x-axis maximum (NULL = longest follow-up, rounded up)
#' @param y_min y-axis minimum
#' @param time_interval spacing of the x-axis breaks and risk table
#' @param time_unit unit shown in the x-axis label
#' @param conf_interval TRUE = show confidence bands
#' @param risk_table TRUE = add a number-at-risk table
#' @param ylab y-axis label
#' @param title plot title (default "Survival Stratified by <group_col>")
#' @param palette colours of the groups (only with `group_col`): named by group (every group
#'   needs a colour; a numeric `group_col` gives the groups "High" and "Low" with the median
#'   split, "high" and "low" with the optimum split; small groups combined give "Other") or
#'   unnamed, in the order of the groups. NULL = the "jco" palette.
#' @return ggsurvplot object
#' @export
plot_km_model <- function(data,
                          time_col, 
                          status_col, 
                          group_col = NULL, 
                          method = c("median", "optimum"), 
                          min_group_obs = NULL, 
                          small_group_action = c("combine", "remove"),
                          save_path = NULL,
                          time_max = NULL,
                          y_min = 0,
                          time_interval = 1,
                          time_unit = "Years",
                          conf_interval = TRUE,
                          risk_table = TRUE,
                          ylab = NULL,
                          title = NULL,
                          palette = NULL) {
  
  small_group_action <- match.arg(small_group_action)
  method <- match.arg(method)
  check_suggested("survminer", "plot_km_model()")
  if (!is.null(palette) && is.null(group_col)) stop("`palette` colours the groups; give `group_col`.")
  
  df <- as.data.frame(data)
  n_obs <- nrow(df)
  
  # 1. Standardize column renaming upfront
  if (!is.null(group_col)) {
    rename_args <- c(
      "time"   = time_col,
      "status" = status_col,
      "group"  = group_col
    )
  } else {
    rename_args <- c(
      "time"   = time_col,
      "status" = status_col
    )
  }
  
  rename_args <- rename_args[rename_args != names(rename_args)]
  # Drop other columns that already carry an internal name; they would make the rename fail
  clashing_cols <- setdiff(intersect(names(rename_args), names(df)), rename_args)
  df <- df[, !names(df) %in% clashing_cols, drop = FALSE]

  df <- df %>%
    rename(all_of(rename_args))

  # Drop NAs across required model columns
  if (!is.null(group_col)) {
    df <- df %>%
      drop_na(time, status, group)
  } else {
    df <- df %>%
      drop_na(time, status)
  }
  
  n_obs_remaining <- nrow(df)
  n_obs_missing <- n_obs - n_obs_remaining
  n_obs_rem <- 0
  
  # 2. Handle grouping and optional cutpoints using dplyr chains
  if (!is.null(group_col)) {
    if (is.numeric(df$group)) {
      if (method == "optimum") {
        res.cut <- survminer::surv_cutpoint(df, time = "time", event = "status", variables = "group")
        res.cat <- survminer::surv_categorize(res.cut)
        df$group <- res.cat$group
        message(paste("-> Split numeric variable", group_col, "by optimal cutpoint."))
      } else {
        med_val <- median(df$group, na.rm = TRUE)
        df <- df %>%
          mutate(
            group = if_else(group > med_val, "High", "Low"),
            group = as.factor(group)
          )
        message(paste("-> Split numeric variable", group_col, "by median value:", round(med_val, 2)))
      }
    } else {
      # Categorical grouping handling via dplyr
      df <- df %>%
        mutate(group = as.character(group))
      
      if (!is.null(min_group_obs)) {
        group_counts <- df %>%
          dplyr::filter(!is.na(group)) %>%
          count(group, name = "group_n")
        
        small_cats <- group_counts %>%
          dplyr::filter(group_n < min_group_obs) %>%
          pull(group)
        
        if (length(small_cats) > 0) {
          if (small_group_action == "combine") {
            df <- df %>%
              mutate(group = if_else(group %in% small_cats, "Other", group))
            message(paste("-> Group(s) with <", min_group_obs, " observations collapsed into 'Other':", paste(small_cats, collapse = ", ")))
          } else if (small_group_action == "remove") {
            df <- df %>%
              dplyr::filter(!group %in% small_cats)
            message(paste("-> Group(s) with <", min_group_obs, " observations removed:", paste(small_cats, collapse = ", ")))
            n_obs_remaining_fin <- nrow(df)
            n_obs_rem <- n_obs_remaining - n_obs_remaining_fin
          }
        }
      }
      df <- df %>%
        mutate(group = as.factor(group))
    }
    
    surv_formula <- as.formula("Surv(time, status) ~ group")
    legend_title <- group_col
  } else {
    df <- df %>%
      drop_na(time, status)
    
    surv_formula <- as.formula("Surv(time, status) ~ 1")
    legend_title <- "1"
  }
  
  parts <- c(
    if (n_obs_missing > 0) paste("Missing data: n =", n_obs_missing),
    if (n_obs_rem > 0)     paste("Small groups removed: n =", n_obs_rem)
  )
  
  if(n_obs_missing > 0 & n_obs_rem > 0){
    plot_subtitle <- paste(parts, collapse = ", ")
  } else if(n_obs_missing ==0  & n_obs_rem == 0) {
    plot_subtitle <- ""
  } else {
    plot_subtitle <- parts[1]
  }
  
  # 3. Fit the survival model
  fit <- survfit(surv_formula, data = df)
  fit$call$formula <- surv_formula
  
  # Determine max x-axis limit
  if (length(time_max) == 0 || is.null(time_max)) {
    x_max <- ceiling(max(df$time, na.rm = TRUE))
  } else {
    x_max <- time_max
  }
  
  # Generate title
  if (!is.null(group_col) && is.null(title)) {
    plot_title <- paste("Survival Stratified by", group_col)
  } else {
    plot_title <- title
  }
  
  # colours of the curves, in the order of the strata
  curve_palette <- if (is.null(palette)) "jco" else {
    groups <- if (is.factor(df$group)) levels(df$group) else sort(unique(as.character(df$group)))
    unname(curve_colours(palette, groups))
  }

  # height (mm) of the curve and of the risk table (one row per group)
  curve_mm <- 133
  table_mm <- 45 + 7 * max(0, length(fit$strata) - 3)
  
  # 4. Generate the ggsurvplot
  if (!is.null(group_col)) {
    if (!is.null(fit$strata)) {
      names(fit$strata) <- gsub(".*=", "", names(fit$strata))
    }
    p <- survminer::ggsurvplot(
      fit,
      data = df,
      title = plot_title,
      subtitle = plot_subtitle,
      pval = TRUE,            
      risk.table = risk_table,
      risk.table.height = table_mm / (curve_mm + table_mm),
      conf.int = conf_interval,       
      legend.title = legend_title,
      xlab = paste0("Time (", time_unit, ")"),
      ylab = ylab,
      palette = curve_palette,
      font.submain = c(10, "italic", "black"),
      ggtheme = curve_theme(),
      tables.theme = curve_theme(),
      xlim = c(0, x_max),
      ylim = c(y_min, 1),
      break.time.by = time_interval
    )
  } else {
    p <- survminer::ggsurvplot(
      fit,
      data = df,
      title = plot_title,
      subtitle = plot_subtitle,
      pval = TRUE,            
      risk.table = risk_table,
      risk.table.height = table_mm / (curve_mm + table_mm),
      conf.int = conf_interval,  
      legend = "none",
      xlab = paste0("Time (", time_unit, ")"),
      ylab = ylab,
      palette = "jco",
      font.submain = c(10, "italic", "black"),
      ggtheme = curve_theme(),
      tables.theme = curve_theme(),
      xlim = c(0, x_max),
      ylim = c(y_min, 1),
      break.time.by = time_interval
    )
  }
  p$table <- p$table + ggplot2::ylab("Group")

  # 5. Save plot if save_path is provided
  if (!is.null(save_path)) {
    # wider for long legends and titles, higher for more groups in the risk table
    width <- max(203, plot_size(p$plot, panel_width = 150)[1])
    save_curve(p, save_path, width = width, height = curve_mm + table_mm)
    message(paste("-> Successfully saved plot to:", save_path))
  }
  
  return(p)
}

#' Cumulative incidence plot (competing risks), optionally stratified, with Gray's test
#'
#' Aalen-Johansen cumulative incidence via tidycmprsk::cuminc() and ggsurvfit.
#' Grouping, small-group handling and missing-data subtitle as in plot_km_model().
#' Empty event levels are dropped first (cuminc fails on them).
#'
#' @param data data.frame, one row per subject
#' @param time_col time column
#' @param status_col competing-risk status factor (censoring level first)
#' @param group_col optional grouping column (NULL = one curve)
#' @param event_of_interest event level to plot (NULL = all/first event, as ggcuminc does);
#'   also used for the Gray's test p-value and the optimal-cutpoint split
#' @param method split of a numeric `group_col`: "median" or "optimum" (the
#'   optimum uses `event_of_interest` vs everything else as a binary proxy)
#' @param min_group_obs optional minimum number of patients per category
#' @param small_group_action "combine" = merge small categories into "Other",
#'   "remove" = drop them
#' @param pval TRUE = annotate Gray's test p-value (only with `group_col`)
#' @param pval_coord c(x, y) position of the p-value text
#' @param save_path optional file path (.pdf, .png, .jpg; otherwise .pdf is appended)
#' @param time_max x-axis maximum (NULL = longest follow-up, rounded up)
#' @param y_max y-axis maximum
#' @param time_interval spacing of the x-axis breaks
#' @param time_unit unit shown in the x-axis label
#' @param conf_interval TRUE = show confidence bands
#' @param risk_table TRUE = add a number-at-risk table
#' @param ylab y-axis label
#' @param title plot title (default "Cumulative Incidence [Stratified by <group_col>]")
#' @param palette colours of the groups (only with `group_col`): named by group (every group
#'   needs a colour; a numeric `group_col` gives the groups "High" and "Low" with the median
#'   split, "high" and "low" with the optimum split; small groups combined give "Other") or
#'   unnamed, in the order of the groups. NULL = the "jco" palette.
#' @return ggplot object
#' @export
plot_cuminc_model <- function(data,
                              time_col, 
                              status_col, 
                              group_col = NULL, 
                              event_of_interest = NULL, 
                              method = c("median", "optimum"), 
                              min_group_obs = NULL,
                              small_group_action = c("combine", "remove"),
                              pval = TRUE,             # Control whether to display p-value
                              pval_coord = c(0, 0.90), # Custom (x, y) location for p-value
                              save_path = NULL,
                              time_max = NULL,
                              y_max = 1,
                              time_interval = 1,
                              time_unit = "Days",
                              conf_interval = TRUE,
                              risk_table = TRUE,
                              ylab = "Cumulative Incidence",
                              title = NULL,
                              palette = NULL) {
  
  small_group_action <- match.arg(small_group_action)
  method <- match.arg(method)
  check_suggested(c("tidycmprsk", "ggsurvfit", "ggsci", "survminer"), "plot_cuminc_model()")
  if (!is.null(palette) && is.null(group_col)) stop("`palette` colours the groups; give `group_col`.")
  
  df <- as.data.frame(data)
  n_obs <- nrow(df)
  
  # 1. Standardize column renaming upfront
  if (!is.null(group_col)) {
    rename_args <- c(
      "time"   = time_col,
      "status" = status_col,
      "group"  = group_col
    )
  } else {
    rename_args <- c(
      "time"   = time_col,
      "status" = status_col
    )
  }
  
  rename_args <- rename_args[rename_args != names(rename_args)]
  # Drop other columns that already carry an internal name; they would make the rename fail
  clashing_cols <- setdiff(intersect(names(rename_args), names(df)), rename_args)
  df <- df[, !names(df) %in% clashing_cols, drop = FALSE]

  df <- df %>%
    rename(all_of(rename_args))

  # Drop NAs across required model columns via tidyr
  if (!is.null(group_col)) {
    df <- df %>%
      drop_na(time, status, group)
  } else {
    df <- df %>%
      drop_na(time, status)
  }

  # cuminc() fails on event levels without any patients (e.g. no deaths)
  df$status <- drop_empty_event_levels(df$status)
  if (!is.null(event_of_interest) && is.factor(df$status) && !event_of_interest %in% levels(df$status)[-1]) {
    stop("event_of_interest '", event_of_interest, "' does not occur in ", status_col, ". Events present: ",
         paste(levels(df$status)[-1], collapse = ", "))
  }

  n_obs_remaining <- nrow(df)
  n_obs_missing <- n_obs - n_obs_remaining
  n_obs_rem <- 0
  
  # 2. Handle grouping and optional cutpoints using dplyr chains
  if (!is.null(group_col)) {
    if (is.numeric(df$group)) {
      if (method == "optimum") {
        # Workaround for competing risks: temporarily binarize status for surv_cutpoint
        df_temp <- df
        df_temp$binary_status <- ifelse(df_temp$status == event_of_interest, 1, 0)
        res.cut <- survminer::surv_cutpoint(df_temp, time = "time", event = "binary_status", variables = "group")
        res.cat <- survminer::surv_categorize(res.cut)
        df$group <- res.cat$group
        message(paste("-> Split numeric variable", group_col, "by optimal cutpoint (using binary proxy for competing risks)."))
      } else {
        med_val <- median(df$group, na.rm = TRUE)
        df <- df %>%
          mutate(
            group = if_else(group > med_val, "High", "Low"),
            group = as.factor(group)
          )
        message(paste("-> Split numeric variable", group_col, "by median value:", round(med_val, 2)))
      }
    } else {
      # Categorical grouping handling via dplyr
      df <- df %>%
        mutate(group = as.character(group))
      
      if (!is.null(min_group_obs)) {
        group_counts <- df %>%
          dplyr::filter(!is.na(group)) %>%
          count(group, name = "group_n")
        
        small_cats <- group_counts %>%
          dplyr::filter(group_n < min_group_obs) %>%
          pull(group)
        
        if (length(small_cats) > 0) {
          if (small_group_action == "combine") {
            df <- df %>%
              mutate(group = if_else(group %in% small_cats, "Other", group))
            message(paste("-> Group(s) with <", min_group_obs, " observations collapsed into 'Other':", paste(small_cats, collapse = ", ")))
          } else if (small_group_action == "remove") {
            df <- df %>%
              dplyr::filter(!group %in% small_cats)
            message(paste("-> Group(s) with <", min_group_obs, " observations removed:", paste(small_cats, collapse = ", ")))
            n_obs_remaining_fin <- nrow(df)
            n_obs_rem <- n_obs_remaining - n_obs_remaining_fin
          }
        }
      }
      df <- df %>%
        mutate(group = as.factor(group))
    }
    
    cuminc_formula <- as.formula("survival::Surv(time, status) ~ group")
    legend_title <- group_col
  } else {
    cuminc_formula <- as.formula("survival::Surv(time, status) ~ 1")
    legend_title <- "1"
  }
  
  # Build subtitle parts dynamically using \n
  parts <- c(
    if (n_obs_missing > 0) paste("Missing data: n =", n_obs_missing),
    if (n_obs_rem > 0)     paste("Small groups removed: n =", n_obs_rem)
  )
  
  if(n_obs_missing > 0 & n_obs_rem > 0){
    plot_subtitle <- paste(parts, collapse = ", ")
  } else if(n_obs_missing ==0  & n_obs_rem == 0) {
    plot_subtitle <- ""
  } else {
    plot_subtitle <- parts[1]
  }
  
  # 3. Fit cumulative incidence model (automatically computes Gray's test)
  fit <- tidycmprsk::cuminc(cuminc_formula, data = df, conf.level = 0.95)
  
  # Determine max x-axis limit
  if (length(time_max) == 0 || is.null(time_max)) {
    x_max <- ceiling(max(df$time, na.rm = TRUE))
  } else {
    x_max <- time_max
  }
  
  # Generate default title if none provided
  if (!is.null(group_col) && is.null(title)) {
    plot_title <- paste("Cumulative Incidence Stratified by", group_col)
  } else if (is.null(title)) {
    plot_title <- "Cumulative Incidence"
  } else {
    plot_title <- title
  }
  
  # colours of the curves
  curve_scales <- if (is.null(palette)) list(ggsci::scale_color_jco(), ggsci::scale_fill_jco()) else {
    groups <- if (is.factor(df$group)) levels(df$group) else sort(unique(as.character(df$group)))
    cols <- curve_colours(palette, groups)
    list(scale_colour_manual(values = cols), scale_fill_manual(values = cols))
  }

  # 4. Build base ggcuminc plot
  p <- ggsurvfit::ggcuminc(fit, outcome = event_of_interest) +
    labs(
      title = plot_title,
      subtitle = plot_subtitle,
      x = paste0("Time (", time_unit, ")"),
      y = ylab,
      color = legend_title,
      fill = legend_title
    ) +
    scale_x_continuous(
      limits = c(0, x_max), 
      breaks = seq(0, x_max, by = time_interval)
    ) +
    scale_y_continuous(
      limits = c(0, y_max)
    ) +
    curve_scales +
    curve_theme() +
    theme(
      plot.subtitle = element_text(size = 10, face = "italic", color = "black")
    )
  
  # Add confidence interval shading
  if (conf_interval) {
    p <- p + ggsurvfit::add_confidence_interval()
  }
  
  size_plot <- p   # without the risk table, to measure the legend and title
  
  # Add risk table
  if (risk_table) {
    p <- p + ggsurvfit::add_risktable(combine_groups = TRUE)
  }
  
  # Annotate Gray's test p-value if requested and a group_col was specified
  if (pval && !is.null(group_col)) {
    glance_df <- tidycmprsk::glance(fit)
    
    # Identify target outcome
    target_outcome <- event_of_interest
    if (is.null(target_outcome)) {
      target_outcome <- glance_df$outcome_1
    }
    
    # Dynamically find which outcome column matches and pull its p-value
    p_val <- NA
    outcome_cols <- grep("^outcome_", names(glance_df), value = TRUE)
    for (col in outcome_cols) {
      if (!is.na(glance_df[[col]]) && glance_df[[col]] == target_outcome) {
        idx <- sub("outcome_", "", col)
        p_val <- glance_df[[paste0("p.value_", idx)]]
        break
      }
    }
    
    if (!is.na(p_val)) {
      p_text <- ifelse(p_val < 0.001, "Gray's test p < 0.001", paste0("Gray's test p = ", sprintf("%.3f", p_val)))
      
      p <- p + ggplot2::annotate(
        "text",
        x = pval_coord[1],
        y = pval_coord[2],
        label = p_text,
        hjust = 0,
        fontface = "italic",
        size = 4
      )
    }
  }
  
  # 5. Save plot if save_path is provided
  if (!is.null(save_path)) {
    # wider for long legends and titles (the risk table has the same rows for any number of groups)
    width <- max(178, plot_size(size_plot, panel_width = 150)[1])
    save_curve(p, save_path, width = width, height = 127)
    message(paste("-> Successfully saved plot to:", save_path))
  }
  
  return(p)
}
