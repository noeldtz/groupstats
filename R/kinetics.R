# Time courses: area under the curve, peak and LOESS curves of measurements over time.
#
#   calc_interval_auc()  trapezoid area per interval between consecutive measurements
#   filter_auc_window()  AUC, time-averaged AUC and Cmax/Tmax within a time window
#   loess_curve()        LOESS curves per group with (subject-bootstrap) confidence intervals
#
# The time unit is whatever the time column holds (days after infusion, hours of an
# Incucyte run, ...); every output in time units uses that same unit.

# data.table syntax inside the package without attaching data.table
.datatable.aware <- TRUE

# Columns made by calc_interval_auc() besides the grouping columns
interval_cols <- c("t_start", "t_end", "y_start", "y_end", "dt", "seg_auc")

#' Trapezoid AUC per interval between consecutive measurements
#'
#' Per trajectory (one combination of \code{group_cols}, e.g. subject and parameter, or
#' well and readout) sorts the measurements by time, averages duplicate timepoints and
#' returns one row per interval between two consecutive measurements with its trapezoid
#' area. Rows with a non-finite time or value are dropped. Use
#' \code{\link{filter_auc_window}} for the AUC within a time window.
#'
#' @param data long data frame with time, value and grouping columns.
#' @param time_col name of the time column (any unit, e.g. days after infusion or hours).
#' @param value_col name of the numeric value column.
#' @param group_cols column(s) defining one trajectory (e.g. c("PMCID", "variable") or
#'   c("well", "readout")). NULL = all rows form one trajectory.
#' @return data frame with \code{group_cols}, t_start, t_end, y_start, y_end, dt (interval
#'   length) and seg_auc (trapezoid area of the interval), sorted by group and time.
#'   Trajectories with fewer than 2 distinct timepoints have no intervals.
#' @examples
#' d <- data.frame(well = rep(c("A1", "A2"), each = 4), hours = rep(c(0, 12, 24, 48), 2),
#'                 confluence = c(5, 10, 20, 40, 5, 8, 12, 15))
#' calc_interval_auc(d, time_col = "hours", value_col = "confluence", group_cols = "well")
#' @export
calc_interval_auc <- function(data, time_col, value_col = "value", group_cols = NULL) {
  missing_cols <- setdiff(c(time_col, value_col, group_cols), names(data))
  if (length(missing_cols) > 0) stop("Missing column(s): ", paste(missing_cols, collapse = ", "))
  clash <- intersect(group_cols, c(time_col, value_col, interval_cols))
  if (length(clash) > 0) {
    stop("`group_cols` cannot contain the time or value column or ",
         paste(interval_cols, collapse = ", "), ": ", paste(clash, collapse = ", "))
  }
  if (!is.numeric(data[[time_col]]) || !is.numeric(data[[value_col]])) {
    stop("`", time_col, "` and `", value_col, "` must be numeric.")
  }

  d <- data.table::as.data.table(as.data.frame(data)[, c(group_cols, time_col, value_col), drop = FALSE])
  data.table::setnames(d, c(time_col, value_col), c("t_start", "y_start"))
  d <- d[is.finite(t_start) & is.finite(y_start)]
  # average duplicate timepoints within a trajectory
  d <- d[, list(y_start = mean(y_start)), by = c(group_cols, "t_start")]
  data.table::setorderv(d, c(group_cols, "t_start"))
  d[, `:=`(t_end = data.table::shift(t_start, type = "lead"),
           y_end = data.table::shift(y_start, type = "lead")), by = group_cols]
  d <- d[!is.na(t_end)]
  d[, dt := t_end - t_start]
  d[, seg_auc := dt * (y_start + y_end) / 2]
  data.table::setcolorder(d, c(group_cols, interval_cols))
  as.data.frame(d)
}

#' AUC, time-averaged AUC and Cmax/Tmax within a time window
#'
#' AUC of each trajectory's piecewise-linear curve within [t_start, t_end], from the
#' intervals of \code{\link{calc_interval_auc}}. Values at the window boundaries are
#' linearly interpolated between the neighbouring observations. Without extrapolation the
#' window is clipped to the observed range (\code{duration} is then the covered part of
#' the window); with extrapolation the first / last segment is extended to the boundaries.
#' AUC can be zero or negative (e.g. values below a baseline, log ratios); such rows are
#' kept and get NA on the log scale. Cmax / Tmax are the highest observed value in the
#' window and its time (earliest if tied; observed measurements only, never interpolated
#' or extrapolated values). log_Cmax = log(Cmax) when Cmax > -1 and NA otherwise, as in
#' the CAR T-cell pipeline it comes from; a Cmax between -1 and 0 gives NaN (with a
#' warning) and a Cmax of 0 gives -Inf.
#'
#' The grouping columns are all columns of \code{intervals} other than those made by
#' \code{calc_interval_auc()}.
#'
#' @param intervals output of \code{\link{calc_interval_auc}}.
#' @param t_start,t_end window boundaries, in the unit of the time column; \code{t_end}
#'   must be greater than \code{t_start}.
#' @param allow_extrapolation TRUE = extend the first / last segment linearly to the window
#'   boundaries when the observations do not cover the whole window.
#' @param min_obs_in_window trajectories with fewer observed measurements inside the window
#'   are dropped.
#' @param max_extrapolated with \code{allow_extrapolation}: trajectories whose window needs
#'   more extrapolated time than this (before the first plus after the last measurement)
#'   are dropped, so the AUC only bridges short gaps at the window edges and stays
#'   comparable between trajectories; the number dropped is reported with a message.
#'   Inf = no limit.
#' @return data frame with one row per trajectory: the grouping columns, n_obs_in_window,
#'   duration (time covered), AUC, extrapolated (TRUE when part of the window was
#'   extrapolated), extrapolated_time, Cmax, Tmax, time_avg_AUC (AUC / duration),
#'   log_AUC, log_time_avg_AUC and log_Cmax. Trajectories without a finite AUC are dropped.
#'   The numeric columns are doubles, also when the time or value column is integer.
#' @examples
#' d <- data.frame(well = rep(c("A1", "A2"), each = 4), hours = rep(c(0, 12, 24, 48), 2),
#'                 confluence = c(5, 10, 20, 40, 5, 8, 12, 15))
#' intervals <- calc_interval_auc(d, time_col = "hours", value_col = "confluence",
#'                                group_cols = "well")
#' filter_auc_window(intervals, t_start = 0, t_end = 36)
#' @export
filter_auc_window <- function(intervals,
                              t_start,
                              t_end,
                              allow_extrapolation = FALSE,
                              min_obs_in_window = 2,
                              max_extrapolated = Inf) {
  if (t_end <= t_start) stop("`t_end` must be strictly greater than `t_start`.")
  if (is.finite(max_extrapolated) && !isTRUE(allow_extrapolation)) {
    stop("`max_extrapolated` only applies with `allow_extrapolation = TRUE`.")
  }
  missing_cols <- setdiff(interval_cols, names(intervals))
  if (length(missing_cols) > 0) {
    stop("`intervals` must be the output of calc_interval_auc(); missing column(s): ",
         paste(missing_cols, collapse = ", "))
  }
  group_cols <- setdiff(names(intervals), interval_cols)
  win_start <- t_start
  win_end <- t_end

  window_auc <- function(t, y) {
    # Always compute on doubles: with an integer time column, Tmax and duration would be
    # integer for a trajectory with measurements in the window but NA_real_ (double) for
    # one without, and data.table cannot combine those two types across groups.
    t <- as.numeric(t)
    y <- as.numeric(y)
    in_win <- t >= win_start & t <= win_end
    n_obs <- sum(in_win)
    # Peak among the observed measurements in the window (earliest if tied)
    if (n_obs > 0) {
      i <- which.max(y[in_win])
      Cmax <- y[in_win][i]
      Tmax <- t[in_win][i]
    } else {
      Cmax <- NA_real_
      Tmax <- NA_real_
    }
    lo <- if (allow_extrapolation) win_start else max(win_start, min(t))
    hi <- if (allow_extrapolation) win_end else min(win_end, max(t))
    # Window time before the first / after the last observation (only with extrapolation)
    extrap <- if (allow_extrapolation) max(0, min(t) - win_start) + max(0, win_end - max(t)) else 0
    if (hi <= lo) {
      return(list(n_obs_in_window = n_obs, duration = NA_real_, AUC = NA_real_,
                  extrapolated = FALSE, extrapolated_time = 0, Cmax = Cmax, Tmax = Tmax))
    }

    # Linear interpolation inside the data, linear extrapolation of the edge segments outside
    value_at <- function(x) {
      n <- length(t)
      if (x < t[1]) return(y[1] + (y[2] - y[1]) / (t[2] - t[1]) * (x - t[1]))
      if (x > t[n]) return(y[n] + (y[n] - y[n - 1]) / (t[n] - t[n - 1]) * (x - t[n]))
      stats::approx(t, y, xout = x, ties = "ordered")$y
    }
    inside <- t > lo & t < hi
    tt <- c(lo, t[inside], hi)
    yy <- c(value_at(lo), y[inside], value_at(hi))
    list(n_obs_in_window = n_obs,
         duration = hi - lo,
         AUC = sum(diff(tt) * (utils::head(yy, -1) + utils::tail(yy, -1)) / 2),
         extrapolated = extrap > 0,
         extrapolated_time = extrap,
         Cmax = Cmax, Tmax = Tmax)
  }

  d <- data.table::as.data.table(intervals)
  data.table::setorderv(d, c(group_cols, "t_start"))
  # Observed points: every interval start plus the end of the last interval
  out <- d[, window_auc(c(t_start, t_end[.N]), c(y_start, y_end[.N])), by = group_cols]
  out[, time_avg_AUC := AUC / duration]
  out <- out[n_obs_in_window >= min_obs_in_window & is.finite(AUC)]

  too_far <- out$extrapolated_time > max_extrapolated
  if (any(too_far)) {
    message("filter_auc_window: ", sum(too_far), " of ", nrow(out), " series dropped: more than ",
            max_extrapolated, " time unit(s) of the window [", win_start, ", ", win_end,
            "] would be extrapolated.")
  }
  out <- out[!too_far]
  out[, `:=`(log_AUC = ifelse(AUC > 0, log(pmax(AUC, 0)), NA_real_),
             log_time_avg_AUC = ifelse(time_avg_AUC > 0, log(pmax(time_avg_AUC, 0)), NA_real_),
             log_Cmax = ifelse(Cmax > -1, log(pmax(Cmax, -1)), NA_real_))]
  as.data.frame(out)
}

#' LOESS curves per group, with confidence intervals
#'
#' Per group (\code{group_cols}) fits a LOESS curve of \code{y} over \code{x} within
#' \code{x_range} and predicts it on a grid (the fitting window: measurements outside
#' \code{x_range} are not used, as with xlim() in a ggplot). Confidence intervals:
#' \itemize{
#'   \item "bootstrap" (default): subjects (\code{id_col}) are resampled with replacement
#'     (\code{n_boot} times), the curve is refitted and the percentile interval is taken
#'     per grid point. This accounts for the repeated measurements per subject; the
#'     standard LOESS interval treats every measurement as independent and is too narrow.
#'     A grid point gets an interval when at least half of the bootstrap curves cover it.
#'   \item "analytic": the standard LOESS interval (predict(se = TRUE), t-distribution),
#'     as drawn by geom_smooth().
#'   \item "none": only the curve.
#' }
#' With \code{weight_per_id}, each measurement gets weight 1/(number of measurements of
#' that subject in the group), so every subject counts equally. Groups with fewer than
#' \code{min_ids} subjects or \code{min_obs} measurements, and failing fits, are skipped.
#' The random seed is set locally (\code{seed}) and the global random state is restored
#' afterwards.
#'
#' @param data long data frame.
#' @param x,y names of the time and value columns.
#' @param id_col name of the subject column (e.g. patient or well): resampling unit and
#'   weighting.
#' @param group_cols optional grouping columns: one curve per combination.
#' @param x_range fitting window c(lower, upper), inclusive.
#' @param grid optional prediction points; default: every \code{grid_step} over the
#'   observed range of each group within \code{x_range} (from ceiling(min) to floor(max)).
#' @param grid_step step of the default grid.
#' @param span LOESS span (smoothness; larger = smoother).
#' @param ci "bootstrap", "analytic" or "none".
#' @param n_boot number of bootstrap samples.
#' @param level confidence level.
#' @param weight_per_id TRUE = every subject counts equally.
#' @param min_ids,min_obs minimum number of subjects and measurements per group.
#' @param seed random seed for the bootstrap.
#' @return data frame: \code{group_cols}, \code{x}, fit, lower, upper (NA for
#'   ci = "none"), n_ids and n_obs of the group.
#' @examples
#' set.seed(1)
#' d <- data.frame(well = rep(paste0("w", 1:6), each = 13), hours = rep(seq(0, 72, 6), 6))
#' d$confluence <- 100 / (1 + exp(-(d$hours - 36) / 8)) + rnorm(nrow(d), 0, 3)
#' loess_curve(d, x = "hours", y = "confluence", id_col = "well", grid_step = 6,
#'             min_ids = 3, n_boot = 50)
#' @export
loess_curve <- function(data,
                        x,
                        y = "value",
                        id_col,
                        group_cols = NULL,
                        x_range = c(-Inf, Inf),
                        grid = NULL,
                        grid_step = 1,
                        span = 0.75,
                        ci = c("bootstrap", "analytic", "none"),
                        n_boot = 500,
                        level = 0.95,
                        weight_per_id = TRUE,
                        min_ids = 8,
                        min_obs = 4,
                        seed = 2024) {
  ci <- match.arg(ci)
  missing_cols <- setdiff(c(x, y, group_cols, id_col), names(data))
  if (length(missing_cols) > 0) stop("Missing column(s): ", paste(missing_cols, collapse = ", "))

  # local seed: restore the global random state afterwards
  if (ci == "bootstrap") {
    if (exists(".Random.seed", envir = globalenv())) {
      old_seed <- get(".Random.seed", envir = globalenv())
      on.exit(assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
    }
    set.seed(seed)
  }

  df <- data.frame(.x = as.numeric(data[[x]]), .y = as.numeric(data[[y]]),
                   .id = as.character(data[[id_col]]), stringsAsFactors = FALSE)
  for (g in group_cols) df[[g]] <- data[[g]]
  df <- df[is.finite(df$.x) & is.finite(df$.y) & !is.na(df$.id) &
             df$.x >= x_range[1] & df$.x <= x_range[2], , drop = FALSE]
  if (length(group_cols) > 0) df <- df[stats::complete.cases(df[group_cols]), , drop = FALSE]

  fit_loess <- function(xx, yy, w) {
    tryCatch(suppressWarnings(stats::loess(yy ~ xx, weights = w, span = span,
                                           control = stats::loess.control(surface = "interpolate"))),
             error = function(e) NULL)
  }
  predict_safe <- function(fit, newdata, se = FALSE) {
    tryCatch(suppressWarnings(stats::predict(fit, newdata, se = se)), error = function(e) NULL)
  }
  alpha <- (1 - level) / 2

  groups <- if (length(group_cols) > 0) split(df, df[group_cols], drop = TRUE, sep = "\r") else list(df)
  out <- lapply(groups, function(d) {
    n_ids <- length(unique(d$.id))
    if (nrow(d) < min_obs || n_ids < min_ids) return(NULL)
    rows_per_id <- split(seq_len(nrow(d)), d$.id)
    w <- if (weight_per_id) 1 / lengths(rows_per_id)[d$.id] else NULL
    fit <- fit_loess(d$.x, d$.y, w)
    if (is.null(fit)) return(NULL)

    pred_x <- if (!is.null(grid)) grid else
      seq(ceiling(min(d$.x)), floor(max(d$.x)), by = grid_step)
    if (length(pred_x) == 0) return(NULL)
    newdata <- data.frame(xx = pred_x)

    res <- data.frame(.x = pred_x, fit = NA_real_, lower = NA_real_, upper = NA_real_)
    if (ci == "analytic") {
      p <- predict_safe(fit, newdata, se = TRUE)
      if (is.null(p)) return(NULL)
      res$fit <- as.numeric(p$fit)
      t_q <- stats::qt(1 - alpha, p$df)
      res$lower <- res$fit - t_q * as.numeric(p$se.fit)
      res$upper <- res$fit + t_q * as.numeric(p$se.fit)
    } else {
      p <- predict_safe(fit, newdata)
      if (is.null(p)) return(NULL)
      res$fit <- as.numeric(p)
    }

    if (ci == "bootstrap") {
      ids <- names(rows_per_id)
      boot <- matrix(NA_real_, nrow = n_boot, ncol = length(pred_x))
      for (b in seq_len(n_boot)) {
        drawn <- rows_per_id[sample(ids, length(ids), replace = TRUE)]
        rows <- unlist(drawn, use.names = FALSE)
        w_b <- if (weight_per_id) rep(1 / lengths(drawn), lengths(drawn)) else NULL
        fit_b <- fit_loess(d$.x[rows], d$.y[rows], w_b)
        p_b <- if (is.null(fit_b)) NULL else predict_safe(fit_b, newdata)
        if (!is.null(p_b)) boot[b, ] <- as.numeric(p_b)
      }
      enough <- colSums(!is.na(boot)) >= n_boot / 2
      q <- apply(boot, 2, stats::quantile, probs = c(alpha, 1 - alpha), na.rm = TRUE, names = FALSE)
      res$lower <- ifelse(enough, q[1, ], NA_real_)
      res$upper <- ifelse(enough, q[2, ], NA_real_)
    }

    res <- res[!is.na(res$fit), , drop = FALSE]
    if (nrow(res) == 0) return(NULL)
    for (g in group_cols) res[[g]] <- d[[g]][1]
    res$n_ids <- n_ids
    res$n_obs <- nrow(d)
    res
  })
  out <- do.call(rbind, out)
  if (is.null(out)) {
    out <- data.frame(.x = numeric(0), fit = numeric(0), lower = numeric(0), upper = numeric(0),
                      n_ids = integer(0), n_obs = integer(0))
    for (g in group_cols) out[[g]] <- data[[g]][0]
  }
  rownames(out) <- NULL
  names(out)[names(out) == ".x"] <- x
  out[, c(group_cols, x, "fit", "lower", "upper", "n_ids", "n_obs")]
}
