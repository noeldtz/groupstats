# =============================================================================================
# R/brackets.R - positions of significance brackets for a plot of test results
# =============================================================================================
# add_bracket_positions() turns the output of a test (group1, group2, a label) into the x and
# y positions of brackets above a boxplot / dot plot of the same data. It only computes numbers:
# draw the result with e.g. ggpubr::stat_pvalue_manual() (which uses the xmin, xmax and
# y.position columns automatically).
# =============================================================================================

#' Positions of significance brackets for test results
#'
#' Adds the x and y positions of a bracket per comparison to the output of a test
#' (\code{calc_ttest}, \code{calc_kruskal}, \code{uni_wilcox}, \code{calc_lmm}, ...), for a plot
#' of \code{data} with \code{x_col} on a discrete x-axis and \code{y_col} on the y-axis. Draw the
#' brackets with \code{ggpubr::stat_pvalue_manual(result, label = "label")}.
#'
#' x positions: the levels of x_col in the order ggplot2 draws them (factor levels, otherwise
#' alphabetical; levels without data are left out), at 1, 2, 3, ... With \code{fill_col} the
#' comparisons are between the fill groups within each level of x_col (e.g. responders vs
#' non-responders per time point; \code{stats} then needs an x_col column) and the positions
#' follow \code{position_dodge(dodge_width)}: the fill groups present at a level share the
#' dodge width.
#'
#' y positions: each bracket starts \code{gap} above the highest value between its two groups
#' (not the highest value of the panel), so short brackets stay close to their data. Brackets
#' are placed from short to long; one moves up by \code{step} only when it overlaps (or touches)
#' a bracket already placed, so brackets side by side share a height. Distances are fractions
#' of the panel's y range, computed on the log10 scale when \code{y_trans = "log10"}.
#'
#' @param stats       test results with columns group1, group2 and a label column, plus the
#'                    facet_cols (and x_col when fill_col is used).
#' @param data        the plotted data (long format).
#' @param x_col       column on the x-axis.
#' @param y_col       numeric column on the y-axis.
#' @param facet_cols  column(s) the plot is faceted by; each panel gets its own positions.
#'                    Must be columns of both stats and data.
#' @param fill_col    column of dodged groups within each x level (the groups compared in
#'                    stats); NULL = the levels of x_col are compared.
#' @param label_col   column of stats with the significance symbol; default the first of
#'                    p.adj.signif, p_fdr_symbol and p.signif that exists.
#' @param p_label     "symbol" (default): the label is the symbol of label_col (*, **, ns, ...);
#'                    "p": the p-value of p_col, as "p = 0.032" (2 significant digits) or
#'                    "p < 0.001".
#' @param p_col       column of stats with the p-value shown with \code{p_label = "p"}; default
#'                    the first of p.adj, p_adjusted_fdr, p and p-value that exists (the adjusted
#'                    p-value when there is one, as for the symbols).
#' @param hide_ns     TRUE = leave out comparisons that are not significant before the brackets
#'                    are stacked, so they leave no gaps: those with symbol "ns" in label_col
#'                    (also with \code{p_label = "p"}), or, without a symbol column, those with
#'                    p_col >= 0.05.
#' @param step        vertical distance between stacked brackets, as a fraction of the y range.
#' @param gap         distance between the data and the lowest bracket, as a fraction of the
#'                    y range.
#' @param dodge_width width of position_dodge() in the plot (only with fill_col).
#' @param free_x      TRUE when the facets have free x scales (facet_wrap(scales = "free_x")):
#'                    x positions per panel from the levels present in that panel.
#' @param y_trans     "identity" or "log10" (for scale_y_log10(); values <= 0 are ignored).
#' @return stats (data.frame) with columns xmin, xmax, y.position and label, one row per
#'         bracket; rows whose groups or panel are not in data are left out (with a warning).
#' @examples
#' set.seed(1)
#' d <- data.frame(timepoint = rep(c("t0", "t1", "t2"), each = 10), value = rnorm(30))
#' res <- calc_ttest(d, x_col = "timepoint", y_col = "value")
#' add_bracket_positions(res, d, x_col = "timepoint", y_col = "value")
#' add_bracket_positions(res, d, x_col = "timepoint", y_col = "value", p_label = "p")
#' \dontrun{
#' ggplot2::ggplot(d, ggplot2::aes(timepoint, value)) + ggplot2::geom_boxplot() +
#'   ggpubr::stat_pvalue_manual(add_bracket_positions(res, d, "timepoint", "value"),
#'                              label = "label", tip.length = 0.01)
#' }
#' @export
add_bracket_positions <- function(stats,
                                  data,
                                  x_col,
                                  y_col,
                                  facet_cols = NULL,
                                  fill_col = NULL,
                                  label_col = NULL,
                                  p_label = c("symbol", "p"),
                                  p_col = NULL,
                                  hide_ns = FALSE,
                                  step = 0.08,
                                  gap = 0.05,
                                  dodge_width = 0.8,
                                  free_x = FALSE,
                                  y_trans = c("identity", "log10")) {
  y_trans <- match.arg(y_trans)
  p_label <- match.arg(p_label)
  stats <- as.data.frame(stats)
  data <- as.data.frame(data)

  # ---- checks ----
  if (!all(c("group1", "group2") %in% names(stats))) {
    stop("stats needs columns group1 and group2 (pairwise comparisons); ",
         "trend tests such as calc_jonckheere() have no brackets.", call. = FALSE)
  }
  if (is.null(label_col)) {
    label_col <- intersect(c("p.adj.signif", "p_fdr_symbol", "p.signif"), names(stats))[1]
    if (is.na(label_col)) {
      if (p_label == "symbol") stop("No label column found in stats: set label_col.", call. = FALSE)
      label_col <- NULL   # p-values only; hide_ns then uses p_col
    }
  }
  if (p_label == "p" && is.null(p_col)) {
    p_col <- intersect(c("p.adj", "p_adjusted_fdr", "p", "p-value"), names(stats))[1]
    if (is.na(p_col)) stop("No p-value column found in stats: set p_col.", call. = FALSE)
  }
  needed_stats <- c(label_col, if (p_label == "p") p_col, facet_cols, if (!is.null(fill_col)) x_col)
  missing_stats <- setdiff(needed_stats, names(stats))
  if (length(missing_stats) > 0) stop("stats has no column(s): ", paste(missing_stats, collapse = ", "), call. = FALSE)
  if (p_label == "p" && !is.numeric(stats[[p_col]])) stop("p_col (", p_col, ") is not numeric.", call. = FALSE)
  missing_data <- setdiff(c(x_col, y_col, facet_cols, fill_col), names(data))
  if (length(missing_data) > 0) stop("data has no column(s): ", paste(missing_data, collapse = ", "), call. = FALSE)

  if (hide_ns) {
    not_significant <- if (!is.null(label_col)) {
      !is.na(stats[[label_col]]) & as.character(stats[[label_col]]) == "ns"
    } else {
      !is.na(stats[[p_col]]) & stats[[p_col]] >= 0.05
    }
    stats <- stats[!not_significant, , drop = FALSE]
  }
  stats$label <- if (p_label == "p") format_p_label(stats[[p_col]]) else as.character(stats[[label_col]])

  # ---- plotted values, on the scale of the axis ----
  keep <- !is.na(data[[x_col]]) & !is.na(data[[y_col]])
  if (!is.null(fill_col)) keep <- keep & !is.na(data[[fill_col]])
  data <- data[keep, , drop = FALSE]
  ty <- data[[y_col]]
  if (y_trans == "log10") {
    if (any(ty <= 0)) warning(sum(ty <= 0), " value(s) <= 0 ignored on the log10 scale.", call. = FALSE)
    data <- data[ty > 0, , drop = FALSE]
    ty <- log10(data[[y_col]])
  }
  data$.ty <- ty

  # x levels in drawing order: factor levels (unused dropped) or alphabetical
  draw_levels <- function(v) if (is.factor(v)) levels(droplevels(v)) else sort(unique(as.character(v)))
  panel_key <- function(df) {
    if (length(facet_cols) == 0) return(rep("all", nrow(df)))
    do.call(paste, c(lapply(facet_cols, function(f) as.character(df[[f]])), sep = "\r"))
  }
  data$.panel <- panel_key(data)
  stats$.panel <- panel_key(stats)
  stats$.row <- seq_len(nrow(stats))
  all_x_levels <- draw_levels(data[[x_col]])
  all_fill_levels <- if (!is.null(fill_col)) draw_levels(data[[fill_col]])

  results <- list()
  for (pn in unique(stats$.panel)) {
    pd <- data[data$.panel == pn, , drop = FALSE]
    ps <- stats[stats$.panel == pn, , drop = FALSE]
    if (nrow(pd) == 0) next
    x_levels <- if (free_x) draw_levels(pd[[x_col]]) else all_x_levels
    x_pos <- match(as.character(pd[[x_col]]), x_levels)

    # x position of every data point and of every compared group
    if (is.null(fill_col)) {
      pd$.x <- x_pos
      ps$xmin <- match(as.character(ps$group1), x_levels)
      ps$xmax <- match(as.character(ps$group2), x_levels)
    } else {
      # position_dodge(): the fill groups present at an x level share dodge_width
      fill_chr <- as.character(pd[[fill_col]])
      dodge_x <- function(x_level, fill_level) {
        present <- intersect(all_fill_levels, unique(fill_chr[as.character(pd[[x_col]]) == x_level]))
        j <- match(fill_level, present); n <- length(present)
        match(x_level, x_levels) + (j - (n + 1) / 2) * dodge_width / n
      }
      pd$.x <- mapply(dodge_x, as.character(pd[[x_col]]), fill_chr)
      ps$xmin <- mapply(dodge_x, as.character(ps[[x_col]]), as.character(ps$group1))
      ps$xmax <- mapply(dodge_x, as.character(ps[[x_col]]), as.character(ps$group2))
    }
    ps <- ps[!is.na(ps$xmin) & !is.na(ps$xmax), , drop = FALSE]
    if (nrow(ps) == 0) next
    lo <- pmin(ps$xmin, ps$xmax); hi <- pmax(ps$xmin, ps$xmax)

    # y: above the local maximum, stacked only where brackets overlap
    yrange <- diff(range(pd$.ty))
    if (yrange == 0) yrange <- if (pd$.ty[1] == 0) 1 else abs(pd$.ty[1]) * 0.1
    local_max <- mapply(function(a, b) max(pd$.ty[pd$.x >= a - 1e-9 & pd$.x <= b + 1e-9]), lo, hi)
    y <- rep(NA_real_, nrow(ps))
    for (i in order(hi - lo, lo)) {
      base <- local_max[i] + gap * yrange
      placed <- which(!is.na(y) & lo <= hi[i] + 1e-9 & hi >= lo[i] - 1e-9)   # overlapping or touching
      y[i] <- if (length(placed) > 0) max(base, max(y[placed]) + step * yrange) else base
    }
    ps$y.position <- if (y_trans == "log10") 10^y else y
    results[[length(results) + 1]] <- ps
  }

  out <- if (length(results) > 0) do.call(rbind, results) else stats[0, , drop = FALSE]
  n_dropped <- nrow(stats) - nrow(out)
  if (n_dropped > 0) {
    warning(n_dropped, " comparison(s) left out: their groups or panel are not in data.", call. = FALSE)
  }
  out <- out[order(out$.row), setdiff(names(out), c(".panel", ".row")), drop = FALSE]
  rownames(out) <- NULL
  for (col in c("xmin", "xmax", "y.position")) if (!col %in% names(out)) out[[col]] <- numeric(0)
  out
}

#' p-values as bracket labels: "p = 0.032" (2 significant digits) or "p < 0.001"; NA stays NA
#' @noRd
format_p_label <- function(p) {
  ifelse(is.na(p), NA_character_,
         ifelse(p < 0.001, "p < 0.001", paste("p =", formatC(signif(p, 2), digits = 2, format = "fg", flag = "#"))))
}
