# =============================================================================================
# R/boxplot.R - boxplots of sample-level data with the results of a test
# =============================================================================================
# The plot runs no tests: it draws the results it is given (calc_*, uni_wilcox), with the bracket
# positions of add_bracket_positions().
# =============================================================================================

#' Boxplots per group, with significance brackets from a test result
#'
#' Boxplots with the individual data points, for one or more panels. No test is done here: pass
#' the output of \code{calc_lmm}, \code{calc_kruskal}, \code{uni_wilcox}, ... as \code{stats}.
#' Rows with a missing value in \code{x_col}, \code{y_col} or \code{fill_col} are left out.
#'
#' Three kinds of comparison:
#' \itemize{
#'   \item groups on the x-axis: test with \code{x_col};
#'   \item the same subjects at several levels of x_col (e.g. time points): add \code{id_col} to
#'     connect the points of each subject;
#'   \item groups within each x level (e.g. responders vs non-responders per time point): set
#'     \code{fill_col} to the groups and test per level of x_col, so \code{stats} has an x_col
#'     column. \code{uni_wilcox(var_col = x_col)} calls that column "variable": rename it.
#' }
#'
#' @param data      data frame in long format.
#' @param x_col     column on the x-axis (factor levels give the order).
#' @param y_col     numeric column on the y-axis.
#' @param facet_col column(s) to make a panel for; must also be columns of \code{stats}.
#' @param stats     test results with group1, group2 and a label; NULL = no brackets.
#'                  Comparisons without a p-value are not drawn.
#' @param label_col symbol column of stats, see \code{\link{add_bracket_positions}}.
#' @param p_label   what the brackets show: "symbol" (default; *, **, ns, ...) or "p" (the p-value,
#'                  "p = 0.032" or "p < 0.001"), see \code{\link{add_bracket_positions}}.
#' @param p_col     p-value column of stats for \code{p_label = "p"}; default the adjusted p-value
#'                  when there is one.
#' @param fill_col  column with the groups within each x level; NULL = colour by x_col.
#' @param id_col    subject column, to connect the points of a subject with a line (not together
#'                  with fill_col).
#' @param title,subtitle,xlab,ylab labels.
#' @param facet_ncol,facet_nrow layout of the panels.
#' @param facet_scales "free" (default), "free_y", "free_x" or "fixed", as in ggplot2's facet_wrap().
#' @param palette   colours of the groups. A named palette is only used when it has every group,
#'                  so one palette can be shared by all figures of a project.
#' @param file      optional file to save the plot in (the folder is created if needed).
#' @param width,height,dpi size (mm) and resolution of the file. NULL = calculated from the number of
#'                  groups, panels and stacked brackets, and the size of the labels and legend.
#' @param step      vertical distance between stacked brackets, as a fraction of the y range.
#' @param hide_ns   TRUE = no brackets for comparisons that are not significant.
#' @return the ggplot object (invisibly).
#' @examples
#' set.seed(1)
#' d <- data.frame(patient = rep(1:10, 3), timepoint = rep(c("t0", "t1", "t2"), each = 10),
#'                 value = rnorm(30, rep(c(0, 1, 2), each = 10)))
#' res <- calc_lmm(d, x_col = "timepoint", y_col = "value", id_col = "patient")
#' print(plot_group_boxplot(d, "timepoint", "value", stats = res, id_col = "patient"))
#' print(plot_group_boxplot(d, "timepoint", "value", stats = res, id_col = "patient", p_label = "p"))
#' @export
plot_group_boxplot <- function(data, x_col, y_col, facet_col = NULL, stats = NULL, label_col = NULL,
                               p_label = c("symbol", "p"), p_col = NULL,
                               fill_col = NULL, id_col = NULL,
                               title = NULL, subtitle = NULL, xlab = "", ylab = y_col,
                               facet_ncol = NULL, facet_nrow = NULL, facet_scales = "free",
                               palette = NULL, file = NULL, width = NULL, height = NULL, dpi = 300,
                               step = 0.08, hide_ns = FALSE) {
  p_label <- match.arg(p_label)
  if (!is.null(fill_col) && !is.null(id_col)) stop("Use either fill_col or id_col, not both.", call. = FALSE)
  missing_cols <- setdiff(c(x_col, y_col, facet_col, fill_col, id_col), names(data))
  if (length(missing_cols) > 0) stop("data has no column(s): ", paste(missing_cols, collapse = ", "), call. = FALSE)

  data <- as.data.frame(data)
  group_col <- if (is.null(fill_col)) x_col else fill_col
  data <- data[stats::complete.cases(data[c(x_col, y_col, group_col)]), , drop = FALSE]
  if (nrow(data) == 0) stop("No rows with a value for ", x_col, " and ", y_col, ".", call. = FALSE)
  # discrete, also for numeric groups such as metacluster numbers
  for (col in unique(c(x_col, group_col))) data[[col]] <- droplevels(as.factor(data[[col]]))

  dodge_width <- 0.8
  p <- ggplot(data, aes(x = .data[[x_col]], y = .data[[y_col]],
                        fill = .data[[group_col]], colour = .data[[group_col]])) +
    geom_boxplot(colour = "grey20", alpha = 0.7, outlier.shape = NA,
                 position = position_dodge(dodge_width))
  if (!is.null(id_col)) {
    p <- p + geom_line(aes(group = .data[[id_col]]), colour = "grey60", alpha = 0.5)
  }
  point_position <- if (!is.null(id_col)) {
    "identity"                                   # on the lines
  } else if (!is.null(fill_col)) {
    position_jitterdodge(jitter.width = 0.2, jitter.height = 0, dodge.width = dodge_width, seed = 2024)
  } else {
    position_jitter(width = 0.2, height = 0, seed = 2024)
  }
  p <- p +
    geom_point(position = point_position, size = 1.5, alpha = 0.8) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
    labs(title = title, subtitle = subtitle, x = xlab, y = ylab, fill = group_col, colour = group_col) +
    theme_minimal(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
          panel.grid.minor = element_blank())
  if (!is.null(palette) && (is.null(names(palette)) || all(levels(data[[group_col]]) %in% names(palette)))) {
    p <- p + scale_fill_manual(values = palette) + scale_colour_manual(values = palette)
  }
  if (!is.null(facet_col)) {
    p <- p + facet_wrap(facet_col, scales = facet_scales, ncol = facet_ncol, nrow = facet_nrow)
  }

  bracket_space <- 1
  if (!is.null(stats) && nrow(stats) > 0) {
    stats <- as.data.frame(stats)
    raw_p_col <- intersect(c("p", "p-value"), names(stats))
    if (length(raw_p_col) > 0) stats <- stats[!is.na(stats[[raw_p_col[1]]]), , drop = FALSE]
    brackets <- add_bracket_positions(stats, data, x_col = x_col, y_col = y_col, facet_cols = facet_col,
                                      fill_col = fill_col, label_col = label_col,
                                      p_label = p_label, p_col = p_col, hide_ns = hide_ns,
                                      step = step, dodge_width = dodge_width,
                                      free_x = !is.null(facet_col) && facet_scales %in% c("free", "free_x"))
    if (nrow(brackets) > 0) {
      p <- p + ggpubr::stat_pvalue_manual(brackets, label = "label", tip.length = 0.01, inherit.aes = FALSE)
      bracket_space <- bracket_stretch(brackets, data, y_col, facet_col)
    }
  }

  boxes <- nlevels(data[[x_col]]) * if (is.null(fill_col)) 1 else nlevels(data[[fill_col]])
  panel_width <- max(40, boxes * if (is.null(fill_col)) 12 else 8)
  if (!is.null(file)) save_plot(file, p, width, height, dpi, panel_width, panel_height = 60 * bracket_space)
  invisible(p)
}

#' How much taller the brackets make the y range (1 = not), in the panel with the most brackets
#' @noRd
bracket_stretch <- function(brackets, data, y_col, facet_col) {
  panel_id <- function(d) if (is.null(facet_col)) rep("all", nrow(d)) else do.call(paste, c(lapply(d[facet_col], as.character), sep = "\r"))
  low <- tapply(data[[y_col]], panel_id(data), min)
  high <- tapply(data[[y_col]], panel_id(data), max)
  top <- tapply(brackets$y.position, panel_id(brackets), max)
  stretch <- (top - low[names(top)]) / (high[names(top)] - low[names(top)])
  max(1, stretch[is.finite(stretch)])
}
