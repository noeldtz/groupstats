# =============================================================================================
# R/plots.R - plots of test results and compositions (boxplots: boxplot.R, heatmaps: heatmaps.R)
# =============================================================================================
# The plots run no tests: they draw results they are given.
# =============================================================================================

#' Size (mm) a ggplot needs
#'
#' The panels plus everything around them. Panels: a discrete axis gets a fixed number of mm per
#' category (more if horizontal labels need it), a continuous axis a fixed length. The axis labels,
#' strips, titles and legends are measured.
#'
#' @param plot ggplot object.
#' @param panel_width,panel_height size of one panel; NULL = from the axis: mm_per_x or mm_per_y per
#'   category, or 100 x 80 mm for continuous axes. Panels are enlarged if a strip label needs it.
#' @param mm_per_x,mm_per_y mm per category on a discrete x or y axis (as drawn: after coord_flip()).
#' @return c(width, height) in mm.
#' @seealso \code{\link{save_plot}}
#' @export
plot_size <- function(plot, panel_width = NULL, panel_height = NULL, mm_per_x = 12, mm_per_y = 6.35) {
  # measuring must not change the random numbers of an analysis
  seed <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  # measuring text needs a graphics device; without one R would write Rplots.pdf
  current <- grDevices::dev.cur()
  grDevices::pdf(NULL)
  on.exit({
    grDevices::dev.off()
    if (current > 1) grDevices::dev.set(current)
    if (!is.null(seed)) assign(".Random.seed", seed, envir = globalenv())
  })
  mm_w <- function(u) grid::convertWidth(u, "mm", valueOnly = TRUE)
  mm_h <- function(u) grid::convertHeight(u, "mm", valueOnly = TRUE)

  suppressWarnings(suppressMessages({   # saving the plot gives the same messages
    built <- ggplot2::ggplot_build(plot)
    g <- ggplot2::ggplot_gtable(built)
    text_in <- function(pattern) do.call(rbind, lapply(g$grobs[grepl(pattern, g$layout$name)], text_sizes))
    largest <- function(sizes, what) if (is.null(sizes)) 0 else max(0, sizes[[what]])
    n_categories <- function(axis) {
      max(0, vapply(built$layout$panel_params, function(params) {
        scale <- params[[axis]]
        if (is.environment(scale) && isTRUE(scale$is_discrete())) length(scale$get_limits()) else 0L
      }, integer(1)))
    }

    if (is.null(panel_width)) {
      n <- n_categories("x")
      labels <- text_in("^axis-[bt]")
      if (!is.null(labels)) labels <- labels[labels$rot %% 180 == 0, ]
      panel_width <- if (n == 0) 100 else max(40, n * max(mm_per_x, largest(labels, "width") + 2))
    }
    if (is.null(panel_height)) {
      n <- n_categories("y")
      panel_height <- if (n == 0) 80 else max(30, n * mm_per_y)
    }
    panel_width <- max(panel_width, largest(text_in("^strip-[tb]"), "width") + 4)
    panel_height <- max(panel_height, largest(text_in("^strip-[lr]"), "height") + 4)

    # panels have a relative size ("null"), everything around them a fixed size
    is_panel <- grepl("^panel", g$layout$name)
    cols <- unique(g$layout$l[is_panel])
    rows <- unique(g$layout$t[is_panel])
    around_height <- sum(mm_h(g$heights[-rows]))
    width <- sum(mm_w(g$widths[-cols])) + length(cols) * panel_width
    height <- around_height + length(rows) * panel_height

    # a title or legend can be larger than the panels
    left <- sum(mm_w(g$widths[seq_len(min(cols) - 1)]))   # titles start at the first panel
    width <- max(width, left + largest(text_in("^(title|subtitle)$"), "width") + 5)
    for (i in grep("^guide-box", g$layout$name)) {
      legend <- g$grobs[[i]]
      if (!inherits(legend, "gtable")) next
      legend_height <- sum(mm_h(legend$heights)) + 5
      # a legend beside the panels must not run into the title
      if (grepl("left|right", g$layout$name[i])) legend_height <- legend_height - 5 + around_height
      width <- max(width, sum(mm_w(legend$widths)) + 5)
      height <- max(height, legend_height)
    }
  }))
  ceiling(c(width, height))
}

#' Width, height (mm) and rotation of every text in (part of) a plot; needs an open device
#' @noRd
text_sizes <- function(grob) {
  if (!inherits(grob, "text")) return(do.call(rbind, lapply(c(as.list(grob$children), grob$grobs), text_sizes)))
  labels <- if (is.expression(grob$label)) as.list(grob$label) else as.character(grob$label)
  if (length(labels) == 0) return(NULL)
  rot <- rep_len(grob$rot, length(labels))
  gp <- grob$gp
  gp$col <- NULL   # can have one value per label
  one <- lapply(seq_along(labels), function(i) grid::textGrob(labels[[i]], rot = rot[i], gp = gp))
  data.frame(
    width = vapply(one, function(t) grid::convertWidth(grid::grobWidth(t), "mm", valueOnly = TRUE), numeric(1)),
    height = vapply(one, function(t) grid::convertHeight(grid::grobHeight(t), "mm", valueOnly = TRUE), numeric(1)),
    rot = rot)
}

#' The theme of the plots of this package
#'
#' The option \code{groupstats.theme} (a complete ggplot2 theme, e.g.
#' \code{options(groupstats.theme = ggplot2::theme_bw())}) gives all plots of the package one
#' project theme; without it they use \code{theme_minimal(base_size)}. Settings a plot needs
#' (e.g. rotated axis labels) are added on top of it.
#'
#' @param base_size base font size of the default theme.
#' @return a ggplot2 theme.
#' @examples
#' plot_theme()
#' @export
plot_theme <- function(base_size = 12) {
  theme <- getOption("groupstats.theme")
  if (is.null(theme)) return(theme_minimal(base_size = base_size))
  if (!inherits(theme, "theme")) stop("The option groupstats.theme must be a ggplot2 theme, e.g. ggplot2::theme_bw().")
  theme
}

#' Save a ggplot in the size it needs
#'
#' ggsave() with the size from \code{\link{plot_size}}: the file grows with the number of categories
#' and panels, and with the labels and legend. All plots of this package are saved with it.
#'
#' @inheritParams plot_size
#' @param file file to save the plot in (the folder is created if needed).
#' @param width,height size of the file (mm); NULL = the size the plot needs, at least min_size.
#' @param dpi resolution.
#' @param min_size smallest width and height (mm) when they are calculated.
#' @param rds TRUE = also save the ggplot object next to the file, with the extension .rds
#'   (e.g. figure.png and figure.rds), to combine plots into a figure later (readRDS(), then
#'   e.g. patchwork). Default: the option \code{groupstats.save_rds} (FALSE when not set), so
#'   \code{options(groupstats.save_rds = TRUE)} turns it on for every plot of this package.
#'   The .rds holds the data behind the plot, so store it like the data, not like the image.
#'   ggplot objects may not load in another ggplot2 version. The size the image was saved at
#'   is kept in the attribute \code{groupstats_size} of the saved object
#'   (\code{c(width = , height = )} in mm), so a figure builder can give each panel the room
#'   it needs: \code{attr(readRDS("figure.rds"), "groupstats_size")}.
#' @return the file path (invisibly).
#' @examples
#' p <- ggplot2::ggplot(mtcars, ggplot2::aes(factor(carb), mpg)) + ggplot2::geom_boxplot()
#' save_plot(tempfile(fileext = ".png"), p)
#' @export
save_plot <- function(file, plot = ggplot2::last_plot(), width = NULL, height = NULL, dpi = 300,
                      panel_width = NULL, panel_height = NULL, mm_per_x = 12, mm_per_y = 6.35,
                      min_size = c(80, 80), rds = getOption("groupstats.save_rds", FALSE)) {
  if (!(isTRUE(rds) || isFALSE(rds))) stop("`rds` must be TRUE or FALSE.")
  if (is.null(width) || is.null(height)) {
    size <- pmax(plot_size(plot, panel_width, panel_height, mm_per_x, mm_per_y), min_size)
    if (is.null(width)) width <- size[1]
    if (is.null(height)) height <- size[2]
  }
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  ggsave(file, plot = plot, width = width, height = height, units = "mm", dpi = dpi, limitsize = FALSE, bg = "white")
  if (rds) {
    attr(plot, "groupstats_size") <- c(width = width, height = height)
    saveRDS(plot, paste0(tools::file_path_sans_ext(file), ".rds"))
  }
  invisible(file)
}

#' The rows to show in a forest or lollipop plot, ordered by value
#'
#' @return the top_n_vars rows with the highest include_by (default: the largest effects, i.e.
#'         furthest from baseline), with columns .variable (factor) and .value.
#' @noRd
select_effects <- function(results_df, var_col, val_col, include_by, top_n_vars, baseline, log_scale, decreasing) {
  df <- as.data.frame(results_df)
  df$.value <- df[[val_col]]
  df <- df[!is.na(df$.value), , drop = FALSE]
  size <- if (!is.null(include_by)) {
    df[[include_by]]
  } else if (log_scale) {
    abs(log(df$.value / baseline))
  } else {
    abs(df$.value - baseline)
  }
  df <- utils::head(df[order(-size), , drop = FALSE], top_n_vars)
  df <- df[order(df$.value, decreasing = decreasing), , drop = FALSE]
  df$.variable <- factor(df[[var_col]], levels = unique(df[[var_col]]))
  df
}

#' Forest plot: estimates with confidence intervals (e.g. hazard or odds ratios)
#'
#' @param results_df results table, one row per variable.
#' @param var_col    column with the variable names.
#' @param val_col    column with the estimate.
#' @param error_min_col,error_max_col columns with the confidence limits.
#' @param colour_col optional column for the colour of the points.
#' @param colour_vals optional named colours for colour_col.
#' @param facet_col  optional column to make a panel for.
#' @param x_log_scale TRUE = log10 x-axis (for ratios).
#' @param baseline   value without an effect (dashed line).
#' @param top_n_vars maximum number of rows shown: those with the highest include_by.
#' @param include_by column that decides which rows are shown; NULL = the largest effects, in
#'                   either direction.
#' @param filename   optional file to save the plot in (the folder is created if needed).
#' @param plot_width,plot_height size in mm; NULL = calculated from the labels and the number of variables.
#' @param title,subtitle,xlab,ylab labels.
#' @return the ggplot object (invisibly); NULL if there is nothing to plot.
#' @examples
#' res <- data.frame(variable = c("age", "sex", "dose"), or = c(0.5, 1.2, 3),
#'                   low = c(0.3, 0.6, 1.4), high = c(0.8, 2.3, 6))
#' print(plot_forest(res, "variable", "or", "low", "high", xlab = "Odds ratio"))
#' @export
plot_forest <- function(results_df, var_col, val_col, error_min_col, error_max_col,
                        colour_col = NULL, colour_vals = NULL, facet_col = NULL,
                        x_log_scale = TRUE, top_n_vars = 30, include_by = NULL, baseline = 1,
                        filename = NULL, plot_width = NULL, plot_height = NULL,
                        title = NULL, subtitle = NULL, xlab = NULL, ylab = NULL) {
  df <- select_effects(results_df, var_col, val_col, include_by, top_n_vars, baseline, x_log_scale, decreasing = TRUE)
  if (nrow(df) == 0) {
    message("No data available to plot.")
    return(invisible(NULL))
  }

  p <- ggplot(df, aes(x = .data$.value, y = .data$.variable))
  if (!is.null(colour_col)) p <- p + aes(colour = .data[[colour_col]])
  p <- p +
    geom_vline(xintercept = baseline, linetype = "dashed", colour = "grey50", linewidth = 0.8) +
    geom_errorbar(aes(xmin = .data[[error_min_col]], xmax = .data[[error_max_col]]),
                  orientation = "y", width = 0.2, linewidth = 0.8) +
    geom_point(size = 3) +
    labs(title = title, subtitle = subtitle, x = xlab, y = ylab, colour = colour_col) +
    plot_theme() +
    theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 14),
          legend.position = "bottom")
  if (!is.null(colour_vals)) p <- p + scale_colour_manual(values = colour_vals)
  if (!is.null(facet_col)) p <- p + facet_wrap(facet_col, scales = "free_x")
  if (x_log_scale) p <- p + scale_x_log10()

  if (is.null(plot_height)) plot_height <- max(100, nrow(df) * 6.35)
  if (!is.null(filename)) save_plot(filename, p, plot_width, plot_height, min_size = c(150, 100))
  invisible(p)
}

#' Lollipop plot: one value per variable (e.g. log2 fold changes)
#'
#' @inheritParams plot_forest
#' @param val_col      column with the value.
#' @param colour_col   optional column for the colour (categories or numbers).
#' @param baseline     value the sticks start from; NULL = 1 for a log axis, otherwise 0.
#' @param label_values TRUE = print the values.
#' @param digits       number of significant digits of the printed values.
#' @return the ggplot object (invisibly); NULL if there is nothing to plot.
#' @export
plot_lollipop <- function(results_df, var_col, val_col, colour_col = NULL, colour_vals = NULL, facet_col = NULL,
                          baseline = NULL, x_log_scale = FALSE, top_n_vars = 30, include_by = NULL,
                          label_values = FALSE, digits = 2,
                          filename = NULL, plot_width = NULL, plot_height = NULL,
                          title = NULL, subtitle = NULL, xlab = NULL, ylab = NULL) {
  if (is.null(baseline)) baseline <- if (x_log_scale) 1 else 0
  df <- select_effects(results_df, var_col, val_col, include_by, top_n_vars, baseline, x_log_scale, decreasing = FALSE)
  if (nrow(df) == 0) {
    message("No data available to plot.")
    return(invisible(NULL))
  }
  df$.baseline <- baseline
  above <- df$.value >= baseline
  values <- as.character(signif(df$.value, digits))
  df$.label <- ifelse(above, paste0("    ", values), paste0(values, "    "))   # beside the point
  df$.hjust <- ifelse(above, 0, 1)

  colour <- if (is.null(colour_col)) list(colour = "steelblue") else list()
  p <- ggplot(df, aes(x = .data$.value, y = .data$.variable))
  if (!is.null(colour_col)) p <- p + aes(colour = .data[[colour_col]])
  p <- p +
    geom_vline(xintercept = baseline, linetype = "dashed", colour = "grey50", linewidth = 0.6) +
    do.call(geom_segment, c(list(aes(x = .data$.baseline, xend = .data$.value, yend = .data$.variable),
                                 linewidth = 0.8), colour)) +
    do.call(geom_point, c(list(size = 3), colour)) +
    labs(title = title, subtitle = subtitle, x = xlab, y = ylab, colour = colour_col) +
    plot_theme() +
    theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
          plot.title = element_text(face = "bold", size = 14), legend.position = "bottom")
  if (!is.null(colour_vals)) {
    p <- p + scale_colour_manual(values = colour_vals)
  } else if (!is.null(colour_col) && is.numeric(df[[colour_col]])) {
    p <- p + scale_colour_viridis_c(end = 0.9)
  }
  if (label_values) {
    p <- p + geom_text(aes(label = .data$.label, hjust = .data$.hjust), size = 3.2, colour = "grey20")
  }
  if (!is.null(facet_col)) p <- p + facet_wrap(facet_col, scales = "free_y")
  x_scale <- if (x_log_scale) scale_x_log10 else scale_x_continuous
  p <- p + x_scale(expand = expansion(mult = 0.15))

  if (is.null(plot_height)) plot_height <- max(100, nrow(df) * 6.35)
  if (!is.null(filename)) save_plot(filename, p, plot_width, plot_height, min_size = c(150, 100))
  invisible(p)
}

#' Volcano plot: effect size against p-value
#'
#' Variables below the p-value threshold and beyond the effect threshold are coloured and labelled.
#' The default columns are those of \code{\link{uni_wilcox}}. Variables without a finite effect or
#' without a p-value are left out.
#'
#' @param results_df results table, one row per variable.
#' @param var_col,val_col,pvalue_col columns with the variable names, the effect and the p-value.
#' @param p_thresh,fc_thresh thresholds for the p-value and the absolute effect.
#' @param filename   optional file to save the plot in (the folder is created if needed).
#' @param plot_width,plot_height,res size (mm; NULL = from the number of labelled variables) and resolution.
#' @param title,xlab,ylab labels.
#' @param direction_labels optional c(negative side, positive side): what a negative and a positive effect
#'   mean, e.g. \code{c("Higher at day 0", "Higher at day 14")}. Drawn with an arrow in the bottom-left and
#'   bottom-right corner of the panel, in the colours of the decreased and increased variables; the y-axis
#'   is extended slightly below 0 to make room. For \code{\link{uni_wilcox}} results, log2_fc is
#'   log2(median group 2 / median group 1), so a positive effect means higher in group 2. NULL = no labels.
#' @return the ggplot object (invisibly); NULL if there is nothing to plot.
#' @examples
#' res <- data.frame(variable = letters[1:4], log2_fc = c(-2, 0.1, 1, 3), p_adjusted_fdr = c(0.001, 0.5, 0.2, 0.01))
#' plot_volcano(res, direction_labels = c("Higher at day 0", "Higher at day 14"))
#' @export
plot_volcano <- function(results_df, var_col = "variable", val_col = "log2_fc", pvalue_col = "p_adjusted_fdr",
                         p_thresh = 0.05, fc_thresh = 0.5, filename = NULL, plot_width = NULL, plot_height = NULL,
                         title = "Volcano Plot", xlab = "log2 fold-change", ylab = "-log10 (p-value)", res = 300,
                         direction_labels = NULL) {
  if (!is.null(direction_labels) &&
      (!is.character(direction_labels) || length(direction_labels) != 2 || anyNA(direction_labels))) {
    stop("`direction_labels` must be NULL or two strings: c(negative side, positive side).", call. = FALSE)
  }
  df <- as.data.frame(results_df)
  df <- df[is.finite(df[[val_col]]) & !is.na(df[[pvalue_col]]), , drop = FALSE]
  if (nrow(df) == 0) {
    message("No data available to plot.")
    return(invisible(NULL))
  }
  df$.value <- df[[val_col]]
  df$.logp <- -log10(pmax(df[[pvalue_col]], 1e-300))   # p = 0 cannot be drawn
  highlighted <- df[df[[pvalue_col]] < p_thresh & abs(df$.value) > fc_thresh, , drop = FALSE]
  highlighted$.direction <- ifelse(highlighted$.value > 0, "Increased", "Decreased")
  x_max <- max(abs(df$.value))
  direction_colours <- c(Increased = "#D55E00", Decreased = "#0072B2")
  # With direction labels the y-axis starts a little below 0, so the labels in the bottom corners sit
  # under the points with p close to 1 instead of on top of them.
  y_lim <- if (is.null(direction_labels)) NULL else {
    y_top <- max(df$.logp, -log10(p_thresh))
    c(-0.08 * y_top, y_top)
  }

  p <- ggplot(df, aes(x = .data$.value, y = .data$.logp)) +
    geom_point(alpha = 0.2, colour = "grey40") +
    geom_hline(yintercept = -log10(p_thresh), colour = "red", linetype = "dashed", linewidth = 0.6) +
    geom_vline(xintercept = c(-fc_thresh, fc_thresh), colour = "red", linetype = "dashed", linewidth = 0.6) +
    labs(title = title, x = xlab, y = ylab) +
    plot_theme() +
    theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
          legend.position = "none") +
    coord_cartesian(xlim = c(-x_max, x_max), ylim = y_lim)
  if (!is.null(direction_labels)) {
    p <- p + annotate("text", x = c(-Inf, Inf), y = -Inf, hjust = c(-0.03, 1.03), vjust = -0.4,
                      label = c(paste("\u2190", direction_labels[1]), paste(direction_labels[2], "\u2192")),
                      colour = direction_colours[c("Decreased", "Increased")], fontface = "bold", size = 3.5)
  }
  if (nrow(highlighted) > 0) {
    p <- p +
      geom_point(data = highlighted, aes(colour = .data$.direction)) +
      scale_colour_manual(values = direction_colours) +
      ggrepel::geom_label_repel(data = highlighted, aes(label = .data[[var_col]]), fill = "white",
                                colour = "black", box.padding = 0.3, segment.color = "grey",
                                max.overlaps = Inf, size = 3.5, seed = 2024)
  }
  side <- max(120, 27 * sqrt(nrow(highlighted)))   # labels cover about a quarter of the panel
  if (!is.null(filename)) {
    save_plot(filename, p, plot_width, plot_height, res, panel_width = side, panel_height = side, min_size = c(150, 150))
  }
  invisible(p)
}

#' Scatter plot of two numeric columns, with the result of a correlation test
#'
#' One point per row, a linear fit line and, per panel, the correlation coefficient, p-value and
#' number of points from \code{stats}. No test is done here: pass the output of
#' \code{\link{calc_correlation}} (with \code{grouping_cols = facet_col} when there are panels), so the
#' plot shows the same, multiple-testing corrected, p-values as the results table. The fit line only
#' guides the eye; for a Spearman correlation the test is on the ranks, not on this line.
#' Rows with a missing value in \code{x_col} or \code{y_col} are left out.
#'
#' @param data       data frame, one row per observation (e.g. per patient).
#' @param x_col,y_col numeric columns on the x- and y-axis.
#' @param facet_col  column(s) to make a panel for; must also be columns of \code{stats}.
#' @param stats      correlation results, one row per panel, with a cor (or r) column and p.adj or p;
#'                   NULL = no label. A method column ("Spearman"/"Pearson") gives the symbol (rho or r).
#'                   Rows with var1/var2 columns are only used when they name x_col and y_col.
#' @param colour_col optional column to colour the points by (the fit line stays one line per panel).
#' @param palette    colours for colour_col. A named palette is only used when it has every group.
#' @param line       "lm" = linear fit line with its confidence band (se), "none" = no line.
#' @param se         TRUE = show the confidence band of the fit line.
#' @param digits     decimals of the correlation coefficient.
#' @param title,subtitle,xlab,ylab labels.
#' @param facet_ncol,facet_nrow layout of the panels.
#' @param facet_scales "free" (default), "free_y", "free_x" or "fixed", as in ggplot2's facet_wrap().
#' @param file       optional file to save the plot in (the folder is created if needed).
#' @param width,height,dpi size (mm; NULL = 80 x 80 mm per panel plus labels and legend) and resolution.
#' @return the ggplot object (invisibly).
#' @examples
#' set.seed(1)
#' d <- data.frame(population = rep(c("CD4", "CD8"), each = 20), dose = runif(40))
#' d$expansion <- d$dose + rnorm(40, sd = 0.3)
#' res <- calc_correlation(d, x_col = "dose", y_col = "expansion", grouping_cols = "population")
#' p <- plot_correlation(d, "dose", "expansion", facet_col = "population", stats = res)
#' # print(p) draws it (not run in the check: the pdf device on Windows cannot draw the Greek rho)
#' @export
plot_correlation <- function(data, x_col, y_col, facet_col = NULL, stats = NULL, colour_col = NULL,
                             palette = NULL, line = c("lm", "none"), se = TRUE, digits = 2,
                             title = NULL, subtitle = NULL, xlab = x_col, ylab = y_col,
                             facet_ncol = NULL, facet_nrow = NULL, facet_scales = "free",
                             file = NULL, width = NULL, height = NULL, dpi = 300) {
  line <- match.arg(line)
  missing_cols <- setdiff(c(x_col, y_col, facet_col, colour_col), names(data))
  if (length(missing_cols) > 0) stop("data has no column(s): ", paste(missing_cols, collapse = ", "), call. = FALSE)
  data <- as.data.frame(data)
  data <- data[!is.na(data[[x_col]]) & !is.na(data[[y_col]]), , drop = FALSE]
  if (nrow(data) == 0) stop("No rows with a value for ", x_col, " and ", y_col, ".", call. = FALSE)
  if (!is.null(colour_col) && !is.numeric(data[[colour_col]])) data[[colour_col]] <- droplevels(as.factor(data[[colour_col]]))

  p <- ggplot(data, aes(x = .data[[x_col]], y = .data[[y_col]]))
  if (line == "lm") {
    p <- p + geom_smooth(method = "lm", formula = y ~ x, se = se, colour = "grey30", fill = "grey85", linewidth = 0.8)
  }
  p <- p + if (is.null(colour_col)) {
    geom_point(colour = "steelblue", size = 2, alpha = 0.8)
  } else {
    geom_point(aes(colour = .data[[colour_col]]), size = 2, alpha = 0.8)
  }
  labels <- if (!is.null(stats)) correlation_labels(stats, data, x_col, y_col, facet_col, digits)
  if (!is.null(labels) && nrow(labels) > 0) {
    p <- p + geom_text(data = labels, aes(x = -Inf, y = Inf, label = .data$.label),
                       hjust = -0.05, vjust = 1.5, size = 3.5, colour = "grey20", inherit.aes = FALSE)
  }
  p <- p +
    scale_y_continuous(expand = expansion(mult = c(0.05, if (is.null(labels)) 0.05 else 0.15))) +
    labs(title = title, subtitle = subtitle, x = xlab, y = ylab, colour = colour_col) +
    plot_theme() +
    theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 14))
  if (!is.null(colour_col) && !is.null(palette) && !is.numeric(data[[colour_col]]) &&
      (is.null(names(palette)) || all(levels(data[[colour_col]]) %in% names(palette)))) {
    p <- p + scale_colour_manual(values = palette)
  }
  if (!is.null(facet_col)) {
    p <- p + facet_wrap(facet_col, scales = facet_scales, ncol = facet_ncol, nrow = facet_nrow)
  }
  if (!is.null(file)) save_plot(file, p, width, height, dpi, panel_width = 80, panel_height = 80)
  invisible(p)
}

#' One label per panel: correlation, p-value and n
#' @noRd
correlation_labels <- function(stats, data, x_col, y_col, facet_col, digits) {
  stats <- as.data.frame(stats)
  if (all(c("var1", "var2") %in% names(stats))) {
    keep <- (stats$var1 == x_col & stats$var2 == y_col) | (stats$var1 == y_col & stats$var2 == x_col)
    stats <- stats[keep, , drop = FALSE]
  }
  cor_col <- intersect(c("cor", "r"), names(stats))
  p_col <- intersect(c("p.adj", "p"), names(stats))
  if (length(cor_col) == 0 || length(p_col) == 0) {
    stop("stats needs a cor (or r) column and a p.adj (or p) column, as from calc_correlation().", call. = FALSE)
  }
  missing_cols <- setdiff(facet_col, names(stats))
  if (length(missing_cols) > 0) {
    stop("stats has no column(s) ", paste(missing_cols, collapse = ", "),
         ": run calc_correlation() with grouping_cols = facet_col.", call. = FALSE)
  }
  stats <- stats[!is.na(stats[[cor_col[1]]]), c(facet_col, cor_col[1], p_col[1], intersect("method", names(stats))), drop = FALSE]
  if (anyDuplicated(stats[facet_col]) || (is.null(facet_col) && nrow(stats) > 1)) {
    stop("stats has more than one result per panel: give one row per ",
         if (is.null(facet_col)) "plot (or set facet_col)" else paste(facet_col, collapse = " x "), ".", call. = FALSE)
  }
  if (nrow(stats) == 0) return(stats)

  # n per panel; results for panels without data are left out (they would add empty panels)
  panel <- if (is.null(facet_col)) data.frame(.n = nrow(data)) else
    stats::aggregate(list(.n = rep(1L, nrow(data))), data[facet_col], length)
  if (!is.null(facet_col)) {
    for (col in facet_col) stats[[col]] <- as.character(stats[[col]])
    for (col in facet_col) panel[[col]] <- as.character(panel[[col]])
    stats <- merge(stats, panel, by = facet_col)
  } else {
    stats$.n <- panel$.n
  }

  symbol <- if ("method" %in% names(stats)) ifelse(tolower(stats$method) == "pearson", "r", "\u03c1") else "r"
  p <- stats[[p_col[1]]]
  p_text <- ifelse(p < 0.001, "< 0.001", paste("=", signif(p, 2)))
  stats$.label <- paste0(symbol, " = ", formatC(stats[[cor_col[1]]], digits = digits, format = "f"), ", ",
                         p_col[1], " ", p_text, ", n = ", stats$.n)
  # facet values back in the type of data (e.g. numbers), so the labels land in the same panels
  for (col in facet_col) stats[[col]] <- data[[col]][match(stats[[col]], as.character(data[[col]]))]
  stats[c(facet_col, ".label")]
}

#' Stacked bars: mean composition per group (e.g. cell populations per time point)
#'
#' Every bar shows the mean value of each part over the samples. A part that is absent in a sample
#' must be in the data as 0, otherwise its mean is too high.
#'
#' @param data     long data, one row per sample and part.
#' @param x_col    column with the bars.
#' @param y_col    column with the values (e.g. percentages).
#' @param part_col column with the parts of a bar (factor levels give the order).
#' @param facet_col optional column(s) to make a panel for.
#' @param agg_fun  summary over the samples, called with na.rm = TRUE.
#' @param position "stack" = the values themselves, "fill" = scaled to 100\% per bar.
#' @param palette  colours of the parts; NULL = ggplot2 colours.
#' @param title,xlab,ylab,legend labels.
#' @param file     optional file to save the plot in (the folder is created if needed).
#' @param width,height,dpi size (mm; NULL = from the number of bars and panels) and resolution of the file.
#' @return the ggplot object (invisibly); its data are the summarised values (.mean).
#' @examples
#' d <- data.frame(tp = rep(c("t0", "t1"), each = 4), cell = c("T", "B"),
#'                 pct = c(70, 30, 60, 40, 50, 50, 40, 60))
#' print(plot_composition(d, "tp", "pct", "cell"))
#' @export
plot_composition <- function(data, x_col, y_col, part_col, facet_col = NULL, agg_fun = mean,
                             position = c("stack", "fill"), palette = NULL,
                             title = NULL, xlab = "", ylab = NULL, legend = part_col,
                             file = NULL, width = NULL, height = NULL, dpi = 300) {
  position <- match.arg(position)
  if (is.null(ylab)) ylab <- if (position == "fill") "Proportion (%)" else y_col
  means <- as.data.frame(data) %>%
    group_by(across(all_of(c(x_col, part_col, facet_col)))) %>%
    dplyr::summarise(.mean = agg_fun(.data[[y_col]], na.rm = TRUE), .groups = "drop")

  p <- ggplot(means, aes(x = .data[[x_col]], y = .data$.mean, fill = .data[[part_col]])) +
    geom_col(position = position, colour = "white", linewidth = 0.2, width = 0.75) +
    labs(title = title, x = xlab, y = ylab, fill = legend) +
    plot_theme() +
    theme(plot.title = element_text(face = "bold"), axis.text.x = element_text(angle = 45, hjust = 1),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank())
  if (position == "fill") p <- p + scale_y_continuous(labels = function(x) 100 * x)
  if (!is.null(palette)) p <- p + scale_fill_manual(values = palette)
  if (!is.null(facet_col)) p <- p + facet_wrap(facet_col)
  panel_width <- max(40, n_distinct(means[[x_col]]) * 10)
  if (!is.null(file)) save_plot(file, p, width, height, dpi, panel_width, panel_height = 75)
  invisible(p)
}

#' Stacked bars: how often each outcome occurs per group
#'
#' One bar per group, with the number and percentage of rows per outcome. A p-value (e.g. from
#' \code{\link{calc_chisq}}) can be shown as subtitle.
#'
#' @param data          data with one row per observation.
#' @param cluster_col   column with the groups (bars).
#' @param outcome_col   column that splits each bar.
#' @param color_palette colours of the outcomes; NULL = ggplot2 colours.
#' @param title         plot title.
#' @param p_value       number, or text for the subtitle.
#' @param xlab,ylab     axis labels.
#' @param filename      optional file to save the plot in (the folder is created if needed).
#' @param width_mm,height_mm size; NULL = calculated from the number of bars and the labels.
#' @return the ggplot object (invisibly).
#' @export
plot_contingency_barplot <- function(data, cluster_col, outcome_col, color_palette = NULL, title = NULL,
                                     p_value = NULL, xlab = cluster_col, ylab = "Percentage (%)",
                                     filename = NULL, width_mm = NULL, height_mm = NULL) {
  counts <- as.data.frame(data) %>%
    dplyr::count(across(all_of(c(cluster_col, outcome_col))), name = ".n") %>%
    group_by(across(all_of(cluster_col))) %>%
    mutate(.pct = 100 * .data$.n / sum(.data$.n)) %>%
    ungroup()
  subtitle <- if (is.numeric(p_value)) paste("p =", format.pval(p_value, digits = 3, eps = 0.001)) else p_value

  p <- ggplot(counts, aes(x = .data[[cluster_col]], y = .data$.pct, fill = .data[[outcome_col]])) +
    geom_col() +
    geom_text(aes(label = paste0("n = ", .data$.n, "\n(", round(.data$.pct), "%)")),
              position = position_stack(vjust = 0.5), size = 3, colour = "white", fontface = "bold") +
    labs(title = title, subtitle = subtitle, x = xlab, y = ylab, fill = outcome_col) +
    plot_theme(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.major.x = element_blank(),
          plot.title = element_text(face = "bold", size = 12),
          plot.subtitle = element_text(face = "italic", size = 10, colour = "grey30"))
  if (!is.null(color_palette)) p <- p + scale_fill_manual(values = color_palette)
  if (is.null(width_mm)) width_mm <- max(100, n_distinct(counts[[cluster_col]]) * 15 + 40)
  if (!is.null(filename)) save_plot(filename, p, width_mm, height_mm, min_size = c(100, 120))
  invisible(p)
}

#' Combine saved plots into one figure (e.g. for a manuscript)
#'
#' Reads the plot objects that \code{\link{save_plot}} saves next to each image with
#' \code{rds = TRUE} or \code{options(groupstats.save_rds = TRUE)} (figure.png -> figure.rds) and puts
#' them side by side with patchwork, with panel letters. A Kaplan-Meier plot
#' (ggsurvplot) keeps its risk table under the curve. The plots are combined as they
#' were saved: axes, scales and legends are not aligned between them.
#'
#' Size: save_plot() (>= 0.12.0) keeps the size each image was saved at in the attribute
#' groupstats_size of the .rds. Each column gets the width of its widest panel and each row
#' the height of its tallest panel, so a boxplot with many groups gets more room than one
#' with two. A panel without a saved size (an .rds from groupstats 0.11.0, or a plot object
#' that was not saved) gets panel_width x panel_height.
#'
#' @param plots the images (.png, .pdf, ...) or their .rds files, or plot objects; the
#'   order is the order of the panels. Stops when a .rds is missing (the image was saved
#'   before groupstats 0.11.0, without the option, or not by groupstats).
#' @param file optional image to save the figure in (save_plot(); with the rds option, also
#'   the combined figure as .rds, with its size, so it can be a panel of a larger figure)
#' @param ncol,nrow layout (patchwork::wrap_plots()); NULL = a near-square grid, filled by row
#' @param tag_levels panel letters ("A" = A, B, C; "a"; NULL = none)
#' @param collect_legends TRUE = identical legends shown once
#' @param panel_width,panel_height size (mm) of a panel without a saved size
#' @param width,height size of the figure in mm; NULL = the sum of the column widths / row
#'   heights. Required with a patchwork `design` in `...`.
#' @param ... passed to patchwork::wrap_plots() (e.g. byrow, design, or widths / heights to
#'   replace the relative column widths / row heights taken from the saved sizes)
#' @return the patchwork object (invisibly)
#' @examples
#' \dontrun{
#'   save_plot("a.png", plot_a, rds = TRUE)
#'   save_plot("b.png", plot_b, rds = TRUE)
#'   combine_saved_plots(c("a.png", "b.png"), file = "figure_1.png", ncol = 2)
#' }
#' @export
combine_saved_plots <- function(plots, file = NULL, ncol = NULL, nrow = NULL, tag_levels = "A",
                                collect_legends = FALSE, panel_width = 120, panel_height = 120,
                                width = NULL, height = NULL, ...) {
  check_suggested("patchwork", "combine_saved_plots()")
  if (is.character(plots)) {
    rds_files <- paste0(tools::file_path_sans_ext(plots), ".rds")
    missing_rds <- rds_files[!file.exists(rds_files)]
    if (length(missing_rds) > 0) stop("combine_saved_plots: no saved plot object (.rds) for: ",
                                      paste(missing_rds, collapse = ", "))
    plots <- lapply(rds_files, readRDS)
  }
  if (inherits(plots, "gg") || inherits(plots, "ggsurvplot")) plots <- list(plots)
  # size each plot was saved at (mm), or the default panel size
  sizes <- vapply(plots, function(p) {
    size <- attr(p, "groupstats_size")
    if (is.null(size)) c(panel_width, panel_height) else unname(size)
  }, numeric(2))
  panels <- lapply(seq_along(plots), function(i) {
    p <- plots[[i]]
    if (inherits(p, "ggsurvplot")) {
      if (is.null(p$table)) return(p$plot)
      # curve and risk table as one panel (one letter)
      return(patchwork::wrap_elements(full = patchwork::patchworkGrob(
        patchwork::wrap_plots(p$plot, p$table, ncol = 1, heights = c(3, 1)))))
    }
    if (!inherits(p, "ggplot") && !inherits(p, "patchwork")) {
      stop("combine_saved_plots: plot ", i, " is not a ggplot, patchwork or ggsurvplot (class: ",
           paste(class(p), collapse = "/"), ")")
    }
    p
  })
  extra <- list(...)
  if (!is.null(extra$design)) {
    # a free layout: the panel positions are not known here
    if (!is.null(file) && (is.null(width) || is.null(height))) {
      stop("combine_saved_plots: give width and height when using a patchwork design")
    }
    col_widths <- row_heights <- NULL
  } else {
    # the grid patchwork uses when ncol / nrow are not given (as facet_wrap())
    n <- length(panels)
    if (is.null(ncol) && is.null(nrow)) ncol <- ceiling(sqrt(n))
    if (is.null(ncol)) ncol <- ceiling(n / nrow)
    if (is.null(nrow)) nrow <- ceiling(n / ncol)
    if (ncol * nrow < n) stop("combine_saved_plots: ", n, " plots do not fit in ", nrow, " x ", ncol)
    byrow <- if (is.null(extra$byrow)) TRUE else extra$byrow
    idx <- seq_len(n) - 1
    col <- if (byrow) idx %% ncol + 1 else idx %/% nrow + 1
    row <- if (byrow) idx %/% ncol + 1 else idx %% nrow + 1
    col_widths <- vapply(seq_len(ncol), function(j) max(c(0, sizes[1, col == j])), numeric(1))
    row_heights <- vapply(seq_len(nrow), function(i) max(c(0, sizes[2, row == i])), numeric(1))
    # an empty column / row (fewer plots than cells) gets the default size
    col_widths[col_widths == 0] <- panel_width
    row_heights[row_heights == 0] <- panel_height
    if (is.null(extra$widths)) extra$widths <- col_widths
    if (is.null(extra$heights)) extra$heights <- row_heights
  }
  figure <- do.call(patchwork::wrap_plots,
                    c(list(panels, ncol = ncol, nrow = nrow,
                           guides = if (collect_legends) "collect" else "auto"), extra)) +
    patchwork::plot_annotation(tag_levels = tag_levels)
  if (!is.null(file)) {
    if (is.null(width)) width <- sum(col_widths)
    if (is.null(height)) height <- sum(row_heights)
    save_plot(file, figure, width = width, height = height)
  }
  invisible(figure)
}
