# =============================================================================================
# R/plots.R - plots of test results and compositions (boxplots: boxplot.R, heatmaps: heatmaps.R)
# =============================================================================================
# The plots run no tests: they draw results they are given.
# =============================================================================================

#' Size (mm) a ggplot needs: its panels plus the measured axes, strips, titles and legends
#'
#' @param panel width and height (mm) of one panel. Panels are widened if a strip label needs it.
#' @return c(width, height).
#' @noRd
plot_size <- function(p, panel) {
  # measuring text needs a graphics device; without one R would write Rplots.pdf
  current <- grDevices::dev.cur()
  grDevices::pdf(NULL)
  on.exit({
    grDevices::dev.off()
    if (current > 1) grDevices::dev.set(current)
  })
  mm_w <- function(u) grid::convertWidth(u, "mm", valueOnly = TRUE)
  mm_h <- function(u) grid::convertHeight(u, "mm", valueOnly = TRUE)
  text_width <- function(label, size, face = "plain") {
    if (length(label) == 0) return(0)
    max(mm_w(do.call(grid::unit.c, lapply(as.character(label), function(l) {
      grid::grobWidth(grid::textGrob(l, gp = grid::gpar(fontsize = size, fontface = face)))
    }))))
  }

  suppressWarnings({   # saving the plot gives the same warnings
    built <- ggplot2::ggplot_build(p)
    g <- ggplot2::ggplot_gtable(built)
    facets <- names(p$facet$params$facets)
    strips <- unlist(lapply(built$layout$layout[facets], as.character))
    panel[1] <- max(panel[1], text_width(strips, 10) + 4)

    # panels have a relative size ("null"), everything around them a fixed size
    relative_w <- grid::unitType(g$widths) == "null"
    relative_h <- grid::unitType(g$heights) == "null"
    width <- sum(mm_w(g$widths[!relative_w])) + sum(relative_w) * panel[1]
    height <- sum(mm_h(g$heights[!relative_h])) + sum(relative_h) * panel[2]

    # a legend or title can be larger than the panels
    legends <- g$grobs[grepl("^guide-box", g$layout$name)]
    legends <- legends[vapply(legends, inherits, logical(1), "gtable")]
    for (l in legends) {
      width <- max(width, sum(mm_w(l$widths)) + 5)
      height <- max(height, sum(mm_h(l$heights)) + 5)
    }
    around <- sum(mm_w(g$widths[seq_len(which(relative_w)[1] - 1)]))   # titles start at the first panel
    width <- max(width, around + 5 + text_width(p$labels$title, 14.4, "bold"),
                 around + 5 + text_width(p$labels$subtitle, 12))
  })
  ceiling(c(width, height))
}

#' Save a ggplot; creates the folder. Sizes in mm.
#'
#' @param width,height NULL = the size the plot needs (plot_size()), at least min_size.
#' @param panel,min_size width and height: of one panel, and the smallest size of the file.
#' @noRd
save_plot <- function(p, file, width, height, dpi = 300, panel = c(100, 80), min_size = c(80, 80)) {
  if (is.null(width) || is.null(height)) {
    size <- pmax(plot_size(p, panel), min_size)
    if (is.null(width)) width <- size[1]
    if (is.null(height)) height <- size[2]
  }
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  ggsave(file, plot = p, width = width, height = height, units = "mm", dpi = dpi, limitsize = FALSE)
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
    theme_minimal(base_size = 12) +
    theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 14),
          legend.position = "bottom")
  if (!is.null(colour_vals)) p <- p + scale_colour_manual(values = colour_vals)
  if (!is.null(facet_col)) p <- p + facet_wrap(facet_col, scales = "free_x")
  if (x_log_scale) p <- p + scale_x_log10()

  if (is.null(plot_height)) plot_height <- max(100, nrow(df) * 6.35)
  if (!is.null(filename)) save_plot(p, filename, plot_width, plot_height, min_size = c(150, 100))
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
    theme_minimal(base_size = 12) +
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
  if (!is.null(filename)) save_plot(p, filename, plot_width, plot_height, min_size = c(150, 100))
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
#' @return the ggplot object (invisibly); NULL if there is nothing to plot.
#' @export
plot_volcano <- function(results_df, var_col = "variable", val_col = "log2_fc", pvalue_col = "p_adjusted_fdr",
                         p_thresh = 0.05, fc_thresh = 0.5, filename = NULL, plot_width = NULL, plot_height = NULL,
                         title = "Volcano Plot", xlab = "log2 fold-change", ylab = "-log10 (p-value)", res = 300) {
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

  p <- ggplot(df, aes(x = .data$.value, y = .data$.logp)) +
    geom_point(alpha = 0.2, colour = "grey40") +
    geom_hline(yintercept = -log10(p_thresh), colour = "red", linetype = "dashed", linewidth = 0.6) +
    geom_vline(xintercept = c(-fc_thresh, fc_thresh), colour = "red", linetype = "dashed", linewidth = 0.6) +
    labs(title = title, x = xlab, y = ylab) +
    theme_minimal(base_size = 12) +
    theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
          legend.position = "none") +
    coord_cartesian(xlim = c(-x_max, x_max))
  if (nrow(highlighted) > 0) {
    p <- p +
      geom_point(data = highlighted, aes(colour = .data$.direction)) +
      scale_colour_manual(values = c(Increased = "#D55E00", Decreased = "#0072B2")) +
      ggrepel::geom_label_repel(data = highlighted, aes(label = .data[[var_col]]), fill = "white",
                                colour = "black", box.padding = 0.3, segment.color = "grey",
                                max.overlaps = Inf, size = 3.5, seed = 2024)
  }
  side <- max(120, 27 * sqrt(nrow(highlighted)))   # labels cover about a quarter of the panel
  if (!is.null(filename)) save_plot(p, filename, plot_width, plot_height, res, c(side, side), c(150, 150))
  invisible(p)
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
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(face = "bold"), axis.text.x = element_text(angle = 45, hjust = 1),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank())
  if (position == "fill") p <- p + scale_y_continuous(labels = function(x) 100 * x)
  if (!is.null(palette)) p <- p + scale_fill_manual(values = palette)
  if (!is.null(facet_col)) p <- p + facet_wrap(facet_col)
  panel <- c(max(40, n_distinct(means[[x_col]]) * 10), 75)
  if (!is.null(file)) save_plot(p, file, width, height, dpi, panel)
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
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.major.x = element_blank(),
          plot.title = element_text(face = "bold", size = 12),
          plot.subtitle = element_text(face = "italic", size = 10, colour = "grey30"))
  if (!is.null(color_palette)) p <- p + scale_fill_manual(values = color_palette)
  if (is.null(width_mm)) width_mm <- max(100, n_distinct(counts[[cluster_col]]) * 15 + 40)
  if (!is.null(filename)) save_plot(p, filename, width_mm, height_mm, min_size = c(100, 120))
  invisible(p)
}
