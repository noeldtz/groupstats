# =============================================================================================
# R/heatmaps.R - heatmaps of long data and of correlations (ComplexHeatmap)
# =============================================================================================
# ComplexHeatmap (Bioconductor), circlize and RColorBrewer are only needed for these functions.
# =============================================================================================

#' Stop with a clear message when the heatmap packages are not installed
#' @noRd
need_heatmap_packages <- function() {
  for (p in c("ComplexHeatmap", "circlize", "RColorBrewer")) {
    if (!requireNamespace(p, quietly = TRUE)) {
      stop("This plot needs the package ", p, ": BiocManager::install(\"", p, "\")", call. = FALSE)
    }
  }
}

#' Save a heatmap as .pdf or .png; creates the folder. Sizes in mm.
#' @noRd
save_heatmap <- function(ht, file, width, height, res, ...) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  if (tolower(tools::file_ext(file)) == "pdf") {
    grDevices::pdf(file, width = width / 25.4, height = height / 25.4)
  } else {
    grDevices::png(file, width = width, height = height, units = "mm", res = res)
  }
  on.exit(grDevices::dev.off())
  ComplexHeatmap::draw(ht, ...)
}

#' Colours for the column annotations: a palette per column with categories, green for numbers
#' @noRd
annotation_colours <- function(annotation) {
  palettes <- c("Set2", "Set1", "Dark2", "Accent", "Paired")
  colours <- list()
  i <- 0
  for (col in names(annotation)) {
    v <- annotation[[col]]
    if (is.numeric(v)) {
      colours[[col]] <- circlize::colorRamp2(
        c(min(v, na.rm = TRUE), mean(range(v, na.rm = TRUE)), max(v, na.rm = TRUE)),
        c("#F7FCF5", "#74C476", "#00441B"))
    } else {
      categories <- as.character(unique(v[!is.na(v)]))
      n <- length(categories)
      palette <- palettes[i %% length(palettes) + 1]
      i <- i + 1
      n_max <- RColorBrewer::brewer.pal.info[palette, "maxcolors"]
      cols <- RColorBrewer::brewer.pal(min(max(3, n), n_max), palette)
      if (n > n_max) cols <- grDevices::colorRampPalette(cols)(n)
      colours[[col]] <- stats::setNames(cols[seq_len(n)], categories)
    }
  }
  colours
}

#' Members of each slice of a split heatmap, in the order they are drawn
#' @noRd
slice_members <- function(slices, members, name) {
  if (!is.list(slices)) return(NULL)
  res <- data.frame(members[unlist(slices, use.names = FALSE)],
                    factor(rep(seq_along(slices), lengths(slices))))
  stats::setNames(res, c(name, "Cluster"))
}

#' Heatmap of long data, optionally with significance stars
#'
#' One cell per combination of heatmap_row_var and heatmap_col_var; several values for a cell are
#' summarised with agg_fun. Columns are in numeric order when their names are numbers (e.g. days),
#' otherwise in the order of the factor levels, or of the data. Rows are clustered (complete
#' linkage) unless cluster_rows is given. Colours: blue - white (0) - red, from the 5th to the 95th
#' percentile; give \code{col} for other colours.
#'
#' @param data            long data.
#' @param value_col       column with the values.
#' @param heatmap_row_var,heatmap_col_var columns that define the rows and the columns.
#' @param pvalue_col      optional column with p-values, shown as ***, **, * (< 0.05) and . (< 0.1);
#'                        ? = no p-value.
#' @param scale           TRUE = z-score per row.
#' @param agg_fun         summary of several values; NULL = mean.
#' @param missing_value   value for combinations that are not in the data, filled in before scaling.
#'                        NA = leave them out of the z-scores and show them in grey.
#' @param col_anno_df     optional data frame with annotations of the columns: heatmap_col_var plus
#'                        the annotation columns.
#' @param col_anno_colors optional list of colours per annotation.
#' @param filename        optional .pdf or .png file (the folder is created if needed).
#' @param plot_width,plot_height size in mm; NULL = from the number of columns and rows.
#' @param title           title, also the name of the legend.
#' @param res             resolution of a .png.
#' @param return_clusters TRUE = also return the members of the clusters; needs row_split and/or
#'                        column_split.
#' @param ...             arguments for ComplexHeatmap::Heatmap(), e.g. cluster_columns, row_split.
#' @return the Heatmap (invisibly), or with return_clusters a list with plot, row_clusters
#'         (Row_Var, Cluster), col_clusters (Col_Var, Cluster) and clusters (the first of these two
#'         that exists).
#' @export
plot_heatmap_long_df <- function(data, value_col, heatmap_row_var, heatmap_col_var, pvalue_col = NULL,
                                 scale = FALSE, agg_fun = NULL, missing_value = 0,
                                 col_anno_df = NULL, col_anno_colors = NULL,
                                 filename = NULL, plot_width = NULL, plot_height = NULL, title,
                                 res = 300, return_clusters = FALSE, ...) {
  need_heatmap_packages()
  df <- as.data.frame(data)
  if (nrow(df) == 0) {
    message("No data available to plot.")
    return(invisible(NULL))
  }
  if (is.null(agg_fun)) agg_fun <- mean

  # ---- matrices of the values and the p-values ----
  rows <- as.character(df[[heatmap_row_var]])
  cols <- as.character(df[[heatmap_col_var]])
  row_names <- unique(rows)
  col_names <- unique(cols)
  col_numbers <- suppressWarnings(as.numeric(col_names))
  if (!all(is.na(col_numbers))) {
    col_names <- col_names[order(col_numbers)]
  } else if (is.factor(df[[heatmap_col_var]])) {
    col_names <- intersect(levels(df[[heatmap_col_var]]), col_names)
  }
  to_matrix <- function(column) {
    m <- tapply(df[[column]], list(factor(rows, row_names), factor(cols, col_names)), agg_fun)
    matrix(as.numeric(m), nrow(m), dimnames = list(row_names, col_names))
  }
  mat <- to_matrix(value_col)
  mat[is.na(mat)] <- missing_value
  if (scale) {
    absent <- is.na(mat)
    mat[] <- t(base::scale(t(mat)))
    mat[is.na(mat) & !absent] <- 0   # rows without variation
  }
  stars <- NULL
  if (!is.null(pvalue_col)) {
    stars <- stats::symnum(to_matrix(pvalue_col), cutpoints = c(0, 0.001, 0.01, 0.05, 0.1, 1),
                           symbols = c("***", "**", "*", ".", " "))
  }

  # ---- annotation of the columns ----
  top_annotation <- NULL
  if (!is.null(col_anno_df)) {
    annotation <- as.data.frame(col_anno_df)
    annotation <- annotation[match(col_names, as.character(annotation[[heatmap_col_var]])),
                             names(annotation) != heatmap_col_var, drop = FALSE]
    if (ncol(annotation) > 0) {
      if (is.null(col_anno_colors)) col_anno_colors <- annotation_colours(annotation)
      top_annotation <- ComplexHeatmap::HeatmapAnnotation(
        df = annotation, col = col_anno_colors, show_annotation_name = TRUE,
        annotation_name_gp = grid::gpar(fontsize = 9, fontface = "bold"))
    }
  }

  # ---- heatmap ----
  # 0 is always white; with only positive (or only negative) values one colour is used
  limits <- stats::quantile(mat, c(0.05, 0.95), na.rm = TRUE, names = FALSE)
  limits <- c(min(limits[1], 0), max(limits[2], 0))
  if (diff(limits) == 0) limits <- c(-1, 1)
  used <- c(limits[1] < 0, TRUE, limits[2] > 0)
  args <- utils::modifyList(
    list(matrix = mat, name = title, column_title = title, top_annotation = top_annotation,
         col = circlize::colorRamp2(c(limits[1], 0, limits[2])[used], c("blue", "white", "red")[used]),
         cell_fun = if (!is.null(stars)) function(j, i, x, y, width, height, fill) {
           grid::grid.text(stars[i, j], x, y, gp = grid::gpar(fontsize = 10, col = "black"))
         },
         heatmap_legend_param = list(direction = "horizontal")),
    list(...))
  if (nrow(mat) > 1 && (is.null(args$cluster_rows) || isTRUE(args$cluster_rows))) {
    filled <- mat
    filled[is.na(filled)] <- 0
    args$cluster_rows <- stats::hclust(stats::dist(filled), method = "complete")
  }
  ht <- do.call(ComplexHeatmap::Heatmap, args)

  if (!is.null(filename)) {
    if (is.null(plot_width)) plot_width <- max(120, 80 + ncol(mat) * 10)
    if (is.null(plot_height)) plot_height <- max(100, nrow(mat) * 6.5)
    save_heatmap(ht, filename, plot_width, plot_height, res, heatmap_legend_side = "bottom",
                 padding = grid::unit(c(5, 5, 5, 20), "mm"))
  }
  if (!return_clusters) return(invisible(ht))

  # ---- cluster members, as drawn ----
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  drawn <- ComplexHeatmap::draw(ht)
  out <- list(plot = ht)
  if (!is.null(args$row_split)) {
    out$row_clusters <- slice_members(ComplexHeatmap::row_order(drawn), row_names, "Row_Var")
  }
  if (!is.null(args$column_split)) {
    out$col_clusters <- slice_members(ComplexHeatmap::column_order(drawn), col_names, "Col_Var")
  }
  out$clusters <- if (!is.null(out$row_clusters)) out$row_clusters else out$col_clusters
  if (is.null(out$clusters)) message("return_clusters = TRUE needs row_split or column_split.")
  invisible(out)
}

#' Heatmap of correlations
#'
#' Draws the output of \code{\link{calc_cor_matrix}}, with stars for the adjusted p-values.
#' Pairs without a correlation (too few observations) are drawn as 0 without a star.
#'
#' @param cor_table   output of calc_cor_matrix().
#' @param file        optional .pdf or .png file (the folder is created if needed).
#' @param title       optional title.
#' @param legend_name title of the colour legend.
#' @param cluster     TRUE = cluster rows and columns.
#' @param width,height,res size (mm; NULL = from the number of rows and columns and their names) and resolution.
#' @return the Heatmap (invisibly).
#' @export
plot_correlation_heatmap <- function(cor_table, file = NULL, title = NULL, legend_name = "Spearman\ncorrelation",
                                     cluster = TRUE, width = NULL, height = NULL, res = 150) {
  need_heatmap_packages()
  cor_table <- as.data.frame(cor_table)
  rows <- unique(cor_table$var1)
  cols <- unique(cor_table$var2)
  square <- setequal(rows, cols)
  if (square) cols <- rows
  idx <- cbind(match(cor_table$var1, rows), match(cor_table$var2, cols))
  r <- matrix(0, length(rows), length(cols), dimnames = list(rows, cols))
  r[idx] <- ifelse(is.na(cor_table$r), 0, cor_table$r)
  if (square) diag(r) <- 1
  signif <- cor_table$p.adj.signif
  stars <- matrix("", length(rows), length(cols))
  stars[idx] <- ifelse(is.na(signif) | signif == "ns", "", signif)

  # measuring text needs a graphics device; without one R would write Rplots.pdf
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  ht <- ComplexHeatmap::Heatmap(
    r, name = legend_name, col = circlize::colorRamp2(c(-1, 0, 1), c("blue", "white", "red")),
    column_title = title, column_names_rot = 45, cluster_rows = cluster, cluster_columns = cluster,
    rect_gp = grid::gpar(col = "white", lwd = 0.5),
    row_names_max_width = ComplexHeatmap::max_text_width(rows, gp = grid::gpar(fontsize = 12)),
    cell_fun = function(j, i, x, y, width, height, fill) {
      grid::grid.text(stars[i, j], x, y, gp = grid::gpar(fontsize = 12, fontface = "bold", col = "black"))
    },
    heatmap_legend_param = list(title_position = "topleft", direction = "vertical"))
  signif_legend <- ComplexHeatmap::Legend(labels = c("p.adj < 0.05", "p.adj < 0.01", "p.adj < 0.001"),
                                          title = "Significance", type = "points", pch = c("*", "**", "***"),
                                          direction = "vertical", border = FALSE, background = "transparent")
  if (!is.null(file)) {
    text_mm <- function(x, size) {
      grid::convertWidth(ComplexHeatmap::max_text_width(x, gp = grid::gpar(fontsize = size)), "mm", valueOnly = TRUE)
    }
    left <- max(2, 0.71 * text_mm(cols, 12) - 10)   # the slanted column names stick out on the left
    # cells of 8 mm, plus the names, dendrograms and (on the right) the legends
    if (is.null(width)) {
      body <- max(length(cols) * 8, if (is.null(title)) 0 else text_mm(title, 14))
      width <- ceiling(max(100, body + left + text_mm(rows, 12) + 60))
    }
    if (is.null(height)) height <- ceiling(max(100, length(rows) * 8 + 0.71 * text_mm(cols, 12) + 30))
    save_heatmap(ht, file, width, height, res, heatmap_legend_side = "right", annotation_legend_side = "right",
                 annotation_legend_list = list(signif_legend), merge_legends = TRUE,
                 padding = grid::unit(c(2, left, 2, 2), "mm"))
  }
  invisible(ht)
}
