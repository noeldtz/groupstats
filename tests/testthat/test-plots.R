res <- data.frame(variable = letters[1:4], hr = c(0.1, 0.9, 1.1, 2), lo = c(0.05, 0.5, 0.6, 1.1), hi = c(0.3, 1.5, 2, 4),
                  size = c(1, 4, 3, 2), log2_fc = c(-2, 0.1, 1, 3), p_adjusted_fdr = c(0.001, 0.5, 0.2, 0))
shown <- function(p) levels(droplevels(p$data$.variable))

test_that("forest and lollipop plots keep the largest effects in both directions, or the highest include_by", {
  expect_setequal(shown(plot_forest(res, "variable", "hr", "lo", "hi", top_n_vars = 2)), c("a", "d"))
  expect_setequal(shown(plot_forest(res, "variable", "hr", "lo", "hi", top_n_vars = 2, include_by = "size")), c("b", "c"))
  expect_setequal(shown(plot_lollipop(res, "variable", "log2_fc", top_n_vars = 2)), c("a", "d"))
  expect_message(expect_null(plot_forest(res[0, ], "variable", "hr", "lo", "hi")), "No data")
})

test_that("a forest plot draws horizontal intervals", {
  bars <- ggplot2::layer_data(plot_forest(res, "variable", "hr", "lo", "hi", x_log_scale = FALSE), 2)
  expect_equal(sort(as.numeric(bars$xmin)), sort(res$lo))
  expect_equal(sort(as.numeric(bars$xmax)), sort(res$hi))
})

test_that("options of the lollipop plot work together", {
  p <- plot_lollipop(res, "variable", "hr", colour_col = "size", x_log_scale = TRUE, label_values = TRUE,
                     facet_col = "variable")
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("a volcano plot highlights significant variables, also with p = 0, or none", {
  p <- plot_volcano(res)
  expect_setequal(p$layers[[length(p$layers)]]$data$variable, c("a", "d"))
  expect_true(all(is.finite(ggplot2::layer_data(p, 1)$y)))
  expect_no_error(ggplot2::ggplot_build(plot_volcano(res, fc_thresh = 10)))
})

test_that("a volcano plot labels the direction of the effect on each side", {
  p <- plot_volcano(res, direction_labels = c("Higher in A", "Higher in B"))
  txt <- ggplot2::layer_data(p, 4)
  expect_equal(txt$label, c("\u2190 Higher in A", "Higher in B \u2192"))
  expect_equal(txt$colour, c("#0072B2", "#D55E00"))   # blue = decreased (left), orange = increased (right)
  expect_lt(ggplot2::ggplot_build(p)$layout$panel_params[[1]]$y.range[1], 0)   # room below the points
  expect_no_error(ggplot2::ggplot_build(plot_volcano(res, fc_thresh = 10, direction_labels = c("A", "B"))))
  expect_error(plot_volcano(res, direction_labels = "A"), "two strings")
})

test_that("a composition shows the mean per part", {
  d <- data.frame(tp = rep(c("t0", "t1"), each = 4), cell = c("T", "B"), pct = c(70, 30, 60, 40, 50, 50, 40, 60))
  m <- plot_composition(d, "tp", "pct", "cell")$data
  expect_equal(m$.mean[m$tp == "t0" & m$cell == "T"], 65)
  expect_no_error(ggplot2::ggplot_build(plot_composition(d, "tp", "pct", "cell", facet_col = "cell", position = "fill")))
})

test_that("a contingency barplot gives percentages per group", {
  d <- data.frame(g = c("a", "a", "a", "a", "b"), o = c("x", "x", "x", "y", "y"))
  expect_equal(plot_contingency_barplot(d, "g", "o", p_value = 0.03)$data$.pct, c(75, 25, 100))
})

png_mm <- function(file, dpi) {   # width and height of a png file
  px <- as.integer(readBin(file, "raw", 24)[17:24])
  c(sum(px[1:4] * 256^(3:0)), sum(px[5:8] * 256^(3:0))) / dpi * 25.4
}

test_that("the size of a plot follows from its content, unless it is given", {
  file <- tempfile(fileext = ".png")
  on.exit(unlink(file))
  d <- expand.grid(id = 1:5, x = letters[1:10], panel = paste("panel", 1:9))
  d$y <- seq_len(nrow(d)) %% 7
  size <- function(data, ...) {
    plot_group_boxplot(data, "x", "y", file = file, dpi = 50, ...)
    png_mm(file, 50)
  }
  one <- d[d$panel == "panel 1", ]
  small <- size(one[one$x %in% c("a", "b"), ])
  expect_gt(size(one)[1], small[1])
  expect_true(all(size(d, facet_col = "panel") > 2 * size(one) * 0.9))
  expect_equal(size(one, width = 200, height = 150), c(200, 150), tolerance = 0.01)
  expect_equal(size(one, width = 200)[1], 200, tolerance = 0.01)
})

test_that("save_plot() also saves the plot object as .rds when asked, or by the option", {
  dir <- tempfile()
  on.exit(unlink(dir, recursive = TRUE))
  p <- ggplot2::ggplot(mtcars, ggplot2::aes(factor(carb), mpg)) + ggplot2::geom_boxplot()
  save_plot(file.path(dir, "no.png"), p)
  expect_false(file.exists(file.path(dir, "no.rds")))
  save_plot(file.path(dir, "yes.png"), p, rds = TRUE)
  expect_true(file.exists(file.path(dir, "yes.png")))
  expect_equal(ggplot2::layer_data(readRDS(file.path(dir, "yes.rds"))), ggplot2::layer_data(p))
  save_plot(file.path(dir, "sized.png"), p, width = 90, height = 70, rds = TRUE)
  expect_equal(attr(readRDS(file.path(dir, "sized.rds")), "groupstats_size"), c(width = 90, height = 70))
  auto <- attr(readRDS(file.path(dir, "yes.rds")), "groupstats_size")
  expect_equal(unname(auto), pmax(unname(plot_size(p)), 80))
  expect_null(attr(p, "groupstats_size"))
  old <- options(groupstats.save_rds = TRUE)
  on.exit(options(old), add = TRUE)
  plot_forest(data.frame(v = "a", or = 2, lo = 1, hi = 4), "v", "or", "lo", "hi",
              filename = file.path(dir, "forest.png"))
  expect_true(file.exists(file.path(dir, "forest.rds")))
  expect_error(save_plot(file.path(dir, "x.png"), p, rds = "yes"), "TRUE or FALSE")
})

test_that("calculating the size leaves the open graphics device as it was", {
  grDevices::pdf(NULL)
  mine <- grDevices::dev.cur()
  on.exit(grDevices::dev.off(mine))
  plot_size(ggplot2::ggplot())
  expect_equal(grDevices::dev.cur(), mine)
})

test_that("plot_size() follows the categories on both axes, the panels and the labels", {
  d <- function(n) data.frame(g = paste0("g", seq_len(n)), y = seq_len(n))
  p <- function(n) ggplot2::ggplot(d(n), ggplot2::aes(g, y)) + ggplot2::geom_point()
  expect_equal(plot_size(p(30)) - plot_size(p(10)), c(20 * 12, 0), tolerance = 0.02)
  flipped <- function(n) plot_size(p(n) + ggplot2::coord_flip(), mm_per_y = 10)
  expect_equal((flipped(30) - flipped(10))[2], 200, tolerance = 0.02)
  expect_gt(plot_size(p(4) + ggplot2::facet_wrap(~g, ncol = 1))[2], 3 * plot_size(p(4))[2])
  long <- p(4) + ggplot2::scale_x_discrete(labels = function(x) paste("a very long label for", x))
  expect_gt(plot_size(long)[1], plot_size(p(4))[1] + 50)
  expect_equal(plot_size(p(30), panel_width = 50), plot_size(p(4), panel_width = 50), tolerance = 0.05)   # y labels differ
})

test_that("a legend beside the panel gets its own height below the title", {
  d <- data.frame(x = 1:20, g = factor(1:20))
  p <- ggplot2::ggplot(d, ggplot2::aes(x, x, colour = g)) + ggplot2::geom_point() +
    ggplot2::guides(colour = ggplot2::guide_legend(ncol = 1))
  expect_gt(plot_size(p + ggplot2::labs(title = "title"))[2], plot_size(p)[2])
})

test_that("measuring does not change the random numbers", {
  p <- ggplot2::ggplot(data.frame(x = "a", y = 1:5), ggplot2::aes(x, y)) + ggplot2::geom_jitter()
  set.seed(1); expected <- runif(1)
  set.seed(1); plot_size(p); expect_equal(runif(1), expected)
})

test_that("a correlation plot labels every panel with the result it is given", {
  set.seed(1)
  d <- data.frame(pop = rep(c("A", "B"), each = 10), x = rnorm(20))
  d$y <- d$x + rnorm(20, sd = 0.5)
  res <- calc_correlation(d, "x", "y", grouping_cols = "pop")
  labels <- ggplot2::layer_data(plot_correlation(d, "x", "y", facet_col = "pop", stats = res), 3)
  expect_equal(nrow(labels), 2)
  expect_true(all(grepl("^\u03c1 = 0\\.[0-9]{2}, p.adj (=|<) .*, n = 10$", labels$label)))
  pearson <- calc_correlation(d, "x", "y", grouping_cols = "pop", method = "pearson")
  p <- plot_correlation(d, "x", "y", facet_col = "pop", stats = pearson, line = "none")
  expect_true(all(startsWith(ggplot2::layer_data(p, 2)$label, "r = ")))
})

test_that("a correlation plot adds no panels for results without data, and needs one result per panel", {
  d <- data.frame(pop = rep(1:2, each = 5), x = 1:10, y = c(2, 1, 4, 3, 5, 7, 6, 9, 8, 10))
  res <- data.frame(pop = 1:3, cor = c(0.5, 0.6, 0.7), p.adj = c(0.01, 0.0001, 0.2))
  p <- plot_correlation(d, "x", "y", facet_col = "pop", stats = res)
  expect_equal(length(unique(ggplot2::layer_data(p, 1)$PANEL)), 2)
  expect_setequal(ggplot2::layer_data(p, 3)$label, c("r = 0.50, p.adj = 0.01, n = 5", "r = 0.60, p.adj < 0.001, n = 5"))
  expect_error(plot_correlation(d, "x", "y", stats = res), "more than one result")
  expect_error(plot_correlation(d, "x", "y", facet_col = "pop", stats = res[, c("cor", "p.adj")]), "grouping_cols")
})

test_that("a correlation plot with colours and without stats can be saved", {
  d <- data.frame(g = c("a", "b"), x = 1:6, y = c(1, 3, 2, 5, 4, 6))
  file <- tempfile(fileext = ".png")
  plot_correlation(d, "x", "y", colour_col = "g", palette = c(a = "red", b = "blue"), file = file)
  expect_true(file.exists(file))
})

test_that("the plots take the theme of the option groupstats.theme", {
  p <- ggplot2::ggplot(mtcars, ggplot2::aes(factor(carb), mpg)) + ggplot2::geom_boxplot()
  expect_equal(plot_theme(), ggplot2::theme_minimal(base_size = 12))
  old <- options(groupstats.theme = ggplot2::theme_bw(base_size = 9))
  on.exit(options(old))
  expect_equal(plot_theme(), ggplot2::theme_bw(base_size = 9))
  d <- data.frame(g = rep(c("a", "b"), each = 5), y = 1:10)
  bp <- plot_group_boxplot(d, x_col = "g", y_col = "y")
  expect_equal(bp$theme$text$size, 9)
  options(groupstats.theme = "bw")
  expect_error(plot_theme(), "must be a ggplot2 theme")
})

test_that("combine_saved_plots sizes the columns and rows from the saved sizes", {
  skip_if_not_installed("patchwork")
  dir <- tempfile("combine"); dir.create(dir)
  old <- options(groupstats.save_rds = TRUE); on.exit(options(old), add = TRUE)
  p <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3), ggplot2::aes(x, y)) + ggplot2::geom_point()
  save_plot(file.path(dir, "a.png"), p, width = 100, height = 80)
  save_plot(file.path(dir, "b.png"), p, width = 60, height = 120)
  fig <- combine_saved_plots(file.path(dir, c("a.png", "b.png")), file = file.path(dir, "fig.png"), ncol = 2)
  expect_s3_class(fig, "patchwork")
  expect_equal(unname(attr(readRDS(file.path(dir, "fig.rds")), "groupstats_size")), c(160, 120))
  expect_error(combine_saved_plots(file.path(dir, "missing.png")), "no saved plot object")
})
