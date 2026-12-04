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
