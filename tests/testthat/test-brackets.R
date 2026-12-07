# Hand-made test results: only group1, group2 and a label are needed
comparisons <- function(g1, g2, label = "*") {
  data.frame(group1 = g1, group2 = g2, p.adj.signif = label, stringsAsFactors = FALSE)
}

test_that("x positions follow the factor levels of the plotted data", {
  d <- data.frame(x = factor(rep(c("late", "early"), each = 3), levels = c("late", "early", "never")),
                  y = 1:6)
  res <- add_bracket_positions(comparisons("early", "late"), d, "x", "y")
  expect_equal(c(res$xmin, res$xmax), c(2, 1))   # unused level "never" is dropped
  expect_equal(res$label, "*")
})

test_that("brackets side by side share a height; an overlapping one goes above", {
  d <- data.frame(x = rep(c("a", "b", "c", "d"), each = 2), y = rep(c(1, 2, 1, 2), each = 2))
  st <- comparisons(c("a", "c", "a"), c("b", "d", "d"))
  res <- add_bracket_positions(st, d, "x", "y", step = 0.1, gap = 0.05)
  expect_equal(res$y.position[1], res$y.position[2])
  expect_equal(res$y.position[1], 2 + 0.05)              # max of a..b = 2, range = 1
  expect_equal(res$y.position[3], res$y.position[1] + 0.1)
})

test_that("each bracket starts above the data between its own groups", {
  d <- data.frame(x = rep(c("a", "b", "c", "d"), each = 2), y = rep(c(1, 1, 5, 5), each = 2))
  res <- add_bracket_positions(comparisons(c("a", "c"), c("b", "d")), d, "x", "y", gap = 0)
  expect_equal(res$y.position, c(1, 5))
})

test_that("brackets sharing a group are stacked", {
  d <- data.frame(x = rep(c("a", "b", "c"), each = 2), y = 1:6)
  res <- add_bracket_positions(comparisons(c("a", "b"), c("b", "c")), d, "x", "y")
  expect_false(res$y.position[1] == res$y.position[2])
})

test_that("dodged positions match position_dodge, also with a missing fill group", {
  d <- data.frame(tp = rep(c("t0", "t1"), each = 4), resp = c("NR", "NR", "CR", "CR", "NR", "NR", "CR", "CR"),
                  y = 1:8)
  d$resp <- factor(d$resp, levels = c("NR", "CR"))
  st <- comparisons(c("NR", "NR"), c("CR", "CR")); st$tp <- c("t0", "t1")
  res <- add_bracket_positions(st, d, "tp", "y", fill_col = "resp", dodge_width = 0.8)
  expect_equal(res$xmin, c(0.8, 1.8))
  expect_equal(res$xmax, c(1.2, 2.2))
  # three fill groups at t0: outer groups at -/+ width/3
  d3 <- rbind(d, data.frame(tp = "t0", resp = "PR", y = 3))
  d3$resp <- factor(d3$resp, levels = c("NR", "PR", "CR"))
  res3 <- add_bracket_positions(st[1, ], d3, "tp", "y", fill_col = "resp")
  expect_equal(c(res3$xmin, res3$xmax), c(1 - 0.8 / 3, 1 + 0.8 / 3))
  expect_error(add_bracket_positions(st[, 1:3], d, "tp", "y", fill_col = "resp"), "tp")
})

test_that("facets are positioned separately; free_x uses the levels of the panel", {
  d <- data.frame(pop = rep(c("A", "B"), each = 4), x = c("a", "a", "b", "b", "b", "b", "c", "c"),
                  y = c(1, 1, 1, 1, 10, 10, 10, 10))
  st <- comparisons(c("a", "b"), c("b", "c")); st$pop <- c("A", "B")
  fixed <- add_bracket_positions(st, d, "x", "y", facet_cols = "pop", gap = 0)
  expect_equal(fixed$y.position, c(1, 10))
  expect_equal(fixed$xmin, c(1, 2))
  free <- add_bracket_positions(st, d, "x", "y", facet_cols = "pop", free_x = TRUE)
  expect_equal(free$xmin, c(1, 1))
  expect_equal(free$pop, c("A", "B"))
})

test_that("hide_ns drops ns before stacking", {
  d <- data.frame(x = rep(c("a", "b", "c"), each = 2), y = 1:6)
  st <- comparisons(c("a", "b"), c("b", "c"), label = c("ns", "**"))
  res <- add_bracket_positions(st, d, "x", "y", hide_ns = TRUE, gap = 0)
  expect_equal(nrow(res), 1)
  expect_equal(res$y.position, 6)
})

test_that("p_label = 'p': formatted p-values, adjusted by default; hide_ns without a symbol column uses p", {
  d <- data.frame(x = rep(c("a", "b", "c"), each = 2), y = 1:6)
  st <- comparisons(c("a", "b", "a"), c("b", "c", "c"), label = c("ns", "**", "***"))
  st$p <- c(0.2, 0.001, 0.00001); st$p.adj <- c(0.3, 0.0049, 0.00003)
  expect_equal(add_bracket_positions(st, d, "x", "y")$label, c("ns", "**", "***"))
  expect_equal(add_bracket_positions(st, d, "x", "y", p_label = "p")$label, c("p = 0.30", "p = 0.0049", "p < 0.001"))
  expect_equal(add_bracket_positions(st, d, "x", "y", p_label = "p", p_col = "p")$label,
               c("p = 0.20", "p = 0.0010", "p < 0.001"))
  expect_equal(nrow(add_bracket_positions(st, d, "x", "y", p_label = "p", hide_ns = TRUE)), 2)
  # uni_wilcox-style columns, no symbol column
  st2 <- data.frame(group1 = c("a", "b"), group2 = c("b", "c"), `p-value` = c(0.01, 0.6), check.names = FALSE)
  res <- add_bracket_positions(st2, d, "x", "y", p_label = "p", hide_ns = TRUE)
  expect_equal(res$label, "p = 0.010")
  expect_error(add_bracket_positions(st2, d, "x", "y"), "label_col")
  expect_error(add_bracket_positions(comparisons("a", "b"), d, "x", "y", p_label = "p"), "p_col")
})

test_that("log10 scale: spacing is even on the log axis", {
  d <- data.frame(x = rep(c("a", "b", "c"), each = 2), y = c(1, 10, 1, 100, 1, 1000))
  res <- add_bracket_positions(comparisons(c("a", "a"), c("b", "c")), d, "x", "y",
                               y_trans = "log10", step = 0.1, gap = 0.1)
  expect_equal(log10(res$y.position), c(2 + 0.3, 3 + 0.3))
  d$y[1] <- 0
  expect_warning(add_bracket_positions(comparisons("a", "b"), d, "x", "y", y_trans = "log10"), "<= 0")
})

test_that("comparisons not in the data are left out with a warning; clear errors", {
  d <- data.frame(x = c("a", "b"), y = 1:2)
  expect_warning(res <- add_bracket_positions(comparisons(c("a", "a"), c("b", "z")), d, "x", "y"),
                 "1 comparison")
  expect_equal(nrow(res), 1)
  expect_error(add_bracket_positions(data.frame(p = 0.1), d, "x", "y"), "group1")
  expect_error(add_bracket_positions(data.frame(group1 = "a", group2 = "b"), d, "x", "y"), "label_col")
})

test_that("works on calc_* and uni_wilcox output and draws with ggpubr", {
  set.seed(2)
  d <- data.frame(pop = rep(c("A", "B"), each = 30), tp = rep(rep(c("t0", "t1", "t2"), each = 10), 2),
                  y = rnorm(60) + rep(5:7, each = 10))
  kw <- calc_kruskal(d, x_col = "tp", y_col = "y", grouping_cols = "pop")
  pos <- add_bracket_positions(kw, d, "tp", "y", facet_cols = "pop")
  expect_equal(nrow(pos), 6)
  expect_true(all(c("xmin", "xmax", "y.position", "label", "kw_p") %in% names(pos)))
  uw <- suppressMessages(uni_wilcox(d[d$tp != "t2", ], var_col = "pop", val_col = "y", group_col = "tp"))
  uw$pop <- as.character(uw$variable)
  expect_equal(add_bracket_positions(uw, d, "tp", "y", facet_cols = "pop")$label, uw$p_fdr_symbol)

  skip_if_not_installed("ggpubr")
  p <- ggplot2::ggplot(d, ggplot2::aes(tp, y)) + ggplot2::geom_boxplot() +
    ggplot2::facet_wrap(~pop) + ggpubr::stat_pvalue_manual(pos, label = "label")
  expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")
})
