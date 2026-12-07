set.seed(1)
d <- data.frame(patient = rep(1:8, 3), tp = factor(rep(c("pre", "day 7", "late"), each = 8), levels = c("pre", "day 7", "late")),
                resp = rep(c("NR", "CR"), 12), pop = "A", y = rnorm(24, rep(c(0, 3, 6), each = 8)))
brackets_of <- function(p) {
  is_bracket <- vapply(p$layers, function(l) inherits(l$geom, "GeomBracket"), logical(1))
  if (!any(is_bracket)) return(NULL)
  ggplot2::layer_data(p, which(is_bracket))
}

test_that("brackets come from stats, and the plot runs no test itself", {
  res <- data.frame(group1 = "pre", group2 = "late", p.adj.signif = "my label")
  expect_null(brackets_of(plot_group_boxplot(d, "tp", "y")))
  b <- brackets_of(plot_group_boxplot(d, "tp", "y", stats = res, id_col = "patient"))
  expect_equal(unique(b$label), "my label")
  expect_equal(c(min(b$x), max(b$xend)), c(1, 3))
})

test_that("comparisons without a p-value, and with hide_ns the non-significant ones, are not drawn", {
  res <- data.frame(group1 = "pre", group2 = c("day 7", "late"), p = c(NA, 0.5), p.adj.signif = c("?", "ns"))
  expect_equal(unique(brackets_of(plot_group_boxplot(d, "tp", "y", stats = res))$label), "ns")
  expect_null(brackets_of(plot_group_boxplot(d, "tp", "y", stats = res, hide_ns = TRUE)))
})

test_that("p_label = 'p' shows the adjusted p-value; hide_ns still uses the symbol", {
  res <- data.frame(group1 = "pre", group2 = c("day 7", "late"), p = c(0.01, 0.2), p.adj = c(0.0312, 0.4),
                    p.adj.signif = c("*", "ns"))
  expect_setequal(brackets_of(plot_group_boxplot(d, "tp", "y", stats = res))$label, c("*", "ns"))
  expect_setequal(brackets_of(plot_group_boxplot(d, "tp", "y", stats = res, p_label = "p"))$label,
                  c("p = 0.031", "p = 0.40"))
  expect_equal(unique(brackets_of(plot_group_boxplot(d, "tp", "y", stats = res, p_label = "p", p_col = "p",
                                                     hide_ns = TRUE))$label), "p = 0.010")
  expect_error(plot_group_boxplot(d, "tp", "y", stats = res, p_label = "stars"), "arg")
})

test_that("dodged boxes are where the brackets are, also when a group is missing at one level", {
  part <- d[!(d$tp == "late" & d$resp == "CR"), ]
  res <- data.frame(tp = c("pre", "day 7"), group1 = "CR", group2 = "NR", p.adj.signif = "*")
  p <- plot_group_boxplot(part, "tp", "y", stats = res, fill_col = "resp")
  boxes <- ggplot2::layer_data(p, 1)
  expect_equal(sort(as.numeric(boxes$x)), c(0.8, 1.2, 1.8, 2.2, 3))
  expect_equal(range(brackets_of(p)$x), c(0.8, 2.2))
  points <- ggplot2::layer_data(p, 2)
  expect_true(all(apply(abs(outer(as.numeric(points$x), as.numeric(boxes$x), "-")), 1, min) < 0.15))
})

test_that("numeric groups are discrete, and column names may contain spaces", {
  d2 <- data.frame(`ALL status` = rep(c(10, 2), each = 4), `my value` = 1:8, check.names = FALSE)
  res <- calc_kruskal(d2, "ALL status", "my value")
  expect_equal(nrow(ggplot2::layer_data(plot_group_boxplot(d2, "ALL status", "my value", stats = res), 1)), 2)
})

test_that("rows with missing values are left out; wrong arguments give an error", {
  d3 <- d; d3$y[d3$tp == "late"] <- NA
  expect_equal(nrow(ggplot2::layer_data(plot_group_boxplot(d3, "tp", "y"), 1)), 2)
  expect_error(plot_group_boxplot(d, "tp", "nope"), "nope")
  expect_error(plot_group_boxplot(d, "tp", "y", fill_col = "resp", id_col = "patient"), "not both")
})

test_that("a named palette is only used when it has every group; the file is saved", {
  fill <- function(pal) unique(ggplot2::layer_data(plot_group_boxplot(d, "resp", "y", palette = pal), 1)$fill)
  expect_setequal(toupper(substr(fill(c(NR = "#FF0000", CR = "#0000FF")), 1, 7)), c("#FF0000", "#0000FF"))
  expect_false("#FF0000" %in% toupper(substr(fill(c(NR = "#FF0000")), 1, 7)))
  f <- file.path(tempfile(), "new folder", "plot.png")
  plot_group_boxplot(d, "tp", "y", file = f, dpi = 50)
  expect_true(file.exists(f))
})
