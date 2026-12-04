skip_if_not_installed("ComplexHeatmap")
set.seed(1)
long <- expand.grid(row = paste0("r", 1:6), day = c(14, 0, 7), stringsAsFactors = FALSE)
long$value <- rnorm(18)
long$p <- runif(18)

test_that("columns are in numeric order, or in the order of the factor levels", {
  expect_equal(colnames(plot_heatmap_long_df(long, "value", "row", "day", title = "t")@matrix), c("0", "7", "14"))
  long$tp <- factor(c("14" = "late", "0" = "pre", "7" = "mid")[as.character(long$day)], levels = c("pre", "mid", "late"))
  expect_equal(colnames(plot_heatmap_long_df(long, "value", "row", "tp", title = "t")@matrix), c("pre", "mid", "late"))
})

test_that("missing combinations are 0, or left out", {
  part <- long[-1, ]
  expect_equal(plot_heatmap_long_df(part, "value", "row", "day", title = "t")@matrix["r1", "14"], 0)
  m <- plot_heatmap_long_df(part, "value", "row", "day", title = "t", missing_value = NA, scale = TRUE)@matrix
  expect_true(is.na(m["r1", "14"]))
  expect_equal(sum(m["r1", ], na.rm = TRUE), 0)
})

test_that("positive values get one colour, with 0 in white", {
  long$value <- abs(long$value) + 5
  mapping <- plot_heatmap_long_df(long, "value", "row", "day", title = "t")@matrix_color_mapping
  expect_equal(substr(ComplexHeatmap::map_to_colors(mapping, c(0, 100)), 1, 7), c("#FFFFFF", "#FF0000"))
})

test_that("clusters are returned and files saved", {
  f <- file.path(tempfile(), "new", "h.png")
  res <- plot_heatmap_long_df(long, "value", "row", "day", pvalue_col = "p", title = "t", filename = f,
                              row_split = 2, return_clusters = TRUE,
                              col_anno_df = data.frame(day = c(0, 7, 14), phase = c("a", "b", "b"), n = 1:3))
  expect_true(file.exists(f))
  expect_setequal(res$clusters$Row_Var, unique(long$row))
  expect_equal(nlevels(res$clusters$Cluster), 2)
  f2 <- tempfile(fileext = ".pdf")
  plot_correlation_heatmap(calc_cor_matrix(mtcars[1:5]), file = f2)
  expect_true(file.exists(f2))
})
