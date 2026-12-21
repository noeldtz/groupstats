# Synthetic trajectories: two subjects x one readout, unsorted, with a duplicate timepoint
make_series <- function() {
  data.frame(id = c("a", "a", "a", "a", "a", "b", "b", "b"),
             readout = "r1",
             time = c(10, 0, 5, 5, 20, 2, 8, 30),
             value = c(4, 0, 1, 3, 6, 1, 5, 2))
}

test_that("calc_interval_auc sorts, averages duplicate timepoints and gives trapezoid areas", {
  res <- calc_interval_auc(make_series(), time_col = "time", value_col = "value",
                           group_cols = c("id", "readout"))
  expect_equal(names(res), c("id", "readout", "t_start", "t_end", "y_start", "y_end", "dt", "seg_auc"))
  a <- res[res$id == "a", ]
  expect_equal(a$t_start, c(0, 5, 10))
  expect_equal(a$y_start, c(0, 2, 4))            # time 5: mean of 1 and 3
  expect_equal(a$seg_auc, c(5 * 1, 5 * 3, 10 * 5))
  expect_equal(nrow(res[res$id == "b", ]), 2)
})

test_that("calc_interval_auc drops non-finite rows and works without groups", {
  d <- data.frame(time = c(0, 1, 2, NA, 3), value = c(0, 2, Inf, 1, 2))
  res <- calc_interval_auc(d, time_col = "time", value_col = "value")
  expect_equal(res$t_start, c(0, 1))
  expect_equal(sum(res$seg_auc), 1 + 2 * 2)
  expect_error(calc_interval_auc(d, time_col = "hours"), "Missing")
  expect_error(calc_interval_auc(d, time_col = "time", group_cols = "time"), "group_cols")
})

test_that("filter_auc_window matches a hand-calculated AUC and Cmax/Tmax", {
  intervals <- calc_interval_auc(make_series(), time_col = "time", value_col = "value",
                                 group_cols = c("id", "readout"))
  res <- filter_auc_window(intervals, t_start = 0, t_end = 15)
  a <- res[res$id == "a", ]
  # points (0,0) (5,2) (10,4) and the interpolated (15,5)
  expect_equal(a$AUC, 5 + 15 + 5 * (4 + 5) / 2)
  expect_equal(a$duration, 15)
  expect_equal(a$time_avg_AUC, a$AUC / 15)
  expect_equal(c(a$Cmax, a$Tmax), c(4, 10))
  expect_false(a$extrapolated)
  b <- res[res$id == "b", ]
  # without extrapolation the window is clipped to the first observation (time 2)
  expect_equal(b$duration, 13)
  expect_equal(b$n_obs_in_window, 2)
})

test_that("filter_auc_window extrapolates the edges and drops series beyond max_extrapolated", {
  intervals <- calc_interval_auc(make_series(), time_col = "time", value_col = "value",
                                 group_cols = c("id", "readout"))
  res <- filter_auc_window(intervals, t_start = 0, t_end = 25, allow_extrapolation = TRUE)
  b <- res[res$id == "b", ]
  expect_true(b$extrapolated)
  expect_equal(b$extrapolated_time, 2)
  expect_equal(b$duration, 25)
  expect_message(res2 <- filter_auc_window(intervals, t_start = 0, t_end = 25, allow_extrapolation = TRUE,
                                           max_extrapolated = 3), "1 of 2 series dropped")
  expect_equal(res2$id, "b")   # a needs 5 extrapolated time units (20 to 25), b needs 2 (0 to 2)
  expect_error(filter_auc_window(intervals, t_start = 0, t_end = 25, max_extrapolated = 1),
               "allow_extrapolation")
  expect_error(filter_auc_window(intervals, t_start = 5, t_end = 5), "greater")
  expect_error(filter_auc_window(make_series(), t_start = 0, t_end = 5), "calc_interval_auc")
})

test_that("filter_auc_window handles an integer time column without measurements in the window", {
  # "a" has measurements inside the window, "b" only after it: Tmax is a time for the one
  # and NA for the other, so both must be doubles even when the time column is integer
  d <- data.frame(id = rep(c("a", "b"), each = 3), time = as.integer(c(1, 5, 10, 40, 45, 50)),
                  value = c(1, 2, 3, 1, 2, 3))
  intervals <- calc_interval_auc(d, time_col = "time", value_col = "value", group_cols = "id")
  res <- filter_auc_window(intervals, t_start = 0, t_end = 28, min_obs_in_window = 1)
  expect_type(res$Tmax, "double")
  expect_type(res$duration, "double")
  expect_equal(res$id, "a")       # b has no measurement in the window and is dropped
  expect_equal(res$Tmax, 10)
})

test_that("filter_auc_window keeps negative AUCs with NA on the log scale", {
  d <- data.frame(id = "a", time = c(0, 1, 2), value = c(-1, -2, -1))
  res <- filter_auc_window(calc_interval_auc(d, "time", "value", "id"), t_start = 0, t_end = 2)
  expect_equal(res$AUC, -3)
  expect_true(is.na(res$log_AUC))
})

test_that("loess_curve gives one curve per group with a bootstrap interval and keeps the random state", {
  set.seed(1)
  d <- expand.grid(well = paste0("w", 1:8), hours = seq(0, 48, 6), condition = c("x", "y"),
                   stringsAsFactors = FALSE)
  d$confluence <- d$hours + (d$condition == "y") * 10 + rnorm(nrow(d))
  state <- .Random.seed
  res <- loess_curve(d, x = "hours", y = "confluence", id_col = "well", group_cols = "condition",
                     grid_step = 6, n_boot = 20, min_ids = 4)
  expect_identical(.Random.seed, state)
  expect_equal(names(res), c("condition", "hours", "fit", "lower", "upper", "n_ids", "n_obs"))
  expect_equal(nrow(res), 2 * 9)
  expect_true(all(res$lower <= res$fit & res$fit <= res$upper))
  expect_equal(unique(res$n_ids), 8)
  expect_equal(nrow(loess_curve(d, x = "hours", y = "confluence", id_col = "well", min_ids = 9,
                                ci = "none")), 0)
  expect_error(loess_curve(d, x = "day", y = "confluence", id_col = "well"), "Missing")
})
