sim_curve_data <- function(n = 60, seed = 2) {
  set.seed(seed)
  t <- stats::rexp(n, 0.4)
  cens <- stats::runif(n, 0, 5)
  event <- as.integer(t <= cens)
  data.frame(time = pmin(t, cens), event = event,
             status = factor(ifelse(event == 1, ifelse(stats::runif(n) < 0.6, "relapse", "death"), "censored"),
                             levels = c("censored", "relapse", "death")),
             grp = sample(c("A", "B"), n, replace = TRUE), marker = stats::rnorm(n))
}

test_that("plot_km_model draws and saves a Kaplan-Meier plot", {
  skip_if_not_installed("survminer")
  d <- sim_curve_data()
  f <- tempfile(fileext = ".png")
  p <- suppressMessages(plot_km_model(d, time_col = "time", status_col = "event", group_col = "grp", save_path = f))
  expect_s3_class(p, "ggsurvplot")
  expect_true(file.exists(f))
  expect_false(file.exists(sub("png$", "rds", f)))
  old <- options(groupstats.save_rds = TRUE)
  on.exit(options(old))
  suppressMessages(plot_km_model(d, time_col = "time", status_col = "event", group_col = "grp", save_path = f))
  expect_s3_class(readRDS(sub("png$", "rds", f)), "ggsurvplot")
  expect_named(attr(readRDS(sub("png$", "rds", f)), "groupstats_size"), c("width", "height"))
  expect_message(plot_km_model(d, time_col = "time", status_col = "event", group_col = "marker"), "median")
})

test_that("plot_cuminc_model draws the event of interest and checks it", {
  skip_if_not_installed("ggsurvfit")
  skip_if_not_installed("tidycmprsk")
  d <- sim_curve_data()
  f <- tempfile(fileext = ".png")
  p <- suppressMessages(plot_cuminc_model(d, time_col = "time", status_col = "status", group_col = "grp",
                                          event_of_interest = "relapse", save_path = f))
  expect_s3_class(p, "ggplot")
  expect_true(file.exists(f))
  expect_error(plot_cuminc_model(d, time_col = "time", status_col = "status", event_of_interest = "other"),
               "does not occur")
})
