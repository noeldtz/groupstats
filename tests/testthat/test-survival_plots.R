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

test_that("the survival curves take their colours from `palette`", {
  skip_if_not_installed("survminer")
  d <- sim_curve_data()
  pal <- c(B = "#d73027", A = "#2b83ba", C = "#000000")
  colours_of <- function(p) unique(ggplot2::layer_data(p, 1)$colour)
  km <- suppressMessages(plot_km_model(d, time_col = "time", status_col = "event", group_col = "grp",
                                       palette = pal))
  expect_setequal(colours_of(km$plot), pal[c("A", "B")])
  km_split <- suppressMessages(plot_km_model(d, time_col = "time", status_col = "event", group_col = "marker",
                                             palette = c(High = "#d73027", Low = "#2b83ba")))
  expect_setequal(colours_of(km_split$plot), c("#d73027", "#2b83ba"))
  expect_setequal(colours_of(suppressMessages(plot_km_model(d, time_col = "time", status_col = "event",
                                                            group_col = "grp", palette = c("red", "blue")))$plot),
                  c("red", "blue"))
  expect_error(plot_km_model(d, time_col = "time", status_col = "event", group_col = "grp",
                             palette = c(A = "red")), "no colour for the group\\(s\\): B")
  expect_error(plot_km_model(d, time_col = "time", status_col = "event", group_col = "grp",
                             palette = "red"), "1 colour\\(s\\) for 2 groups")
  expect_error(plot_km_model(d, time_col = "time", status_col = "event", palette = pal), "group_col")

  skip_if_not_installed("tidycmprsk")
  skip_if_not_installed("ggsurvfit")
  skip_if_not_installed("ggsci")
  ci <- suppressMessages(plot_cuminc_model(d, time_col = "time", status_col = "status", group_col = "grp",
                                           event_of_interest = "relapse", palette = pal, risk_table = FALSE))
  line_colours <- unique(unlist(lapply(seq_along(ci$layers), function(i) ggplot2::layer_data(ci, i)$colour)))
  expect_true(all(pal[c("A", "B")] %in% line_colours))
  expect_error(plot_cuminc_model(d, time_col = "time", status_col = "status", group_col = "grp",
                                 event_of_interest = "relapse", palette = c(A = "red")), "no colour")
})

test_that("the survival curves take the theme of the option groupstats.theme", {
  skip_if_not_installed("survminer")
  d <- sim_curve_data()
  old <- options(groupstats.theme = ggplot2::theme_bw(base_size = 9))
  on.exit(options(old))
  km <- suppressMessages(plot_km_model(d, time_col = "time", status_col = "event", group_col = "grp"))
  expect_equal(km$plot$theme$text$size, 9)
  skip_if_not_installed("tidycmprsk")
  skip_if_not_installed("ggsurvfit")
  skip_if_not_installed("ggsci")
  ci <- suppressMessages(plot_cuminc_model(d, time_col = "time", status_col = "status", group_col = "grp",
                                           event_of_interest = "relapse", risk_table = FALSE))
  expect_equal(ci$theme$text$size, 9)
})
